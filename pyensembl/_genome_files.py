# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Private mixin for Genome file paths, cache inspection, downloads, and indexing."""

from contextlib import nullcontext
from dataclasses import replace
import logging
from os import lstat, remove
from os.path import isfile, join, lexists
from pathlib import Path
import sys
from typing import TYPE_CHECKING, Any
import warnings

from datacache import FileValidationError

from .database import Database, annotation_db_filename, is_complete_database
from .download_cache import inspect_data_file, same_file_bytes
from .fasta_cache import FASTA_INDEX_SUFFIX, is_complete_fasta_index
from .genome_fasta import format_contig_coverage_warning
from .sequence_data import SequenceData, fasta_index_files, fasta_index_path


logger = logging.getLogger("pyensembl.genome")


def inspect_annotation_index(path, gtf_path=None, source=None):
    """Inspect an annotation index file, validating SQLite completeness when applicable."""
    inspection = inspect_data_file(path)
    if inspection.status == "available":
        if path.endswith(FASTA_INDEX_SUFFIX):
            if not is_complete_fasta_index(path):
                return replace(
                    inspection,
                    status="corrupt",
                    error=FileValidationError(
                        path,
                        "incomplete or corrupt FASTA sequence index; rebuild the index",
                    ),
                )
        elif path.endswith(".db") and not is_complete_database(
            path, gtf_path=gtf_path, source=source
        ):
            return replace(
                inspection,
                status="corrupt",
                error=FileValidationError(
                    path,
                    "incomplete, incompatible, or stale annotation database; rebuild the index",
                ),
            )
    return inspection


_DEFAULT_INSPECT_ANNOTATION_INDEX = inspect_annotation_index
_DEFAULT_DATABASE = Database
_DEFAULT_SEQUENCE_DATA = SequenceData


def _resolve_genome_attr(name, original, current):
    """Honor monkeypatches applied to either ``pyensembl.genome`` or this module."""
    genome_module = sys.modules.get("pyensembl.genome")
    if genome_module is not None:
        attr = getattr(genome_module, name, current)
        if attr is not original:
            return attr
    return current


class GenomeFilesMixin:
    """File resolution, cache inspection, download, and index lifecycle for `Genome`."""

    if TYPE_CHECKING:
        reference_name: Any
        annotation_name: Any
        annotation_version: Any
        _gtf_path_or_url: Any
        _transcript_fasta_paths_or_urls: Any
        _protein_fasta_paths_or_urls: Any
        _genome_fasta: Any
        _genome_fasta_path_or_url: Any
        download_cache: Any

        @property
        def requires_genome_fasta(self) -> bool: ...

        @property
        def genome_fasta_path(self) -> Any: ...

        def close(self) -> None: ...
        def clear_cache(self) -> None: ...
        def download_genome_fasta(
            self, overwrite: bool = False, show_progress: bool = False
        ) -> None: ...
        def index_genome_fasta(
            self, overwrite: bool = False, show_progress: bool = False
        ) -> None: ...
        def contigs(self) -> Any: ...

    @property
    def gtf_path_or_url(self):
        """Configured GTF path or URL for this genome, or ``None``."""
        return self._gtf_path_or_url

    @property
    def requires_gtf(self):
        """Whether this genome is configured with a GTF annotation source."""
        return self._gtf_path_or_url is not None

    @property
    def requires_transcript_fasta(self):
        """Whether this genome is configured with one or more transcript FASTA sources."""
        return (
            self._transcript_fasta_paths_or_urls is not None
            and len(self._transcript_fasta_paths_or_urls) > 0
        )

    @property
    def requires_protein_fasta(self):
        """Whether this genome is configured with one or more protein FASTA sources."""
        return (
            self._protein_fasta_paths_or_urls is not None
            and len(self._protein_fasta_paths_or_urls) > 0
        )

    def _init_lazy_fields(self):
        """
        Member data that gets loaded or constructed on demand
        """
        self.gtf_path = None
        self._protein_sequences = None
        self._transcript_sequences = None
        self._db = None
        self._annotation_genetic_codes = None
        self._annotation_transcript_tags = None
        self.protein_fasta_paths = None
        self.transcript_fasta_paths = None

        # only memoizing the Gene, Transcript, and Exon objects
        self._genes = {}
        self._transcripts = {}
        self._exons = {}
        self._transcript_to_gene_map = None

    def _get_cached_path(
        self,
        field_name,
        path_or_url,
        download_if_missing=False,
        overwrite=False,
        show_progress=False,
    ):
        """
        Get the local path for a possibly remote file, invoking either
        a download or install error message if it's missing.
        """
        if len(field_name) == 0:
            raise ValueError("Expected non-empty field name")
        if len(path_or_url) == 0:
            raise ValueError("Expected non-empty path_or_url")
        return self.download_cache.local_path_or_install_error(
            field_name=field_name,
            path_or_url=path_or_url,
            download_if_missing=download_if_missing,
            overwrite=overwrite,
            show_progress=show_progress,
        )

    def _get_gtf_path(
        self, download_if_missing=False, overwrite=False, show_progress=False
    ):
        return self._get_cached_path(
            field_name="gtf",
            path_or_url=self._gtf_path_or_url,
            download_if_missing=download_if_missing,
            overwrite=overwrite,
            show_progress=show_progress,
        )

    def _get_transcript_fasta_paths(
        self, download_if_missing=False, overwrite=False, show_progress=False
    ):
        if not self.requires_transcript_fasta:
            raise ValueError("No transcript FASTA source for %s" % self)
        return [
            self._get_cached_path(
                field_name="transcript-fasta",
                path_or_url=path,
                download_if_missing=download_if_missing,
                overwrite=overwrite,
                show_progress=show_progress,
            )
            for path in self._transcript_fasta_paths_or_urls
        ]

    def _get_protein_fasta_paths(
        self, download_if_missing=False, overwrite=False, show_progress=False
    ):
        # get the path for peptide FASTA files containing
        # this genome's protein sequences
        if not self.requires_protein_fasta:
            raise ValueError("No protein FASTA source for %s" % self)
        return [
            self._get_cached_path(
                field_name="protein-fasta",
                path_or_url=path,
                download_if_missing=download_if_missing,
                overwrite=overwrite,
                show_progress=show_progress,
            )
            for path in self._protein_fasta_paths_or_urls
        ]

    def _set_local_paths(
        self, download_if_missing=True, overwrite=False, show_progress=False
    ):
        options = dict(
            download_if_missing=download_if_missing,
            overwrite=overwrite,
            show_progress=show_progress,
        )
        with self._explain_download_failure():
            if self.requires_gtf:
                self.gtf_path = self._get_gtf_path(**options)
            if self.requires_transcript_fasta:
                self.transcript_fasta_paths = self._get_transcript_fasta_paths(
                    **options
                )
                if (
                    self._transcript_sequences is not None
                    and self._transcript_sequences.fasta_paths
                    != self.transcript_fasta_paths
                ):
                    self._transcript_sequences = None
            if self.requires_protein_fasta:
                self.protein_fasta_paths = self._get_protein_fasta_paths(**options)
                if (
                    self._protein_sequences is not None
                    and self._protein_sequences.fasta_paths != self.protein_fasta_paths
                ):
                    self._protein_sequences = None

    def _explain_download_failure(self):
        """Context around downloads; subclasses can replace a failure with
        a clearer error, e.g. naming the dates Ensembl publishes."""
        return nullcontext()

    def _local_source_path(self, path_or_url):
        """Where a source file is, or will be, on disk; never downloads or copies.

        Downloads and copied files live in the cache; other local files are
        used in place.
        """
        return self.download_cache.local_path(path_or_url)

    def annotation_sources(self):
        """Return configured annotation sources keyed by stable role name.

        Roles (e.g. ``"gtf"``, ``"transcript_fasta_1"``, ``"protein_fasta_1"``)
        are ordered identically to their derived indexes.

        Returns
        -------
        dict of str to str
            Mapping from role name to configured path or URL.
        """
        sources = {"gtf": self._gtf_path_or_url} if self.requires_gtf else {}
        for prefix, paths in (
            ("transcript_fasta", self._transcript_fasta_paths_or_urls),
            ("protein_fasta", self._protein_fasta_paths_or_urls),
        ):
            sources.update(
                ("%s_%d" % (prefix, i), source)
                for i, source in enumerate(paths or [], 1)
            )
        return sources

    def uses_annotation_checksums(self):
        """Return whether annotation downloads verify upstream provider MD5 manifests.

        Returns
        -------
        bool
            `False` for generic `Genome` instances; subclasses such as
            `EnsemblRelease` override this for dated platform releases.
        """
        return False

    def pinned_source_checksums(self):
        """Return a copy of upstream source checksums pinned on this genome.

        Returns
        -------
        dict of str to dict
            Mapping from source URL to pinned checksum receipt dictionary.
        """
        return {}

    def _annotation_source_paths(self):
        return [
            self._local_source_path(source)
            for source in self.annotation_sources().values()
        ]

    def required_local_files(self):
        """Return expected local filesystem paths for all configured source files.

        Returns
        -------
        list of str
            Expected local paths for reference DNA (if configured) and all
            configured annotation GTF and FASTA sources.
        """
        paths = []
        if self.requires_genome_fasta:
            paths.append(self._genome_fasta.expected_path)
        return paths + self._annotation_source_paths()

    def required_local_files_exist(self, empty_files_ok=False):
        """Check whether every configured source file is available locally.

        Parameters
        ----------
        empty_files_ok : bool, optional
            When ``True``, zero-byte files are treated as available rather
            than corrupt.

        Returns
        -------
        bool
            ``True`` if all configured local source files exist and pass
            availability inspection.
        """
        if self.requires_genome_fasta:
            try:
                if self.genome_fasta_path is None:
                    return False
            except OSError:
                return False
        return all(
            inspect_data_file(path, empty_files_ok).status == "available"
            for path in self.required_local_files()
        )

    def _inspect_annotation(self):
        sources = {
            role: self.download_cache.inspect(source)
            for role, source in self.annotation_sources().items()
        }
        indexes = {}
        inspect_index = _resolve_genome_attr(
            "_inspect_annotation_index",
            _DEFAULT_INSPECT_ANNOTATION_INDEX,
            inspect_annotation_index,
        )
        for role, path in zip(sources, self._annotation_index_paths()):
            options = {}
            if role == "gtf":
                options = {
                    "gtf_path": sources[role].path,
                    "source": self._gtf_path_or_url,
                }
            indexes[role + "_index"] = inspect_index(path, **options)
        return sources, indexes

    @staticmethod
    def _annotation_readiness(sources, indexes):
        if not sources:
            return None
        statuses = {file.status for file in sources.values()}
        if "inaccessible" in statuses:
            return "inaccessible"
        if "corrupt" in statuses:
            return "invalid"
        if "missing" in statuses:
            present = any(
                file.status != "missing"
                for file in list(sources.values()) + list(indexes.values())
            )
            return "incomplete" if present else "missing"
        return (
            "indexed"
            if all(file.status == "available" for file in indexes.values())
            else "not indexed"
        )

    def annotation_status(self):
        """Report offline readiness of annotation sources and indexes.

        Only reads the local cache; never downloads or creates files.

        Returns
        -------
        str or None
            ``None`` if no annotation is configured; otherwise one of
            ``"missing"``, ``"incomplete"`` (some files present), ``"invalid"``,
            ``"inaccessible"``, ``"not indexed"``, or ``"indexed"``.
        """
        return self._annotation_readiness(*self._inspect_annotation())

    def inspect_data(self, check_genome_fasta=False):
        """Offline inventory of configured sources and indexes.

        Return readiness and role-keyed datacache ``FileInspection`` objects.
        Never downloads, imports, builds indexes, creates directories or loads
        pickle contents. Availability checks regular, readable, nonempty files;
        SQLite completeness, local GTF identity, and reference-DNA fingerprints
        are also checked.
        ``verified`` is not inferred from an acquisition provenance receipt.
        """
        sources, indexes = self._inspect_annotation()
        annotation = self._annotation_readiness(sources, indexes)
        files = dict(sources, **indexes)
        dna = None
        if self.requires_genome_fasta:
            fasta = self._genome_fasta
            try:
                path = fasta.expected_path
            except OSError:
                # Resolving a local gzip source reads its header. Preserve the
                # original filesystem error as an inspection, not a CLI crash.
                path = fasta.source
            source = inspect_data_file(path)
            index = inspect_data_file(str(fasta.index_path))
            files["genome_fasta"] = source
            files["genome_fasta_index_state"] = inspect_data_file(
                str(fasta.index_state_path)
            )
            if source.status in ("corrupt", "inaccessible"):
                dna = "invalid" if source.status == "corrupt" else "inaccessible"
            else:
                try:
                    dna = fasta.status(check=check_genome_fasta)
                except OSError as error:
                    dna = "inaccessible"
                    files["genome_fasta"] = replace(
                        source, status="inaccessible", error=error
                    )
            if index.status == "available" and dna in ("needs index", "invalid index"):
                index = replace(
                    index,
                    status="corrupt",
                    error=FileValidationError(
                        index.path,
                        "stale or invalid reference-DNA index; rebuild the index",
                    ),
                )
            if dna == "indexed" and index.status != "available":
                dna = "needs index"
            files["genome_fasta_index"] = index
        return {
            "annotation": annotation,
            "reference_dna": dna,
            "installed": annotation in (None, "indexed") and dna in (None, "indexed"),
            "files": files,
        }

    def installed(self):
        """Whether every configured file is downloaded and indexed, so queries
        need no network access or setup.

        Includes reference DNA when it is configured. Only reads the cache:
        never downloads, copies, indexes, or creates files.
        """
        return self.inspect_data()["installed"]

    def download(self, overwrite=False, show_progress=False):
        """
        Download data files needed by this Genome instance.

        Parameters
        ----------
        overwrite : bool, optional
            Download files regardless whether local copy already exists.

        show_progress : bool, optional
            Display download progress bars.
        """
        if overwrite:
            # A legacy source may refresh into a URL-specific path. Discard
            # loaded readers, not files, so queries use the selected sources.
            self.close()
            self._init_lazy_fields()
        self._set_local_paths(
            download_if_missing=True, overwrite=overwrite, show_progress=show_progress
        )
        if self.requires_genome_fasta:
            self.download_genome_fasta(
                overwrite=overwrite, show_progress=show_progress
            )

    def index(self, overwrite=False, show_progress=False):
        """
        Assuming that all necessary data for this Genome has been downloaded,
        generate the GTF database and save efficient representation of
        FASTA sequence files.

        show_progress displays progress bars while the GTF is read, the database
        is filled, and sequence files are read.
        """
        # Another Genome may have rebuilt a shared index since this instance
        # memoized its genes, even when this call itself can reuse the index.
        self.clear_cache()
        if self.requires_gtf:
            if self._db is not None:
                with self._explain_download_failure():
                    self.gtf_path = self._get_gtf_path(
                        download_if_missing=True, show_progress=show_progress
                    )
            database = self.db
            database.connect_or_create(
                overwrite=overwrite, show_progress=show_progress
            )
        if self.requires_transcript_fasta:
            paths = self._get_transcript_fasta_paths(show_progress=show_progress)
            if (
                self._transcript_sequences is not None
                and self._transcript_sequences.fasta_paths != paths
            ):
                self._transcript_sequences = None
            self.transcript_sequences.index(
                overwrite=overwrite, show_progress=show_progress
            )
        if self.requires_protein_fasta:
            paths = self._get_protein_fasta_paths(show_progress=show_progress)
            if (
                self._protein_sequences is not None
                and self._protein_sequences.fasta_paths != paths
            ):
                self._protein_sequences = None
            self.protein_sequences.index(
                overwrite=overwrite, show_progress=show_progress
            )
        if self.requires_genome_fasta:
            self.index_genome_fasta(overwrite=overwrite, show_progress=show_progress)
            if self.requires_gtf and not self._genome_fasta.remote:
                coverage = self._genome_fasta.classify_contigs(self.contigs())
                warning_message = format_contig_coverage_warning(coverage)
                if warning_message is not None:
                    warnings.warn(warning_message, UserWarning, stacklevel=2)
                elif coverage["aliased"]:
                    examples = ", ".join(
                        "%s->%s" % (name, coverage["aliased"][name])
                        for name in sorted(coverage["aliased"])[:5]
                    )
                    logger.info(
                        "Local genome FASTA matches %d annotation contigs via naming "
                        "aliases (e.g. %s); matching names or aliases alone do not "
                        "verify assembly identity.",
                        len(coverage["aliased"]),
                        examples,
                    )

    @property
    def db(self):
        """Lazily constructed `Database` wrapper for this genome's GTF SQLite index.

        Ensures the configured GTF source is available locally before building
        the `Database` handle.

        Returns
        -------
        Database
            SQLite database handle for querying annotated features.

        Raises
        ------
        ValueError
            If no GTF source is configured or its local path cannot be resolved.
        """
        if not self.requires_gtf:
            raise ValueError("Missing GTF source for %s" % self)
        if self._db is None:
            # make sure GTF file exists locally
            # and populate self.gtf_path
            self._set_local_paths(
                download_if_missing=True,  ## if set at False the files are not downloaded in interactive python, works anyways via command line though
                overwrite=False,
            )
            if self.gtf_path is None:
                raise ValueError("Property 'gtf_path' of %s cannot be None" % self)

            # Database object turns the GTF dataframes into sqlite3 tables
            # and wraps them with methods like `query_one`
            database_cls = _resolve_genome_attr(
                "Database", _DEFAULT_DATABASE, Database
            )
            self._db = database_cls(
                gtf_path=self.gtf_path,
                source=self._gtf_path_or_url,
                install_string=self.install_string(),
                cache_directory_path=self.download_cache.cache_directory_path,
                restrict_gtf_columns={
                    "seqname",
                    "source",
                    "feature",
                    "start",
                    "end",
                    "strand",
                    "gene_id",
                    "gene_version",
                    "gene_name",
                    "gene_biotype",
                    "transcript_id",
                    "transcript_version",
                    "transcript_name",
                    "transcript_biotype",
                    "transcript_support_level",
                    "exon_number",
                    "exon_id",
                    "exon_version",
                    "ccds_id",
                    "tag",
                    "protein_id",
                    "protein_version",
                    "transl_table",
                    "translation_table",
                },
                # excluding 'UTR' and 'Selenocysteine'
                restrict_gtf_features={
                    "gene",
                    "transcript",
                    "exon",
                    "CDS",
                    "start_codon",
                    "stop_codon",
                },
            )
        return self._db

    @property
    def protein_sequences(self):
        """Lazily loaded `SequenceData` for this genome's protein FASTA files.

        Returns
        -------
        SequenceData
            Sequence dictionary mapping protein IDs to amino acid sequences.

        Raises
        ------
        ValueError
            If no protein FASTA source is configured.
        MissingGenomeDataFile
            Subclass of `ValueError` raised if a configured protein FASTA file
            is not available locally.
        """
        if self._protein_sequences is None:
            if not self.requires_protein_fasta:
                raise ValueError("Missing protein FASTA source for %s" % self)
            # make sure protein FASTA file exists locally
            # and populate self.protein_fasta_paths
            self._set_local_paths(download_if_missing=False, overwrite=False)
            if self.protein_fasta_paths is None:
                raise ValueError(
                    "Property 'protein_fasta_paths' of %s cannot be None" % self
                )
            sequence_data_cls = _resolve_genome_attr(
                "SequenceData", _DEFAULT_SEQUENCE_DATA, SequenceData
            )
            self._protein_sequences = sequence_data_cls(
                fasta_paths=self.protein_fasta_paths,
                cache_directory_path=self.download_cache.cache_directory_path,
                sources=self._protein_fasta_paths_or_urls,
            )
        return self._protein_sequences

    @property
    def transcript_sequences(self):
        """Lazily loaded `SequenceData` for this genome's transcript FASTA files.

        Returns
        -------
        SequenceData
            Sequence dictionary mapping transcript IDs to cDNA/ncRNA sequences.

        Raises
        ------
        ValueError
            If no transcript FASTA source is configured.
        MissingGenomeDataFile
            Subclass of `ValueError` raised if a configured transcript FASTA
            file is not available locally.
        """
        if self._transcript_sequences is None:
            if not self.requires_transcript_fasta:
                raise ValueError("Missing transcript FASTA source for %s" % self)
            # make sure transcript FASTA file exists locally
            # and populate self.transcript_fasta_paths
            self._set_local_paths(download_if_missing=False, overwrite=False)
            if self.transcript_fasta_paths is None:
                raise ValueError(
                    "Property 'transcript_fasta_paths' of %s cannot be None" % (self,)
                )
            sequence_data_cls = _resolve_genome_attr(
                "SequenceData", _DEFAULT_SEQUENCE_DATA, SequenceData
            )
            self._transcript_sequences = sequence_data_cls(
                fasta_paths=self.transcript_fasta_paths,
                cache_directory_path=self.download_cache.cache_directory_path,
                sources=self._transcript_fasta_paths_or_urls,
            )
        return self._transcript_sequences

    def install_string(self):
        """
        Add every missing file to the install string shown to the user
        in an error message.
        """
        args = [
            "--reference-name",
            self.reference_name,
            "--annotation-name",
            self.annotation_name,
        ]
        if self.annotation_version:
            args.extend(["--annotation-version", str(self.annotation_version)])
        if self.requires_gtf:
            args.append("--gtf")
            args.append('"%s"' % self._gtf_path_or_url)
        if self.requires_protein_fasta:
            args += [
                '--protein-fasta "%s"' % path
                for path in self._protein_fasta_paths_or_urls
            ]
        if self.requires_transcript_fasta:
            args += [
                '--transcript-fasta "%s"' % path
                for path in self._transcript_fasta_paths_or_urls
            ]
        if self.requires_genome_fasta:
            args += ['--genome-fasta-path "%s"' % self._genome_fasta_path_or_url]
        return "pyensembl install %s" % " ".join(args)

    def genome_fasta_install_string(self):
        """Command that installs only this genome's reference DNA."""
        return self.install_string() + " --only-genome-fasta"

    def _index_file_paths(self):
        """Locate indexes without resolving or loading their source files."""
        # Include persisted DNA indexes even when this instance did not opt in.
        # Only our cache is searched; attached user files are never removed.
        genome_fasta_indexes = (
            Path(self.download_cache.cache_directory_path) / "genome_fasta"
        ).glob("*/sequence.fa.fai")
        paths = [
            str(path) for path in genome_fasta_indexes
        ] + self._annotation_index_paths()
        for source in (
            self._transcript_fasta_paths_or_urls + self._protein_fasta_paths_or_urls
        ):
            cache = self.download_cache
            indexes = fasta_index_files(
                self._local_source_path(source), cache.cache_directory_path, source
            )
            if (
                not indexes
                and cache.copy_local_files_to_cache
                and not cache.is_url_format(source)
            ):
                # A legacy copied FASTA may be gone while its old index remains.
                indexes = fasta_index_files(
                    cache.cache_path(source, legacy=True),
                    cache.cache_directory_path,
                    source,
                )
            paths.extend(indexes)
        return list(dict.fromkeys(paths))

    def _annotation_index_paths(self):
        """Current indexes, identifying attached local FASTAs by their bytes."""
        cache = self.download_cache

        paths = []
        if self.requires_gtf:
            if self._db is not None:
                paths.append(self._db.local_db_path)
            else:
                filename = annotation_db_filename(
                    self._local_source_path(self._gtf_path_or_url),
                    self._gtf_path_or_url,
                )
                paths.append(join(cache.cache_directory_path, filename))
        for source in (
            self._transcript_fasta_paths_or_urls + self._protein_fasta_paths_or_urls
        ):
            local = self._local_source_path(source)
            # A changed original means its copied FASTA needs refreshing first.
            content = local
            if (
                cache.copy_local_files_to_cache
                and isfile(source)
                and (
                    not isfile(local)
                    or not same_file_bytes(source, local, cache.decompress_on_download)
                )
            ):
                content = source
            paths.append(
                fasta_index_path(
                    local,
                    cache.cache_directory_path,
                    source,
                    content_path=content,
                )
            )
        return paths

    def delete_index_files(self):
        """Delete SQLite and FASTA indexes, preserving source files.

        Missing sources and indexes are allowed; nothing is downloaded or
        copied. Return ``(path, size_in_bytes)`` pairs for the removed files.
        """
        self.clear_cache()
        self.close()
        deleted = []
        for path in self._index_file_paths():
            if lexists(path):
                size = lstat(path).st_size
                remove(path)
                deleted.append((path, size))
        return deleted
