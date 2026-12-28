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

"""
Contains the Genome class, with its accessors and wrappers around an
arbitrary genomic annotation database.
"""

from copy import deepcopy
import json
import os
from numbers import Integral

from serializable import Serializable

from ._genome_files import GenomeFilesMixin, inspect_annotation_index
from ._genome_queries import GenomeQueryMixin, parse_transcript_support_level
from .annotation_genetic_code import AnnotationGeneticCodes
from .database import Database as Database
from .download_cache import DownloadCache
from .genetic_code import genetic_code, resolve_reference_metadata
from .genome_fasta import GenomeFasta, MissingGenomeFastaError
from .normalization import normalize_strand
from .sequence_data import SequenceData as SequenceData
from .species import Species, check_species_object
from .transcript_tags import AnnotationTranscriptTags, parse_transcript_tags


# Compatibility aliases for callers or tests importing or monkeypatching
# these helpers and classes from pyensembl.genome.
_inspect_annotation_index = inspect_annotation_index
_parse_transcript_support_level = parse_transcript_support_level


def _check_assembly_accession(value):
    if value is None:
        return None
    if not isinstance(value, str):
        raise TypeError("assembly_accession must be a string or None")
    value = value.strip()
    if not value:
        raise ValueError("assembly_accession must not be empty")
    return value


# IUPAC complements, preserving case so soft masking survives.
_COMPLEMENT = str.maketrans(
    "ACGTRYKMBVDHNSWacgtrykmbvdhnsw", "TGCAYRMKVBHDNSWtgcayrmkvbhdnsw"
)


def _fasta_sources(paths):
    """Copy caller-owned sources and keep only JSON-safe path strings."""
    if paths is None:
        return []
    if isinstance(paths, (str, bytes, os.PathLike)):
        paths = [paths]
    return [os.fsdecode(path) for path in paths]


class Genome(GenomeQueryMixin, GenomeFilesMixin, Serializable):
    """
    Bundles together the genomic annotation and sequence data associated with
    a particular genomic database source (e.g. a single Ensembl release) and
    provides a wide variety of helper methods for accessing this data.
    """

    def __init__(
        self,
        reference_name,
        annotation_name,
        annotation_version=None,
        gtf_path_or_url=None,
        transcript_fasta_paths_or_urls=None,
        protein_fasta_paths_or_urls=None,
        decompress_on_download=False,
        copy_local_files_to_cache=False,
        cache_directory_path=None,
        genome_fasta_path_or_url=None,
        reference_metadata=None,
        species=None,
        assembly_accession=None,
    ):
        """
        Parameters
        ----------
        reference_name : str
            Name of genome assembly which annotations in GTF are aligned against
            (and from which sequence data is drawn)

        annotation_name : str
            Name of annotation source (e.g. "Ensembl)

        annotation_version : int or str
            Version of annotation database (e.g. 75)

        gtf_path_or_url : str or Path
            Path or URL of GTF file

        transcript_fasta_paths_or_urls : str, Path or sequence of either
            One or more paths or URLs of FASTA files containing transcript sequences

        protein_fasta_paths_or_urls : str, Path or sequence of either
            One or more paths or URLs of FASTA files containing protein sequences

        decompress_on_download : bool
            If remote file is compressed, decompress the local copy?

        copy_local_files_to_cache : bool
            If genome data file is local use it directly or copy to cache first?

        cache_directory_path : str or Path, optional
            Relative directories are resolved at construction. The location is
            by default inferred from reference name, annotation name,
            annotation version, and global cache dir for pyensembl.

        genome_fasta_path_or_url : str or Path, optional
            Combined reference DNA FASTA. Supports plain or gzip input;
            indexes and decompressed copies are stored in the cache.

        reference_metadata : dict, optional
            Taxon identity, compartment translation tables and contig
            compartments. Inferred offline when possible and preserved on
            serialization; independent of source URLs and cache paths.

        species : Species or str, optional
            Species for this genome (e.g. ``"human"`` or ``pyensembl.human``).
            Inferred from ``reference_name`` when known and omitted; preserved
            on serialization and passed to reference genetic-code resolution.

        assembly_accession : str, optional
            Versioned assembly accession (e.g. ``"GCA_009914755.4"``), or None.
            Preserved on serialization.
        """
        self.reference_name = reference_name
        self.annotation_name = annotation_name
        self.annotation_version = annotation_version
        self.decompress_on_download = decompress_on_download
        self.copy_local_files_to_cache = copy_local_files_to_cache
        self._gtf_path_or_url = os.fsdecode(gtf_path_or_url) if gtf_path_or_url is not None else None
        self._transcript_fasta_paths_or_urls = _fasta_sources(transcript_fasta_paths_or_urls)
        self._protein_fasta_paths_or_urls = _fasta_sources(protein_fasta_paths_or_urls)
        if species is not None:
            self.species = check_species_object(species)
        elif "species" not in self.__dict__:
            self.species = Species.get_by_reference_name(reference_name)
        self._assembly_accession = _check_assembly_accession(assembly_accession)
        self._reference_metadata = self._resolve_reference_metadata(reference_metadata)
        # Public access returns copies, so this pinned identity is immutable.
        # Compute it once: genes/transcripts hash their genome frequently.
        self._reference_metadata_key = json.dumps(
            self._reference_metadata, sort_keys=True
        )

        self.download_cache = DownloadCache(
            reference_name=self.reference_name,
            annotation_name=self.annotation_name,
            annotation_version=self.annotation_version,
            decompress_on_download=self.decompress_on_download,
            copy_local_files_to_cache=self.copy_local_files_to_cache,
            install_string_function=self.install_string,
            cache_directory_path=cache_directory_path,
        )
        # Serialize explicit directories only. Defaults follow the receiving
        # machine's cache configuration.
        self.cache_directory_path = (
            self.download_cache.cache_directory_path if cache_directory_path else None
        )
        self._genome_fasta = (
            self._make_genome_fasta(genome_fasta_path_or_url)
            if genome_fasta_path_or_url is not None
            else None
        )
        self._genome_fasta_path_or_url = (
            self._genome_fasta.source if self._genome_fasta is not None else None
        )
        self._init_lazy_fields()

    def _resolve_reference_metadata(self, value):
        return resolve_reference_metadata(
            value,
            species=self.species,
            reference_name=self.reference_name,
        )

    @property
    def assembly_accession(self):
        """Versioned assembly accession (e.g. ``GCA_009914755.4``), or None."""
        return self._assembly_accession

    @assembly_accession.setter
    def assembly_accession(self, value):
        self._assembly_accession = _check_assembly_accession(value)

    @property
    def reference_metadata(self):
        """Copy of the pinned taxonomy, genetic-code and provenance record."""
        return deepcopy(self._reference_metadata)

    @property
    def taxon_id(self):
        """NCBI taxon of the reference, including a strain when known."""
        return self._reference_metadata["taxon_id"]

    @property
    def species_taxon_id(self):
        """NCBI species ancestor of the reference taxon, or None."""
        return self._reference_metadata["species_taxon_id"]

    @property
    def nuclear_translation_table(self):
        """Reference nuclear NCBI translation-table ID, or None."""
        return self._reference_metadata["translation_tables"]["nuclear"]

    @property
    def mitochondrial_translation_table(self):
        """Reference mitochondrial NCBI translation-table ID, or None."""
        return self._reference_metadata["translation_tables"]["mitochondrial"]

    @property
    def plastid_translation_table(self):
        """Reference plastid NCBI translation-table ID, or None."""
        return self._reference_metadata["translation_tables"]["plastid"]

    @property
    def contig_compartments(self):
        """Copy of explicitly supplied contig-to-compartment assignments."""
        return dict(self._reference_metadata["contig_compartments"])

    def genetic_code(self, contig=None, *, compartment=None):
        """Resolve a reference default offline, with provenance or a reason
        it is unknown. An omitted or unrecognized contig uses the species'
        nuclear table unless a compartment is explicitly supplied.
        Transcript annotation declarations take precedence;
        use ``transcript.genetic_code`` when working with a transcript.
        """
        return genetic_code(self._reference_metadata, contig, compartment=compartment)

    def source_translation_table(self, transcript_id):
        """Return the NCBI translation table declared in the GTF for a transcript.

        Reads installed annotation data only; never downloads or modifies an
        existing index.

        Parameters
        ----------
        transcript_id : str
            Transcript identifier whose GTF/CDS rows are inspected for
            ``transl_table`` or ``translation_table`` attributes.

        Returns
        -------
        int or None
            Declared NCBI translation-table ID, or ``None`` if no GTF is
            configured or the transcript carries no declaration.
        """
        if not self.requires_gtf:
            return None
        path = self._local_source_path(self._gtf_path_or_url)
        if (
            self._annotation_genetic_codes is None
            or self._annotation_genetic_codes.path != path
        ):
            self._annotation_genetic_codes = AnnotationGeneticCodes(
                path,
                self._gtf_path_or_url,
                self.download_cache.cache_directory_path,
            )
        return self._annotation_genetic_codes.get(transcript_id)

    def transcript_tags(self, transcript_id):
        """Return GTF ``tag`` values attached to ``transcript_id``.

        Reads from the SQLite ``transcript`` table when the ``tag`` column is
        present, and falls back to streaming the installed GTF without
        rebuilding or modifying pre-existing indexes. Never downloads files.

        Parameters
        ----------
        transcript_id : str
            Transcript identifier (e.g. ``"ENST00000368474"``).

        Returns
        -------
        frozenset of str
            Distinct GTF tag names for this transcript, or an empty
            ``frozenset`` when absent or unavailable.
        """
        if not self.requires_gtf:
            return frozenset()
        if self._db is not None:
            try:
                if self._db.column_exists("transcript", "tag"):
                    result = self._db.query_one(
                        select_column_names=["tag"],
                        filter_column="transcript_id",
                        filter_value=transcript_id,
                        feature="transcript",
                        distinct=True,
                    )
                    return parse_transcript_tags(result[0]) if result else frozenset()
            except ValueError:
                pass
        path = self._local_source_path(self._gtf_path_or_url)
        if (
            self._annotation_transcript_tags is None
            or self._annotation_transcript_tags.path != path
        ):
            self._annotation_transcript_tags = AnnotationTranscriptTags(
                path,
                self._gtf_path_or_url,
                self.download_cache.cache_directory_path,
            )
        return self._annotation_transcript_tags.get(transcript_id)

    def upgrade_index(self) -> bool:
        """Upgrade annotation SQLite metadata columns and legacy FASTA caches in place (#593, #605).

        Adds missing metadata columns (``tag``, ``transl_table``) to an existing
        writable schema-3 GTF SQLite index from one streaming GTF scan, and
        converts legacy ``.json.gz`` / ``.pickle`` FASTA caches into canonical
        on-demand ``.seq.sqlite`` indexes so spawned workers avoid loading full
        sequence dictionaries into RAM.

        Returns
        -------
        bool
            ``True`` if the GTF database or any FASTA index was upgraded,
            ``False`` if all indexes were already current.
        """
        upgraded = False
        if self.requires_gtf:
            if self.db.upgrade_metadata_columns():
                self._annotation_genetic_codes = None
                self._annotation_transcript_tags = None
                upgraded = True
        if self.requires_transcript_fasta:
            if self.transcript_sequences.upgrade_index():
                upgraded = True
        if self.requires_protein_fasta:
            if self.protein_sequences.upgrade_index():
                upgraded = True
        return upgraded

    def _make_genome_fasta(self, source):
        """Storage for this genome's reference DNA; subclasses may share it."""
        return GenomeFasta(
            source,
            self.download_cache.cache_directory_path,
            install_string_function=self.genome_fasta_install_string,
        )

    @property
    def requires_genome_fasta(self):
        """Whether this genome is configured with a reference DNA FASTA source."""
        return self._genome_fasta is not None

    @property
    def genome_fasta_path(self):
        """Existing uncompressed DNA path, or None; never downloads data."""
        return (
            self._genome_fasta.installed_path if self._genome_fasta is not None else None
        )

    def genome_fasta_status(self, check=False):
        """Return the readiness status of configured reference DNA, or ``None``.

        Parameters
        ----------
        check : bool, optional
            When ``True``, verify that the FASTA index opens and matches
            sequence lengths on disk.

        Returns
        -------
        str or None
            ``None`` if no reference DNA is configured; otherwise one of
            ``"indexed"``, ``"needs index"``, ``"invalid index"``, or
            ``"missing"``.
        """
        if self._genome_fasta is None:
            return None
        return self._genome_fasta.status(check=check)

    @property
    def fasta(self):
        """Lazy pyfaidx reader, or None when reference DNA is unconfigured
        or not installed.

        The reader uses zero-based, half-open slices. Prefer ``sequence`` for
        PyEnsembl's one-based, inclusive coordinates and for errors explaining
        missing DNA. This property never downloads missing remote data, but
        the first access may decompress a local gzip file and build its index.
        """
        if self._genome_fasta is None:
            return None
        try:
            return self._genome_fasta.open()
        except MissingGenomeFastaError:
            return None

    def _genome_fasta_setup_hint(self):
        return "Pass genome_fasta_path_or_url to Genome."

    def _require_genome_fasta(self):
        if self._genome_fasta is None:
            raise MissingGenomeFastaError(
                "No reference DNA configured for %s. %s"
                % (self, self._genome_fasta_setup_hint())
            )
        return self._genome_fasta

    def download_genome_fasta(self, overwrite=False, show_progress=False):
        """Download only configured reference DNA, leaving annotation files alone.

        show_progress displays progress bars for the download and decompression.
        """
        genome_fasta = self._require_genome_fasta()
        with self._explain_download_failure():
            genome_fasta.prepare(
                download=True, overwrite=overwrite, show_progress=show_progress
            )
        genome_fasta.remember()

    def index_genome_fasta(self, overwrite=False, show_progress=False):
        """Index configured local DNA without downloading other genome data."""
        genome_fasta = self._require_genome_fasta()
        genome_fasta.open(overwrite=overwrite, show_progress=show_progress)
        genome_fasta.remember()

    def sequence(self, contig, start, end, mask="upper", *, strand="+"):
        """Return DNA using one-based, inclusive coordinates.

        Contigs may be named as in the FASTA or as pyensembl reports them
        (e.g. ``gene.contig``). ``strand="-"`` returns the reverse complement,
        so ``sequence(t.contig, t.start, t.end, strand=t.strand)`` reads a
        transcript's locus 5' to 3'. Invalid intervals and absent contigs raise
        ValueError; unconfigured or uninstalled DNA raises
        MissingGenomeFastaError. Use mask='raw' to preserve soft masking.
        """
        if mask not in ("upper", "raw"):
            raise ValueError("mask must be 'upper' or 'raw'")
        if isinstance(strand, bool):
            raise ValueError("Invalid strand: %s" % (strand,))
        strand = normalize_strand(strand)
        if any(isinstance(x, bool) or not isinstance(x, Integral) for x in (start, end)):
            raise ValueError("Genome sequence coordinates must be integers")
        if start < 1 or end < start:
            raise ValueError("Genome sequence requires 1 <= start <= end")
        genome_fasta = self._require_genome_fasta()
        record = genome_fasta.record(contig)
        if record is None:
            similar = genome_fasta.similar_names(contig)[:3]
            hint = (
                " (did you mean %s?)" % " or ".join(repr(name) for name in similar)
                if similar
                else ""
            )
            raise ValueError(
                "Contig %r is absent from genome FASTA %s%s"
                % (contig, self._genome_fasta_path_or_url, hint)
            )
        if end > len(record):
            raise ValueError(
                "End %d exceeds contig %s length %d" % (end, contig, len(record))
            )
        bases = record[int(start) - 1 : int(end)].seq
        if strand == "-":
            bases = bases.translate(_COMPLEMENT)[::-1]
        return bases.upper() if mask == "upper" else bases

    def to_dict(self):
        """
        Returns a dictionary of the essential fields of this Genome.
        """
        return dict(
            reference_name=self.reference_name,
            annotation_name=self.annotation_name,
            annotation_version=self.annotation_version,
            gtf_path_or_url=self._gtf_path_or_url,
            transcript_fasta_paths_or_urls=list(self._transcript_fasta_paths_or_urls),
            protein_fasta_paths_or_urls=list(self._protein_fasta_paths_or_urls),
            decompress_on_download=self.decompress_on_download,
            copy_local_files_to_cache=self.copy_local_files_to_cache,
            cache_directory_path=self.cache_directory_path,
            genome_fasta_path_or_url=self._genome_fasta_path_or_url,
            reference_metadata=self.reference_metadata,
            species=self.species.latin_name if self.species is not None else None,
            assembly_accession=self.assembly_accession,
        )

    def __str__(self):
        transcript_fasta_paths_or_urls = (
            ",".join(self._transcript_fasta_paths_or_urls)
            if self._transcript_fasta_paths_or_urls is not None
            else None
        )
        protein_fasta_paths_or_urls = (
            ",".join(self._protein_fasta_paths_or_urls)
            if self._protein_fasta_paths_or_urls is not None
            else None
        )
        return (
            "Genome(reference_name=%s, "
            "annotation_name=%s, "
            "annotation_version=%s, "
            "gtf_path_or_url=%s, "
            "transcript_fasta_paths_or_urls=%s, "
            "protein_fasta_paths_or_urls=%s)"
            % (
                self.reference_name,
                self.annotation_name,
                self.annotation_version,
                self._gtf_path_or_url,
                transcript_fasta_paths_or_urls,
                protein_fasta_paths_or_urls,
            )
        )

    def __repr__(self):
        return str(self)

    def _fields(self):
        # Reference DNA is an attached resource, not annotation identity:
        # genes and transcripts compare equal with or without it.
        return (
            self.reference_name,
            self.annotation_name,
            self.annotation_version,
            self._gtf_path_or_url,
            tuple(self._protein_fasta_paths_or_urls),
            tuple(self._transcript_fasta_paths_or_urls),
            self._reference_metadata_key,
            self.species,
            self.assembly_accession,
        )

    def __eq__(self, other):
        return type(self) is type(other) and self._fields() == other._fields()

    def __hash__(self):
        return hash(self._fields())

    def clear_cache(self):
        """Clear values cached in memory without deleting index files."""
        self._genes.clear()
        self._transcripts.clear()
        self._exons.clear()
        self._transcript_to_gene_map = None
        self._annotation_genetic_codes = None
        self._annotation_transcript_tags = None
        if self._db is not None:
            self._db.clear_cache()
        if self._transcript_sequences is not None:
            self._transcript_sequences.clear_cache()
        if self._protein_sequences is not None:
            self._protein_sequences.clear_cache()
        if self._genome_fasta is not None:
            # Readers returned by .fasta remain usable by their holders.
            self._genome_fasta.clear_cache()

    def close(self):
        """Close resources opened by this genome."""
        if self._db is not None:
            self._db.close()
        if self._transcript_sequences is not None:
            self._transcript_sequences.close()
        if self._protein_sequences is not None:
            self._protein_sequences.close()
        if self._genome_fasta is not None:
            self._genome_fasta.close()

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_value, traceback):
        self.close()
