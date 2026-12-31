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

"""Indexed access to transcript and protein FASTA sequence dictionaries."""

from collections import Counter
from collections.abc import Mapping
import logging
from os.path import abspath, exists, split
from pathlib import Path
import weakref

from datacache import FileValidationError

from .fasta import FastaParser, parse_fasta_dictionary
from .fasta_cache import (  # noqa: F401
    FASTA_INDEX_SUFFIX,
    FastaDictionaryCache,
    FastaSequenceIndex,
    LEGACY_FASTA_INDEX_SUFFIX,
    LEGACY_JSON_FASTA_INDEX_SUFFIX,
    cached_dictionary_lost_versions,
    fasta_index_files,
    fasta_index_path,
    is_complete_fasta_index,
    save_fasta_index,
    scan_json_fasta_lengths,
)
from .versioned_ids import format_versioned_id, match_version, split_versioned_id


logger = logging.getLogger(__name__)
_DEFAULT_PARSE_FASTA_DICTIONARY = parse_fasta_dictionary


def lookup_sequence_with_version_fallback(sequence_data, identifier, version=None):
    """
    Look up ``identifier`` in ``sequence_data``, tolerating ENS ``.N``
    version-suffix mismatches in either direction. ``version``, the version
    the GTF records for a bare ``identifier``, is preferred when the FASTA
    has that record.

    Both Ensembl and GENCODE work with versioned IDs (e.g.
    ``ENSP00000123456.3``); the two formats just split that information
    differently. Ensembl GTFs keep the bare ID in ``protein_id`` /
    ``transcript_id`` and put the version in a separate ``*_version``
    attribute, while GENCODE GTFs embed the version directly in the ID
    attribute. Whichever convention the FASTA on disk used, the
    sequence index keys on the form that header carried — so either
    a versioned or a bare caller-supplied ID may need a fallback.

    Resolution order:
      1. literal lookup of ``identifier`` (with ``version`` preferred when given)
      2. if ``identifier`` is a versioned ENS ID, strip ``.N`` and retry
         (handles caller-supplied versioned ID against a bare FASTA)
      3. consult ``sequence_data.preferred_versioned_id`` (or legacy
         ``_stripped_index``) for a versioned alias of a bare caller-supplied ID
         (handles bare ID against a versioned FASTA, the GENCODE case)
      4. None

    Non-Ensembl IDs (e.g. TAIR ``AT1G01010.1`` where ``.N`` is an
    isoform suffix, not a version) skip step (2): stripping there is
    semantically wrong.

    Use this for IDs the annotation itself stores (object properties such
    as ``Transcript.sequence``). IDs from callers go through
    :meth:`SequenceData.stored_id`, which checks a supplied version.
    """
    if not identifier:
        return None
    if version is not None:
        sequence = sequence_data.get(format_versioned_id(identifier, version))
        if sequence is not None:
            return sequence
    sequence = sequence_data.get(identifier)
    if sequence is not None:
        return sequence
    if identifier.startswith("ENS") and "." in identifier:
        bare, parsed_version = split_versioned_id(identifier)
        if parsed_version is not None:
            sequence = sequence_data.get(bare)
            if sequence is not None:
                return sequence
    preferred = getattr(sequence_data, "preferred_versioned_id", None)
    if callable(preferred):
        versioned = preferred(identifier)
        if versioned is not None:
            return sequence_data.get(versioned)
    else:
        stripped_index = getattr(sequence_data, "_stripped_index", None)
        if stripped_index is not None:
            versioned = stripped_index.get(identifier)
            if versioned is not None:
                return sequence_data.get(versioned)
    return None


def lookup_sequence_length_with_version_fallback(
    sequence_data, identifier, version=None
):
    """
    Look up the character length of ``identifier`` in ``sequence_data`` using
    the same version-fallback resolution as
    :func:`lookup_sequence_with_version_fallback`, without materializing full
    sequence dictionaries in memory when ``sequence_data`` supports
    :meth:`SequenceData.sequence_length`.
    """
    if not identifier:
        return None
    get_length = getattr(sequence_data, "sequence_length", None)
    if not callable(get_length):
        sequence = lookup_sequence_with_version_fallback(
            sequence_data, identifier, version=version
        )
        return None if sequence is None else len(sequence)
    if version is not None:
        length = get_length(format_versioned_id(identifier, version))
        if length is not None:
            return length
    length = get_length(identifier)
    if length is not None:
        return length
    if identifier.startswith("ENS") and "." in identifier:
        bare, parsed_version = split_versioned_id(identifier)
        if parsed_version is not None:
            length = get_length(bare)
            if length is not None:
                return length
    preferred = getattr(sequence_data, "preferred_versioned_id", None)
    if callable(preferred):
        versioned = preferred(identifier)
        if versioned is not None:
            return get_length(versioned)
    else:
        stripped_index = getattr(sequence_data, "_stripped_index", None)
        if stripped_index is not None:
            versioned = stripped_index.get(identifier)
            if versioned is not None:
                return get_length(versioned)
    return None


class BareIdIndexView(Mapping):
    """Read-only bare-ID -> preferred-versioned-ID mapping backed by SQLite indexes."""

    def __init__(self, sequence_data):
        self._sequence_data_ref = weakref.ref(sequence_data)

    def _owner(self):
        owner = self._sequence_data_ref()
        if owner is None:
            raise ReferenceError("SequenceData instance has been garbage collected")
        return owner

    def __getitem__(self, bare_id):
        resolved = self._owner().preferred_versioned_id(bare_id)
        if resolved is None:
            raise KeyError(bare_id)
        return resolved

    def __contains__(self, bare_id):
        return (
            isinstance(bare_id, str)
            and self._owner().preferred_versioned_id(bare_id) is not None
        )

    def _all_bare_ids(self):
        bare_ids = set()
        for _, idx in self._owner()._sequence_indexes or ():
            rows = idx._connect().execute(
                "SELECT DISTINCT bare_id FROM entries WHERE bare_id IS NOT NULL"
            ).fetchall()
            bare_ids.update(row[0] for row in rows)
        return bare_ids

    def __bool__(self):
        for _, idx in self._owner()._sequence_indexes or ():
            row = idx._connect().execute(
                "SELECT 1 FROM entries WHERE bare_id IS NOT NULL LIMIT 1"
            ).fetchone()
            if row is not None:
                return True
        return False

    def __iter__(self):
        return iter(self._all_bare_ids())

    def __len__(self):
        return len(self._all_bare_ids())


class SequenceData:
    """
    Container for reference nucleotide and amino acid sequences.

    Backed by on-demand block-compressed SQLite sequence indexes
    (``.seq.sqlite``) with bounded LRU caching so point lookups and
    sequence-length checks avoid loading full transcriptome/proteome
    dictionaries into memory. Accessing :attr:`fasta_dictionary` materializes
    the full ``dict[str, str]`` on demand.
    """

    def __init__(self, fasta_paths, cache_directory_path=None, *, sources=None):
        if type(fasta_paths) is str:
            fasta_paths = [fasta_paths]

        self.fasta_paths = [abspath(path) for path in fasta_paths]
        self.sources = list(sources) if sources is not None else self.fasta_paths
        if len(self.sources) != len(self.fasta_paths):
            raise ValueError("Expected one source for each FASTA path")
        self.fasta_directory_paths = [split(path)[0] for path in self.fasta_paths]
        self.fasta_filenames = [split(path)[1] for path in self.fasta_paths]
        if cache_directory_path:
            self.cache_directory_paths = [cache_directory_path] * len(self.fasta_paths)
        else:
            self.cache_directory_paths = self.fasta_directory_paths
        for path in self.fasta_paths:
            if not exists(path):
                raise ValueError("Couldn't find FASTA file %s" % (path,))
        self._cache_helpers = {}
        self.fasta_dictionary_index_paths = []
        self._init_lazy_fields()
        self._refresh_index_paths()

    @property
    def fasta_dictionary_pickle_paths(self):
        """Backwards-compatible alias for :attr:`fasta_dictionary_index_paths`."""
        return self.fasta_dictionary_index_paths

    def _cache_for(self, directory):
        cache = self._cache_helpers.get(directory)
        if cache is None:
            cache = FastaDictionaryCache(directory)
            self._cache_helpers[directory] = cache
        return cache

    def _refresh_index_paths(self):
        paths = [
            self._cache_for(directory).index_path(path, source)
            for path, directory, source in zip(
                self.fasta_paths,
                self.cache_directory_paths,
                getattr(self, "sources", self.fasta_paths),
            )
        ]
        if paths != self.fasta_dictionary_index_paths:
            self._close_sequence_indexes()
            self.fasta_dictionary_index_paths = paths
            self.fasta_dictionary_filenames = [Path(path).name for path in paths]
            self._init_lazy_fields()

    def _close_sequence_indexes(self):
        indexes = getattr(self, "_sequence_indexes", None)
        if indexes:
            for _, index in indexes:
                index.close()
        self._sequence_indexes = None

    def _init_lazy_fields(self):
        self._fasta_dictionary = None
        self._sequence_indexes = None
        self._sequence_lengths = None
        self._fasta_keys = None
        # Maps a bare ENS ID -> the versioned form actually keyed in
        # _fasta_dictionary / _sequence_lengths, so callers passing the
        # unversioned form can still resolve to a versioned FASTA entry.
        self._stripped_index = None
        # Maps a sequence identifier -> the integer version suffix the
        # FASTA header carried, or absent for headers without a version.
        self._versions = None
        # Maps a bare ENS ID with several versioned FASTA entries -> all of
        # them, so a bare lookup can report the ambiguity.
        self._version_conflicts = None
        # Tracks first source FASTA path per sequence ID so cross-file conflicts
        # report both source paths (#583). Single-FASTA loads store only
        # _first_source_path to avoid a duplicate 200k-entry dict.
        self._sequence_sources = None
        self._first_source_path = None

    def clear_cache(self):
        """Clear parsed sequence data and bounded caches held in memory."""
        self._close_sequence_indexes()
        self._init_lazy_fields()

    def close(self):
        """Close open SQLite sequence indexes and clear in-memory caches."""
        self.clear_cache()

    def delete_index_files(self):
        """Delete cached FASTA indexes while preserving source files."""
        self.clear_cache()
        for fasta_path, directory, source in zip(
            self.fasta_paths,
            self.cache_directory_paths,
            getattr(self, "sources", self.fasta_paths),
        ):
            self._cache_for(directory).delete(fasta_path, source)
        self._refresh_index_paths()

    def __str__(self):
        return "SequenceData(fasta_paths=%s)" % (self.fasta_paths,)

    def __repr__(self):
        return str(self)

    def __contains__(self, sequence_id):
        mode = self._ensure_ready(need_sequences=False)
        if mode == "sqlite":
            indexes = self._sequence_indexes or ()
            return any(sequence_id in idx for _, idx in indexes)
        if mode == "lengths":
            lengths = self._sequence_lengths or {}
            return sequence_id in lengths
        fasta_dict = self._fasta_dictionary or {}
        if self._fasta_keys is None:
            self._fasta_keys = set(fasta_dict.keys())
        return sequence_id in self._fasta_keys

    def __eq__(self, other):
        # test to see if self.fasta_paths and other.fasta_paths contain
        # the same list of paths, regardless of order
        return (type(self) is type(other)) and Counter(
            self.fasta_paths
        ) == Counter(other.fasta_paths)

    def __hash__(self):
        # Match equality: ignore path order but retain duplicate counts.
        return hash(tuple(sorted(self.fasta_paths)))

    def _record_version_metadata(self, identifiers):
        if not isinstance(self._stripped_index, dict):
            self._stripped_index = {}
        if self._versions is None:
            self._versions = {}
        if self._version_conflicts is None:
            self._version_conflicts = {}

        stripped_index = self._stripped_index
        versions = self._versions
        version_conflicts = self._version_conflicts

        for identifier in identifiers:
            if "." in identifier and identifier.startswith("ENS"):
                bare, version = split_versioned_id(identifier)
                if version is not None:
                    if bare in stripped_index:
                        existing = stripped_index[bare]
                        if existing != identifier:
                            version_conflicts.setdefault(bare, {existing}).add(identifier)
                            _, existing_version = split_versioned_id(existing)
                            if existing_version is None or version > existing_version:
                                stripped_index[bare] = identifier
                    else:
                        stripped_index[bare] = identifier
                    versions[identifier] = version

    def _add_to_fasta_dictionary(self, fasta_dictionary_tmp, source_path=None):
        if self._fasta_dictionary is None:
            self._fasta_dictionary = {}
        if not isinstance(self._stripped_index, dict):
            self._stripped_index = {}
        if self._versions is None:
            self._versions = {}
        if self._version_conflicts is None:
            self._version_conflicts = {}
        if self._sequence_sources is None:
            self._sequence_sources = {}

        stripped_index = self._stripped_index
        versions = self._versions
        version_conflicts = self._version_conflicts

        if not self._fasta_dictionary:
            # First FASTA file fast path: take ownership of a fresh dict copy
            # directly instead of doing 200k duplicate-key checks and building
            # a 200k-entry _sequence_sources mirror (#593).
            self._fasta_dictionary = dict(fasta_dictionary_tmp)
            self._first_source_path = source_path
            self._record_version_metadata(self._fasta_dictionary)
            return

        fasta_dict = self._fasta_dictionary
        seq_sources = self._sequence_sources
        default_first_source = self._first_source_path
        track_sources = source_path is not None and len(self.fasta_paths) > 2

        for identifier, sequence in fasta_dictionary_tmp.items():
            existing_seq = fasta_dict.get(identifier)
            if existing_seq is not None:
                if existing_seq != sequence:
                    first_source = seq_sources.get(
                        identifier, default_first_source or "<unknown>"
                    )
                    current_source = source_path or "<unknown>"
                    self.clear_cache()
                    raise ValueError(
                        "Conflicting sequences for identifier %r across FASTA files %s and %s"
                        % (identifier, first_source, current_source)
                    )
                logger.warning(
                    "Sequence identifier %s is duplicated in your FASTA files!",
                    identifier,
                )
                continue
            fasta_dict[identifier] = sequence
            if track_sources:
                seq_sources[identifier] = source_path
            if "." in identifier and identifier.startswith("ENS"):
                bare, version = split_versioned_id(identifier)
                if version is not None:
                    if bare in stripped_index:
                        existing = stripped_index[bare]
                        if existing != identifier:
                            version_conflicts.setdefault(bare, {existing}).add(identifier)
                            _, existing_version = split_versioned_id(existing)
                            if existing_version is None or version > existing_version:
                                stripped_index[bare] = identifier
                    else:
                        stripped_index[bare] = identifier
                    versions[identifier] = version

    def _build_sqlite_index_for_fasta(
        self, idx, fasta_path, directory, source, show_progress=False
    ):
        """Parse ``fasta_path`` and publish its canonical ``.seq.sqlite`` index.

        Streams directly from FASTA into SQLite when ``parse_fasta_dictionary``
        is not monkeypatched, avoiding peak multi-GB dict allocations. Falls
        back to an in-memory dictionary if the cache directory is read-only.
        """
        cache = self._cache_for(directory)
        expected_target = cache.target_path(fasta_path, source)
        logger.info("Parsing sequences from FASTA file at %s", fasta_path)

        if parse_fasta_dictionary is _DEFAULT_PARSE_FASTA_DICTIONARY:
            try:
                saved_path = save_fasta_index(
                    FastaParser().iterate_over_file(fasta_path, show_progress),
                    expected_target,
                    source_path=fasta_path,
                )
            except ValueError:
                self.clear_cache()
                raise
            except OSError as error:
                logger.warning("Couldn't save %s: %s", expected_target, error)
                try:
                    fallback_dict = parse_fasta_dictionary(fasta_path, show_progress)
                except (ValueError, OSError):
                    self.clear_cache()
                    raise
                if cache.target_path(fasta_path, source) != expected_target:
                    self.clear_cache()
                    raise ValueError("FASTA changed while indexing: %s" % fasta_path)
                return None, fallback_dict

            if cache.target_path(fasta_path, source) != expected_target:
                try:
                    Path(saved_path).unlink(missing_ok=True)
                except OSError:
                    pass
                self.clear_cache()
                raise ValueError("FASTA changed while indexing: %s" % fasta_path)

            self.fasta_dictionary_index_paths[idx] = saved_path
            self.fasta_dictionary_filenames[idx] = Path(saved_path).name
            return FastaSequenceIndex(saved_path).validate(), None

        try:
            fasta_dictionary_tmp = parse_fasta_dictionary(fasta_path, show_progress)
        except (ValueError, OSError):
            self.clear_cache()
            raise
        if cache.target_path(fasta_path, source) != expected_target:
            self.clear_cache()
            raise ValueError("FASTA changed while indexing: %s" % fasta_path)
        logger.debug("Saving sequence index to %s", expected_target)
        try:
            saved_path = cache.save(fasta_dictionary_tmp, fasta_path, source)
            self.fasta_dictionary_index_paths[idx] = saved_path
            self.fasta_dictionary_filenames[idx] = Path(saved_path).name
            return FastaSequenceIndex(saved_path).validate(), None
        except OSError as error:
            logger.warning("Couldn't save %s: %s", expected_target, error)
            return None, fasta_dictionary_tmp

    def _validate_sqlite_cross_file_conflicts(self, sqlite_entries):
        if len(sqlite_entries) <= 1:
            return
        for i in range(len(sqlite_entries)):
            path_i, idx_i = sqlite_entries[i]
            for j in range(i + 1, len(sqlite_entries)):
                path_j, idx_j = sqlite_entries[j]
                overlaps = idx_i.find_overlapping_ids(idx_j.path)
                for identifier in overlaps:
                    seq_i = idx_i.get(identifier)
                    seq_j = idx_j.get(identifier)
                    if seq_i != seq_j:
                        for _, idx_obj in sqlite_entries:
                            idx_obj.close()
                        self.clear_cache()
                        raise ValueError(
                            "Conflicting sequences for identifier %r across FASTA files %s and %s"
                            % (identifier, path_i, path_j)
                        )
                    logger.warning(
                        "Sequence identifier %s is duplicated in your FASTA files!",
                        identifier,
                    )

    def _ensure_ready(self, *, need_sequences=True, show_progress=False):
        """Prepare the lowest-memory backing store sufficient for the request.

        Returns one of ``"sqlite"``, ``"lengths"``, or ``"dict"``.
        """
        self._refresh_index_paths()
        if self._fasta_dictionary is not None:
            return "dict"
        if self._sequence_indexes is not None:
            return "sqlite"
        if not need_sequences and self._sequence_lengths is not None:
            return "lengths"

        if not self.fasta_paths:
            self._sequence_indexes = []
            self._stripped_index = BareIdIndexView(self)
            return "sqlite"

        sources = getattr(self, "sources", self.fasta_paths)
        resolved_entries = []
        opened_sqlite = []
        try:
            for idx, (fasta_path, index_path, directory, source) in enumerate(
                zip(
                    self.fasta_paths,
                    self.fasta_dictionary_index_paths,
                    self.cache_directory_paths,
                    sources,
                )
            ):
                cache = self._cache_for(directory)
                if exists(index_path):
                    if index_path.endswith(FASTA_INDEX_SUFFIX):
                        try:
                            index_obj = FastaSequenceIndex(index_path).validate()
                            opened_sqlite.append(index_obj)
                            resolved_entries.append(("sqlite", fasta_path, index_obj))
                            logger.debug("Opened sequence index %s", index_path)
                            continue
                        except FileValidationError:
                            logger.warning(
                                "Failed to load %s, attempting to read FASTA directly",
                                index_path,
                            )
                    elif index_path.endswith(LEGACY_JSON_FASTA_INDEX_SUFFIX):
                        try:
                            if not need_sequences:
                                lengths = scan_json_fasta_lengths(index_path)
                                resolved_entries.append(("lengths", fasta_path, lengths))
                                logger.debug(
                                    "Scanned sequence lengths from legacy %s",
                                    index_path,
                                )
                                continue
                            loaded = cache.load(index_path)
                            resolved_entries.append(("dict", fasta_path, loaded))
                            logger.debug(
                                "Loaded sequence dictionary from %s", index_path
                            )
                            continue
                        except FileValidationError:
                            logger.warning(
                                "Failed to load %s, attempting to read FASTA directly",
                                index_path,
                            )
                    elif index_path.endswith(LEGACY_FASTA_INDEX_SUFFIX):
                        try:
                            loaded = cache.load(index_path)
                            if cached_dictionary_lost_versions(fasta_path, loaded):
                                logger.info(
                                    "Rebuilding %s to preserve FASTA identifiers",
                                    index_path,
                                )
                            else:
                                resolved_entries.append(("dict", fasta_path, loaded))
                                logger.debug(
                                    "Loaded sequence dictionary from %s", index_path
                                )
                                continue
                        except FileValidationError:
                            logger.warning(
                                "Failed to load %s, attempting to read FASTA directly",
                                index_path,
                            )

                index_obj, fallback_dict = self._build_sqlite_index_for_fasta(
                    idx,
                    fasta_path,
                    directory,
                    source,
                    show_progress=show_progress,
                )
                if index_obj is not None:
                    opened_sqlite.append(index_obj)
                    resolved_entries.append(("sqlite", fasta_path, index_obj))
                else:
                    resolved_entries.append(("dict", fasta_path, fallback_dict))
        except Exception:
            for index_obj in opened_sqlite:
                index_obj.close()
            raise

        kinds = {kind for kind, _, _ in resolved_entries}
        if kinds == {"sqlite"}:
            sqlite_entries = [(path, obj) for _, path, obj in resolved_entries]
            self._validate_sqlite_cross_file_conflicts(sqlite_entries)
            self._sequence_indexes = sqlite_entries
            self._stripped_index = BareIdIndexView(self)
            return "sqlite"

        if not need_sequences and kinds <= {"lengths", "sqlite"}:
            lengths_map = {}
            self._stripped_index = {}
            self._versions = {}
            self._version_conflicts = {}
            for kind, fasta_path, obj in resolved_entries:
                if kind == "sqlite":
                    # Read lightweight (id, seq_len) tuples without decompressing blocks.
                    rows = obj._connect().execute(
                        "SELECT id, seq_len FROM entries"
                    ).fetchall()
                    entry_lengths = {row[0]: int(row[1]) for row in rows}
                    obj.close()
                else:
                    entry_lengths = obj
                for identifier, seq_len in entry_lengths.items():
                    existing_len = lengths_map.get(identifier)
                    if existing_len is not None and existing_len != seq_len:
                        for k2, _, o2 in resolved_entries:
                            if k2 == "sqlite":
                                o2.close()
                        self.clear_cache()
                        raise ValueError(
                            "Conflicting sequences for identifier %r across FASTA files"
                            % (identifier,)
                        )
                    lengths_map[identifier] = seq_len
                self._record_version_metadata(entry_lengths)
            self._sequence_lengths = lengths_map
            return "lengths"

        # Mixed legacy/read-only fallback: materialize into _fasta_dictionary.
        self._fasta_dictionary = {}
        self._stripped_index = {}
        self._versions = {}
        self._version_conflicts = {}
        self._sequence_sources = {}
        self._first_source_path = None
        try:
            for kind, fasta_path, obj in resolved_entries:
                if kind == "sqlite":
                    data = obj.to_dict()
                    obj.close()
                else:
                    data = obj
                self._add_to_fasta_dictionary(data, source_path=fasta_path)
        except Exception:
            for kind, _, obj in resolved_entries:
                if kind == "sqlite":
                    obj.close()
            raise
        return "dict"

    def load_or_create_fasta_dictionary(self, show_progress=False):
        """Load cached FASTA sequence dictionaries into memory or parse and cache them.

        Newly built or rebuilt indexes are published in the on-demand
        ``.seq.sqlite`` format. Existing ``.json.gz`` and legacy ``.pickle``
        caches remain readable offline and in read-only directories.

        Parameters
        ----------
        show_progress : bool, optional
            Display a progress bar while parsing FASTA files from disk.
        """
        mode = self._ensure_ready(need_sequences=True, show_progress=show_progress)
        if mode == "dict":
            return
        sqlite_entries = list(self._sequence_indexes or [])
        self._fasta_dictionary = {}
        self._stripped_index = {}
        self._versions = {}
        self._version_conflicts = {}
        self._sequence_sources = {}
        self._first_source_path = None
        try:
            for fasta_path, index_obj in sqlite_entries:
                self._add_to_fasta_dictionary(index_obj.to_dict(), source_path=fasta_path)
        finally:
            self._close_sequence_indexes()

    def _load_or_create_fasta_dictionary_pickle(self, show_progress=False):
        self.load_or_create_fasta_dictionary(show_progress=show_progress)

    def index(self, overwrite=False, show_progress=False):
        """Build or verify on-disk FASTA sequence indexes without retaining full dicts."""
        if overwrite:
            self.delete_index_files()
        self._ensure_ready(need_sequences=False, show_progress=show_progress)

    def upgrade_index(self, show_progress=False):
        """Upgrade legacy ``.json.gz`` or ``.pickle`` caches to ``.seq.sqlite`` in place.

        Returns
        -------
        bool
            ``True`` if at least one FASTA index was upgraded, ``False`` if all
            FASTA sources already had valid ``.seq.sqlite`` indexes.
        """
        self._refresh_index_paths()
        sources = getattr(self, "sources", self.fasta_paths)
        upgraded = False
        for idx, (fasta_path, index_path, directory, source) in enumerate(
            zip(
                self.fasta_paths,
                self.fasta_dictionary_index_paths,
                self.cache_directory_paths,
                sources,
            )
        ):
            if (
                exists(index_path)
                and index_path.endswith(FASTA_INDEX_SUFFIX)
                and is_complete_fasta_index(index_path)
            ):
                continue
            cache = self._cache_for(directory)
            expected_target = cache.target_path(fasta_path, source)
            saved_path = None
            if exists(index_path) and index_path.endswith(
                (LEGACY_JSON_FASTA_INDEX_SUFFIX, LEGACY_FASTA_INDEX_SUFFIX)
            ):
                try:
                    loaded = cache.load(index_path)
                    if not (
                        index_path.endswith(LEGACY_FASTA_INDEX_SUFFIX)
                        and cached_dictionary_lost_versions(fasta_path, loaded)
                    ):
                        saved_path = save_fasta_index(
                            loaded, expected_target, source_path=fasta_path
                        )
                except FileValidationError:
                    saved_path = None
            if saved_path is None:
                saved_path = save_fasta_index(
                    FastaParser().iterate_over_file(fasta_path, show_progress),
                    expected_target,
                    source_path=fasta_path,
                )
            self.fasta_dictionary_index_paths[idx] = saved_path
            self.fasta_dictionary_filenames[idx] = Path(saved_path).name
            upgraded = True
        if upgraded:
            self.clear_cache()
            self._refresh_index_paths()
        return upgraded

    @property
    def fasta_dictionary(self):
        self._refresh_index_paths()
        if self._fasta_dictionary is None:
            self.load_or_create_fasta_dictionary()
        return self._fasta_dictionary

    def get(self, sequence_id):
        """Get sequence associated with given ID or return None if missing."""
        if not sequence_id:
            return None
        mode = self._ensure_ready(need_sequences=True)
        if mode == "sqlite":
            for _, index_obj in self._sequence_indexes or ():
                sequence = index_obj.get(sequence_id)
                if sequence is not None:
                    return sequence
            return None
        fasta_dict = self._fasta_dictionary or {}
        return fasta_dict.get(sequence_id)

    def sequence_length(self, sequence_id):
        """Return character length of ``sequence_id`` or ``None`` if absent.

        Uses indexed metadata (``.seq.sqlite`` or streamed legacy ``.json.gz``
        lengths) so callers such as :attr:`Transcript.complete` never load
        full sequence strings into memory.
        """
        if not sequence_id:
            return None
        mode = self._ensure_ready(need_sequences=False)
        if mode == "sqlite":
            for _, index_obj in self._sequence_indexes or ():
                length = index_obj.sequence_length(sequence_id)
                if length is not None:
                    return length
            return None
        if mode == "lengths":
            lengths = self._sequence_lengths or {}
            return lengths.get(sequence_id)
        fasta_dict = self._fasta_dictionary or {}
        sequence = fasta_dict.get(sequence_id)
        return None if sequence is None else len(sequence)

    def preferred_versioned_id(self, bare_id):
        """Return the preferred versioned FASTA ID matching bare ``bare_id``, or ``None``."""
        if not bare_id:
            return None
        mode = self._ensure_ready(need_sequences=False)
        if mode == "sqlite":
            best_id = None
            best_version = None
            for _, index_obj in self._sequence_indexes or ():
                for form, version in index_obj.versioned_forms(bare_id):
                    if best_version is None or version > best_version:
                        best_id = form
                        best_version = version
            return best_id
        stripped_index = self._stripped_index
        if stripped_index is None:
            return None
        return stripped_index.get(bare_id)

    def stored_id(self, sequence_id):
        """
        FASTA record ID for ``sequence_id``, or ``None`` if it has no record.

        A bare Ensembl ID matches the record whatever its version, and raises
        ``ValueError`` if several versions are present. A versioned ID must
        match the header's version: ``ValueError`` if the header carries a
        different version or none.
        """
        if not sequence_id:
            return None
        mode = self._ensure_ready(need_sequences=False)
        if mode == "sqlite":
            indexes = self._sequence_indexes or ()
            if any(sequence_id in idx for _, idx in indexes):
                return sequence_id
            bare, _ = split_versioned_id(sequence_id)
            installed = {}
            for _, idx in indexes:
                for form, version in idx.versioned_forms(bare):
                    installed[form] = version
            if any(bare in idx for _, idx in indexes):
                installed[bare] = None
            return match_version(sequence_id, installed)

        container = (
            self._sequence_lengths
            if mode == "lengths"
            else self._fasta_dictionary
        ) or {}
        if sequence_id in container:
            return sequence_id
        bare, _ = split_versioned_id(sequence_id)
        versions = self._versions or {}
        installed = {form: versions[form] for form in self._versioned_forms(bare)}
        if bare in container:
            installed[bare] = None
        return match_version(sequence_id, installed)

    def recorded_versions(self, sequence_id):
        """Sorted versions that FASTA headers record for this stable ID."""
        bare, _ = split_versioned_id(sequence_id)
        mode = self._ensure_ready(need_sequences=False)
        if mode == "sqlite":
            versions_set = set()
            for _, idx in self._sequence_indexes or ():
                for _, version in idx.versioned_forms(bare):
                    versions_set.add(version)
            return sorted(versions_set)
        versions = self._versions or {}
        return sorted(versions[form] for form in self._versioned_forms(bare))

    def _versioned_forms(self, bare):
        mode = self._ensure_ready(need_sequences=False)
        if mode == "sqlite":
            forms = {}
            for _, idx in self._sequence_indexes or ():
                for form, _ in idx.versioned_forms(bare):
                    forms[form] = None
            return list(forms)
        version_conflicts = self._version_conflicts or {}
        if bare in version_conflicts:
            return version_conflicts[bare]
        stripped_index = self._stripped_index
        if stripped_index is not None and bare in stripped_index:
            return [stripped_index[bare]]
        return []

    def fasta_version(self, sequence_id):
        """
        Return the integer FASTA-header version for ``sequence_id``, or
        ``None`` if the header didn't carry a version (e.g. older Ensembl
        releases) or the ID isn't in the FASTA.

        Accepts either the versioned or bare form of an ENS ID — the
        bare form is resolved through versioned-ID metadata.
        """
        if not sequence_id:
            return None
        mode = self._ensure_ready(need_sequences=False)
        if mode == "sqlite":
            indexes = self._sequence_indexes or ()
            for _, idx in indexes:
                version = idx.version_of(sequence_id)
                if version is not None:
                    return version
            preferred = self.preferred_versioned_id(sequence_id)
            if preferred is not None:
                for _, idx in indexes:
                    version = idx.version_of(preferred)
                    if version is not None:
                        return version
            return None

        versions = self._versions or {}
        version = versions.get(sequence_id)
        if version is not None:
            return version
        stripped_index = self._stripped_index
        versioned = None if stripped_index is None else stripped_index.get(sequence_id)
        if versioned is not None:
            return versions.get(versioned)
        return None
