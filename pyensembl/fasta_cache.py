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

"""Derived FASTA sequence caches backed by ``datacache``.

Newly created FASTA sequence indexes are stored in a safe, block-compressed
SQLite format (``.seq.sqlite``) supporting on-demand single-sequence and
sequence-length lookups with bounded memory usage. Existing gzipped JSON
(``.json.gz``) and legacy ``.pickle`` caches remain readable offline and in
read-only directories, and are cleanly superseded by ``.seq.sqlite`` files
whenever an index is built, rebuilt, or upgraded.
"""

from collections import OrderedDict
from functools import lru_cache
import gzip
import hashlib
import json
import os
from os import lstat, remove
from os.path import abspath, dirname, join, lexists
from pathlib import Path
import pickle
import re
import sqlite3
import zlib

import datacache
from datacache.staging import (
    normal_creation_mode,
    open_staging_file,
    remove_staging_file,
)

from .common import atomic_output, file_digest, file_fingerprint
from .fasta import iter_fasta_ids
from .versioned_ids import split_versioned_id

# Legacy gzipped-JSON format constants (kept for backward compatibility).
FASTA_INDEX_FORMAT = "pyensembl-fasta-dictionary"
# Version 1 could collapse pipe-delimited IDs and hide conflicting duplicates.
FASTA_INDEX_VERSION = 2

# Canonical on-demand SQLite index format constants.
FASTA_SQLITE_FORMAT = "pyensembl-fasta-index"
FASTA_SQLITE_VERSION = 1
FASTA_INDEX_SUFFIX = ".seq.sqlite"
LEGACY_JSON_FASTA_INDEX_SUFFIX = ".json.gz"
LEGACY_FASTA_INDEX_SUFFIX = ".pickle"

# Block compression and bounded in-memory LRU limits for FastaSequenceIndex.
FASTA_BLOCK_TARGET_BYTES = 65536
FASTA_BLOCK_CACHE_LIMIT = 64
FASTA_SEQUENCE_CACHE_LIMIT = 2048
FASTA_SEQUENCE_CACHE_MAX_BYTES = 16 * 1024 * 1024

_JSON_SIMPLE_ESCAPES = frozenset('"\\/bfnrt')
_HEX_DIGITS = frozenset("0123456789abcdefABCDEF")
_CONTROL_CHAR_RE = re.compile(r"[\x00-\x1f]")


def is_fasta_index_filename(filename):
    """Return whether ``filename`` has a current or legacy FASTA index suffix.

    Parameters
    ----------
    filename : str
        Filename or path string to check.

    Returns
    -------
    bool
        ``True`` if ``filename`` ends with :data:`FASTA_INDEX_SUFFIX`,
        :data:`LEGACY_JSON_FASTA_INDEX_SUFFIX`, or
        :data:`LEGACY_FASTA_INDEX_SUFFIX`.
    """
    return filename.endswith(
        (
            FASTA_INDEX_SUFFIX,
            LEGACY_JSON_FASTA_INDEX_SUFFIX,
            LEGACY_FASTA_INDEX_SUFFIX,
        )
    )


def _sqlite_readonly_uri(path):
    """Return a SQLite read-only immutable URI safe for read-only directories."""
    return Path(path).absolute().as_uri() + "?mode=ro&immutable=1"


def local_index_prefix(source):
    """Return the source-keyed filename prefix for a local FASTA cache entry.

    Parameters
    ----------
    source : str
        Local filesystem path of the source FASTA.

    Returns
    -------
    str
        Prefix of the form ``"local-<32-hex>-"``.
    """
    digest = hashlib.sha256(abspath(source).encode("utf-8")).hexdigest()[:32]
    return "local-" + digest + "-"


def legacy_local_index_prefix(source):
    """Return the pre-2.41 full-SHA-256 filename prefix for a local pickle cache.

    Parameters
    ----------
    source : str
        Local filesystem path of the source FASTA.

    Returns
    -------
    str
        Prefix of the form ``"local-<64-hex>-"``.
    """
    digest = hashlib.sha256(abspath(source).encode("utf-8")).hexdigest()
    return "local-" + digest + "-"


def safe_filename_tail(source, max_bytes=48):
    """Return a UTF-8-safe trailing slice of ``source``'s basename.

    Parameters
    ----------
    source : str
        Source path or filename.
    max_bytes : int, optional
        Maximum UTF-8 byte length of the returned suffix (default 48).

    Returns
    -------
    str
        Trailing portion of the basename fitting within ``max_bytes``.
    """
    return Path(source).name.encode("utf-8")[-max_bytes:].decode("utf-8", errors="ignore")


@lru_cache(maxsize=128)
def cached_file_digest(path, state):
    """Compute and memoize a file's SHA-256 digest while its stat identity agrees.

    Parameters
    ----------
    path : str
        Absolute path to the file.
    state : tuple
        Tuple returned by ``tuple(file_fingerprint(path, include_dev=True))``.

    Returns
    -------
    str
        Lowercase 64-character SHA-256 hex digest.

    Raises
    ------
    ValueError
        If the file's stat identity changes while hashing.
    """
    digest = file_digest(path)
    if tuple(file_fingerprint(path, include_dev=True)) != state:
        raise ValueError("FASTA changed while hashing: %s" % path)
    return digest


def file_content_digest(path):
    """Return the SHA-256 hex digest of ``path``, reusing cached values safely.

    Parameters
    ----------
    path : str
        Path to the FASTA file.

    Returns
    -------
    str
        Lowercase 64-character SHA-256 hex digest.
    """
    resolved = abspath(path)
    state = tuple(file_fingerprint(resolved, include_dev=True))
    return cached_file_digest(resolved, state)


def validate_sequence_dictionary(data, path):
    """Validate that ``data`` is a ``dict[str, str]`` sequence mapping.

    Parameters
    ----------
    data : object
        Deserialized cache payload.
    path : str or os.PathLike
        Path of the cache file (for error reporting).

    Returns
    -------
    dict of str to str
        Validated sequence dictionary.

    Raises
    ------
    datacache.FileValidationError
        If ``data`` is not a mapping of string IDs to string sequences.
    """
    if not isinstance(data, dict):
        raise datacache.FileValidationError(
            str(path), "invalid FASTA dictionary cache contents"
        )
    if not all(
        (type(key) is str or isinstance(key, str))
        and (type(value) is str or isinstance(value, str))
        for key, value in data.items()
    ):
        raise datacache.FileValidationError(
            str(path), "invalid FASTA dictionary cache contents"
        )
    return data


class FastaSequenceIndex:
    """On-demand SQLite reader for block-compressed FASTA sequence indexes.

    Reads individual sequences, sequence lengths, presence, and versioned ID
    metadata directly from a ``.seq.sqlite`` file with bounded LRU caches so
    callers do not retain multi-hundred-megabyte sequence dictionaries in RAM.

    Parameters
    ----------
    path : str or os.PathLike
        Path to an existing ``.seq.sqlite`` index file.
    block_cache_limit : int, optional
        Maximum number of decompressed blocks retained in memory.
    sequence_cache_limit : int, optional
        Maximum number of decoded sequence strings retained in memory.
    sequence_cache_max_bytes : int, optional
        Maximum total character length of decoded sequences retained in memory.
    """

    def __init__(
        self,
        path,
        *,
        block_cache_limit=FASTA_BLOCK_CACHE_LIMIT,
        sequence_cache_limit=FASTA_SEQUENCE_CACHE_LIMIT,
        sequence_cache_max_bytes=FASTA_SEQUENCE_CACHE_MAX_BYTES,
    ):
        self.path = abspath(str(path))
        self._block_cache_limit = max(0, int(block_cache_limit))
        self._sequence_cache_limit = max(0, int(sequence_cache_limit))
        self._sequence_cache_max_bytes = max(0, int(sequence_cache_max_bytes))
        self._connection = None
        self._block_cache: OrderedDict[int, bytes] = OrderedDict()
        self._sequence_cache: OrderedDict[str, str] = OrderedDict()
        self._sequence_cache_bytes = 0

    def _connect(self):
        if self._connection is None:
            try:
                self._connection = sqlite3.connect(
                    _sqlite_readonly_uri(self.path),
                    uri=True,
                    check_same_thread=False,
                )
            except (sqlite3.Error, OSError) as error:
                raise datacache.FileValidationError(
                    self.path, "failed to open FASTA sequence index: %s" % error
                ) from error
        return self._connection

    def validate(self):
        """Validate schema and completion metadata, raising ``FileValidationError`` if invalid."""
        try:
            conn = self._connect()
            rows = dict(conn.execute("SELECT key, value FROM meta").fetchall())
            if (
                rows.get("format") != FASTA_SQLITE_FORMAT
                or rows.get("version") != str(FASTA_SQLITE_VERSION)
                or rows.get("complete") != "1"
            ):
                raise datacache.FileValidationError(
                    self.path, "unrecognized or incomplete FASTA sequence index"
                )
            record_count = int(rows["record_count"])
            if record_count < 0:
                raise ValueError("negative record_count")
            conn.execute(
                "SELECT id, bare_id, version, seq_len, block_id, byte_offset, byte_len "
                "FROM entries LIMIT 0"
            )
            conn.execute("SELECT block_id, payload FROM blocks LIMIT 0")
        except datacache.FileValidationError:
            self.close()
            raise
        except (sqlite3.Error, KeyError, ValueError, TypeError) as error:
            self.close()
            raise datacache.FileValidationError(
                self.path, "corrupt FASTA sequence index: %s" % error
            ) from error
        return self

    def record_count(self):
        """Return the number of indexed sequence records."""
        row = self._connect().execute(
            "SELECT value FROM meta WHERE key = 'record_count'"
        ).fetchone()
        return int(row[0]) if row is not None else 0

    def _get_block(self, block_id):
        cached = self._block_cache.get(block_id)
        if cached is not None:
            self._block_cache.move_to_end(block_id)
            return cached
        try:
            row = self._connect().execute(
                "SELECT payload FROM blocks WHERE block_id = ?", (block_id,)
            ).fetchone()
            if row is None:
                raise datacache.FileValidationError(
                    self.path, "missing compressed sequence block %s" % block_id
                )
            raw = zlib.decompress(row[0])
        except datacache.FileValidationError:
            raise
        except (sqlite3.Error, zlib.error) as error:
            raise datacache.FileValidationError(
                self.path, "failed to read sequence block %s: %s" % (block_id, error)
            ) from error
        if self._block_cache_limit > 0:
            self._block_cache[block_id] = raw
            while len(self._block_cache) > self._block_cache_limit:
                self._block_cache.popitem(last=False)
        return raw

    def _remember_sequence(self, sequence_id, sequence):
        if (
            self._sequence_cache_limit <= 0
            or len(sequence) > self._sequence_cache_max_bytes
        ):
            return
        existing = self._sequence_cache.pop(sequence_id, None)
        if existing is not None:
            self._sequence_cache_bytes -= len(existing)
        self._sequence_cache[sequence_id] = sequence
        self._sequence_cache_bytes += len(sequence)
        while (
            len(self._sequence_cache) > self._sequence_cache_limit
            or self._sequence_cache_bytes > self._sequence_cache_max_bytes
        ):
            _, evicted = self._sequence_cache.popitem(last=False)
            self._sequence_cache_bytes -= len(evicted)

    def get(self, sequence_id):
        """Return the sequence for ``sequence_id``, or ``None`` if absent."""
        cached = self._sequence_cache.get(sequence_id)
        if cached is not None:
            self._sequence_cache.move_to_end(sequence_id)
            return cached
        row = self._connect().execute(
            "SELECT block_id, byte_offset, byte_len FROM entries WHERE id = ?",
            (sequence_id,),
        ).fetchone()
        if row is None:
            return None
        block_id, byte_offset, byte_len = row
        if byte_len == 0:
            self._remember_sequence(sequence_id, "")
            return ""
        raw = self._get_block(block_id)
        try:
            sequence = raw[byte_offset : byte_offset + byte_len].decode("utf-8")
        except UnicodeDecodeError as error:
            raise datacache.FileValidationError(
                self.path, "invalid UTF-8 in FASTA sequence index: %s" % error
            ) from error
        self._remember_sequence(sequence_id, sequence)
        return sequence

    def sequence_length(self, sequence_id):
        """Return the sequence length for ``sequence_id`` without decompressing blocks."""
        cached = self._sequence_cache.get(sequence_id)
        if cached is not None:
            return len(cached)
        row = self._connect().execute(
            "SELECT seq_len FROM entries WHERE id = ?", (sequence_id,)
        ).fetchone()
        return int(row[0]) if row is not None else None

    def __contains__(self, sequence_id):
        if sequence_id in self._sequence_cache:
            return True
        row = self._connect().execute(
            "SELECT 1 FROM entries WHERE id = ?", (sequence_id,)
        ).fetchone()
        return row is not None

    def version_of(self, sequence_id):
        """Return the integer header version stored for ``sequence_id``, or ``None``."""
        row = self._connect().execute(
            "SELECT version FROM entries WHERE id = ?", (sequence_id,)
        ).fetchone()
        if row is None or row[0] is None:
            return None
        return int(row[0])

    def versioned_forms(self, bare_id):
        """Return ``(versioned_id, version)`` pairs indexed under ``bare_id``."""
        rows = self._connect().execute(
            "SELECT id, version FROM entries WHERE bare_id = ?", (bare_id,)
        ).fetchall()
        return [(row[0], int(row[1])) for row in rows if row[1] is not None]

    def preferred_versioned_id(self, bare_id):
        """Return the highest-versioned ID indexed under ``bare_id``, or ``None``."""
        row = self._connect().execute(
            "SELECT id FROM entries WHERE bare_id = ? ORDER BY version DESC LIMIT 1",
            (bare_id,),
        ).fetchone()
        return row[0] if row is not None else None

    def find_overlapping_ids(self, other_path):
        """Return sequence IDs present in both this index and ``other_path``."""
        conn = sqlite3.connect(":memory:", uri=True)
        try:
            conn.execute(
                "ATTACH DATABASE ? AS left_db", (_sqlite_readonly_uri(self.path),)
            )
            conn.execute(
                "ATTACH DATABASE ? AS right_db", (_sqlite_readonly_uri(other_path),)
            )
            rows = conn.execute(
                "SELECT l.id FROM left_db.entries l "
                "INNER JOIN right_db.entries r ON l.id = r.id"
            ).fetchall()
            return [row[0] for row in rows]
        finally:
            conn.close()

    def to_dict(self):
        """Materialize all indexed sequences as a ``dict[str, str]``."""
        conn = self._connect()
        block_cursor = conn.cursor()
        result = {}
        current_block_id = None
        current_raw = b""
        try:
            for seq_id, block_id, byte_offset, byte_len in conn.execute(
                "SELECT id, block_id, byte_offset, byte_len "
                "FROM entries ORDER BY block_id"
            ):
                if byte_len == 0:
                    result[seq_id] = ""
                    continue
                if block_id != current_block_id:
                    row = block_cursor.execute(
                        "SELECT payload FROM blocks WHERE block_id = ?", (block_id,)
                    ).fetchone()
                    if row is None:
                        raise datacache.FileValidationError(
                            self.path,
                            "missing compressed sequence block %s" % block_id,
                        )
                    current_raw = zlib.decompress(row[0])
                    current_block_id = block_id
                result[seq_id] = current_raw[
                    byte_offset : byte_offset + byte_len
                ].decode("utf-8")
        except datacache.FileValidationError:
            raise
        except (sqlite3.Error, zlib.error, UnicodeDecodeError) as error:
            raise datacache.FileValidationError(
                self.path, "failed to read FASTA sequence index: %s" % error
            ) from error
        return result

    def clear_cache(self):
        """Evict all in-memory cached blocks and sequences."""
        self._block_cache.clear()
        self._sequence_cache.clear()
        self._sequence_cache_bytes = 0

    def close(self):
        """Close the SQLite connection and clear in-memory caches."""
        self.clear_cache()
        if self._connection is not None:
            try:
                self._connection.close()
            finally:
                self._connection = None

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_value, traceback):
        self.close()

    def __del__(self):
        conn = getattr(self, "_connection", None)
        if conn is not None:
            try:
                conn.close()
            except Exception:
                pass


def is_complete_fasta_index(path):
    """Return whether ``path`` is a complete, valid ``.seq.sqlite`` FASTA index.

    Parameters
    ----------
    path : str or os.PathLike
        Path to check offline without modifying files.

    Returns
    -------
    bool
        ``True`` if ``path`` opens and passes schema/completion checks.
    """
    try:
        with FastaSequenceIndex(path) as index:
            index.validate()
        return True
    except (datacache.FileValidationError, OSError):
        return False


def save_fasta_index(items, path, *, source_path=None):
    """Atomically write ``items`` as a block-compressed SQLite FASTA index.

    Parameters
    ----------
    items : dict of str to str or iterable of tuple[str, str]
        Sequence mapping or ``(identifier, sequence)`` stream.
    path : str or os.PathLike
        Destination ``.seq.sqlite`` path.
    source_path : str, optional
        Source FASTA path included in duplicate-conflict error messages.

    Returns
    -------
    str
        Destination path string written on disk.
    """
    path_str = str(path)
    if isinstance(items, dict):
        validate_sequence_dictionary(items, path_str)
        stream = items.items()
    else:
        stream = items

    parent = dirname(abspath(path_str))
    datacache.ensure_dir(parent)
    staged_path = None
    conn = None
    try:
        with open_staging_file(directory=parent, suffix=".sqlite") as staged:
            staged_path = staged.name
        conn = sqlite3.connect(staged_path)
        conn.execute("PRAGMA journal_mode = OFF")
        conn.execute("PRAGMA synchronous = OFF")
        conn.execute("PRAGMA temp_store = MEMORY")
        conn.execute("CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT NOT NULL)")
        conn.execute(
            "CREATE TABLE blocks (block_id INTEGER PRIMARY KEY, payload BLOB NOT NULL)"
        )
        conn.execute(
            "CREATE TABLE entries ("
            "id TEXT PRIMARY KEY, "
            "bare_id TEXT, "
            "version INTEGER, "
            "seq_len INTEGER NOT NULL, "
            "block_id INTEGER NOT NULL, "
            "byte_offset INTEGER NOT NULL, "
            "byte_len INTEGER NOT NULL)"
        )

        block_id = 0
        block_buf = bytearray()
        pending_entries = []
        seen_ids = set()
        record_count = 0

        def flush_entries():
            if pending_entries and conn is not None:
                conn.executemany(
                    "INSERT INTO entries "
                    "(id, bare_id, version, seq_len, block_id, byte_offset, byte_len) "
                    "VALUES (?, ?, ?, ?, ?, ?, ?)",
                    pending_entries,
                )
                pending_entries.clear()

        def flush_block():
            nonlocal block_id
            payload = zlib.compress(bytes(block_buf), level=1)
            assert conn is not None
            conn.execute(
                "INSERT INTO blocks (block_id, payload) VALUES (?, ?)",
                (block_id, sqlite3.Binary(payload)),
            )
            block_buf.clear()
            block_id += 1

        for entry in stream:
            if not isinstance(entry, tuple) or len(entry) != 2:
                raise datacache.FileValidationError(
                    path_str, "invalid FASTA sequence entry"
                )
            identifier, sequence = entry
            if not isinstance(identifier, str) or not isinstance(sequence, str):
                raise datacache.FileValidationError(
                    path_str, "invalid FASTA dictionary cache contents"
                )

            if identifier in seen_ids:
                flush_entries()
                existing_row = conn.execute(
                    "SELECT block_id, byte_offset, byte_len FROM entries WHERE id = ?",
                    (identifier,),
                ).fetchone()
                if existing_row is not None:
                    ex_block_id, ex_offset, ex_len = existing_row
                    if ex_len == 0:
                        ex_seq = ""
                    else:
                        if ex_block_id == block_id:
                            ex_raw = bytes(block_buf[ex_offset : ex_offset + ex_len])
                        else:
                            blk = conn.execute(
                                "SELECT payload FROM blocks WHERE block_id = ?",
                                (ex_block_id,),
                            ).fetchone()
                            assert blk is not None
                            ex_raw = zlib.decompress(blk[0])[
                                ex_offset : ex_offset + ex_len
                            ]
                        ex_seq = ex_raw.decode("utf-8")
                    if ex_seq != sequence:
                        raise ValueError(
                            f"Conflicting sequences for identifier {identifier!r} "
                            f"in {source_path or path_str}"
                        )
                continue

            encoded = sequence.encode("utf-8")
            byte_len = len(encoded)
            seq_len = len(sequence)
            if byte_len == 0:
                entry_block_id = -1
                byte_offset = 0
            else:
                if block_buf and len(block_buf) + byte_len > FASTA_BLOCK_TARGET_BYTES:
                    flush_block()
                byte_offset = len(block_buf)
                entry_block_id = block_id
                block_buf.extend(encoded)
                if len(block_buf) >= FASTA_BLOCK_TARGET_BYTES:
                    flush_block()

            bare_id = None
            version = None
            if "." in identifier and identifier.startswith("ENS"):
                bare, parsed_version = split_versioned_id(identifier)
                if parsed_version is not None:
                    bare_id = bare
                    version = parsed_version

            pending_entries.append(
                (
                    identifier,
                    bare_id,
                    version,
                    seq_len,
                    entry_block_id,
                    byte_offset,
                    byte_len,
                )
            )
            seen_ids.add(identifier)
            record_count += 1
            if len(pending_entries) >= 4096:
                flush_entries()

        if block_buf:
            flush_block()
        flush_entries()
        conn.execute("CREATE INDEX idx_entries_bare_id ON entries(bare_id)")
        conn.executemany(
            "INSERT INTO meta (key, value) VALUES (?, ?)",
            [
                ("format", FASTA_SQLITE_FORMAT),
                ("version", str(FASTA_SQLITE_VERSION)),
                ("record_count", str(record_count)),
                ("complete", "1"),
            ],
        )
        conn.commit()
        conn.close()
        conn = None
        os.chmod(staged_path, normal_creation_mode(parent))
        os.replace(staged_path, path_str)
        staged_path = None
        return path_str
    finally:
        if conn is not None:
            conn.close()
        if staged_path is not None:
            remove_staging_file(staged_path)


def scan_json_fasta_lengths(path, *, chunk_size=1 << 20):
    """Stream sequence lengths from a legacy ``.json.gz`` FASTA cache without retaining strings.

    Validates the ``pyensembl-fasta-dictionary`` envelope and ensures every
    entry in ``"sequences"`` is a JSON string, returning ``{id: len(seq)}``.

    Parameters
    ----------
    path : str or os.PathLike
        Path to a legacy ``.json.gz`` FASTA dictionary cache.
    chunk_size : int, optional
        Decompressed text chunk size in characters (default 1 MiB).

    Returns
    -------
    dict of str to int
        Mapping from sequence identifier to sequence length.

    Raises
    ------
    datacache.FileValidationError
        If the file is corrupt, malformed, or fails format/version validation.
    """
    path_str = str(path)
    decoder = json.JSONDecoder()

    try:
        with gzip.open(path_str, "rt", encoding="utf-8") as handle:
            buf = ""
            pos = 0
            eof = False

            def refill(min_chars=1):
                nonlocal buf, pos, eof
                if pos > 0:
                    buf = buf[pos:]
                    pos = 0
                while len(buf) < min_chars and not eof:
                    chunk = handle.read(chunk_size)
                    if not chunk:
                        eof = True
                    else:
                        buf += chunk

            def skip_ws():
                nonlocal pos
                while True:
                    if pos >= len(buf):
                        refill()
                        if not buf:
                            return
                    while pos < len(buf) and buf[pos] in " \t\r\n":
                        pos += 1
                    if pos < len(buf):
                        return

            def peek():
                skip_ws()
                if pos >= len(buf):
                    raise ValueError("unexpected end of JSON")
                return buf[pos]

            def consume(expected):
                nonlocal pos
                if peek() != expected:
                    raise ValueError("expected %r" % expected)
                pos += 1

            def read_json_value():
                nonlocal pos
                skip_ws()
                while True:
                    try:
                        value, end = decoder.raw_decode(buf, pos)
                        # Ensure a trailing token like a number isn't truncated at buffer end.
                        if end == len(buf) and not eof:
                            refill(len(buf) - pos + chunk_size)
                            continue
                        pos = end
                        return value
                    except json.JSONDecodeError:
                        if eof:
                            raise
                        refill(len(buf) - pos + chunk_size)

            def read_string_length():
                nonlocal pos
                consume('"')
                length = 0
                while True:
                    if pos >= len(buf):
                        refill()
                        if not buf:
                            raise ValueError("unterminated JSON string")
                    quote_idx = buf.find('"', pos)
                    bs_idx = buf.find("\\", pos)
                    if quote_idx != -1 and (bs_idx == -1 or quote_idx < bs_idx):
                        segment = buf[pos:quote_idx]
                        if _CONTROL_CHAR_RE.search(segment):
                            raise ValueError("unescaped control character")
                        length += quote_idx - pos
                        pos = quote_idx + 1
                        return length
                    if bs_idx != -1:
                        segment = buf[pos:bs_idx]
                        if _CONTROL_CHAR_RE.search(segment):
                            raise ValueError("unescaped control character")
                        length += bs_idx - pos
                        pos = bs_idx + 1
                        if pos >= len(buf):
                            refill()
                            if not buf:
                                raise ValueError("unterminated escape")
                        esc = buf[pos]
                        pos += 1
                        if esc in _JSON_SIMPLE_ESCAPES:
                            length += 1
                        elif esc == "u":
                            if pos + 4 > len(buf):
                                refill(4)
                                if pos + 4 > len(buf):
                                    raise ValueError("truncated unicode escape")
                            hex_digits = buf[pos : pos + 4]
                            if not all(ch in _HEX_DIGITS for ch in hex_digits):
                                raise ValueError("invalid unicode escape")
                            code = int(hex_digits, 16)
                            pos += 4
                            # Handle UTF-16 surrogate pairs as one Unicode code point.
                            if 0xD800 <= code <= 0xDBFF:
                                if pos + 6 > len(buf):
                                    refill(6)
                                if (
                                    pos + 6 <= len(buf)
                                    and buf[pos : pos + 2] == "\\u"
                                    and all(ch in _HEX_DIGITS for ch in buf[pos + 2 : pos + 6])
                                    and 0xDC00 <= int(buf[pos + 2 : pos + 6], 16) <= 0xDFFF
                                ):
                                    pos += 6
                            length += 1
                        else:
                            raise ValueError("invalid JSON escape")
                    else:
                        segment = buf[pos:]
                        if _CONTROL_CHAR_RE.search(segment):
                            raise ValueError("unescaped control character")
                        length += len(segment)
                        pos = len(buf)

            def read_key_string():
                nonlocal pos
                consume('"')
                quote_idx = buf.find('"', pos)
                bs_idx = buf.find("\\", pos)
                if quote_idx != -1 and (bs_idx == -1 or quote_idx < bs_idx):
                    key = buf[pos:quote_idx]
                    if _CONTROL_CHAR_RE.search(key):
                        raise ValueError("unescaped control character")
                    pos = quote_idx + 1
                    return key
                pos -= 1
                value = read_json_value()
                if type(value) is not str:
                    raise ValueError("non-string sequence key")
                return value

            def read_sequences_lengths():
                consume("{")
                lengths = {}
                if peek() == "}":
                    consume("}")
                    return lengths
                while True:
                    key = read_key_string()
                    consume(":")
                    lengths[key] = read_string_length()
                    nxt = peek()
                    if nxt == ",":
                        consume(",")
                        continue
                    if nxt == "}":
                        consume("}")
                        return lengths
                    raise ValueError("expected ',' or '}' in sequences object")

            consume("{")
            fmt = None
            version = None
            lengths = None
            if peek() != "}":
                while True:
                    key = read_json_value()
                    if type(key) is not str:
                        raise ValueError("non-string top-level key")
                    consume(":")
                    if key == "format":
                        fmt = read_json_value()
                    elif key == "version":
                        version = read_json_value()
                    elif key == "sequences":
                        if peek() != "{":
                            raise datacache.FileValidationError(
                                path_str, "invalid FASTA dictionary cache contents"
                            )
                        lengths = read_sequences_lengths()
                    else:
                        read_json_value()
                    nxt = peek()
                    if nxt == ",":
                        consume(",")
                        continue
                    if nxt == "}":
                        break
                    raise ValueError("expected ',' or '}' in top-level object")
            consume("}")
            skip_ws()
            if pos < len(buf) or not eof:
                refill()
                skip_ws()
                if pos < len(buf):
                    raise ValueError("trailing data after JSON object")
    except datacache.FileValidationError:
        raise
    except (OSError, EOFError, ValueError, UnicodeDecodeError, zlib.error) as error:
        raise datacache.FileValidationError(
            path_str, "failed to read FASTA dictionary cache: %s" % error
        ) from error

    if fmt != FASTA_INDEX_FORMAT or version != FASTA_INDEX_VERSION or lengths is None:
        raise datacache.FileValidationError(
            path_str, "unrecognized FASTA dictionary cache format"
        )
    return lengths


def load_fasta_dictionary(path):
    """Load a cached FASTA sequence dictionary from ``.seq.sqlite``, ``.json.gz``, or ``.pickle``.

    Parameters
    ----------
    path : str or os.PathLike
        Path to a cached FASTA dictionary or index file.

    Returns
    -------
    dict of str to str
        Mapping from FASTA record identifier to sequence string.

    Raises
    ------
    datacache.FileValidationError
        If the file cannot be decoded or fails format/type validation.
    """
    path_str = str(path)
    if path_str.endswith(FASTA_INDEX_SUFFIX):
        with FastaSequenceIndex(path_str) as index:
            index.validate()
            return index.to_dict()

    if path_str.endswith(LEGACY_FASTA_INDEX_SUFFIX):
        try:
            with open(path_str, "rb") as handle:
                data = pickle.load(handle)
        except (
            OSError,
            EOFError,
            ValueError,
            TypeError,
            AttributeError,
            pickle.UnpicklingError,
        ) as error:
            raise datacache.FileValidationError(
                path_str, "failed to read legacy pickle cache: %s" % error
            ) from error
        return validate_sequence_dictionary(data, path_str)

    try:
        with gzip.open(path_str, "rt", encoding="utf-8") as handle:
            payload = json.load(handle)
    except (OSError, EOFError, ValueError, UnicodeDecodeError, zlib.error) as error:
        raise datacache.FileValidationError(
            path_str, "failed to read FASTA dictionary cache: %s" % error
        ) from error

    if (
        not isinstance(payload, dict)
        or payload.get("format") != FASTA_INDEX_FORMAT
        or payload.get("version") != FASTA_INDEX_VERSION
        or "sequences" not in payload
    ):
        raise datacache.FileValidationError(
            path_str, "unrecognized FASTA dictionary cache format"
        )
    sequences = payload["sequences"]
    if not isinstance(sequences, dict) or not all(
        type(value) is str for value in sequences.values()
    ):
        raise datacache.FileValidationError(
            path_str, "invalid FASTA dictionary cache contents"
        )
    return sequences


def save_fasta_dictionary(sequences, path):
    """Atomically write ``sequences`` as a ``.seq.sqlite`` index or ``.json.gz`` cache.

    Parameters
    ----------
    sequences : dict of str to str
        Mapping from FASTA record identifier to sequence string.
    path : str or os.PathLike
        Destination path. Writes the indexed SQLite format when ending with
        :data:`FASTA_INDEX_SUFFIX`, and versioned gzipped JSON otherwise.

    Returns
    -------
    str
        Destination path string written on disk.
    """
    path_str = str(path)
    if path_str.endswith(FASTA_INDEX_SUFFIX):
        return save_fasta_index(sequences, path_str)

    validate_sequence_dictionary(sequences, path_str)
    datacache.ensure_dir(dirname(abspath(path_str)))
    payload = {
        "format": FASTA_INDEX_FORMAT,
        "version": FASTA_INDEX_VERSION,
        "sequences": sequences,
    }
    encoded = json.dumps(
        payload, ensure_ascii=True, separators=(",", ":")
    ).encode("utf-8")
    with atomic_output(path_str, "wb") as handle:
        with gzip.GzipFile(fileobj=handle, mode="wb", compresslevel=1, mtime=0) as gz:
            gz.write(encoded)
    return path_str


def cached_dictionary_lost_versions(fasta_path, fasta_dictionary):
    """Detect whether a legacy cached FASTA dictionary lost header versions or pipe suffixes.

    PyEnsembl releases prior to 2.10 stripped ``.N`` version suffixes from
    Ensembl FASTA headers, and releases prior to 2.44.14 truncated
    non-GENCODE pipe-delimited headers at the first ``|``. Scan all headers
    in ``fasta_path`` so mixed files with an ordinary first header are also
    detected (#582).

    Parameters
    ----------
    fasta_path : str
        Path to the source FASTA file.
    fasta_dictionary : dict of str to str
        Deserialized sequence dictionary.

    Returns
    -------
    bool
        ``True`` if the cache dropped version suffixes or pipe-delimited fields
        present in ``fasta_path``.
    """
    try:
        for header_id in iter_fasta_ids(fasta_path):
            if not header_id or header_id in fasta_dictionary:
                continue
            if "|" in header_id and header_id.partition("|")[0] in fasta_dictionary:
                return True
            bare, version = split_versioned_id(header_id)
            if version is not None and bare in fasta_dictionary:
                return True
    except (OSError, EOFError, ValueError, zlib.error):
        # An unreadable header cannot prove the cache is stale; keep using it.
        return False
    return False


class FastaDictionaryCache:
    """Derived FASTA sequence cache backed by ``datacache.Cache``.

    Centralizes cache-path naming, read-only inspection, canonical
    ``.seq.sqlite`` indexed storage, legacy ``.json.gz`` and ``.pickle``
    compatibility, and index cleanup under a single ``datacache.Cache`` root.

    Parameters
    ----------
    cache_directory : str or os.PathLike
        Directory holding derived FASTA sequence indexes.
    """

    def __init__(self, cache_directory):
        self.cache = datacache.Cache(cache_root=str(cache_directory))

    @property
    def cache_directory(self):
        """Resolved cache root directory string."""
        return self.cache.cache_directory_path

    def _named_path(self, fasta_path, suffix, source=None, *, content_path=None):
        source = source or fasta_path
        if "://" in source:
            base = Path(fasta_path).name
            candidate = base + suffix
            if len(candidate) > 150 or len(candidate.encode("utf-8")) > 180:
                digest = hashlib.sha256(base.encode("utf-8")).hexdigest()[:32]
                candidate = (
                    "remote-"
                    + digest
                    + "-"
                    + safe_filename_tail(base, 48)
                    + suffix
                )
            return self.cache.local_path(filename=candidate)

        content = abspath(content_path or fasta_path)
        try:
            digest = file_content_digest(content)[:32]
        except OSError:
            # Read-only inspection of a missing/unreadable source stays side-effect-free.
            digest = "missing"
        candidate = (
            local_index_prefix(source)
            + digest
            + "-"
            + safe_filename_tail(source, 48)
            + suffix
        )
        return self.cache.local_path(filename=candidate)

    def target_path(self, fasta_path, source=None, *, content_path=None):
        """Return the canonical ``.seq.sqlite`` cache path for a FASTA source.

        Never touches the filesystem except to hash a local FASTA's bytes so
        local edits select a distinct cache generation.

        Parameters
        ----------
        fasta_path : str
            Local filesystem path to the FASTA file.
        source : str, optional
            Original configured path or URL (defaults to ``fasta_path``).
        content_path : str, optional
            Path whose bytes determine the content digest for local sources
            (defaults to ``fasta_path``).

        Returns
        -------
        str
            Destination ``.seq.sqlite`` path inside :attr:`cache_directory`.
        """
        return self._named_path(
            fasta_path, FASTA_INDEX_SUFFIX, source=source, content_path=content_path
        )

    def legacy_json_target_path(self, fasta_path, source=None, *, content_path=None):
        """Return the previous-generation ``.json.gz`` path for ``fasta_path``."""
        return self._named_path(
            fasta_path,
            LEGACY_JSON_FASTA_INDEX_SUFFIX,
            source=source,
            content_path=content_path,
        )

    def legacy_json_path(self, fasta_path, source=None, *, content_path=None):
        """Locate an existing ``.json.gz`` cache for ``fasta_path``, if any."""
        candidate = self.legacy_json_target_path(
            fasta_path, source=source, content_path=content_path
        )
        return candidate if lexists(candidate) else None

    def legacy_path(self, fasta_path, source=None, *, content_path=None):
        """Locate an existing legacy ``.pickle`` cache for ``fasta_path``, if any.

        Parameters
        ----------
        fasta_path : str
            Local filesystem path to the FASTA file.
        source : str, optional
            Original configured path or URL (defaults to ``fasta_path``).
        content_path : str, optional
            Path whose bytes determine the content digest for local sources.

        Returns
        -------
        str or None
            Existing legacy ``.pickle`` path, or ``None`` if none applies.
        """
        source = source or fasta_path
        directory = Path(self.cache_directory)
        legacy_basename = join(
            self.cache_directory, Path(fasta_path).name + LEGACY_FASTA_INDEX_SUFFIX
        )
        if "://" in source:
            return legacy_basename if lexists(legacy_basename) else None

        content = abspath(content_path or fasta_path)
        try:
            full_digest = file_content_digest(content)
        except OSError:
            full_digest = None
        if full_digest is not None:
            old_tail = safe_filename_tail(source, 72)
            hashed_legacy = join(
                self.cache_directory,
                legacy_local_index_prefix(source)
                + full_digest
                + "-"
                + old_tail
                + LEGACY_FASTA_INDEX_SUFFIX,
            )
            if lexists(hashed_legacy):
                return hashed_legacy

        has_keyed = (
            any(directory.glob(local_index_prefix(source) + "*" + FASTA_INDEX_SUFFIX))
            or any(
                directory.glob(
                    local_index_prefix(source) + "*" + LEGACY_JSON_FASTA_INDEX_SUFFIX
                )
            )
            or any(
                directory.glob(
                    legacy_local_index_prefix(source) + "*" + LEGACY_FASTA_INDEX_SUFFIX
                )
            )
        )
        if lexists(legacy_basename) and not has_keyed:
            return legacy_basename
        return None

    def index_path(self, fasta_path, source=None, *, content_path=None):
        """Select the active index path without creating or migrating files.

        Prefers an existing canonical ``.seq.sqlite`` index, falls back to an
        existing ``.json.gz`` cache, then to an existing legacy ``.pickle``
        cache, and otherwise returns the canonical ``.seq.sqlite`` target path.

        Parameters
        ----------
        fasta_path : str
            Local filesystem path to the FASTA file.
        source : str, optional
            Original configured path or URL (defaults to ``fasta_path``).
        content_path : str, optional
            Path whose bytes determine the content digest for local sources.

        Returns
        -------
        str
            Selected cache file path inside :attr:`cache_directory`.
        """
        target = self.target_path(fasta_path, source, content_path=content_path)
        if lexists(target):
            return target
        legacy_json = self.legacy_json_path(
            fasta_path, source, content_path=content_path
        )
        if legacy_json is not None:
            return legacy_json
        legacy = self.legacy_path(fasta_path, source, content_path=content_path)
        if legacy is not None:
            return legacy
        return target

    def index_files(self, fasta_path, source=None):
        """Return all existing index files owned by ``source`` (current and legacy).

        Includes older byte-digest generations for local sources so index
        deletion removes every derived cache owned by this source.

        Parameters
        ----------
        fasta_path : str
            Local filesystem path to the FASTA file.
        source : str, optional
            Original configured path or URL (defaults to ``fasta_path``).

        Returns
        -------
        list of str
            Existing index file paths owned by this source.
        """
        directory = Path(self.cache_directory)
        source = source or fasta_path
        if "://" not in source:
            paths = sorted(
                list(directory.glob(local_index_prefix(source) + "*" + FASTA_INDEX_SUFFIX))
                + list(
                    directory.glob(
                        local_index_prefix(source)
                        + "*"
                        + LEGACY_JSON_FASTA_INDEX_SUFFIX
                    )
                )
                + list(
                    directory.glob(
                        legacy_local_index_prefix(source)
                        + "*"
                        + LEGACY_FASTA_INDEX_SUFFIX
                    )
                )
            )
            if paths:
                return [str(path) for path in paths]
            legacy = directory / (Path(fasta_path).name + LEGACY_FASTA_INDEX_SUFFIX)
            return [str(legacy)] if lexists(legacy) else []

        candidates = [
            self.target_path(fasta_path, source),
            self.legacy_json_target_path(fasta_path, source),
            join(self.cache_directory, Path(fasta_path).name + LEGACY_FASTA_INDEX_SUFFIX),
        ]
        return [path for path in dict.fromkeys(candidates) if lexists(path)]

    def inspect(self, fasta_path, source=None, *, content_path=None):
        """Inspect the selected FASTA index file offline via ``datacache.inspect_file``.

        Parameters
        ----------
        fasta_path : str
            Local filesystem path to the FASTA file.
        source : str, optional
            Original configured path or URL (defaults to ``fasta_path``).
        content_path : str, optional
            Path whose bytes determine the content digest for local sources.

        Returns
        -------
        datacache.FileInspection
            Read-only file inspection result.
        """
        return datacache.inspect_file(
            self.index_path(fasta_path, source, content_path=content_path)
        )

    def load(self, path):
        """Load a cached FASTA dictionary from ``path``.

        Parameters
        ----------
        path : str or os.PathLike
            Path to a ``.seq.sqlite``, ``.json.gz``, or legacy ``.pickle`` cache.

        Returns
        -------
        dict of str to str
            Mapping from sequence identifier to sequence string.
        """
        return load_fasta_dictionary(path)

    def save(self, sequences, fasta_path, source=None, *, content_path=None):
        """Save ``sequences`` to the canonical ``.seq.sqlite`` index path.

        Parameters
        ----------
        sequences : dict of str to str or iterable of tuple[str, str]
            Mapping or stream of sequence identifiers and sequences.
        fasta_path : str
            Local filesystem path to the FASTA file.
        source : str, optional
            Original configured path or URL (defaults to ``fasta_path``).
        content_path : str, optional
            Path whose bytes determine the content digest for local sources.

        Returns
        -------
        str
            Path string of the published ``.seq.sqlite`` index file.
        """
        target = self.target_path(fasta_path, source, content_path=content_path)
        return save_fasta_index(sequences, target, source_path=fasta_path)

    def delete(self, fasta_path, source=None):
        """Delete all existing index files owned by ``source``.

        Parameters
        ----------
        fasta_path : str
            Local filesystem path to the FASTA file.
        source : str, optional
            Original configured path or URL (defaults to ``fasta_path``).

        Returns
        -------
        list of tuple[str, int]
            ``(path, size_in_bytes)`` pairs for each removed index file.
        """
        deleted = []
        for path in self.index_files(fasta_path, source):
            if lexists(path):
                size = lstat(path).st_size
                remove(path)
                deleted.append((path, size))
        return deleted


def fasta_index_files(fasta_path, cache_directory=None, source=None):
    """Return existing FASTA index files owned by ``source``, including older revisions.

    Parameters
    ----------
    fasta_path : str
        Local filesystem path to the FASTA file.
    cache_directory : str, optional
        Cache directory containing the indexes (defaults to ``dirname(fasta_path)``).
    source : str, optional
        Original configured path or URL (defaults to ``fasta_path``).

    Returns
    -------
    list of str
        Existing index paths (``.seq.sqlite``, ``.json.gz``, and legacy ``.pickle``).
    """
    cache = FastaDictionaryCache(cache_directory or dirname(fasta_path))
    return cache.index_files(fasta_path, source)


def fasta_index_path(fasta_path, cache_directory=None, source=None, *, content_path=None):
    """Select the active FASTA index path without creating or migrating files.

    Parameters
    ----------
    fasta_path : str
        Local filesystem path to the FASTA file.
    cache_directory : str, optional
        Cache directory containing the index (defaults to ``dirname(fasta_path)``).
    source : str, optional
        Original configured path or URL (defaults to ``fasta_path``).
    content_path : str, optional
        Path whose bytes determine the content digest for local sources.

    Returns
    -------
    str
        Active index path inside the cache directory.
    """
    cache = FastaDictionaryCache(cache_directory or dirname(fasta_path))
    return cache.index_path(fasta_path, source, content_path=content_path)
