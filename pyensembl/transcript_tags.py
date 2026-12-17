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

"""Parse and stream transcript GTF ``tag`` and ``ccds_id`` metadata."""

from collections.abc import Iterable
from contextlib import closing
import gzip
import math
from os import fspath
from os.path import abspath, isfile, join
from typing import Any

from . import sqlite_helpers
from .common import file_fingerprint
from .database import DATABASE_SCHEMA_VERSION, annotation_db_filename


_GZIP_MAGIC = b"\x1f\x8b"
_ATTR_CHUNK_SIZE = 4096
_MAX_STATE_CHANGE_RETRIES = 3


def parse_ccds_id(value: Any) -> str | None:
    """Coerce a raw ``ccds_id`` attribute into a stripped string or ``None``.

    Parameters
    ----------
    value : Any
        Raw value read from SQLite or passed to :class:`~pyensembl.Transcript`.

    Returns
    -------
    str or None
        Cleaned CCDS identifier (e.g. ``"CCDS41236"`` or ``"CCDS41236.1"``),
        or ``None`` when absent, empty, ``"NA"``, or NaN.
    """
    if value is None:
        return None
    if isinstance(value, float) and math.isnan(value):
        return None
    text = str(value).strip()
    if not text or text.upper() == "NA":
        return None
    return text


def parse_transcript_tags(value: Any) -> frozenset[str]:
    """Parse a GTF ``tag`` attribute value or iterable of tag names.

    ``gtfparse`` joins repeated GTF ``tag`` attributes with commas (for
    example ``"CCDS,gencode_basic,MANE_Select,Ensembl_canonical"``). This
    helper normalizes either that comma-separated string or any iterable of
    tag strings into an immutable :class:`frozenset`.

    Parameters
    ----------
    value : Any
        Raw string from SQLite/GTF, iterable of tag names, or ``None``.

    Returns
    -------
    frozenset of str
        Distinct non-empty tag strings.
    """
    if value is None:
        return frozenset()
    if isinstance(value, float) and math.isnan(value):
        return frozenset()
    if isinstance(value, str):
        if not value.strip():
            return frozenset()
        return frozenset(part.strip() for part in value.split(",") if part.strip())
    if isinstance(value, (bytes, bytearray)):
        text = value.decode("utf-8", errors="replace")
        return frozenset(part.strip() for part in text.split(",") if part.strip())
    if isinstance(value, Iterable):
        tags: set[str] = set()
        for item in value:
            if item is None:
                continue
            if isinstance(item, float) and math.isnan(item):
                continue
            for part in str(item).split(","):
                stripped = part.strip()
                if stripped:
                    tags.add(stripped)
        return frozenset(tags)
    text = str(value).strip()
    return frozenset({text}) if text else frozenset()


def open_gtf_binary(path: str):
    """Open a plain or gzip-compressed GTF file for streaming binary reads."""
    raw = open(path, "rb")
    try:
        magic = raw.read(2)
        raw.seek(0)
        if magic == _GZIP_MAGIC:
            return gzip.GzipFile(fileobj=raw, mode="rb")
    except Exception:
        raw.close()
        raise
    return raw


def consume_tag_attribute_chunk(
    chunk: list[str],
    result: dict[str, set[str]],
) -> None:
    """Parse one bounded batch of GTF transcript attribute strings into ``result``."""
    from gtfparse.attribute_parsing import expand_attribute_strings

    expanded = expand_attribute_strings(
        chunk,
        missing_value=None,
        usecols=("transcript_id", "tag"),
    )
    ids = expanded.get("transcript_id")
    tag_values = expanded.get("tag")
    if ids is None or tag_values is None:
        return
    for identifier, raw_tags in zip(ids, tag_values):
        if not identifier or not raw_tags:
            continue
        parsed = parse_transcript_tags(raw_tags)
        if parsed:
            result.setdefault(str(identifier), set()).update(parsed)


class AnnotationTranscriptTags:
    """Streaming in-memory transcript-tag map for pre-tag SQLite indexes.

    Pre-existing schema-3 SQLite databases that predate the ``tag`` column stay
    read-only and valid without rebuilding. On first tag lookup against such an
    index, this reader streams ``transcript`` rows directly from the installed
    GTF (never materializing a full DataFrame and never writing cache files),
    invalidating automatically if the GTF or database file changes.
    """

    def __init__(self, path: str, source: str, cache_directory: str):
        self.path = fspath(path)
        source_str = fspath(source)
        self.source = source_str if "://" in source_str else abspath(source_str)
        self.index = join(
            cache_directory, annotation_db_filename(self.path, self.source)
        )
        self._state: Any = False
        self._values: dict[str, frozenset[str]] = {}

    def file_state(self):
        """Return ``(gtf_fingerprint, index_fingerprint)`` or ``None`` if GTF is absent."""
        if not isfile(self.path):
            return None
        try:
            source_fp = file_fingerprint(self.path)
        except FileNotFoundError:
            return None
        index_fp = file_fingerprint(self.index) if isfile(self.index) else None
        return source_fp, index_fp

    def read_index(self) -> dict[str, frozenset[str]] | None:
        """Read transcript ``tag`` values from SQLite when the column exists."""
        if not isfile(self.index):
            return None
        connection = sqlite_helpers.connect_if_correct_version(
            self.index, DATABASE_SCHEMA_VERSION, read_only=True
        )
        if connection is None:
            return None
        with closing(connection):
            columns = {
                row[1]
                for row in connection.execute('PRAGMA table_info("transcript")')
            }
            if not {"transcript_id", "tag"}.issubset(columns):
                return None
            result: dict[str, frozenset[str]] = {}
            for transcript_id, raw_tags in connection.execute(
                'SELECT transcript_id, tag FROM "transcript" '
                "WHERE COALESCE(tag, '') != ''"
            ):
                parsed = parse_transcript_tags(raw_tags)
                if parsed:
                    result[str(transcript_id)] = parsed
            return result

    def read_gtf(self) -> dict[str, frozenset[str]]:
        """Stream ``transcript`` rows from the installed GTF and extract ``tag`` sets."""
        if not isfile(self.path):
            return {}
        collected: dict[str, set[str]] = {}
        chunk: list[str] = []
        handle = open_gtf_binary(self.path)
        underlying = getattr(handle, "fileobj", None)
        try:
            for line in handle:
                if not line or line[0:1] == b"#":
                    continue
                if b"\ttranscript\t" not in line or b"tag" not in line:
                    continue
                parts = line.split(b"\t", 8)
                if len(parts) < 9 or parts[2] != b"transcript":
                    continue
                chunk.append(parts[8].decode("utf-8", errors="replace").strip())
                if len(chunk) >= _ATTR_CHUNK_SIZE:
                    consume_tag_attribute_chunk(chunk, collected)
                    chunk.clear()
            if chunk:
                consume_tag_attribute_chunk(chunk, collected)
        finally:
            handle.close()
            if underlying is not None:
                underlying.close()
        return {tid: frozenset(tags) for tid, tags in collected.items()}

    def get(self, transcript_id: str) -> frozenset[str]:
        """Return the ``frozenset`` of GTF tags for ``transcript_id``."""
        for _ in range(_MAX_STATE_CHANGE_RETRIES):
            state = self.file_state()
            if state == self._state:
                break
            values = self.read_index()
            if values is None:
                values = {} if state is None else self.read_gtf()
            if self.file_state() == state:
                self._values, self._state = values, state
                break
        else:
            raise OSError("Annotation changed while reading transcript tags")
        return self._values.get(transcript_id, frozenset())
