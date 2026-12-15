"""Read sparse transcript/CDS genetic-code declarations without cache writes."""

from contextlib import closing
import gzip
import json
from os import fspath
from os.path import join, isfile, abspath
import re

from . import sqlite_helpers
from .common import file_fingerprint
from .database import (
    DATABASE_SCHEMA_VERSION, GENETIC_CODE_SOURCE_TABLE, annotation_db_filename,
)
from .genetic_code import translation_table


_COLUMNS = ("transl_table", "translation_table")
_COLUMN_BYTES = (b"transl_table", b"translation_table")
_FEATURE_BYTES = frozenset((b"transcript", b"CDS"))
_GZIP_MAGIC = b"\x1f\x8b"
_ATTR_CHUNK_SIZE = 4096
_MAX_STATE_CHANGE_RETRIES = 3


def _open_gtf_binary(path):
    """Open a plain or gzip-compressed GTF file for streaming binary line reads."""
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


def _consume_attribute_chunk(chunk, result, path):
    """Parse one bounded batch of GTF attribute strings into ``result``."""
    from gtfparse.attribute_parsing import expand_attribute_strings

    expanded = expand_attribute_strings(
        chunk,
        missing_value=None,
        usecols=("transcript_id", *_COLUMNS),
    )
    ids = expanded.get("transcript_id")
    col_lists = [expanded.get(column) for column in _COLUMNS]
    for i in range(len(chunk)):
        identifier = ids[i] if ids is not None else None
        values = [col[i] if col is not None else None for col in col_lists]
        if any(v is not None and str(v).strip() for v in values):
            if not identifier or "," in str(identifier):
                raise ValueError("Malformed translation-table declaration in %s" % path)
        add_translation_table_declarations(result, identifier, values)


def add_translation_table_declarations(result, identifier, values):
    """Record raw GTF translation-table attribute values for a transcript."""
    # gtfparse joins repeated attributes with commas. Retain every declaration
    # so agreement/conflicts have identical semantics in new and old indexes.
    values = [item.strip() for value in values if value is not None
              for item in str(value).split(",") if item.strip()]
    if values:
        if not identifier:
            raise ValueError("Translation-table declaration has no transcript_id")
        result.setdefault(identifier, set()).update(values)


class AnnotationGeneticCodes:
    """One in-memory sparse map, invalidated when the source/index changes.

    Complete indexes with a matching source fingerprint avoid reading the
    GTF body. Others use a streaming scan, never a reindex or sidecar.
    Transcript IDs here are their stored forms, already resolved by Genome.
    """

    def __init__(self, path, source, cache_directory):
        self.path = fspath(path)
        source = fspath(source)
        self.source = source if "://" in source else abspath(source)
        self.index = join(cache_directory, annotation_db_filename(self.path, self.source))
        self._state = None
        self._values = {}

    def file_state(self):
        """Return ``(gtf_fingerprint, index_fingerprint)`` for cache invalidation."""
        try:
            source = file_fingerprint(self.path)
        except FileNotFoundError as error:
            raise FileNotFoundError(
                "Cannot check source translation-table declarations: installed GTF is missing: " + self.path
            ) from error
        return source, file_fingerprint(self.index) if isfile(self.index) else None

    def read_index(self):
        """Read sparse transcript/CDS translation-table declarations from SQLite, or None if unavailable."""
        if not isfile(self.index):
            return None
        connection = sqlite_helpers.connect_if_correct_version(
            self.index, DATABASE_SCHEMA_VERSION, read_only=True,
        )
        if connection is None:
            return None
        with closing(connection):
            marker = connection.execute(
                "SELECT 1 FROM sqlite_master WHERE type='table' AND name=?",
                (GENETIC_CODE_SOURCE_TABLE,),
            ).fetchone()
            if marker is None:
                return None
            row = connection.execute('SELECT state FROM "' + GENETIC_CODE_SOURCE_TABLE + '"').fetchone()
            if row is None or json.loads(row[0]) != file_fingerprint(self.path):
                return None
            tables = []
            for feature in ("transcript", "CDS"):
                columns = {row[1] for row in connection.execute('PRAGMA table_info("%s")' % feature)}
                if not columns:
                    continue
                if not {"transcript_id", *_COLUMNS}.issubset(columns):
                    return None
                tables.append(feature)
            if not tables:
                return None
            result = {}
            for feature in tables:
                for row in connection.execute(
                    'SELECT transcript_id, transl_table, translation_table FROM "%s" '
                    "WHERE COALESCE(transl_table, '') != '' OR COALESCE(translation_table, '') != ''" % feature
                ):
                    add_translation_table_declarations(result, row[0], row[1:])
            return result

    def read_gtf(self):
        """Stream transcript/CDS translation-table declarations directly from the GTF.

        Scans the GTF line-by-line without materializing the full file in
        PyArrow/pandas (#561). Only ``transcript`` and ``CDS`` lines whose
        bytes mention ``transl_table`` or ``translation_table`` are parsed.
        """
        result = {}
        chunk = []
        handle = _open_gtf_binary(self.path)
        underlying = getattr(handle, "fileobj", None)
        try:
            for line in handle:
                if not line or line[0:1] == b"#":
                    continue
                if _COLUMN_BYTES[0] not in line and _COLUMN_BYTES[1] not in line:
                    continue
                parts = line.split(b"\t", 8)
                if len(parts) < 9 or parts[2] not in _FEATURE_BYTES:
                    continue
                chunk.append(parts[8].decode("utf-8", errors="replace").strip())
                if len(chunk) >= _ATTR_CHUNK_SIZE:
                    _consume_attribute_chunk(chunk, result, self.path)
                    chunk.clear()
            if chunk:
                _consume_attribute_chunk(chunk, result, self.path)
        finally:
            handle.close()
            if underlying is not None:
                underlying.close()
        return result

    def get(self, transcript_id):
        for _ in range(_MAX_STATE_CHANGE_RETRIES):
            state = self.file_state()
            if state == self._state:
                break
            values = self.read_index()
            if values is None:
                values = self.read_gtf()
            if self.file_state() == state:
                self._values, self._state = values, state
                break
        else:
            raise OSError("Annotation changed while reading translation-table declarations")
        codes = set()
        for value in self._values.get(transcript_id, ()):
            if not re.fullmatch(r"[1-9][0-9]*", value):
                raise ValueError("Invalid translation table for transcript %s: %r" % (transcript_id, value))
            codes.add(translation_table(int(value)))
        if len(codes) > 1:
            raise ValueError("Conflicting translation tables for transcript %s: %s" % (transcript_id, sorted(codes)))
        return next(iter(codes), None)
