"""Read sparse transcript/CDS genetic-code declarations without cache writes."""

from contextlib import closing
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
from .gtf_stream import cached_gtf_metadata_scan


_COLUMNS = ("transl_table", "translation_table")
_MAX_STATE_CHANGE_RETRIES = 3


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


def extract_translation_table_declarations(dataframes):
    """Extract the sparse ``transcript_id -> {raw values}`` map from indexed feature DataFrames.

    Returns ``None`` when neither ``transcript`` nor ``CDS`` is present, when
    required columns are absent, or when a declaration lacks ``transcript_id``
    (preserving lazy error reporting on query time).
    """
    import pandas as pd

    found_table = False
    result = {}
    for feature in ("transcript", "CDS"):
        feature_df = dataframes.get(feature)
        if feature_df is None:
            continue
        if not {"transcript_id", *_COLUMNS}.issubset(feature_df.columns):
            return None
        found_table = True
        t1 = feature_df["transl_table"]
        t2 = feature_df["translation_table"]
        mask = (t1.notna() & (t1 != "")) | (t2.notna() & (t2 != ""))
        if not bool(mask.any()):
            continue
        subset = feature_df.loc[mask, ["transcript_id", "transl_table", "translation_table"]]
        for tid, v1, v2 in subset.itertuples(index=False, name=None):
            raw_tid = None if pd.isna(tid) else str(tid)
            clean_v1 = None if pd.isna(v1) else v1
            clean_v2 = None if pd.isna(v2) else v2
            values = [
                item.strip()
                for value in (clean_v1, clean_v2)
                if value is not None
                for item in str(value).split(",")
                if item.strip()
            ]
            if not values:
                continue
            if not raw_tid or not raw_tid.strip():
                return None
            result.setdefault(raw_tid, set()).update(values)
    return result if found_table else None


def serialize_translation_table_declarations(declarations):
    """Serialize a sparse ``transcript_id -> set[str]`` map to deterministic JSON."""
    payload = {
        str(tid): sorted(values)
        for tid, values in sorted(declarations.items())
        if values
    }
    return json.dumps(payload, separators=(",", ":"))


def deserialize_translation_table_declarations(payload):
    """Deserialize JSON stored in ``GENETIC_CODE_SOURCE_TABLE.codes``."""
    raw = json.loads(payload)
    return {str(tid): set(values) for tid, values in raw.items()}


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
            source_columns = {
                info[1]
                for info in connection.execute(
                    'PRAGMA table_info("' + GENETIC_CODE_SOURCE_TABLE + '")'
                )
            }
            if "state" not in source_columns:
                return None
            has_codes_column = "codes" in source_columns
            select_sql = (
                'SELECT state, codes FROM "' + GENETIC_CODE_SOURCE_TABLE + '"'
                if has_codes_column
                else 'SELECT state FROM "' + GENETIC_CODE_SOURCE_TABLE + '"'
            )
            row = connection.execute(select_sql).fetchone()
            if row is None or json.loads(row[0]) != file_fingerprint(self.path):
                return None
            tables = []
            for feature in ("transcript", "CDS"):
                columns = {
                    info[1]
                    for info in connection.execute('PRAGMA table_info("%s")' % feature)
                }
                if not columns:
                    continue
                if not {"transcript_id", *_COLUMNS}.issubset(columns):
                    return None
                tables.append(feature)
            if not tables:
                return None
            if has_codes_column and row[1] is not None:
                return deserialize_translation_table_declarations(row[1])
            result = {}
            for feature in tables:
                for decl_row in connection.execute(
                    'SELECT transcript_id, transl_table, translation_table FROM "%s" '
                    "WHERE COALESCE(transl_table, '') != '' OR COALESCE(translation_table, '') != ''"
                    % feature
                ):
                    add_translation_table_declarations(result, decl_row[0], decl_row[1:])
            return result

    def read_gtf(self):
        """Stream transcript/CDS translation-table declarations directly from the GTF.

        Uses a single chunked binary scan shared with transcript-tag metadata
        (#561, #593) without materializing a DataFrame or writing cache files.
        """
        codes, code_error, _tags = cached_gtf_metadata_scan(self.path)
        if code_error is not None:
            raise ValueError(code_error)
        return codes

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
