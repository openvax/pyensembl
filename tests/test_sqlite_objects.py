"""Test low-level SQLite database and table object construction."""

import tempfile
import threading

from pyensembl.sqlite_database import SqliteDatabase
from pyensembl.sqlite_table import DatabaseTable


TABLE_NAME = "test"
INT_COL_NAME = "int_col"
STR_COL_NAME = "str_col"
COL_TYPES = [(INT_COL_NAME, "INT"), (STR_COL_NAME, "STR")]
KEY_COLUMN_NAME = "int_col"
NULLABLE = {STR_COL_NAME}
ROWS = [(1, "darkness"), (2, "light"), (3, None)]
INDICES = [["str_col"]]
VERSION = 2


def make_table_object():
    return DatabaseTable(
        name=TABLE_NAME,
        column_types=COL_TYPES,
        make_rows=lambda: ROWS,
        indices=INDICES,
        nullable=NULLABLE,
        primary_key=INT_COL_NAME,
    )


def test_database_table_object():
    table = make_table_object()
    assert table.name == TABLE_NAME
    assert table.indices == INDICES
    assert table.nullable == NULLABLE
    assert table.rows == ROWS


def test_create_db():
    with tempfile.NamedTemporaryFile(suffix="test.db") as f:
        db = SqliteDatabase(f.name)
        try:
            table = make_table_object()
            db.create(tables=[table], version=VERSION)
            assert db.has_table(TABLE_NAME)
            assert db.has_version()
            assert db.version() == VERSION
            sql = "SELECT %s from %s WHERE %s = '%s'" % (
                INT_COL_NAME,
                TABLE_NAME,
                STR_COL_NAME,
                "light",
            )
            cursor = db.connection.execute(sql)
            assert cursor.fetchone()[0] == 2
        finally:
            db.close()


def test_query_db_from_another_thread():
    with tempfile.NamedTemporaryFile(suffix="test.db") as f:
        db = SqliteDatabase(f.name)
        try:
            table = make_table_object()
            db.create(tables=[table], version=VERSION)

            results = {}

            def query_in_thread():
                cursor = db.connection.execute(
                    "SELECT %s FROM %s WHERE %s = '%s'"
                    % (INT_COL_NAME, TABLE_NAME, STR_COL_NAME, "light")
                )
                results["value"] = cursor.fetchone()[0]

            thread = threading.Thread(target=query_in_thread)
            thread.start()
            thread.join()
            assert results["value"] == 2
        finally:
            db.close()


def test_create_db_with_reserved_and_spaced_identifiers():
    table_name = "weird table"
    column_types = [("order", "INT"), ("group by", "STR")]
    rows = [(1, "a"), (2, "b")]
    table = DatabaseTable(
        name=table_name,
        column_types=column_types,
        make_rows=lambda: rows,
        indices=[["group by"]],
        nullable={"group by"},
        primary_key="order",
    )
    with tempfile.NamedTemporaryFile(suffix="test.db") as f:
        db = SqliteDatabase(f.name)
        try:
            db.create(tables=[table], version=VERSION)
            assert db.has_table(table_name)
            cursor = db.connection.execute(
                'SELECT "order" FROM "weird table" WHERE "group by" = ?', ("b",)
            )
            assert cursor.fetchone()[0] == 2
        finally:
            db.close()
