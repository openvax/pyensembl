"""Full-text cache rebuilds and distinct indexes must survive schema cleanup."""

from contextlib import closing
import sqlite3
import stat

import pandas as pd
import pytest

from pyensembl.sqlite_database import SqliteDatabase, quote_identifier
from pyensembl.sqlite_helpers import (
    connect_if_correct_version,
    db_from_dataframes_with_absolute_path,
)
from pyensembl.sqlite_table import DatabaseTable
from ._sqlite_test_helpers import db_from_dataframe


def index_columns(connection, table_name):
    return {
        row[1]: tuple(
            info[2]
            for info in connection.execute("PRAGMA index_info(%s)" % quote_identifier(row[1]))
        )
        for row in connection.execute("PRAGMA index_list(%s)" % quote_identifier(table_name))
    }


@pytest.fixture(params=["fts3", "fts4", "fts5"])
def full_text_database(tmp_path, request):
    path = tmp_path / "records.db"
    with closing(db_from_dataframe(path, "records", pd.DataFrame({"value": [42]}))) as connection:
        try:
            connection.execute('CREATE VIRTUAL TABLE "full text" USING %s(text)' % request.param)
        except sqlite3.OperationalError as error:
            if "no such module" in str(error):
                pytest.skip("SQLite build does not provide " + request.param)
            raise
        connection.execute('INSERT INTO "full text" VALUES (?)', ("original cached text",))
        connection.commit()
    path.chmod(0o640)
    return path


@pytest.mark.parametrize("overwrite", [False, True])
def test_rebuild_with_full_text_tables(full_text_database, overwrite):
    path = full_text_database
    before = path.stat()
    with closing(
        db_from_dataframe(
            path,
            "records",
            pd.DataFrame({"value": [99]}),
            overwrite=overwrite,
            version=2,
        )
    ) as connection:
        assert connection.execute("SELECT * FROM records").fetchall() == [(99,)]
        assert connection.execute("SELECT version FROM _datacache_metadata").fetchone() == (2,)
        assert connection.execute("SELECT name FROM sqlite_master ORDER BY name").fetchall() == [
            ("_datacache_metadata",),
            ("records",),
        ]
    assert path.stat().st_ino == before.st_ino
    assert stat.S_IMODE(path.stat().st_mode) == 0o640


@pytest.mark.parametrize("failure", ["constraint", "interrupt"])
def test_failed_full_text_rebuild_restores_search(full_text_database, monkeypatch, failure):
    path = full_text_database
    before = path.stat()
    original_bytes = path.read_bytes()
    error = sqlite3.IntegrityError
    if failure == "interrupt":
        def interrupt(*args, **kwargs):
            raise KeyboardInterrupt()

        monkeypatch.setattr(SqliteDatabase, "create_indices", interrupt)
        error = KeyboardInterrupt
    with pytest.raises(error):
        db_from_dataframe(
            path,
            "records",
            pd.DataFrame({"value": [1, 1]}),
            primary_key="value" if failure == "constraint" else None,
            overwrite=True,
            version=2,
        )
    with closing(connect_if_correct_version(path, 1)) as connection:
        assert connection.execute("SELECT * FROM records").fetchall() == [(42,)]
        assert connection.execute(
            'SELECT text FROM "full text" WHERE "full text" MATCH ?', ("original",)
        ).fetchall() == [("original cached text",)]
    assert path.read_bytes() == original_bytes
    assert path.stat().st_ino == before.st_ino
    assert stat.S_IMODE(path.stat().st_mode) == 0o640


def test_colliding_composite_indexes_are_all_created(tmp_path):
    frame = pd.DataFrame({"a_b": [1], "c": [2], "a": [3], "b_c": [4]})
    groups = [("a_b", "c"), ("a", "b_c"), ("a_b", "c"), ("a", "b_c")]
    with closing(
        db_from_dataframe(tmp_path / "records.db", "records", frame, indices=groups)
    ) as connection:
        indexes = index_columns(connection, "records")
        assert len(indexes) == 2
        assert set(indexes.values()) == {("a_b", "c"), ("a", "b_c")}
        assert indexes["records_index_a_b_c"] == ("a_b", "c")


def test_index_names_colliding_across_tables(tmp_path):
    frames = {"a": pd.DataFrame({"b_index_c": [1]}), "a_index_b": pd.DataFrame({"c": [2]})}
    groups = {"a": [("b_index_c",)], "a_index_b": [("c",)]}
    with closing(
        db_from_dataframes_with_absolute_path(
            tmp_path / "records.db", frames, table_names_to_indices=groups
        )
    ) as connection:
        assert list(index_columns(connection, "a").values()) == [("b_index_c",)]
        assert list(index_columns(connection, "a_index_b").values()) == [("c",)]


def test_index_collision_checks_tables_views_and_partial_indexes(tmp_path):
    db = SqliteDatabase(tmp_path / "records.db")
    try:
        db.connection.executescript(
            '''
            CREATE TABLE "odd table" ("quoted""column" INT);
            CREATE VIEW "odd table_index_quoted""column" AS SELECT 1;
            CREATE TABLE "odd table_index_quoted""column_2" (value INT);
            CREATE INDEX "odd table_index_quoted""column_3" ON "odd table" ("quoted""column")
                WHERE "quoted""column" > 0;
        '''
        )
        db.create_index("odd table", ['quoted"column'])
        db.create_index("odd table", ['quoted"column'])
        indexes = index_columns(db.connection, "odd table")
        assert len(indexes) == 2
        assert set(indexes.values()) == {('quoted"column',)}
        assert (
            sum(row[4] == 0 for row in db.connection.execute('PRAGMA index_list("odd table")')) == 1
        )
    finally:
        db.connection.close()


def test_legacy_cache_hit_does_not_add_missing_index(tmp_path):
    path = tmp_path / "records.db"
    frame = pd.DataFrame({"a_b": [1], "c": [2], "a": [3], "b_c": [4]})
    with closing(db_from_dataframe(path, "records", frame, indices=[("a_b", "c")])):
        pass
    before = path.read_bytes()
    with closing(
        db_from_dataframe(path, "records", frame, indices=[("a_b", "c"), ("a", "b_c")])
    ) as connection:
        assert list(index_columns(connection, "records").values()) == [("a_b", "c")]
    assert path.read_bytes() == before


@pytest.mark.parametrize(
    "table_order",
    [
        ("reads_index_id", "reads"),
        ("reads", "reads_index_id"),
        ("reads", "READS_INDEX_ID"),
    ],
)
def test_generated_index_avoids_colliding_with_later_table_names(tmp_path, table_order):
    df = pd.DataFrame({"id": [1]})
    path = tmp_path / ("order-%s.db" % "-".join(table_order))
    with closing(
        db_from_dataframes_with_absolute_path(
            path,
            dict.fromkeys(table_order, df),
            table_names_to_indices={"reads": [("id",)]},
        )
    ) as connection:
        indexes = index_columns(connection, "reads")
        assert indexes == {"reads_index_id_2": ("id",)}
        for table_name in table_order:
            assert connection.execute(
                "SELECT id FROM %s" % quote_identifier(table_name)
            ).fetchall() == [(1,)]


def test_version_checks_reject_empty_metadata_and_malformed_stored_versions(tmp_path):
    empty_path = tmp_path / "empty.db"
    with closing(sqlite3.connect(empty_path)) as conn:
        conn.execute("CREATE TABLE _datacache_metadata(version INT)")
        conn.commit()
    assert connect_if_correct_version(empty_path, 0) is None
    with closing(SqliteDatabase(empty_path, must_exist=True)) as db:
        assert db.has_version() is False
        assert db.version() is None

    for name, value in [("fraction.db", 1.5), ("null.db", None), ("text.db", "abc")]:
        path = tmp_path / name
        with closing(sqlite3.connect(path)) as conn:
            conn.execute("CREATE TABLE _datacache_metadata(version)")
            conn.execute("INSERT INTO _datacache_metadata VALUES (?)", (value,))
            conn.commit()
        with pytest.raises(ValueError, match="version|invalid literal"):
            connect_if_correct_version(path, 1)

    for name, value, expected in [("zero.db", 0, 0), ("str_int.db", "1", 1)]:
        path = tmp_path / name
        with closing(sqlite3.connect(path)) as conn:
            conn.execute("CREATE TABLE _datacache_metadata(version)")
            conn.execute("INSERT INTO _datacache_metadata VALUES (?)", (value,))
            conn.commit()
        with closing(connect_if_correct_version(path, expected)) as conn:
            assert conn is not None

    multi_path = tmp_path / "multi.db"
    with closing(sqlite3.connect(multi_path)) as conn:
        conn.execute("CREATE TABLE _datacache_metadata(version INT)")
        conn.execute("INSERT INTO _datacache_metadata VALUES (1)")
        conn.execute("INSERT INTO _datacache_metadata VALUES (2)")
        conn.commit()
    with pytest.raises(ValueError, match="multiple version rows"):
        connect_if_correct_version(multi_path, 1)

    overflow_path = tmp_path / "overflow.db"
    with closing(db_from_dataframe(overflow_path, "records", pd.DataFrame({"id": [1]}), version=0)):
        pass
    with pytest.raises(OverflowError):
        db_from_dataframe(overflow_path, "records", pd.DataFrame({"id": [2]}), version=2**63)
    with closing(connect_if_correct_version(overflow_path, 0)) as conn:
        assert conn.execute("SELECT id FROM records").fetchall() == [(1,)]


def test_database_create_creates_indexes_supplied_as_iterators():
    db = SqliteDatabase(":memory:")
    try:
        table = DatabaseTable(
            "reads",
            iter([("id", "INT"), ("note", "TEXT")]),
            lambda: [(1, None)],
            indices=iter([("id",), ("id", "note")]),
            nullable=iter(["note"]),
        )
        db.create(iter([table]), version=1)
        assert set(index_columns(db.connection, "reads").values()) == {
            ("id",),
            ("id", "note"),
        }
        db.create_indices("reads", iter([("note",)]))
        assert ("note",) in set(index_columns(db.connection, "reads").values())
    finally:
        db.close()


def test_database_public_schema_methods_and_validation():
    db = SqliteDatabase(":memory:")
    try:
        db.create_table(
            "items", [("id", "INT"), ("label", "TEXT")], primary="id", nullable=["label"]
        )
        db.fill_table("items", [(1, "alpha"), (2, None)])
        db.create_index("items", ("label",))
        db.write_version(7)
        assert db.has_version() is True
        assert db.version() == 7
        assert db.connection.execute("SELECT id, label FROM items ORDER BY id").fetchall() == [
            (1, "alpha"),
            (2, None),
        ]

        with pytest.raises(TypeError, match="expected an integer"):
            db.write_version(True)
        with pytest.raises(TypeError, match="expected a string"):
            db.create_table(123, [("id", "INT")])
        with pytest.raises(TypeError, match="expected an iterable"):
            db.create_table("bad", 42)
        with pytest.raises(TypeError, match="expected items of type"):
            db.create_table("bad", ["not_a_tuple"])
        with pytest.raises(ValueError, match="does not exist"):
            db.fill_table("missing", [(1,)])
        with pytest.raises(TypeError, match="Rows must be tuples"):
            db.fill_table("items", [[3, "bad"]])
        with pytest.raises(ValueError, match="tuples with 2 values"):
            db.fill_table("items", [(3, "ok"), (4,)])
    finally:
        db.close()
