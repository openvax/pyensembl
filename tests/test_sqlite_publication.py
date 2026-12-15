"""Atomic first publication of SQLite databases where hard links are unsupported."""

from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
import errno
import os
import sqlite3
import threading

import pandas as pd
import pytest

from datacache import filesystem

from pyensembl.sqlite_helpers import create_cached_db
from pyensembl.sqlite_table import DatabaseTable
from ._sqlite_test_helpers import db_from_dataframe


def no_links(*args, **kwargs):
    raise OSError(errno.EPERM, "hard links unsupported")


@pytest.fixture
def without_links(monkeypatch):
    monkeypatch.setattr(os, "link", no_links)


@pytest.mark.parametrize("overwrite", [False, True])
def test_new_database_visible_only_after_complete_build(tmp_path, without_links, overwrite):
    dest = tmp_path / "new.db"

    def rows():
        assert not dest.exists()
        yield (42,)
        assert not dest.exists()

    table = DatabaseTable("records", [("value", "INT")], rows)
    with closing(create_cached_db(dest, [table], overwrite=overwrite)) as connection:
        assert connection.execute("SELECT * FROM records").fetchall() == [(42,)]
        assert connection.execute("PRAGMA integrity_check").fetchone() == ("ok",)
    assert list(tmp_path.iterdir()) == [dest]


@pytest.mark.parametrize("symlink", [False, True])
def test_concurrent_creators_reuse_one_complete_database(tmp_path, without_links, symlink):
    path = tmp_path / "data.db"
    target = tmp_path / "target.db"
    if symlink:
        path.symlink_to(target.name)
    barrier = threading.Barrier(2, timeout=10)

    def create(value):
        def rows():
            assert not path.exists()
            barrier.wait()
            yield (value,)

        table = DatabaseTable("records", [("value", "INT")], rows)
        with closing(create_cached_db(path, [table])) as connection:
            return connection.execute("SELECT value FROM records").fetchone()[0]

    with ThreadPoolExecutor(max_workers=2) as executor:
        first = executor.submit(create, 1)
        second = executor.submit(create, 2)
        assert first.result(timeout=15) == second.result(timeout=15)
    assert set(tmp_path.iterdir()) == ({path, target} if symlink else {path})
    if symlink:
        assert path.is_symlink()


@pytest.mark.parametrize("code", [errno.EPERM, errno.ENOTSUP, errno.ENOSYS, errno.EOPNOTSUPP])
def test_unsupported_hardlink_errors_use_native_rename(tmp_path, monkeypatch, code):
    def reject(*args):
        raise OSError(code, "unsupported")

    monkeypatch.setattr(os, "link", reject)
    with closing(db_from_dataframe(tmp_path / "data.db", "records", pd.DataFrame({"id": [1]}))):
        pass
    assert len(list(tmp_path.iterdir())) == 1


@pytest.mark.parametrize("code", [errno.ENOTSUP, errno.EINVAL, errno.EPERM, errno.ENOSYS])
def test_no_atomic_primitive_reports_local_build_and_cleans_up(tmp_path, without_links, monkeypatch, code):
    def reject(*args):
        raise OSError(code, "no exclusive rename")

    monkeypatch.setattr(filesystem, "rename_noreplace", reject)
    with pytest.raises(OSError, match="local scratch.*materialize") as error:
        db_from_dataframe(tmp_path / "data.db", "records", pd.DataFrame({"id": [1]}))
    assert error.value.errno == errno.ENOTSUP
    assert error.value.__cause__ is not None
    assert error.value.__cause__.errno == code
    assert list(tmp_path.iterdir()) == []


def test_failed_build_leaves_no_visible_database(tmp_path, without_links):
    with pytest.raises(sqlite3.IntegrityError):
        db_from_dataframe(
            tmp_path / "data.db",
            "records",
            pd.DataFrame({"id": [1, 1]}),
            primary_key="id",
        )
    assert list(tmp_path.iterdir()) == []
