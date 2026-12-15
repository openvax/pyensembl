from contextlib import closing
from tempfile import NamedTemporaryFile

import pandas as pd

from ._sqlite_test_helpers import db_from_dataframe, db_from_dataframes

dfA = pd.DataFrame({"numbers": [1, 2, 3], "strings": ["a", "b", "c"]})
dfB = pd.DataFrame({"wuzzles": ["nuzzle", "ruzzle"]})


def test_database_from_dataframes(tmp_path):
    with NamedTemporaryFile(suffix="test.db", dir=tmp_path) as f:
        with closing(
            db_from_dataframes(
                db_filename=f.name,
                dataframes={"A": dfA, "B": dfB},
                primary_keys={"A": "numbers"},
                indices={"A": [("numbers", "strings")]},
                cache_root=tmp_path,
            )
        ) as db:
            assert db.execute("SELECT * FROM A").fetchall() == [(1, "a"), (2, "b"), (3, "c")]
            assert db.execute("SELECT * FROM B").fetchall() == [("nuzzle",), ("ruzzle",)]


def test_database_from_single_dataframe(tmp_path):
    with NamedTemporaryFile(suffix="test.db", dir=tmp_path) as f:
        with closing(
            db_from_dataframe(
                db_filename=f.name,
                table_name="A",
                df=dfA,
                primary_key="numbers",
                indices=[("numbers", "strings")],
                cache_root=tmp_path,
            )
        ) as db:
            assert db.execute("SELECT * FROM A").fetchall() == [(1, "a"), (2, "b"), (3, "c")]
