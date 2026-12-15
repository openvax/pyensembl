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

"""Table specification and DataFrame conversion helpers for SQLite databases."""

import datetime

from .sqlite_database import fold_identifier
from .sqlite_types import db_type


def make_sqlite_value_converter():
    """Return a scalar converter preserving integer precision and mapping NA to None.

    NumPy and pandas are imported lazily when a DataFrame is converted so
    importing ``pyensembl`` stays fast.
    """
    import numpy as np
    import pandas as pd

    def convert(value):
        if value is None or value is pd.NA or value is pd.NaT:
            return None
        if isinstance(value, np.generic):
            value = value.item()
        if isinstance(value, float) and pd.isnull(value):
            return None
        if isinstance(value, (datetime.datetime, datetime.date)):
            return value.isoformat()
        return value

    return convert


def validate_column_names(columns):
    """Require the non-empty string column names a database table needs."""
    if len(columns) == 0 or not all(isinstance(column, str) and column for column in columns):
        raise ValueError("DataFrame columns must be non-empty strings")


class DatabaseTable:
    """Converts between a DataFrame and a sqlite3 database table."""

    def __init__(
        self,
        name,
        column_types,
        make_rows,
        indices=None,
        nullable=None,
        primary_key=None,
        row_count=None,
    ):
        self.name = name
        self.column_types = (
            list(column_types) if hasattr(column_types, "__next__") else column_types
        )
        self.make_rows = make_rows
        self.indices = (
            []
            if indices is None
            else (list(indices) if hasattr(indices, "__next__") else indices)
        )
        self.nullable = (
            set()
            if nullable is None
            else (set(nullable) if hasattr(nullable, "__next__") else nullable)
        )
        self.primary_key = primary_key
        self.row_count = row_count

    @property
    def rows(self):
        """Delay constructing list of row tuples."""
        return list(self.iter_rows())

    def iter_rows(self):
        """Iterate rows without materializing the full table."""
        return iter(self.make_rows())

    @classmethod
    def from_dataframe(cls, name, df, indices, primary_key=None):
        """Infer types and normalize column and constraint names consistently."""
        validate_column_names(df.columns)
        normalized = [column.replace(" ", "_") for column in df.columns]
        if len(set(fold_identifier(column) for column in normalized)) != len(normalized):
            raise ValueError("DataFrame column names collide after normalization")
        names = dict(zip(df.columns, normalized))

        def column_name(column):
            # Accept original names and their legacy normalized spellings.
            if column in names:
                return names[column]
            if column in normalized:
                return column
            raise ValueError("Unknown column %r in table %r" % (column, name))

        primary_key = column_name(primary_key) if primary_key is not None else None
        indices = list(indices)
        if any(isinstance(group, str) for group in indices):
            raise ValueError("Each index must be a sequence of column names, not a string")
        indices = [tuple(column_name(column) for column in group) for group in indices]
        if any(not group for group in indices):
            raise ValueError("Index column groups must be non-empty")

        column_types = []
        nullable = set()

        for col in df.columns:
            values = df[col]
            if values.isnull().any():
                nullable.add(names[col])
            column_db_type = db_type(values.dtype)
            column_types.append((col.replace(" ", "_"), column_db_type))

        convert = make_sqlite_value_converter()

        def make_rows():
            # df.values coerces mixed numeric columns to floats and exposes
            # numpy integers that sqlite3 binds as blobs. Iterate tuples of
            # column scalars, excluding the DataFrame's index.
            return (
                tuple(convert(value) for value in row)
                for row in df.itertuples(index=False, name=None)
            )

        return cls(
            name=name,
            column_types=column_types,
            make_rows=make_rows,
            indices=indices,
            nullable=nullable,
            primary_key=primary_key,
            row_count=len(df),
        )
