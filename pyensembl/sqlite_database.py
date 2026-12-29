# Copyright (c) 2015-2018 Mount Sinai School of Medicine
#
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

"""SQLite database builder and schema helper class for cached tables."""

import logging
import sqlite3
import string
from itertools import chain, islice
from pathlib import Path

from datacache.progress import Progress


def require_integer(value, name):
    """Raise TypeError unless value is an int (excluding bool)."""
    if isinstance(value, bool) or not isinstance(value, int):
        raise TypeError("%s: expected an integer, got %r" % (name, value))


def require_string(value, name):
    """Raise TypeError unless value is a str."""
    if not isinstance(value, str):
        raise TypeError("%s: expected a string, got %r" % (name, value))


def require_iterable_of(values, types, name="values"):
    """Raise TypeError unless values is iterable and every item is one of types.

    Returns the materialized list so one-shot iterators are never consumed by
    validation before use.
    """
    try:
        items = list(values)
    except TypeError:
        raise TypeError("%s: expected an iterable, got %r" % (name, values)) from None
    wrong = [value for value in items if not isinstance(value, types)]
    if wrong:
        raise TypeError("%s: expected items of type %s, got %r" % (name, types, wrong[0]))
    return items


logger = logging.getLogger(__name__)

# Retained unchanged so existing on-disk PyEnsembl SQLite caches stay readable
# without rebuilding after moving the SQLite builder out of datacache.
METADATA_TABLE_NAME = "_datacache_metadata"

_ASCII_LOWERCASE = str.maketrans(string.ascii_uppercase, string.ascii_lowercase)


def fold_identifier(name):
    """Fold an identifier's case the way SQLite compares names: ASCII only.

    SQLite treats "Records" and "records" as one table but "Éclair" and
    "éclair" as two, so str.lower() would merge names SQLite keeps apart.
    Use this to validate names before a database exists; with a connection,
    let SQLite compare them (see ``tables_exist``).
    """
    return name.translate(_ASCII_LOWERCASE)


def tables_exist(connection, table_names):
    """Return whether all ``table_names`` exist, using SQLite's NOCASE comparison."""
    return all(
        connection.execute(
            "SELECT 1 FROM sqlite_master WHERE type='table' AND name = ? COLLATE NOCASE",
            (name,),
        ).fetchone()
        for name in table_names
    )


def quote_identifier(identifier):
    """Wrap a SQL identifier (table, column, or index name) in double quotes.

    Embedded double quotes are escaped by doubling them per the SQL standard.
    """
    return '"%s"' % str(identifier).replace('"', '""')


class SqliteDatabase:
    """Wrapper around a ``sqlite3.Connection`` for building versioned tables.

    ``create()`` commits a complete build, rolling back on failure. ``close()``
    commits pending work before closing; exception handlers should roll back
    and close the underlying connection directly. ``drop_all_tables()`` commits
    by default.
    """

    def __init__(self, path, *, must_exist=False, read_only=False):
        self.path = path
        # check_same_thread=False allows a cached database connection to be
        # reused across threads. Applications still need to coordinate
        # simultaneous use of one connection; independent workers should have
        # their own.
        if must_exist or read_only:
            uri = Path(path).absolute().as_uri() + ("?mode=ro" if read_only else "?mode=rw")
            self.connection = sqlite3.connect(uri, uri=True, check_same_thread=False)
        else:
            self.connection = sqlite3.connect(path, check_same_thread=False)

    def close(self):
        """Commit pending changes and close the database connection."""
        self.connection.commit()
        self.connection.close()

    def table_names(self):
        """Return names of all tables in the database."""
        query = "SELECT name FROM sqlite_master WHERE type='table'"
        cursor = self.connection.execute(query)
        results = cursor.fetchall()
        return [result_tuple[0] for result_tuple in results]

    def has_table(self, table_name):
        """Return whether ``table_name`` exists, comparing case as SQLite does."""
        return tables_exist(self.connection, [table_name])

    def drop_all_tables(self, *, commit=True, include_views=False):
        """Drop tables, optionally removing views for a complete overwrite.

        ``commit=False`` lets the caller roll back the entire schema
        replacement. Ordinary version rebuilds retain views for compatibility.
        """
        # SQLite does not start a transaction for DDL on its own.
        if not commit and not self.connection.in_transaction:
            self.connection.execute("BEGIN")
        if include_views:
            views = self.connection.execute(
                "SELECT name FROM sqlite_master WHERE type='view'"
            ).fetchall()
            for (view_name,) in views:
                self.execute_sql("DROP VIEW %s" % quote_identifier(view_name))
        for table_name in self.table_names():
            if not table_name.startswith("sqlite_"):
                # Dropping a virtual table also drops its shadow tables. They
                # may still appear later in this snapshot of sqlite_master.
                self.execute_sql("DROP TABLE IF EXISTS %s" % quote_identifier(table_name))
        if commit:
            self.connection.commit()

    def execute_sql(self, sql, commit=False):
        """Log ``sql`` at DEBUG level, execute it on this connection, and optionally commit."""
        logger.debug('Running sqlite query: "%s"', sql)
        self.connection.execute(sql)
        if commit:
            self.connection.commit()

    def has_tables(self, table_names):
        """Return whether all given table names exist in the database."""
        return tables_exist(self.connection, table_names)

    def has_version(self):
        """Return whether an integer version is recorded in the metadata table."""
        return self.version() is not None

    def version(self):
        """Return the recorded integer version, or ``None`` when metadata is absent.

        Raises
        ------
        ValueError
            When the metadata table contains multiple rows or a malformed
            stored version value (such as a float, boolean, NULL, or
            non-integer text).
        """
        if not self.has_table(METADATA_TABLE_NAME):
            return None
        query = "SELECT %s FROM %s" % (
            quote_identifier("version"),
            quote_identifier(METADATA_TABLE_NAME),
        )
        rows = self.connection.execute(query).fetchmany(2)
        if not rows:
            return None
        if len(rows) != 1:
            raise ValueError(
                "Database metadata table %r contains multiple version rows"
                % (METADATA_TABLE_NAME,)
            )
        raw = rows[0][0]
        if isinstance(raw, bool) or not isinstance(raw, (int, str)):
            raise ValueError("Malformed stored database version: %r" % (raw,))
        if isinstance(raw, str):
            return int(raw)
        return raw

    def write_version(self, version):
        """Create the metadata table and record the integer schema version.

        Parameters
        ----------
        version : int
            Integer version number recorded in ``_datacache_metadata``.
        """
        require_integer(version, "version")
        create_metadata_sql = "CREATE TABLE %s (%s INT)" % (
            quote_identifier(METADATA_TABLE_NAME),
            quote_identifier("version"),
        )
        self.execute_sql(create_metadata_sql)
        insert_version_sql = "INSERT INTO %s VALUES (?)" % (
            quote_identifier(METADATA_TABLE_NAME),
        )
        logger.debug('Running sqlite query: "%s" with (%r,)', insert_version_sql, version)
        self.connection.execute(insert_version_sql, (version,))

    def create_table(self, table_name, column_types, primary=None, nullable=()):
        """Create a SQLite table from column type and constraint metadata.

        Parameters
        ----------
        table_name : str
            Name of the SQLite table to create.
        column_types : iterable of tuple[str, str]
            Pairs of ``(column_name, sqlite_type)``.
        primary : str or None, optional
            Column name declared ``UNIQUE PRIMARY KEY``.
        nullable : iterable of str, optional
            Names of columns that permit ``NULL`` values.
        """
        require_string(table_name, "table name")
        column_types = require_iterable_of(column_types, tuple, name="rows")
        if primary is not None:
            require_string(primary, "primary")
        nullable = set(require_iterable_of(nullable, str, name="nullable"))

        column_decls = []
        for column_name, column_type in column_types:
            decl = "%s %s" % (quote_identifier(column_name), column_type)
            if column_name == primary:
                decl += " UNIQUE PRIMARY KEY"
            if column_name == primary or column_name not in nullable:
                decl += " NOT NULL"
            column_decls.append(decl)
        column_decl_str = ", ".join(column_decls)
        create_table_sql = "CREATE TABLE %s (%s)" % (
            quote_identifier(table_name),
            column_decl_str,
        )
        self.execute_sql(create_table_sql)

    def fill_table(self, table_name, rows, *, show_progress=False, total=None):
        """Insert an iterable of row tuples into an existing table in batches.

        Parameters
        ----------
        table_name : str
            Existing SQLite table name.
        rows : iterable of tuple
            Row tuples matching the table's column count.
        show_progress : bool, optional
            Display a ``tqdm`` row-insertion progress bar. Default is ``False``.
        total : int or None, optional
            Optional total row count for progress reporting.
        """
        require_string(table_name, "table_name")

        if not self.has_table(table_name):
            raise ValueError("Table '%s' does not exist in database" % (table_name,))
        rows = iter(rows)
        empty = object()
        first_row = next(rows, empty)
        if first_row is empty:
            return
        if not isinstance(first_row, tuple):
            raise TypeError("Rows must be tuples")
        n_columns = len(first_row)
        blank_slots = ", ".join("?" for _ in range(n_columns))
        logger.debug("Inserting rows into table %s", table_name)
        sql = "INSERT INTO %s VALUES (%s)" % (
            quote_identifier(table_name),
            blank_slots,
        )
        rows = chain((first_row,), rows)
        with Progress(show_progress, "Writing " + table_name, total, unit="rows") as progress:
            completed = 0
            while True:
                batch = list(islice(rows, 1000))
                if not batch:
                    break
                if not all(isinstance(row, tuple) and len(row) == n_columns for row in batch):
                    raise ValueError("Rows must all be tuples with %d values" % n_columns)
                self.connection.executemany(sql, batch)
                completed += len(batch)
                progress(completed, total)

    def create(self, tables, version, *, show_progress=False):
        """Create tables, insert rows, build indices, and record version metadata.

        Parameters
        ----------
        tables : iterable of DatabaseTable
            Table specifications to create within a single transaction.
        version : int
            Integer version recorded in ``_datacache_metadata``.
        show_progress : bool, optional
            Display ``tqdm`` row-insertion progress bars. Default is ``False``.
        """
        tables = list(tables)
        reserved_names = {fold_identifier(table.name) for table in tables} | {
            fold_identifier(METADATA_TABLE_NAME)
        }
        # Explicit BEGIN includes DDL in the transaction on all supported
        # Python sqlite3 versions. A caller's pending drops join this transaction.
        with self.connection:
            if not self.connection.in_transaction:
                self.connection.execute("BEGIN")
            for table in tables:
                self.create_table(
                    table_name=table.name,
                    column_types=table.column_types,
                    primary=table.primary_key,
                    nullable=table.nullable,
                )
                self.fill_table(
                    table.name,
                    table.iter_rows(),
                    show_progress=show_progress,
                    total=table.row_count,
                )
                self.create_indices(
                    table.name, table.indices, reserved_names=reserved_names
                )
            self.write_version(version)

    def create_index(self, table_name, index_columns, *, reserved_names=()):
        """Create an index over one or more columns of a table.

        Parameters
        ----------
        table_name : str
            Name of the indexed SQLite table.
        index_columns : iterable of str
            Column names covered by the index.
        reserved_names : iterable of str, optional
            SQLite object names (such as tables yet to be created in the same
            build) that generated index names must not claim.
        """
        index_columns = tuple(index_columns)
        logger.debug(
            "Creating index on %s (%s)",
            table_name,
            ", ".join(index_columns),
        )
        base_name = "%s_index_%s" % (table_name, "_".join(index_columns))
        index_name = base_name
        suffix = 2
        reserved = {fold_identifier(name) for name in reserved_names}
        table_indices = {
            row[1]: row[4]
            for row in self.connection.execute(
                "PRAGMA index_list(%s)" % quote_identifier(table_name)
            )
        }
        while True:
            if fold_identifier(index_name) in reserved:
                index_name = "%s_%d" % (base_name, suffix)
                suffix += 1
                continue
            existing = self.connection.execute(
                "SELECT name FROM sqlite_master WHERE name = ? COLLATE NOCASE "
                "AND type IN ('table', 'view', 'index')",
                (index_name,),
            ).fetchone()
            if existing is None:
                break
            existing_name = existing[0]
            if existing_name in table_indices and not table_indices[existing_name]:
                columns = tuple(
                    row[2]
                    for row in self.connection.execute(
                        "PRAGMA index_info(%s)" % quote_identifier(existing_name)
                    )
                )
                if columns == index_columns:
                    return
            # Keep the legacy name when available, but never silently skip a
            # different index (even on another table) that shares that name.
            index_name = "%s_%d" % (base_name, suffix)
            suffix += 1
        self.connection.execute(
            "CREATE INDEX %s ON %s (%s)"
            % (
                quote_identifier(index_name),
                quote_identifier(table_name),
                ", ".join(quote_identifier(c) for c in index_columns),
            )
        )

    def create_indices(self, table_name, indices, *, reserved_names=()):
        """Create multiple indices on a table.

        Parameters
        ----------
        table_name : str
            Name of the indexed SQLite table.
        indices : iterable of Sequence[str]
            Column-name groups, each creating one SQLite index.
        reserved_names : iterable of str, optional
            SQLite object names that generated index names must not claim.
        """
        require_string(table_name, "table_name")
        indices = require_iterable_of(indices, (tuple, list))
        reserved_names = tuple(reserved_names)
        for index_column_set in indices:
            self.create_index(
                table_name, index_column_set, reserved_names=reserved_names
            )
