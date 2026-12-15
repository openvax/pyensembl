# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Convert from Python, NumPy, and pandas type names to sqlite3 column types."""


_dtype_to_db_type_dict = {
    "int": "INT",
    "int8": "INT",
    "int16": "INT",
    "int32": "INT",
    "int64": "INT",
    "uint8": "INT",
    "uint16": "INT",
    "uint32": "INT",
    "uint64": "INT",
    "bool": "INT",
    "boolean": "INT",
    "float": "FLOAT",
    "float16": "FLOAT",
    "float32": "FLOAT",
    "float64": "FLOAT",
    "object": "TEXT",
    "object_": "TEXT",
    "str": "TEXT",
    "str_": "TEXT",
    "string": "TEXT",
    "category": "TEXT",
    "bytes": "BLOB",
    "bytes_": "BLOB",
}


def lookup_type_name(type_name):
    """Map a single normalized type name to its SQLite column type or ``None``."""
    type_name = type_name.lower()
    if type_name.startswith("datetime64["):
        return "TEXT"
    return _dtype_to_db_type_dict.get(type_name)


def candidate_type_names(python_type_representation):
    """Yield possible type names to look up in the SQLite type table.

    Parameters
    ----------
    python_type_representation : object
        Any Python object representing a type, such as ``int``,
        ``dtype('int8')``, ``np.int8``, or ``"int8"``.
    """
    if hasattr(python_type_representation, "name"):
        yield python_type_representation.name

    if hasattr(python_type_representation, "__name__"):
        yield python_type_representation.__name__

    if hasattr(python_type_representation, "type"):
        if hasattr(python_type_representation.type, "__name__"):
            yield python_type_representation.type.__name__

    yield str(python_type_representation)


def db_type(python_type_representation):
    """Convert a Python type, NumPy/pandas dtype, or string name to a sqlite3 type.

    Parameters
    ----------
    python_type_representation : object
        Python type, NumPy/pandas dtype, or string name.

    Returns
    -------
    str
        SQLite column type (``"INT"``, ``"FLOAT"``, ``"TEXT"``, or ``"BLOB"``).

    Raises
    ------
    ValueError
        If no SQLite column type matches ``python_type_representation``.
    """
    for type_name in candidate_type_names(python_type_representation):
        db_type_name = lookup_type_name(type_name)
        if db_type_name:
            return db_type_name
    raise ValueError(
        "Failed to find sqlite3 column type for %s" % (python_type_representation,)
    )
