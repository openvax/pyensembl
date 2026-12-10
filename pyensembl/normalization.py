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

"""Normalization helpers for chromosome/contig names and strand symbols."""

from sys import intern
from typing import Literal

# Manually memoizing here, since our simple common.memoize function has
# noticable overhead in this instance.
NORMALIZE_CHROMOSOME_CACHE: dict[str | int, str] = {}


def normalize_chromosome(c: str | int) -> str:
    """Normalize a chromosome or contig name to a canonical interned string.

    Integer inputs are converted to decimal strings; purely alphabetic names
    (e.g. ``"x"``, ``"mt"``) and simple ``"chr"``-prefixed names without
    underscores (e.g. ``"chrx"``) have their suffix uppercased (``"X"``,
    ``"MT"``, ``"chrX"``).

    Parameters
    ----------
    c : str or int
        Chromosome or contig identifier.

    Returns
    -------
    str
        Canonical interned contig name.

    Raises
    ------
    TypeError
        If ``c`` is not a ``str`` or ``int``.
    ValueError
        If ``c`` is empty or ``0``/``"0"``.
    """
    # Validate before memoization: floats/numpy integers can compare equal to
    # an already cached int even though they are not accepted chromosome types.
    if not isinstance(c, (str, int)):
        raise TypeError("Chromosome cannot be '%s' : %s" % (c, type(c)))

    # Boolean names are historically accepted, but True and 1 share a dict key (#567).
    if isinstance(c, bool):
        c = str(c)

    try:
        return NORMALIZE_CHROMOSOME_CACHE[c]
    except KeyError:
        pass

    result = str(c)

    if result == "0":
        raise ValueError("Chromosome name cannot be 0")
    elif result == "":
        raise ValueError("Chromosome name cannot be empty")

    if result.startswith("chr") and "_" not in result:
        # excluding "_" for names like "chrUn_gl000212"
        # capitalize "chrx" -> "chrX"
        result = "chr" + result[3:].upper()
    elif result.isalpha():
        # capitalize e.g. "x" -> "X"
        result = result.upper()

    # interning strings since the chromosome names probably get constructed
    # or parsed millions of times, can save memory in tight situations
    # (such as parsing GTF files)
    result = intern(result)

    NORMALIZE_CHROMOSOME_CACHE[c] = result

    return result


def normalize_strand(strand: object) -> Literal["+", "-"]:
    """Normalize a strand representation to ``"+"`` or ``"-"``.

    Accepts ``"+"``, ``1``, ``"+1"``, ``"1"`` for the forward strand and
    ``"-"``, ``-1``, ``"-1"`` for the reverse strand.

    Parameters
    ----------
    strand : object
        Strand symbol or signed integer representation.

    Returns
    -------
    {"+", "-"}
        Canonical strand symbol.

    Raises
    ------
    ValueError
        If ``strand`` is not a recognized strand representation.
    """
    if strand == "+" or strand == 1 or strand == "+1" or strand == "1":
        return "+"
    elif strand == "-" or strand == -1 or strand == "-1":
        return "-"
    raise ValueError("Invalid strand: %s" % (strand,))
