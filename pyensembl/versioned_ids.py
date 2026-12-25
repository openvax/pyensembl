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

"""
Matching caller-supplied Ensembl IDs against the form an annotation stores.

A version suffix is optional. ``ENST00000269305`` means whatever version the
annotation has; ``ENST00000269305.8`` means exactly version 8, and is an error
if the annotation records another version or none at all. Ensembl GTFs store
bare IDs with separate ``*_version`` attributes, while GENCODE GTFs and newer
Ensembl FASTA headers embed the version in the ID.
"""

from dataclasses import dataclass
import re
from typing import Optional

PAR_Y_SUFFIX = "_PAR_Y"

# An Ensembl ID with a version: a plain decimal suffix without leading zeros,
# optionally followed by GENCODE's _PAR_Y pseudoautosomal locus suffix.
_VERSIONED_ID = re.compile(r"(ENS[^.]*?)(?<!_PAR_Y)\.(0|[1-9][0-9]*)(_PAR_Y)?")
# Canonical Ensembl/GENCODE stable ID with optional `.N` version and optional `_PAR_Y` locus suffix
_ENSEMBL_NORMALIZE_RE = re.compile(
    r"^(ENS[A-Z]*\d+)(?:\.(?:0|[1-9][0-9]*))?(_PAR_Y)?$"
)
_GENCODE_TRANSCRIPT_ID_RE = re.compile(
    r"^ENS[A-Z]*T\d+(?:\.(?:0|[1-9][0-9]*))?(?:_PAR_Y)?$"
)
_GENCODE_GENE_ID_RE = re.compile(
    r"^ENS[A-Z]*G\d+(?:\.(?:0|[1-9][0-9]*))?(?:_PAR_Y)?$"
)


@dataclass(frozen=True)
class GencodeTranscriptHeader:
    """Parsed fields from a pipe-delimited GENCODE transcript FASTA header.

    Parameters
    ----------
    transcript_id : str
        Version-stripped transcript ID with ``_PAR_Y`` preserved.
    gene_id : str
        Version-stripped gene ID with ``_PAR_Y`` preserved (or ``""``).
    gene_name : str, optional
        Gene symbol (or ``""`` if absent / ``"-"``).
    transcript_name : str, optional
        Transcript symbol (or ``""`` if absent / ``"-"``).
    biotype : str, optional
        Transcript biotype (or ``""`` if absent / ``"-"``).
    """

    transcript_id: str
    gene_id: str
    gene_name: str = ""
    transcript_name: str = ""
    biotype: str = ""


def normalize_ensembl_id(identifier: str, *, preserve_par_y: bool = True) -> str:
    """Strip only the numeric Ensembl/GENCODE version suffix (``.N``).

    Preserves GENCODE's ``_PAR_Y`` pseudoautosomal locus suffix by default so
    X and Y PAR loci do not collide. Non-Ensembl identifiers (e.g. TAIR
    ``AT1G01010.1``, RefSeq ``NM_000546.6``, gene symbols) are returned
    unchanged.

    Parameters
    ----------
    identifier : str
        Candidate Ensembl/GENCODE identifier.
    preserve_par_y : bool, optional
        Keep a trailing ``_PAR_Y`` suffix when present (default ``True``).

    Returns
    -------
    str
        Normalized identifier.

    Examples
    --------
    >>> normalize_ensembl_id("ENSG00000141510.17")
    'ENSG00000141510'
    >>> normalize_ensembl_id("ENSG00000123456.1_PAR_Y")
    'ENSG00000123456_PAR_Y'
    >>> normalize_ensembl_id("ENST00000123457.1_PAR_Y")
    'ENST00000123457_PAR_Y'
    >>> normalize_ensembl_id("ENSMUST00000059552.12")
    'ENSMUST00000059552'
    """
    if not isinstance(identifier, str) or not identifier.startswith("ENS"):
        return identifier
    match = _ENSEMBL_NORMALIZE_RE.fullmatch(identifier)
    if match is None:
        return identifier
    base, par_y = match.group(1), match.group(2)
    if par_y and preserve_par_y:
        return base + par_y
    return base


def _clean_gencode_field(value: str) -> str:
    value = value.strip()
    return "" if value in ("", "-") else value


def parse_gencode_fasta_id(identifier: str) -> Optional[GencodeTranscriptHeader]:
    """Parse a pipe-delimited GENCODE transcript FASTA target ID.

    Accepts standard GENCODE transcript FASTA headers such as
    ``ENST00000269305.9|ENSG00000141510.17|...|...|TP53-201|TP53|2579|protein_coding|``
    (with or without a leading ``>``), stripping numeric ``.N`` versions while
    preserving ``_PAR_Y`` on both transcript and gene IDs.

    Parameters
    ----------
    identifier : str
        Candidate FASTA target identifier or header line.

    Returns
    -------
    GencodeTranscriptHeader or None
        Parsed header fields, or ``None`` if ``identifier`` is not a GENCODE
        pipe-delimited transcript header.
    """
    if not isinstance(identifier, str) or "|" not in identifier:
        return None
    token = identifier.strip()
    if token.startswith(">"):
        token = token[1:].strip()
    token = token.split(None, 1)[0] if token else ""
    parts = token.split("|")
    if len(parts) < 2:
        return None
    raw_tx, raw_gene = parts[0], parts[1]
    if not _GENCODE_TRANSCRIPT_ID_RE.fullmatch(raw_tx):
        return None
    if raw_gene and not _GENCODE_GENE_ID_RE.fullmatch(raw_gene):
        return None
    transcript_id = normalize_ensembl_id(raw_tx, preserve_par_y=True)
    gene_id = normalize_ensembl_id(raw_gene, preserve_par_y=True) if raw_gene else ""
    transcript_name = _clean_gencode_field(parts[4]) if len(parts) > 4 else ""
    gene_name = _clean_gencode_field(parts[5]) if len(parts) > 5 else ""
    biotype = _clean_gencode_field(parts[7]) if len(parts) > 7 else ""
    return GencodeTranscriptHeader(
        transcript_id=transcript_id,
        gene_id=gene_id,
        gene_name=gene_name,
        transcript_name=transcript_name,
        biotype=biotype,
    )


def format_versioned_id(identifier: str, version: int) -> str:
    """Format an unversioned Ensembl/GENCODE ID with a numeric version suffix.

    Places ``.N`` before a trailing ``_PAR_Y`` locus suffix so GENCODE
    pseudoautosomal identifiers format as ``ENST00000123457.1_PAR_Y`` rather
    than ``ENST00000123457_PAR_Y.1``.

    Parameters
    ----------
    identifier : str
        Unversioned Ensembl/GENCODE identifier, e.g. ``"ENST00000269305"`` or
        ``"ENST00000123457_PAR_Y"``.
    version : int
        Integer version number.

    Returns
    -------
    str
        Versioned identifier.
    """
    if identifier.endswith(PAR_Y_SUFFIX):
        stem = identifier[: -len(PAR_Y_SUFFIX)]
        return "%s.%d%s" % (stem, version, PAR_Y_SUFFIX)
    return "%s.%d" % (identifier, version)


def split_versioned_id(identifier):
    """Split an Ensembl stable identifier into ``(bare_id, version)``.

    Preserves GENCODE's trailing ``_PAR_Y`` locus suffix on ``bare_id`` so
    ``"ENST00000123457.1_PAR_Y"`` splits into
    ``("ENST00000123457_PAR_Y", 1)``, staying distinct from the X-chromosome
    locus ``"ENST00000123457"``.

    Parameters
    ----------
    identifier : str
        Candidate identifier, e.g. ``"ENST00000269305.8"``,
        ``"ENST00000123457.1_PAR_Y"``, or ``"ENST00000269305"``.

    Returns
    -------
    tuple of (object, int or None)
        ``(bare_id, version_int)`` when ``identifier`` is an ``ENS*`` string
        carrying a plain decimal version suffix without leading zeros (with
        optional trailing ``_PAR_Y``), or ``(identifier, None)`` otherwise.
        Non-ENS IDs (e.g. TAIR ``AT1G01010.1``) are always returned as-is
        with version ``None`` — the ``.N`` in those is an isoform suffix,
        not a version.
    """
    if (
        not isinstance(identifier, str)
        or "." not in identifier
        or not identifier.startswith("ENS")
    ):
        return identifier, None
    match = _VERSIONED_ID.fullmatch(identifier)
    if match is None:
        return identifier, None
    stem, version_str, par_y = match.group(1), match.group(2), match.group(3)
    bare = stem + par_y if par_y else stem
    return bare, int(version_str)


def match_version(identifier, installed):
    """
    Choose the stored form of ``identifier`` from ``installed``.

    ``installed`` maps each stored form of one stable ID (bare or versioned)
    to the version recorded for it, or ``None`` when none is recorded.
    Returns the stored form to use, or ``None`` if the ID isn't installed.
    Raises ``ValueError`` if a supplied version differs from the recorded one
    or can't be checked, or if a bare ID matches several versions.
    """
    if identifier in installed:
        return identifier
    if not installed:
        return None
    bare, version = split_versioned_id(identifier)
    if version is None:
        if len(installed) == 1:
            return next(iter(installed))
        raise ValueError(
            "%s matches several versions: %s; pass one of them"
            % (identifier, ", ".join(sorted(installed)))
        )
    for stored, recorded in installed.items():
        if recorded == version:
            return stored
    recorded = sorted(v for v in installed.values() if v is not None)
    if not recorded:
        raise ValueError(
            "%s: no version is recorded for %s, so version %d can't be "
            "checked; pass %s without a version" % (identifier, bare, version, bare)
        )
    raise ValueError(
        "%s is not in this annotation, which has %s"
        % (identifier, ", ".join(format_versioned_id(bare, v) for v in recorded))
    )
