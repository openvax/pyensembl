# Copyright (c) 2015-2016. Mount Sinai School of Medicine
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

"""
The worse sin in bioinformatics is to write your own FASTA parser.
Unfortunately, small errors creep in to different FASTA files on the
Ensembl FTP server that no proper FASTA parser lets you skip over.
"""


from contextlib import nullcontext
from gzip import GzipFile
import logging
from os.path import basename
import re

from .common import read_progress

logger = logging.getLogger(__name__)

# GENCODE protein headers begin with protein|transcript and transcript
# headers with transcript|gene. Other databases use pipes inside the ID.
_GENCODE_HEADER = re.compile(
    rb"^ENS(?:MUS)?(?:P[A-Z]*\d+[^|]*\|ENS(?:MUS)?T|T[A-Z]*\d+[^|]*\|ENS(?:MUS)?G)"
    rb"[A-Z]*\d+"
)


def _parse_header_id(line):
    """
    Pull the transcript or protein identifier from the header line
    which starts with '>'.

    The full versioned form (e.g. ``ENSP00000123456.3``) is returned when
    the header carries a version, preserving it as the authoritative
    identity of the sequence. Lookups match bare and versioned IDs against
    it (see :meth:`pyensembl.SequenceData.stored_id`).

    Non-ENS IDs (e.g. TAIR ``AT1G01010.1``, where ``.1`` is an isoform
    suffix rather than a version) are returned verbatim — this function
    does no surgery on them.
    """
    if type(line) is not bytes:
        raise TypeError(
            "Expected header line to be of type %s but got %s" % (bytes, type(line))
        )

    if len(line) <= 1:
        raise ValueError("No identifier on FASTA line")

    identifier = line[1:].partition(b" ")[0].partition(b"\t")[0]
    if identifier.startswith(b"|") or (b"|" in identifier and _GENCODE_HEADER.match(identifier)):
        identifier = identifier.partition(b"|")[0]
    return identifier.decode("ascii")


class FastaParser:
    """
    FastaParser object consumes lines of a FASTA file incrementally
    while building up a dictionary mapping sequence identifiers to sequences.
    """

    def read_file(self, fasta_path, show_progress=False):
        """
        Read records into a dictionary, rejecting conflicting sequences for an ID.
        """
        fasta_dictionary = {}
        for identifier, sequence in self.iterate_over_file(fasta_path, show_progress):
            if fasta_dictionary.setdefault(identifier, sequence) != sequence:
                raise ValueError(
                    f"Conflicting sequences for identifier {identifier!r} in {fasta_path}"
                )
        return fasta_dictionary

    def iterate_over_file(self, fasta_path, show_progress=False):
        """
        Generator that yields identifiers paired with sequences.
        """
        current_id = None
        current_lines = []

        def current_entry():
            if current_id:
                if current_lines:
                    return current_id, b"".join(current_lines).decode("ascii")
                logger.warning("No sequence data for '%s'", current_id)
            return None

        description = "Reading " + basename(fasta_path)
        with open(fasta_path, "rb") as raw, read_progress(
            raw, description, show_progress
        ) as report_progress, self._open(fasta_path, raw) as f:
            for line in f:
                line = line.rstrip()

                if len(line) == 0:
                    continue

                # have to slice into a bytes object or else I get a single integer
                first_char = line[0:1]

                if first_char == b">":
                    report_progress()
                    id_and_seq = current_entry()
                    if id_and_seq is not None:
                        yield id_and_seq
                    current_id = _parse_header_id(line)
                    if not current_id:
                        logger.warning("Unable to parse ID from header line: %s", line)
                    current_lines = []

                elif first_char == b";":
                    # semicolon are comment characters
                    continue
                else:
                    current_lines.append(line)
        # the last sequence is still in the lines buffer after we're done with
        # the file so make sure to yield it
        id_and_seq = current_entry()
        if id_and_seq is not None:
            yield id_and_seq

    def _open(self, fasta_path, raw):
        """
        Read an open text or gzip-compressed file as a stream of bytes.
        """
        if fasta_path.endswith("gz") or fasta_path.endswith("gzip"):
            return GzipFile(fileobj=raw, mode="rb")
        return nullcontext(raw)


def parse_fasta_dictionary(fasta_path, show_progress=False):
    """
    Given a path to a FASTA (or compressed FASTA) file, returns a dictionary
    mapping its sequence identifiers to sequences.

    Parameters
    ----------
    fasta_path : str
        Path to the FASTA file.

    show_progress : bool, optional
        Display a progress bar while reading.

    Returns dictionary from string identifiers to string sequences.
    """
    parser = FastaParser()
    return parser.read_file(fasta_path, show_progress=show_progress)


def iter_fasta_ids(fasta_path, *, chunk_size=1 << 20):
    """Yield parsed record identifiers from a FASTA (or gzipped FASTA) file.

    Scans in binary blocks using C substring search for ``\\n>`` so sequence
    payload lines are skipped without per-line Python decompression overhead
    (#593).
    """
    with open(fasta_path, "rb") as raw, FastaParser()._open(fasta_path, raw) as f:
        # Prepend a synthetic newline so a leading '>' at byte 0 and a '>' at
        # byte 0 of any subsequent chunk after a trailing '\n' both match '\n>'.
        carry = b"\n"
        while True:
            chunk = f.read(chunk_size)
            if not chunk:
                break
            data = carry + chunk if carry else chunk
            last_nl = data.rfind(b"\n")
            if last_nl == -1 or (last_nl == 0 and carry == b"\n"):
                # No newline inside this chunk: keep buffering only if we are
                # inside a header line that spans multiple chunks.
                carry = data if data.startswith(b"\n>") else b""
                continue

            search_pos = 0
            limit = last_nl + 1
            while True:
                marker = data.find(b"\n>", search_pos, limit)
                if marker == -1:
                    break
                header_start = marker + 1
                header_end = data.find(b"\n", header_start, limit)
                yield _parse_header_id(data[header_start:header_end].rstrip())
                search_pos = header_end

            tail = data[last_nl:]
            if tail == b"\n" or tail.startswith(b"\n>"):
                carry = tail
            else:
                carry = b""

        if carry.startswith(b"\n>"):
            yield _parse_header_id(carry[1:].rstrip())


def first_fasta_id(fasta_path):
    """Identifier of the first record in a FASTA file, or None if it has none."""
    return next(iter_fasta_ids(fasta_path), None)
