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

"""Transcript feature model with lazy exon, coding, UTR, and sequence access."""

from functools import cached_property

from .common import memoize, merge_intervals
from .exon import Exon
from .genetic_code import compartment_for_contig, genetic_code
from .locus_with_genome import LocusWithGenome
from .sequence_data import (
    lookup_sequence_length_with_version_fallback,
    lookup_sequence_with_version_fallback,
)
from .transcript_tags import parse_ccds_id, parse_transcript_tags
from .versioned_ids import format_versioned_id


class Transcript(LocusWithGenome):
    """
    Transcript encompasses the locus, exons, and sequence of a transcript.

    Lazily fetches sequence in case we"re constructing many Transcripts
    and not using the sequence, avoid the memory/performance overhead
    of fetching and storing sequences from a FASTA file.
    """

    def __init__(
        self,
        transcript_id,
        transcript_name,
        contig,
        start,
        end,
        strand,
        biotype,
        gene_id,
        genome,
        support_level=None,
        ccds_id=None,
        tags=None,
    ):
        LocusWithGenome.__init__(
            self,
            contig=contig,
            start=start,
            end=end,
            strand=strand,
            biotype=biotype,
            genome=genome,
        )
        self.transcript_id = transcript_id
        self.transcript_name = transcript_name
        self.gene_id = gene_id
        self.support_level = support_level
        self.ccds_id = parse_ccds_id(ccds_id)
        self._tags = None if tags is None else parse_transcript_tags(tags)

    @property
    def tags(self):
        """GTF ``tag`` attributes attached to this transcript.

        Returns
        -------
        frozenset of str
            Distinct GTF tag names (such as ``"MANE_Select"``,
            ``"MANE_Plus_Clinical"``, ``"Ensembl_canonical"``, ``"CCDS"``),
            or an empty ``frozenset`` when absent.
        """
        if self._tags is None:
            if self.genome is not None and hasattr(self.genome, "transcript_tags"):
                self._tags = self.genome.transcript_tags(self.id)
            else:
                self._tags = frozenset()
        return self._tags

    @property
    def is_mane_select(self):
        """Whether this transcript carries the ``MANE_Select`` GTF tag.

        Returns
        -------
        bool
        """
        return "MANE_Select" in self.tags

    @property
    def is_mane_plus_clinical(self):
        """Whether this transcript carries the ``MANE_Plus_Clinical`` GTF tag.

        Returns
        -------
        bool
        """
        return "MANE_Plus_Clinical" in self.tags

    @property
    def is_ensembl_canonical(self):
        """Whether this transcript carries the ``Ensembl_canonical`` GTF tag.

        Returns
        -------
        bool
        """
        return "Ensembl_canonical" in self.tags

    @property
    def source_translation_table(self):
        """NCBI table declared on this transcript or its CDS rows, or None.

        Conflicting/invalid declarations raise ValueError. Reads installed
        annotation data only; never downloads or changes an existing index.
        """
        return self.genome.source_translation_table(self.id)

    @property
    def genetic_code(self):
        """Source declaration before reference defaults, with provenance."""
        return genetic_code(
            self.genome.reference_metadata, self.contig,
            source_table=self.source_translation_table,
            annotation_source=self.genome.gtf_path_or_url,
        )

    @property
    def translation_table(self):
        """Effective NCBI translation-table ID, or None when unresolved."""
        return self.genetic_code.table_id

    @property
    def id(self):
        """
        Alias for transcript_id necessary for backward compatibility.
        """
        return self.transcript_id

    @property
    def name(self):
        """
        Alias for transcript_name necessary for backward compatibility.
        """
        return self.transcript_name

    def __str__(self):
        return (
            "Transcript(transcript_id='%s',"
            " transcript_name='%s',"
            " gene_id='%s',"
            " biotype='%s',"
            " contig='%s',"
            " start=%d,"
            " end=%d, strand='%s', genome='%s')"
        ) % (
            self.transcript_id,
            self.name,
            self.gene_id,
            self.biotype,
            self.contig,
            self.start,
            self.end,
            self.strand,
            self.genome.reference_name,
        )

    def __len__(self):
        """
        Length of a transcript is the sum of its exon lengths
        """
        return sum(
            exon_end - exon_start + 1 for exon_start, exon_end in self.exon_intervals
        )

    def __eq__(self, other):
        return (
            type(self) is type(other)
            and self.id == other.id
            and self.genome == other.genome
        )

    def __hash__(self):
        return hash(self.id)

    def to_dict(self):
        state_dict = LocusWithGenome.to_dict(self)
        state_dict["transcript_id"] = self.transcript_id
        state_dict["transcript_name"] = self.name
        state_dict["gene_id"] = self.gene_id
        state_dict["support_level"] = self.support_level
        state_dict["ccds_id"] = self.ccds_id
        if self._tags is not None:
            state_dict["tags"] = sorted(self._tags)
        return state_dict

    @property
    def gene(self):
        return self.genome.gene_by_id(self.gene_id)

    @property
    def gene_name(self):
        return self.gene.name

    @property
    def exons(self):
        """List of `Exon` objects for this transcript in transcription order.

        Exons are ordered by their 1-based ``exon_number`` attribute (5' to 3'
        along the transcript). When a GTF omits ``exon_id``, synthetic stable
        per-transcript IDs are constructed from ``transcript_id`` and
        ``exon_number``.

        Returns
        -------
        list of Exon
            Exons belonging to this transcript in transcription order.
        """
        # need to look up exon_number alongside ID since each exon may
        # appear in multiple transcripts and have a different exon number
        # in each transcript.
        # Older or non-Ensembl GTFs may omit the exon_id attribute, in
        # which case we build Exon objects directly from the exon row
        # and synthesize a stable per-transcript ID.
        has_exon_id = self.db.column_exists("exon", "exon_id")
        if has_exon_id:
            columns = ["exon_number", "exon_id"]
        else:
            columns = ["exon_number", "seqname", "start", "end", "strand"]
        rows = self.db.query(
            columns, filter_column="transcript_id", filter_value=self.id, feature="exon"
        )

        # fill this list in its correct order (by exon_number) by using
        # the exon_number as a 1-based list offset
        exons = [None] * len(rows)

        for row in rows:
            exon_number = int(row[0])
            if exon_number < 1:
                raise ValueError("Invalid exon number: %s" % exon_number)
            elif exon_number > len(exons):
                raise ValueError(
                    "Invalid exon number: %s (max expected = %d)"
                    % (exon_number, len(exons))
                )

            if has_exon_id:
                exon_id = row[1]
                exon = self.genome.exon_by_id(exon_id)
                if exon is None:
                    raise ValueError(
                        "Missing exon %s for transcript %s" % (exon_number, self.id)
                    )
            else:
                _, seqname, start, end, strand = row
                exon = Exon(
                    exon_id="%s_exon_%d" % (self.id, exon_number),
                    contig=seqname,
                    start=start,
                    end=end,
                    strand=strand,
                    gene_name=self.gene_name,
                    gene_id=self.gene_id,
                )

            # exon_number is 1-based, convert to list index by subtracting 1
            exons[exon_number - 1] = exon
        return exons

    # possible annotations associated with transcripts
    _TRANSCRIPT_FEATURES = {"start_codon", "stop_codon", "UTR", "CDS"}

    @memoize
    def _transcript_feature_position_ranges(self, feature, required=True):
        """
        Find start/end chromosomal position range of features
        (such as start codon) for this transcript.
        """
        if feature not in self._TRANSCRIPT_FEATURES:
            raise ValueError("Invalid transcript feature: %s" % feature)

        results = self.db.query(
            select_column_names=["start", "end"],
            filter_column="transcript_id",
            filter_value=self.id,
            feature=feature,
        )

        if required and len(results) == 0:
            raise ValueError(
                "Transcript %s does not contain feature %s" % (self.id, feature)
            )
        return results

    @memoize
    def _transcript_feature_positions(self, feature):
        """
        Get unique positions for feature, raise an error if feature is absent.
        """
        ranges = self._transcript_feature_position_ranges(feature, required=True)
        results = []
        # a feature (such as a stop codon), maybe be split over multiple
        # contiguous ranges. Collect all the nucleotide positions into a
        # single list.
        for start, end in ranges:
            # since ranges are [inclusive, inclusive] and
            # Python ranges are [inclusive, exclusive) we have to increment
            # the end position
            for position in range(start, end + 1):
                if position in results:
                    raise ValueError(
                        "Repeated position %d for %s" % (position, feature)
                    )
                results.append(position)
        return results

    @memoize
    def _codon_positions(self, feature):
        """
        Parameters
        ----------
        feature : str
            Possible values are "start_codon" or "stop_codon"

        Returns list of three chromosomal positions.
        """
        results = self._transcript_feature_positions(feature)
        if len(results) != 3:
            raise ValueError(
                "Expected 3 positions for %s of %s but got %d"
                % (feature, self.id, len(results))
            )
        return results

    @cached_property
    def contains_start_codon(self):
        """
        Does this transcript have an annotated start_codon entry?
        """
        start_codons = self._transcript_feature_position_ranges(
            "start_codon", required=False
        )
        return len(start_codons) > 0

    @cached_property
    def contains_stop_codon(self):
        """
        Does this transcript have an annotated stop_codon entry?
        """
        stop_codons = self._transcript_feature_position_ranges(
            "stop_codon", required=False
        )
        return len(stop_codons) > 0

    @cached_property
    def start_codon_complete(self):
        """
        Does the start codon span 3 genomic positions?
        """
        try:
            self._codon_positions("start_codon")
        except ValueError:
            return False
        return True

    @cached_property
    def stop_codon_complete(self):
        """
        Does the stop codon span 3 genomic positions?
        """
        try:
            self._codon_positions("stop_codon")
        except ValueError:
            return False
        return True

    @cached_property
    def start_codon_positions(self):
        """
        Chromosomal positions of nucleotides in start codon.
        """
        return self._codon_positions("start_codon")

    @cached_property
    def stop_codon_positions(self):
        """
        Chromosomal positions of nucleotides in stop codon.
        """
        return self._codon_positions("stop_codon")

    @cached_property
    def exon_intervals(self):
        """List of (start,end) tuples for each exon of this transcript,
        in the order specified by the 'exon_number' column of the
        exon table.
        """
        results = self.db.query(
            select_column_names=["exon_number", "start", "end"],
            filter_column="transcript_id",
            filter_value=self.id,
            feature="exon",
        )
        sorted_intervals = [None] * len(results)
        for exon_number_raw, start, end in results:
            exon_number = int(exon_number_raw)
            if exon_number < 1 or exon_number > len(sorted_intervals):
                raise ValueError(
                    "Invalid exon number: %s (max expected = %d)"
                    % (exon_number, len(sorted_intervals))
                )
            sorted_intervals[exon_number - 1] = (start, end)
        return sorted_intervals

    @cached_property
    def _exon_unspliced_offsets(self):
        """Cached ``(unspliced_start, unspliced_end, spliced_start)`` per exon."""
        ranges = []
        total_spliced_offset = 0
        for exon_start, exon_end in self.exon_intervals:
            exon_unspliced_start, exon_unspliced_end = self.offset_range(
                exon_start, exon_end
            )
            ranges.append(
                (exon_unspliced_start, exon_unspliced_end, total_spliced_offset)
            )
            total_spliced_offset += exon_end - exon_start + 1
        return tuple(ranges)

    def spliced_offset(self, position):
        """
        Convert from an absolute chromosomal position to the offset into
        this transcript's spliced mRNA.

        Returns a zero-based index into ``sequence``. Position must be
        inside an exon; otherwise raises ``ValueError``.
        """
        if type(position) is not int:
            raise TypeError(
                "Position argument must be an integer, got %s : %s"
                % (position, type(position))
            )

        if position < self.start or position > self.end:
            raise ValueError(
                "Invalid position: %d (must be between %d and %d)"
                % (position, self.start, self.end)
            )

        # offset from beginning of unspliced transcript (including introns)
        unspliced_offset = self.offset(position)

        # traverse exons in order of their appearance on the strand
        # Since absolute positions may decrease if on the negative strand,
        # we instead use unspliced offsets to get always increasing indices.
        for (
            exon_unspliced_start,
            exon_unspliced_end,
            total_spliced_offset,
        ) in self._exon_unspliced_offsets:
            if exon_unspliced_start <= unspliced_offset <= exon_unspliced_end:
                return total_spliced_offset + (unspliced_offset - exon_unspliced_start)
        raise ValueError(
            "Couldn't find position %d on any exon of %s" % (position, self.id)
        )

    @cached_property
    def start_codon_unspliced_offsets(self):
        """
        Offsets from start of unspliced pre-mRNA transcript
        of nucleotides in start codon.
        """
        return [self.offset(position) for position in self.start_codon_positions]

    @cached_property
    def stop_codon_unspliced_offsets(self):
        """
        Offsets from start of unspliced pre-mRNA transcript
        of nucleotides in stop codon.
        """
        return [self.offset(position) for position in self.stop_codon_positions]

    def _contiguous_offsets(self, offsets):
        """
        Sorts the input list of integer offsets,
        ensures that values are contiguous.
        """
        offsets.sort()
        for i in range(len(offsets) - 1):
            if offsets[i] + 1 != offsets[i + 1]:
                raise ValueError("Offsets not contiguous: %s" % (offsets,))
        return offsets

    @cached_property
    def start_codon_spliced_offsets(self):
        """
        Offsets from start of spliced mRNA transcript
        of nucleotides in start codon.
        """
        offsets = [
            self.spliced_offset(position) for position in self.start_codon_positions
        ]
        return self._contiguous_offsets(offsets)

    @cached_property
    def stop_codon_spliced_offsets(self):
        """
        Offsets from start of spliced mRNA transcript
        of nucleotides in stop codon.
        """
        offsets = [
            self.spliced_offset(position) for position in self.stop_codon_positions
        ]
        return self._contiguous_offsets(offsets)

    @cached_property
    def coding_sequence_position_ranges(self):
        """
        Return absolute chromosome position ranges for CDS fragments
        of this transcript, including the stop codon (which Ensembl
        encodes as a separate feature from the CDS).
        """
        ranges = list(self._transcript_feature_position_ranges("CDS"))
        if self.contains_stop_codon:
            ranges.extend(
                self._transcript_feature_position_ranges("stop_codon", required=False)
            )
        return merge_intervals(ranges)

    # NCBI translation tables in which TAA encodes tyrosine, so a poly(A) tail
    # can't complete a TAA stop codon.
    _TAA_NOT_STOP_TABLES = frozenset({14, 33})

    @cached_property
    def _poly_a_stop_coding_end(self):
        """
        Spliced offset of the T or TA that the poly(A) tail completes as a TAA
        stop codon, or None; see ``stop_codon_completed_by_polyadenylation``.
        """
        if self.contains_stop_codon or not self.start_codon_complete:
            return None
        cds = self._transcript_feature_position_ranges("CDS", required=False)
        if not cds:
            return None
        if self.on_forward_strand:
            coding_end, transcript_end = max(end for _, end in cds), self.end
        else:
            coding_end, transcript_end = min(start for start, _ in cds), self.start
        if coding_end != transcript_end:
            return None
        compartment = compartment_for_contig(
            self.contig, self.genome.contig_compartments
        )
        if compartment != "mitochondrial":
            return None
        if self.translation_table in self._TAA_NOT_STOP_TABLES:
            return None
        if self.sequence is None:
            return None
        start = self.first_start_codon_spliced_offset
        end = self.spliced_offset(coding_end)
        partial_codon = self.sequence[end + 1 - (end + 1 - start) % 3 : end + 1]
        return end if partial_codon.upper() in ("T", "TA") else None

    @cached_property
    def stop_codon_completed_by_polyadenylation(self):
        """
        Does the poly(A) tail complete this transcript's stop codon?

        Several mitochondrial reading frames end in ``T`` or ``TA`` at the 3'
        end of the transcript, and polyadenylation adds the rest of a ``TAA``
        stop codon. In human these are MT-ND1, MT-ND2, MT-CO3, MT-ND3, MT-ND4
        and MT-CYB (NCBI NC_012920.1). Ensembl gives them no ``stop_codon``
        row, so ``contains_stop_codon`` and ``complete`` are False.

        True when the transcript is on a mitochondrial contig, its genetic
        code reads ``TAA`` as a stop, it has a three-base start codon and no
        ``stop_codon`` row, and its CDS reaches the transcript's 3' end one
        or two bases past the last full codon, in ``T`` or ``TA``. False when
        the transcript sequence is unavailable.

        For such a transcript, ``coding_sequence`` ends in that ``T`` or
        ``TA``, and ``three_prime_utr_sequence`` is empty.
        """
        return self._poly_a_stop_coding_end is not None

    @cached_property
    def complete(self):
        """
        Consider a transcript complete if it has three-base start and stop
        codons and a coding sequence whose length is divisible by 3.

        A stop codon that polyadenylation completes doesn't count, since the
        annotation has no stop codon; see
        ``stop_codon_completed_by_polyadenylation``.
        """
        if not (
            self.contains_start_codon
            and self.start_codon_complete
            and self.contains_stop_codon
            and self.stop_codon_complete
        ):
            return False
        if "coding_sequence" in self.__dict__:
            coding_sequence = self.__dict__["coding_sequence"]
            return coding_sequence is not None and len(coding_sequence) % 3 == 0
        if "sequence" in self.__dict__:
            seq = self.__dict__["sequence"]
            seq_len = None if seq is None else len(seq)
        else:
            seq_len = lookup_sequence_length_with_version_fallback(
                self.genome.transcript_sequences,
                self.transcript_id,
                version=self.transcript_version,
            )
        if seq_len is None:
            return False
        start = self.first_start_codon_spliced_offset
        end = self.last_stop_codon_spliced_offset
        cds_len = max(0, min(seq_len, end + 1) - start)
        return cds_len % 3 == 0

    @cached_property
    def sequence(self):
        """
        Spliced cDNA sequence of transcript
        (includes 5" UTR, coding sequence, and 3" UTR)
        """
        return lookup_sequence_with_version_fallback(
            self.genome.transcript_sequences,
            self.transcript_id,
            version=self.transcript_version,
        )

    @cached_property
    def first_start_codon_spliced_offset(self):
        """
        Offset of first nucleotide in start codon into the spliced mRNA
        (excluding introns)
        """
        start_offsets = self.start_codon_spliced_offsets
        return min(start_offsets)

    @cached_property
    def last_stop_codon_spliced_offset(self):
        """
        Offset of last nucleotide in stop codon into the spliced mRNA
        (excluding introns)
        """
        stop_offsets = self.stop_codon_spliced_offsets
        return max(stop_offsets)

    @cached_property
    def coding_sequence(self):
        """
        cDNA coding sequence (from start codon to stop codon, without
        any introns)

        When the poly(A) tail completes the stop codon
        (``stop_codon_completed_by_polyadenylation``), it ends in the ``T``
        or ``TA`` at the transcript's 3' end, so its length isn't divisible
        by 3.
        """
        if self.sequence is None:
            return None

        # Some GTF annotations (e.g. fragments in Ensembl Plants) leave a
        # protein-coding transcript without a start_codon or stop_codon
        # feature. Return None rather than crashing when either endpoint of
        # the CDS cannot be located.
        if self.start_codon_complete and self.stop_codon_complete:
            end = self.last_stop_codon_spliced_offset
        elif self.stop_codon_completed_by_polyadenylation:
            end = self._poly_a_stop_coding_end
        else:
            return None

        start = self.first_start_codon_spliced_offset

        # If start codon is the at nucleotide offsets [3,4,5] and
        # stop codon is at nucleotide offsets  [20,21,22]
        # then start = 3 and end = 22.
        #
        # Adding 1 to end since Python uses non-inclusive ends in slices/ranges.
        return self.sequence[start : end + 1]

    @cached_property
    def five_prime_utr_sequence(self):
        """
        cDNA sequence of 5' UTR
        (untranslated region at the beginning of the transcript)
        """
        if self.sequence is None or not self.start_codon_complete:
            return None
        return self.sequence[: self.first_start_codon_spliced_offset]

    @cached_property
    def three_prime_utr_sequence(self):
        """
        cDNA sequence of 3' UTR
        (untranslated region at the end of the transcript)

        Empty when the poly(A) tail completes the stop codon.
        """
        if self.sequence is None:
            return None
        if self.stop_codon_complete:
            return self.sequence[self.last_stop_codon_spliced_offset + 1 :]
        return "" if self.stop_codon_completed_by_polyadenylation else None

    @cached_property
    def transcript_version(self):
        """
        Ensembl annotation version for this transcript (int) or None if the
        GTF did not provide a transcript_version attribute.
        """
        if not self.db.column_exists("transcript", "transcript_version"):
            return None
        result = self.db.query_one(
            select_column_names=["transcript_version"],
            filter_column="transcript_id",
            filter_value=self.id,
            feature="transcript",
            required=False,
        )
        if not result or not result[0]:
            return None
        return int(result[0])

    @property
    def version(self):
        """Alias for `transcript_version`."""
        return self.transcript_version

    @property
    def versioned_transcript_id(self):
        """``transcript_id.transcript_version`` when available, else ``transcript_id``."""
        if self.transcript_version is None:
            return self.transcript_id
        return format_versioned_id(self.transcript_id, self.transcript_version)

    @property
    def versioned_id(self):
        """Alias for `versioned_transcript_id`."""
        return self.versioned_transcript_id

    @cached_property
    def protein_id(self):
        # Noncoding-only/custom annotations can legitimately have no CDS table,
        # and custom CDS annotations need not carry protein identifiers.
        if not self.db.column_exists("CDS", "protein_id"):
            return None
        result_tuple = self.db.query_one(
            select_column_names=["protein_id"],
            filter_column="transcript_id",
            filter_value=self.id,
            feature="CDS",
            distinct=True,
            required=False,
        )
        if result_tuple:
            return result_tuple[0]
        else:
            return None

    @cached_property
    def protein(self):
        """
        `Protein` view object for this transcript's encoded protein,
        or ``None`` if this transcript is non-coding.
        """
        from .protein import Protein

        if not self.protein_id:
            return None
        protein_version = None
        if self.db.column_exists("CDS", "protein_version"):
            result = self.db.query_one(
                select_column_names=["protein_version"],
                filter_column="transcript_id",
                filter_value=self.id,
                feature="CDS",
                distinct=True,
                required=False,
            )
            if result and result[0]:
                protein_version = int(result[0])
        return Protein(
            protein_id=self.protein_id,
            protein_version=protein_version,
            genome=self.genome,
        )

    @cached_property
    def protein_sequence(self):
        if not self.protein_id:
            return None
        return lookup_sequence_with_version_fallback(
            self.genome.protein_sequences,
            self.protein_id,
            version=self.protein.protein_version,
        )

    @property
    def fasta_version(self):
        """
        Integer version that the cDNA FASTA header carried for this
        transcript, or ``None`` if the FASTA didn't carry one (older
        Ensembl releases shipped bare headers) or no transcript FASTA
        is attached to the genome.

        Differs from `transcript_version` (which comes from the
        GTF's ``transcript_version`` attribute). When the two disagree,
        the FASTA version is the authoritative source-of-truth for the
        bytes returned by `sequence`.
        """
        if not self.genome.requires_transcript_fasta:
            return None
        return self.genome.transcript_sequences.fasta_version(self.transcript_id)
