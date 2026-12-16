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

"""Gene feature model combining genomic coordinates with transcript lookups."""

from functools import cached_property

from .locus_with_genome import LocusWithGenome
from .versioned_ids import format_versioned_id


class Gene(LocusWithGenome):
    """Annotated gene feature localized to a reference genome.

    Parameters
    ----------
    gene_id : str
        Stable gene identifier (e.g. ``"ENSG00000141510"``).
    gene_name : str or None
        Gene symbol (e.g. ``"TP53"``), or ``None`` if absent from the GTF.
    contig : str
        Chromosome or contig name.
    start : int
        One-based inclusive start coordinate on ``contig``.
    end : int
        One-based inclusive end coordinate on ``contig``.
    strand : str
        Strand orientation (``"+"`` or ``"-"``).
    biotype : str or None
        Ensembl gene biotype (e.g. ``"protein_coding"``).
    genome : Genome
        Genome annotation database containing this gene.
    """

    def __init__(self, gene_id, gene_name, contig, start, end, strand, biotype, genome):
        LocusWithGenome.__init__(
            self,
            contig=contig,
            start=start,
            end=end,
            strand=strand,
            biotype=biotype,
            genome=genome,
        )
        self.gene_id = gene_id
        self.gene_name = gene_name

    @property
    def id(self):
        """
        Alias for gene_id necessary for backwards compatibility.
        """
        return self.gene_id

    @property
    def name(self):
        """
        Alias for gene_name necessary for backwards compatibility.
        """
        return self.gene_name

    def __str__(self):
        return (
            "Gene(gene_id='%s',"
            " gene_name='%s',"
            " biotype='%s',"
            " contig='%s',"
            " start=%d,"
            " end=%d, strand='%s', genome='%s')"
        ) % (
            self.gene_id,
            self.gene_name,
            self.biotype,
            self.contig,
            self.start,
            self.end,
            self.strand,
            self.genome.reference_name,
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
        state_dict["gene_id"] = self.gene_id
        state_dict["gene_name"] = self.gene_name
        return state_dict

    @cached_property
    def gene_version(self):
        """
        Ensembl annotation version for this gene (int) or None if the GTF
        did not provide a gene_version attribute.
        """
        if not self.db.column_exists("gene", "gene_version"):
            return None
        result = self.db.query_one(
            select_column_names=["gene_version"],
            filter_column="gene_id",
            filter_value=self.id,
            feature="gene",
            required=False,
        )
        if not result or not result[0]:
            return None
        return int(result[0])

    @property
    def version(self):
        """Alias for `gene_version`."""
        return self.gene_version

    @property
    def versioned_gene_id(self):
        """``gene_id.gene_version`` when a version is available, else ``gene_id``."""
        if self.gene_version is None:
            return self.gene_id
        return format_versioned_id(self.gene_id, self.gene_version)

    @property
    def versioned_id(self):
        """Alias for `versioned_gene_id`."""
        return self.versioned_gene_id

    @cached_property
    def transcripts(self):
        """
        Property which dynamically construct transcript objects for all
        transcript IDs associated with this gene.
        """
        transcript_id_results = self.db.query(
            select_column_names=["transcript_id"],
            filter_column="gene_id",
            filter_value=self.id,
            feature="transcript",
            distinct=False,
            required=False,
        )

        # We're doing a SQL query for each transcript ID to fetch
        # its particular information, might be more efficient if we
        # just get all the columns here, but how do we keep that modular?
        return [
            self.genome.transcript_by_id(result[0]) for result in transcript_id_results
        ]

    @cached_property
    def exons(self):
        """Unique `Exon` objects across all transcripts of this gene, sorted by locus."""
        exon_set = set([])
        for transcript in self.transcripts:
            for exon in transcript.exons:
                exon_set.add(exon)
        return list(sorted(exon_set))
