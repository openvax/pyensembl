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

"""Private mixin providing gene, transcript, exon, protein, and locus queries for Genome."""

from collections.abc import Iterable
import sys
from typing import TYPE_CHECKING, Any, Optional

from .common import merge_intervals
from .exon import Exon
from .gene import Gene
from .gene_name_aliases import (
    GeneNameAliases,
    normalize_aliases,
    stable_ensembl_gene_id,
)
from .normalization import normalize_chromosome, normalize_strand
from .search import find_nearest_locus
from .transcript import Transcript
from .transcript_tags import parse_ccds_id, parse_transcript_tags
from .versioned_ids import (
    format_versioned_id,
    match_version,
    normalize_ensembl_id,
    split_versioned_id,
)


def parse_transcript_support_level(value):
    """
    Coerce a raw ``transcript_support_level`` attribute into an int or None.

    Recent Ensembl releases append text such as
    ``"1 (assigned to previous version 5)"`` after the numeric TSL, and
    older or missing entries can be ``None`` or the literal string ``"NA"``.
    Keep only the leading whitespace-separated token and return it as an
    int when it is a digit, otherwise None.
    """
    if not value:
        return None
    tokens = value.split()
    leading = tokens[0] if tokens else None
    if leading and leading.isdigit():
        return int(leading)
    return None


_DEFAULT_PARSE_TSL = parse_transcript_support_level


def _resolve_parse_tsl():
    genome_module = sys.modules.get("pyensembl.genome")
    if genome_module is not None:
        attr = getattr(
            genome_module,
            "_parse_transcript_support_level",
            parse_transcript_support_level,
        )
        if attr is not _DEFAULT_PARSE_TSL:
            return attr
    return parse_transcript_support_level


class GenomeQueryMixin:
    """Annotation query methods for genes, transcripts, exons, proteins, and loci."""

    if TYPE_CHECKING:
        _genes: dict[Any, Any]
        _transcripts: dict[Any, Any]
        _exons: dict[Any, Any]
        _transcript_to_gene_map: Optional[dict[str, tuple[str, str]]]

        @property
        def db(self) -> Any: ...

        @property
        def requires_gtf(self) -> bool: ...

        @property
        def transcript_sequences(self) -> Any: ...

        @property
        def protein_sequences(self) -> Any: ...

    def _all_feature_values(
        self,
        column,
        feature,
        distinct=True,
        contig=None,
        strand=None,
        biotype=None,
    ):
        """
        Lookup of all values for a particular feature property from the
        database. Repeated queries are cached in memory by the database.

        Parameters
        ----------

        column : str
            Name of property (e.g. exon_id)

        feature : str
            Type of entry (e.g. exon)

        distinct : bool, optional
            Keep only unique values

        contig : str, optional
            Restrict query to particular contig

        strand : str, optional
            Restrict results to "+" or "-" strands

        biotype : str, optional
            Restrict results to rows whose ``{feature}_biotype`` column
            matches this value (e.g. ``"protein_coding"``). Only meaningful
            for the ``gene`` and ``transcript`` features.

        Returns a list constructed from query results.
        """
        return self.db.query_feature_values(
            column=column,
            feature=feature,
            distinct=distinct,
            contig=contig,
            strand=strand,
            biotype=biotype,
        )

    def transcript_sequence(self, transcript_id):
        """Return cDNA nucleotide sequence of transcript, or None if
        transcript doesn't have cDNA sequence. A versioned ID such as
        ``ENST00000269305.8`` must match this annotation's version.
        """
        return self._sequence_of_id(
            self.transcript_sequences, "transcript_id", transcript_id
        )

    def protein_sequence(self, protein_id):
        """Return amino-acid sequence of protein, or None if the protein is
        absent from the FASTA. A versioned ID such as ``ENSP00000269305.4``
        must match this annotation's version.
        """
        return self._sequence_of_id(self.protein_sequences, "protein_id", protein_id)

    def _sequence_of_id(self, sequences, id_column, sequence_id):
        bare, version = split_versioned_id(sequence_id)
        fasta_versions = sequences.recorded_versions(bare)
        if self.requires_gtf and (
            len(fasta_versions) > 1 if version is None else not fasta_versions
        ):
            # The FASTA can't settle this ID by itself: Ensembl FASTA headers
            # before release 83 carry no versions, and a FASTA may hold several.
            # Use the version the GTF records.
            installed = self.db.installed_versions(id_column, sequence_id)
            gtf_id = match_version(sequence_id, installed)
            if gtf_id is not None and installed[gtf_id] is not None:
                sequence_id = bare
                if fasta_versions:
                    sequence_id = format_versioned_id(bare, installed[gtf_id])
        stored_id = sequences.stored_id(sequence_id)
        return None if stored_id is None else sequences.get(stored_id)

    def genes_at_locus(self, contig, position, end=None, strand=None):
        """
        Gene objects overlapping ``position``, or the ``position..end``
        interval, on ``contig``. Coordinates are one-based and inclusive.
        Pass ``strand`` to restrict the search to one strand.
        """
        gene_ids = self.gene_ids_at_locus(contig, position, end=end, strand=strand)
        return [self.gene_by_id(gene_id) for gene_id in gene_ids]

    def transcripts_at_locus(self, contig, position, end=None, strand=None):
        """
        Transcript objects overlapping ``position``, or the ``position..end``
        interval, on ``contig``. Coordinates are one-based and inclusive.
        Pass ``strand`` to restrict the search to one strand.
        """
        transcript_ids = self.transcript_ids_at_locus(
            contig, position, end=end, strand=strand
        )
        return [
            self.transcript_by_id(transcript_id) for transcript_id in transcript_ids
        ]

    def exons_at_locus(self, contig, position, end=None, strand=None):
        """
        Exon objects overlapping ``position``, or the ``position..end``
        interval, on ``contig``. Coordinates are one-based and inclusive.
        Pass ``strand`` to restrict the search to one strand.
        """
        exon_ids = self.exon_ids_at_locus(contig, position, end=end, strand=strand)
        return [self.exon_by_id(exon_id) for exon_id in exon_ids]

    def nearest_gene(self, contig, position, end=None, strand=None):
        """
        Find the gene on ``contig`` whose locus is nearest to the position
        (or position..end interval), even if no gene actually overlaps.

        Returns ``(distance, Gene)`` where ``distance`` is the number of
        intervening bases (0 if the query interval falls inside the gene).
        Returns ``(inf, None)`` when the contig has no genes on the
        requested strand.

        Pass ``strand`` to restrict the search to one strand of the contig.
        """
        if end is None:
            end = position
        return find_nearest_locus(
            start=position,
            end=end,
            loci=self.genes(contig=contig, strand=strand),
        )

    def merged_gene_intervals(self, contig, strand=None):
        """
        Return the union of all gene loci on ``contig`` as a sorted list of
        non-overlapping ``(start, end)`` tuples. Adjacent intervals
        (``end + 1 == next start``) are merged into one. Pass ``strand`` to
        restrict to one strand of the contig.

        Useful for asking "is this position inside any gene?" or computing
        gene-density coverage without double-counting overlapping genes.
        """
        sql = "SELECT start, end FROM gene WHERE seqname = ?"
        params = [normalize_chromosome(contig)]
        if strand is not None:
            sql += " AND strand = ?"
            params.append(normalize_strand(strand))
        rows = self.db.run_sql_query(sql, query_params=params)
        return merge_intervals(rows)

    def nearest_transcript(self, contig, position, end=None, strand=None):
        """
        Find the transcript on ``contig`` whose locus is nearest to the
        position (or position..end interval), even if no transcript
        overlaps. See `nearest_gene` for the return shape.
        """
        if end is None:
            end = position
        return find_nearest_locus(
            start=position,
            end=end,
            loci=self.transcripts(contig=contig, strand=strand),
        )

    def gene_ids_at_locus(self, contig, position, end=None, strand=None):
        """IDs of genes overlapping ``position``, or ``position..end``, on ``contig``.

        Coordinates are one-based and inclusive.

        Parameters
        ----------
        contig : str or int
            Chromosome or contig name.
        position : int
            One-based start position.
        end : int, optional
            One-based inclusive end position; defaults to ``position``.
        strand : str, optional
            Restrict matches to ``"+"`` or ``"-"``.

        Returns
        -------
        list of str
            Sorted unique gene IDs overlapping the locus.
        """
        return self.db.distinct_column_values_at_locus(
            column="gene_id",
            feature="gene",
            contig=contig,
            position=position,
            end=end,
            strand=strand,
        )

    def gene_names_at_locus(self, contig, position, end=None, strand=None):
        """
        Names of genes overlapping ``position``, or the ``position..end``
        interval, on ``contig``. Coordinates are one-based and inclusive.
        Pass ``strand`` to restrict the search to one strand.
        """
        return self.db.distinct_column_values_at_locus(
            column="gene_name",
            feature="gene",
            contig=contig,
            position=position,
            end=end,
            strand=strand,
        )

    def exon_ids_at_locus(self, contig, position, end=None, strand=None):
        """IDs of exons overlapping ``position``, or ``position..end``, on ``contig``.

        Coordinates are one-based and inclusive.

        Parameters
        ----------
        contig : str or int
            Chromosome or contig name.
        position : int
            One-based start position.
        end : int, optional
            One-based inclusive end position; defaults to ``position``.
        strand : str, optional
            Restrict matches to ``"+"`` or ``"-"``.

        Returns
        -------
        list of str
            Sorted unique exon IDs overlapping the locus.
        """
        return self.db.distinct_column_values_at_locus(
            column="exon_id",
            feature="exon",
            contig=contig,
            position=position,
            end=end,
            strand=strand,
        )

    def transcript_ids_at_locus(self, contig, position, end=None, strand=None):
        """IDs of transcripts overlapping ``position``, or ``position..end``, on ``contig``.

        Coordinates are one-based and inclusive.

        Parameters
        ----------
        contig : str or int
            Chromosome or contig name.
        position : int
            One-based start position.
        end : int, optional
            One-based inclusive end position; defaults to ``position``.
        strand : str, optional
            Restrict matches to ``"+"`` or ``"-"``.

        Returns
        -------
        list of str
            Sorted unique transcript IDs overlapping the locus.
        """
        return self.db.distinct_column_values_at_locus(
            column="transcript_id",
            feature="transcript",
            contig=contig,
            position=position,
            end=end,
            strand=strand,
        )

    def transcript_names_at_locus(self, contig, position, end=None, strand=None):
        """Names of transcripts overlapping ``position``, or ``position..end``, on ``contig``.

        Coordinates are one-based and inclusive.

        Parameters
        ----------
        contig : str or int
            Chromosome or contig name.
        position : int
            One-based start position.
        end : int, optional
            One-based inclusive end position; defaults to ``position``.
        strand : str, optional
            Restrict matches to ``"+"`` or ``"-"``.

        Returns
        -------
        list of str
            Sorted unique transcript names overlapping the locus.
        """
        return self.db.distinct_column_values_at_locus(
            column="transcript_name",
            feature="transcript",
            contig=contig,
            position=position,
            end=end,
            strand=strand,
        )

    def protein_ids_at_locus(self, contig, position, end=None, strand=None):
        """IDs of proteins whose CDS overlaps ``position``, or ``position..end``, on ``contig``.

        Coordinates are one-based and inclusive.

        Parameters
        ----------
        contig : str or int
            Chromosome or contig name.
        position : int
            One-based start position.
        end : int, optional
            One-based inclusive end position; defaults to ``position``.
        strand : str, optional
            Restrict matches to ``"+"`` or ``"-"``.

        Returns
        -------
        list of str
            Sorted unique protein IDs overlapping the locus.
        """
        return self.db.distinct_column_values_at_locus(
            column="protein_id",
            feature="CDS",
            contig=contig,
            position=position,
            end=end,
            strand=strand,
        )

    ###################################################
    #
    #         Methods which return Locus objects
    #         containing (contig, start, stop, strand)
    #         of various genomic entities
    #
    ###################################################

    def locus_of_gene_id(self, gene_id):
        """
        Given a gene ID returns Locus with: chromosome, start, stop, strand
        """
        return self.db.query_locus(
            filter_column="gene_id", filter_value=gene_id, feature="gene"
        )

    def loci_of_gene_names(self, gene_name):
        """
        Given a gene name returns list of Locus objects with fields:
            chromosome, start, stop, strand
        You can get multiple results since a gene might have multiple copies
        in the genome.
        """
        return self.db.query_loci("gene_name", gene_name, "gene")

    def locus_of_transcript_id(self, transcript_id):
        """Return the genomic `Locus` of a transcript ID.

        Parameters
        ----------
        transcript_id : str
            Transcript identifier (bare or versioned).

        Returns
        -------
        Locus
            Genomic coordinates of the transcript.
        """
        return self.db.query_locus(
            filter_column="transcript_id",
            filter_value=transcript_id,
            feature="transcript",
        )

    def locus_of_exon_id(self, exon_id):
        """
        Given an exon ID returns Locus
        """
        return self.db.query_locus("exon_id", exon_id, feature="exon")

    ###################################################
    #
    #                  Contigs
    #
    ###################################################

    def contigs(self):
        """
        Returns all contig names for any gene in the genome
        (field called "seqname" in Ensembl GTF files)
        """
        return self.db.query_feature_values("seqname", "gene")

    ###################################################
    #
    #             Gene Info Objects
    #
    ###################################################

    def genes(self, contig=None, strand=None, biotype=None):
        """
        Returns all Gene objects in the database. Can be restricted to a
        particular contig/chromosome, strand, or biotype.

        Parameters
        ----------
        contig : str
            Only return genes on the given contig.

        strand : str
            Only return genes on this strand.

        biotype : str
            Only return genes with this Ensembl ``gene_biotype``
            (e.g. ``"protein_coding"``).
        """
        gene_ids = self.gene_ids(contig=contig, strand=strand, biotype=biotype)
        return [self.gene_by_id(gene_id) for gene_id in gene_ids]

    def gene_by_id(self, gene_id):
        """
        Construct a Gene object for the given gene ID, such as
        ``"ENSG00000141510"``. A versioned ID such as
        ``"ENSG00000141510.16"`` must match this annotation's version.
        """
        if gene_id not in self._genes:
            field_names = [
                "gene_id",
                "seqname",
                "start",
                "end",
                "strand",
            ]
            optional_field_names = [
                "gene_name",
                "gene_biotype",
            ]
            # Do not look for gene_name and gene_biotype if they are
            # not in the database.
            field_names.extend(
                [
                    name
                    for name in optional_field_names
                    if self.db.column_exists("gene", name)
                ]
            )
            result = self.db.query_one(
                field_names,
                filter_column="gene_id",
                filter_value=gene_id,
                feature="gene",
            )
            if not result:
                raise ValueError("Gene not found: %s" % (gene_id,))

            # The stored ID may differ in form from the one given,
            # e.g. bare where a versioned ID was requested
            data = dict(zip(field_names, result))
            gene_id = data["gene_id"]
            if gene_id not in self._genes:
                self._genes[gene_id] = Gene(
                    gene_id=gene_id,
                    gene_name=data.get("gene_name"),
                    contig=data["seqname"],
                    start=data["start"],
                    end=data["end"],
                    strand=data["strand"],
                    biotype=data.get("gene_biotype"),
                    genome=self,
                )

        return self._genes[gene_id]

    def genes_by_name(self, gene_name, aliases=None):
        """
        Get all the unique genes with the given name (there might be multiple
        due to copies in the genome), return a list containing a Gene object
        for each distinct ID.

        aliases optionally supplies a name-to-gene-ID mapping, for example
        GeneNameAliases.from_hgnc(path). Include all exact and alias matches
        present in this annotation. No alias data is downloaded by a query.
        """
        gene_ids = self.gene_ids_of_gene_name(gene_name, aliases=aliases)
        return [self.gene_by_id(gene_id) for gene_id in gene_ids]

    def gene_by_protein_id(self, protein_id):
        """
        Get the gene ID associated with the given protein ID,
        return its Gene object
        """
        gene_id = self.gene_id_of_protein_id(protein_id)
        return self.gene_by_id(gene_id)

    ###################################################
    #
    #             Gene Names
    #
    ###################################################

    def _query_gene_name(self, property_name, property_value, feature_type):
        results = self.db.query(
            select_column_names=["gene_name"],
            filter_column=property_name,
            filter_value=property_value,
            feature=feature_type,
            distinct=True,
            required=True,
        )
        return str(results[0][0])

    def gene_names(self, contig=None, strand=None):
        """
        Return all genes in the database,
        optionally restrict to a chromosome and/or strand.
        """
        return self._all_feature_values(
            column="gene_name", feature="gene", contig=contig, strand=strand
        )

    def gene_name_of_gene_id(self, gene_id):
        """Return the gene symbol associated with a gene ID.

        Parameters
        ----------
        gene_id : str
            Gene identifier (bare or versioned).

        Returns
        -------
        str
            Gene name recorded in the annotation.
        """
        return self._query_gene_name("gene_id", gene_id, "gene")

    def gene_name_of_transcript_id(self, transcript_id):
        """Return the gene symbol associated with a transcript ID.

        Parameters
        ----------
        transcript_id : str
            Transcript identifier (bare or versioned).

        Returns
        -------
        str
            Parent gene name recorded in the annotation.
        """
        return self._query_gene_name("transcript_id", transcript_id, "transcript")

    def gene_name_of_transcript_name(self, transcript_name):
        """Return the gene symbol associated with a transcript name.

        Parameters
        ----------
        transcript_name : str
            Transcript name (e.g. ``"TP53-201"``).

        Returns
        -------
        str
            Parent gene name recorded in the annotation.
        """
        return self._query_gene_name("transcript_name", transcript_name, "transcript")

    def gene_name_of_exon_id(self, exon_id):
        """Return the gene symbol associated with an exon ID.

        Parameters
        ----------
        exon_id : str
            Exon identifier (bare or versioned).

        Returns
        -------
        str
            Parent gene name recorded in the annotation.
        """
        return self._query_gene_name("exon_id", exon_id, "exon")

    ###################################################
    #
    #             Gene IDs
    #
    ###################################################

    def _query_gene_ids(self, property_name, value, feature="gene"):
        results = self.db.query(
            select_column_names=["gene_id"],
            filter_column=property_name,
            filter_value=value,
            feature=feature,
            distinct=True,
            required=True,
        )
        return [str(result[0]) for result in results if result[0]]

    def gene_ids(self, contig=None, strand=None, biotype=None):
        """
        What are all the gene IDs (optionally restrict to a given
        chromosome/contig, strand, or ``gene_biotype``).
        """
        return self._all_feature_values(
            column="gene_id",
            feature="gene",
            contig=contig,
            strand=strand,
            biotype=biotype,
        )

    def gene_ids_of_gene_name(self, gene_name, aliases=None):
        """
        What are the gene IDs associated with a given gene name?
        (due to copy events, there might be multiple genes per name)

        aliases is an optional mapping from names to one or more stable IDs.
        Unknown IDs are ignored; ambiguous names retain every matching gene.
        """
        if aliases is None:
            results = self._query_gene_ids("gene_name", gene_name)
        else:
            alias_species = getattr(aliases, "species", None)
            genome_species = getattr(getattr(self, "species", None), "latin_name", None)
            if alias_species and genome_species and alias_species != genome_species:
                raise ValueError(
                    "Gene aliases for %s cannot be used with %s"
                    % (alias_species, genome_species)
                )
            alias_map = (
                aliases
                if isinstance(aliases, GeneNameAliases)
                else normalize_aliases(aliases)
            )
            candidates = alias_map.get(gene_name, ())
            results = []
            if self.db.column_exists("gene", "gene_name"):
                results = [
                    str(row[0])
                    for row in self.db.query(
                        ["gene_id"], "gene_name", gene_name, "gene", distinct=True
                    )
                    if row[0]
                ]
            if candidates:
                stable_ids = {
                    stable_ensembl_gene_id(gene_id) for gene_id in candidates
                }
                results.extend(
                    gene_id
                    for gene_id in self.gene_ids()
                    if stable_ensembl_gene_id(gene_id) in stable_ids
                )
            results = sorted(set(results))
        if len(results) == 0:
            raise ValueError("Gene name not found: %s" % gene_name)
        return results

    def gene_id_of_protein_id(self, protein_id):
        """
        What is the gene ID associated with a given protein ID?
        """
        results = self._query_gene_ids("protein_id", protein_id, feature="CDS")
        if len(results) == 0:
            raise ValueError("Protein ID not found: %s" % protein_id)
        elif len(results) > 1:
            raise ValueError(
                (
                    "Should have only one gene ID for a given protein ID, "
                    "but found %d: %s"
                )
                % (len(results), results)
            )
        return results[0]

    ###################################################
    #
    #             Transcript Info Objects
    #
    ###################################################

    def transcripts(self, contig=None, strand=None, biotype=None):
        """
        Construct Transcript object for every transcript entry in
        the database. Optionally restrict to a particular contig, strand,
        or ``transcript_biotype`` (e.g. ``"protein_coding"``).
        """
        transcript_ids = self.transcript_ids(
            contig=contig, strand=strand, biotype=biotype
        )
        return [
            self.transcript_by_id(transcript_id) for transcript_id in transcript_ids
        ]

    def transcript_by_id(self, transcript_id):
        """
        Construct a Transcript object for the given transcript ID, such as
        ``"ENST00000269305"``. A versioned ID such as
        ``"ENST00000269305.8"`` must match this annotation's version.
        """
        if transcript_id not in self._transcripts:
            optional_field_names = [
                "transcript_name",
                "transcript_biotype",
                "transcript_support_level",
                "ccds_id",
                "tag",
            ]
            field_names = [
                "transcript_id",
                "seqname",
                "start",
                "end",
                "strand",
                "gene_id",
            ]
            # Do not look for the optional fields if they are not in the database.
            field_names.extend(
                [
                    name
                    for name in optional_field_names
                    if self.db.column_exists("transcript", name)
                ]
            )
            result = self.db.query_one(
                select_column_names=field_names,
                filter_column="transcript_id",
                filter_value=transcript_id,
                feature="transcript",
                distinct=True,
            )
            if not result:
                raise ValueError("Transcript not found: %s" % (transcript_id,))

            # The stored ID may differ in form from the one given,
            # e.g. bare where a versioned ID was requested
            data = dict(zip(field_names, result))
            transcript_id = data["transcript_id"]
            has_tag_column = "tag" in field_names
            if transcript_id not in self._transcripts:
                self._transcripts[transcript_id] = Transcript(
                    transcript_id=transcript_id,
                    transcript_name=data.get("transcript_name"),
                    contig=data["seqname"],
                    start=data["start"],
                    end=data["end"],
                    strand=data["strand"],
                    biotype=data.get("transcript_biotype"),
                    gene_id=data["gene_id"],
                    genome=self,
                    support_level=_resolve_parse_tsl()(
                        data.get("transcript_support_level")
                    ),
                    ccds_id=parse_ccds_id(data.get("ccds_id")),
                    tags=(
                        parse_transcript_tags(data.get("tag"))
                        if has_tag_column
                        else None
                    ),
                )

        return self._transcripts[transcript_id]

    def transcripts_by_name(self, transcript_name):
        """
        Transcript objects with the given name, such as ``"TP53-201"``.
        """
        transcript_ids = self.transcript_ids_of_transcript_name(transcript_name)
        return [
            self.transcript_by_id(transcript_id) for transcript_id in transcript_ids
        ]

    def transcript_by_protein_id(self, protein_id):
        """
        Transcript object that encodes the given protein ID.
        """
        transcript_id = self.transcript_id_of_protein_id(protein_id)
        return self.transcript_by_id(transcript_id)

    ###################################################
    #
    #            Transcript Names
    #
    ###################################################

    def _query_transcript_names(self, property_name, value):
        results = self.db.query(
            select_column_names=["transcript_name"],
            filter_column=property_name,
            filter_value=value,
            feature="transcript",
            distinct=True,
            required=True,
        )
        return [result[0] for result in results]

    def transcript_names(self, contig=None, strand=None):
        """
        What are all the transcript names in the database
        (optionally, restrict to a given chromosome and/or strand)
        """
        return self._all_feature_values(
            column="transcript_name",
            feature="transcript",
            contig=contig,
            strand=strand,
        )

    def transcript_names_of_gene_name(self, gene_name):
        """Return distinct transcript names belonging to a gene symbol.

        Parameters
        ----------
        gene_name : str
            Gene symbol (e.g. ``"TP53"``).

        Returns
        -------
        list of str
            Distinct transcript names associated with ``gene_name``.
        """
        return self._query_transcript_names("gene_name", gene_name)

    def transcript_name_of_transcript_id(self, transcript_id):
        """Return the unique transcript name for a transcript ID.

        Parameters
        ----------
        transcript_id : str
            Transcript identifier (bare or versioned).

        Returns
        -------
        str
            Transcript name recorded in the annotation.

        Raises
        ------
        ValueError
            If zero or more than one transcript name matches.
        """
        transcript_names = self._query_transcript_names("transcript_id", transcript_id)
        if len(transcript_names) == 0:
            raise ValueError(
                "No transcript names for transcript ID = %s" % transcript_id
            )
        elif len(transcript_names) > 1:
            raise ValueError(
                "Multiple transcript names for transcript ID = %s" % (transcript_id,)
            )
        return transcript_names[0]

    ###################################################
    #
    #            Transcript IDs
    #
    ###################################################

    def _query_transcript_ids(self, property_name, value, feature="transcript"):
        results = self.db.query(
            select_column_names=["transcript_id"],
            filter_column=property_name,
            filter_value=value,
            feature=feature,
            distinct=True,
            required=True,
        )
        return [result[0] for result in results]

    def transcript_ids(self, contig=None, strand=None, biotype=None):
        """Return all transcript IDs in the database.

        Parameters
        ----------
        contig : str or int, optional
            Restrict results to a chromosome or contig.
        strand : str, optional
            Restrict results to ``"+"`` or ``"-"``.
        biotype : str, optional
            Restrict results to rows with this ``transcript_biotype``
            (e.g. ``"protein_coding"``).

        Returns
        -------
        list of str
            Distinct transcript IDs matching the filters.
        """
        return self._all_feature_values(
            column="transcript_id",
            feature="transcript",
            contig=contig,
            strand=strand,
            biotype=biotype,
        )

    def transcript_ids_of_gene_id(self, gene_id):
        """Return distinct transcript IDs belonging to a gene ID.

        Parameters
        ----------
        gene_id : str
            Gene identifier (bare or versioned).

        Returns
        -------
        list of str
            Transcript IDs associated with ``gene_id``.
        """
        return self._query_transcript_ids("gene_id", gene_id)

    def transcript_ids_of_gene_name(self, gene_name):
        """Return distinct transcript IDs belonging to a gene symbol.

        Parameters
        ----------
        gene_name : str
            Gene symbol (e.g. ``"TP53"``).

        Returns
        -------
        list of str
            Transcript IDs associated with ``gene_name``.
        """
        return self._query_transcript_ids("gene_name", gene_name)

    def transcript_ids_of_transcript_name(self, transcript_name):
        """Return distinct transcript IDs matching a transcript name.

        Parameters
        ----------
        transcript_name : str
            Transcript name (e.g. ``"TP53-201"``).

        Returns
        -------
        list of str
            Transcript IDs with name ``transcript_name``.
        """
        return self._query_transcript_ids("transcript_name", transcript_name)

    def transcript_ids_of_exon_id(self, exon_id):
        """Return distinct transcript IDs containing a given exon ID.

        Parameters
        ----------
        exon_id : str
            Exon identifier (bare or versioned).

        Returns
        -------
        list of str
            Transcript IDs whose exon rows reference ``exon_id``.
        """
        # Exon IDs appear only on exon rows
        return self._query_transcript_ids("exon_id", exon_id, feature="exon")

    def transcript_id_of_protein_id(self, protein_id):
        """
        What is the transcript ID associated with a given protein ID?
        """
        results = self._query_transcript_ids("protein_id", protein_id, feature="CDS")
        if len(results) == 0:
            raise ValueError("Protein ID not found: %s" % protein_id)
        elif len(results) > 1:
            raise ValueError(
                (
                    "Should have only one transcript ID for a given protein ID, "
                    "but found %d: %s"
                )
                % (len(results), results)
            )
        return results[0]

    ###################################################
    #
    #             Exon Info Objects
    #
    ###################################################

    def exons(self, contig=None, strand=None):
        """
        Create exon object for all exons in the database, optionally
        restrict to a particular chromosome using the `contig` argument.
        """
        # DataFrame with single column called "exon_id"
        exon_ids = self.exon_ids(contig=contig, strand=strand)
        return [self.exon_by_id(exon_id) for exon_id in exon_ids]

    def exon_by_id(self, exon_id):
        """
        Construct an Exon object for the given exon ID. A versioned ID
        must match this annotation's version.
        """
        if exon_id not in self._exons:
            field_names = [
                "exon_id",
                "seqname",
                "start",
                "end",
                "strand",
                "gene_name",
                "gene_id",
            ]
            has_exon_version = self.db.column_exists("exon", "exon_version")
            if has_exon_version:
                field_names.append("exon_version")

            row = self.db.query_one(
                select_column_names=field_names,
                filter_column="exon_id",
                filter_value=exon_id,
                feature="exon",
                distinct=True,
            )
            if not row:
                raise ValueError("Exon not found: %s" % (exon_id,))

            # The stored ID may differ in form from the one given,
            # e.g. bare where a versioned ID was requested
            data = dict(zip(field_names, row))
            exon_id = data["exon_id"]
            if exon_id not in self._exons:
                version_value = data.get("exon_version")
                self._exons[exon_id] = Exon(
                    exon_id=exon_id,
                    contig=data["seqname"],
                    start=data["start"],
                    end=data["end"],
                    strand=data["strand"],
                    gene_name=data["gene_name"],
                    gene_id=data["gene_id"],
                    exon_version=int(version_value) if version_value else None,
                )

        return self._exons[exon_id]

    ###################################################
    #
    #                Exon IDs
    #
    ###################################################

    def _query_exon_ids(self, property_name, value):
        results = self.db.query(
            select_column_names=["exon_id"],
            filter_column=property_name,
            filter_value=value,
            feature="exon",
            distinct=True,
            required=True,
        )
        return [result[0] for result in results]

    def exon_ids(self, contig=None, strand=None):
        """Return all distinct exon IDs in the database.

        Parameters
        ----------
        contig : str or int, optional
            Restrict results to a chromosome or contig.
        strand : str, optional
            Restrict results to ``"+"`` or ``"-"``.

        Returns
        -------
        list of str
            Distinct exon IDs matching the filters.
        """
        return self._all_feature_values(
            column="exon_id", feature="exon", contig=contig, strand=strand
        )

    def exon_ids_of_gene_id(self, gene_id):
        """Return distinct exon IDs belonging to a gene ID.

        Parameters
        ----------
        gene_id : str
            Gene identifier (bare or versioned).

        Returns
        -------
        list of str
            Exon IDs associated with ``gene_id``.
        """
        return self._query_exon_ids("gene_id", gene_id)

    def exon_ids_of_gene_name(self, gene_name):
        """Return distinct exon IDs belonging to a gene symbol.

        Parameters
        ----------
        gene_name : str
            Gene symbol (e.g. ``"TP53"``).

        Returns
        -------
        list of str
            Exon IDs associated with ``gene_name``.
        """
        return self._query_exon_ids("gene_name", gene_name)

    def exon_ids_of_transcript_name(self, transcript_name):
        """Return distinct exon IDs belonging to a transcript name.

        Parameters
        ----------
        transcript_name : str
            Transcript name (e.g. ``"TP53-201"``).

        Returns
        -------
        list of str
            Exon IDs associated with ``transcript_name``.
        """
        return self._query_exon_ids("transcript_name", transcript_name)

    def exon_ids_of_transcript_id(self, transcript_id):
        """Return distinct exon IDs belonging to a transcript ID.

        Parameters
        ----------
        transcript_id : str
            Transcript identifier (bare or versioned).

        Returns
        -------
        list of str
            Exon IDs associated with ``transcript_id``.
        """
        return self._query_exon_ids("transcript_id", transcript_id)

    ###################################################
    #
    #             Protein IDs
    #
    ###################################################

    def protein_ids(self, contig=None, strand=None):
        """
        What are all the protein IDs
        (optionally restrict to a given chromosome and/or strand)
        """
        protein_ids = self._all_feature_values(
            column="protein_id",
            feature="CDS",
            contig=contig,
            strand=strand,
            distinct=True,
        )
        # drop None values
        return [protein_id for protein_id in protein_ids if protein_id]

    def transcript_to_gene_map(
        self,
        transcript_ids: Optional[Iterable[str]] = None,
    ) -> dict[str, tuple[str, str]]:
        """Return ``{normalized_transcript_id: (gene_id, gene_name)}`` in one SQLite query.

        All Ensembl/GENCODE transcript and gene IDs are normalized with
        :func:`~pyensembl.normalize_ensembl_id` (stripping numeric ``.N``
        versions while preserving ``_PAR_Y``). Results are cached on the
        :class:`Genome` instance and cleared by :meth:`clear_cache`.

        Parameters
        ----------
        transcript_ids : iterable of str, optional
            When provided, restrict the returned mapping to entries matching
            these (version-stripped, ``_PAR_Y``-aware) transcript IDs.

        Returns
        -------
        dict of str to tuple of (str, str)
            Mapping from normalized transcript ID to ``(gene_id, gene_name)``.

        Raises
        ------
        ValueError
            If multiple transcript rows normalize to the same transcript ID
            with conflicting normalized ``(gene_id, gene_name)`` assignments.
        """
        full_map = getattr(self, "_transcript_to_gene_map", None)
        if full_map is None:
            full_map = {}
            if self.db.column_exists("transcript", "transcript_id") and self.db.column_exists(
                "transcript", "gene_id"
            ):
                has_gene_name = self.db.column_exists("transcript", "gene_name")
                if has_gene_name:
                    rows = self.db.run_sql_query(
                        "SELECT transcript_id, gene_id, gene_name FROM transcript"
                    )
                else:
                    rows = [
                        (tx_id, gene_id, "")
                        for tx_id, gene_id in self.db.run_sql_query(
                            "SELECT transcript_id, gene_id FROM transcript"
                        )
                    ]
                conflicts: set[str] = set()
                for tx_id, gene_id, gene_name in rows:
                    if not tx_id:
                        continue
                    norm_tx = normalize_ensembl_id(tx_id, preserve_par_y=True)
                    norm_gene = (
                        normalize_ensembl_id(gene_id, preserve_par_y=True)
                        if gene_id
                        else ""
                    )
                    entry = (norm_gene, gene_name or "")
                    existing = full_map.get(norm_tx)
                    if existing is None:
                        full_map[norm_tx] = entry
                    elif existing != entry:
                        conflicts.add(norm_tx)
                if conflicts:
                    first_norm_tx = sorted(conflicts)[0]
                    conflicting_rows = sorted(
                        {
                            (raw_tx, raw_gene or "", raw_name or "")
                            for raw_tx, raw_gene, raw_name in rows
                            if raw_tx
                            and normalize_ensembl_id(raw_tx, preserve_par_y=True)
                            == first_norm_tx
                        }
                    )
                    details = ", ".join(
                        (
                            f"{raw_tx!r} -> ({raw_gene!r}, {raw_name!r})"
                            if has_gene_name
                            else f"{raw_tx!r} -> {raw_gene!r}"
                        )
                        for raw_tx, raw_gene, raw_name in conflicting_rows
                    )
                    extra = (
                        f" (and {len(conflicts) - 1} other conflicting transcript ID(s))"
                        if len(conflicts) > 1
                        else ""
                    )
                    raise ValueError(
                        f"Conflicting gene assignments for normalized transcript ID "
                        f"{first_norm_tx!r}: {details}{extra}"
                    )
            self._transcript_to_gene_map = full_map

        if transcript_ids is None:
            return dict(full_map)
        result: dict[str, tuple[str, str]] = {}
        for raw_tid in transcript_ids:
            if not raw_tid:
                continue
            norm_tid = normalize_ensembl_id(raw_tid, preserve_par_y=True)
            entry = full_map.get(norm_tid)
            if entry is not None:
                result[norm_tid] = entry
        return result
