"""
Issue #445: a version suffix on an Ensembl ID is optional, but when given it
must match this annotation. Bare IDs match whatever version is installed.
"""

import pickle
from os.path import join
from tempfile import TemporaryDirectory

import pytest

from pyensembl import (
    Genome,
    SequenceData,
    normalize_ensembl_id,
    parse_gencode_fasta_id,
)
from pyensembl.fasta_cache import FASTA_INDEX_SUFFIX
from pyensembl.gene_name_aliases import stable_ensembl_gene_id
from pyensembl.sequence_data import lookup_sequence_with_version_fallback
from pyensembl.versioned_ids import (
    format_versioned_id,
    match_version,
    split_versioned_id,
)

from .common import eq_, grch38
from .data import custom_genome_cache_path, data_path
from .test_versioned_protein_fasta import _make_genome as _make_gencode_genome
from .test_versions import mouse_genome


def _ensembl_gtf(with_versions=True):
    """One coding transcript: gene v3, transcript v7, exon v2, protein v5."""

    def versions(**kwargs):
        if not with_versions:
            return ""
        return "".join(' %s_version "%d";' % item for item in kwargs.items())

    gene = 'gene_id "ENSGTEST00000020001";%s gene_name "VID1"; gene_biotype "protein_coding";' % versions(gene=3)
    transcript = '%s transcript_id "ENSTTEST00000020001";%s transcript_name "VID1-201"; transcript_biotype "protein_coding";' % (gene, versions(transcript=7))
    exon = '%s exon_number "1"; exon_id "ENSETEST00000020001";%s' % (transcript, versions(exon=2))
    cds = '%s protein_id "ENSPTEST00000020001";%s' % (exon, versions(protein=5))
    rows = [
        ("gene", 100, 800, ".", gene),
        ("transcript", 100, 800, ".", transcript),
        ("exon", 100, 800, ".", exon),
        ("CDS", 100, 798, "0", cds),
    ]
    return "".join(
        "1\ttest\t%s\t%d\t%d\t.\t+\t%s\t%s\n" % (feature, start, end, frame, attributes)
        for feature, start, end, frame, attributes in rows
    )


def _ensembl_genome(tmpdir, gtf_versions=True, fasta_versions=True, extra_proteins=()):
    """Ensembl 83+ records versions in the GTF and FASTA headers, 77-82 only
    in the GTF, and earlier releases nowhere. ``extra_proteins`` adds
    ``(header, sequence)`` records to the protein FASTA."""
    gtf = join(tmpdir, "e.gtf")
    with open(gtf, "w") as f:
        f.write(_ensembl_gtf(with_versions=gtf_versions))
    cdna = join(tmpdir, "e.cdna.fa")
    pep = join(tmpdir, "e.pep.fa")
    for path, header, sequence in [
        (cdna, "ENSTTEST00000020001.7", "ATGCCCAAATTT"),
        (pep, "ENSPTEST00000020001.5", "MPKF"),
    ]:
        if not fasta_versions:
            header = header.rpartition(".")[0]
        with open(path, "w") as f:
            f.write(">%s\n%s\n" % (header, sequence))
    with open(pep, "a") as f:
        for header, sequence in extra_proteins:
            f.write(">%s\n%s\n" % (header, sequence))
    genome = Genome(
        reference_name="GRCh38",
        annotation_name="_test_versioned_ids",
        gtf_path_or_url=gtf,
        transcript_fasta_paths_or_urls=[cdna],
        protein_fasta_paths_or_urls=[pep],
        cache_directory_path=tmpdir,
    )
    genome.index()
    return genome


@pytest.fixture(params=[True, False], ids=["fasta-versions", "gtf-only-versions"])
def ensembl(request):
    with TemporaryDirectory() as tmpdir:
        yield _ensembl_genome(tmpdir, fasta_versions=request.param)


def test_versioned_ids_return_the_same_objects(ensembl):
    assert ensembl.gene_by_id("ENSGTEST00000020001.3") is ensembl.gene_by_id("ENSGTEST00000020001")
    transcript = ensembl.transcript_by_id("ENSTTEST00000020001.7")
    assert transcript is ensembl.transcript_by_id("ENSTTEST00000020001")
    eq_(transcript.id, "ENSTTEST00000020001")
    eq_(transcript.versioned_id, "ENSTTEST00000020001.7")
    exon = ensembl.exon_by_id("ENSETEST00000020001.2")
    assert exon is ensembl.exon_by_id("ENSETEST00000020001")
    eq_(exon.versioned_id, "ENSETEST00000020001.2")


def test_versioned_ids_in_relationship_lookups(ensembl):
    eq_(ensembl.transcript_by_protein_id("ENSPTEST00000020001.5").id, "ENSTTEST00000020001")
    eq_(ensembl.gene_by_protein_id("ENSPTEST00000020001.5").id, "ENSGTEST00000020001")
    eq_(ensembl.transcript_id_of_protein_id("ENSPTEST00000020001.5"), "ENSTTEST00000020001")
    eq_(ensembl.gene_name_of_gene_id("ENSGTEST00000020001.3"), "VID1")
    eq_(ensembl.transcript_ids_of_gene_id("ENSGTEST00000020001.3"), ["ENSTTEST00000020001"])
    eq_(ensembl.exon_ids_of_transcript_id("ENSTTEST00000020001.7"), ["ENSETEST00000020001"])
    eq_(ensembl.transcript_ids_of_exon_id("ENSETEST00000020001.2"), ["ENSTTEST00000020001"])
    eq_(ensembl.locus_of_transcript_id("ENSTTEST00000020001.7").start, 100)


def test_versioned_ids_in_sequence_lookups(ensembl):
    eq_(ensembl.protein_sequence("ENSPTEST00000020001.5"), "MPKF")
    eq_(ensembl.protein_sequence("ENSPTEST00000020001"), "MPKF")
    eq_(ensembl.transcript_sequence("ENSTTEST00000020001.7"), "ATGCCCAAATTT")
    eq_(ensembl.transcript_sequence("ENSTTEST00000020001"), "ATGCCCAAATTT")


@pytest.mark.parametrize(
    "lookup, identifier, installed",
    [
        ("gene_by_id", "ENSGTEST00000020001.2", "ENSGTEST00000020001.3"),
        ("transcript_by_id", "ENSTTEST00000020001.8", "ENSTTEST00000020001.7"),
        ("exon_by_id", "ENSETEST00000020001.1", "ENSETEST00000020001.2"),
        ("gene_by_protein_id", "ENSPTEST00000020001.4", "ENSPTEST00000020001.5"),
        ("transcript_by_protein_id", "ENSPTEST00000020001.4", "ENSPTEST00000020001.5"),
        ("locus_of_gene_id", "ENSGTEST00000020001.4", "ENSGTEST00000020001.3"),
        ("protein_sequence", "ENSPTEST00000020001.4", "ENSPTEST00000020001.5"),
        ("transcript_sequence", "ENSTTEST00000020001.6", "ENSTTEST00000020001.7"),
    ],
)
def test_mismatched_version_names_the_installed_one(ensembl, lookup, identifier, installed):
    with pytest.raises(ValueError, match="%s is not in this annotation, which has %s" % (identifier, installed)):
        getattr(ensembl, lookup)(identifier)


def test_mismatch_is_not_cached_as_a_hit(ensembl):
    ensembl.transcript_by_id("ENSTTEST00000020001")
    with pytest.raises(ValueError, match="which has ENSTTEST00000020001.7"):
        ensembl.transcript_by_id("ENSTTEST00000020001.6")


def test_unknown_versioned_ids(ensembl):
    with pytest.raises(ValueError, match="not found"):
        ensembl.transcript_by_id("ENSTTEST00000099999.1")
    with pytest.raises(ValueError, match="not found"):
        ensembl.exon_by_id("ENSETEST00000099999.1")
    eq_(ensembl.protein_sequence("ENSPTEST00000099999.1"), None)


def test_annotation_without_versions_rejects_versioned_ids():
    with TemporaryDirectory() as tmpdir:
        genome = _ensembl_genome(tmpdir, gtf_versions=False, fasta_versions=False)
        eq_(genome.transcript_by_id("ENSTTEST00000020001").version, None)
        eq_(genome.protein_sequence("ENSPTEST00000020001"), "MPKF")
        message = "no version is recorded for ENSTTEST00000020001"
        with pytest.raises(ValueError, match=message):
            genome.transcript_by_id("ENSTTEST00000020001.7")
        with pytest.raises(ValueError, match=message):
            genome.transcript_sequence("ENSTTEST00000020001.7")
        with pytest.raises(ValueError, match="no version is recorded"):
            genome.protein_sequence("ENSPTEST00000020001.5")


def test_fasta_record_missing_from_gtf_reports_no_recorded_version():
    with TemporaryDirectory() as tmpdir:
        genome = _ensembl_genome(
            tmpdir, fasta_versions=False, extra_proteins=[("ENSPTEST00000099999", "MX")]
        )
        eq_(genome.protein_sequence("ENSPTEST00000099999"), "MX")
        with pytest.raises(ValueError, match="no version is recorded for ENSPTEST00000099999"):
            genome.protein_sequence("ENSPTEST00000099999.1")


def test_gtf_version_chooses_among_several_fasta_versions():
    """The GTF records protein version 5; the FASTA also holds versions 4 and 6."""
    with TemporaryDirectory() as tmpdir:
        genome = _ensembl_genome(
            tmpdir,
            extra_proteins=[
                ("ENSPTEST00000020001.4", "MOLDER"),
                ("ENSPTEST00000020001.6", "MNEWER"),
            ],
        )
        eq_(genome.transcript_by_id("ENSTTEST00000020001").protein_sequence, "MPKF")
        eq_(genome.protein_sequence("ENSPTEST00000020001"), "MPKF")
        eq_(genome.protein_sequence("ENSPTEST00000020001.6"), "MNEWER")
        eq_(genome.protein_sequence("ENSPTEST00000020001.4"), "MOLDER")


@pytest.mark.parametrize("suffix", [".03", ".+5", ". 5", ".0_5", ".5\n", ".5 "])
def test_malformed_version_suffix_is_not_a_version(ensembl, suffix):
    with pytest.raises(ValueError, match="not found"):
        ensembl.transcript_by_id("ENSTTEST00000020001" + suffix)


def test_stable_ensembl_gene_id():
    eq_(stable_ensembl_gene_id("ENSG00000141510.16"), "ENSG00000141510")
    eq_(stable_ensembl_gene_id("ENSG00000141510"), "ENSG00000141510")
    eq_(stable_ensembl_gene_id("AT1G01010.1"), "AT1G01010.1")


def test_gencode_ids_accept_bare_and_check_versions():
    """GENCODE GTFs embed the version in each ID."""
    with TemporaryDirectory() as tmpdir:
        genome = _make_gencode_genome(tmpdir)
        genome.index()
        transcript = genome.transcript_by_id("ENSTTEST00000000001")
        eq_(transcript.id, "ENSTTEST00000000001.5")
        assert transcript is genome.transcript_by_id("ENSTTEST00000000001.5")
        eq_(genome.gene_by_protein_id("ENSPTEST00000000001").id, "ENSGTEST00000000001.4")
        eq_(genome.exon_by_id("ENSETEST00000000001").id, "ENSETEST00000000001.2")
        with pytest.raises(ValueError, match="which has ENSTTEST00000000001.5"):
            genome.transcript_by_id("ENSTTEST00000000001.4")
        with pytest.raises(ValueError, match="which has ENSPTEST00000000001.3"):
            genome.protein_sequence("ENSPTEST00000000001.2")


def test_gencode_gtf_confirms_versions_for_bare_fasta_headers():
    with TemporaryDirectory() as tmpdir:
        genome = _make_gencode_genome(tmpdir)
        with open(join(tmpdir, "gencode_style.cdna.fa"), "w") as f:
            f.write(">ENSTTEST00000000001\nATGCCC\n")
        genome.index()
        eq_(genome.transcript_sequence("ENSTTEST00000000001.5"), "ATGCCC")
        eq_(genome.transcript_by_id("ENSTTEST00000000001").sequence, "ATGCCC")
        with pytest.raises(ValueError, match="which has ENSTTEST00000000001.5"):
            genome.transcript_sequence("ENSTTEST00000000001.4")


def test_tair_isoform_suffix_is_not_a_version():
    genome = Genome(
        reference_name="TAIR10",
        annotation_name="_test_versioned_ids_tair",
        cache_directory_path=custom_genome_cache_path("versioned-ids-tair"),
        gtf_path_or_url=data_path("arabidopsis.tair10.partial.gtf"),
        transcript_fasta_paths_or_urls=[data_path("arabidopsis.tair10.partial.cdna.fa")],
    )
    genome.index()
    transcript_id = genome.transcript_ids()[0]
    eq_(genome.transcript_by_id(transcript_id).id, transcript_id)
    stem, _, isoform = transcript_id.rpartition(".")
    other_isoform = "%s.%d" % (stem, int(isoform) + 100)
    with pytest.raises(ValueError, match="not found"):
        genome.transcript_by_id(other_isoform)
    eq_(genome.transcript_sequence(other_isoform), None)


def test_ensembl_81_checks_sequence_versions_against_the_gtf():
    """Ensembl 77-82 FASTA headers carry no versions; the GTF does."""
    mouse_genome.index()
    eq_(mouse_genome.protein_sequences.fasta_version("ENSMUSP00000099398"), None)
    sequence = mouse_genome.protein_sequence("ENSMUSP00000099398")
    eq_(mouse_genome.protein_sequence("ENSMUSP00000099398.3"), sequence)
    with pytest.raises(ValueError, match="which has ENSMUSP00000099398.3"):
        mouse_genome.protein_sequence("ENSMUSP00000099398.2")


def test_match_version_ambiguous_bare_id():
    with pytest.raises(ValueError, match="matches several versions"):
        match_version("ENSG1", {"ENSG1.1": 1, "ENSG1.2": 2})


def test_issue_445_examples_on_ensembl_93():
    eq_(grch38.protein_sequence("ENSP00000269305.4")[:10], "MEEPQSDPSV")
    for stale in ["ENSP00000269305.3", "ENSP00000269305.99"]:
        with pytest.raises(ValueError, match="which has ENSP00000269305.4"):
            grch38.protein_sequence(stale)
    eq_(grch38.transcript_by_id("ENST00000269305.8").name, "TP53-201")
    eq_(grch38.gene_by_id("ENSG00000141510.16").name, "TP53")
    eq_(grch38.transcript_by_protein_id("ENSP00000269305.4").id, "ENST00000269305")
    eq_(grch38.gene_by_protein_id("ENSP00000269305.4").id, "ENSG00000141510")


# -----------------------------
# Issue #589: GENCODE _PAR_Y versioned ID resolution
# -----------------------------


def _par_y_gencode_genome(
    tmp_path,
    *,
    include_x=True,
    include_y=True,
    bare_fasta=False,
    extra_cdna_records=(),
):
    """Build a minimal GENCODE-style GRCh38 PAR1 genome for PLCXD1 on chrX/chrY."""
    tmp_path.mkdir(parents=True, exist_ok=True)
    lines = []
    if include_x:
        x_gene = (
            'gene_id "ENSG00000182378.14"; gene_name "PLCXD1"; '
            'gene_biotype "protein_coding";'
        )
        x_tx = (
            f'{x_gene} transcript_id "ENST00000399012.6"; '
            'transcript_name "PLCXD1-201"; transcript_biotype "protein_coding";'
        )
        x_exon = f'{x_tx} exon_number "1"; exon_id "ENSE00001489355.1";'
        x_cds = f'{x_exon} protein_id "ENSP00000381965.2";'
        lines.extend(
            [
                f"chrX\tGENCODE\tgene\t192990\t200000\t.\t+\t.\t{x_gene}\n",
                f"chrX\tGENCODE\ttranscript\t192990\t200000\t.\t+\t.\t{x_tx}\n",
                f"chrX\tGENCODE\texon\t192990\t200000\t.\t+\t.\t{x_exon}\n",
                f"chrX\tGENCODE\tCDS\t192990\t199998\t.\t+\t0\t{x_cds}\n",
            ]
        )
    if include_y:
        y_gene = (
            'gene_id "ENSG00000182378.14_PAR_Y"; gene_name "PLCXD1"; '
            'gene_biotype "protein_coding";'
        )
        y_tx = (
            f'{y_gene} transcript_id "ENST00000399012.6_PAR_Y"; '
            'transcript_name "PLCXD1-201"; transcript_biotype "protein_coding";'
        )
        y_exon = f'{y_tx} exon_number "1"; exon_id "ENSE00001489355.1_PAR_Y";'
        y_cds = f'{y_exon} protein_id "ENSP00000381965.2_PAR_Y";'
        lines.extend(
            [
                f"chrY\tGENCODE\tgene\t192990\t200000\t.\t+\t.\t{y_gene}\n",
                f"chrY\tGENCODE\ttranscript\t192990\t200000\t.\t+\t.\t{y_tx}\n",
                f"chrY\tGENCODE\texon\t192990\t200000\t.\t+\t.\t{y_exon}\n",
                f"chrY\tGENCODE\tCDS\t192990\t199998\t.\t+\t0\t{y_cds}\n",
            ]
        )

    gtf_path = tmp_path / "par_y_gencode.gtf"
    gtf_path.write_text("".join(lines))

    cdna_lines = []
    pep_lines = []
    if include_x:
        tx_hdr = (
            "ENST00000399012"
            if bare_fasta
            else "ENST00000399012.6|ENSG00000182378.14|-|-|PLCXD1-201|PLCXD1|12|protein_coding|"
        )
        pep_hdr = (
            "ENSP00000381965"
            if bare_fasta
            else "ENSP00000381965.2|ENST00000399012.6|ENSG00000182378.14|-|-|PLCXD1-201|PLCXD1|4"
        )
        cdna_lines.append(f">{tx_hdr}\nATGCCCAAATTT\n")
        pep_lines.append(f">{pep_hdr}\nMPKX\n")
    if include_y:
        tx_hdr = (
            "ENST00000399012_PAR_Y"
            if bare_fasta
            else "ENST00000399012.6_PAR_Y|ENSG00000182378.14_PAR_Y|-|-|PLCXD1-201|PLCXD1|12|protein_coding|"
        )
        pep_hdr = (
            "ENSP00000381965_PAR_Y"
            if bare_fasta
            else "ENSP00000381965.2_PAR_Y|ENST00000399012.6_PAR_Y|ENSG00000182378.14_PAR_Y|-|-|PLCXD1-201|PLCXD1|4"
        )
        cdna_lines.append(f">{tx_hdr}\nATGGGTCCCTAA\n")
        pep_lines.append(f">{pep_hdr}\nMGPY\n")
    for header, seq in extra_cdna_records:
        cdna_lines.append(f">{header}\n{seq}\n")

    cdna_path = tmp_path / "par_y_gencode.cdna.fa"
    pep_path = tmp_path / "par_y_gencode.pep.fa"
    cdna_path.write_text("".join(cdna_lines))
    pep_path.write_text("".join(pep_lines))

    genome = Genome(
        reference_name="GRCh38",
        annotation_name="_test_par_y_versioned_ids",
        gtf_path_or_url=str(gtf_path),
        transcript_fasta_paths_or_urls=[str(cdna_path)],
        protein_fasta_paths_or_urls=[str(pep_path)],
        cache_directory_path=str(tmp_path / "cache"),
    )
    genome.index()
    return genome


def test_split_and_format_versioned_id_handle_par_y():
    assert split_versioned_id("ENST00000399012.6_PAR_Y") == ("ENST00000399012_PAR_Y", 6)
    assert split_versioned_id("ENSG00000182378.14_PAR_Y") == ("ENSG00000182378_PAR_Y", 14)
    assert split_versioned_id("ENST00000399012.0_PAR_Y") == ("ENST00000399012_PAR_Y", 0)
    assert split_versioned_id("ENST00000399012_PAR_Y") == ("ENST00000399012_PAR_Y", None)
    # Malformed or non-ENS forms are left untouched.
    assert split_versioned_id("ENST00000399012_PAR_Y.6") == ("ENST00000399012_PAR_Y.6", None)
    assert split_versioned_id("ENST00000399012.06_PAR_Y") == ("ENST00000399012.06_PAR_Y", None)
    assert split_versioned_id("ENST00000399012.6_PAR_Y.2") == ("ENST00000399012.6_PAR_Y.2", None)
    assert split_versioned_id("AT1G01010.1_PAR_Y") == ("AT1G01010.1_PAR_Y", None)

    assert format_versioned_id("ENST00000399012", 6) == "ENST00000399012.6"
    assert format_versioned_id("ENST00000399012_PAR_Y", 6) == "ENST00000399012.6_PAR_Y"
    assert stable_ensembl_gene_id("ENSG00000182378.14_PAR_Y") == "ENSG00000182378_PAR_Y"


def test_par_y_normalized_ids_round_trip_through_genome_and_sequence_lookups(tmp_path):
    genome = _par_y_gencode_genome(tmp_path)
    try:
        # Normalized IDs from all three PR #586 entry points must resolve cleanly.
        header = parse_gencode_fasta_id(
            ">ENST00000399012.6_PAR_Y|ENSG00000182378.14_PAR_Y|-|-|PLCXD1-201|PLCXD1|12|protein_coding|"
        )
        assert header is not None
        norm_tx = header.transcript_id
        norm_gene = header.gene_id
        assert norm_tx == normalize_ensembl_id("ENST00000399012.6_PAR_Y") == "ENST00000399012_PAR_Y"
        assert norm_gene == normalize_ensembl_id("ENSG00000182378.14_PAR_Y") == "ENSG00000182378_PAR_Y"
        assert genome.transcript_to_gene_map([norm_tx]) == {norm_tx: (norm_gene, "PLCXD1")}

        # Gene / transcript / exon / protein lookups on chrY PAR_Y.
        gene_y = genome.gene_by_id(norm_gene)
        assert gene_y is genome.gene_by_id("ENSG00000182378.14_PAR_Y")
        assert gene_y.id == "ENSG00000182378.14_PAR_Y"
        assert gene_y.contig == "chrY"

        tx_y = genome.transcript_by_id(norm_tx)
        assert tx_y is genome.transcript_by_id("ENST00000399012.6_PAR_Y")
        assert tx_y.id == "ENST00000399012.6_PAR_Y"
        assert tx_y.contig == "chrY"
        assert tx_y.sequence == "ATGGGTCCCTAA"
        assert tx_y.protein_sequence == "MGPY"
        assert tx_y.fasta_version == 6
        assert tx_y.protein.fasta_version == 2

        exon_y = genome.exon_by_id("ENSE00001489355_PAR_Y")
        assert exon_y is genome.exon_by_id("ENSE00001489355.1_PAR_Y")
        assert exon_y.contig == "chrY"

        # Relationship queries with normalized PAR_Y IDs.
        assert genome.transcript_by_protein_id("ENSP00000381965_PAR_Y") is tx_y
        assert genome.gene_by_protein_id("ENSP00000381965_PAR_Y") is gene_y
        assert genome.transcript_ids_of_gene_id(norm_gene) == ["ENST00000399012.6_PAR_Y"]
        assert genome.exon_ids_of_transcript_id(norm_tx) == ["ENSE00001489355.1_PAR_Y"]
        assert genome.gene_name_of_gene_id(norm_gene) == "PLCXD1"
        assert genome.locus_of_transcript_id(norm_tx).contig == "chrY"

        # Sequence queries & SequenceData version introspection.
        assert genome.transcript_sequence(norm_tx) == "ATGGGTCCCTAA"
        assert genome.transcript_sequence("ENST00000399012.6_PAR_Y") == "ATGGGTCCCTAA"
        assert genome.protein_sequence("ENSP00000381965_PAR_Y") == "MGPY"
        assert genome.protein_sequence("ENSP00000381965.2_PAR_Y") == "MGPY"
        assert genome.transcript_sequences.stored_id(norm_tx) == "ENST00000399012.6_PAR_Y"
        assert genome.transcript_sequences.fasta_version(norm_tx) == 6
        assert genome.transcript_sequences.fasta_version("ENST00000399012.6_PAR_Y") == 6
        assert genome.transcript_sequences.recorded_versions(norm_tx) == [6]

        # chrX counterpart remains strictly distinct.
        gene_x = genome.gene_by_id("ENSG00000182378")
        tx_x = genome.transcript_by_id("ENST00000399012")
        assert gene_x.contig == "chrX" and gene_x.id == "ENSG00000182378.14"
        assert tx_x.contig == "chrX" and tx_x.id == "ENST00000399012.6"
        assert genome.transcript_sequence("ENST00000399012") == "ATGCCCAAATTT"
        assert genome.protein_sequence("ENSP00000381965") == "MPKX"

        # Custom alias matching resolves PAR_Y without colliding with chrX.
        assert genome.gene_ids_of_gene_name(
            "PLCXD1_Y_ALIAS", aliases={"PLCXD1_Y_ALIAS": [norm_gene]}
        ) == ["ENSG00000182378.14_PAR_Y"]

        # Mismatched PAR_Y versions report the properly formatted .N_PAR_Y ID.
        with pytest.raises(ValueError, match="which has ENST00000399012.6_PAR_Y"):
            genome.transcript_by_id("ENST00000399012.5_PAR_Y")
        with pytest.raises(ValueError, match="which has ENSP00000381965.2_PAR_Y"):
            genome.protein_sequence("ENSP00000381965.9_PAR_Y")

        # Malformed _PAR_Y.N suffix is rejected rather than resolved.
        with pytest.raises(ValueError, match="not found"):
            genome.transcript_by_id("ENST00000399012_PAR_Y.6")
    finally:
        genome.close()


def test_par_y_and_chrx_loci_do_not_cross_match_when_only_one_is_installed(tmp_path):
    only_y = _par_y_gencode_genome(tmp_path / "only_y", include_x=False, include_y=True)
    only_x = _par_y_gencode_genome(tmp_path / "only_x", include_x=True, include_y=False)
    try:
        with pytest.raises(ValueError, match="not found"):
            only_y.transcript_by_id("ENST00000399012")
        assert only_y.transcript_sequence("ENST00000399012") is None
        assert only_y.transcript_by_id("ENST00000399012_PAR_Y").id == "ENST00000399012.6_PAR_Y"

        with pytest.raises(ValueError, match="not found"):
            only_x.transcript_by_id("ENST00000399012_PAR_Y")
        assert only_x.transcript_sequence("ENST00000399012_PAR_Y") is None
        assert only_x.transcript_by_id("ENST00000399012").id == "ENST00000399012.6"
    finally:
        only_y.close()
        only_x.close()


def test_par_y_bare_and_multi_version_fasta_use_gtf_version(tmp_path):
    bare_genome = _par_y_gencode_genome(tmp_path / "bare", bare_fasta=True)
    multi_genome = _par_y_gencode_genome(
        tmp_path / "multi",
        extra_cdna_records=[
            ("ENST00000399012.5_PAR_Y", "ATGAAAAAAAAA"),
            ("ENST00000399012.7_PAR_Y", "ATGTTTTTTTTT"),
        ],
    )
    try:
        # Bare PAR_Y FASTA confirmed against versioned GTF.
        assert bare_genome.transcript_sequence("ENST00000399012.6_PAR_Y") == "ATGGGTCCCTAA"
        assert bare_genome.transcript_by_id("ENST00000399012_PAR_Y").sequence == "ATGGGTCCCTAA"
        with pytest.raises(ValueError, match="which has ENST00000399012.6_PAR_Y"):
            bare_genome.transcript_sequence("ENST00000399012.5_PAR_Y")

        # Multi-version PAR_Y FASTA disambiguated by GTF version 6.
        assert multi_genome.transcript_sequence("ENST00000399012_PAR_Y") == "ATGGGTCCCTAA"
        assert multi_genome.transcript_sequence("ENST00000399012.5_PAR_Y") == "ATGAAAAAAAAA"
        assert multi_genome.transcript_sequence("ENST00000399012.7_PAR_Y") == "ATGTTTTTTTTT"
    finally:
        bare_genome.close()
        multi_genome.close()


def test_par_y_bare_gtf_with_separate_version_columns(tmp_path):
    gene = (
        'gene_id "ENSG00000182378_PAR_Y"; gene_version "14"; '
        'gene_name "PLCXD1"; gene_biotype "protein_coding";'
    )
    tx = (
        f'{gene} transcript_id "ENST00000399012_PAR_Y"; transcript_version "6"; '
        'transcript_name "PLCXD1-201"; transcript_biotype "protein_coding";'
    )
    exon = f'{tx} exon_number "1"; exon_id "ENSE00001489355_PAR_Y"; exon_version "1";'
    cds = f'{exon} protein_id "ENSP00000381965_PAR_Y"; protein_version "2";'
    gtf = tmp_path / "par_y_ensembl_style.gtf"
    gtf.write_text(
        f"chrY\tGENCODE\tgene\t192990\t200000\t.\t+\t.\t{gene}\n"
        f"chrY\tGENCODE\ttranscript\t192990\t200000\t.\t+\t.\t{tx}\n"
        f"chrY\tGENCODE\texon\t192990\t200000\t.\t+\t.\t{exon}\n"
        f"chrY\tGENCODE\tCDS\t192990\t199998\t.\t+\t0\t{cds}\n"
    )
    cdna = tmp_path / "par_y.cdna.fa"
    cdna.write_text(">ENST00000399012.6_PAR_Y\nATGGGTCCCTAA\n")
    pep = tmp_path / "par_y.pep.fa"
    pep.write_text(">ENSP00000381965.2_PAR_Y\nMGPY\n")

    genome = Genome(
        reference_name="GRCh38",
        annotation_name="_test_par_y_bare_gtf",
        gtf_path_or_url=str(gtf),
        transcript_fasta_paths_or_urls=[str(cdna)],
        protein_fasta_paths_or_urls=[str(pep)],
        cache_directory_path=str(tmp_path / "cache"),
    )
    genome.index()
    try:
        gene_obj = genome.gene_by_id("ENSG00000182378.14_PAR_Y")
        assert gene_obj is genome.gene_by_id("ENSG00000182378_PAR_Y")
        assert gene_obj.versioned_id == "ENSG00000182378.14_PAR_Y"

        tx_obj = genome.transcript_by_id("ENST00000399012.6_PAR_Y")
        assert tx_obj is genome.transcript_by_id("ENST00000399012_PAR_Y")
        assert tx_obj.versioned_id == "ENST00000399012.6_PAR_Y"
        assert tx_obj.sequence == "ATGGGTCCCTAA"
        assert tx_obj.protein.versioned_id == "ENSP00000381965.2_PAR_Y"
        assert tx_obj.protein_sequence == "MGPY"

        exon_obj = genome.exon_by_id("ENSE00001489355.1_PAR_Y")
        assert exon_obj.versioned_id == "ENSE00001489355.1_PAR_Y"

        assert (
            lookup_sequence_with_version_fallback(
                genome.transcript_sequences, "ENST00000399012_PAR_Y", version=6
            )
            == "ATGGGTCCCTAA"
        )
    finally:
        genome.close()


def test_legacy_pickle_stripping_par_y_version_is_rebuilt(tmp_path):
    fasta = tmp_path / "par_y.cdna.fa"
    fasta.write_text(">ENST00000399012.6_PAR_Y\nATGGGTCCCTAA\n")
    (tmp_path / "par_y.cdna.fa.pickle").write_bytes(
        pickle.dumps({"ENST00000399012_PAR_Y": "ATGGGTCCCTAA"})
    )
    sd = SequenceData([str(fasta)], cache_directory_path=str(tmp_path))
    sd.index()
    assert sd.fasta_dictionary == {"ENST00000399012.6_PAR_Y": "ATGGGTCCCTAA"}
    assert sd.fasta_version("ENST00000399012_PAR_Y") == 6
    assert sd.fasta_dictionary_index_paths[0].endswith(FASTA_INDEX_SUFFIX)
