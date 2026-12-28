"""Tests for canonical Ensembl/GENCODE ID helpers (#585), legacy pipe cache rebuilds (#582),
and cross-file duplicate conflict rejection (#583)."""

import pickle

import pytest

import pyensembl
from pyensembl import (
    GencodeTranscriptHeader,
    Genome,
    SequenceData,
    cached_release,
    normalize_ensembl_id,
    parse_gencode_fasta_id,
)
from pyensembl.fasta import parse_fasta_dictionary
from pyensembl.fasta_cache import FASTA_INDEX_SUFFIX


def test_normalize_ensembl_id_preserves_par_y_and_leaves_non_ensembl_intact():
    assert normalize_ensembl_id("ENSG00000141510.17") == "ENSG00000141510"
    assert normalize_ensembl_id("ENSG00000123456.1_PAR_Y") == "ENSG00000123456_PAR_Y"
    assert normalize_ensembl_id("ENST00000123457.1_PAR_Y") == "ENST00000123457_PAR_Y"
    assert normalize_ensembl_id("ENSG00000123456_PAR_Y") == "ENSG00000123456_PAR_Y"
    assert (
        normalize_ensembl_id("ENSG00000123456.1_PAR_Y", preserve_par_y=False)
        == "ENSG00000123456"
    )
    assert (
        normalize_ensembl_id("ENSG00000123456_PAR_Y", preserve_par_y=False)
        == "ENSG00000123456"
    )
    assert normalize_ensembl_id("ENSMUST00000059552.12") == "ENSMUST00000059552"
    assert normalize_ensembl_id("ENSCAFG00000000001.3") == "ENSCAFG00000000001"
    # Non-Ensembl IDs remain untouched.
    assert normalize_ensembl_id("AT1G01010.1") == "AT1G01010.1"
    assert normalize_ensembl_id("NM_000546.6") == "NM_000546.6"
    assert normalize_ensembl_id("TP53") == "TP53"


def test_parse_gencode_fasta_id_parses_standard_and_par_y_headers():
    parsed = parse_gencode_fasta_id(
        "ENST00000269305.9|ENSG00000141510.17|OTTHUMG00000162125.4|"
        "OTTHUMT00000367397.1|TP53-201|TP53|2579|protein_coding|"
    )
    assert parsed == GencodeTranscriptHeader(
        transcript_id="ENST00000269305",
        gene_id="ENSG00000141510",
        gene_name="TP53",
        transcript_name="TP53-201",
        biotype="protein_coding",
    )

    par_y = parse_gencode_fasta_id(
        ">ENST00000123457.1_PAR_Y|ENSG00000123456.1_PAR_Y|-|-|PLCXD1-201|PLCXD1|1800|protein_coding|"
    )
    assert par_y == GencodeTranscriptHeader(
        transcript_id="ENST00000123457_PAR_Y",
        gene_id="ENSG00000123456_PAR_Y",
        gene_name="PLCXD1",
        transcript_name="PLCXD1-201",
        biotype="protein_coding",
    )

    # Non-GENCODE headers return None.
    assert parse_gencode_fasta_id("ENST00000269305.9") is None
    assert parse_gencode_fasta_id("sp|P04637|P53_HUMAN") is None
    assert parse_gencode_fasta_id("NM_000546.6|TP53") is None
    assert parse_gencode_fasta_id("ENSP00000269305.4|ENST00000269305.9") is None


def test_public_exports_in_pyensembl_namespace():
    assert pyensembl.normalize_ensembl_id is normalize_ensembl_id
    assert pyensembl.parse_gencode_fasta_id is parse_gencode_fasta_id
    assert pyensembl.GencodeTranscriptHeader is GencodeTranscriptHeader


def test_genome_transcript_to_gene_map_bulk_and_par_y(tmp_path):
    gtf = tmp_path / "par_y.gtf"
    gtf.write_text(
        'chrY\tGENCODE\tgene\t100\t200\t.\t+\t.\tgene_id "ENSG00000123456.1_PAR_Y"; gene_name "PLCXD1";\n'
        'chrY\tGENCODE\ttranscript\t100\t200\t.\t+\t.\tgene_id "ENSG00000123456.1_PAR_Y"; transcript_id "ENST00000123457.1_PAR_Y"; gene_name "PLCXD1";\n'
        'chrX\tGENCODE\tgene\t100\t200\t.\t+\t.\tgene_id "ENSG00000123456.1"; gene_name "PLCXD1";\n'
        'chrX\tGENCODE\ttranscript\t100\t200\t.\t+\t.\tgene_id "ENSG00000123456.1"; transcript_id "ENST00000123457.1"; gene_name "PLCXD1";\n'
    )
    genome = Genome(
        reference_name="GRCh38",
        annotation_name="test_par_y",
        gtf_path_or_url=str(gtf),
        cache_directory_path=str(tmp_path / "cache"),
    )
    genome.index()
    try:
        full = genome.transcript_to_gene_map()
        assert full == {
            "ENST00000123457_PAR_Y": ("ENSG00000123456_PAR_Y", "PLCXD1"),
            "ENST00000123457": ("ENSG00000123456", "PLCXD1"),
        }
        subset = genome.transcript_to_gene_map(
            ["ENST00000123457.1_PAR_Y", "ENST00000999999.1"]
        )
        assert subset == {
            "ENST00000123457_PAR_Y": ("ENSG00000123456_PAR_Y", "PLCXD1"),
        }
        # Mutating returned dict does not mutate cached map.
        full["FAKE"] = ("G", "S")
        assert "FAKE" not in genome.transcript_to_gene_map()
    finally:
        genome.close()


def test_ensembl_release_transcript_to_gene_map():
    ensembl77 = cached_release(77)
    tp53_tx = ensembl77.transcripts_by_name("TP53-001")[0]
    subset = ensembl77.transcript_to_gene_map([f"{tp53_tx.id}.99"])
    assert subset == {tp53_tx.id: (tp53_tx.gene_id, "TP53")}


@pytest.mark.parametrize(
    "fasta_text,old_dict",
    [
        (
            ">plain\nAA\n>db|a|X\nCC\n>db|b|Y\nGG\n",
            {"plain": "AA", "db": "GG"},
        ),
        (
            ">db|a|X\nCC\n>plain\nAA\n>db|b|Y\nGG\n",
            {"plain": "AA", "db": "GG"},
        ),
    ],
)
def test_legacy_pickle_with_later_pipe_headers_is_rebuilt(tmp_path, fasta_text, old_dict):
    path = tmp_path / "mixed.fa"
    path.write_text(fasta_text)
    (tmp_path / "mixed.fa.pickle").write_bytes(pickle.dumps(old_dict))

    data = SequenceData([str(path)], cache_directory_path=str(tmp_path))
    data.index()
    assert data.fasta_dictionary == parse_fasta_dictionary(str(path))
    assert data.fasta_dictionary_index_paths[0].endswith(FASTA_INDEX_SUFFIX)


def test_current_json_index_does_not_rescan_source_fasta(tmp_path, monkeypatch):
    path = tmp_path / "fast.fa"
    path.write_text(">plain\nAA\n>db|a|X\nCC\n")
    sd1 = SequenceData([str(path)], cache_directory_path=str(tmp_path))
    sd1.index()
    assert sd1.fasta_dictionary_index_paths[0].endswith(FASTA_INDEX_SUFFIX)

    monkeypatch.setattr(
        "pyensembl.sequence_data.cached_dictionary_lost_versions",
        lambda *args, **kwargs: pytest.fail("current JSON index should not scan FASTA"),
    )
    sd2 = SequenceData([str(path)], cache_directory_path=str(tmp_path))
    assert sd2.get("db|a|X") == "CC"


def test_cross_file_conflicting_duplicate_ids_raise_in_both_orders_cold_and_cached(tmp_path):
    a = tmp_path / "a.fa"
    b = tmp_path / "b.fa"
    a.write_text(">x\nAA\n")
    b.write_text(">x\nCC\n")

    u, v = SequenceData([str(a), str(b)], cache_directory_path=str(tmp_path / "c1")), SequenceData(
        [str(b), str(a)], cache_directory_path=str(tmp_path / "c2")
    )
    assert u == v and hash(u) == hash(v)

    # Cold reads raise in both orders with ID and both source paths.
    for sd in (u, v):
        with pytest.raises(ValueError, match=r"Conflicting sequences.*'x'") as exc_info:
            sd.get("x")
        msg = str(exc_info.value)
        assert str(a) in msg and str(b) in msg
        assert sd._fasta_dictionary is None

    # Pre-populate per-file caches, then verify cached reads also raise in both orders.
    cache_dir = tmp_path / "shared_cache"
    SequenceData([str(a)], cache_directory_path=str(cache_dir)).index()
    SequenceData([str(b)], cache_directory_path=str(cache_dir)).index()
    for order in ([str(a), str(b)], [str(b), str(a)]):
        sd = SequenceData(order, cache_directory_path=str(cache_dir))
        with pytest.raises(ValueError, match=r"Conflicting sequences.*'x'") as exc_info:
            sd.get("x")
        msg = str(exc_info.value)
        assert str(a) in msg and str(b) in msg


def test_cross_file_identical_duplicate_ids_remain_order_independent(tmp_path):
    a = tmp_path / "a.fa"
    b = tmp_path / "b.fa"
    a.write_text(">x\nAA\n>only_a\nTT\n")
    b.write_text(">x\nAA\n>only_b\nGG\n")

    u = SequenceData([str(a), str(b)], cache_directory_path=str(tmp_path / "c1"))
    v = SequenceData([str(b), str(a)], cache_directory_path=str(tmp_path / "c2"))
    assert u == v and hash(u) == hash(v)
    assert u.fasta_dictionary == v.fasta_dictionary == {"x": "AA", "only_a": "TT", "only_b": "GG"}


@pytest.mark.parametrize("with_gene_name", [True, False])
def test_transcript_to_gene_map_rejects_conflicting_versions_in_both_orders(
    tmp_path, with_gene_name
):
    """#602: Conflicting normalized transcript-to-gene mappings raise deterministically before caching."""
    messages = []
    for order in ((1, 2), (2, 1)):
        run_dir = tmp_path / f"conflict_{with_gene_name}_{order[0]}_{order[1]}"
        run_dir.mkdir()
        gtf = run_dir / "data.gtf"
        lines = []
        for i in order:
            attrs = (
                f'gene_id "ENSG0000000000{i}.{i}"; '
                f'transcript_id "ENST00000000001.{i}";'
            )
            if with_gene_name:
                attrs += f' gene_name "GENE{i}";'
            lines.append(f"1\ttest\ttranscript\t{i * 100}\t{i * 100 + 9}\t.\t+\t.\t{attrs}\n")
        gtf.write_text("".join(lines))

        genome = Genome(
            reference_name="reference",
            annotation_name=f"custom_{with_gene_name}_{order[0]}_{order[1]}",
            gtf_path_or_url=str(gtf),
            cache_directory_path=str(run_dir / "cache"),
        )
        genome.index()
        try:
            assert genome.db.column_exists("transcript", "gene_name") is with_gene_name
            with pytest.raises(ValueError, match="ENST00000000001") as exc_info:
                genome.transcript_to_gene_map()
            msg = str(exc_info.value)
            assert "ENST00000000001.1" in msg
            assert "ENST00000000001.2" in msg
            assert "ENSG00000000001.1" in msg
            assert "ENSG00000000002.2" in msg
            if with_gene_name:
                assert "GENE1" in msg and "GENE2" in msg
            # Nothing partial may be cached after a failed build.
            assert genome._transcript_to_gene_map is None
            with pytest.raises(ValueError, match="ENST00000000001"):
                genome.transcript_to_gene_map(["ENST00000000001.1"])
            assert genome._transcript_to_gene_map is None
            messages.append(msg)
        finally:
            genome.close()

    assert messages[0] == messages[1]


def test_transcript_to_gene_map_rejects_conflicting_gene_names_for_same_gene(tmp_path):
    """#602: Same normalized gene_id with conflicting gene_name raises in both row orders."""
    messages = []
    for order in ((1, 2), (2, 1)):
        run_dir = tmp_path / f"name_conflict_{order[0]}_{order[1]}"
        run_dir.mkdir()
        gtf = run_dir / "data.gtf"
        gtf.write_text(
            "".join(
                f'1\ttest\ttranscript\t{i * 100}\t{i * 100 + 9}\t.\t+\t.\t'
                f'gene_id "ENSG00000000001.{i}"; transcript_id "ENST00000000001.{i}"; '
                f'gene_name "GENE{i}";\n'
                for i in order
            )
        )
        genome = Genome(
            reference_name="reference",
            annotation_name=f"name_conflict_{order[0]}_{order[1]}",
            gtf_path_or_url=str(gtf),
            cache_directory_path=str(run_dir / "cache"),
        )
        genome.index()
        try:
            with pytest.raises(ValueError, match="ENST00000000001") as exc_info:
                genome.transcript_to_gene_map()
            msg = str(exc_info.value)
            assert "GENE1" in msg and "GENE2" in msg
            assert genome._transcript_to_gene_map is None
            messages.append(msg)
        finally:
            genome.close()
    assert messages[0] == messages[1]


@pytest.mark.parametrize("with_gene_name", [True, False])
def test_transcript_to_gene_map_allows_agreeing_duplicate_versions(tmp_path, with_gene_name):
    """#602: Multiple rows normalizing to the same transcript and gene assignment succeed in both orders."""
    results = []
    for order in ((1, 2), (2, 1)):
        run_dir = tmp_path / f"agree_{with_gene_name}_{order[0]}_{order[1]}"
        run_dir.mkdir()
        gtf = run_dir / "data.gtf"
        lines = []
        for i in order:
            attrs = (
                f'gene_id "ENSG00000000001.{i}"; '
                f'transcript_id "ENST00000000001.{i}";'
            )
            if with_gene_name:
                attrs += ' gene_name "GENE1";'
            lines.append(f"1\ttest\ttranscript\t{i * 100}\t{i * 100 + 9}\t.\t+\t.\t{attrs}\n")
        gtf.write_text("".join(lines))

        genome = Genome(
            reference_name="reference",
            annotation_name=f"agree_{with_gene_name}_{order[0]}_{order[1]}",
            gtf_path_or_url=str(gtf),
            cache_directory_path=str(run_dir / "cache"),
        )
        genome.index()
        try:
            assert genome.db.column_exists("transcript", "gene_name") is with_gene_name
            expected_name = "GENE1" if with_gene_name else ""
            mapping = genome.transcript_to_gene_map()
            assert mapping == {"ENST00000000001": ("ENSG00000000001", expected_name)}
            assert genome.transcript_to_gene_map(["ENST00000000001.1"]) == mapping
            results.append(mapping)
        finally:
            genome.close()

    assert results[0] == results[1]
