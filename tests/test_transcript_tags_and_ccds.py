"""Tests for Transcript.ccds_id, Transcript.tags, and canonical boolean flags (#591)."""

import gzip
from pathlib import Path
import sqlite3

import datacache
import pytest

from pyensembl import Database, Genome, Transcript, cached_release
from pyensembl.transcript_tags import (
    AnnotationTranscriptTags,
    parse_ccds_id,
    parse_transcript_tags,
)


def _write_gtf(path: Path, text: str) -> Path:
    if path.suffix == ".gz":
        with gzip.open(path, "wt", encoding="utf-8") as handle:
            handle.write(text)
    else:
        path.write_text(text, encoding="utf-8")
    return path


SAMPLE_CANONICAL_GTF = """\
1\tensembl_havana\tgene\t100\t1000\t.\t+\t.\tgene_id "ENSG1"; gene_name "ADAR"; gene_biotype "protein_coding";
1\tensembl_havana\ttranscript\t100\t1000\t.\t+\t.\tgene_id "ENSG1"; transcript_id "ENST1"; transcript_name "ADAR-202"; transcript_biotype "protein_coding"; ccds_id "CCDS1124"; tag "CCDS"; tag "gencode_basic"; tag "MANE_Select"; tag "Ensembl_canonical"; transcript_support_level "1";
1\tensembl_havana\texon\t100\t500\t.\t+\t.\tgene_id "ENSG1"; transcript_id "ENST1"; exon_number "1"; exon_id "ENSE1";
1\tensembl_havana\ttranscript\t100\t900\t.\t+\t.\tgene_id "ENSG1"; transcript_id "ENST2"; transcript_name "ADAR-201"; transcript_biotype "protein_coding"; ccds_id "CCDS1125"; tag "CCDS"; tag "MANE_Plus_Clinical"; transcript_support_level "1";
1\tensembl_havana\texon\t100\t500\t.\t+\t.\tgene_id "ENSG1"; transcript_id "ENST2"; exon_number "1"; exon_id "ENSE1";
1\thavana\ttranscript\t100\t800\t.\t+\t.\tgene_id "ENSG1"; transcript_id "ENST3"; transcript_name "ADAR-207"; transcript_biotype "protein_coding"; transcript_support_level "3";
1\thavana\texon\t100\t500\t.\t+\t.\tgene_id "ENSG1"; transcript_id "ENST3"; exon_number "1"; exon_id "ENSE1";
"""


def test_parse_ccds_id_values():
    assert parse_ccds_id("CCDS41236") == "CCDS41236"
    assert parse_ccds_id(" CCDS41236.1 ") == "CCDS41236.1"
    assert parse_ccds_id(None) is None
    assert parse_ccds_id("") is None
    assert parse_ccds_id("   ") is None
    assert parse_ccds_id("NA") is None
    assert parse_ccds_id("na") is None
    assert parse_ccds_id(float("nan")) is None


def test_parse_transcript_tags_values():
    assert parse_transcript_tags(None) == frozenset()
    assert parse_transcript_tags("") == frozenset()
    assert parse_transcript_tags("   ") == frozenset()
    assert parse_transcript_tags(float("nan")) == frozenset()
    assert parse_transcript_tags(
        "CCDS,gencode_basic,MANE_Select,Ensembl_canonical"
    ) == frozenset({"CCDS", "gencode_basic", "MANE_Select", "Ensembl_canonical"})
    assert parse_transcript_tags(
        ["MANE_Select", " CCDS , gencode_primary ", "", None]
    ) == frozenset({"MANE_Select", "CCDS", "gencode_primary"})


def test_indexed_gtf_exposes_ccds_id_tags_and_canonical_flags(tmp_path, monkeypatch):
    gtf_path = _write_gtf(tmp_path / "canonical.gtf", SAMPLE_CANONICAL_GTF)
    with Genome(
        reference_name="GRCh38",
        annotation_name="test",
        gtf_path_or_url=str(gtf_path),
        cache_directory_path=str(tmp_path),
    ) as genome:
        genome.index()
        assert genome.db.column_exists("transcript", "tag")
        assert genome.db.column_exists("transcript", "ccds_id")

        # SQLite already holds the tag column, so GTF fallback must never run.
        monkeypatch.setattr(
            AnnotationTranscriptTags,
            "read_gtf",
            lambda self: pytest.fail("should read tags from SQLite, not GTF"),
        )

        mane = genome.transcript_by_id("ENST1")
        assert mane.ccds_id == "CCDS1124"
        assert mane.tags == frozenset(
            {"CCDS", "gencode_basic", "MANE_Select", "Ensembl_canonical"}
        )
        assert mane.is_mane_select is True
        assert mane.is_mane_plus_clinical is False
        assert mane.is_ensembl_canonical is True

        plus = genome.transcript_by_id("ENST2")
        assert plus.ccds_id == "CCDS1125"
        assert plus.tags == frozenset({"CCDS", "MANE_Plus_Clinical"})
        assert plus.is_mane_select is False
        assert plus.is_mane_plus_clinical is True
        assert plus.is_ensembl_canonical is False

        plain = genome.transcript_by_id("ENST3")
        assert plain.ccds_id is None
        assert plain.tags == frozenset()
        assert plain.is_mane_select is False
        assert plain.is_mane_plus_clinical is False
        assert plain.is_ensembl_canonical is False

        # Genome.transcript_tags also reads directly from SQLite.
        assert genome.transcript_tags("ENST1") == mane.tags
        assert genome.transcript_tags("ENST3") == frozenset()

        # Serialization preserves ccds_id and tags.
        restored = Transcript.from_dict(mane.to_dict())
        assert restored.ccds_id == "CCDS1124"
        assert restored.tags == mane.tags
        assert restored.is_mane_select is True


def test_indexed_gtf_without_tag_or_ccds_columns(tmp_path, monkeypatch):
    gtf_path = _write_gtf(
        tmp_path / "minimal.gtf",
        '1\ttest\tgene\t1\t100\t.\t+\t.\tgene_id "G1";\n'
        '1\ttest\ttranscript\t1\t100\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n'
        '1\ttest\texon\t1\t100\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; exon_number "1";\n',
    )
    with Genome(
        reference_name="GRCh38",
        annotation_name="test",
        gtf_path_or_url=str(gtf_path),
        cache_directory_path=str(tmp_path),
    ) as genome:
        genome.index()
        assert genome.db.column_exists("transcript", "tag")
        monkeypatch.setattr(
            AnnotationTranscriptTags,
            "read_gtf",
            lambda self: pytest.fail("empty tag column in SQLite must not scan GTF"),
        )
        tx = genome.transcript_by_id("T1")
        assert tx.ccds_id is None
        assert tx.tags == frozenset()
        assert tx.is_mane_select is False
        assert tx.is_mane_plus_clinical is False
        assert tx.is_ensembl_canonical is False


def test_real_ensembl116_fixture_tags(tmp_path):
    fixture = Path(__file__).parent / "data/release_comparisons/human-116.gtf"
    with Genome(
        reference_name="GRCh38",
        annotation_name="ensembl116_fixture",
        gtf_path_or_url=str(fixture),
        cache_directory_path=str(tmp_path),
    ) as genome:
        genome.index()
        canonical = genome.transcript_by_id("ENST00000634256")
        noncanonical = genome.transcript_by_id("ENST00000635556")
        assert canonical.tags == frozenset({"gencode_primary", "Ensembl_canonical"})
        assert canonical.is_ensembl_canonical is True
        assert canonical.is_mane_select is False
        assert noncanonical.tags == frozenset()
        assert noncanonical.is_ensembl_canonical is False


def test_legacy_schema3_db_without_tag_column_stays_readonly_and_streams_gtf(
    tmp_path, monkeypatch
):
    import gtfparse

    gtf_path = _write_gtf(tmp_path / "legacy.gtf.gz", SAMPLE_CANONICAL_GTF)
    with Genome(
        reference_name="GRCh38",
        annotation_name="legacy",
        gtf_path_or_url=str(gtf_path),
        cache_directory_path=str(tmp_path),
    ) as builder:
        builder.index()
        db_path = Path(builder.db.local_db_path)

    # Remove the `tag` column to simulate a pre-2.47 schema-3 database on disk.
    conn = sqlite3.connect(db_path)
    try:
        cols = [
            row[1]
            for row in conn.execute('PRAGMA table_info("transcript")').fetchall()
            if row[1] != "tag"
        ]
        quoted = ", ".join(f'"{c}"' for c in cols)
        conn.execute(f'CREATE TABLE transcript_old AS SELECT {quoted} FROM transcript')
        conn.execute("DROP TABLE transcript")
        conn.execute("ALTER TABLE transcript_old RENAME TO transcript")
        conn.commit()
    finally:
        conn.close()

    before_bytes = db_path.read_bytes()
    monkeypatch.setattr(
        datacache, "fetch_file", lambda *a, **k: pytest.fail("network")
    )
    monkeypatch.setattr(
        Database, "create", lambda *a, **k: pytest.fail("must not reindex")
    )
    monkeypatch.setattr(
        gtfparse,
        "read_gtf",
        lambda *a, **k: pytest.fail("fallback must stream GTF, not call read_gtf"),
    )

    with Genome(
        reference_name="GRCh38",
        annotation_name="legacy",
        gtf_path_or_url=str(gtf_path),
        cache_directory_path=str(tmp_path),
    ) as genome:
        assert not genome.db.column_exists("transcript", "tag")
        mane = genome.transcript_by_id("ENST1")
        assert mane.ccds_id == "CCDS1124"
        assert mane.tags == frozenset(
            {"CCDS", "gencode_basic", "MANE_Select", "Ensembl_canonical"}
        )
        assert mane.is_mane_select is True
        assert mane.is_ensembl_canonical is True
        assert genome.transcript_by_id("ENST2").is_mane_plus_clinical is True
        assert genome.transcript_by_id("ENST3").tags == frozenset()

    assert db_path.read_bytes() == before_bytes


def test_metadata_only_and_missing_gtf_return_empty_tags_without_network(
    tmp_path, monkeypatch
):
    monkeypatch.setattr(
        datacache, "fetch_file", lambda *a, **k: pytest.fail("network")
    )
    no_gtf = Genome("GRCh38", "metadata-only")
    tx = Transcript("T1", "T1", "1", 1, 100, "+", "protein_coding", "G1", no_gtf)
    assert tx.ccds_id is None
    assert tx.tags == frozenset()
    assert tx.is_mane_select is False

    missing = Genome(
        "GRCh38",
        "missing",
        gtf_path_or_url="https://example.invalid/genes.gtf.gz",
        cache_directory_path=str(tmp_path),
    )
    tx_missing = Transcript(
        "T1", "T1", "1", 1, 100, "+", "protein_coding", "G1", missing
    )
    assert tx_missing.tags == frozenset()
    assert not list(tmp_path.iterdir())


def test_ensembl93_tp53_ccds_id_and_tags():
    ensembl93 = cached_release(93)
    tp53_201 = ensembl93.transcript_by_id("ENST00000269305")
    assert tp53_201.ccds_id == "CCDS11118"
    assert isinstance(tp53_201.tags, frozenset)
    assert "basic" in tp53_201.tags
