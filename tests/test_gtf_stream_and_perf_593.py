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

"""Tests for chunked GTF streaming, upgrade_index, and FASTA cold-start perf (#593)."""

import gzip
from pathlib import Path
import sqlite3

import pytest

from pyensembl import Genome, SequenceData
from pyensembl.annotation_genetic_code import AnnotationGeneticCodes
from pyensembl.database import GENETIC_CODE_SOURCE_TABLE
from pyensembl.fasta import iter_fasta_ids
from pyensembl.gtf_stream import (
    clear_gtf_metadata_scan_cache,
    iter_matching_gtf_lines,
    parse_gtf_attributes_fast,
    stream_gtf_genetic_codes,
    stream_gtf_genetic_codes_and_tags,
    stream_gtf_transcript_tags,
)
from pyensembl.transcript_tags import AnnotationTranscriptTags
from .common import rewrite_bytes
from .test_legacy_cache_compatibility import snapshot


SAMPLE_GTF = (
    '#comment line with tag "FAKE" and transl_table "9"\n'
    '1\ttest\tgene\t1\t100\t.\t+\t.\tgene_id "G1";\n'
    '1\ttest\ttranscript\t1\t100\t.\t+\t.\tgene_id "G1"; transcript_id "ENST1"; '
    'note "irrelevant; tag FAKE; transl_table 9"; tag "MANE_Select"; tag "Ensembl_canonical";\n'
    '1\ttest\texon\t1\t100\t.\t+\t.\tgene_id "G1"; transcript_id "ENST1"; exon_number "1";\n'
    '1\ttest\tCDS\t1\t90\t.\t+\t0\tgene_id "G1"; transcript_id "ENST1"; transl_table "5";\n'
    '1\ttest\ttranscript\t1\t100\t.\t+\t.\tgene_id "G1"; transcript_id "ENST2"; '
    "tag 'gencode_basic'; tag CCDS;\n"
    '1\ttest\texon\t1\t100\t.\t+\t.\tgene_id "G1"; transcript_id "ENST2"; exon_number "1";\n'
)


@pytest.mark.parametrize("compressed", [False, True])
@pytest.mark.parametrize("chunk_size", [13, 37, 128, 4096])
def test_iter_matching_gtf_lines_handles_arbitrary_chunk_boundaries(
    tmp_path, compressed, chunk_size
):
    path = tmp_path / ("sample.gtf.gz" if compressed else "sample.gtf")
    raw = SAMPLE_GTF.encode("utf-8")
    path.write_bytes(gzip.compress(raw, mtime=0) if compressed else raw)

    lines = list(
        iter_matching_gtf_lines(
            str(path),
            (b"transl_table", b"\ttranscript\t"),
            chunk_size=chunk_size,
        )
    )
    assert len(lines) == 3
    assert all(not line.startswith(b"#") for line in lines)


def test_parse_gtf_attributes_fast_respects_quoted_semicolons_and_escape_fallback():
    keys = frozenset(("transcript_id", "tag", "transl_table"))
    parsed = parse_gtf_attributes_fast(
        'gene_id "G1"; note "semi; tag BOGUS; transl_table 9"; '
        'transcript_id "ENST1"; tag "MANE_Select"; tag "CCDS";',
        keys,
    )
    assert parsed == {
        "transcript_id": ["ENST1"],
        "tag": ["MANE_Select", "CCDS"],
    }
    # Backslash escapes trigger fallback (returns None).
    assert parse_gtf_attributes_fast('transcript_id "T1"; note "a\\"b"; tag "X";', keys) is None


def test_single_pass_scan_shared_across_genetic_codes_and_tags_and_stays_readonly(
    tmp_path, monkeypatch
):
    clear_gtf_metadata_scan_cache()
    gtf_path = tmp_path / "legacy.gtf.gz"
    rewrite_bytes(gtf_path, gzip.compress(SAMPLE_GTF.encode("utf-8"), mtime=0))

    with Genome(
        reference_name="GRCh38",
        annotation_name="legacy_both",
        gtf_path_or_url=str(gtf_path),
        cache_directory_path=str(tmp_path),
    ) as builder:
        builder.index()
        db_path = Path(builder.db.local_db_path)

    # Simulate pre-2.46 schema-3 DB lacking both tag and transl_table columns + marker table.
    with sqlite3.connect(db_path) as conn:
        for table in ("transcript", "CDS"):
            cols = [
                row[1]
                for row in conn.execute(f'PRAGMA table_info("{table}")').fetchall()
                if row[1] not in ("tag", "transl_table", "translation_table")
            ]
            quoted = ", ".join(f'"{c}"' for c in cols)
            conn.execute(f'CREATE TABLE "{table}_old" AS SELECT {quoted} FROM "{table}"')
            conn.execute(f'DROP TABLE "{table}"')
            conn.execute(f'ALTER TABLE "{table}_old" RENAME TO "{table}"')
        conn.execute(f'DROP TABLE IF EXISTS "{GENETIC_CODE_SOURCE_TABLE}"')
        conn.commit()

    scan_calls = 0
    import pyensembl.gtf_stream as gs

    orig_scan = gs.stream_gtf_genetic_codes_and_tags

    def counting_scan(path):
        nonlocal scan_calls
        scan_calls += 1
        return orig_scan(path)

    monkeypatch.setattr(gs, "stream_gtf_genetic_codes_and_tags", counting_scan)
    before = snapshot(tmp_path)

    with Genome(
        reference_name="GRCh38",
        annotation_name="legacy_both",
        gtf_path_or_url=str(gtf_path),
        cache_directory_path=str(tmp_path),
    ) as genome:
        tx1 = genome.transcript_by_id("ENST1")
        assert tx1.source_translation_table == 5
        assert tx1.tags == frozenset({"MANE_Select", "Ensembl_canonical"})
        assert genome.transcript_by_id("ENST2").tags == frozenset({"gencode_basic", "CCDS"})

    # A second Genome in the same process also reuses the fingerprint-keyed scan.
    with Genome(
        reference_name="GRCh38",
        annotation_name="legacy_both",
        gtf_path_or_url=str(gtf_path),
        cache_directory_path=str(tmp_path),
    ) as genome2:
        assert genome2.transcript_by_id("ENST1").tags == frozenset(
            {"MANE_Select", "Ensembl_canonical"}
        )

    assert scan_calls == 1
    assert snapshot(tmp_path) == before


def test_malformed_transl_table_does_not_break_transcript_tags(tmp_path):
    clear_gtf_metadata_scan_cache()
    gtf = tmp_path / "mixed.gtf"
    gtf.write_text(
        '1\ttest\ttranscript\t1\t100\t.\t+\t.\tgene_id "G1"; transcript_id "ENST1"; tag "MANE_Select";\n'
        '1\ttest\tCDS\t1\t90\t.\t+\t0\tgene_id "G1"; transl_table "5";\n',
        encoding="utf-8",
    )
    tags_reader = AnnotationTranscriptTags(str(gtf), str(gtf), str(tmp_path))
    assert tags_reader.get("ENST1") == frozenset({"MANE_Select"})

    gc_reader = AnnotationGeneticCodes(str(gtf), str(gtf), str(tmp_path))
    with pytest.raises(ValueError, match="Malformed translation-table declaration"):
        gc_reader.get("ENST1")


def test_upgrade_index_migrates_pre247_schema3_db_in_place(tmp_path, monkeypatch):
    clear_gtf_metadata_scan_cache()
    gtf_path = tmp_path / "upgrade.gtf.gz"
    rewrite_bytes(gtf_path, gzip.compress(SAMPLE_GTF.encode("utf-8"), mtime=0))

    with Genome(
        reference_name="GRCh38",
        annotation_name="upgrade_test",
        gtf_path_or_url=str(gtf_path),
        cache_directory_path=str(tmp_path),
    ) as builder:
        builder.index()
        db_path = Path(builder.db.local_db_path)

    with sqlite3.connect(db_path) as conn:
        for table in ("transcript", "CDS"):
            cols = [
                row[1]
                for row in conn.execute(f'PRAGMA table_info("{table}")').fetchall()
                if row[1] not in ("tag", "transl_table", "translation_table")
            ]
            quoted = ", ".join(f'"{c}"' for c in cols)
            conn.execute(f'CREATE TABLE "{table}_old" AS SELECT {quoted} FROM "{table}"')
            conn.execute(f'DROP TABLE "{table}"')
            conn.execute(f'ALTER TABLE "{table}_old" RENAME TO "{table}"')
        conn.execute(f'DROP TABLE IF EXISTS "{GENETIC_CODE_SOURCE_TABLE}"')
        conn.commit()

    with Genome(
        reference_name="GRCh38",
        annotation_name="upgrade_test",
        gtf_path_or_url=str(gtf_path),
        cache_directory_path=str(tmp_path),
    ) as genome:
        assert not genome.db.column_exists("transcript", "tag")
        assert genome.upgrade_index() is True
        # Second call is a fast no-op.
        assert genome.upgrade_index() is False

    # Reopening reads both tags and translation tables purely from SQLite, never GTF.
    clear_gtf_metadata_scan_cache()
    monkeypatch.setattr(
        AnnotationGeneticCodes,
        "read_gtf",
        lambda self: pytest.fail("upgraded DB must not scan GTF for genetic codes"),
    )
    monkeypatch.setattr(
        AnnotationTranscriptTags,
        "read_gtf",
        lambda self: pytest.fail("upgraded DB must not scan GTF for tags"),
    )
    with Genome(
        reference_name="GRCh38",
        annotation_name="upgrade_test",
        gtf_path_or_url=str(gtf_path),
        cache_directory_path=str(tmp_path),
    ) as reopened:
        tx1 = reopened.transcript_by_id("ENST1")
        assert tx1.tags == frozenset({"MANE_Select", "Ensembl_canonical"})
        assert tx1.is_mane_select is True
        assert tx1.source_translation_table == 5
        assert reopened.transcript_by_id("ENST2").tags == frozenset({"gencode_basic", "CCDS"})


def test_changed_remote_gtf_invalidates_indexed_tags(tmp_path):
    clear_gtf_metadata_scan_cache()
    gtf = tmp_path / "remote.gtf"
    rewrite_bytes(gtf, SAMPLE_GTF.encode("utf-8"))
    opts = dict(
        gtf_path_or_url="https://example.invalid/remote.gtf",
        cache_directory_path=str(tmp_path),
    )
    with Genome("GRCh38", "remote_tags", **opts) as genome:
        genome.index()
        reader = AnnotationTranscriptTags(str(gtf), opts["gtf_path_or_url"], str(tmp_path))
        assert reader.get("ENST1") == frozenset({"MANE_Select", "Ensembl_canonical"})
        updated = SAMPLE_GTF.replace('tag "MANE_Select";', 'tag "MANE_Plus_Clinical";')
        rewrite_bytes(gtf, updated.encode("utf-8"))
        assert reader.get("ENST1") == frozenset({"MANE_Plus_Clinical", "Ensembl_canonical"})


def test_stream_gtf_standalone_helpers_match_combined_scan(tmp_path):
    gtf = tmp_path / "standalone.gtf"
    gtf.write_text(SAMPLE_GTF, encoding="utf-8")
    codes_solo = stream_gtf_genetic_codes(str(gtf))
    tags_solo = stream_gtf_transcript_tags(str(gtf))
    codes_both, err, tags_both = stream_gtf_genetic_codes_and_tags(str(gtf))
    assert err is None
    assert codes_solo == codes_both == {"ENST1": {"5"}}
    assert tags_solo == tags_both == {
        "ENST1": frozenset({"MANE_Select", "Ensembl_canonical"}),
        "ENST2": frozenset({"gencode_basic", "CCDS"}),
    }


def test_fast_tag_extraction_handles_noncanonical_spacing_quotes_and_escapes(tmp_path):
    clear_gtf_metadata_scan_cache()
    gtf = tmp_path / "spacing_edges.gtf"
    gtf.write_text(
        '1\ttest\ttranscript\t1\t100\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; '
        'tag "basic";  tag "CCDS";\n'
        '1\ttest\ttranscript\t1\t100\t.\t+\t.\tgene_id "G1"; transcript_id "T2"; '
        'tag "basic"; tag  "MANE_Select";\n'
        '1\ttest\ttranscript\t1\t100\t.\t+\t.\tgene_id "G1"; transcript_id "T3"; '
        'note "foo; tag fake"; tag "CCDS";\n'
        '1\ttest\ttranscript\t1\t100\t.\t+\t.\tgene_id "G1"; transcript_id "T4"; '
        'note "a\\"b"; tag "Ensembl_canonical";\n'
        '1\ttest\ttranscript\t1\t100\t.\t+\t.\tgene_id "G1"; transcript_id "T5"; '
        'tag "basic";\t tag "CCDS";\n',
        encoding="utf-8",
    )
    expected = {
        "T1": frozenset({"basic", "CCDS"}),
        "T2": frozenset({"basic", "MANE_Select"}),
        "T3": frozenset({"CCDS"}),
        "T4": frozenset({"Ensembl_canonical"}),
        "T5": frozenset({"basic", "CCDS"}),
    }
    assert stream_gtf_transcript_tags(str(gtf)) == expected
    _codes, err, tags = stream_gtf_genetic_codes_and_tags(str(gtf))
    assert err is None
    assert tags == expected


@pytest.mark.parametrize("chunk_size", [1, 2, 3, 7, 13, 64])
def test_iter_fasta_ids_tiny_chunks_every_boundary_alignment(tmp_path, chunk_size):
    payload = (
        ">ENST00000000001.2 first\n"
        "ACGT\n"
        ">ENST00000000002.5\r\n"
        "TTTT\r\n"
        "\n"
        ">ENST00000000003.1 trailing-eof"
    ).encode("ascii")
    path = tmp_path / f"tiny_{chunk_size}.fa"
    path.write_bytes(payload)
    assert list(iter_fasta_ids(str(path), chunk_size=chunk_size)) == [
        "ENST00000000001.2",
        "ENST00000000002.5",
        "ENST00000000003.1",
    ]


@pytest.mark.parametrize("compressed", [False, True])
def test_iter_fasta_ids_chunked_handles_crlf_comments_and_eof_headers(tmp_path, compressed):
    # Include >1 MiB sequence body so headers straddle chunk boundaries cleanly.
    big_seq = ("ACGT" * 20 + "\n") * 14_000
    payload = (
        "; leading comment\r\n"
        "\r\n"
        ">ENST00000000001.2|ENSG00000000001.1|extra\r\n"
        + big_seq
        + ">ENST00000000002.5 description here\n"
        "ACGTACGT\n"
        ">AT1G01010.1\n"
        "TTTT\n"
        ">ENST00000000003.1"  # EOF header with no trailing newline
    ).encode("ascii")
    path = tmp_path / ("test.fa.gz" if compressed else "test.fa")
    path.write_bytes(gzip.compress(payload, mtime=0) if compressed else payload)
    assert list(iter_fasta_ids(str(path))) == [
        "ENST00000000001.2",
        "ENST00000000002.5",
        "AT1G01010.1",
        "ENST00000000003.1",
    ]

    empty = tmp_path / ("empty.fa.gz" if compressed else "empty.fa")
    empty.write_bytes(gzip.compress(b"", mtime=0) if compressed else b"")
    assert list(iter_fasta_ids(str(empty))) == []


def test_sequence_data_multi_fasta_conflict_reports_exact_sources(tmp_path):
    f1 = tmp_path / "f1.fa"
    f2 = tmp_path / "f2.fa"
    f3 = tmp_path / "f3.fa"
    f1.write_text(">ENST000001.1\nAAAA\n")
    f2.write_text(">ENST000002.1\nCCCC\n")
    f3.write_text(">ENST000002.1\nGGGG\n")

    sd = SequenceData([str(f1), str(f2), str(f3)], cache_directory_path=str(tmp_path))
    with pytest.raises(ValueError, match="f2.fa.*f3.fa"):
        _ = sd.fasta_dictionary
