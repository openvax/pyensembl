"""Tests for on-demand FASTA indexing and low-memory Transcript.complete (#605)."""

from collections.abc import Mapping
import gzip
import json
from pathlib import Path
import sqlite3

import datacache
import pytest

from pyensembl import Genome, SequenceData
from pyensembl.fasta_cache import (
    FASTA_BLOCK_TARGET_BYTES,
    FASTA_INDEX_FORMAT,
    FASTA_INDEX_SUFFIX,
    FASTA_INDEX_VERSION,
    FastaDictionaryCache,
    FastaSequenceIndex,
    is_complete_fasta_index,
    save_fasta_dictionary,
    save_fasta_index,
    scan_json_fasta_lengths,
)
from pyensembl.sequence_data import (
    BareIdIndexView,
    lookup_sequence_length_with_version_fallback,
    lookup_sequence_with_version_fallback,
)


def _write_gtf_for_complete_cases(path):
    """Build a synthetic GTF exercising complete, frameshift, truncated, and missing cases."""
    rows = [
        # T_COMPLETE: 18 nt exon (1..18), ATG at 4..6 (offset 3..5), TAA at 13..15 (offset 12..14) -> CDS len 12 (% 3 == 0)
        '1\ttest\tgene\t1\t18\t.\t+\t.\tgene_id "G1"; gene_name "COMPLETE"; gene_biotype "protein_coding";',
        '1\ttest\ttranscript\t1\t18\t.\t+\t.\tgene_id "G1"; transcript_id "ENST00000000001"; transcript_version "2"; transcript_name "T1"; transcript_biotype "protein_coding";',
        '1\ttest\texon\t1\t18\t.\t+\t.\tgene_id "G1"; transcript_id "ENST00000000001"; exon_number "1"; exon_id "E1";',
        '1\ttest\tCDS\t4\t12\t.\t+\t0\tgene_id "G1"; transcript_id "ENST00000000001"; protein_id "ENSP00000000001"; protein_version "2";',
        '1\ttest\tstart_codon\t4\t6\t.\t+\t0\tgene_id "G1"; transcript_id "ENST00000000001";',
        '1\ttest\tstop_codon\t13\t15\t.\t+\t0\tgene_id "G1"; transcript_id "ENST00000000001";',
        # T_BAD_MOD3: start 1..3 (offset 0..2), stop 11..13 (offset 10..12) -> CDS len 13 (% 3 == 1)
        '1\ttest\tgene\t101\t118\t.\t+\t.\tgene_id "G2"; gene_name "BADMOD3"; gene_biotype "protein_coding";',
        '1\ttest\ttranscript\t101\t118\t.\t+\t.\tgene_id "G2"; transcript_id "ENST00000000002"; transcript_version "1"; transcript_name "T2"; transcript_biotype "protein_coding";',
        '1\ttest\texon\t101\t118\t.\t+\t.\tgene_id "G2"; transcript_id "ENST00000000002"; exon_number "1"; exon_id "E2";',
        '1\ttest\tCDS\t101\t110\t.\t+\t0\tgene_id "G2"; transcript_id "ENST00000000002"; protein_id "ENSP00000000002";',
        '1\ttest\tstart_codon\t101\t103\t.\t+\t0\tgene_id "G2"; transcript_id "ENST00000000002";',
        '1\ttest\tstop_codon\t111\t113\t.\t+\t0\tgene_id "G2"; transcript_id "ENST00000000002";',
        # T_MISSING_SEQ: valid start/stop coordinates, but absent from transcript FASTA
        '1\ttest\tgene\t201\t218\t.\t+\t.\tgene_id "G3"; gene_name "MISSINGSEQ"; gene_biotype "protein_coding";',
        '1\ttest\ttranscript\t201\t218\t.\t+\t.\tgene_id "G3"; transcript_id "ENST00000000003"; transcript_name "T3"; transcript_biotype "protein_coding";',
        '1\ttest\texon\t201\t218\t.\t+\t.\tgene_id "G3"; transcript_id "ENST00000000003"; exon_number "1"; exon_id "E3";',
        '1\ttest\tCDS\t204\t212\t.\t+\t0\tgene_id "G3"; transcript_id "ENST00000000003";',
        '1\ttest\tstart_codon\t204\t206\t.\t+\t0\tgene_id "G3"; transcript_id "ENST00000000003";',
        '1\ttest\tstop_codon\t213\t215\t.\t+\t0\tgene_id "G3"; transcript_id "ENST00000000003";',
        # T_TRUNCATED_FASTA: CDS offsets 3..14 (len 12), but FASTA sequence is only 11 bases long -> slice len 8 (% 3 == 2) -> False
        '1\ttest\tgene\t301\t318\t.\t+\t.\tgene_id "G4"; gene_name "TRUNCATED"; gene_biotype "protein_coding";',
        '1\ttest\ttranscript\t301\t318\t.\t+\t.\tgene_id "G4"; transcript_id "ENST00000000004"; transcript_name "T4"; transcript_biotype "protein_coding";',
        '1\ttest\texon\t301\t318\t.\t+\t.\tgene_id "G4"; transcript_id "ENST00000000004"; exon_number "1"; exon_id "E4";',
        '1\ttest\tCDS\t304\t312\t.\t+\t0\tgene_id "G4"; transcript_id "ENST00000000004";',
        '1\ttest\tstart_codon\t304\t306\t.\t+\t0\tgene_id "G4"; transcript_id "ENST00000000004";',
        '1\ttest\tstop_codon\t313\t315\t.\t+\t0\tgene_id "G4"; transcript_id "ENST00000000004";',
        # T_NO_STOP: missing stop codon -> False
        '1\ttest\tgene\t401\t418\t.\t+\t.\tgene_id "G5"; gene_name "NOSTOP"; gene_biotype "protein_coding";',
        '1\ttest\ttranscript\t401\t418\t.\t+\t.\tgene_id "G5"; transcript_id "ENST00000000005"; transcript_name "T5"; transcript_biotype "protein_coding";',
        '1\ttest\texon\t401\t418\t.\t+\t.\tgene_id "G5"; transcript_id "ENST00000000005"; exon_number "1"; exon_id "E5";',
        '1\ttest\tCDS\t404\t415\t.\t+\t0\tgene_id "G5"; transcript_id "ENST00000000005";',
        '1\ttest\tstart_codon\t404\t406\t.\t+\t0\tgene_id "G5"; transcript_id "ENST00000000005";',
    ]
    path.write_text("\n".join(rows) + "\n", encoding="utf-8")


def test_transcript_complete_does_not_load_fasta_dictionary_or_sequence(tmp_path, monkeypatch):
    gtf = tmp_path / "cases.gtf"
    cdna = tmp_path / "cdna.fa"
    pep = tmp_path / "pep.fa"
    cache = tmp_path / "cache"
    _write_gtf_for_complete_cases(gtf)
    cdna.write_text(
        ">ENST00000000001.2\nAAAATGGGGCCCTAAAAA\n"
        ">ENST00000000002.1\nATGGGGCCCTTAAGAAAA\n"
        ">ENST00000000004\nAAAATGGGGCC\n"
        ">ENST00000000005\nAAAATGGGGCCCTAAAAA\n",
        encoding="utf-8",
    )
    pep.write_text(">ENSP00000000001.2\nMGP\n", encoding="utf-8")

    with Genome(
        "GRCh38",
        "complete_cases",
        gtf_path_or_url=str(gtf),
        transcript_fasta_paths_or_urls=[str(cdna)],
        protein_fasta_paths_or_urls=[str(pep)],
        cache_directory_path=str(cache),
    ) as builder:
        builder.index()

    monkeypatch.setattr(
        SequenceData,
        "load_or_create_fasta_dictionary",
        lambda *a, **kw: pytest.fail("complete/get must not load full fasta_dictionary"),
    )

    with Genome(
        "GRCh38",
        "complete_cases",
        gtf_path_or_url=str(gtf),
        transcript_fasta_paths_or_urls=[str(cdna)],
        protein_fasta_paths_or_urls=[str(pep)],
        cache_directory_path=str(cache),
    ) as genome:
        expected = {
            "ENST00000000001": True,
            "ENST00000000002": False,
            "ENST00000000003": False,
            "ENST00000000004": False,
            "ENST00000000005": False,
        }
        for tid, want in expected.items():
            tx = genome.transcript_by_id(tid)
            assert tx.complete is want, f"Mismatch for {tid}"
            assert "sequence" not in tx.__dict__
            assert "coding_sequence" not in tx.__dict__
            # Confirm exact parity with the sequence-slicing definition.
            seq = tx.sequence
            if (
                tx.contains_start_codon
                and tx.start_codon_complete
                and tx.contains_stop_codon
                and tx.stop_codon_complete
                and seq is not None
            ):
                cds = tx.coding_sequence
                assert cds is not None
                assert (len(cds) % 3 == 0) is want
            else:
                assert want is False

        assert genome.transcript_sequences._fasta_dictionary is None
        assert genome.protein_sequence("ENSP00000000001") == "MGP"
        assert genome.transcript_by_id("ENST00000000001").protein_sequence == "MGP"
        assert genome.protein_sequences._fasta_dictionary is None


def test_transcript_complete_streams_legacy_json_gz_without_full_dict(tmp_path, monkeypatch):
    gtf = tmp_path / "cases.gtf"
    cdna = tmp_path / "cdna.fa"
    cache = tmp_path / "cache"
    _write_gtf_for_complete_cases(gtf)
    cdna.write_text(
        ">ENST00000000001.2\nAAAATGGGGCCCTAAAAA\n"
        ">ENST00000000004\nAAAATGGGGCC\n",
        encoding="utf-8",
    )

    with Genome(
        "GRCh38",
        "legacy_json_complete",
        gtf_path_or_url=str(gtf),
        transcript_fasta_paths_or_urls=[str(cdna)],
        cache_directory_path=str(cache),
    ) as builder:
        builder.db.connect_or_create()
        fasta_cache = FastaDictionaryCache(cache)
        legacy_json = fasta_cache.legacy_json_target_path(str(cdna))
        save_fasta_dictionary(
            {
                "ENST00000000001.2": "AAAATGGGGCCCTAAAAA",
                "ENST00000000004": "AAAATGGGGCC",
            },
            legacy_json,
        )

    monkeypatch.setattr(
        FastaDictionaryCache,
        "load",
        lambda *a, **kw: pytest.fail("Transcript.complete must not load full legacy .json.gz dict"),
    )

    with Genome(
        "GRCh38",
        "legacy_json_complete",
        gtf_path_or_url=str(gtf),
        transcript_fasta_paths_or_urls=[str(cdna)],
        cache_directory_path=str(cache),
    ) as genome:
        assert genome.transcript_by_id("ENST00000000001").complete is True
        assert genome.transcript_by_id("ENST00000000004").complete is False
        assert genome.transcript_by_id("ENST00000000003").complete is False
        assert genome.transcript_sequences._fasta_dictionary is None
        assert genome.transcript_sequences._sequence_lengths == {
            "ENST00000000001.2": 18,
            "ENST00000000004": 11,
        }


def test_fasta_sequence_index_handles_large_sequences_and_bounded_lru(tmp_path):
    index_path = tmp_path / ("mixed" + FASTA_INDEX_SUFFIX)
    huge = "ACGT" * (FASTA_BLOCK_TARGET_BYTES // 2)  # ~128 KiB > 64 KiB block target
    records = {
        f"ENST{i:011d}.1": ("ACGT" * ((i % 20) + 5)) for i in range(200)
    }
    records["ENST99999999999.3"] = huge
    records["EMPTY"] = ""
    save_fasta_index(records, index_path)

    with FastaSequenceIndex(
        index_path,
        block_cache_limit=2,
        sequence_cache_limit=5,
        sequence_cache_max_bytes=4096,
    ) as index:
        index.validate()
        assert index.record_count() == len(records)
        # Reading sequence lengths never decompresses blocks or populates sequence cache.
        assert index.sequence_length("ENST99999999999.3") == len(huge)
        assert index.sequence_length("EMPTY") == 0
        assert len(index._block_cache) == 0
        assert len(index._sequence_cache) == 0

        # Large sequence round-trips cleanly without exceeding sequence_cache_max_bytes.
        assert index.get("ENST99999999999.3") == huge
        assert index.get("EMPTY") == ""
        assert len(index._sequence_cache) <= 5
        assert index._sequence_cache_bytes <= 4096

        for i in range(50):
            key = f"ENST{i:011d}.1"
            assert index.get(key) == records[key]
        assert len(index._block_cache) <= 2
        assert len(index._sequence_cache) <= 5
        assert index._sequence_cache_bytes <= 4096

        # Materializing full dict reproduces every record identically.
        assert index.to_dict() == records


def test_multi_fasta_sqlite_conflict_and_duplicate_handling(tmp_path):
    fa1 = tmp_path / "cdna.fa"
    fa2 = tmp_path / "ncrna.fa"
    fa1.write_text(">ENST00000001.1\nACGT\n>ENST00000002.1\nTTTT\n")
    fa2.write_text(">ENST00000002.1\nTTTT\n>ENST00000003.2\nGGGG\n")
    cache = tmp_path / "cache"

    sd = SequenceData([str(fa1), str(fa2)], cache_directory_path=str(cache))
    assert sd.get("ENST00000001.1") == "ACGT"
    assert sd.get("ENST00000002.1") == "TTTT"
    assert sd.get("ENST00000003.2") == "GGGG"
    assert sd.sequence_length("ENST00000003.2") == 4
    assert sd._fasta_dictionary is None
    sd.close()

    # Conflicting sequence across two FASTA files raises naming both paths.
    fa_bad = tmp_path / "conflict.fa"
    fa_bad.write_text(">ENST00000001.1\nCCCC\n")
    sd_bad = SequenceData([str(fa1), str(fa_bad)], cache_directory_path=str(cache))
    with pytest.raises(ValueError, match="Conflicting sequences.*ENST00000001.1"):
        sd_bad.get("ENST00000001.1")
    sd_bad.close()


def test_corrupt_sqlite_index_is_detected_by_inspect_and_rebuilt(tmp_path):
    source = tmp_path / "transcripts.fa"
    source.write_text(">ENST00000001.2\nACGT\n")
    cache = tmp_path / "cache"
    with Genome(
        "GRCh38",
        "corrupt_sqlite",
        transcript_fasta_paths_or_urls=[str(source)],
        cache_directory_path=str(cache),
    ) as genome:
        genome.index()
        idx_path = Path(genome.transcript_sequences.fasta_dictionary_index_paths[0])
        assert is_complete_fasta_index(idx_path)

    # Mark index incomplete (simulating a truncated/interrupted write).
    with sqlite3.connect(idx_path) as conn:
        conn.execute("UPDATE meta SET value = '0' WHERE key = 'complete'")
        conn.commit()

    assert not is_complete_fasta_index(idx_path)
    with Genome(
        "GRCh38",
        "corrupt_sqlite",
        transcript_fasta_paths_or_urls=[str(source)],
        cache_directory_path=str(cache),
    ) as genome:
        assert not genome.installed()
        assert genome.inspect_data()["files"]["transcript_fasta_1_index"].status == "corrupt"
        assert genome.transcript_sequence("ENST00000001.2") == "ACGT"
        assert genome.installed()


def test_genome_upgrade_index_migrates_legacy_json_to_sqlite(tmp_path):
    source = tmp_path / "transcripts.fa"
    source.write_text(">ENST00000001.2\nACGT\n>ENST00000002.1\nGGCC\n")
    cache = tmp_path / "cache"
    fasta_cache = FastaDictionaryCache(cache)
    legacy_json = Path(fasta_cache.legacy_json_target_path(str(source)))
    save_fasta_dictionary(
        {"ENST00000001.2": "ACGT", "ENST00000002.1": "GGCC"}, legacy_json
    )

    with Genome(
        "GRCh38",
        "upgrade_fasta",
        transcript_fasta_paths_or_urls=[str(source)],
        cache_directory_path=str(cache),
    ) as genome:
        assert genome.transcript_sequences.fasta_dictionary_index_paths[0].endswith(".json.gz")
        assert genome.upgrade_index() is True
        assert genome.transcript_sequences.fasta_dictionary_index_paths[0].endswith(
            FASTA_INDEX_SUFFIX
        )
        assert genome.upgrade_index() is False
        assert genome.transcript_sequence("ENST00000001.2") == "ACGT"
        assert genome.transcript_sequences._fasta_dictionary is None


def test_scan_json_fasta_lengths_handles_escapes_reordered_keys_and_chunks(tmp_path):
    path = tmp_path / "custom.json.gz"
    raw = (
        '{"sequences":{"A":"'
        + ("ACGT" * 500)
        + '","ESC":"A\\\\\\"B\\n\\u0041\\uD83D\\uDE00","EMPTY":""},"version":'
        + str(FASTA_INDEX_VERSION)
        + ',"format":"'
        + FASTA_INDEX_FORMAT
        + '"}'
    )
    path.write_bytes(gzip.compress(raw.encode("utf-8"), mtime=0))
    parsed = json.loads(raw)["sequences"]
    lengths = scan_json_fasta_lengths(path, chunk_size=37)
    assert lengths == {k: len(v) for k, v in parsed.items()}

    # Trailing garbage must be rejected.
    bad = tmp_path / "trailing.json.gz"
    bad.write_bytes(gzip.compress((raw + " extra").encode("utf-8"), mtime=0))
    with pytest.raises(datacache.FileValidationError):
        scan_json_fasta_lengths(bad)


def test_lookup_sequence_length_fallback_on_plain_dict_mapping():
    mapping = {"ENST00000001": "ACGTACGT"}
    assert lookup_sequence_length_with_version_fallback(mapping, "ENST00000001.3") == 8
    assert lookup_sequence_length_with_version_fallback(mapping, "MISSING") is None
    assert lookup_sequence_length_with_version_fallback(mapping, "") is None


def test_missing_id_lookup_never_triggers_all_bare_ids_scan(tmp_path, monkeypatch):
    """Issue #614: missing transcript lookups must not scan entries via BareIdIndexView.__len__."""
    versioned_fa = tmp_path / "versioned.fa"
    versioned_fa.write_text(">ENST00000000001.2\nACGTACGT\n", encoding="utf-8")
    bare_fa = tmp_path / "bare.fa"
    bare_fa.write_text(">ENST00000000002\nTTTT\n", encoding="utf-8")

    sd_versioned = SequenceData([str(versioned_fa)], cache_directory_path=str(tmp_path / "c1"))
    sd_versioned.index()
    sd_bare = SequenceData([str(bare_fa)], cache_directory_path=str(tmp_path / "c2"))
    sd_bare.index()

    monkeypatch.setattr(
        BareIdIndexView,
        "_all_bare_ids",
        lambda self: pytest.fail("_all_bare_ids() must not be called during point lookups"),
    )
    monkeypatch.setattr(
        BareIdIndexView,
        "__len__",
        lambda self: pytest.fail("BareIdIndexView.__len__() must not be called during lookups"),
    )

    try:
        assert lookup_sequence_with_version_fallback(sd_versioned, "ENST00000000001") == "ACGTACGT"
        assert lookup_sequence_length_with_version_fallback(sd_versioned, "ENST00000000001") == 8
        assert lookup_sequence_with_version_fallback(sd_versioned, "ENST99999999999") is None
        assert lookup_sequence_with_version_fallback(sd_versioned, "ENST99999999999.1") is None
        assert lookup_sequence_length_with_version_fallback(sd_versioned, "ENST99999999999") is None
        assert (
            lookup_sequence_length_with_version_fallback(sd_versioned, "ENST99999999999.1")
            is None
        )
        assert bool(sd_versioned._stripped_index) is True
        assert bool(sd_bare._stripped_index) is False
    finally:
        sd_versioned.close()
        sd_bare.close()

    # Legacy mapping-like object without preferred_versioned_id also avoids __len__().
    class _NoLenMapping(Mapping):
        def __init__(self, data):
            self._data = data

        def __getitem__(self, key):
            return self._data[key]

        def __iter__(self):
            return iter(self._data)

        def __len__(self):
            raise AssertionError("__len__ must not be called on legacy _stripped_index")

    class _LegacySequenceData:
        def __init__(self):
            self._seqs = {"ENST00000000001.2": "ACGT"}
            self._stripped_index = _NoLenMapping({"ENST00000000001": "ENST00000000001.2"})

        def get(self, key):
            return self._seqs.get(key)

        def sequence_length(self, key):
            seq = self._seqs.get(key)
            return None if seq is None else len(seq)

    legacy = _LegacySequenceData()
    assert lookup_sequence_with_version_fallback(legacy, "ENST00000000001") == "ACGT"
    assert lookup_sequence_with_version_fallback(legacy, "ENST99999999999") is None
    assert lookup_sequence_length_with_version_fallback(legacy, "ENST00000000001") == 4
    assert lookup_sequence_length_with_version_fallback(legacy, "ENST99999999999") is None
