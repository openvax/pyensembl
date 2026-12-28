"""Tests for datacache-backed safe gzipped-JSON FASTA dictionary caches (#506)."""

import gzip
import json
from pathlib import Path
import pickle

import datacache
import pytest

from pyensembl import Genome, SequenceData
from pyensembl.common import dump_pickle
from pyensembl.fasta_cache import (
    FASTA_INDEX_FORMAT,
    FASTA_INDEX_SUFFIX,
    FASTA_INDEX_VERSION,
    FASTA_SQLITE_FORMAT,
    FASTA_SQLITE_VERSION,
    FastaDictionaryCache,
    FastaSequenceIndex,
    LEGACY_JSON_FASTA_INDEX_SUFFIX,
    cached_dictionary_lost_versions,
    file_content_digest,
    is_complete_fasta_index,
    is_fasta_index_filename,
    legacy_local_index_prefix,
    load_fasta_dictionary,
    safe_filename_tail,
    save_fasta_dictionary,
    scan_json_fasta_lengths,
)


def test_newly_written_cache_uses_indexed_sqlite_and_never_pickles(tmp_path, monkeypatch):
    source = tmp_path / "transcripts.fa"
    source.write_text(">ENST00000001.2\nACGT\n>ENST00000002.1\nGGCC\n")
    cache_dir = tmp_path / "cache"

    def forbid_pickle(*args, **kwargs):
        pytest.fail("New FASTA sequence indexes must never use pickle")

    monkeypatch.setattr(pickle, "dump", forbid_pickle)
    monkeypatch.setattr(pickle, "load", forbid_pickle)

    sd = SequenceData([str(source)], cache_directory_path=str(cache_dir))
    sd.index()

    index_path = Path(sd.fasta_dictionary_index_paths[0])
    assert index_path.name.endswith(FASTA_INDEX_SUFFIX)
    assert index_path.parent == cache_dir
    assert not list(cache_dir.glob("*.pickle"))
    assert is_complete_fasta_index(index_path)

    with FastaSequenceIndex(index_path) as index:
        index.validate()
        meta = dict(index._connect().execute("SELECT key, value FROM meta").fetchall())
        assert meta == {
            "format": FASTA_SQLITE_FORMAT,
            "version": str(FASTA_SQLITE_VERSION),
            "record_count": "2",
            "complete": "1",
        }
        assert index.sequence_length("ENST00000001.2") == 4
        assert index.get("ENST00000001.2") == "ACGT"
    assert load_fasta_dictionary(index_path) == {
        "ENST00000001.2": "ACGT",
        "ENST00000002.1": "GGCC",
    }

    # Reopen in a fresh SequenceData: serves point lookups from .seq.sqlite
    # without re-parsing FASTA, unpickling, or loading _fasta_dictionary.
    monkeypatch.setattr(
        "pyensembl.sequence_data.parse_fasta_dictionary",
        lambda *a, **kw: pytest.fail("Should have reused .seq.sqlite index"),
    )
    reopened = SequenceData([str(source)], cache_directory_path=str(cache_dir))
    assert reopened.get("ENST00000001.2") == "ACGT"
    assert reopened.get("ENST00000002.1") == "GGCC"
    assert reopened.fasta_version("ENST00000001") == 2
    assert reopened._fasta_dictionary is None
    reopened.close()


def test_legacy_json_gz_cache_remains_readable_offline_and_streams_lengths(tmp_path, monkeypatch):
    source = tmp_path / "transcripts.fa"
    source.write_text(">ENST00000001.2\nACGT\n>ENST00000002.1\nGGCCAA\n")
    cache_dir = tmp_path / "cache"
    cache = FastaDictionaryCache(cache_dir)
    legacy_json = Path(cache.legacy_json_target_path(str(source)))
    save_fasta_dictionary(
        {"ENST00000001.2": "ACGT", "ENST00000002.1": "GGCCAA"}, legacy_json
    )
    assert cache.index_path(str(source)) == str(legacy_json)
    assert scan_json_fasta_lengths(legacy_json) == {
        "ENST00000001.2": 4,
        "ENST00000002.1": 6,
    }

    monkeypatch.setattr(
        "pyensembl.sequence_data.parse_fasta_dictionary",
        lambda *a, **kw: pytest.fail("Should have reused legacy .json.gz cache"),
    )
    sd = SequenceData([str(source)], cache_directory_path=str(cache_dir))
    assert sd.sequence_length("ENST00000002.1") == 6
    assert "ENST00000001.2" in sd
    assert sd._fasta_dictionary is None
    assert sd.get("ENST00000001.2") == "ACGT"
    assert sd.fasta_version("ENST00000002") == 1


def test_legacy_hashed_pickle_is_reused_and_deleted_cleanly(tmp_path, monkeypatch):
    """Pre-2.41 hashed local .pickle files stay readable offline and are deleted on cleanup."""
    source = tmp_path / "proteins.fa"
    source.write_text(">ENSP00000001.1\nMSEQ\n")
    cache_dir = tmp_path / "cache"
    cache_dir.mkdir()

    digest = file_content_digest(str(source))
    legacy_hashed = cache_dir / (
        legacy_local_index_prefix(str(source))
        + digest
        + "-"
        + safe_filename_tail(str(source), 72)
        + ".pickle"
    )
    dump_pickle({"ENSP00000001.1": "MFROMLEGACY"}, legacy_hashed)

    cache = FastaDictionaryCache(cache_dir)
    assert cache.index_path(str(source)) == str(legacy_hashed)
    assert cache.inspect(str(source)).status == "available"

    monkeypatch.setattr(
        "pyensembl.sequence_data.parse_fasta_dictionary",
        lambda *a, **kw: pytest.fail("Should have reused existing hashed legacy pickle"),
    )
    sd = SequenceData([str(source)], cache_directory_path=str(cache_dir))
    assert sd.get("ENSP00000001.1") == "MFROMLEGACY"

    deleted = cache.delete(str(source))
    assert len(deleted) == 1
    assert deleted[0][0] == str(legacy_hashed)
    assert not legacy_hashed.exists()


@pytest.mark.parametrize(
    "bad_payload",
    [
        b"not gzip bytes",
        gzip.compress(b"{not valid json", mtime=0),
        gzip.compress(
            json.dumps({"format": "wrong", "version": 1, "sequences": {}}).encode(),
            mtime=0,
        ),
        gzip.compress(
            json.dumps({"format": FASTA_INDEX_FORMAT, "version": 99, "sequences": {}}).encode(),
            mtime=0,
        ),
        gzip.compress(
            json.dumps({"format": FASTA_INDEX_FORMAT, "version": FASTA_INDEX_VERSION, "sequences": ["not-dict"]}).encode(),
            mtime=0,
        ),
        gzip.compress(
            json.dumps({"format": FASTA_INDEX_FORMAT, "version": FASTA_INDEX_VERSION, "sequences": {"k": 123}}).encode(),
            mtime=0,
        ),
    ],
    ids=[
        "not-gzip",
        "invalid-json",
        "wrong-format",
        "wrong-version",
        "non-dict-sequences",
        "non-str-sequence-value",
    ],
)
def test_corrupt_json_cache_is_rejected_and_rebuilt(tmp_path, bad_payload):
    source = tmp_path / "transcripts.fa"
    source.write_text(">ENST00000001.3\nTTTT\n")
    cache_dir = tmp_path / "cache"
    cache = FastaDictionaryCache(cache_dir)
    legacy_json = Path(cache.legacy_json_target_path(str(source)))
    legacy_json.parent.mkdir(parents=True, exist_ok=True)
    legacy_json.write_bytes(bad_payload)

    with pytest.raises(datacache.FileValidationError):
        load_fasta_dictionary(legacy_json)
    with pytest.raises(datacache.FileValidationError):
        scan_json_fasta_lengths(legacy_json)

    sd = SequenceData([str(source)], cache_directory_path=str(cache_dir))
    assert sd.get("ENST00000001.3") == "TTTT"
    rebuilt = Path(sd.fasta_dictionary_index_paths[0])
    assert rebuilt.name.endswith(FASTA_INDEX_SUFFIX)
    assert load_fasta_dictionary(rebuilt) == {"ENST00000001.3": "TTTT"}
    sd.close()


def test_corrupt_legacy_pickle_is_rebuilt_as_safe_json(tmp_path):
    source = tmp_path / "transcripts.fa"
    source.write_text(">ENST00000001.3\nACGT\n")
    cache_dir = tmp_path / "cache"
    cache_dir.mkdir()
    bad_pickle = cache_dir / "transcripts.fa.pickle"
    bad_pickle.write_bytes(b"corrupt pickle bytes")

    with pytest.raises(datacache.FileValidationError):
        load_fasta_dictionary(bad_pickle)

    sd = SequenceData([str(source)], cache_directory_path=str(cache_dir))
    sd.index()
    assert sd.get("ENST00000001.3") == "ACGT"
    rebuilt = Path(sd.fasta_dictionary_index_paths[0])
    assert rebuilt.name.endswith(FASTA_INDEX_SUFFIX)
    assert load_fasta_dictionary(rebuilt) == {"ENST00000001.3": "ACGT"}


def test_remote_long_filename_cache_publishes_atomically(tmp_path):
    cache_dir = tmp_path / "cache"
    fasta = cache_dir / ("a" * 200 + ".fa")
    cache_dir.mkdir()
    fasta.write_text(">t\nACGT\n")
    url = "https://example.test/" + fasta.name

    cache = FastaDictionaryCache(cache_dir)
    saved = cache.save({"t": "ACGT"}, str(fasta), source=url)
    assert len(Path(saved).name.encode("utf-8")) <= 180
    assert load_fasta_dictionary(saved) == {"t": "ACGT"}
    assert cache.index_path(str(fasta), source=url) == saved
    assert cache.index_files(str(fasta), source=url) == [saved]


def test_save_and_helpers_contract(tmp_path):
    assert is_fasta_index_filename("genes.fa.seq.sqlite")
    assert is_fasta_index_filename("genes.fa.json.gz")
    assert is_fasta_index_filename("genes.fa.pickle")
    assert not is_fasta_index_filename("genes.fa")

    target_json = tmp_path / "nested" / ("out" + LEGACY_JSON_FASTA_INDEX_SUFFIX)
    save_fasta_dictionary({"a": "ACGT"}, target_json)
    assert load_fasta_dictionary(target_json) == {"a": "ACGT"}

    target_sqlite = tmp_path / "nested" / ("out" + FASTA_INDEX_SUFFIX)
    save_fasta_dictionary({"a": "ACGT"}, target_sqlite)
    assert load_fasta_dictionary(target_sqlite) == {"a": "ACGT"}

    with pytest.raises(datacache.FileValidationError):
        save_fasta_dictionary({"a": 123}, target_json)
    with pytest.raises(datacache.FileValidationError):
        save_fasta_dictionary({"a": 123}, target_sqlite)

    fasta = tmp_path / "v.fa"
    fasta.write_text(">ENST00000001.2\nACGT\n")
    assert cached_dictionary_lost_versions(str(fasta), {"ENST00000001": "ACGT"}) is True
    assert cached_dictionary_lost_versions(str(fasta), {"ENST00000001.2": "ACGT"}) is False


def test_genome_inspect_and_delete_use_json_fasta_cache(tmp_path):
    source = tmp_path / "transcripts.fa"
    source.write_text(">t1\nACGT\n")
    cache_dir = tmp_path / "cache"
    genome = Genome(
        "synthetic",
        "json-cache",
        transcript_fasta_paths_or_urls=[str(source)],
        cache_directory_path=str(cache_dir),
    )
    assert genome.annotation_status() == "not indexed"
    genome.index()
    assert genome.annotation_status() == "indexed"
    report = genome.inspect_data()
    assert report["files"]["transcript_fasta_1_index"].path.endswith(FASTA_INDEX_SUFFIX)
    assert report["files"]["transcript_fasta_1_index"].status == "available"
    assert genome.transcript_sequence("t1") == "ACGT"

    deleted = genome.delete_index_files()
    assert len(deleted) == 1
    assert deleted[0][0].endswith(FASTA_INDEX_SUFFIX)
    assert genome.annotation_status() == "not indexed"


def test_pre_fix_index_cannot_hide_a_late_pipe_identifier(tmp_path):
    path = tmp_path / "source.fa"
    path.write_text(">one\nAAA\n>sp|ID|ENTRY\nCCC\n")
    cache = FastaDictionaryCache(tmp_path)
    index = Path(cache.legacy_json_target_path(str(path)))
    old = {"format": FASTA_INDEX_FORMAT, "version": 1, "sequences": {"one": "AAA", "sp": "CCC"}}
    index.write_bytes(gzip.compress(json.dumps(old).encode()))
    data = SequenceData([str(path)])
    assert data.fasta_dictionary == {"one": "AAA", "sp|ID|ENTRY": "CCC"}
    data.close()


def test_failed_parse_does_not_cache_a_partial_dictionary(tmp_path):
    path = tmp_path / "conflict.fa"
    path.write_text(">same\nAAA\n>same\nCCC\n")
    data = SequenceData([str(path)])
    for _ in range(2):
        with pytest.raises(ValueError, match="same"):
            data.get("same")
