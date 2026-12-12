"""Unit tests for pyensembl.fasta."""

import gzip
import logging

import pytest

from pyensembl.fasta import (
    FastaParser,
    _parse_header_id,
    first_fasta_id,
    parse_fasta_dictionary,
)


def test_parse_header_id_validates_bytes_and_empty_line():
    with pytest.raises(TypeError, match="Expected header line to be of type"):
        _parse_header_id(">ENSP00000123456.1")
    with pytest.raises(ValueError, match="No identifier on FASTA line"):
        _parse_header_id(b">")
    with pytest.raises(ValueError, match="No identifier on FASTA line"):
        _parse_header_id(b"")
    assert _parse_header_id(b"> leading-space") == ""
    assert _parse_header_id(b">|pipe-first") == ""


def test_fasta_parser_ensembl_quirks(tmp_path, caplog):
    fasta = tmp_path / "quirks.fa"
    fasta.write_text(
        "pre-header noise line\n"
        "; semicolon comment before first record\n"
        ">ENSP000001.2 pep:protein_coding\n"
        "; comment inside sequence\n"
        "MSEQ\n"
        "PART2\n"
        "> empty_id_leading_space\n"
        "IGNORED\n"
        ">|empty_id_pipe\n"
        "IGNORED2\n"
        ">ENSP000002.1\n"
        ">ENSP000003.4|ENST000003.1|GENE\n"
        "MFINAL\n"
    )
    with caplog.at_level(logging.WARNING, logger="pyensembl.fasta"):
        parsed = parse_fasta_dictionary(str(fasta))

    assert parsed == {
        "ENSP000001.2": "MSEQPART2",
        "ENSP000003.4": "MFINAL",
    }
    messages = [record.getMessage() for record in caplog.records]
    assert any("Unable to parse ID from header line" in m for m in messages)
    assert any("No sequence data for 'ENSP000002.1'" in m for m in messages)


def test_fasta_parser_bare_gt_raises_no_identifier(tmp_path):
    fasta = tmp_path / "empty_gt.fa"
    fasta.write_text(">\nACGT\n")
    with pytest.raises(ValueError, match="No identifier on FASTA line"):
        parse_fasta_dictionary(str(fasta))

    fasta_spaces = tmp_path / "spaces_gt.fa"
    fasta_spaces.write_text(">   \nACGT\n")
    with pytest.raises(ValueError, match="No identifier on FASTA line"):
        parse_fasta_dictionary(str(fasta_spaces))


@pytest.mark.parametrize("suffix", [".fa", ".fa.gz", ".fa.gzip"])
def test_fasta_parser_and_first_fasta_id_plain_and_gzipped(tmp_path, suffix):
    content = b">ENSP00000493376.2|ENST00000641515.2|GENE\nMSEQ\n>ENSP00000999999.1 desc\nMNEXT\n"
    path = tmp_path / ("proteins" + suffix)
    if suffix.endswith(("gz", "gzip")):
        path.write_bytes(gzip.compress(content))
    else:
        path.write_bytes(content)

    assert first_fasta_id(str(path)) == "ENSP00000493376.2"
    assert FastaParser().read_file(str(path)) == {
        "ENSP00000493376.2": "MSEQ",
        "ENSP00000999999.1": "MNEXT",
    }


def test_first_fasta_id_empty_file_returns_none(tmp_path):
    empty = tmp_path / "empty.fa"
    empty.write_text("")
    assert first_fasta_id(str(empty)) is None


def test_reusing_parser_and_interleaving_iterators_keeps_files_separate(tmp_path):
    a, b, empty = (tmp_path / name for name in ("a.fa", "b.fa", "empty.fa"))
    a.write_text(">one\nAAA\n>two\nTTT\n")
    b.write_text(">three\nCCC\n")
    empty.write_text("")
    parser = FastaParser()
    assert parser.read_file(str(a)) == {"one": "AAA", "two": "TTT"}
    assert parser.read_file(str(empty)) == {}
    records = parser.iterate_over_file(str(a))
    assert next(records) == ("one", "AAA")
    assert parser.read_file(str(b)) == {"three": "CCC"}
    assert list(records) == [("two", "TTT")]


def test_conflicting_fasta_ids_fail_without_hiding_rows_from_iterator(tmp_path):
    path = str(tmp_path / "same.fa")
    (tmp_path / "same.fa").write_text(">same first\nAAA\n>same second\nCCC\n")
    assert list(FastaParser().iterate_over_file(path)) == [("same", "AAA"), ("same", "CCC")]
    with pytest.raises(ValueError, match=r"same.*same\.fa"):
        parse_fasta_dictionary(path)
    (tmp_path / "same.fa").write_text(">same\nAAA\n>same\nAAA\n")
    assert parse_fasta_dictionary(path) == {"same": "AAA"}


def test_non_gencode_pipe_identifiers_survive_both_readers(tmp_path):
    path = tmp_path / "pipe.fa"
    path.write_text(">sp|ID1|ENTRY1 first\nAAA\n>sp|ID2|ENTRY2 second\nCCC\n")
    expected = {"sp|ID1|ENTRY1": "AAA", "sp|ID2|ENTRY2": "CCC"}
    assert first_fasta_id(str(path)) == "sp|ID1|ENTRY1"
    assert list(FastaParser().iterate_over_file(str(path))) == list(expected.items())
    assert parse_fasta_dictionary(str(path)) == expected
    assert _parse_header_id(b">ENSMUST000001.3|ENSMUSG000012.4|other") == "ENSMUST000001.3"
    assert _parse_header_id(b">ENST000001.3|custom|label") == "ENST000001.3|custom|label"
