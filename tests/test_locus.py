from pyensembl.locus import Locus
from pyensembl.exon import Exon
from pyensembl.normalization import normalize_chromosome

from pytest import raises as assert_raises


def test_normalize_chromosome():
    assert normalize_chromosome("X") == "X"
    assert normalize_chromosome("chrX") == "chrX"

    assert normalize_chromosome("x") == "X"
    assert normalize_chromosome("chrx") == "chrX"

    assert normalize_chromosome(1) == "1"
    assert normalize_chromosome("1") == "1"
    assert normalize_chromosome("chr1") == "chr1"

    assert normalize_chromosome("chrM") == "chrM"
    assert normalize_chromosome("chrMT") == "chrMT"
    assert normalize_chromosome("M") == "M"
    assert normalize_chromosome("MT") == "MT"
    assert normalize_chromosome("m") == "M"
    assert normalize_chromosome("chrm") == "chrM"
    assert normalize_chromosome("mt") == "MT"
    assert normalize_chromosome("chrmt") == "chrMT"

    with assert_raises(TypeError):
        normalize_chromosome({"a": "b"})

    with assert_raises(TypeError):
        normalize_chromosome([])

    with assert_raises(TypeError):
        normalize_chromosome(None)

    with assert_raises(ValueError):
        normalize_chromosome("")

    with assert_raises(ValueError):
        normalize_chromosome(0)


def test_locus_rejects_non_positive_coordinates():
    """Locus enforces one-based positive start and end coordinates (#566)."""
    for start, end in [(0, 1), (1, 0), (-1, 2), (-6, -1), (-1, 0)]:
        with assert_raises(ValueError):
            Locus("1", start, end, "+")


def test_locus_overlaps():
    locus = Locus("1", 10, 20, "+")
    assert bool(locus) is True
    assert bool(Exon("E1", "1", 10, 10, "+", "G", "GID")) is True
    assert locus.overlaps("1", 10, 20, "+")
    assert locus.overlaps("1", 10, 20)
    assert locus.overlaps("1", 5, 30)
    assert locus.overlaps("1", 15, 16)
    assert locus.overlaps("1", 15, 30)
    assert locus.overlaps("1", 5, 15)
    assert locus.overlaps("1", 10, 10)
    assert locus.overlaps("1", 20, 20)
    # before start
    assert not locus.overlaps(1, 9, 9)
    # after end
    assert not locus.overlaps(21, 30, 30)
    # wrong contig
    assert not locus.overlaps("2", 10, 20)
    # wrong strand
    assert not locus.overlaps("1", 10, 20, "-")


def test_locus_contains():
    locus = Locus("1", 10, 20, "+")
    assert locus.contains("1", 10, 20, "+")
    assert locus.contains("1", 10, 20)
    assert locus.contains("1", 15, 16)
    assert locus.contains("1", 10, 10)
    assert locus.contains("1", 20, 20)

    # before start and after end
    assert not locus.contains("1", 5, 30)

    # before start
    assert not locus.contains("1", 1, 9)
    assert not locus.contains("1", 5, 15)

    # after end
    assert not locus.contains("1", 21, 30)
    assert not locus.contains("1", 15, 30)

    # wrong contig
    assert not locus.contains("2", 10, 20)

    # wrong strand
    assert not locus.contains("1", 10, 20, "-")


def test_position_offset():
    forward_locus = Locus("1", 10, 20, "+")
    assert forward_locus.offset(10) == 0
    assert forward_locus.offset(15) == 5
    assert forward_locus.offset(19) == 9
    assert forward_locus.offset(20) == 10

    negative_locus = Locus("1", 10, 20, "-")
    assert negative_locus.offset(10) == 10
    assert negative_locus.offset(15) == 5
    assert negative_locus.offset(19) == 1
    assert negative_locus.offset(20) == 0

    # don't allow negative offsets
    with assert_raises(ValueError):
        forward_locus.offset(9)

    # don't allow negative offsets
    with assert_raises(ValueError):
        negative_locus.offset(9)

    # don't allow offset past the end of the locus
    with assert_raises(ValueError):
        forward_locus.offset(21)

    # don't allow offset past the end of the locus
    with assert_raises(ValueError):
        negative_locus.offset(21)


def test_range_offset():
    forward_locus = Locus("1", 10, 20, "+")
    assert forward_locus.offset_range(10, 20) == (0, 10)
    assert forward_locus.offset_range(11, 14) == (1, 4)
    assert forward_locus.offset_range(20, 20) == (10, 10)

    negative_locus = Locus("1", 10, 20, "-")
    assert negative_locus.offset_range(10, 20) == (0, 10)
    assert negative_locus.offset_range(11, 14) == (6, 9)
    assert negative_locus.offset_range(20, 20) == (0, 0)

    # start shouldn't be larger than end
    with assert_raises(ValueError):
        forward_locus.offset_range(21, 20)

    # start shouldn't be larger than end
    with assert_raises(ValueError):
        negative_locus.offset_range(21, 20)

    # don't allow negative offsets
    with assert_raises(ValueError):
        forward_locus.offset_range(9, 10)

    # don't allow negative offsets
    with assert_raises(ValueError):
        forward_locus.offset_range(9, 10)

    # don't allow negative offsets
    with assert_raises(ValueError):
        negative_locus.offset_range(9, 10)


def test_locus_distance():
    locus_chr1_10_20_pos = Locus("1", 10, 20, "+")
    locus_chr1_21_25_pos = Locus("1", 21, 25, "+")
    locus_chr2_21_25_pos = Locus("2", 21, 25, "+")
    locus_chr1_21_25_neg = Locus("1", 21, 25, "-")
    assert locus_chr1_10_20_pos.distance_to_locus(locus_chr1_21_25_pos) == 1
    assert locus_chr1_21_25_pos.distance_to_locus(locus_chr1_10_20_pos) == 1
    inf = float("inf")
    assert locus_chr1_10_20_pos.distance_to_locus(locus_chr2_21_25_pos) == inf
    assert locus_chr1_10_20_pos.distance_to_locus(locus_chr1_21_25_neg) == inf

    # ignore_strand=True treats opposite-strand loci on the same contig as
    # measurable, but still returns inf across contigs.
    assert (
        locus_chr1_10_20_pos.distance_to_locus(locus_chr1_21_25_neg, ignore_strand=True)
        == 1
    )
    assert (
        locus_chr1_10_20_pos.distance_to_locus(locus_chr2_21_25_pos, ignore_strand=True)
        == inf
    )


def test_locus_overlap_length():
    locus = Locus("1", 10, 20, "+")
    # full containment
    assert locus.overlap_length(Locus("1", 10, 20, "+")) == 11
    # partial overlap (positions 15..20)
    assert locus.overlap_length(Locus("1", 15, 30, "+")) == 6
    # locus fully contains other
    assert locus.overlap_length(Locus("1", 12, 15, "+")) == 4
    # single-base overlap at the boundary
    assert locus.overlap_length(Locus("1", 20, 25, "+")) == 1
    # adjacent but non-overlapping
    assert locus.overlap_length(Locus("1", 21, 30, "+")) == 0
    # different contig
    assert locus.overlap_length(Locus("2", 10, 20, "+")) == 0
    # opposite strand: 0 by default, full overlap with ignore_strand=True
    other_neg = Locus("1", 10, 20, "-")
    assert locus.overlap_length(other_neg) == 0
    assert locus.overlap_length(other_neg, ignore_strand=True) == 11


def test_locus_intersect():
    a = Locus("1", 10, 20, "+")
    # full overlap (other contained in a)
    eq_result = a.intersect(Locus("1", 12, 15, "+"))
    assert eq_result == Locus("1", 12, 15, "+")
    # partial overlap (right tail of a)
    assert a.intersect(Locus("1", 15, 30, "+")) == Locus("1", 15, 20, "+")
    # partial overlap (left tail of a)
    assert a.intersect(Locus("1", 1, 15, "+")) == Locus("1", 10, 15, "+")
    # single-base boundary overlap
    assert a.intersect(Locus("1", 20, 30, "+")) == Locus("1", 20, 20, "+")
    # adjacent, non-overlapping
    assert a.intersect(Locus("1", 21, 30, "+")) is None
    # different contig
    assert a.intersect(Locus("2", 10, 20, "+")) is None
    # opposite strand: None by default, accepts when ignore_strand=True
    other_neg = Locus("1", 12, 18, "-")
    assert a.intersect(other_neg) is None
    assert a.intersect(other_neg, ignore_strand=True) == Locus("1", 12, 18, "+")


def test_locus_comparison_with_non_locus_raises_type_error_not_attribute_error():
    """Regression test: __eq__/__lt__/__gt__ built their TypeError message with
    the mangled name ``other.__class`` instead of ``other.__class__``, so
    comparing a Locus with any non-Locus object raised AttributeError before
    the intended TypeError was ever constructed.
    """
    locus = Locus("1", 10, 20, "+")

    with assert_raises(TypeError) as exc_info:
        locus == None  # noqa: E711
    assert "NoneType" in str(exc_info.value)

    with assert_raises(TypeError):
        locus < None

    with assert_raises(TypeError):
        locus > None

    with assert_raises(TypeError):
        locus == 42


def test_exon_comparison_with_non_exon_raises_type_error_not_attribute_error():
    """Regression test: Exon.__eq__ built its TypeError message with the
    mangled name ``other.__class`` instead of ``other.__class__``, so
    comparing an Exon with any non-Exon object raised AttributeError before
    the intended TypeError was ever constructed.
    """
    exon = Exon(
        exon_id="ENSE00001",
        contig="1",
        start=10,
        end=20,
        strand="+",
        gene_name="TEST",
        gene_id="ENSG00000000001",
    )

    with assert_raises(TypeError) as exc_info:
        exon == None  # noqa: E711
    assert "NoneType" in str(exc_info.value)

    with assert_raises(TypeError):
        exon == "not an exon"
