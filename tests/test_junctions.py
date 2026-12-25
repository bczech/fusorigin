from fusorigin.junctions import junction_end, junction_type, parse_cigar, query_span, sa_segments


def test_query_span_forward_and_reverse(aln):
    assert query_span(aln(0, 100, "100S900M")) == (100, 1000)
    # reverse strand: clip at the alignment start is the read end
    assert query_span(aln(0, 100, "100S900M", reverse=True)) == (0, 900)
    assert query_span(aln(0, 100, "900M100H")) == (0, 900)


def test_junction_end(aln):
    a = aln(0, 1000, "500M500S")
    assert junction_end(a, leaving=True) == 1500
    assert junction_end(a, leaving=False) == 1000
    r = aln(0, 1000, "500M500S", reverse=True)
    assert junction_end(r, leaving=True) == 1000


def test_parse_cigar_and_sa_segments(aln):
    assert parse_cigar("10S20M3D5M") == [("S", 10), ("M", 20), ("D", 3), ("M", 5)]
    a = aln(0, 1000, "500M500S", sa="chr2,5001,+,500S500M,60,0;")
    segs = sa_segments(a)
    assert segs == [(0, 500, "chr1", 1000, 1500), (500, 1000, "chr2", 5000, 5500)]


def test_junction_type():
    base = {"reads": 0, "deletion_reads": 0, "insert": None, "chain_reads": 0}
    assert junction_type(dict(base, reads=5, insert=10)) == "direct"
    assert junction_type(dict(base, reads=5, insert=300)) == "insertion"
    assert junction_type(dict(base, reads=4, deletion_reads=4, insert=0)) == "deletion"
    assert junction_type(dict(base, chain_reads=6)) == "chain"
    assert junction_type(base) == "none"
