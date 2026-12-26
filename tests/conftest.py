import pysam
import pytest


def make_aln(ref_id, pos, cigar, reverse=False, sa=None, header=None):
    hdr = header or pysam.AlignmentHeader.from_dict({"SQ": [{"SN": "chr1", "LN": 10_000_000}, {"SN": "chr2", "LN": 10_000_000}]})
    a = pysam.AlignedSegment(hdr)
    a.query_name = "r"
    a.reference_id = ref_id
    a.reference_start = pos
    a.cigarstring = cigar
    n = sum(k for op, k in a.cigartuples if op in (0, 1, 4, 7, 8))
    a.query_sequence = "A" * n
    a.is_reverse = reverse
    a.mapping_quality = 60
    if sa:
        a.set_tag("SA", sa)
    return a


@pytest.fixture
def aln():
    return make_aln


HDR2 = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 5_000_000}, {"SN": "chr2", "LN": 5_000_000}]}


def segment(name, ref, pos, cigar, supp=False, sa=None):
    a = pysam.AlignedSegment(pysam.AlignmentHeader.from_dict(HDR2))
    a.query_name, a.reference_id, a.reference_start, a.cigarstring = name, ref, pos, cigar
    a.query_sequence = "A" * sum(k for op, k in a.cigartuples if op in (0, 1, 4, 7, 8))
    a.mapping_quality, a.is_supplementary = 60, supp
    if sa:
        a.set_tag("SA", sa)
    return a


def split_read(name, a_end, b_start):
    """Read covering chr1 up to a_end, then chr2 from b_start (both forward)."""
    return [segment(name, 0, a_end - 2000, "2000M2000S", sa=f"chr2,{b_start + 1},+,2000S2000M,60,0;"),
            segment(name, 1, b_start, "2000S2000M", supp=True, sa=f"chr1,{a_end - 1999},+,2000M2000S,60,0;")]


def write_bam2(path, reads):
    with pysam.AlignmentFile(str(path), "wb", header=HDR2) as out:
        for a in sorted(reads, key=lambda a: (a.reference_id, a.reference_start)):
            out.write(a)
    pysam.index(str(path))
    return pysam.AlignmentFile(str(path))
