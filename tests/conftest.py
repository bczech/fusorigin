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
