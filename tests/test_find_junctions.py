import pysam

from fusorigin.junctions import find_junctions


def write_bam(path, reads):
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 100_000}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for a in sorted(reads, key=lambda a: a.reference_start):
            out.write(a)
    pysam.index(str(path))
    return pysam.AlignmentFile(str(path))


def tandem_dup_read(name, start, hdr):
    """Read through a tandem duplication: chr1:start-13000, then again from chr1:5000."""
    prim = pysam.AlignedSegment(hdr)
    supp = pysam.AlignedSegment(hdr)
    n = 13000 - start
    for a, pos, cigar in ((prim, start, f"{n}M3000S"), (supp, 5000, f"{n}S3000M")):
        a.query_name = name
        a.reference_id = 0
        a.reference_start = pos
        a.cigarstring = cigar
        a.query_sequence = "A" * (n + 3000)
        a.mapping_quality = 60
    supp.is_supplementary = True
    prim.set_tag("SA", f"chr1,5001,+,{n}S3000M,60,0;")
    supp.set_tag("SA", f"chr1,{start + 1},+,{n}M3000S,60,0;")
    return [prim, supp]


def test_tandem_duplication_segments_close_on_reference(tmp_path):
    hdr = pysam.AlignmentHeader.from_dict({"SQ": [{"SN": "chr1", "LN": 100_000}]})
    # primary alignments start 0.1-2 kb before the duplicated copy; all reads must count
    reads = [a for i, s in enumerate((3000, 4500, 4900)) for a in tandem_dup_read(f"r{i}", s, hdr)]
    bam = write_bam(tmp_path / "t.bam", reads)
    res = find_junctions(bam, ("chr1", 4000, 6000), ("chr1", 12000, 14000))
    assert res["reads"] == 3
    assert (res["bp_a"], res["bp_b"]) == (5000, 13000)
