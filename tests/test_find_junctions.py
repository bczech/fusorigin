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


def test_chain_reads_with_slightly_different_segments_cluster(tmp_path):
    from conftest import segment, write_bam2
    reads = []
    for i, (s, n) in enumerate(((3_009_800, 1449), (3_010_100, 1451), (3_009_950, 1452))):
        reads += [segment(f"c{i}", 0, 148_000, f"2000M{n + 2000}S",
                          sa=f"chr1,{s + 1},+,2000S{n}M2000S,60,0;chr2,450001,+,{2000 + n}S2000M,60,0;"),
                  segment(f"c{i}", 1, 450_000, f"{2000 + n}S2000M", supp=True,
                          sa=f"chr1,148001,+,2000M{n + 2000}S,60,0;chr1,{s + 1},+,2000S{n}M2000S,60,0;")]
    res = find_junctions(write_bam2(tmp_path / "c.bam", reads), ("chr1", 100_000, 200_000), ("chr2", 400_000, 500_000))
    assert res["reads"] == 0 and res["chain_reads"] == 3
