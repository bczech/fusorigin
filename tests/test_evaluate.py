from conftest import segment, split_read, write_bam2

from fusorigin.calls import Fusion
from fusorigin.junctions import find_junctions
from fusorigin.origin import evaluate
from fusorigin.phasing import PhasedSNPs


class NoGenes:
    def genes_at(self, chrom, pos, tol=10):
        return []


FUS = Fusion("f", "X,Y", "chr1", 150_000, "chr2", 450_000, {"q1", "q2", "q3"}, {"generic"})


def depth_reads(prefix, n):
    return [segment(f"{prefix}{i}", r, p - 1000, "3000M") for i in range(n) for r, p in ((0, 150_000), (1, 450_000))]


def run(tmp_path, tumour_reads, normal_reads):
    t = write_bam2(tmp_path / "t.bam", tumour_reads)
    n = write_bam2(tmp_path / "n.bam", normal_reads) if normal_reads is not None else None
    return evaluate(FUS, {}, t, n, NoGenes(), PhasedSNPs(None))


def test_unrelated_normal_junction_does_not_make_germline(tmp_path):
    tumour = [x for i in range(4) for x in split_read(f"t{i}", 150_000, 450_000)]
    normal = [x for i in range(2) for x in split_read(f"n{i}", 100_000, 480_000)] + depth_reads("d", 10)
    row = run(tmp_path, tumour, normal)
    assert (row["dna_type"], row["normal_reads"], row["origin"]) == ("direct", 0, "somatic")


def test_normal_junction_at_tumour_breakpoints_is_germline(tmp_path):
    tumour = [x for i in range(4) for x in split_read(f"t{i}", 150_000, 450_000)]
    normal = [x for i in range(2) for x in split_read(f"n{i}", 150_010, 450_010)] + depth_reads("d", 10)
    assert run(tmp_path, tumour, normal)["origin"] == "germline"


def test_uncovered_normal_is_not_somatic(tmp_path):
    tumour = [x for i in range(4) for x in split_read(f"t{i}", 150_000, 450_000)]
    row = run(tmp_path, tumour, depth_reads("d", 2))
    assert (row["origin"], row["class"], row["flags"]) == ("unknown", "dna_supported", "low_normal_depth")


def test_weak_cluster_leaves_no_breakpoint(tmp_path):
    row = run(tmp_path, split_read("w", 150_000, 450_000), None)
    assert (row["dna_type"], row["dna_bp_A"], row["flags"]) == ("none", None, "weak_dna")


def test_orientation(tmp_path):
    # deletion chr1:1,050,000-1,052,000 between two windows that overlap it
    reads = [segment(f"d{i}", 0, 1_045_000, "5000M2000D5000M") for i in range(3)]
    bam = write_bam2(tmp_path / "d.bam", reads)
    win_a, win_b = ("chr1", 1_000_000, 1_100_000), ("chr1", 1_000_000, 1_100_000)
    assert find_junctions(bam, win_a, win_b, ("right", "left"))["reads"] == 3
    assert find_junctions(bam, win_a, win_b, ("left", "right"))["reads"] == 3  # the swapped reading also fits
    assert find_junctions(bam, win_a, win_b, ("right", "right"))["reads"] == 0


def test_junction_in_other_orientation_is_flagged(tmp_path):
    tumour = [x for i in range(3) for x in split_read(f"t{i}", 150_000, 450_000)]
    t = write_bam2(tmp_path / "t.bam", tumour)
    rna = {f"q{i}": [segment(f"q{i}", 0, 150_000, "500M500S"), segment(f"q{i}", 1, 449_500, "500S500M")] for i in range(1, 4)}
    row = evaluate(FUS, rna, t, None, NoGenes(), PhasedSNPs(None))
    assert (row["dna_type"], row["flags"]) == ("none", "other_orientation_junction:3")
