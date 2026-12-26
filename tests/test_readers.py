from fusorigin.calls import read_ctat, read_generic, read_pbfusion


def test_read_generic_min_reads(tmp_path):
    p = tmp_path / "calls.tsv"
    p.write_text("id\tgenes\tchr1\tpos1\tchr2\tpos2\treads\n"
                 "f1\tA,B\tchr1\t100\tchr2\t200\tr1,r2,r3\n"
                 "f2\tC,D\tchr3\t100\tchr4\t200\tr4,r5\n")
    calls = read_generic(str(p))
    assert [c.id for c in calls] == ["f1"]
    assert calls[0].callers == {"generic"} and calls[0].rc == 3


def test_read_ctat(tmp_path):
    p = tmp_path / "ctat.tsv"
    p.write_text("#FusionName\tLeftGene\tLeftBreakpoint\tRightGene\tRightBreakpoint\tLR_accessions\n"
                 "A--B\tA^ENSG1\tchr1:1000:+\tB^ENSG2\tchr5:5000:-\tr1,r2,r3\n"
                 "C--D\tC^ENSG3\tchrUn_x:1:+\tD^ENSG4\tchr5:1:+\tr1,r2,r3\n")
    calls = read_ctat(str(p))
    assert len(calls) == 1
    c = calls[0]
    assert (c.genes, c.chr1, c.pos1, c.chr2, c.pos2) == ("A,B", "chr1", 1000, "chr5", 5000)


def test_read_pbfusion_skips_low_and_non_fusion(tmp_path):
    def row(cl, conf, gid):
        return "\t".join(["chr1", "100", "101", "chr2", "500", "501", gid, conf, ".", ".",
                          f"CL={cl};GN=A,B", "RN=r1,r2,r3"]) + "\n"
    p = tmp_path / "pb.bed"
    p.write_text("#header\n" + row("FUSION", "HIGH", "BP1") + row("FUSION", "LOW", "BP2") + row("READTHROUGH", "HIGH", "BP3"))
    assert [c.id for c in read_pbfusion(str(p))] == ["BP1"]
    assert {c.id for c in read_pbfusion(str(p), drop_low=False)} == {"BP1", "BP2"}


def test_read_ctat_skips_blank_lines(tmp_path):
    p = tmp_path / "c.tsv"
    p.write_text("#FusionName\tLeftGene\tLeftBreakpoint\tRightGene\tRightBreakpoint\tLR_accessions\n"
                 "A--B\tA^x\tchr1:100:+\tB^y\tchr2:500:+\tr1,r2,r3\n\n")
    assert len(read_ctat(str(p))) == 1
