from fusorigin.germline import PopulationSVs, SegDups


def test_population_and_segdups(tmp_path):
    vcf = tmp_path / "pop.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
                   "chr14\t24001948\t.\tN\t<DEL>\t.\t.\tSVTYPE=DEL;SVLEN=-2015\tGT\t0|1\t1|1\n"
                   "chr1\t1000\t.\tN\t<INS>\t.\t.\tSVTYPE=INS;SVLEN=5000\tGT\t0|0\t0|1\n")
    pop = PopulationSVs([str(vcf)])
    assert pop.match("chr14", 24003963, 24001948) == "DEL:2015:0.750"
    assert pop.match("chr1", 1100, 6050).startswith("INS:5000")  # tandem duplication seen as insertion
    assert pop.match("chr14", 24003963, 24101948) is None
    sd = tmp_path / "sd.txt"
    sd.write_text("585\tchr15\t34500000\t34600000\tchr15:34400000\t0\t+\tchr15\t34400000\t34500000\n")
    s = SegDups(str(sd))
    assert s.status("chr15", 34560837, "chr15", 34454188) == "paralog_pair"
    assert s.status("chr15", 34560837, "chr2", 100) == "segdup"
    assert s.status("chr3", 1, "chr2", 100) is None
