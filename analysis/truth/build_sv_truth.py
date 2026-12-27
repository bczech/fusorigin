"""Build hcc1395_sv_hc.tsv from Talsania et al. 2022 Additional file 4 (Table S4), flagging Table S5 validations.
Usage: python3 -I build_sv_truth.py analysis/truth"""
import os
import sys

ROOT = sys.argv[1]
X = os.path.join(ROOT, "raw", "talsania2022", "epmc_supp", "x")


def rows(path):
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            r = line.rstrip("\n").split("\t")
            if len(r) >= 7 and r[1].startswith("chr"):
                yield dict(zip([h.strip() for h in hdr], r))


validation = {r["SV_id"]: r["Validation_type"] for r in rows(os.path.join(X, "MOESM5_tsv", "Table_S5.tsv"))}
cols = ["chr1", "pos1", "chr2", "pos2", "svtype", "build", "sv_id", "strands", "sv_size_or_distance",
        "n_replicates", "pacbio", "nanopore", "hic", "illumina", "10x", "validation_tableS5"]
out = os.path.join(ROOT, "hcc1395_sv_hc.tsv")
n = nval = 0
with open(out, "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in rows(os.path.join(X, "MOESM4_tsv", "Table_S4.tsv")):
        sid = r["SV_id"]
        v = validation.get(sid, "NA")
        nval += v != "NA"
        rec = [r["Chrom1"], r["Pos1"], r["Chrom2"], r["Pos2"], r["SV_type"], "GRCh38", sid, sid.rsplit("_", 1)[1],
               r["SV_Size or breakpoints distance"], r["# Replicates called"], r["Called by Pacbio"], r["Called by Nanopore"],
               r["Called by HiC"], r["Called by Illumina"], r["Called by 10X"], v]
        fh.write("\t".join(rec) + "\n")
        n += 1
print(f"{out}\t{n} SVs\t{nval} with Table S5 validation\t{len(validation)} SVs in S5")
