#!/usr/bin/env python3
# Compare fusorigin output on simulated data with the truth table.
# Usage: eval_sim.py design_dir results_dir out.tsv
import csv
import gzip
import os
import sys
from collections import Counter, defaultdict

design, res, out = sys.argv[1:4]
TOL = 20


def rows(path):
    with open(path) as fh:
        return list(csv.DictReader((x for x in fh if not x.startswith("#")), delimiter="\t"))


truth = {r["event"]: r for r in rows(f"{design}/truth.tsv")}
snp_truth = {}
with open(f"{design}/snps_truth.tsv") as fh:
    for line in fh:
        c, p, ref, alt, h = line.split()
        snp_truth[(c, int(p))] = (alt, int(h))


def ps_parity(vcf):
    """Phase set -> 0 if VCF haplotype 1 is truth haplotype 0, else 1 (majority over its SNPs)."""
    votes = defaultdict(Counter)
    with gzip.open(vcf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            keys, vals = f[8].split(":"), f[9].split(":")
            s = dict(zip(keys, vals, strict=False))
            gt, ps = s.get("GT", ""), s.get("PS", ".")
            if "|" not in gt or ps in (".", "") or (f[0], int(f[1]) - 1) not in snp_truth:
                continue
            alt, h = snp_truth[(f[0], int(f[1]) - 1)]
            if f[4] != alt:
                continue
            hap_alt = 0 if gt.split("|")[0] == "1" else 1
            votes[ps][hap_alt ^ h] += 1
    return {ps: c.most_common(1)[0][0] for ps, c in votes.items()}


def hap_ok(call, parity, true_h):
    if not call or call == "NA":
        return None
    ps, h = call.split(":")[0], int(call.split(":")[1].split("(")[0])
    if ps not in parity:
        return None
    return ((h - 1) ^ parity[ps]) == int(true_h)


EXPECT = {"somatic": "somatic_sv", "germline": "germline_sv"}
out_rows = []
for fn in sorted(os.listdir(res)):
    if not fn.endswith(".tsv") or "_d" not in fn:
        continue
    tech, depth = fn[:-4].split("_d")
    parity = ps_parity(f"{res}/{tech}.phased.vcf.gz")
    for r in rows(f"{res}/{fn}"):
        t = truth[r["id"]]
        found = r["dna_type"] != "none"
        if found and r["dna_type"] != "chain":
            dA, dB = int(r["dna_bp_A"]) - int(t["bp_A"]), int(r["dna_bp_B"]) - int(t["bp_B"])
            at_truth = abs(dA) <= TOL and abs(dB) <= TOL
        else:
            dA = dB = ""
            at_truth = found
        out_rows.append({
            "tech": tech, "depth": depth, "event": r["id"], "type": t["type"], "origin_truth": t["origin"], "segdup": t["segdup"],
            "dna_type": r["dna_type"], "dna_reads": r["dna_reads"], "found": int(found), "at_truth": int(at_truth),
            "off_A": dA, "off_B": dB, "insert_truth": t["insert_bp"], "insert_bp": r["insert_bp"], "class": r["class"],
            "origin_ok": "" if not at_truth or t["origin"] == "none" else int(r["class"] == EXPECT[t["origin"]]),
            "normal_reads": r["normal_reads"], "normal_depth": r["normal_depth"], "flags": r["flags"],
            "dna_hap_A_ok": hap_ok(r["dna_hap_A"], parity, t["hap_A"]), "dna_hap_B_ok": hap_ok(r["dna_hap_B"], parity, t["hap_B"]),
            "rna_hap_A_ok": hap_ok(r["rna_hap_A"], parity, t["hap_A"]), "rna_hap_B_ok": hap_ok(r["rna_hap_B"], parity, t["hap_B"]),
        })
with open(out, "w") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out_rows[0]), delimiter="\t")
    w.writeheader()
    w.writerows(out_rows)

POS = ["translocation", "inversion", "deletion", "deletion_small", "duplication", "insertion", "chain"]
for tech in sorted({r["tech"] for r in out_rows}):
    for depth in sorted({r["depth"] for r in out_rows if r["tech"] == tech}, key=int):
        sub = [r for r in out_rows if r["tech"] == tech and r["depth"] == depth]
        print(f"== {tech} {depth}x")
        for ty in POS + ["readthrough", "rna_only", "wrong_orientation"]:
            s = [r for r in sub if r["type"] == ty]
            if not s:
                continue
            n, f, a = len(s), sum(r["found"] for r in s), sum(r["at_truth"] for r in s)
            types = Counter(r["dna_type"] for r in s)
            org = [r["origin_ok"] for r in s if r["origin_ok"] != ""]
            fl = Counter(x.split(":")[0] for r in s if r["flags"] for x in r["flags"].split(","))
            print(f"  {ty:18s} n={n:3d} found={f:3d} at_truth={a:3d} origin_ok={sum(org)}/{len(org)} types={dict(types)} flags={dict(fl)}")
        hp = [r[k] for r in sub if r["at_truth"] and r["type"] in POS for k in ("dna_hap_A_ok", "dna_hap_B_ok") if r[k] is not None]
        rh = [r[k] for r in sub if r["type"] in POS for k in ("rna_hap_A_ok", "rna_hap_B_ok") if r[k] is not None]
        print(f"  DNA haplotype correct {sum(hp)}/{len(hp)}; RNA haplotype correct {sum(rh)}/{len(rh)}")
        offs = Counter((r["off_A"], r["off_B"]) for r in sub if r["off_A"] != "")
        print("  breakpoint offsets (A,B):", offs.most_common(6))
