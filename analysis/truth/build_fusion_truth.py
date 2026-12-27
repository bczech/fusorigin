"""Build skbr3_fusions.tsv and hcc1395_fusions.tsv from downloaded sources.
Usage: python3 -I build_fusion_truth.py analysis/truth"""
import csv
import gzip
import os
import re
import sys
import xml.etree.ElementTree as ET

csv.field_size_limit(64 * 1024 * 1024)

ROOT = sys.argv[1]
RAW = os.path.join(ROOT, "raw")
COLS = ["gene5", "gene3", "source", "evidence", "chr5", "pos5", "chr3", "pos3", "build", "coord_type", "note"]
NA = "NA"

# Aliases noted only (symbols are kept as given by each source).
ALIASES = {"WDR67": "TBC1D31", "PLDN": "BLOC1S6", "KIAA1303": "RPTOR", "C15orf57": "CCDC32"}


def alias_note(g5, g3):
    out = [f"{g} = {ALIASES[g]} (current HGNC)" for g in (g5, g3) if g in ALIASES]
    return "; ".join(out)


def row(g5, g3, source, evidence, chr5=NA, pos5=NA, chr3=NA, pos3=NA, build=NA, coord_type=NA, note=""):
    notes = [n for n in (note, alias_note(g5, g3)) if n]
    return dict(gene5=g5, gene3=g3, source=source, evidence=evidence, chr5=chr5, pos5=pos5,
                chr3=chr3, pos3=pos3, build=build, coord_type=coord_type, note="; ".join(notes) or NA)


def read_tsv(path, comment=None):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        lines = [l for l in fh if not (comment and l.startswith(comment) and not l.startswith("#FusionName"))]
    lines[0] = lines[0].lstrip("#")
    return list(csv.DictReader(lines, delimiter="\t", quoting=csv.QUOTE_NONE))


def split_bp(bp):
    chrom, pos, _strand = bp.split(":")
    return chrom, pos


# ---------- CTAT-LR-fusion coordinates (GRCh38, GENCODE v22) ----------
def load_ctat_lrf(cell):
    path = os.path.join(RAW, "ctat_lrf_paper_repo", f"{cell}.ctat-LR-fusion.fusion_predictions.tsv.gz")
    best = {}
    for r in read_tsv(path):
        key = r["FusionName"]
        if not r["num_LR"]:  # short-read-only isoform rows
            continue
        n = float(r["num_LR"])
        if key not in best or n > best[key][0]:
            best[key] = (n, r["LeftBreakpoint"], r["RightBreakpoint"])
    return best


def load_starf(cell):
    path = os.path.join(RAW, "ctat_lrf_paper_repo", "Illumina_supported_fusions.tsv")
    best, lrprogs = {}, {}
    for r in read_tsv(path):
        if r["sample.starF"] == cell and r["LeftBreakpoint"] not in ("", "NA"):
            key = r["FusionName.StarF"]
            n = float(r["est_J"]) + float(r["est_S"])
            if key not in best or n > best[key][0]:
                best[key] = (n, r["LeftBreakpoint"], r["RightBreakpoint"])
        s = r["sample.starF"] if r["sample.starF"] != "NA" else r["sample.arriba"]
        if s == cell and r["LR_progs"] not in ("", "NA"):
            lrprogs[r["lex_ordered_fusion_name"]] = r["LR_progs"]
    return best, lrprogs


S3_PROG_ORDER = ["pbfusion", "JAFFAL", "fusionseeker", "LongGF"]


def load_s3(cell):
    path = os.path.join(RAW, "ctat_lrf_paper", "epmc_supp", "x", "Supplemental_Table_S3_tsv", "Table_S3-DepMap.9cellLines.fus.tsv")
    best = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            r = line.rstrip("\n").split("\t")
            if r[0] != cell or r[1] not in S3_PROG_ORDER:
                continue
            rank = (-S3_PROG_ORDER.index(r[1]), float(r[4]))
            if r[2] not in best or rank > best[r[2]][0]:
                best[r[2]] = (rank, r[1], r[3], r[4])
    return best


def coords_for(cell, g5, g3, lrf, starf, s3=None):
    key = f"{g5}--{g3}"
    if key in lrf:
        _, l, r = lrf[key]
        c5, p5 = split_bp(l)
        c3, p3 = split_bp(r)
        return dict(chr5=c5, pos5=p5, chr3=c3, pos3=p3, build="GRCh38",
                    coord_type=f"RNA fusion junction, ctat-LR-fusion top isoform ({int(lrf[key][0])} long reads)")
    if key in starf:
        _, l, r = starf[key]
        c5, p5 = split_bp(l)
        c3, p3 = split_bp(r)
        return dict(chr5=c5, pos5=p5, chr3=c3, pos3=p3, build="GRCh38",
                    coord_type="RNA fusion junction, STAR-Fusion (Illumina) top isoform")
    if s3 and key in s3:
        _, prog, bp, n = s3[key]
        l, r = bp.split("--")
        c5, p5 = l.split(":")
        c3, p3 = r.split(":")
        return dict(chr5=c5, pos5=p5, chr3=c3, pos3=p3, build="GRCh38",
                    coord_type=f"RNA fusion junction, {prog} top breakpoint ({n} reads; Supp Table S3; tool-specific +/-1 conventions)")
    return {}


def ctat_rows(cell):
    src_illum = ("CTAT-LR-fusion paper (Qin/Haas et al. 2025 Genome Res 35:967); "
                 "github.com/fusiontranscripts/LR-FusionBenchmarking DepMap_Cell_Lines/Illumina_supported_fusions.tsv")
    src_valid = ("CTAT-LR-fusion paper (Qin/Haas et al. 2025 Genome Res 35:967); "
                 "github.com/fusiontranscripts/LR-FusionBenchmarking DepMap_Cell_Lines/validated_fusions/validated_fusions.tsv")
    lrf = load_ctat_lrf(cell)
    starf, lrprogs = load_starf(cell)
    s3 = load_s3(cell)
    out = []
    # known validated fusions
    with open(os.path.join(RAW, "ctat_lrfb", "validated_fusions.tsv")) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            s, fus = line.split("|")
            if s != cell:
                continue
            g5, g3 = fus.split("--")
            c = coords_for(cell, g5, g3, lrf, starf, s3)
            det = "detected" if f"{g5}--{g3}" in lrf else "not detected (same orientation)"
            out.append(row(g5, g3, src_valid, "known validated fusion (literature-curated list used as truth by CTAT-LR-fusion authors)",
                           note=f"ctat-LR-fusion on MAS-Iso-seq: {det}; primary validation reference not given in file", **c))
    # long-read + Illumina supported
    path = os.path.join(RAW, "ctat_lrfb", "Illumina_supported_fusions.tsv")
    merged = {}
    for r in read_tsv(path):
        if r["sample"] != cell:
            continue
        proxy = r["proxy_fusion_name"].split("|")[1]
        m = merged.setdefault(proxy, dict(types=set(), progs=set(), illum_names=set(), lex=r["lex_ordered_fusion_name"]))
        m["types"].add(r["type"])
        m["progs"].update(r["progs"].split(","))
        m["illum_names"].add(r["FusionName"])
    for proxy, m in merged.items():
        g5, g3 = proxy.split("--")
        progs = ",".join(sorted(m["progs"]))
        both = m["progs"] >= {"arriba", "starF"}
        lr = lrprogs.get(m["lex"])
        lr_txt = f"LR tools: {lr}" if lr else ("predicted by >=2 of 5 LR tools" if "shared" in m["types"] else "predicted by 1 of 5 LR tools")
        ev = (f"CTAT consensus: long-read MAS-Iso-seq ({lr_txt}) + Illumina TruSeq RNA-seq ({progs.replace('starF', 'STAR-Fusion').replace('arriba', 'Arriba')})"
              + ("; in CTAT trusted set (STAR-Fusion AND Arriba)" if both else ""))
        notes = []
        rev = [n for n in m["illum_names"] if n != proxy]
        if rev:
            notes.append("Illumina caller named it " + " / ".join(sorted(rev)))
        if f"{g3}--{g5}" in lrf and f"{g5}--{g3}" not in lrf:
            notes.append(f"ctat-LR-fusion reports reverse orientation {g3}--{g5}")
        c = coords_for(cell, g5, g3, lrf, starf, s3)
        out.append(row(g5, g3, src_illum, ev, note="; ".join(notes), **c))
    return out


# ---------- Edgren 2011 Table 1 ----------
def edgren_rows():
    path = os.path.join(RAW, "edgren2011", "PMC3091304_fulltext.xml")
    x = open(path).read()
    t = re.search(r'<table-wrap id="T1".*?</table-wrap>', x, re.S).group(0)
    t = re.sub(r'xmlns:\w+="[^"]*"', "", t)
    t = re.sub(r"(</?)\w+:", r"\1", t)
    t = re.sub(r"\s\w+:\w+=\"[^\"]*\"", "", t)
    root = ET.fromstring(t)
    rows = [["".join(c.itertext()).strip() for c in tr if c.tag in ("td", "th")] for tr in root.iter("tr")]
    hdr = rows[0]
    out = []
    src = "Edgren et al. 2011 Genome Biol 12:R6, Table 1 (EuropePMC PMC3091304 full-text XML)"
    for r in rows[1:]:
        d = dict(zip(hdr, r))
        if d["Sample"] != "SK-BR-3":
            continue
        ev = "RT-PCR + Sanger validated (Illumina paired-end RNA-seq discovery)"
        if d["Genetic rearrangement validated"] == "Yes":
            ev += "; genomic rearrangement validated (genomic PCR or FISH)"
        note = (f"chromosomes from Table 1 only; PE reads={d['Number of paired-end reads']}, junction reads={d['Number of junction reads']}, "
                f"in frame={d['In frame'] or 'NA'}, amplified={d['Amplified'] or 'NA'}")
        if d["3' gene"] == "NFS1" or d["5' gene"] == "NFS1":
            note += "; paper: NFS1-PREX1 validation is tentative"
        out.append(row(d["5' gene"], d["3' gene"], src, ev, chr5="chr" + d["5' chromosome"], chr3="chr" + d["3' chromosome"],
                       coord_type="chromosome only", note=note))
    return out


# ---------- Nattestad 2018 Table 1 (preprint v1, manual transcription) ----------
def nattestad_rows():
    path = os.path.join(RAW, "nattestad2018", "biorxiv", "T1_transcribed_manually.tsv")
    valid = set()
    with open(os.path.join(RAW, "ctat_lrfb", "validated_fusions.tsv")) as fh:
        for line in fh:
            if line.startswith("SKBR3|"):
                valid.add(tuple(line.strip().split("|")[1].split("--")))
    text_named = {("CPNE1", "PREX1"), ("CYTH1", "EIF3H"), ("KLHDC2", "SNTB1")}  # written 5'-3' in the paper text
    src = "Nattestad et al. 2018 Genome Res 28:1126, Table 1 (bioRxiv 10.1101/174938v1 Table 1 image, transcribed)"
    out = []
    for r in read_tsv(path, comment="# "):
        a, b = r["geneA"], r["geneB"]
        if (a, b) in text_named:
            g5, g3, how = a, b, "orientation as written in paper text"
        elif (b, a) in text_named:
            g5, g3, how = b, a, "orientation as written in paper text"
        elif (a, b) in valid:
            g5, g3, how = a, b, "orientation from CTAT validated list"
        elif (b, a) in valid:
            g5, g3, how = b, a, "orientation from CTAT validated list"
        else:
            g5, g3, how = a, b, "orientation unknown (table order)"
        ev = (f"long-read RNA (PacBio Iso-Seq, {r['isoseq_reads']} FL reads) + long-read DNA (PacBio SMRT; SplitThreader path "
              f"of {r['n_variants']} Sniffles SV(s), {r['splitthreader_distance_bp']} bp)")
        note = f"{how}; chromosomes in path {r['chromosomes_in_path']}; previously observed: {r['previously_observed']}; paper coordinates are hg19 but no breakpoints in Table 1"
        if (g5, g3) == ("CPNE1", "PREX1"):
            note += "; CTAT validated list names it PREX1--CPNE1"
        out.append(row(g5, g3, src, ev, coord_type="none", note=note))
    return out


def write(path, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"{path}\t{len(rows)} rows")


def _load_ensembl():
    import json
    d = json.load(open(os.path.join(RAW, "ensembl_lookup", "response.json")))
    return {k: ("chr" + v["seq_region_name"], int(v["start"]), int(v["end"])) for k, v in d.items()}


def _side_genes(side):
    """'SV2B(84054),CRAT37(23345)' -> [('SV2B','84054'), ('CRAT37','23345')]"""
    out = []
    for tok in side.split(","):
        m = re.match(r"\s*([^()\s]+)(?:\((\d+)\))?", tok.replace("\u00a7", "-"))
        if m:
            out.append((m.group(1), m.group(2)))
    return out


def _dist(bp, genes, ens):
    best = None
    for g, _ in genes:
        if g in ens and ens[g][0] == bp[0]:
            c, s, e = ens[g]
            d = 0 if s <= bp[1] <= e else min(abs(bp[1] - s), abs(bp[1] - e))
            best = d if best is None else min(best, d)
    return best


def talsania_rows():
    """Talsania et al. 2022 Table S9: RNA-seq fusions (STAR-Fusion & Arriba) overlapping consensus SVs."""
    x = os.path.join(RAW, "talsania2022", "epmc_supp", "x")
    s9 = os.path.join(x, "MOESM9_tsv", "Table_S9.tsv")
    if not os.path.exists(s9):
        return []
    ens = _load_ensembl()
    hc = set()
    with open(os.path.join(x, "MOESM4_tsv", "Table_S4.tsv")) as fh:
        for line in fh:
            hc.add(line.split("\t")[0])
    val = {}
    with open(os.path.join(x, "MOESM5_tsv", "Table_S5.tsv")) as fh:
        for line in fh:
            r = line.rstrip("\n").split("\t")
            if len(r) > 7:
                val[r[0]] = r[7]
    src = ("Talsania et al. 2022 Genome Biol 23:255, Additional file 9 (Table S9 'SVs validated by RNA-seq'; "
           "EuropePMC PMC9746098 supplementary files)")
    out = []
    with open(s9) as fh:
        fh.readline()
        for line in fh:
            r = line.rstrip("\n").split("\t")
            if len(r) < 3 or not r[0].startswith("chr"):
                continue
            sid, svtype, fus = r[0], r[1], r[2]
            c1, p1, c2, p2, strands = sid.split("_")
            bps = [(c1, int(p1)), (c2, int(p2))]
            prot = re.sub(r"\b(RP\d+|CT[A-Z]|CH\d+)-", "\\1\u00a7", fus)
            for part in prot.split(", "):
                left, right = part.split("-", 1)
                g5s, g3s = _side_genes(left), _side_genes(right)
                g5 = ",".join(g for g, _ in g5s)
                g3 = ",".join(g for g, _ in g3s)
                notes = ["gene order as listed in Table S9 (5'/3' orientation not stated)", f"raw: {part.replace(chr(167), '-')}",
                         f"SV_id {sid}"]
                if any(d for _, d in g5s + g3s):
                    notes.append("partner(s) with (bp) are intergenic breakends with flanking genes as listed")
                if g5 == g3:
                    notes.append("same gene on both sides (intragenic rearrangement)")
                coords = {}
                a = [_dist(bps[0], g5s, ens), _dist(bps[1], g3s, ens)]
                b = [_dist(bps[1], g5s, ens), _dist(bps[0], g3s, ens)]
                if c1 != c2:
                    # different chromosomes: any partner resolved to one of the chromosomes decides
                    ok_a = any(d is not None for d in a)
                    ok_b = any(d is not None for d in b)
                else:
                    # same chromosome: resolved partners must lie within 10 kb of their breakend
                    def fits(v):
                        known = [d for d in v if d is not None]
                        return bool(known) and max(known) <= 10_000
                    ok_a, ok_b = fits(a), fits(b)
                order = None
                if g5 != g3 and ok_a != ok_b:
                    order = bps if ok_a else bps[::-1]
                if order:
                    coords = dict(chr5=order[0][0], pos5=str(order[0][1]), chr3=order[1][0], pos3=str(order[1][1]), build="GRCh38",
                                  coord_type="genomic DNA SV breakpoint (Talsania consensus SV); side assigned by Ensembl GRCh38 gene location")
                if not coords:
                    notes.append(f"DNA breakends {c1}:{p1} / {c2}:{p2} (GRCh38) not assigned to partners")
                ev = (f"RNA-seq fusion (STAR-Fusion and Arriba, Illumina) overlapping a SEQC2 consensus somatic SV ({svtype}); "
                      f"SV in high-confidence set S4: {'yes' if sid in hc else 'no'}")
                if sid in val:
                    ev += f"; SV validation (Table S5): {val[sid]}"
                out.append(row(g5, g3, src, ev, note="; ".join(notes), **coords))
    return out


if __name__ == "__main__":
    write(os.path.join(ROOT, "skbr3_fusions.tsv"), edgren_rows() + nattestad_rows() + ctat_rows("SKBR3"))
    write(os.path.join(ROOT, "hcc1395_fusions.tsv"), ctat_rows("HCC1395") + talsania_rows())
