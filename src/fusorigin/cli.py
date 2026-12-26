"""fusorigin: genomic origin of fusion transcripts from matched long-read RNA and DNA."""
import argparse
import csv
import subprocess
import sys
from collections import defaultdict

import pysam

from . import __version__
from .annotation import GeneIndex
from .calls import READERS, merge
from .germline import PopulationSVs, SegDups
from .phasing import PhasedSNPs
from .origin import COLUMNS, evaluate, add_recurrence, group_events


def write_rows(rows, path, header=None):
    """Write rows as TSV with COLUMNS; None becomes NA. An optional first comment line records version and command."""
    with open(path, "w") as o:
        if header:
            o.write(header + "\n")
        o.write("\t".join(COLUMNS) + "\n")
        for r in rows:
            o.write("\t".join("NA" if r[c] is None else (f"{r[c]:.2f}" if isinstance(r[c], float) else str(r[c])) for c in COLUMNS) + "\n")


def read_rows(path):
    """Read a fusorigin run TSV back, with numeric fields needed by cohort."""
    rows = []
    with open(path) as fh:
        for r in csv.DictReader((line for line in fh if not line.startswith("#")), delimiter="\t"):
            r["rna_reads"] = int(r["rna_reads"])
            for k in ("dna_bp_A", "dna_bp_B"):
                r[k] = None if r[k] == "NA" else int(r[k])
            r["flags"] = None if r["flags"] == "NA" else r["flags"]
            rows.append(r)
    return rows


def call_kind(spec):
    """argparse type for KIND:PATH call specifications."""
    kind, sep, path = spec.partition(":")
    if not sep or kind not in READERS or not path:
        raise argparse.ArgumentTypeError(f"expected KIND:PATH with KIND one of {', '.join(READERS)}, got {spec!r}")
    return kind, path


def read_calls(specs, min_reads):
    return [READERS[kind](path, min_reads=min_reads) for kind, path in specs]


def cmd_run(a):
    """Merge calls, evaluate each fusion against tumour (and normal) DNA, group isoforms into events."""
    sets = read_calls(a.calls, a.min_rna_reads)
    fusions = merge(sets)
    print(f"[fusorigin] {len(fusions)} fusion events from {len(sets)} call set(s)", file=sys.stderr)
    names = set().union(*(f.reads for f in fusions)) if fusions else set()
    rna_alns = defaultdict(list)
    for aln in pysam.AlignmentFile(a.rna).fetch(until_eof=True):
        if aln.query_name in names and not aln.is_unmapped and not aln.is_secondary:
            rna_alns[aln.query_name].append(aln)
    chroms = {f.chr1 for f in fusions} | {f.chr2 for f in fusions}
    genes = GeneIndex(a.gtf, chroms)
    snps = PhasedSNPs(a.phased_vcf)
    tumour = pysam.AlignmentFile(a.dna)
    normal = pysam.AlignmentFile(a.normal) if a.normal else None
    pop = PopulationSVs(a.population_sv) if a.population_sv else None
    segdups = SegDups(a.segdups) if a.segdups else None
    rows = group_events([evaluate(f, rna_alns, tumour, normal, genes, snps, a.min_dna_reads, pop, segdups, a.min_normal_depth)
                         for f in fusions])
    write_rows(rows, a.out, header=f"#fusorigin {__version__}: {' '.join(sys.argv[1:])}")
    n = defaultdict(int)
    for r in {r["event"]: r for r in rows}.values():
        n[r["class"]] += 1
    summary = ", ".join(f"{k}={v}" for k, v in sorted(n.items()))
    print(f"[fusorigin] {len(rows)} transcripts in {sum(n.values())} events: {summary}", file=sys.stderr)


def cmd_regions(a):
    """BED of windows around fusion breakpoints, to fetch or stream DNA before running."""
    reg = []
    for f in merge(read_calls(a.calls, a.min_rna_reads)):
        for c, p in ((f.chr1, f.pos1), (f.chr2, f.pos2)):
            reg.append((c, max(0, p - a.flank), p + a.flank))
    reg.sort()
    merged = []
    for c, s, e in reg:
        if merged and merged[-1][0] == c and s <= merged[-1][2]:
            merged[-1][2] = max(merged[-1][2], e)
        else:
            merged.append([c, s, e])
    with open(a.out, "w") as o:
        for c, s, e in merged:
            o.write(f"{c}\t{s}\t{e}\n")


def cmd_snps(a):
    """Heterozygous SNPs from allele fractions in the DNA BAM, phased with WhatsHap."""
    het = a.out_prefix + ".het.vcf.gz"
    mp = subprocess.Popen(["bcftools", "mpileup", "-f", a.reference, "-R", a.regions, "-I", "-q", "20", "-Q", str(a.min_bq),
                           "-a", "AD,DP", "--max-depth", "3000", "-Ou", a.dna], stdout=subprocess.PIPE)
    vin = pysam.VariantFile(mp.stdout)
    with pysam.BGZFile(het, "wb") as out:
        lines = ["##fileformat=VCFv4.2"] + [f"##contig=<ID={c.name},length={c.length}>" for c in vin.header.contigs.values()]
        lines += ['##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
                  '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">',
                  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS"]
        out.write(("\n".join(lines) + "\n").encode())
        for r in vin:
            ad = r.samples[0]["AD"]
            if len(r.ref) != 1 or ad is None or ad[0] is None:
                continue
            alts = [(ad[i + 1] or 0, x) for i, x in enumerate(r.alts or ()) if len(x) == 1 and x in "ACGT"]
            if not alts:
                continue
            n_alt, alt = max(alts)
            dp = ad[0] + n_alt
            if dp >= a.min_depth and min(ad[0], n_alt) >= a.min_allele_reads and min(ad[0], n_alt) / dp >= a.min_af:
                out.write(f"{r.chrom}\t{r.pos}\t.\t{r.ref}\t{alt}\t.\tPASS\t.\tGT:AD\t0/1:{ad[0]},{n_alt}\n".encode())
    if mp.wait() != 0:
        sys.exit(f"[fusorigin] bcftools mpileup failed (exit {mp.returncode})")
    pysam.tabix_index(het, preset="vcf", force=True)
    phased = a.out_prefix + ".phased.vcf.gz"
    subprocess.run(["whatshap", "phase", "--ignore-read-groups", "--reference", a.reference, "-o", phased, het, a.dna], check=True)
    pysam.tabix_index(phased, preset="vcf", force=True)


def cmd_cohort(a):
    """Concatenate samples and flag DNA junctions found in more than one."""
    rows = {}
    for spec in a.samples:
        name, path = spec.split("=", 1)
        rows[name] = read_rows(path)
    add_recurrence(rows)
    with open(a.out, "w") as o:
        o.write("sample\t" + "\t".join(COLUMNS) + "\n")
        for s, rs in rows.items():
            for r in rs:
                o.write(s + "\t" + "\t".join("NA" if r[c] in (None, "") else str(r[c]) for c in COLUMNS) + "\n")


def main(argv=None):
    p = argparse.ArgumentParser(prog="fusorigin", description=__doc__)
    p.add_argument("--version", action="version", version=__version__)
    sp = p.add_subparsers(dest="cmd", required=True)
    calls_help = "fusion calls as KIND:PATH (KIND: pbfusion, ctat, generic); repeatable"

    r = sp.add_parser("run", help="genomic origin of fusion transcripts in one sample")
    r.add_argument("--calls", action="append", required=True, type=call_kind, help=calls_help)
    r.add_argument("--rna", required=True, help="long-read RNA BAM the calls were made from")
    r.add_argument("--dna", required=True, help="tumour long-read DNA BAM (indexed)")
    r.add_argument("--normal", help="matched normal long-read DNA BAM (indexed)")
    r.add_argument("--gtf", required=True, help="gene annotation (GTF or GTF.gz) with the same chromosome names as the BAMs")
    r.add_argument("--phased-vcf", help="phased heterozygous SNPs (fusorigin snps)")
    r.add_argument("--population-sv", action="append", help="population SV VCF (e.g. HGSVC3 GRCh38 insdel/inv); repeatable")
    r.add_argument("--segdups", help="UCSC genomicSuperDups.txt.gz for the same assembly")
    r.add_argument("--min-rna-reads", type=int, default=3, help="minimum RNA reads per call, per caller (default 3)")
    r.add_argument("--min-dna-reads", type=int, default=3, help="minimum tumour DNA reads for a junction (default 3)")
    r.add_argument("--min-normal-depth", type=int, default=5,
                   help="minimum normal reads covering both breakpoints to call a junction somatic (default 5)")
    r.add_argument("-o", "--out", required=True)
    r.set_defaults(func=cmd_run)

    g = sp.add_parser("regions", help="BED of DNA regions around fusion breakpoints")
    g.add_argument("--calls", action="append", required=True, type=call_kind, help=calls_help)
    g.add_argument("--flank", type=int, default=500000, help="bp on each side of every RNA breakpoint (default 500000)")
    g.add_argument("--min-rna-reads", type=int, default=3, help="minimum RNA reads per call, per caller (default 3)")
    g.add_argument("-o", "--out", required=True)
    g.set_defaults(func=cmd_regions)

    s = sp.add_parser("snps", help="call and phase heterozygous SNPs in DNA regions")
    s.add_argument("--dna", required=True, help="DNA BAM for SNP calling; use the matched normal when available")
    s.add_argument("--reference", required=True, help="reference FASTA (indexed)")
    s.add_argument("--regions", required=True, help="BED from fusorigin regions")
    s.add_argument("--min-depth", type=int, default=15)
    s.add_argument("--min-allele-reads", type=int, default=4)
    s.add_argument("--min-af", type=float, default=0.08)
    s.add_argument("--min-bq", type=int, default=20, help="use ~10 for ONT")
    s.add_argument("--out-prefix", required=True)
    s.set_defaults(func=cmd_snps)

    c = sp.add_parser("cohort", help="combine samples and flag recurrent DNA junctions")
    c.add_argument("samples", nargs="+", help="NAME=fusorigin_run_output.tsv")
    c.add_argument("-o", "--out", required=True)
    c.set_defaults(func=cmd_cohort)

    a = p.parse_args(argv)
    a.func(a)


if __name__ == "__main__":
    main()
