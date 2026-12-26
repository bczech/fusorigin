"""Haplotype votes from phased heterozygous SNPs."""
from collections import Counter, defaultdict
import pysam


class PhasedSNPs:
    """Phased heterozygous biallelic SNVs from a VCF (first sample), indexed by chromosome and 0-based position."""

    def __init__(self, vcf):
        self.tab = defaultdict(dict)  # chrom -> pos0 -> (ref, alt, ps, hap_of_alt)
        if vcf is None:
            return
        for rec in pysam.VariantFile(vcf):
            s = rec.samples[0]
            if not s.phased or len(rec.alts or ()) != 1 or len(rec.ref) != 1 or len(rec.alts[0]) != 1:
                continue
            gt = s["GT"]
            if None in gt or sorted(gt) != [0, 1] or "PS" not in s or s["PS"] is None:
                continue
            self.tab[rec.chrom][rec.pos - 1] = (rec.ref, rec.alts[0], s["PS"], 1 if gt[0] == 1 else 2)

    def count_near(self, chrom, pos, win):
        """Number of phased SNPs within win bp of pos."""
        return sum(1 for p in self.tab.get(chrom, {}) if abs(p - pos) <= win)

    def votes(self, aln, region=None, min_baseq=10):
        """Counter of (phase_set, haplotype) supported by bases of one alignment, optionally within region."""
        c = Counter()
        tab = self.tab.get(aln.reference_name)
        if not tab or aln.query_sequence is None or (region and region[0] != aln.reference_name):
            return c
        seq, qual = aln.query_sequence, aln.query_qualities
        for q, r in aln.get_aligned_pairs(matches_only=True):
            if r in tab and (region is None or region[1] <= r <= region[2]) and (qual is None or qual[q] >= min_baseq):
                ref, alt, ps, hap_alt = tab[r]
                if seq[q] == alt:
                    c[(ps, hap_alt)] += 1
                elif seq[q] == ref:
                    c[(ps, 3 - hap_alt)] += 1
        return c


def call(votes):
    """(phase_set, haplotype, n_informative) if one haplotype has at least 2:1 support in the best phase set."""
    if not votes:
        return None
    by_ps = defaultdict(Counter)
    for (ps, h), n in votes.items():
        by_ps[ps][h] += n
    ps, hc = max(by_ps.items(), key=lambda kv: sum(kv[1].values()))
    h, n = hc.most_common(1)[0]
    if n < 2 * (sum(hc.values()) - n):
        return None
    return ps, h, sum(hc.values())


def majority(calls):
    """Majority haplotype across reads: (phase_set, haplotype, n_reads, agreement)."""
    calls = [x for x in calls if x]
    if not calls:
        return None, None, 0, None
    ps = Counter(x[0] for x in calls).most_common(1)[0][0]
    hs = Counter(x[1] for x in calls if x[0] == ps)
    h, n = hs.most_common(1)[0]
    return ps, h, sum(hs.values()), n / sum(hs.values())


def concordance(rna, dna):
    """'yes' or 'no' if RNA and DNA haplotypes are in the same phase set, otherwise None."""
    if rna[0] is None or dna[0] is None or rna[0] != dna[0]:
        return None
    return "yes" if rna[1] == dna[1] else "no"
