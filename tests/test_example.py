from pathlib import Path

from fusorigin.cli import main

EX = Path(__file__).resolve().parent.parent / "examples"


def rows(path):
    return [line for line in path.read_text().splitlines() if not line.startswith("#")]


def test_example_matches_expected(tmp_path):
    out = tmp_path / "out.tsv"
    main(["run", "--calls", f"generic:{EX / 'calls.tsv'}", "--rna", str(EX / "rna.bam"),
          "--dna", str(EX / "tumour.bam"), "--normal", str(EX / "normal.bam"),
          "--gtf", str(EX / "genes.gtf.gz"), "--phased-vcf", str(EX / "phased.vcf.gz"), "-o", str(out)])
    assert rows(out) == rows(EX / "expected.tsv")
