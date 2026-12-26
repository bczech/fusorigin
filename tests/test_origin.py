from fusorigin.origin import group_events


def test_group_events():
    base = {"chr_A": "chr1", "chr_B": "chr2", "chain": None, "dna_type": "direct"}
    rows = [dict(base, rna_reads=50, dna_bp_A=1000, dna_bp_B=5000, genes="X,Y"),
            dict(base, rna_reads=10, dna_bp_A=1040, dna_bp_B=4980, genes="X,Y"),
            dict(base, rna_reads=5, dna_bp_A=None, dna_bp_B=None, genes="X,Z", dna_type="none"),
            dict(base, rna_reads=3, dna_bp_A=None, dna_bp_B=None, genes="Z,X,N/A", dna_type="none")]
    out = group_events(rows)
    assert [r["event"] for r in out] == ["E1", "E1", "E2", "E2"]
    assert out[0]["isoforms"] == 2


def test_group_events_partner_order_and_gene_pair():
    base = {"chain": None}
    rows = [dict(base, rna_reads=50, chr_A="chr1", dna_bp_A=1000, chr_B="chr2", dna_bp_B=5000, genes="X,Y", dna_type="direct"),
            dict(base, rna_reads=20, chr_A="chr2", dna_bp_A=5010, chr_B="chr1", dna_bp_B=990, genes="Y,X", dna_type="direct"),
            dict(base, rna_reads=30, chr_A="chr1", dna_bp_A=None, chr_B="chr2", dna_bp_B=None, genes="X,Y", dna_type="none")]
    assert {r["event"] for r in group_events(rows)} == {"E1"}
