"""4단계 불변 조건. 실행: 프로젝트 루트에서 pytest tests/test_stage4.py"""
import json, os
import pandas as pd
ROOT = os.environ.get("UCEC_ROOT", "."); T = f"{ROOT}/results/tables"
s4 = json.load(open(f"{T}/stage4_summary.json"))
de = pd.read_csv(f"{T}/stage4_de_main_group_plus_subtype.csv")
un = pd.read_csv(f"{T}/stage4_de_sens_group_unadjusted.csv")
gs = pd.read_csv(f"{T}/stage4_gsea_hallmark.csv")
sig = pd.read_csv(f"{T}/stage4_signature_high_stemness_top50.csv")
ds = pd.read_csv(f"{T}/analysis_dataset.csv")

def test_samples_and_genes():
    assert s4["n_samples"] == 506 and s4["n_High"] + s4["n_Low"] == 506
    assert len(ds[ds.in_main & ds.subtype.notna()]) == 506
    assert len(de) == len(un) == s4["genes_tested"] and de.gene_id.is_unique

def test_significance_rule():
    up = de[(de["adj.P.Val"] < 0.05) & (de.logFC >= 1)]
    dn = de[(de["adj.P.Val"] < 0.05) & (de.logFC <= -1)]
    assert set(up.gene_id) == set(de[de.direction == "up"].gene_id) and set(dn.gene_id) == set(de[de.direction == "down"].gene_id)

def test_signature_rule():
    up = de[de.direction == "up"].sort_values("logFC", ascending=False).head(50)
    assert list(sig.gene_id) == list(up.gene_id)
    nonp = pd.read_csv(f"{T}/stage4_signature_high_stemness_nonprolif.csv")
    assert set(nonp.gene_id) == set(sig.loc[~sig.in_E2F_or_G2M, "gene_id"])

def test_gsea_complete():
    assert len(gs) == 50 and gs.padj.between(0, 1).all()
