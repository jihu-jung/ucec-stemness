"""scRNA 전 준비(13, 13b) 불변 조건. 실행: 프로젝트 루트에서 pytest tests/test_stage5prep.py"""
import json, os
import pandas as pd
ROOT = os.environ.get("UCEC_ROOT", "."); T = f"{ROOT}/results/tables"
S = json.load(open(f"{T}/stage5prep_summary.json"))
up = pd.read_csv(f"{T}/signature_up_continuous_top50.csv")
nonp = pd.read_csv(f"{T}/signature_up_continuous_nonprolif.csv")
cont = pd.read_csv(f"{T}/stage4_de_sens_continuous_plus_subtype.csv")
dn = pd.read_csv(f"{T}/signature_down_all_classified.csv")
main = pd.read_csv(f"{T}/stage4_de_main_group_plus_subtype.csv")
pur = pd.read_csv(f"{T}/stage5prep_de_sens_purity_adjusted.csv")
tir = pd.read_csv(f"{T}/tirosh2016_cell_cycle_genes_seurat.csv")

def test_purity_model_n():
    assert S["purity_model_n"] == 501 and len(pur) == len(main) == 16775

def test_up_signature_rule():
    c = cont[(cont["adj.P.Val"] < 0.05) & (cont.logFC >= 0.5)].sort_values("logFC", ascending=False).head(50)
    assert list(up.sort_values("rank").gene_id) == list(c.gene_id)
    assert set(nonp.gene_id) == set(up.loc[~up.proliferation_excluded, "gene_id"])
    assert len(nonp) == S["up_signature"]["n_nonprolif"] == 25

def test_tirosh_list():
    assert (tir.phase == "S").sum() == 43 and (tir.phase == "G2M").sum() == 54

def test_down_classification():
    assert set(dn.gene_id) == set(main.loc[main.direction == "down", "gene_id"]) and len(dn) == 639
    pri = dn.apply(lambda r: "cilium" if r.go_cilium else "stroma_wnt" if r.go_stroma_wnt else "vascular" if r.go_vascular else "immune" if r.go_immune else "unclassified", axis=1)
    assert (pri == dn.category).all()
    for k in ["cilium", "stroma_wnt", "vascular", "immune", "unclassified"]:
        assert len(pd.read_csv(f"{T}/signature_down_{k}.csv")) == (dn.category == k).sum()
