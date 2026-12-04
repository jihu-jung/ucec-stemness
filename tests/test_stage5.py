"""scRNA 본 분석(14–21) 불변 조건. 실행: 프로젝트 루트에서 pytest tests/test_stage5.py (h5ad 없이 표만 검사)"""
import json, os
import numpy as np, pandas as pd
ROOT = os.environ.get("UCEC_ROOT", "."); T = f"{ROOT}/results/tables"
st = pd.read_csv(f"{T}/stage5_qc_filter_steps.csv", index_col=0)
qs = json.load(open(f"{T}/stage5_qc_summary.json"))
ann = pd.read_csv(f"{T}/stage5_cluster_annotation.csv")
pm = pd.read_csv(f"{T}/stage5_scores_patient_celltype_mean.csv")
ms = json.load(open(f"{T}/stage5_module_score_settings.json"))

def test_five_patients_no_patient6():
    assert list(st.index) == [f"GSM52769{i}" for i in range(33, 38)]
    assert st.n_input.sum() == 36227 == qs["n_cells_input"]

def test_qc_steps_add_up():
    rem = st[["removed_low_counts", "removed_low_genes", "removed_high_mt"]].sum(1)
    assert (st.n_input - rem == st.n_after_qc).all()
    assert (st.n_after_qc - st.removed_doublet == st.n_final).all()
    assert st.n_final.sum() == qs["n_cells_final"] == ann.n_cells.sum() == 32535
    assert (st.applied_threshold == 0.25).all()

def test_annotation_covers_all_clusters():
    assert sorted(ann.leiden_r1) == list(range(21))
    assert set(ann.cell_type) == {"Epithelial", "Ciliated epithelial", "Fibroblast/stromal", "Smooth muscle/pericyte",
                                  "Endothelial", "T/NK", "Myeloid", "B/plasma", "Mast"}

def test_patient_level_summary_rule():
    sc_cols = ["up_all50", "down_cilium"]
    assert pm.loc[pm.n_cells < 20, sc_cols].isna().all().all()
    assert pm.loc[pm.n_cells >= 20, sc_cols].notna().all().all()

def test_score_settings_and_genes():
    assert ms["score_genes"]["ctrl_size"] == 50 and ms["score_genes"]["n_bins"] == 25
    g = ms["genes"]
    assert g["up_all50"]["n_used"] == 49 and g["up_nonprolif25"]["n_used"] == 24
    assert g["cellcycle_S"]["n_used"] == 43 and g["cellcycle_G2M"]["n_used"] == 54

def test_no_pvalues_in_stage5_tables():
    for f in os.listdir(T):
        if f.startswith("stage5_") and f.endswith(".csv"):
            cols = pd.read_csv(f"{T}/{f}", nrows=1).columns.str.lower()
            assert not any(("pval" in c) or ("p_val" in c) or (c == "p") for c in cols), f
