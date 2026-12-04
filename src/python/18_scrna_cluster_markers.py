"""18 — 군집(leiden_r1)별 canonical marker 평균 발현·검출 비율, 군집별 상위 marker 순위 (주석 근거).
세포 단위 p-value는 보고하지 않음 (rank_genes_groups는 순위·logFC만 저장)."""
import json
import numpy as np, pandas as pd, scanpy as sc
MARKERS = {
    "Epithelial": ["EPCAM", "KRT8", "KRT18", "KRT19", "PAX8", "MUC1"],
    "EC biomarker (Regner 2021)": ["MUC16", "WFDC2"],
    "Ciliated epithelial": ["FOXJ1", "CAPS", "PIFO", "RSPH1", "TPPP3"],
    "Fibroblast/stromal": ["DCN", "LUM", "COL1A1", "COL1A2", "PDGFRA", "MME"],
    "Smooth muscle/pericyte": ["ACTA2", "DES", "MYH11", "CNN1", "RGS5"],
    "Endothelial": ["PECAM1", "VWF", "CDH5", "CLDN5"],
    "T/NK": ["CD3D", "CD3E", "CD2", "NKG7", "GNLY"],
    "Myeloid": ["CD68", "LYZ", "CD14", "C1QA", "CD163"],
    "B/plasma": ["MS4A1", "CD79A", "MZB1", "JCHAIN"],
    "Mast": ["TPSAB1", "CPA3", "KIT"],
    "Proliferation": ["MKI67", "TOP2A"],
}
if __name__ == "__main__":
    a = sc.read_h5ad("results/scrna/stage5_integrated.h5ad")
    a.var_names = a.var["symbol"].astype(str).values; a.var_names_make_unique()
    genes = [g for v in MARKERS.values() for g in v]
    miss = [g for g in genes if g not in a.var_names]
    genes = [g for g in genes if g in a.var_names]
    X = a[:, genes].X
    X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
    cl = a.obs["leiden_r1"].astype(str)
    order = sorted(cl.unique(), key=int)
    mean = pd.DataFrame(X, columns=genes).groupby(cl.values).mean().loc[order]
    frac = pd.DataFrame(X > 0, columns=genes).groupby(cl.values).mean().loc[order]
    comp = pd.crosstab(cl, a.obs.patient).loc[order]
    mean.round(3).to_csv("results/tables/stage5_cluster_marker_mean_r1.csv")
    frac.round(3).to_csv("results/tables/stage5_cluster_marker_frac_r1.csv")
    sc.tl.rank_genes_groups(a, "leiden_r1", method="wilcoxon", pts=False, tie_correct=False)
    top = {g: list(sc.get.rank_genes_groups_df(a, g).query("logfoldchanges > 0").names[:12]) for g in order}
    json.dump(dict(top_ranked_genes=top, missing_markers=miss), open("results/tables/stage5_cluster_top_genes_r1.json", "w"), indent=1)
    pd.set_option("display.width", 250)
    for c in order:
        m = mean.loc[c]
        best = {k: round(float(m[[g for g in v if g in genes]].mean()), 2) for k, v in MARKERS.items()}
        print(c, int((cl == c).sum()), dict(comp.loc[c]), sorted(best.items(), key=lambda x: -x[1])[:3], top[c][:8])
    print("missing", miss)
