"""17 — 정규화, HVG, PCA, Harmony 전후 UMAP, Leiden 군집, 군집별 marker 평균. 입력 stage5_qc_filtered.h5ad
- 정규화: total 1e4 + log1p. counts는 layers['counts']에 보관
- HVG: flavor='seurat', batch_key='sample', 2000개 (샘플별 HVG 순위 통합)
- PCA 30개 (scale max 10), 이웃 k=15
- Harmony: harmonypy.run_harmony, vars_use='sample', 기본값
- 배치 진단: 군집(Leiden res 0.5)별 환자 구성 엔트로피 (정규화 0–1), Harmony 전후 비교. 검정 없이 기술
"""
import os, json
import numpy as np, pandas as pd, scanpy as sc, harmonypy
sc.settings.n_jobs = 2
SEED = 0; NHVG = 2000; NPC = 30
a = sc.read_h5ad("results/scrna/stage5_qc_filtered.h5ad")
a.layers["counts"] = a.X.copy()
sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
sc.pp.highly_variable_genes(a, n_top_genes=NHVG, flavor="seurat", batch_key="sample")
b = a[:, a.var.highly_variable].copy()
sc.pp.scale(b, max_value=10); sc.pp.pca(b, n_comps=NPC, random_state=SEED)
a.obsm["X_pca"] = b.obsm["X_pca"]; a.uns["pca"] = b.uns["pca"]; del b

def ent(labels, groups):
    t = pd.crosstab(labels, groups); p = t.div(t.sum(1), axis=0)
    h = -(p * np.log(p.where(p > 0, 1))).sum(1) / np.log(t.shape[1])
    return h, t

out = {}
for tag, rep in [("pre", "X_pca"), ("post", "X_pca_harmony")]:
    if tag == "post":
        ho = harmonypy.run_harmony(a.obsm["X_pca"], a.obs, "sample", random_state=SEED, verbose=False)
        Z = np.asarray(ho.Z_corr); a.obsm["X_pca_harmony"] = Z.T if Z.shape[0] != a.n_obs else Z
    sc.pp.neighbors(a, n_neighbors=15, use_rep=rep, random_state=SEED)
    sc.tl.umap(a, random_state=SEED); a.obsm[f"X_umap_{tag}"] = a.obsm["X_umap"].copy()
    sc.tl.leiden(a, resolution=0.5, key_added=f"leiden_{tag}", random_state=SEED, flavor="igraph", n_iterations=2, directed=False)
    h, t = ent(a.obs[f"leiden_{tag}"], a.obs.patient)
    w = t.sum(1) / t.values.sum()
    out[tag] = dict(n_clusters=int(t.shape[0]), weighted_mean_patient_entropy=float((h * w).sum()),
                    clusters_single_patient_ge90pct=int((t.div(t.sum(1), axis=0).max(1) >= 0.9).sum()))
    t.assign(entropy=h.round(3)).to_csv(f"results/tables/stage5_cluster_patient_composition_{tag}harmony.csv")
# 주석용 세분 군집 (Harmony 후, res 1.0)
sc.tl.leiden(a, resolution=1.0, key_added="leiden_r1", random_state=SEED, flavor="igraph", n_iterations=2, directed=False)
a.obsm["X_umap"] = a.obsm["X_umap_post"]
a.var["symbol"] = a.var["gene_symbols"].astype(str)
a.write_h5ad("results/scrna/stage5_integrated.h5ad", compression="gzip")
json.dump(dict(batch=out, n_hvg=NHVG, n_pc=NPC, harmony="harmonypy 2.1.0 run_harmony, vars_use=sample, 기본 파라미터 (theta 기본, max_iter 10), random_state 0",
               leiden="igraph, res 0.5 (진단), res 1.0 (주석)"), open("results/tables/stage5_integration_summary.json", "w"), indent=2, ensure_ascii=False)
print(json.dumps(out, indent=1)); print(a.obs.leiden_r1.value_counts().sort_index().to_dict())
