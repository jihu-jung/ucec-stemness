"""14 — GSE173682 자궁내막 5샘플 로드, QC 지표 계산 (필터 전). 실행: 프로젝트 루트."""
import os, json
import scipy.io
import numpy as np, pandas as pd, scanpy as sc, anndata as ad
RAW = "data/raw/scrna/GSE173682"
SAMPLES = {"GSM5276933": ("3533EL", "Patient1"), "GSM5276934": ("3571DL", "Patient2"),
           "GSM5276935": ("36186L", "Patient3"), "GSM5276936": ("36639L", "Patient4"),
           "GSM5276937": ("366C5L", "Patient5")}
os.makedirs("results/scrna", exist_ok=True); os.makedirs("results/tables", exist_ok=True)
ads = []
for gsm, (tag, pt) in SAMPLES.items():
    d = f"{RAW}/{gsm}_{tag}"
    X = scipy.io.mmread(f"{d}/{gsm}_matrix-{tag}.mtx.gz").T.tocsr().astype(np.float32)
    bc = pd.read_csv(f"{d}/{gsm}_barcodes-{tag}.tsv.gz", header=None, sep="\t")[0]
    ft = pd.read_csv(f"{d}/{gsm}_features-{tag}.tsv.gz", header=None, sep="\t", quoting=3)
    a = ad.AnnData(X, obs=pd.DataFrame(index=[f"{gsm}_{b}" for b in bc]),
                   var=pd.DataFrame({"gene_symbols": ft[1].values, "feature_types": ft[2].values}, index=ft[0].values))
    a.obs["sample"] = gsm; a.obs["patient"] = pt
    ads.append(a)
adata = ad.concat(ads, join="outer", merge="same")
adata.var["gene_symbols"] = ads[0].var["gene_symbols"].reindex(adata.var_names)
adata.var["mt"] = adata.var["gene_symbols"].str.startswith("MT-")
adata.var["ribo"] = adata.var["gene_symbols"].str.match(r"^RP[SL]")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt", "ribo"], percent_top=None, log1p=True, inplace=True)
adata.layers["counts"] = adata.X.copy()
q = adata.obs.groupby("patient")[["total_counts", "n_genes_by_counts", "pct_counts_mt"]].describe(percentiles=[.01, .05, .25, .5, .75, .95, .99]).T
q.to_csv("results/tables/stage5_qc_metrics_prefilter_by_sample.csv")
adata.write_h5ad("results/scrna/stage5_raw_merged.h5ad", compression="gzip")
print(adata); print(adata.obs.patient.value_counts().sort_index())
print(q.round(1).to_string())
