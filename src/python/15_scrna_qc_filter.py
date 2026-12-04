"""15 — QC 필터 + scrublet (샘플별). 실행: 프로젝트 루트. 입력 results/scrna/stage5_raw_merged.h5ad
필터 규칙 (샘플별, scater isOutlier 방식, 원 논문 Regner 2021의 MAD 방식을 따르되 2 MAD 대신 3 MAD로 완화):
  1) log1p(total_counts) < 중앙값 − 3 MAD  (하한만)
  2) log1p(n_genes) < 중앙값 − 3 MAD, 또는 n_genes < 200  (하한)
  3) pct_counts_mt > 중앙값 + 3 MAD  (상한만)
  4) sc.pp.scrublet 샘플별 실행 → doublet_score > 0.25 제거 (공통 임계값)
     [실행 중 수정] 자동 임계값이 P1·P3·P5에서 0.55–0.60으로 잡혀 doublet 0.02–0.04%만 제거 (이봉 분포 탐지 실패).
     자동 임계값이 정상 작동한 P2·P4의 값(0.255, 0.263)을 근거로 0.25를 전 샘플 공통 적용
  5) 유전자: 남은 세포 중 3개 이상에서 검출
"""
import os, json
import numpy as np, pandas as pd, scanpy as sc
from scipy.stats import median_abs_deviation as mad
sc.settings.n_jobs = 2  # numba 스레드 수(2)에 맞춤
DB_THR = 0.25
NMAD = 3; MIN_GENES = 200; MIN_CELLS = 3; SEED = 0
adata = sc.read_h5ad("results/scrna/stage5_raw_merged.h5ad")
adata.X = adata.layers["counts"]; del adata.layers["counts"]  # X = 원 UMI (메모리 절약)
o = adata.obs
thr = []
for s, g in o.groupby("sample", observed=True):
    lc, lg, mt = g.log1p_total_counts, g.log1p_n_genes_by_counts, g.pct_counts_mt
    t = dict(sample=s, patient=g.patient.iloc[0],
             min_counts=float(np.expm1(lc.median() - NMAD * mad(lc, scale="normal"))),
             min_genes=float(max(MIN_GENES, np.expm1(lg.median() - NMAD * mad(lg, scale="normal")))),
             max_pct_mt=float(mt.median() + NMAD * mad(mt, scale="normal")))
    thr.append(t)
thr = pd.DataFrame(thr).set_index("sample")
o["fail_counts"] = o.total_counts < o["sample"].map(thr.min_counts).astype(float)
o["fail_genes"] = o.n_genes_by_counts < o["sample"].map(thr.min_genes).astype(float)
o["fail_mt"] = o.pct_counts_mt > o["sample"].map(thr.max_pct_mt).astype(float)
o["qc_pass"] = ~(o.fail_counts | o.fail_genes | o.fail_mt)

# 단계별 제거 수 (순차)
steps = []
for s, g in o.groupby("sample", observed=True):
    n0 = len(g); r1 = g.fail_counts; r2 = g.fail_genes & ~r1; r3 = g.fail_mt & ~r1 & ~g.fail_genes
    steps.append(dict(sample=s, patient=g.patient.iloc[0], n_input=n0, removed_low_counts=int(r1.sum()),
                      removed_low_genes=int(r2.sum()), removed_high_mt=int(r3.sum()), n_after_qc=int(g.qc_pass.sum())))
steps = pd.DataFrame(steps).set_index("sample")

a = adata[o.qc_pass.values].copy()
sc.pp.filter_genes(a, min_cells=1)  # 전부 0인 유전자 제거 (scrublet 메모리 절약, 결과 영향 없음)
import gc
res, thr_db = [], {}
for s in a.obs["sample"].unique():  # 샘플별 독립 실행 (메모리 한계로 batch 대신 루프)
    b = a[a.obs["sample"] == s].copy()
    sc.pp.scrublet(b, random_state=SEED)
    b.obs["predicted_doublet_auto"] = b.obs["predicted_doublet"].astype(bool)
    b.obs["predicted_doublet"] = b.obs["doublet_score"] > DB_THR
    res.append(b.obs[["doublet_score", "predicted_doublet_auto", "predicted_doublet"]]); thr_db[s] = b.uns["scrublet"]["threshold"]
    del b; gc.collect()
a.obs = a.obs.join(pd.concat(res))
db = a.obs.groupby("sample", observed=True).predicted_doublet.sum().astype(int)
steps["removed_doublet"] = db; steps["n_final"] = steps.n_after_qc - steps.removed_doublet
steps["doublet_rate_pct"] = (100 * steps.removed_doublet / steps.n_after_qc).round(2)
steps["scrublet_auto_threshold"] = [round(thr_db[s], 3) for s in steps.index]
steps["auto_would_remove"] = a.obs.groupby("sample", observed=True).predicted_doublet_auto.sum().astype(int)
steps["applied_threshold"] = DB_THR
adata.obs = adata.obs.join(a.obs[["doublet_score", "predicted_doublet_auto", "predicted_doublet"]])
for c in ["predicted_doublet", "predicted_doublet_auto"]:
    adata.obs[c] = adata.obs[c].astype("boolean").fillna(False).astype(bool)
a = a[~a.obs.predicted_doublet.values].copy()
ng0 = a.n_vars
sc.pp.filter_genes(a, min_cells=MIN_CELLS)
steps = steps.join(thr.drop(columns="patient").round(2))
steps.to_csv("results/tables/stage5_qc_filter_steps.csv")
adata.obs[["sample", "patient", "total_counts", "n_genes_by_counts", "pct_counts_mt", "fail_counts", "fail_genes",
           "fail_mt", "qc_pass", "doublet_score", "predicted_doublet_auto", "predicted_doublet"]].to_csv("results/scrna/stage5_qc_cell_flags.csv.gz")
a.write_h5ad("results/scrna/stage5_qc_filtered.h5ad", compression="gzip")
summ = dict(n_cells_input=int(adata.n_obs), n_cells_final=int(a.n_obs), n_genes_input=int(ng0), n_genes_final=int(a.n_vars),
            nmad=NMAD, min_genes_floor=MIN_GENES, min_cells_per_gene=MIN_CELLS, scrublet="sc.pp.scrublet 샘플별 루프, random_state=0, 기본 설정 (expected_doublet_rate 0.05), 제거 임계값 doublet_score > 0.25 공통 (자동 임계값 실패 샘플 때문)")
json.dump(summ, open("results/tables/stage5_qc_summary.json", "w"), indent=2, ensure_ascii=False)
print(steps.to_string()); print(summ)
