"""20 — 시그니처 module score, 세포주기 단계, G1 한정 재계산, 환자 단위 요약.
- score_genes: scanpy sc.tl.score_genes, log-정규화 발현(X), ctrl_size=50, n_bins=25 (scanpy 기본), random_state=0
  (대조 유전자 = 시그니처 유전자와 같은 평균 발현 구간(bin)에서 bin당 무작위 50개; 시그니처 유전자는 대조에서 제외)
- 유전자 매칭: 시그니처 파일의 ensembl_scrna 열 → 데이터 var_names(Ensembl). QC 후 유전자(3세포 이상 검출)에 없는 것은 제외하고 기록
- 세포주기: sc.tl.score_genes_cell_cycle, Tirosh 2016 S/G2M (Seurat cc.genes.updated.2019 기호 = 데이터의 현재 기호에 맞춤)
- G1 재계산: phase == 'G1' 세포만 뽑아 비증식 25개 시그니처 score_genes 다시 계산 (대조 bin도 G1 세포로 다시 구성)
- 요약 단위: 환자 × 세포 유형 평균 (세포 20개 미만 조합은 NA). 세포 단위 검정·p-value 없음
"""
import json
import numpy as np, pandas as pd, scanpy as sc
SEED = 0; CTRL = 50; NBINS = 25; MIN_CELLS = 20
a = sc.read_h5ad("results/scrna/stage5_annotated.h5ad")
del a.layers["counts"]
SIGS = {"up_all50": "signature_up_continuous_top50.csv", "up_nonprolif25": "signature_up_continuous_nonprolif.csv",
        "down_cilium": "signature_down_cilium.csv", "down_stroma_wnt": "signature_down_stroma_wnt.csv",
        "down_vascular": "signature_down_vascular.csv", "down_immune": "signature_down_immune.csv"}
use = {}; rec = {}
for k, f in SIGS.items():
    s = pd.read_csv(f"results/tables/{f}")
    e = s.ensembl_scrna.dropna().astype(str)
    present = [g for g in e if g in a.var_names]
    use[k] = present
    rec[k] = dict(n_list=len(s), n_mapped=int(len(e)), n_used=len(present),
                  dropped_not_mapped=s.loc[s.ensembl_scrna.isna(), "Hugo_Symbol"].tolist(),
                  dropped_low_detection=s.loc[s.ensembl_scrna.astype(str).isin(set(e) - set(present)), "Hugo_Symbol"].tolist())
for k, g in use.items():
    sc.tl.score_genes(a, g, ctrl_size=CTRL, n_bins=NBINS, score_name=k, random_state=SEED, use_raw=False)

tir = pd.read_csv("results/tables/tirosh2016_cell_cycle_genes_seurat.csv")
sym2ens = pd.Series(a.var_names, index=a.var["symbol"].astype(str).values)
sym2ens = sym2ens[~sym2ens.index.duplicated()]
cc = {}
for ph in ["S", "G2M"]:
    syms = tir.loc[tir.phase == ph, "symbol_2019"].tolist()
    cc[ph] = [sym2ens[x] for x in syms if x in sym2ens.index]
    rec[f"cellcycle_{ph}"] = dict(n_list=len(syms), n_used=len(cc[ph]), missing=[x for x in syms if x not in sym2ens.index])
sc.tl.score_genes_cell_cycle(a, s_genes=cc["S"], g2m_genes=cc["G2M"], random_state=SEED)

g1 = a[a.obs.phase == "G1"].copy()
sc.tl.score_genes(g1, use["up_nonprolif25"], ctrl_size=CTRL, n_bins=NBINS, score_name="up_nonprolif25_G1only", random_state=SEED, use_raw=False)
a.obs["up_nonprolif25_G1only"] = g1.obs["up_nonprolif25_G1only"].reindex(a.obs_names)

SC = ["up_all50", "up_nonprolif25", "up_nonprolif25_G1only", "down_cilium", "down_stroma_wnt", "down_vascular", "down_immune", "S_score", "G2M_score"]
cols = ["sample", "patient", "cell_type", "cell_subtype", "phase"] + SC
a.obs[cols].to_csv("results/scrna/stage5_cell_scores.csv.gz")
# 환자 × 세포 유형 요약
grp = a.obs.groupby(["cell_type", "patient"], observed=False)
n = grp.size().rename("n_cells")
pm = grp[SC].mean().join(n); pmed = grp[SC].median()
pm.loc[pm.n_cells < MIN_CELLS, SC] = np.nan; pmed.loc[n < MIN_CELLS] = np.nan
pm.round(4).to_csv("results/tables/stage5_scores_patient_celltype_mean.csv")
pmed.round(4).to_csv("results/tables/stage5_scores_patient_celltype_median.csv")
# 세포 유형별: 환자 평균들의 중앙값·범위, 기여 환자 수
summ = pm.reset_index().groupby("cell_type", observed=False)[SC].agg(["median", "min", "max", "count"])
summ.round(4).to_csv("results/tables/stage5_scores_celltype_summary_over_patients.csv")
# 세포주기 단계 비율 (환자 × 세포 유형)
ph = pd.crosstab([a.obs.cell_type, a.obs.patient], a.obs.phase, normalize="index").round(3)
ph.join(n).to_csv("results/tables/stage5_cellcycle_phase_by_patient_celltype.csv")
json.dump(dict(genes=rec, score_genes=dict(ctrl_size=CTRL, n_bins=NBINS, random_state=SEED, layer="log1p(normalize_total 1e4)", use_raw=False),
               min_cells_per_patient_celltype=MIN_CELLS, n_G1_cells=int(g1.n_obs), phase_counts=a.obs.phase.value_counts().to_dict()),
          open("results/tables/stage5_module_score_settings.json", "w"), indent=1, ensure_ascii=False)
pd.set_option("display.width", 250)
print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk.startswith("n_") or kk.startswith("dropped") or kk == "missing"} for k, v in rec.items()}, ensure_ascii=False))
print(summ.xs("median", axis=1, level=1).round(3).to_string())
print(ph.groupby(level=0).mean().round(2).to_string())
