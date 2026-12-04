"""08 증식 점수 (민감도 분석 c용) — 사전 선택: Hallmark E2F_TARGETS ∪ G2M_CHECKPOINT 다유전자 점수
선택 근거: 단일 유전자(MKI67)보다 측정 잡음에 덜 민감하고, 세포주기 두 축(E2F 전사, G2/M)을 함께 반영. MKI67은 참고 상관만 보고
정의:
  1. 발현: PanCan EB++ RSEM (cBioPortal), 주 분석 526 샘플
  2. 유전자 매칭: Hallmark(MSigDB v7.5.1) Entrez ID ↔ 발현 Entrez_Gene_Id (기호 차이 회피)
  3. 주 분석 샘플에서 NaN 있는 행 제외, 같은 Entrez 중복 행은 평균 발현이 가장 높은 행 1개 사용
  4. 음수 → 0, log2(x+1), 유전자별 z-score(주 분석 526 기준)
  5. 점수 = 두 세트 합집합 유전자 z-score의 샘플별 평균. 분석에서는 다시 주 분석 SD로 표준화(1 SD당 HR)
실행: 프로젝트 루트에서 python src/python/08_proliferation_score.py
출력: results/tables/proliferation_score.csv, proliferation_score_genes.csv, proliferation_summary.json
"""
import json, os
import numpy as np, pandas as pd
from scipy import stats
ROOT = os.environ.get("UCEC_ROOT", "."); OUT = f"{ROOT}/results/tables"
ds = pd.read_csv(f"{OUT}/analysis_dataset.csv")
sens_ids = ds.loc[ds.in_sensitivity_incl_neoadjuvant, "SAMPLE_ID"].tolist()   # 주 분석 + 신보조요법 1명
main_ids = ds.loc[ds.in_main, "SAMPLE_ID"].tolist()
ex = pd.read_csv(f"{ROOT}/data/raw/tcga/cbioportal_ucec_pancan/data_mrna_seq_v2_rsem.txt", sep="\t")
ex = ex.dropna(subset=["Entrez_Gene_Id"]); ex["Entrez_Gene_Id"] = ex.Entrez_Gene_Id.astype(int)
hm = pd.read_csv(f"{ROOT}/data/genesets/hallmark_msigdb_v7.5.1_long.csv")
sets = {s: set(hm.loc[hm.gs_name == s, "human_entrez_gene"].dropna().astype(int)) for s in ["HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT"]}
union = sets["HALLMARK_E2F_TARGETS"] | sets["HALLMARK_G2M_CHECKPOINT"]
sub = ex[ex.Entrez_Gene_Id.isin(union)].copy()
vals = sub[sens_ids].astype(float)
keep = vals[main_ids].notna().all(axis=1)
n_nan_dropped = int((~keep).sum())
sub, vals = sub[keep], vals[keep].clip(lower=0)
sub["mean_expr"] = vals[main_ids].mean(axis=1)
best = sub.sort_values("mean_expr", ascending=False).drop_duplicates("Entrez_Gene_Id")
n_dup_dropped = len(sub) - len(best)
L = np.log2(vals.loc[best.index] + 1)
mu, sd = L[main_ids].mean(axis=1), L[main_ids].std(axis=1, ddof=1)
ok = sd > 0
Z = L[ok].sub(mu[ok], axis=0).div(sd[ok], axis=0)
score = Z.mean(axis=0).rename("prolif_score")
genes = best.loc[ok[ok].index, ["Hugo_Symbol", "Entrez_Gene_Id"]].assign(
    in_E2F=lambda d: d.Entrez_Gene_Id.isin(sets["HALLMARK_E2F_TARGETS"]),
    in_G2M=lambda d: d.Entrez_Gene_Id.isin(sets["HALLMARK_G2M_CHECKPOINT"]))
genes.to_csv(f"{OUT}/proliferation_score_genes.csv", index=False)
mki = ex.loc[ex.Hugo_Symbol == "MKI67", sens_ids].astype(float).clip(lower=0)
mki67 = np.log2(mki.iloc[0] + 1).rename("MKI67_log2") if len(mki) == 1 else pd.Series(np.nan, index=sens_ids, name="MKI67_log2")
out = pd.concat([score, mki67], axis=1); out.index.name = "SAMPLE_ID"
m = ds.set_index("SAMPLE_ID").loc[main_ids, ["RNAss"]].join(out)
out["prolif_z_main"] = (out.prolif_score - m.prolif_score.mean()) / m.prolif_score.std(ddof=1)
out.reset_index().to_csv(f"{OUT}/proliferation_score.csv", index=False)
r1 = stats.spearmanr(m.RNAss, m.prolif_score); r2 = stats.spearmanr(m.RNAss, m.MKI67_log2); r3 = stats.spearmanr(m.prolif_score, m.MKI67_log2)
summ = dict(
    definition="mean z-score of log2(RSEM+1) over Hallmark E2F_TARGETS ∪ G2M_CHECKPOINT (MSigDB v7.5.1), Entrez-matched",
    n_union_entrez=len(union), n_E2F=len(sets["HALLMARK_E2F_TARGETS"]), n_G2M=len(sets["HALLMARK_G2M_CHECKPOINT"]),
    n_matched_rows=int(ex.Entrez_Gene_Id.isin(union).sum()), n_rows_dropped_NaN=n_nan_dropped,
    n_duplicate_rows_dropped=int(n_dup_dropped), n_genes_used=int(ok.sum()),
    n_genes_used_E2F=int(genes.in_E2F.sum()), n_genes_used_G2M=int(genes.in_G2M.sum()),
    score_sd_main=float(m.prolif_score.std(ddof=1)), n_main=len(m),
    MKI67_rows=int(len(mki)),
    spearman_mRNAsi_vs_prolif=dict(rho=float(r1.statistic), p=float(r1.pvalue)),
    spearman_mRNAsi_vs_MKI67=dict(rho=float(r2.statistic), p=float(r2.pvalue)),
    spearman_prolif_vs_MKI67=dict(rho=float(r3.statistic), p=float(r3.pvalue)),
)
bysub = []
for s, g in m.join(ds.set_index("SAMPLE_ID")[["subtype"]]).groupby("subtype"):
    rr = stats.spearmanr(g.RNAss, g.prolif_score); bysub.append(dict(subtype=s, n=len(g), rho=float(rr.statistic), p=float(rr.pvalue)))
summ["spearman_mRNAsi_vs_prolif_by_subtype"] = bysub
json.dump(summ, open(f"{OUT}/proliferation_summary.json", "w"), indent=1, ensure_ascii=False)
print(json.dumps(summ, indent=1, ensure_ascii=False))
