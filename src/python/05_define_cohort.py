"""05 분석 대상 집단 확정 (승인 2026-12-02 20:42 반영)
- 주 분석: 원발 종양(01) + 발현 + RNAss + 신보조요법 이력 없음
- 생존: 주 분석 중 CDR PFI 시간·상태 있음, 시간 > 0
- 다변량 완전 사례: 생존 중 나이·FIGO 병기 대분류·등급 2범주·분자아형 모두 있음 (공변량 A안)
- purity 보정: 주 분석/생존 중 ABSOLUTE purity 있음
- 민감도: 신보조요법 환자(TCGA-B5-A0JN) 포함 집단
- stemness 고/저: 주 분석 집단 RNAss 중앙값 1회 계산, RNAss > 중앙값 = High (모든 하위 분석에 같은 분류)
실행: 프로젝트 루트에서 python src/python/05_define_cohort.py
출력: results/tables/sample_flow.csv, cohort_membership.csv, analysis_dataset.csv, cohort_summary.json
"""
import json, os, re
import numpy as np, pandas as pd

ROOT = os.environ.get("UCEC_ROOT", ".")
RAW = f"{ROOT}/data/raw/tcga"; CB = f"{RAW}/cbioportal_ucec_pancan"; OUT = f"{ROOT}/results/tables"
os.makedirs(OUT, exist_ok=True)

pat = pd.read_csv(f"{CB}/data_clinical_patient.txt", sep="\t", comment="#", dtype=str)
smp = pd.read_csv(f"{CB}/data_clinical_sample.txt", sep="\t", comment="#", dtype=str)
expr_ids = set(c for c in pd.read_csv(f"{CB}/data_mrna_seq_v2_rsem.txt", sep="\t", nrows=0).columns if c.startswith("TCGA-"))
st = pd.read_csv(f"{RAW}/stemness_mrnasi/StemnessScores_RNAexp_20170127.2.tsv.gz", sep="\t", index_col=0).T
pu = pd.read_csv(f"{RAW}/purity/TCGA_mastercalls.abs_tables_JSedit.fixed.txt", sep="\t").set_index("array")
cdr = pd.read_excel(f"{RAW}/tcga_cdr/TCGA-CDR-SupplementalTableS1.xlsx", sheet_name="TCGA-CDR")
cdr = cdr[cdr["type"] == "UCEC"].set_index("bcr_patient_barcode")

def figo_major(s):
    m = re.match(r"Stage (IV|III|II|I)", s) if isinstance(s, str) else None
    return m.group(1) if m else np.nan

d = smp.merge(pat, on="PATIENT_ID", how="left")
d["primary"] = d.SAMPLE_ID.str[13:15] == "01"
d["has_expr"] = d.SAMPLE_ID.isin(expr_ids)
d["RNAss"] = d.SAMPLE_ID.map(st["RNAss"])
d["purity"] = pd.to_numeric(d.SAMPLE_ID.map(pu["purity"]), errors="coerce")
d["neoadjuvant"] = d.HISTORY_NEOADJUVANT_TRTYN
d["PFI"] = pd.to_numeric(d.PATIENT_ID.map(cdr["PFI"]), errors="coerce")
d["PFI_time_days"] = pd.to_numeric(d.PATIENT_ID.map(cdr["PFI.time"]), errors="coerce")
d["OS"] = pd.to_numeric(d.PATIENT_ID.map(cdr["OS"]), errors="coerce")
d["OS_time_days"] = pd.to_numeric(d.PATIENT_ID.map(cdr["OS.time"]), errors="coerce")
d["PFI_time_months"] = d.PFI_time_days / (365 / 12)
d["OS_time_months"] = d.OS_time_days / (365 / 12)
d["age"] = pd.to_numeric(d.AGE, errors="coerce")
d["figo_stage_raw"] = d.PATIENT_ID.map(cdr["clinical_stage"])
d["figo_stage"] = d.figo_stage_raw.map(figo_major)
d["grade4"] = d.GRADE
d["grade2"] = d.GRADE.map({"G1": "G1-2", "G2": "G1-2", "G3": "G3/High", "High Grade": "G3/High"})
d["subtype"] = d.SUBTYPE.str.replace("UCEC_", "", regex=False)
d["histology"] = d.CANCER_TYPE_DETAILED.map({
    "Uterine Endometrioid Carcinoma": "Endometrioid",
    "Uterine Serous Carcinoma/Uterine Papillary Serous Carcinoma": "Serous",
    "Uterine Mixed Endometrial Carcinoma": "Mixed"})

flow = []
def step(df, cohort, label, mask):
    kept = df[mask]
    flow.append(dict(cohort=cohort, step=label, n_before=len(df), n_excluded=int((~mask).sum()), n_after=len(kept),
                     excluded_ids=";".join(sorted(df.loc[~mask, "SAMPLE_ID"]))))
    return kept
flow.append(dict(cohort="all", step="cBioPortal ucec_tcga_pan_can_atlas_2018 샘플 (환자당 1개)", n_before=np.nan, n_excluded=np.nan, n_after=len(d), excluded_ids=""))
x = step(d, "main", "원발 종양(바코드 01)", d.primary)
x = step(x, "main", "발현값 있음", x.has_expr)
x = step(x, "main", "RNAss(mRNAsi) 있음", x.RNAss.notna())
pre_neo = x.copy()
main = step(x, "main", "신보조요법 이력 없음 (사전 계획 3절)", x.neoadjuvant != "Yes")
surv_mask = lambda df: df.PFI.notna() & df.PFI_time_days.notna()
s = step(main, "survival", "PFI 시간·상태 있음 (CDR)", surv_mask(main))
surv = step(s, "survival", "PFI 시간 > 0", s.PFI_time_days > 0)
mv = step(surv, "survival_multivariable_A", "공변량 완전 사례 (나이·FIGO 병기·등급2·아형)",
          surv[["age", "figo_stage", "grade2", "subtype"]].notna().all(axis=1))
pur = step(main, "purity_adjusted", "ABSOLUTE purity 있음", main.purity.notna())
pur_s = step(surv, "purity_adjusted_survival", "ABSOLUTE purity 있음", surv.purity.notna())
pur_mv = step(mv, "purity_adjusted_survival_multivariable_A", "ABSOLUTE purity 있음", mv.purity.notna())
# 민감도: 신보조요법 환자 포함
sens = pre_neo
flow.append(dict(cohort="sensitivity_incl_neoadjuvant", step="주 분석 + 신보조요법 환자(TCGA-B5-A0JN) 포함",
                 n_before=np.nan, n_excluded=np.nan, n_after=len(sens), excluded_ids=""))
flow_df = pd.DataFrame(flow)
flow_df.to_csv(f"{OUT}/sample_flow.csv", index=False)

# stemness 고/저: 주 분석 중앙값 1회
median_main = float(main.RNAss.median())
d["stemness_group"] = np.where(d.RNAss > median_main, "High", "Low")
d.loc[d.RNAss.isna(), "stemness_group"] = np.nan
d["RNAss_z_main"] = (d.RNAss - main.RNAss.mean()) / main.RNAss.std(ddof=1)

mem = d[["SAMPLE_ID", "PATIENT_ID"]].copy()
for name, df_ in [("in_main", main), ("in_survival", surv), ("in_survival_multivariable_A", mv),
                  ("in_purity_adjusted", pur), ("in_purity_adjusted_survival", pur_s),
                  ("in_purity_adjusted_survival_multivariable_A", pur_mv), ("in_sensitivity_incl_neoadjuvant", sens)]:
    mem[name] = mem.SAMPLE_ID.isin(df_.SAMPLE_ID)
mem.to_csv(f"{OUT}/cohort_membership.csv", index=False)

cols = ["SAMPLE_ID", "PATIENT_ID", "RNAss", "RNAss_z_main", "stemness_group", "subtype", "histology", "age",
        "figo_stage_raw", "figo_stage", "grade4", "grade2", "purity", "neoadjuvant",
        "PFI", "PFI_time_days", "PFI_time_months", "OS", "OS_time_days", "OS_time_months"]
ds = d[cols].merge(mem, on=["SAMPLE_ID", "PATIENT_ID"])
ds.to_csv(f"{OUT}/analysis_dataset.csv", index=False)

summ = dict(
    stemness_median_main=median_main, stemness_mean_main=float(main.RNAss.mean()), stemness_sd_main=float(main.RNAss.std(ddof=1)),
    n_ties_at_median=int((main.RNAss == median_main).sum()),
    n_by_group_main=ds[ds.in_main].stemness_group.value_counts().to_dict(),
    n=dict(main=len(main), survival=len(surv), survival_multivariable_A=len(mv), purity_adjusted=len(pur),
           purity_adjusted_survival=len(pur_s), purity_adjusted_survival_multivariable_A=len(pur_mv),
           sensitivity_incl_neoadjuvant=len(sens)),
    events=dict(PFI_survival=int(surv.PFI.sum()), OS_survival=int(surv.OS.sum()),
                PFI_multivariable_A=int(mv.PFI.sum()), OS_multivariable_A=int(mv.OS.sum()),
                PFI_purity_survival=int(pur_s.PFI.sum()), PFI_purity_multivariable_A=int(pur_mv.PFI.sum())),
    EPV_multivariable_A=dict(df=9, PFI=round(mv.PFI.sum() / 9, 1), OS=round(mv.OS.sum() / 9, 1)),
    neoadjuvant_patient=d.loc[d.neoadjuvant == "Yes", "SAMPLE_ID"].tolist(),
    neoadjuvant_patient_stemness_group=d.loc[d.neoadjuvant == "Yes", "stemness_group"].tolist(),
)
json.dump(summ, open(f"{OUT}/cohort_summary.json", "w"), indent=1, ensure_ascii=False)
print(flow_df.drop(columns="excluded_ids").to_string(index=False))
print(json.dumps(summ, indent=1, ensure_ascii=False))
