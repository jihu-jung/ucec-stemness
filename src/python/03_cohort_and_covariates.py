"""분석 대상 집단 정의(표본 흐름) + 공변량 결측·교차표 점검 (2026-12-02)
실행: 프로젝트 루트에서 python src/python/03_cohort_and_covariates.py
출력: results/tables/sample_flow.csv, results/tables/cohort_membership.csv,
      results/tables/covariate_missing.csv, results/tables/crosstab_*.csv, results/tables/covariate_levels.csv
"""
import json, os
import numpy as np, pandas as pd
T = "data/raw/tcga"; cb = f"{T}/cbioportal_ucec_pancan"; OUT = "results/tables"; os.makedirs(OUT, exist_ok=True)
pat = pd.read_csv(f"{cb}/data_clinical_patient.txt", sep="\t", comment="#", dtype=str)
smp = pd.read_csv(f"{cb}/data_clinical_sample.txt", sep="\t", comment="#", dtype=str)
expr = set(c for c in pd.read_csv(f"{cb}/data_mrna_seq_v2_rsem.txt", sep="\t", nrows=0).columns if c.startswith("TCGA-"))
st = pd.read_csv(f"{T}/stemness_mrnasi/StemnessScores_RNAexp_20170127.2.tsv.gz", sep="\t", index_col=0).T
pu = pd.read_csv(f"{T}/purity/TCGA_mastercalls.abs_tables_JSedit.fixed.txt", sep="\t")
cdr = pd.read_excel(f"{T}/tcga_cdr/TCGA-CDR-SupplementalTableS1.xlsx", sheet_name="TCGA-CDR")
cdr = cdr[cdr["type"] == "UCEC"].set_index("bcr_patient_barcode")
d = smp.merge(pat, on="PATIENT_ID", how="left")
d["has_expr"] = d.SAMPLE_ID.isin(expr)
d["RNAss"] = d.SAMPLE_ID.map(st["RNAss"]); d["has_RNAss"] = d.RNAss.notna()
pur = pu.set_index("array")["purity"]; d["purity"] = pd.to_numeric(d.SAMPLE_ID.map(pur), errors="coerce"); d["has_purity"] = d.purity.notna()
d["PFI"] = d.PATIENT_ID.map(cdr["PFI"]); d["PFI_time_days"] = pd.to_numeric(d.PATIENT_ID.map(cdr["PFI.time"]), errors="coerce")
d["OS"] = d.PATIENT_ID.map(cdr["OS"]); d["OS_time_days"] = pd.to_numeric(d.PATIENT_ID.map(cdr["OS.time"]), errors="coerce")
d["primary"] = d.SAMPLE_ID.str[13:15] == "01"
neo = d.HISTORY_NEOADJUVANT_TRTYN.value_counts(dropna=False).to_dict()

flow = []
def step(data, label, mask, cohort):
    n_before = len(data); kept = data[mask]
    flow.append(dict(cohort=cohort, step=label, n_before=n_before, n_excluded=n_before - len(kept), n_after=len(kept),
                     excluded_ids=";".join(sorted(data.loc[~mask, "SAMPLE_ID"]))))
    return kept
flow.append(dict(cohort="all", step="cBioPortal ucec_tcga_pan_can_atlas_2018 샘플(환자당 1개)", n_before=None, n_excluded=None, n_after=len(d), excluded_ids=""))
a = step(d, "원발 종양(바코드 01)", d.primary, "main")
a = step(a, "발현값 있음", a.has_expr, "main")
a = step(a, "RNAss(mRNAsi) 있음", a.has_RNAss, "main")
main = a.copy()
s = step(main, "PFI 시간·상태 있음 (CDR)", main.PFI_time_days.notna() & main.PFI.notna(), "survival")
s = step(s, "PFI 시간 > 0", s.PFI_time_days > 0, "survival")
surv = s.copy()
p_ = step(main, "ABSOLUTE purity 있음", main.has_purity, "purity_adjusted")
pur_main = p_.copy()
ps = step(surv, "ABSOLUTE purity 있음", surv.has_purity, "purity_adjusted_survival")
flow_df = pd.DataFrame(flow); flow_df.to_csv(f"{OUT}/sample_flow.csv", index=False)
mem = d[["SAMPLE_ID", "PATIENT_ID"]].copy()
mem["in_main"] = mem.SAMPLE_ID.isin(main.SAMPLE_ID); mem["in_survival"] = mem.SAMPLE_ID.isin(surv.SAMPLE_ID)
mem["in_purity_adjusted"] = mem.SAMPLE_ID.isin(pur_main.SAMPLE_ID); mem["in_purity_adjusted_survival"] = mem.SAMPLE_ID.isin(ps.SAMPLE_ID)
mem.to_csv(f"{OUT}/cohort_membership.csv", index=False)

# ---------- 공변량 ----------
cov = {"SUBTYPE": "SUBTYPE", "stage": "AJCC_PATHOLOGIC_TUMOR_STAGE", "grade": "GRADE", "histology": "CANCER_TYPE_DETAILED", "age": "AGE"}
MISSING_TOKENS = {"", "NA", "[Not Available]", "[Unknown]", "[Not Evaluated]", "[Discrepancy]", "Unknown", "[Not Applicable]"}
def is_missing(s): return s.isna() | s.astype(str).str.strip().isin(MISSING_TOKENS)
rows = []
for cohort_name, df in [("main", main), ("survival", surv), ("purity_adjusted", pur_main)]:
    for k, c in cov.items():
        rows.append(dict(cohort=cohort_name, covariate=k, column=c, n=len(df), n_missing=int(is_missing(df[c]).sum())))
    cc = ~np.logical_or.reduce([is_missing(df[c]) for c in cov.values()])
    rows.append(dict(cohort=cohort_name, covariate="ALL (complete case)", column="", n=len(df), n_missing=int((~cc).sum())))
pd.DataFrame(rows).to_csv(f"{OUT}/covariate_missing.csv", index=False)
lv = []
for k, c in list(cov.items())[:4]:
    for val, n in main[c].fillna("<NaN>").value_counts().items():
        lv.append(dict(covariate=k, value=val, n_main=n, n_events_PFI_survival=int(surv.loc[surv[c].fillna("<NaN>") == val, "PFI"].sum())))
pd.DataFrame(lv).to_csv(f"{OUT}/covariate_levels.csv", index=False)
for a_, b_ in [("SUBTYPE", "CANCER_TYPE_DETAILED"), ("SUBTYPE", "GRADE"), ("CANCER_TYPE_DETAILED", "GRADE")]:
    pd.crosstab(main[a_].fillna("<NaN>"), main[b_].fillna("<NaN>"), margins=True).to_csv(f"{OUT}/crosstab_{a_}_x_{b_}.csv")
summary = dict(neoadjuvant_values_all529=neo, n_main=len(main), n_survival=len(surv), n_purity_adjusted=len(pur_main),
               n_purity_adjusted_survival=len(ps), PFI_events_survival=int(surv.PFI.sum()), OS_events_survival=int(surv.OS.sum()),
               PFI_events_purity_survival=int(ps.PFI.sum()),
               age_numeric_nonmissing_main=int(pd.to_numeric(main.AGE, errors="coerce").notna().sum()))
json.dump(summary, open(f"{OUT}/cohort_summary.json", "w"), indent=1, ensure_ascii=False)
print(flow_df.drop(columns="excluded_ids").to_string(index=False)); print(flow_df[["step","excluded_ids"]].query("excluded_ids!=''").to_string(index=False))
print(json.dumps(summary, indent=1, ensure_ascii=False))
print(pd.read_csv(f"{OUT}/covariate_missing.csv").to_string(index=False))
print(pd.read_csv(f"{OUT}/covariate_levels.csv").to_string(index=False))
for f in sorted(os.listdir(OUT)):
    if f.startswith("crosstab_"): print("==", f); print(pd.read_csv(f"{OUT}/{f}", index_col=0).to_string())
