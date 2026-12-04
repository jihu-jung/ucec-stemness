"""공변량 공선성(Cramér's V)·complete-case n·EPV 계산 (2026-12-02)
실행: 프로젝트 루트에서 python src/python/04_covariate_epv.py  (03 실행 후)
출력: results/tables/covariate_association.csv, results/tables/cox_covariate_options_epv.csv
"""
import re, numpy as np, pandas as pd
T = "data/raw/tcga"; OUT = "results/tables"
pat = pd.read_csv(f"{T}/cbioportal_ucec_pancan/data_clinical_patient.txt", sep="\t", comment="#", dtype=str).set_index("PATIENT_ID")
smp = pd.read_csv(f"{T}/cbioportal_ucec_pancan/data_clinical_sample.txt", sep="\t", comment="#", dtype=str).set_index("PATIENT_ID")
cdr = pd.read_excel(f"{T}/tcga_cdr/TCGA-CDR-SupplementalTableS1.xlsx", sheet_name="TCGA-CDR")
cdr = cdr[cdr.type == "UCEC"].set_index("bcr_patient_barcode")
mem = pd.read_csv(f"{OUT}/cohort_membership.csv")
def major(s):
    m = re.match(r"Stage (IV|III|II|I)", s) if isinstance(s, str) else None
    return m.group(1) if m else np.nan
def build(ids):
    d = pd.DataFrame(index=ids)
    d["subtype"] = pat.loc[ids, "SUBTYPE"]
    d["age"] = pd.to_numeric(pat.loc[ids, "AGE"], errors="coerce")
    d["stage4"] = cdr.loc[ids, "clinical_stage"].map(major)
    d["stage3"] = d.stage4.replace({"IV": "III-IV", "III": "III-IV"})
    d["grade4"] = smp.loc[ids, "GRADE"]
    d["grade2"] = d.grade4.map({"G1": "G1-2", "G2": "G1-2", "G3": "G3/High", "High Grade": "G3/High"})
    d["histology"] = smp.loc[ids, "CANCER_TYPE_DETAILED"]
    d["PFI"] = pd.to_numeric(cdr.loc[ids, "PFI"]); d["OS"] = pd.to_numeric(cdr.loc[ids, "OS"])
    return d
main = build(mem.query("in_main").PATIENT_ID.values); surv = build(mem.query("in_survival").PATIENT_ID.values)
def cramers_v(a, b):
    # Pearson 카이제곱(연속성 보정 없음)을 numpy로 직접 계산 — scipy 미설치 환경
    t = pd.crosstab(a, b).values.astype(float); n = t.sum()
    exp = np.outer(t.sum(1), t.sum(0)) / n
    chi2 = ((t - exp) ** 2 / exp).sum()
    return np.sqrt(chi2 / (n * (min(t.shape) - 1)))
pairs = [("subtype", "histology"), ("subtype", "grade4"), ("histology", "grade4"), ("subtype", "stage4"), ("histology", "stage4"), ("grade4", "stage4")]
assoc = []
for a, b in pairs:
    x = main[[a, b]].dropna()
    assoc.append(dict(var1=a, var2=b, n=len(x), cramers_v=round(cramers_v(x[a], x[b]), 3)))
pd.DataFrame(assoc).to_csv(f"{OUT}/covariate_association.csv", index=False)
opts = {
 "A0 원안: mRNAsi+age+stage4+grade4+subtype": (["age", "stage4", "grade4", "subtype"], 1 + 1 + 3 + 3 + 3),
 "A 권장: mRNAsi+age+stage4+grade2+subtype": (["age", "stage4", "grade2", "subtype"], 1 + 1 + 3 + 1 + 3),
 "B: mRNAsi+age+stage3+grade2+subtype": (["age", "stage3", "grade2", "subtype"], 1 + 1 + 2 + 1 + 3),
 "C: mRNAsi+age+stage4+subtype (등급 제외)": (["age", "stage4", "subtype"], 1 + 1 + 3 + 3),
 "M1 단변량: mRNAsi": ([], 1),
}
rows = []
for name, (vars_, df_) in opts.items():
    for ep in ["PFI", "OS"]:
        x = surv.dropna(subset=vars_ + [ep]); ev = int(x[ep].sum())
        rows.append(dict(option=name, endpoint=ep, df=df_, n_complete=len(x), events=ev, EPV=round(ev / df_, 1)))
ep_df = pd.DataFrame(rows); ep_df.to_csv(f"{OUT}/cox_covariate_options_epv.csv", index=False)
print(pd.DataFrame(assoc).to_string(index=False)); print(ep_df.to_string(index=False))
x = surv.dropna(subset=["subtype"])
print("subtype별 PFI 사건(survival, subtype 비결측):", x.groupby("subtype").PFI.agg(["size", "sum"]).to_dict("index"))
print("stage4별 PFI:", surv.groupby("stage4").PFI.agg(["size", "sum"]).to_dict("index"))
print("grade4별 PFI:", surv.groupby("grade4").PFI.agg(["size", "sum"]).to_dict("index"))
