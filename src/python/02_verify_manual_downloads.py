"""수동 다운로드 3개 파일 구조·ID 매칭 검증 + cBioPortal PFS vs TCGA-CDR 대조 (2026-12-02)
실행: 프로젝트 루트에서 python src/python/02_verify_manual_downloads.py
출력: results/tables/manual_download_verification.json, results/tables/pfs_cbioportal_vs_cdr.csv
"""
import json, os
import numpy as np, pandas as pd
T = "data/raw/tcga"
cb = f"{T}/cbioportal_ucec_pancan"
pat = pd.read_csv(f"{cb}/data_clinical_patient.txt", sep="\t", comment="#", dtype=str)
smp = pd.read_csv(f"{cb}/data_clinical_sample.txt", sep="\t", comment="#", dtype=str)
expr_cols = pd.read_csv(f"{cb}/data_mrna_seq_v2_rsem.txt", sep="\t", nrows=0).columns
expr_samples = set(c for c in expr_cols if c.startswith("TCGA-"))
cb_pat = set(pat.PATIENT_ID); cb_smp = set(smp.SAMPLE_ID)
R = {}

# ---------- 1. TCGA-CDR ----------
cdr_x = f"{T}/tcga_cdr/TCGA-CDR-SupplementalTableS1.xlsx"
xl = pd.ExcelFile(cdr_x)
cdr = xl.parse("TCGA-CDR"); ext = xl.parse("ExtraEndpoints")
u = cdr[cdr["type"] == "UCEC"].copy()
notes = xl.parse("TCGA-CDR_Notes", header=None).astype(str)
R["cdr"] = dict(
    sheets=xl.sheet_names, main_sheet_shape=list(cdr.shape), main_columns=[c for c in cdr.columns],
    n_types=int(cdr["type"].nunique()), ucec_rows=int(len(u)),
    ucec_barcode_unique=bool(u.bcr_patient_barcode.is_unique),
    ucec_barcode_format_ok=bool(u.bcr_patient_barcode.str.fullmatch(r"TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}").all()),
    ucec_matched_to_cbioportal_patients=int(u.bcr_patient_barcode.isin(cb_pat).sum()),
    cbioportal_patients_not_in_cdr=sorted(cb_pat - set(u.bcr_patient_barcode)),
    cdr_ucec_not_in_cbioportal=int((~u.bcr_patient_barcode.isin(cb_pat)).sum()),
    extra_endpoints_columns=list(ext.columns),
    notes_rows_mentioning_PFI=[" | ".join(r) for r in notes.values.tolist() if any("PFI" in c for c in r)][:12],
)

# ---------- 1b. cBioPortal PFS vs CDR PFI / ExtraEndpoints PFS ----------
p = pat[["PATIENT_ID", "PFS_STATUS", "PFS_MONTHS", "OS_STATUS", "OS_MONTHS"]].copy()
p["cb_pfs_event"] = p.PFS_STATUS.str.split(":").str[0].astype(float)
p["cb_pfs_months"] = pd.to_numeric(p.PFS_MONTHS, errors="coerce")
p["cb_os_event"] = p.OS_STATUS.str.split(":").str[0].astype(float)
p["cb_os_months"] = pd.to_numeric(p.OS_MONTHS, errors="coerce")
ue = ext[ext["type"] == "UCEC"][["bcr_patient_barcode", "PFS", "PFS.time"]].rename(columns={"PFS": "cdr_PFS", "PFS.time": "cdr_PFS_time"})
m = p.merge(u[["bcr_patient_barcode", "PFI", "PFI.time", "OS", "OS.time"]], left_on="PATIENT_ID", right_on="bcr_patient_barcode", how="left")
m = m.merge(ue, on="bcr_patient_barcode", how="left")
for c in ["PFI", "PFI.time", "OS", "OS.time", "cdr_PFS", "cdr_PFS_time"]:
    m[c] = pd.to_numeric(m[c], errors="coerce")
def cmp(ev_a, t_a_months, ev_b, t_b_days):
    ok = ev_a.notna() & ev_b.notna()
    tok = t_a_months.notna() & t_b_days.notna()
    out = dict(n_both_status=int(ok.sum()), status_agree=int((ev_a[ok] == ev_b[ok]).sum()))
    for div in (30.4375, 30.4, 30.0):
        d = (t_a_months[tok] - t_b_days[tok] / div).abs()
        out[f"time_n_both"] = int(tok.sum())
        out[f"time_maxabsdiff_months_div{div}"] = float(d.max()) if len(d) else None
        out[f"time_n_absdiff_gt_0.1mo_div{div}"] = int((d > 0.1).sum())
    return out
R["pfs_comparison"] = dict(
    note="cBioPortal PFS_MONTHS(월) vs CDR time(일)/divisor. status: cBioPortal '1:...'=1",
    cb_PFS_vs_cdr_PFI=cmp(m.cb_pfs_event, m.cb_pfs_months, m.PFI, m["PFI.time"]),
    cb_PFS_vs_cdr_ExtraEndpoints_PFS=cmp(m.cb_pfs_event, m.cb_pfs_months, m.cdr_PFS, m.cdr_PFS_time),
    cb_OS_vs_cdr_OS=cmp(m.cb_os_event, m.cb_os_months, m.OS, m["OS.time"]),
    cb_PFS_STATUS_labels=p.PFS_STATUS.value_counts(dropna=False).to_dict(),
)
os.makedirs("results/tables", exist_ok=True)
m.to_csv("results/tables/pfs_cbioportal_vs_cdr.csv", index=False)

# ---------- 2. ABSOLUTE purity ----------
pu = pd.read_csv(f"{T}/purity/TCGA_mastercalls.abs_tables_JSedit.fixed.txt", sep="\t")
pu_u = pu[pu["array"].isin(cb_smp)]
pu_u_pat = pu[pu["array"].str[:12].isin(cb_pat)]
R["purity"] = dict(
    shape=list(pu.shape), columns=list(pu.columns),
    array_id_format_15char=bool(pu["array"].str.fullmatch(r"TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-\d{2}").all()),
    sample_col_prefix_matches_array=bool((pu["sample"].str[:15] == pu["array"]).all()),
    array_unique=bool(pu["array"].is_unique),
    ucec_rows_by_cbioportal_sample_id=int(len(pu_u)),
    ucec_rows_by_patient_id_any_sampletype=int(len(pu_u_pat)),
    ucec_sampletype_codes=pu_u_pat["array"].str[13:15].value_counts().to_dict(),
    ucec_call_status=pu_u["call status"].value_counts(dropna=False).to_dict(),
    ucec_purity_nonmissing=int(pd.to_numeric(pu_u["purity"], errors="coerce").notna().sum()),
    ucec_purity_min=float(pd.to_numeric(pu_u["purity"], errors="coerce").min()),
    ucec_purity_max=float(pd.to_numeric(pu_u["purity"], errors="coerce").max()),
    cbioportal_samples_without_purity=int(len(cb_smp - set(pu_u["array"]))),
    expr_samples_with_purity=int(len(expr_samples & set(pu_u["array"]))),
)

# ---------- 3. Stemness (Xena) ----------
st = pd.read_csv(f"{T}/stemness_mrnasi/StemnessScores_RNAexp_20170127.2.tsv.gz", sep="\t", index_col=0).T
st.index.name = "sample"
st_u = st[st.index.isin(cb_smp)]
st_u_pat = st[st.index.str[:12].isin(cb_pat)]
R["stemness"] = dict(
    raw_layout="행=점수 종류, 열=샘플 (wide) → 전치해서 사용",
    score_rows=list(st.columns), n_samples_all=int(len(st)),
    sample_id_format_15char=bool(st.index.str.fullmatch(r"TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-\d{2}").all()),
    sample_id_unique=bool(st.index.is_unique),
    all_sampletype_codes=st.index.str[13:15].value_counts().to_dict(),
    ucec_samples_by_cbioportal_sample_id=int(len(st_u)),
    ucec_rows_by_patient_id_any_sampletype=int(len(st_u_pat)),
    ucec_sampletype_codes=st_u_pat.index.str[13:15].value_counts().to_dict(),
    ucec_RNAss_nonmissing=int(st_u["RNAss"].notna().sum()),
    ucec_RNAss_min=float(st_u["RNAss"].min()), ucec_RNAss_max=float(st_u["RNAss"].max()),
    all_RNAss_min=float(st["RNAss"].min()), all_RNAss_max=float(st["RNAss"].max()),
    expr_samples_with_RNAss=int(len(expr_samples & set(st_u.index))),
    cbioportal_samples_without_RNAss=sorted(cb_smp - set(st_u.index)),
)
# ---------- 공통 분석 가능 집단 (참고) ----------
both = expr_samples & set(st_u.index)
R["overlap"] = dict(expr_and_RNAss=len(both),
                    expr_RNAss_purity=len(both & set(pu_u["array"])),
                    expr_RNAss_cdr=len({s for s in both if s[:12] in set(u.bcr_patient_barcode)}))
# ---------- 1c. 365/12 일수→월 환산 대조 (2026-12-02 재현성 검증 때 스크립트로 옮김; 이전에는 대화형 셀에서 추가) ----------
DIV = 365 / 12
def cmp_div(t_months, t_days):
    ok = t_months.notna() & t_days.notna(); d = (t_months[ok] - t_days[ok] / DIV).abs()
    return dict(n=int(ok.sum()), max_absdiff_months=float(d.max()), n_gt_0_01=int((d > 0.01).sum()))
okx = m.cb_pfs_event.notna() & m.cdr_PFS.notna(); dis = m[okx & (m.cb_pfs_event != m.cdr_PFS)]
ID15 = r"TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-\d{2}"
R["pfs_comparison"]["divisor_365_over_12"] = dict(
    PFS_vs_PFI=cmp_div(m.cb_pfs_months, m["PFI.time"]), OS_vs_OS=cmp_div(m.cb_os_months, m["OS.time"]),
    PFS_vs_ExtraPFS=cmp_div(m.cb_pfs_months, m.cdr_PFS_time),
    PFS_vs_ExtraPFS_status_disagree_n=int(len(dis)),
    PFS_vs_ExtraPFS_disagree_pattern=dis.groupby(["cb_pfs_event", "cdr_PFS"]).size().rename("n").reset_index().to_dict("records"),
    missing_time_patient=m.loc[m["PFI.time"].isna(), ["PATIENT_ID", "PFS_STATUS", "PFI", "PFI.time", "OS.time"]].astype(str).to_dict("records"),
    cdr_events_in_529=dict(PFI=int(m.PFI.sum()), OS=int(m.OS.sum())),
    nonstandard_ids_touching_ucec=dict(
        stemness=sorted(i for i in st.index if not pd.Series([i]).str.fullmatch(ID15).iloc[0] and i[:12] in cb_pat),
        purity=sorted(i for i in pu["array"] if not pd.Series([i]).str.fullmatch(ID15).iloc[0] and i[:12] in cb_pat)),
)
json.dump(R, open("results/tables/manual_download_verification.json", "w"), indent=1, default=str, ensure_ascii=False)
print(json.dumps(R, indent=1, default=str, ensure_ascii=False))
