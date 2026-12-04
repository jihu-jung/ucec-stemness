"""09 3단계 생존분석 (RQ2) — 탐색적 분석, 인과 해석 안 함
주 분석: PFI (생존 n=524, 다변량 완전 사례 n=502), 2차: OS (다변량 EPV 9.1 → 탐색적)
노출: mRNAsi 연속형 1 SD 증가당 (SD = 주 분석 526명 RNAss SD, cohort_summary.json), 고/저 = 주 분석 중앙값
공변량 A안: 나이(10세당) + FIGO 병기(I 기준; II, III, IV) + 등급(G1–2 기준; G3/High) + 아형(CN_LOW 기준; POLE, MSI, CN_HIGH)
점검: 선형성(제한 3차 스플라인 3 knots LRT + martingale 잔차), 비례위험(Schoenfeld, rank 시간변환)
민감도(사전 지정): a 아형 층화, b purity 보정, c 증식 점수 보정, d 조직형 포함, e 신보조요법 환자 포함
사후 탐색(연구자 해석 원칙 6 검토용, 결과는 탐색적으로만): 아형만 보정한 모형, 아형 내 mRNAsi HR
실행: 프로젝트 루트에서 python src/python/09_stage3_survival.py
출력: results/tables/stage3_*.csv, stage3_summary.json
"""
import json, os, warnings
import numpy as np, pandas as pd
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import logrank_test, multivariate_logrank_test, proportional_hazard_test
from scipy import stats
warnings.filterwarnings("ignore")

ROOT = os.environ.get("UCEC_ROOT", "."); OUT = f"{ROOT}/results/tables"
ds = pd.read_csv(f"{OUT}/analysis_dataset.csv")
cs = json.load(open(f"{OUT}/cohort_summary.json"))
SD = cs["stemness_sd_main"]; MEAN = cs["stemness_mean_main"]
pr = pd.read_csv(f"{OUT}/proliferation_score.csv")[["SAMPLE_ID", "prolif_z_main"]]
ds = ds.merge(pr, on="SAMPLE_ID", how="left")

# ---------- 설계 변수 ----------
ds["mRNAsi_perSD"] = (ds.RNAss - MEAN) / SD          # = RNAss_z_main
ds["high_stemness"] = (ds.stemness_group == "High").astype(float)
ds["age10"] = ds.age / 10
for lv in ["II", "III", "IV"]:
    ds[f"stage_{lv}"] = np.where(ds.figo_stage.isna(), np.nan, (ds.figo_stage == lv).astype(float))
ds["grade_G3High"] = np.where(ds.grade2.isna(), np.nan, (ds.grade2 == "G3/High").astype(float))
for s in ["POLE", "MSI", "CN_HIGH"]:
    ds[f"sub_{s}"] = np.where(ds.subtype.isna(), np.nan, (ds.subtype == s).astype(float))
for h in ["Serous", "Mixed"]:
    ds[f"hist_{h}"] = (ds.histology == h).astype(float)
ds["purity10"] = ds.purity * 10        # 순도 0.1 증가당
COV_A = ["age10", "stage_II", "stage_III", "stage_IV", "grade_G3High", "sub_POLE", "sub_MSI", "sub_CN_HIGH"]
COV_A_nosub = ["age10", "stage_II", "stage_III", "stage_IV", "grade_G3High"]
EP = {"PFI": ("PFI_time_months", "PFI"), "OS": ("OS_time_months", "OS")}

def surv_cohort(df, ep):
    t, e = EP[ep]
    return df[df[t].notna() & df[e].notna() & (df[t] > 0)].copy()

S = {"SD_mRNAsi_main": SD, "mean_mRNAsi_main": MEAN, "median_cut": cs["stemness_median_main"]}
rows = []; ph_rows = []

def fit(df, ep, xcols, model, label, strata=None, keep=True, extra=None):
    t, e = EP[ep]
    cols = [t, e] + xcols + ([strata] if strata else [])
    d = df[cols].dropna()
    cph = CoxPHFitter()
    cph.fit(d, duration_col=t, event_col=e, strata=[strata] if strata else None)
    r = cph.summary.loc["mRNAsi_perSD" if "mRNAsi_perSD" in xcols else xcols[0]]
    rec = dict(endpoint=ep, model=model, label=label, n=len(d), events=int(d[e].sum()),
               HR=float(np.exp(r["coef"])), CI_lo=float(np.exp(r["coef lower 95%"])), CI_hi=float(np.exp(r["coef upper 95%"])),
               p=float(r["p"]), term="mRNAsi_perSD" if "mRNAsi_perSD" in xcols else xcols[0],
               df_model=len(xcols), EPV=round(int(d[e].sum()) / len(xcols), 1), concordance=float(cph.concordance_index_),
               loglik=float(cph.log_likelihood_))
    if extra: rec.update(extra)
    if keep: rows.append(rec)
    return cph, d

def full_table(cph, ep, model):
    s = cph.summary[["coef", "exp(coef)", "exp(coef) lower 95%", "exp(coef) upper 95%", "p"]].copy()
    s.columns = ["coef", "HR", "CI_lo", "CI_hi", "p"]; s.insert(0, "model", model); s.insert(0, "endpoint", ep)
    return s.reset_index().rename(columns={"covariate": "term"})

def ph_check(cph, d, ep, model):
    t, e = EP[ep]
    res = proportional_hazard_test(cph, d, time_transform="rank")
    sm = res.summary.reset_index().rename(columns={"index": "term"})
    for _, r in sm.iterrows():
        ph_rows.append(dict(endpoint=ep, model=model, term=r["term"], chi2=float(r["test_statistic"]), p=float(r["p"])))
    return sm

def rcs_basis(x, knots):
    # Harrell 제한 3차 스플라인, 3 knots → 비선형 항 1개
    k1, k2, k3 = knots
    pos = lambda u: np.maximum(u, 0) ** 3
    return (pos(x - k1) - pos(x - k2) * (k3 - k1) / (k3 - k2) + pos(x - k3) * (k2 - k1) / (k3 - k2)) / (k3 - k1) ** 2

surv_all = ds[ds.in_survival]                       # n=524 (PFI 기준)
mv_ids = set(ds.loc[ds.in_survival_multivariable_A, "SAMPLE_ID"])
fulltabs = []; km_rows = []; lin_rows = []

for ep in ["PFI", "OS"]:
    t, e = EP[ep]
    sc = surv_cohort(surv_all, ep)
    # KM 고/저 + log-rank
    hi, lo = sc[sc.high_stemness == 1], sc[sc.high_stemness == 0]
    lr = logrank_test(hi[t], lo[t], hi[e], lo[e])
    for g, sub in [("High", hi), ("Low", lo)]:
        km = KaplanMeierFitter().fit(sub[t], sub[e])
        km_rows.append(dict(endpoint=ep, group=g, n=len(sub), events=int(sub[e].sum()),
                            median_months=float(km.median_survival_time_),
                            surv_60mo=float(km.predict(60)), logrank_chi2=float(lr.test_statistic), logrank_p=float(lr.p_value)))
    # 고/저 Cox (참고: 범주형 HR)
    fit(sc, ep, ["high_stemness"], "M0_binary", "High vs Low (단변량)")
    # M1 단변량, M2 다변량 A
    c1, d1 = fit(sc, ep, ["mRNAsi_perSD"], "M1_univariable", "단변량")
    mv = sc[sc.SAMPLE_ID.isin(mv_ids)] if ep == "PFI" else sc[sc[["age10", "figo_stage", "grade2", "subtype"]].notna().all(axis=1)]
    c2, d2 = fit(mv, ep, ["mRNAsi_perSD"] + COV_A, "M2_multivariable_A", "다변량 A안" + (" (탐색적, EPV<10)" if ep == "OS" else ""))
    fulltabs += [full_table(c1, ep, "M1_univariable"), full_table(c2, ep, "M2_multivariable_A")]
    c1b, _ = fit(mv, ep, ["mRNAsi_perSD"], "M1b_univariable_same_n", "단변량 (다변량과 같은 n)")
    ph_check(c1, d1, ep, "M1_univariable"); ph_check(c2, d2, ep, "M2_multivariable_A")
    # 선형성: RCS (3 knots at 10/50/90 백분위, 주 분석 분포) — M1, M2 각각 LRT 1 df
    knots = np.quantile(ds.loc[ds.in_main, "mRNAsi_perSD"], [0.1, 0.5, 0.9])
    for base, dd, cols, nm in [(c1, d1, ["mRNAsi_perSD"], "M1"), (c2, d2, ["mRNAsi_perSD"] + COV_A, "M2")]:
        dd = dd.copy(); dd["mRNAsi_rcs1"] = rcs_basis(dd.mRNAsi_perSD.to_numpy(), knots)
        cs_ = CoxPHFitter().fit(dd[[t, e] + cols + ["mRNAsi_rcs1"]], duration_col=t, event_col=e)
        lrt = 2 * (cs_.log_likelihood_ - base.log_likelihood_)
        lin_rows.append(dict(endpoint=ep, model=nm, n=len(dd), knots_SDunits=";".join(f"{k:.3f}" for k in knots),
                             LRT_chi2_nonlinear=float(lrt), df=1, p_nonlinear=float(stats.chi2.sf(lrt, 1))))
    # martingale 잔차: mRNAsi 뺀 A안 모형 → 잔차 저장 (그림은 10번 스크립트)
    c0 = CoxPHFitter().fit(d2[[t, e] + COV_A], duration_col=t, event_col=e)
    mres = c0.compute_residuals(d2[[t, e] + COV_A], "martingale")
    pd.DataFrame({"mRNAsi_perSD": d2.loc[mres.index, "mRNAsi_perSD"], "martingale": mres["martingale"]}).to_csv(
        f"{OUT}/stage3_martingale_{ep}.csv", index=False)
    # Schoenfeld 잔차 (그림용, mRNAsi 항)
    sch = c2.compute_residuals(d2, "scaled_schoenfeld")
    pd.DataFrame({"time": d2.loc[sch.index, t], "scaled_schoenfeld_mRNAsi": sch["mRNAsi_perSD"]}).to_csv(
        f"{OUT}/stage3_schoenfeld_mRNAsi_{ep}.csv", index=False)

    # ---------- 민감도 (사전 지정) ----------
    ca, _ = fit(mv, ep, ["mRNAsi_perSD"] + COV_A_nosub, "Sa_strat_subtype", "a 아형 층화", strata="subtype")
    pur = sc[sc.in_purity_adjusted_survival]
    fit(pur, ep, ["mRNAsi_perSD", "purity10"], "Sb1_purity_univariable", "b 순도 보정 (단변량+순도)")
    cb, db = fit(mv[mv.purity.notna()], ep, ["mRNAsi_perSD"] + COV_A + ["purity10"], "Sb2_purity_multivariable", "b 순도 보정 (A안+순도)")
    fulltabs.append(full_table(cb, ep, "Sb2_purity_multivariable"))
    cc, dc = fit(mv, ep, ["mRNAsi_perSD"] + COV_A + ["prolif_z_main"], "Sc_prolif_multivariable", "c 증식 점수 보정 (A안+증식)")
    fulltabs.append(full_table(cc, ep, "Sc_prolif_multivariable"))
    fit(sc, ep, ["mRNAsi_perSD", "prolif_z_main"], "Sc0_prolif_univariable", "c 증식 점수 보정 (단변량+증식)")
    cd, _ = fit(mv, ep, ["mRNAsi_perSD"] + COV_A + ["hist_Serous", "hist_Mixed"], "Sd_histology", "d 조직형 포함 (A안+조직형)")
    fulltabs.append(full_table(cd, ep, "Sd_histology"))
    sens = surv_cohort(ds[ds.in_sensitivity_incl_neoadjuvant], ep)
    sens_mv = sens[sens[["age10", "figo_stage", "grade2", "subtype"]].notna().all(axis=1)]
    fit(sens, ep, ["mRNAsi_perSD"], "Se1_incl_neoadj_univariable", "e 신보조요법 포함 (단변량)")
    fit(sens_mv, ep, ["mRNAsi_perSD"] + COV_A, "Se2_incl_neoadj_multivariable", "e 신보조요법 포함 (A안)")

    # PH 위반 대안 (OS 다변량에서 병기 III Schoenfeld p<0.05 확인 후 추가): FIGO 병기 층화
    if ep == "OS":
        fit(mv, ep, ["mRNAsi_perSD", "age10", "grade_G3High", "sub_POLE", "sub_MSI", "sub_CN_HIGH"],
            "PHalt_strat_stage", "PH 대안: FIGO 병기 층화 (OS, 탐색적)", strata="figo_stage")
    # ---------- 사후 탐색 ----------
    fit(mv, ep, ["mRNAsi_perSD", "sub_POLE", "sub_MSI", "sub_CN_HIGH"], "X1_subtype_only", "사후: 아형만 보정")
    fit(mv, ep, ["mRNAsi_perSD"] + COV_A_nosub, "X2_clinical_no_subtype", "사후: 임상 공변량만(아형 제외)")
    for s in ["MSI", "CN_LOW", "CN_HIGH", "POLE"]:
        q = sc[sc.subtype == s]
        if int(q[e].sum()) >= 10:
            fit(q, ep, ["mRNAsi_perSD"], f"X3_within_{s}", f"사후: {s} 내부 단변량")
        else:
            rows.append(dict(endpoint=ep, model=f"X3_within_{s}", label=f"사후: {s} 내부 단변량 — 사건 < 10, 추정 안 함",
                             n=len(q), events=int(q[e].sum()), term="mRNAsi_perSD"))
    # 상호작용 LRT (mRNAsi × 아형, POLE 포함 4범주, A안 공변량)
    dd = mv[[t, e, "mRNAsi_perSD"] + COV_A].dropna().copy()
    base = CoxPHFitter().fit(dd, duration_col=t, event_col=e)
    for s in ["POLE", "MSI", "CN_HIGH"]:
        dd[f"int_{s}"] = dd.mRNAsi_perSD * dd[f"sub_{s}"]
    inter = CoxPHFitter().fit(dd, duration_col=t, event_col=e)
    lrt = 2 * (inter.log_likelihood_ - base.log_likelihood_)
    S[f"interaction_mRNAsi_x_subtype_{ep}"] = dict(n=len(dd), LRT_chi2=float(lrt), df=3, p=float(stats.chi2.sf(lrt, 3)))
    # 아형별 KM (기술적)
    for s in ["POLE", "MSI", "CN_LOW", "CN_HIGH"]:
        q = sc[sc.subtype == s]
        km = KaplanMeierFitter().fit(q[t], q[e])
        km_rows.append(dict(endpoint=ep, group=f"subtype_{s}", n=len(q), events=int(q[e].sum()),
                            median_months=float(km.median_survival_time_), surv_60mo=float(km.predict(60))))
    q = sc[sc.subtype.notna()]
    mlr = multivariate_logrank_test(q[t], q.subtype, q[e])
    S[f"subtype_logrank_descriptive_{ep}"] = dict(n=len(q), chi2=float(mlr.test_statistic), df=3, p=float(mlr.p_value),
                                                  note="기술적 제시용, 확정 해석 안 함")
    # 증식 보정 모형 공선성 (VIF: mRNAsi를 나머지 공변량으로 회귀)
    import statsmodels.api as sm
    X = dc[["mRNAsi_perSD"] + COV_A + ["prolif_z_main"]]
    vif = {}
    for col in ["mRNAsi_perSD", "prolif_z_main"]:
        r2 = sm.OLS(X[col], sm.add_constant(X.drop(columns=col))).fit().rsquared
        vif[col] = float(1 / (1 - r2))
    S[f"VIF_prolif_model_{ep}"] = vif

res = pd.DataFrame(rows)
res.to_csv(f"{OUT}/stage3_cox_results.csv", index=False)
pd.concat(fulltabs).to_csv(f"{OUT}/stage3_cox_full_coefficients.csv", index=False)
pd.DataFrame(ph_rows).to_csv(f"{OUT}/stage3_ph_tests.csv", index=False)
pd.DataFrame(lin_rows).to_csv(f"{OUT}/stage3_linearity_rcs.csv", index=False)
pd.DataFrame(km_rows).to_csv(f"{OUT}/stage3_km_summary.csv", index=False)
json.dump(S, open(f"{OUT}/stage3_summary.json", "w"), indent=1, ensure_ascii=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
show = ["endpoint", "model", "n", "events", "HR", "CI_lo", "CI_hi", "p", "EPV"]
print(res[show].to_string(index=False, float_format=lambda x: f"{x:.3g}"))
print(pd.DataFrame(km_rows).to_string(index=False, float_format=lambda x: f"{x:.3g}"))
print(pd.DataFrame(lin_rows).to_string(index=False, float_format=lambda x: f"{x:.3g}"))
ph = pd.DataFrame(ph_rows); print(ph.to_string(index=False, float_format=lambda x: f"{x:.3g}"))
print(json.dumps(S, indent=1, ensure_ascii=False))
