"""06 2단계: 기술통계 + RQ1 (분자아형별 mRNAsi 비교) — 탐색적 분석
입력: results/tables/analysis_dataset.csv (05 생성)
사전 규칙 (analysis_plan 5.3):
  - 아형별 Shapiro–Wilk + Brown–Forsythe(Levene, center=median)
  - 모든 아형 정규(p>=0.05) & 등분산(p>=0.05) → one-way ANOVA + Tukey HSD
  - 모든 아형 정규 & 이분산 → Welch ANOVA + Games–Howell
  - 그 외 → Kruskal–Wallis + Dunn(타이 보정) + BH
  - 효과크기: 전체 epsilon^2 (KW) 또는 eta^2 (ANOVA), 쌍별 중앙값 차이 + 부트스트랩 95% CI (2,000회, seed 20261202)
  - 순도: Spearman(RNAss, purity), 보정 모형 OLS RNAss ~ C(subtype) + purity (HC3 SE)
  - 민감도: 신보조요법 환자 포함 집단에서 같은 검정
실행: 프로젝트 루트에서 python src/python/06_stage2_descriptives_rq1.py
출력: results/tables/ 아래 table1_*.csv, rq1_*.csv, stage2_summary.json
"""
import json, os, itertools
import numpy as np, pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

ROOT = os.environ.get("UCEC_ROOT", "."); OUT = f"{ROOT}/results/tables"
SEED = 20261202
SUBTYPES = ["POLE", "MSI", "CN_LOW", "CN_HIGH"]
ds = pd.read_csv(f"{OUT}/analysis_dataset.csv")
main = ds[ds.in_main].copy()
S = {}

# ---------- Table 1 (주 분석 n=526, stemness 고/저 및 전체) ----------
def cat_rows(df, var, levels, label):
    rows = []
    for g, sub in [("Overall", df)] + [(k, df[df.stemness_group == k]) for k in ["Low", "High"]]:
        n = len(sub)
        for lv in levels + ["Missing"]:
            c = int(sub[var].isna().sum()) if lv == "Missing" else int((sub[var] == lv).sum())
            rows.append(dict(variable=label, level=lv, group=g, value=f"{c} ({100*c/n:.1f}%)"))
    return rows
def cont_rows(df, var, label, fmt="{:.1f}"):
    rows = []
    for g, sub in [("Overall", df)] + [(k, df[df.stemness_group == k]) for k in ["Low", "High"]]:
        x = sub[var].dropna()
        q = x.quantile([.25, .5, .75])
        rows.append(dict(variable=label, level="median (IQR)", group=g,
                         value=f"{fmt.format(q[.5])} ({fmt.format(q[.25])}–{fmt.format(q[.75])})"))
        rows.append(dict(variable=label, level="Missing", group=g, value=f"{int(sub[var].isna().sum())}"))
    return rows
t1 = []
t1 += [dict(variable="n", level="", group=g, value=str(len(s))) for g, s in [("Overall", main), ("Low", main[main.stemness_group == "Low"]), ("High", main[main.stemness_group == "High"])]]
t1 += cont_rows(main, "RNAss", "mRNAsi (RNAss)", "{:.3f}")
t1 += cont_rows(main, "age", "Age (years)")
t1 += cat_rows(main, "subtype", SUBTYPES, "Molecular subtype")
t1 += cat_rows(main, "histology", ["Endometrioid", "Serous", "Mixed"], "Histology")
t1 += cat_rows(main, "figo_stage", ["I", "II", "III", "IV"], "FIGO stage")
t1 += cat_rows(main, "grade4", ["G1", "G2", "G3", "High Grade"], "Grade")
t1 += cont_rows(main, "purity", "ABSOLUTE purity", "{:.2f}")
t1 = pd.DataFrame(t1).pivot_table(index=["variable", "level"], columns="group", values="value", aggfunc="first", sort=False)[["Overall", "Low", "High"]]
t1.to_csv(f"{OUT}/table1_by_stemness_group.csv")
S["stemness_median_cut"] = json.load(open(f"{OUT}/cohort_summary.json"))["stemness_median_main"]

# ---------- RQ1 ----------
def rq1(df, tag):
    r = {}
    d = df[df.subtype.isin(SUBTYPES)].copy()
    r["n"] = len(d); r["n_subtype_missing_excluded"] = int(df.subtype.isna().sum())
    groups = [d.loc[d.subtype == s, "RNAss"].to_numpy() for s in SUBTYPES]
    desc = pd.DataFrame([dict(subtype=s, n=len(g), mean=g.mean(), sd=g.std(ddof=1), median=np.median(g),
                              q1=np.quantile(g, .25), q3=np.quantile(g, .75), min=g.min(), max=g.max(),
                              skewness=stats.skew(g), shapiro_W=stats.shapiro(g).statistic, shapiro_p=stats.shapiro(g).pvalue)
                         for s, g in zip(SUBTYPES, groups)])
    lev = stats.levene(*groups, center="median")
    r["brown_forsythe_W"] = float(lev.statistic); r["brown_forsythe_p"] = float(lev.pvalue)
    normal = bool((desc.shapiro_p >= 0.05).all()); equal_var = bool(lev.pvalue >= 0.05)
    r["all_groups_normal"] = normal; r["equal_variance"] = equal_var
    N = len(d); k = len(groups)
    if normal and equal_var:
        r["test_selected"] = "one-way ANOVA + Tukey HSD"
    elif normal:
        r["test_selected"] = "Welch ANOVA + Games-Howell"
    else:
        r["test_selected"] = "Kruskal-Wallis + Dunn (BH)"
    # 규칙대로 선택된 검정 수행 (다른 검정은 참고로도 계산하지 않음 — 사후 선택 방지)
    if r["test_selected"].startswith("Kruskal"):
        H = stats.kruskal(*groups)
        r["omnibus_stat_H"] = float(H.statistic); r["omnibus_df"] = k - 1; r["omnibus_p"] = float(H.pvalue)
        r["epsilon_squared"] = float(H.statistic / (N - 1))
        # Dunn (타이 보정) — 평균 순위 비교
        ranks = stats.rankdata(d.RNAss.to_numpy()); d["rank"] = ranks
        _, tcounts = np.unique(d.RNAss.to_numpy(), return_counts=True)
        tie = np.sum(tcounts**3 - tcounts) / (12 * (N - 1))
        mr = d.groupby("subtype")["rank"].mean(); ns = d.subtype.value_counts()
        pairs = []
        for a, b in itertools.combinations(SUBTYPES, 2):
            se = np.sqrt((N * (N + 1) / 12 - tie) * (1 / ns[a] + 1 / ns[b]))
            z = (mr[a] - mr[b]) / se
            pairs.append(dict(group1=a, group2=b, mean_rank1=mr[a], mean_rank2=mr[b], z=z, p_raw=2 * stats.norm.sf(abs(z))))
    else:
        raise RuntimeError("사전 규칙상 ANOVA 계열 선택됨 — 해당 분기 구현 후 재실행 필요")
    pw = pd.DataFrame(pairs)
    pw["p_BH"] = multipletests(pw.p_raw, method="fdr_bh")[1]
    # 쌍별 중앙값 차이 + 부트스트랩 CI
    rng = np.random.default_rng(SEED); B = 2000
    g = {s: d.loc[d.subtype == s, "RNAss"].to_numpy() for s in SUBTYPES}
    diffs, lo, hi = [], [], []
    for a, b in zip(pw.group1, pw.group2):
        obs = np.median(g[b]) - np.median(g[a])
        boot = np.array([np.median(rng.choice(g[b], len(g[b]))) - np.median(rng.choice(g[a], len(g[a]))) for _ in range(B)])
        diffs.append(obs); lo.append(np.quantile(boot, .025)); hi.append(np.quantile(boot, .975))
    pw["median_diff_group2_minus_group1"] = diffs; pw["boot95_lo"] = lo; pw["boot95_hi"] = hi
    desc.to_csv(f"{OUT}/rq1_descriptives_by_subtype_{tag}.csv", index=False)
    pw.to_csv(f"{OUT}/rq1_pairwise_{tag}.csv", index=False)
    return r, desc, pw

S["rq1_main"], desc_main, pw_main = rq1(main, "main")
sens = ds[ds.in_sensitivity_incl_neoadjuvant].copy()
S["rq1_sensitivity_incl_neoadjuvant"], _, pw_sens = rq1(sens, "sensitivity_incl_neoadjuvant")

# ---------- 순도 ----------
pp = main.dropna(subset=["purity"])
rho = stats.spearmanr(pp.RNAss, pp.purity)
S["purity_spearman_all"] = dict(n=len(pp), rho=float(rho.statistic), p=float(rho.pvalue))
bysub = []
for s in SUBTYPES:
    q = pp[pp.subtype == s]; rr = stats.spearmanr(q.RNAss, q.purity)
    bysub.append(dict(subtype=s, n=len(q), rho=rr.statistic, p=rr.pvalue))
pd.DataFrame(bysub).to_csv(f"{OUT}/rq1_purity_spearman_by_subtype.csv", index=False)
S["purity_by_subtype_kruskal"] = dict(zip(["H", "p"], map(float, stats.kruskal(*[pp.loc[pp.subtype == s, "purity"] for s in SUBTYPES]))))
pa = pp[pp.subtype.isin(SUBTYPES)].copy()
pa["subtype"] = pd.Categorical(pa.subtype, categories=["CN_LOW", "POLE", "MSI", "CN_HIGH"])
m0 = smf.ols("RNAss ~ C(subtype)", data=pa).fit(cov_type="HC3")
m1 = smf.ols("RNAss ~ C(subtype) + purity", data=pa).fit(cov_type="HC3")
coef = pd.DataFrame({"model": ["unadjusted"] * len(m0.params) + ["purity_adjusted"] * len(m1.params),
                     "term": list(m0.params.index) + list(m1.params.index),
                     "estimate": list(m0.params) + list(m1.params),
                     "ci_lo": list(m0.conf_int()[0]) + list(m1.conf_int()[0]),
                     "ci_hi": list(m0.conf_int()[1]) + list(m1.conf_int()[1]),
                     "p": list(m0.pvalues) + list(m1.pvalues)})
coef.to_csv(f"{OUT}/rq1_purity_adjusted_ols.csv", index=False)
wt0 = m0.wald_test("C(subtype)[T.POLE] = C(subtype)[T.MSI] = C(subtype)[T.CN_HIGH] = 0", scalar=True)
wt1 = m1.wald_test("C(subtype)[T.POLE] = C(subtype)[T.MSI] = C(subtype)[T.CN_HIGH] = 0", scalar=True)
S["purity_adjusted_ols"] = dict(n=int(m1.nobs), reference="CN_LOW", cov_type="HC3",
                                subtype_wald_unadjusted=dict(F=float(wt0.statistic), p=float(wt0.pvalue)),
                                subtype_wald_purity_adjusted=dict(F=float(wt1.statistic), p=float(wt1.pvalue)),
                                purity_coef=float(m1.params["purity"]), purity_p=float(m1.pvalues["purity"]),
                                r2_unadjusted=float(m0.rsquared), r2_adjusted=float(m1.rsquared))
json.dump(S, open(f"{OUT}/stage2_summary.json", "w"), indent=1, ensure_ascii=False, default=float)
pd.set_option("display.width", 220)
print(t1.to_string()); print(desc_main.round(4).to_string(index=False)); print(pw_main.round(5).to_string(index=False))
print(pw_sens[["group1", "group2", "p_BH", "median_diff_group2_minus_group1"]].round(5).to_string(index=False))
print(pd.DataFrame(bysub).round(4).to_string(index=False)); print(coef.round(4).to_string(index=False))
print(json.dumps(S, indent=1, ensure_ascii=False, default=float))
