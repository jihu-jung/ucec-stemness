"""10 3단계 그림 (09 실행 후)
 - fig_km_stemness_PFI_OS: 중앙값 고/저군 KM (PFI, OS) + number at risk
 - fig_forest_mRNAsi_models: 모형별 mRNAsi HR(1 SD당) forest plot (PFI, OS)
 - supp_km_subtype_PFI_OS: 아형별 KM (기술적, 검정 표시 안 함) + number at risk
 - supp_survival_diagnostics: martingale 잔차(선형성), scaled Schoenfeld 잔차(비례위험), PFI·OS
색: High #D55E00, Low #56B4E9 (아형 색과 겹치지 않음). 아형 색은 07과 동일
실행: 프로젝트 루트에서 python src/python/10_stage3_figures.py
"""
import os, sys
sys.path.insert(0, "src")  # 프로젝트 루트에서 실행
from plot_style import apply_figure_style, set_frame, panel_letter, render_check  # 프로젝트 안 스타일 파일 (2026-12-04)

import json, os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter
from statsmodels.nonparametric.smoothers_lowess import lowess

ROOT = os.environ.get("UCEC_ROOT", "."); TAB = f"{ROOT}/results/tables"; FIG = f"{ROOT}/results/figures"
os.makedirs(FIG, exist_ok=True)
ds = pd.read_csv(f"{TAB}/analysis_dataset.csv")
res = pd.read_csv(f"{TAB}/stage3_cox_results.csv")
kms = pd.read_csv(f"{TAB}/stage3_km_summary.csv")
ph = pd.read_csv(f"{TAB}/stage3_ph_tests.csv")
lin = pd.read_csv(f"{TAB}/stage3_linearity_rcs.csv")
GCOL = {"High": "#D55E00", "Low": "#56B4E9"}
SUBTYPES = ["POLE", "MSI", "CN_LOW", "CN_HIGH"]
LABEL = {"POLE": "POLE", "MSI": "MSI", "CN_LOW": "CN-low", "CN_HIGH": "CN-high"}
SCOL = {"POLE": "#0072B2", "MSI": "#009E73", "CN_LOW": "#E69F00", "CN_HIGH": "#CC79A7"}
EP = {"PFI": ("PFI_time_months", "PFI", "Progression-free interval"), "OS": ("OS_time_months", "OS", "Overall survival")}
TICKS = [0, 48, 96, 144, 192]

def style():
    if "apply_figure_style" in globals():
        apply_figure_style(sizes=(9, 8, 7))

def cohort(ep):
    t, e, _ = EP[ep]
    d = ds[ds.in_survival]
    return d[d[t].notna() & d[e].notna() & (d[t] > 0)]

def km_panel(ax, axr, groups, ep, xmax):
    t, e, name = EP[ep]
    for lab, sub, col in groups:
        km = KaplanMeierFitter().fit(sub[t], sub[e], label=lab)
        km.plot_survival_function(ax=ax, ci_show=False, color=col, lw=1.3, show_censors=True,
                                  censor_styles={"ms": 3, "marker": "|", "mew": 0.6})
    ax.set_xlim(0, xmax); ax.set_ylim(0, 1.02); ax.set_xticks(TICKS); ax.set_xlabel("")
    ax.set_ylabel(f"{name}\n(probability)")
    ax.legend(loc="lower left", handlelength=1.2)
    # number at risk
    axr.set_xlim(0, xmax); axr.set_ylim(-0.5, len(groups) - 0.5); axr.set_xticks(TICKS)
    axr.set_yticks(range(len(groups)), [g[0].split(" (")[0] for g in groups][::-1])
    for i, (lab, sub, col) in enumerate(groups[::-1]):
        for x in TICKS:
            axr.text(x, i, str(int((sub[t] >= x).sum())), ha="center", va="center", fontsize=7, color=col)
    for sp in ["top", "right", "left"]: axr.spines[sp].set_visible(False)
    axr.tick_params(axis="y", length=0, pad=16); axr.set_xlabel("Months since diagnosis")
    axr.set_title("Number at risk", fontsize=7, loc="left", pad=2)

def fig_km_stemness():
    style()
    fig = plt.figure(figsize=(7.2, 3.3))
    gs = fig.add_gridspec(2, 2, height_ratios=[3.2, 1], hspace=0.55, wspace=0.45)
    for j, ep in enumerate(["PFI", "OS"]):
        t, e, _ = EP[ep]; d = cohort(ep)
        groups = [(f"High mRNAsi ({int(d[d.stemness_group=='High'][e].sum())}/{(d.stemness_group=='High').sum()} events)", d[d.stemness_group == "High"], GCOL["High"]),
                  (f"Low mRNAsi ({int(d[d.stemness_group=='Low'][e].sum())}/{(d.stemness_group=='Low').sum()} events)", d[d.stemness_group == "Low"], GCOL["Low"])]
        ax = fig.add_subplot(gs[0, j]); axr = fig.add_subplot(gs[1, j], sharex=ax)
        km_panel(ax, axr, groups, ep, xmax=d[t].max() * 1.02)
        p = kms[(kms.endpoint == ep) & (kms.group == "High")].logrank_p.iloc[0]
        ax.text(0.98, 0.98, f"log-rank p = {p:.3f}", transform=ax.transAxes, ha="right", va="top", fontsize=7)
        ax.set_title(f"{ep}: weak separation (n={len(d)})" if ep == "PFI" else f"{ep}, secondary: weak separation (n={len(d)})")
        if "panel_letter" in globals(): panel_letter(ax, "ab"[j])
        axr.set_yticks(range(2), ["Low", "High"])
    return fig

def fig_km_subtype():
    style()
    fig = plt.figure(figsize=(7.2, 3.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[3, 1.3], hspace=0.55, wspace=0.45)
    for j, ep in enumerate(["PFI", "OS"]):
        t, e, _ = EP[ep]; d = cohort(ep); d = d[d.subtype.isin(SUBTYPES)]
        groups = [(f"{LABEL[s]} ({int(d[d.subtype==s][e].sum())}/{(d.subtype==s).sum()})", d[d.subtype == s], SCOL[s]) for s in SUBTYPES]
        ax = fig.add_subplot(gs[0, j]); axr = fig.add_subplot(gs[1, j], sharex=ax)
        km_panel(ax, axr, groups, ep, xmax=d[t].max() * 1.02)
        # 범례 대신 number-at-risk 행 이름(아형 색)에 사건/n 표기 — 곡선과 겹침 방지
        axr.set_yticks(range(4), [g[0] for g in groups][::-1])
        for tl, s in zip(axr.get_yticklabels(), SUBTYPES[::-1]): tl.set_color(SCOL[s])
        axr.set_title("Number at risk  (row label: subtype, events/n)", fontsize=7, loc="left", pad=2)
        ax.get_legend().remove()
        ax.set_title(f"{ep} by subtype, descriptive (n={len(d)})")
        if "panel_letter" in globals(): panel_letter(ax, "ab"[j])
    return fig

ROWS = [("M1_univariable", "Univariable"),
        ("M2_multivariable_A", "Multivariable (A; main)"),
        ("Sa_strat_subtype", "a  Stratified by subtype"),
        ("Sb2_purity_multivariable", "b  + tumour purity"),
        ("Sc_prolif_multivariable", "c  + proliferation score"),
        ("Sd_histology", "d  + histology"),
        ("Se2_incl_neoadj_multivariable", "e  Incl. neoadjuvant patient"),
        ("PHalt_strat_stage", "Stratified by FIGO stage (OS)"),
        ("X1_subtype_only", "Post hoc: subtype only"),
        ("X2_clinical_no_subtype", "Post hoc: clinical only")]

def fig_forest():
    style()
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.6), sharey=True, gridspec_kw={"wspace": 0.06})
    y = np.arange(len(ROWS))[::-1]
    for j, ep in enumerate(["PFI", "OS"]):
        ax = axes[j]
        for yi, (m, lab) in zip(y, ROWS):
            r = res[(res.endpoint == ep) & (res.model == m)]
            if r.empty:
                ax.text(1.0, yi, "n.a.", ha="center", va="center", fontsize=7, color="0.5"); continue
            r = r.iloc[0]
            main = m == "M2_multivariable_A"
            col = "black" if not m.startswith("X") else "0.55"
            ax.plot([r.CI_lo, r.CI_hi], [yi, yi], color=col, lw=1.0)
            ax.plot(r.HR, yi, marker="s" if main else "o", ms=5 if main else 4, color=col, mfc=col if main else "white", mew=1.0)
            ax.text(2.25, yi, f"{r.HR:.2f} ({r.CI_lo:.2f}–{r.CI_hi:.2f})  {int(r.events)}/{int(r.n)}", va="center", ha="left", fontsize=7)
        ax.axvline(1, color="0.5", lw=0.7, ls="--")
        ax.set_xscale("log"); ax.set_xlim(0.6, 7.5)  # 오른쪽 여백에 수치 열
        ax.set_xticks([0.6, 0.8, 1, 1.25, 1.6, 2.0], ["0.6", "0.8", "1", "1.25", "1.6", "2"])
        ax.minorticks_off()
        ax.set_xlabel("HR per 1 SD mRNAsi (95% CI)")
        ax.set_title("PFI (primary)" if ep == "PFI" else "OS (secondary; multivariable exploratory)")
        ax.text(2.25, len(ROWS) - 0.4, "HR (95% CI)   events/n", ha="left", va="bottom", fontsize=7, color="0.3")
        ax.set_ylim(-0.6, len(ROWS) + 0.2)
    axes[0].set_yticks(y, [lab for _, lab in ROWS])
    axes[0].tick_params(axis="y", length=0)
    return fig

def fig_diag():
    style()
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 4.6))
    for j, ep in enumerate(["PFI", "OS"]):
        m = pd.read_csv(f"{TAB}/stage3_martingale_{ep}.csv")
        ax = axes[0, j]
        ax.scatter(m.mRNAsi_perSD, m.martingale, s=5, color="0.55", lw=0)
        lw = lowess(m.martingale, m.mRNAsi_perSD, frac=0.6)
        ax.plot(lw[:, 0], lw[:, 1], color="black", lw=1.2)
        ax.axhline(0, color="0.6", lw=0.6, ls="--")
        p = lin[(lin.endpoint == ep) & (lin.model == "M2")].p_nonlinear.iloc[0]
        ax.set_title(f"{ep}: linear (spline p = {p:.2f})")
        ax.set_xlabel("mRNAsi (SD units)"); ax.set_ylabel("Martingale residual\n(model without mRNAsi)")
        sch = pd.read_csv(f"{TAB}/stage3_schoenfeld_mRNAsi_{ep}.csv").sort_values("time")
        ax = axes[1, j]
        rk = sch.time.rank().to_numpy()
        ax.scatter(rk, sch.scaled_schoenfeld_mRNAsi, s=5, color="0.55", lw=0)
        lw = lowess(sch.scaled_schoenfeld_mRNAsi, rk, frac=0.6)
        ax.plot(lw[:, 0], lw[:, 1], color="black", lw=1.2)
        pp = ph[(ph.endpoint == ep) & (ph.model == "M2_multivariable_A") & (ph.term == "mRNAsi_perSD")].p.iloc[0]
        ax.set_title(f"{ep}: proportional (p = {pp:.2f})")
        ax.set_xlabel("Event time (rank)"); ax.set_ylabel("Scaled Schoenfeld\nresidual (mRNAsi)")
        if "panel_letter" in globals():
            panel_letter(axes[0, j], "ab"[j]); panel_letter(axes[1, j], "cd"[j])
    fig.tight_layout()
    return fig

out = {}
for name, fn, fmts in [("fig_km_stemness_PFI_OS", fig_km_stemness, ("png", "pdf")),
                       ("fig_forest_mRNAsi_models", fig_forest, ("png", "pdf")),
                       ("supp_km_subtype_PFI_OS", fig_km_subtype, ("png", "pdf")),
                       ("supp_survival_diagnostics", fig_diag, ("png", "pdf"))]:
    fig = fn()
    for f in fmts:
        fig.savefig(f"{FIG}/{name}.{f}")
    out[name] = fig
