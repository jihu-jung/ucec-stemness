"""07 2단계 그림
 - Fig: 분자아형별 mRNAsi (box + 점), 주 분석 중 아형 있는 506명 → results/figures/fig_rq1_mrnasi_by_subtype.png/.pdf
 - Supp: mRNAsi vs ABSOLUTE purity (아형별 색) → results/figures/supp_mrnasi_vs_purity.png/.pdf
 - QC: 아형별 히스토그램 + Q-Q (검정 선택 근거) → results/figures/qc_rq1_distribution_by_subtype.png
색 (프로젝트 전체 고정, Okabe–Ito): POLE #0072B2, MSI #009E73, CN_LOW #E69F00, CN_HIGH #CC79A7
실행: 프로젝트 루트에서 python src/python/07_stage2_figures.py (06 실행 후)
"""
import os, sys
sys.path.insert(0, "src")  # 프로젝트 루트에서 실행
from plot_style import apply_figure_style, set_frame, panel_letter, render_check  # 프로젝트 안 스타일 파일 (2026-12-04)

import json, os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats

ROOT = os.environ.get("UCEC_ROOT", "."); TAB = f"{ROOT}/results/tables"; FIG = f"{ROOT}/results/figures"
os.makedirs(FIG, exist_ok=True)
SUBTYPES = ["POLE", "MSI", "CN_LOW", "CN_HIGH"]
LABEL = {"POLE": "POLE", "MSI": "MSI", "CN_LOW": "CN-low", "CN_HIGH": "CN-high"}
COL = {"POLE": "#0072B2", "MSI": "#009E73", "CN_LOW": "#E69F00", "CN_HIGH": "#CC79A7"}
ds = pd.read_csv(f"{TAB}/analysis_dataset.csv")
main = ds[ds.in_main & ds.subtype.isin(SUBTYPES)]
S = json.load(open(f"{TAB}/stage2_summary.json"))
rng = np.random.default_rng(20261202)

def style():
    if "apply_figure_style" in globals():
        apply_figure_style(sizes=(9, 8, 7))
    else:
        plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8,
                             "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False,
                             "axes.spines.right": False, "savefig.dpi": 400, "savefig.bbox": "tight",
                             "pdf.fonttype": 42, "legend.frameon": False, "axes.titlelocation": "left"})

def fig_subtype():
    style()
    fig, ax = plt.subplots(figsize=(3.5, 2.9))
    vals = [main.loc[main.subtype == s, "RNAss"].to_numpy() for s in SUBTYPES]
    bp = ax.boxplot(vals, positions=range(4), widths=0.55, showfliers=False, patch_artist=True,
                    medianprops=dict(color="black", lw=1.2), whiskerprops=dict(lw=0.8), capprops=dict(lw=0.8),
                    boxprops=dict(lw=0.8))
    for patch, s in zip(bp["boxes"], SUBTYPES):
        patch.set_facecolor("white"); patch.set_edgecolor("black")
    for i, (s, v) in enumerate(zip(SUBTYPES, vals)):
        ax.scatter(i + rng.uniform(-0.18, 0.18, len(v)), v, s=6, color=COL[s], alpha=0.55, lw=0, zorder=3)
    ax.set_xticks(range(4), [f"{LABEL[s]}\n(n={len(v)})" for s, v in zip(SUBTYPES, vals)])
    ax.set_ylabel("mRNAsi (stemness index)")
    ax.set_title("mRNAsi is lowest in CN-low tumours")
    r = S["rq1_main"]
    ax.text(0.98, 0.02, f"Kruskal–Wallis p = {r['omnibus_p']:.1e}, ε² = {r['epsilon_squared']:.2f}",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=7)
    ax.set_ylim(0.0, 0.72)  # 하단 여백에 검정 결과 문구 (데이터 최솟값 0.10 위로 겹치지 않음)
    return fig, ax

def fig_purity():
    style()
    fig, ax = plt.subplots(figsize=(3.5, 2.9))
    p = main.dropna(subset=["purity"])
    for s in SUBTYPES:
        q = p[p.subtype == s]
        ax.scatter(q.purity, q.RNAss, s=7, color=COL[s], alpha=0.6, lw=0, label=f"{LABEL[s]} ({len(q)})")
    ax.set_xlabel("Tumour purity (ABSOLUTE)"); ax.set_ylabel("mRNAsi (stemness index)")
    ps = S["purity_spearman_all"]
    ax.set_title("mRNAsi rises weakly with purity")
    ax.text(0.02, 0.98, f"Spearman ρ = {ps['rho']:.2f} (n = {ps['n']})", transform=ax.transAxes, ha="left", va="top", fontsize=8)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, handletextpad=0.2, columnspacing=1.0, markerscale=1.8)
    ax.margins(0.04)
    return fig, ax

def fig_qc():
    style()
    fig, axes = plt.subplots(2, 4, figsize=(7.2, 3.6))
    for j, s in enumerate(SUBTYPES):
        v = main.loc[main.subtype == s, "RNAss"].to_numpy()
        axes[0, j].hist(v, bins=15, color=COL[s], alpha=0.8)
        axes[0, j].set_title(f"{LABEL[s]} (n={len(v)})")
        (osm, osr), (sl, ic, _) = stats.probplot(v, dist="norm")
        axes[1, j].scatter(osm, osr, s=5, color=COL[s], lw=0)
        axes[1, j].plot(osm, sl * osm + ic, color="black", lw=0.8)
        sw = stats.shapiro(v)
        axes[1, j].text(0.03, 0.97, f"Shapiro p={sw.pvalue:.3f}", transform=axes[1, j].transAxes, va="top", fontsize=7)
        axes[0, j].set_xlabel("mRNAsi"); axes[1, j].set_xlabel("Normal quantile")
    axes[0, 0].set_ylabel("Tumours"); axes[1, 0].set_ylabel("mRNAsi")
    fig.tight_layout()
    return fig, axes

out = {}
for name, fn, formats in [("fig_rq1_mrnasi_by_subtype", fig_subtype, ("png", "pdf")),
                          ("supp_mrnasi_vs_purity", fig_purity, ("png", "pdf")),
                          ("qc_rq1_distribution_by_subtype", fig_qc, ("png",))]:
    fig, _ = fn()
    for fmt in formats:
        fig.savefig(f"{FIG}/{name}.{fmt}")
    out[name] = fig
