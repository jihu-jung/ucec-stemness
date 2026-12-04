"""23 — Fig 1: (a) 연구 설계 모식도, (b) 샘플 흐름도. 숫자는 모두 결과 파일에서 읽음 (손으로 적지 않음)
입력: results/tables/sample_flow.csv, cohort_summary.json, stage2_summary.json, stage4_summary.json, stage5_qc_filter_steps.csv, stage5_qc_summary.json, stage5_celltype_composition_by_patient.csv
출력: results/figures/fig1_design_flow.png/.pdf"""
import os, sys, json
sys.path.insert(0, "src")
from plot_style import apply_figure_style, render_check
import pandas as pd, matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

T = "results/tables"
flow = pd.read_csv(f"{T}/sample_flow.csv")
cs = json.load(open(f"{T}/cohort_summary.json")); s2 = json.load(open(f"{T}/stage2_summary.json")); s4 = json.load(open(f"{T}/stage4_summary.json"))
qc = pd.read_csv(f"{T}/stage5_qc_filter_steps.csv"); qs = json.load(open(f"{T}/stage5_qc_summary.json"))
ct = pd.read_csv(f"{T}/stage5_celltype_composition_by_patient.csv", index_col=0)
def step(cohort, i): return flow[flow.cohort == cohort].iloc[i]
n_all = int(step("all", 0).n_after); m = flow[flow.cohort == "main"]
ex_expr = int(m.iloc[1].n_excluded); ex_neo = int(m.iloc[3].n_excluded); n_main = cs["n"]["main"]
sv = flow[flow.cohort == "survival"]; ex_surv = int(sv.n_excluded.sum()); n_surv = cs["n"]["survival"]
ex_cov = int(step("survival_multivariable_A", 0).n_excluded); n_mv = cs["n"]["survival_multivariable_A"]
ev = cs["events"]; n_rq1 = s2["rq1_main"]["n"]; n_de = s4["n_samples"]; n_pur = cs["n"]["purity_adjusted"]
sc_in = int(qc.n_input.sum()); sc_qc = int(qc.n_after_qc.sum()); sc_fin = qs["n_cells_final"]
rm_g, rm_c, rm_m, rm_d = int(qc.removed_low_genes.sum()), int(qc.removed_low_counts.sum()), int(qc.removed_high_mt.sum()), int(qc.removed_doublet.sum())
n_types = len(ct)

apply_figure_style(sizes=(8, 7, 7))
fig = plt.figure(figsize=(7.2, 7.4))
C_DATA, C_AN, C_BOX, C_EX = "#e8eef5", "#fbeee0", "#f4f4f4", "#fdecea"
def box(ax, x, y, w, h, text, fc, fs=7, bold_first=True, ha="center"):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.008,rounding_size=0.012", fc=fc, ec="#555555", lw=0.6))
    lines = text.split("\n")
    if bold_first:
        ax.text(x + (w / 2 if ha == "center" else 0.012), y + h - 0.012, lines[0], ha=ha, va="top", fontsize=fs, fontweight="bold")
        if len(lines) > 1:
            ax.text(x + (w / 2 if ha == "center" else 0.012), y + h - 0.012 - 0.042, "\n".join(lines[1:]), ha=ha, va="top", fontsize=fs, linespacing=1.25)
    else:
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs, linespacing=1.25)
def arrow(ax, x0, y0, x1, y1, color="#555555"):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle="-|>", lw=0.7, color=color, shrinkA=0, shrinkB=0, mutation_scale=7))

# ---------- (a) 연구 설계 ----------
axa = fig.add_axes([0.0, 0.50, 1.0, 0.48]); axa.set_xlim(0, 1); axa.set_ylim(0, 1); axa.axis("off")
axa.text(0.005, 1.0, "a", fontsize=9, fontweight="bold", va="top")
axa.text(0.13, 0.995, "Public data", ha="center", va="top", fontsize=8, color="#333333")
axa.text(0.63, 0.995, "Analyses (all exploratory)", ha="center", va="top", fontsize=8, color="#333333")
data = [("TCGA-UCEC PanCanAtlas\n(cBioPortal)\nRNA-seq, subtype, clinical", 0.80),
        ("Stemness index (mRNAsi)\nUCSC Xena RNAss\n(Malta 2018)", 0.62),
        ("TCGA-CDR\nPFI (primary), OS", 0.46),
        ("ABSOLUTE purity", 0.33),
        ("GSE173682 scRNA-seq\n5 endometrioid primary\ntumours (Regner 2021)", 0.08)]
hts = {0.80: 0.15, 0.62: 0.14, 0.46: 0.11, 0.33: 0.08, 0.08: 0.15}
for t, y in data: box(axa, 0.02, y, 0.22, hts[y], t, C_DATA)
an = [("RQ1  mRNAsi by molecular subtype", f"Kruskal–Wallis + Dunn (BH); n = {n_rq1}", 0.80),
      ("RQ2  mRNAsi and survival", f"Cox per SD of mRNAsi: univariable, multivariable\n(age, FIGO stage, grade, subtype); sensitivity a–e; n = {n_mv}–{n_surv}", 0.585),
      ("Bulk expression programmes", f"limma-trend (high vs low, + subtype), Hallmark GSEA;\npurity-adjusted sensitivity; signatures for scRNA; n = {n_de}", 0.37),
      ("RQ3  Single-cell localisation", f"QC, Harmony, marker annotation; module scores;\npatient-level summaries; {sc_fin:,} cells", 0.08)]
for t1, t2, y in an:
    box(axa, 0.33, y, 0.62, 0.15, t1 + "\n" + t2, C_AN, ha="left")
for (_, yd), tgt in zip(data, [[0.80, 0.585, 0.37], [0.80, 0.585, 0.37], [0.585], [0.37], [0.08]]):
    for ya in tgt:
        arrow(axa, 0.24, yd + hts[yd] / 2, 0.33, ya + 0.075)
arrow(axa, 0.64, 0.37, 0.64, 0.23, color="#aa5500")
axa.text(0.655, 0.30, "up / down signatures", fontsize=7, color="#aa5500", va="center")

# ---------- (b) 흐름도 ----------
axb = fig.add_axes([0.0, 0.0, 1.0, 0.48]); axb.set_xlim(0, 1); axb.set_ylim(0, 1); axb.axis("off")
axb.text(0.005, 1.0, "b", fontsize=9, fontweight="bold", va="top")
axb.text(0.27, 0.985, "TCGA-UCEC (bulk)", ha="center", va="top", fontsize=8, color="#333333")
axb.text(0.80, 0.985, "GSE173682 (single cell)", ha="center", va="top", fontsize=8, color="#333333")
W, X = 0.40, 0.02
YS, BH = [0.84, 0.61, 0.38, 0.15], 0.11
tc = [f"Primary tumours, one per patient\nn = {n_all}",
      f"Main cohort\nn = {n_main}  (High {cs['n_by_group_main']['High']} / Low {cs['n_by_group_main']['Low']}; median split)",
      f"Survival cohort\nn = {n_surv}  (PFI events {ev['PFI_survival']}, OS events {ev['OS_survival']})",
      f"Multivariable complete cases\nn = {n_mv}  (PFI events {ev['PFI_multivariable_A']}, OS events {ev['OS_multivariable_A']})"]
for t_, y in zip(tc, YS): box(axb, X, y, W, BH, t_, C_BOX)
exs = [f"Excluded: no expression ({ex_expr}); neoadjuvant therapy ({ex_neo})",
       f"Excluded: PFI missing or time = 0 ({ex_surv})",
       f"Excluded: missing covariate ({ex_cov})"]
AX = X + 0.05
for i, t_ in enumerate(exs):
    arrow(axb, AX, YS[i], AX, YS[i + 1] + BH)
    axb.text(AX + 0.015, (YS[i] + YS[i + 1] + BH) / 2, t_, fontsize=7, va="center", color="#8b2e2e")
axb.text(X, 0.10, f"Within the main cohort: RQ1 and DE n = {n_rq1} (subtype known);\npurity-adjusted analyses n = {n_pur}", fontsize=7, va="top", color="#333333")
X2, W2 = 0.54, 0.44
sc = [f"Endometrial tumour samples\n5 patients, 5 samples, {sc_in:,} barcodes",
      f"After per-sample QC (3 MAD)\n{sc_qc:,} cells",
      f"After doublet removal (Scrublet > 0.25)\n{sc_fin:,} cells, {n_types} cell types"]
for t_, y in zip(sc, YS): box(axb, X2, y, W2, BH, t_, C_BOX)
sx = [f"Removed (in order): low UMI ({rm_c:,}), low genes ({rm_g:,}),\nhigh mitochondrial % ({rm_m:,})", f"Removed: predicted doublets ({rm_d:,})"]
AX2 = X2 + 0.05
for i, t_ in enumerate(sx):
    arrow(axb, AX2, YS[i], AX2, YS[i + 1] + BH)
    axb.text(AX2 + 0.015, (YS[i] + YS[i + 1] + BH) / 2, t_, fontsize=7, va="center", color="#8b2e2e")
axb.text(X2, 0.32, "Not used: ovarian samples, Patient 6 (ovarian metastasis),\nscATAC-seq. No normal endometrium in this dataset", fontsize=7, va="top", color="#333333")
# Methods:
# 1. Schematic of data sources and analyses; no data are plotted in panel a.
# 2. Panel b counts are read from results/tables (sample_flow.csv, cohort_summary.json, stage2/4 summaries, stage5 QC tables).
# 3. QC removals are counted sequentially (low UMI, then low genes, then high mitochondrial %), then doublets; listed in that order.
import matplotlib as mpl; mpl.rcParams["savefig.bbox"] = None  # 7.2 in 폭 그대로 저장
fig.savefig("results/figures/fig1_design_flow.png"); fig.savefig("results/figures/fig1_design_flow.pdf")
print(render_check(fig, bbox_inches="none", final_width_in=7.2, min_pt=7)); plt.close(fig)
print(dict(n_all=n_all, n_main=n_main, n_surv=n_surv, n_mv=n_mv, sc_in=sc_in, sc_qc=sc_qc, sc_fin=sc_fin))
