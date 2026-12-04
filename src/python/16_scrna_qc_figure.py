"""16 — QC 지표 분포 그림 (필터 전, 샘플별 임계값 표시). 입력: stage5_qc_cell_flags.csv.gz, stage5_qc_filter_steps.csv"""
import os, sys
sys.path.insert(0, "src")  # 프로젝트 루트에서 실행
from plot_style import apply_figure_style, set_frame, panel_letter, render_check  # 프로젝트 안 스타일 파일 (2026-12-04)
import numpy as np, pandas as pd, matplotlib.pyplot as plt
apply_figure_style(sizes=(9, 8, 7))
f = pd.read_csv("results/scrna/stage5_qc_cell_flags.csv.gz", index_col=0)
st = pd.read_csv("results/tables/stage5_qc_filter_steps.csv", index_col=0)
pts = sorted(f.patient.unique()); smap = f.groupby("patient")["sample"].first()
metrics = [("total_counts", "UMI per cell", True, "min_counts"), ("n_genes_by_counts", "Genes per cell", True, "min_genes"),
           ("pct_counts_mt", "Mitochondrial UMI (%)", False, "max_pct_mt")]
fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.6))
rng = np.random.default_rng(0)
for k, (ax, (col, lab, logy, tcol)) in enumerate(zip(axes, metrics)):
    data = [f.loc[f.patient == p, col].values for p in pts]
    vp = ax.violinplot([np.log10(d + 1) if logy else d for d in data], showextrema=False, widths=0.8)
    for b in vp["bodies"]: b.set_facecolor("#9db4cc"); b.set_alpha(0.8); b.set_edgecolor("none")
    for i, p in enumerate(pts):
        t = st.loc[smap[p], tcol]; y = np.log10(t + 1) if logy else t
        ax.hlines(y, i + 0.6, i + 1.4, color="#c0392b", lw=1.2)
        med = np.median(data[i]); ax.hlines(np.log10(med + 1) if logy else med, i + 0.8, i + 1.2, color="black", lw=1.5)
    ax.set_xticks(range(1, len(pts) + 1)); ax.set_xticklabels([p.replace("Patient", "P") for p in pts])
    if logy:
        ticks = [2, 3, 4, 5] if col == "total_counts" else [1, 2, 3, 4]
        ax.set_yticks(ticks); ax.set_yticklabels([f"$10^{t}$" for t in ticks])
    ax.set_ylabel(lab); ax.set_xlabel("Patient")
    panel_letter(ax, "abc"[k])
axes[2].text(1.0, 1.0, "red: per-sample threshold\nblack: median", transform=axes[2].transAxes, ha="right", va="top", fontsize=7, color="#555555")
fig.tight_layout()
# Methods:
# 1. GSE173682 endometrial tumour samples (5 patients) loaded from the GEO Cell Ranger filtered matrices; all barcodes before any filtering are shown.
# 2. Violins show the per-cell distribution per patient (UMI and gene counts on a log10 scale).
# 3. Red lines are per-sample thresholds: median minus 3 MAD of log counts / log genes (genes floor 200), median plus 3 MAD of mitochondrial %.
# 4. Black ticks are per-patient medians.
for ext in ("png", "pdf"):
    fig.savefig(f"results/figures/stage5_qc_violin.{ext}")
print(render_check(fig, final_width_in=7.2, min_pt=7))
plt.close(fig)
