"""21 — 시그니처 점수 그림·표 (환자 단위 요약), 상피 세포주기 단계별 점수, 상향 유전자 세포 유형별 검출 비율.
입력: results/scrna/stage5_cell_scores.csv.gz, stage5_annotated.h5ad, results/tables/stage5_scores_patient_celltype_mean.csv
세포 단위 검정·p-value 없음. 점은 환자별 평균 (세포 20개 이상인 환자 × 세포 유형만), 막대는 환자 평균들의 중앙값."""
import os, sys
sys.path.insert(0, "src")  # 프로젝트 루트에서 실행
from plot_style import apply_figure_style, set_frame, panel_letter, render_check  # 프로젝트 안 스타일 파일 (2026-12-04)
import numpy as np, pandas as pd, scanpy as sc, matplotlib.pyplot as plt
MIN_CELLS = 20
TYPES = ["Epithelial", "Ciliated epithelial", "Fibroblast/stromal", "Smooth muscle/pericyte", "Endothelial", "T/NK", "Myeloid", "B/plasma", "Mast"]
PTS = [f"Patient{i}" for i in range(1, 6)]
PCOL = dict(zip(PTS, ["#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e"]))
SIG = [("up_all50", "Up, all\n(49 genes)"), ("up_nonprolif25", "Up, non-prolif.\n(24 genes)"),
       ("up_nonprolif25_G1only", "Up, non-prolif.\nG1 cells only"), ("down_cilium", "Down: cilium\n(64 genes)"),
       ("down_stroma_wnt", "Down: stroma/Wnt\n(94 genes)"), ("down_vascular", "Down: vascular\n(40 genes)"), ("down_immune", "Down: immune\n(28 genes)")]
c = pd.read_csv("results/scrna/stage5_cell_scores.csv.gz", index_col=0)
pm = pd.read_csv("results/tables/stage5_scores_patient_celltype_mean.csv")

# 상피 세포: 세포주기 단계별 환자 평균 (G1 vs S/G2M)
ep = c[c.cell_type == "Epithelial"].copy(); ep["cycling"] = np.where(ep.phase == "G1", "G1", "S/G2M")
g = ep.groupby(["patient", "cycling"]); epn = g.size().rename("n_cells")
eps = g[["up_all50", "up_nonprolif25"]].mean().join(epn)
eps.loc[eps.n_cells < MIN_CELLS, ["up_all50", "up_nonprolif25"]] = np.nan
eps.round(4).to_csv("results/tables/stage5_epithelial_scores_by_phase_patient.csv")

# 상향 유전자: 세포 유형별 검출 비율 (상피는 군집 20 cycling 분리)
a = sc.read_h5ad("results/scrna/stage5_annotated.h5ad", backed="r")
up = pd.read_csv("results/tables/signature_up_continuous_top50.csv").dropna(subset=["ensembl_scrna"]).sort_values("rank")
ens = [e for e in up.ensembl_scrna if e in a.var_names]
X = a[:, ens].to_memory().X; X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
grp = a.obs.cell_type.astype(str).where(a.obs.leiden_r1.astype(str) != "20", "Epithelial (cycling, cl.20)").values
grp = np.where(grp == "Epithelial", "Epithelial (other)", grp)
lab = up.set_index("ensembl_scrna").loc[ens]
det = pd.DataFrame(X > 0, columns=lab.symbol_current.values).groupby(grp).mean()
order = ["Epithelial (cycling, cl.20)", "Epithelial (other)"] + TYPES[1:]
det = det.loc[order].T
det.insert(0, "proliferation_excluded", lab.proliferation_excluded.values)
det.round(3).to_csv("results/tables/stage5_up_signature_gene_detection_by_celltype.csv")

apply_figure_style(sizes=(9, 8, 7))
# 그림 1: 시그니처 × 세포 유형 (환자 평균 점 + 중앙값 막대) + 상피 단계별
fig, axes = plt.subplots(2, 4, figsize=(7.2, 5.6), sharey=False)
axes = axes.ravel(); rng = np.random.default_rng(0)
for k, (col, ttl) in enumerate(SIG):
    ax = axes[k]; w = pm.pivot(index="cell_type", columns="patient", values=col).reindex(TYPES)
    for i, ty in enumerate(TYPES):
        v = w.loc[ty]
        for p in PTS:
            if pd.notna(v.get(p)):
                ax.scatter(v[p], i + rng.uniform(-0.18, 0.18), s=9, color=PCOL[p], zorder=3, linewidths=0)
        if v.notna().any(): ax.vlines(np.nanmedian(v.values), i - 0.32, i + 0.32, color="black", lw=1.4, zorder=4)
    ax.axvline(0, color="#bbbbbb", lw=0.6, zorder=1)
    ax.set_yticks(range(len(TYPES))); ax.set_yticklabels(TYPES if k % 4 == 0 else [])
    ax.set_ylim(len(TYPES) - 0.5, -0.5); ax.set_title(ttl, fontsize=8, loc="center"); ax.set_xlabel("Module score")
    panel_letter(ax, "abcdefg"[k], dx=-0.12 if k % 4 else -0.85)
ax = axes[7]
for j, (ph, sty) in enumerate([("G1", "o"), ("S/G2M", "^")]):
    for p in PTS:
        if (p, ph) in eps.index:
            for i, col in enumerate(["up_all50", "up_nonprolif25"]):
                v = eps.loc[(p, ph), col]
                if pd.notna(v): ax.scatter(v, i * 2 + j + rng.uniform(-0.15, 0.15), marker=sty, s=11, color=PCOL[p], linewidths=0, zorder=3)
ax.set_yticks([0, 1, 2, 3]); ax.set_yticklabels(["All, G1", "All, S/G2M", "Non-prolif., G1", "Non-prolif., S/G2M"])
ax.yaxis.tick_right(); ax.set_ylim(3.5, -0.5); ax.axvline(0, color="#bbbbbb", lw=0.6)
ax.set_title("Epithelial cells\nby phase", fontsize=8, loc="center"); ax.set_xlabel("Module score"); panel_letter(ax, "h", dx=-0.12)
h = [plt.Line2D([], [], marker="o", ls="", color=PCOL[p], ms=4, label=p.replace("Patient", "P")) for p in PTS]
fig.legend(handles=h, loc="lower center", ncol=5, bbox_to_anchor=(0.5, 0.0), title="Patient (point = patient mean; black bar = median of patient means)")
fig.tight_layout(rect=(0, 0.07, 1, 1))
# Methods: stage5_signature_scores_by_celltype.png
# 1. 32,535 QC-passed cells from 5 patients; module scores from scanpy score_genes on log-normalised expression (50 control genes per expression bin, 25 bins, seed 0).
# 2. Signatures: TCGA-UCEC up genes (continuous mRNAsi + subtype model; 49 and 24 matched genes) and down sub-signatures (GO-classified).
# 3. Panel c re-scores the non-proliferative signature in G1 cells only (Tirosh 2016 S/G2M scoring); control bins rebuilt from G1 cells.
# 4. Each point is one patient's mean score for a cell type (shown only with >= 20 cells); black bar is the median across patients. No per-cell tests.
# 5. Panel h: epithelial cells split by assigned phase (G1 vs S or G2M), per-patient means.
fig.savefig("results/figures/stage5_signature_scores_by_celltype.png"); fig.savefig("results/figures/stage5_signature_scores_by_celltype.pdf")
print("scores", render_check(fig, final_width_in=7.2, min_pt=7)); plt.close(fig)

# 그림 2: 상향 유전자 검출 비율 heatmap
fig, ax = plt.subplots(figsize=(7.2, 3.0))
M = det.drop(columns="proliferation_excluded").T
im = ax.imshow(M.values, aspect="auto", cmap="Reds", vmin=0, vmax=min(1, float(np.nanmax(M.values))))
ax.set_yticks(range(len(M.index))); ax.set_yticklabels(M.index)
ax.set_xticks(range(M.shape[1])); ax.set_xticklabels(M.columns, rotation=90, fontsize=7, style="italic")
for i, ex in enumerate(det.proliferation_excluded.values):
    if not ex: ax.get_xticklabels()[i].set_fontweight("bold")
cb = fig.colorbar(im, ax=ax, fraction=0.02, pad=0.01); cb.set_label("Fraction of cells detected")
fig.tight_layout()
# Methods: stage5_up_signature_gene_detection.png
# 1. 49 up-signature genes matched to the scRNA data (EPR1 unmatched), ordered by TCGA log2FC per SD.
# 2. Colour: fraction of cells with >= 1 UMI, per cell type; epithelial split into the cycling cluster (Leiden 20) and other epithelial cells.
# 3. Bold gene names: non-proliferative subset (not in Hallmark E2F/G2M or Tirosh 2016 lists).
fig.savefig("results/figures/stage5_up_signature_gene_detection.png"); fig.savefig("results/figures/stage5_up_signature_gene_detection.pdf")
print("det", render_check(fig, final_width_in=7.2, min_pt=7)); plt.close(fig)
pd.set_option("display.width", 250)
print(eps.round(3).to_string())
print(det.drop(columns="proliferation_excluded").round(2).iloc[:, :4].assign(np_=det.proliferation_excluded).to_string())
