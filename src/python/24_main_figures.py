"""24 — 논문 본문 그림 Fig 2–5 (Fig 1은 23). 실행: 프로젝트 루트, 10·12·19·20·21 실행 뒤
- Fig 2: 기존 fig_rq1_mrnasi_by_subtype 그대로 복사 (변경 없음)
- Fig 3: 기존 KM 그림(a, b)과 forest 그림을 세로로 이어 붙임 (각 그림은 원래 7.2 in 폭 400 dpi → 축소 없음), forest에 패널 문자 c 추가
- Fig 4: 결과 표에서 새로 그림 — a volcano (주 모형), b Hallmark GSEA (FDR < 0.05 전부), c 주 모형 vs 순도 보정 log2FC [사후 아닌 사전 계획 민감도]
- Fig 5: 결과 표에서 새로 그림 — a 세포 유형 UMAP, b 상피 세포주기 단계별 상향 점수, c–f 시그니처별 환자 단위 점수
출력: results/figures/Fig2–Fig5 .png/.pdf"""
import os, sys, shutil, itertools
sys.path.insert(0, "src")
from plot_style import apply_figure_style, set_frame, panel_letter, render_check
import numpy as np, pandas as pd, matplotlib as mpl, matplotlib.pyplot as plt
from PIL import Image
T, F = "results/tables", "results/figures"
UP, DOWN, NS = "#B2182B", "#2166AC", "#BDBDBD"

# ---------------- Fig 2 ----------------
for ext in ("png", "pdf"):
    shutil.copyfile(f"{F}/fig_rq1_mrnasi_by_subtype.{ext}", f"{F}/Fig2_mrnasi_by_subtype.{ext}")

# ---------------- Fig 3 (기존 그림 이어 붙이기) ----------------
apply_figure_style(sizes=(9, 8, 7))
a_img = np.asarray(Image.open(f"{F}/fig_km_stemness_PFI_OS.png").convert("RGB"))
b_img = np.asarray(Image.open(f"{F}/fig_forest_mRNAsi_models.png").convert("RGB"))
W = max(a_img.shape[1], b_img.shape[1])
def pad(im):
    out = np.full((im.shape[0], W, 3), 255, np.uint8); out[:, :im.shape[1]] = im; return out
top, gap = pad(a_img), np.full((120, W, 3), 255, np.uint8)
bot = pad(b_img)
lab = np.full((0, W, 3), 255, np.uint8)
canvas = np.vstack([top, gap, bot])
fig = plt.figure(figsize=(W / 400, canvas.shape[0] / 400), dpi=400)
ax = fig.add_axes([0, 0, 1, 1]); ax.imshow(canvas, interpolation="none"); ax.axis("off")
ax.text(15, top.shape[0] + gap.shape[0] + 10, "c", fontsize=10, fontweight="bold", va="top", ha="left")
mpl.rcParams["savefig.bbox"] = None
# Methods: Fig3_survival.png
# 1. Panels a-b and c are the stage-3 figures fig_km_stemness_PFI_OS and fig_forest_mRNAsi_models, stacked without rescaling.
# 2. KM: median split of mRNAsi in the survival cohort (n = 524); forest: Cox HR per 1 SD of mRNAsi for each pre-specified and post hoc model.
fig.savefig(f"{F}/Fig3_survival.png", dpi=400); fig.savefig(f"{F}/Fig3_survival.pdf", dpi=400); plt.close(fig)
mpl.rcParams["savefig.bbox"] = "tight"

# ---------------- Fig 4 ----------------
apply_figure_style(sizes=(8, 7, 7))
de = pd.read_csv(f"{T}/stage4_de_main_group_plus_subtype.csv")
gs = pd.read_csv(f"{T}/stage4_gsea_hallmark.csv")
pur = pd.read_csv(f"{T}/stage5prep_de_sens_purity_adjusted.csv")
fig = plt.figure(figsize=(7.2, 6.4))
grid = fig.add_gridspec(2, 2, width_ratios=[1, 0.95], height_ratios=[1, 1], wspace=1.25, hspace=0.45)
ax = fig.add_subplot(grid[0, 0])
y = -np.log10(de["adj.P.Val"].clip(lower=1e-300)); col = de.direction.map({"up": UP, "down": DOWN, "ns": NS})
ax.scatter(de.logFC, y, s=2, c=col, lw=0, alpha=0.7, rasterized=True)
ax.axhline(-np.log10(0.05), color="0.4", lw=0.6, ls="--"); ax.axvline(1, color="0.4", lw=0.6, ls="--"); ax.axvline(-1, color="0.4", lw=0.6, ls="--")
nu, nd = int((de.direction == "up").sum()), int((de.direction == "down").sum())
ax.set_xlabel("log2 FC, High vs Low mRNAsi"); ax.set_ylabel("−log10 FDR")
ax.set_title(f"{nu} up, {nd} down", fontsize=7)
ymax = y.max() * 1.05; gap_ = 0.07 * ymax
def _cross(p1, p2, q1, q2):
    d = lambda a, b, c: (b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0])
    return (d(p1, p2, q1) * d(p1, p2, q2) < 0) and (d(q1, q2, p1) * d(q1, q2, p2) < 0)
def place(sub, x_text, y_start):
    sub = sub.assign(py=-np.log10(sub["adj.P.Val"])).reset_index(drop=True)
    slots = [(x_text, y_start + gap_ * k) for k in range(len(sub))]
    best = None
    for perm in itertools.permutations(range(len(sub))):
        segs = [(slots[k], (sub.logFC[i], sub.py[i])) for k, i in enumerate(perm)]
        n = sum(_cross(*segs[i], *segs[j]) for i in range(len(segs)) for j in range(i + 1, len(segs)))
        if best is None or n < best[0]: best = (n, perm)
    for k, i in enumerate(best[1]):
        ax.annotate(str(sub.Hugo_Symbol[i]), (sub.logFC[i], sub.py[i]), xytext=slots[k], fontsize=7, style="italic",
                    ha="left", va="center", arrowprops=dict(arrowstyle="-", lw=0.4, color="0.3", shrinkA=1, shrinkB=1))
    return best[0]
n1 = place(de[de.direction == "down"].nsmallest(6, "logFC").sort_values("adj.P.Val"), -3.05, 0.52 * ymax)
n2 = place(de[de.direction == "up"].nlargest(4, "logFC").sort_values("adj.P.Val"), 1.35, 0.30 * ymax)
assert n1 == 0 and n2 == 0
ax.set_xlim(-3.1, 2.4); ax.set_ylim(0, ymax); panel_letter(ax, "a", dx=-0.3)
# b GSEA
ax = fig.add_subplot(grid[:, 1])
g = gs[gs.padj < 0.05].sort_values("NES"); yy = np.arange(len(g))
ax.barh(yy, g.NES, color=np.where(g.NES > 0, UP, DOWN), height=0.7)
for i, (_, r) in enumerate(g.iterrows()):
    if r.proliferation_related:
        ax.text(r.NES + 0.1, i, "P", va="center", ha="left", fontsize=7, weight="bold")
ax.set_yticks(yy, [p.replace("HALLMARK_", "").replace("_", " ").replace("EPITHELIAL MESENCHYMAL TRANSITION", "EMT").replace("REACTIVE OXYGEN SPECIES PATHWAY", "ROS PATHWAY").replace("OXIDATIVE PHOSPHORYLATION", "OXIDATIVE PHOSPHORYL.") for p in g.pathway], fontsize=7)
ax.axvline(0, color="black", lw=0.6); ax.tick_params(axis="y", length=0)
lim = np.abs(g.NES).max() * 1.2; ax.set_xlim(-lim, lim); ax.set_ylim(-0.7, len(g) - 0.3)
ax.set_xlabel("NES (Hallmark, preranked)")
ax.set_title(f"{len(g)}/50 sets FDR < 0.05; P = proliferation set", fontsize=7)
panel_letter(ax, "b", dx=-1.0)
# c 순도 보정 비교
ax = fig.add_subplot(grid[1, 0])
m = de[["gene_id", "logFC", "direction"]].merge(pur[["gene_id", "logFC"]], on="gene_id", suffixes=("_main", "_pur"))
r_all = np.corrcoef(m.logFC_main, m.logFC_pur)[0, 1]
ax.scatter(m.logFC_main, m.logFC_pur, s=2, c=m.direction.map({"up": UP, "down": DOWN, "ns": NS}), lw=0, alpha=0.6, rasterized=True)
lo, hi = -3.1, 2.4
ax.plot([lo, hi], [lo, hi], color="0.3", lw=0.6, ls="--"); ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
ax.set_xlabel("log2 FC, main model"); ax.set_ylabel("log2 FC, + tumour purity")
ax.set_title(f"Purity-adjusted model (n = 501): r = {r_all:.2f}", fontsize=7)
panel_letter(ax, "c", dx=-0.3)
# Methods: Fig4_bulk_expression.png
# 1. limma-trend (robust) on log2 RSEM batch-normalised expression of 16,775 filtered genes, n = 506; model: high vs low mRNAsi + molecular subtype.
# 2. a: coloured genes meet FDR < 0.05 and |log2FC| >= 1; labels are the 6 lowest and 4 highest log2FC genes among them.
# 3. b: fgseaMultilevel on the moderated t of the main model, MSigDB Hallmark v7.5.1; all sets with FDR < 0.05 shown.
# 4. c: log2FC of every gene from the main model vs the same model + ABSOLUTE purity (complete cases, n = 501); colours from panel a; dashed line y = x.
fig.savefig(f"{F}/Fig4_bulk_expression.png"); fig.savefig(f"{F}/Fig4_bulk_expression.pdf")
print("Fig4", render_check(fig, final_width_in=7.2, min_pt=7)); plt.close(fig)

# ---------------- Fig 5 ----------------
import anndata as ad
MIN_CELLS = 20
TYPES = ["Epithelial", "Ciliated epithelial", "Fibroblast/stromal", "Smooth muscle/pericyte", "Endothelial", "T/NK", "Myeloid", "B/plasma", "Mast"]
COL = dict(zip(TYPES, ["#c0392b", "#e67e22", "#2c7fb8", "#7fcdbb", "#8856a7", "#41ab5d", "#d4a017", "#636363", "#e7298a"]))
PTS = [f"Patient{i}" for i in range(1, 6)]
PCOL = dict(zip(PTS, ["#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e"]))
A = ad.read_h5ad("results/scrna/stage5_annotated.h5ad", backed="r")
U = np.asarray(A.obsm["X_umap_post"]); CT = A.obs.cell_type.astype(str).values
pm = pd.read_csv(f"{T}/stage5_scores_patient_celltype_mean.csv")
eps = pd.read_csv(f"{T}/stage5_epithelial_scores_by_phase_patient.csv")
fig = plt.figure(figsize=(7.2, 6.7))
grid = fig.add_gridspec(2, 4, height_ratios=[1.0, 1], hspace=0.7, wspace=0.18)
ax = fig.add_subplot(grid[0, :2])
idx = np.random.default_rng(0).permutation(len(CT))
ax.scatter(U[idx, 0], U[idx, 1], s=0.15, c=[COL[x] for x in CT[idx]], rasterized=True, linewidths=0)
ax.set_xticks([]); ax.set_yticks([]); set_frame(ax, "none")
nct = pd.Series(CT).value_counts()
h = [plt.Line2D([], [], marker="o", ls="", color=COL[t_], ms=4, label=f"{t_} ({nct[t_]:,})") for t_ in TYPES]
ax.legend(handles=h, loc="upper center", bbox_to_anchor=(0.5, -0.02), ncol=3, fontsize=7, handletextpad=0.1, labelspacing=0.3, columnspacing=0.8)
ax.set_title(f"{len(CT):,} cells, 5 patients", fontsize=7); panel_letter(ax, "a", dx=-0.08)
# b 상피 단계별
ax = fig.add_subplot(grid[0, 3])
rng = np.random.default_rng(0)
for j, (ph, mk) in enumerate([("G1", "o"), ("S/G2M", "^")]):
    for i, col in enumerate(["up_all50", "up_nonprolif25"]):
        sub = eps[eps.cycling == ph]
        for _, r in sub.iterrows():
            if pd.notna(r[col]): ax.scatter(r[col], i * 2 + j + rng.uniform(-0.15, 0.15), marker=mk, s=12, color=PCOL[r.patient], lw=0, zorder=3)
ax.set_yticks([0, 1, 2, 3], ["All 49, G1", "All 49, S/G2M", "Non-prolif. 24, G1", "Non-prolif. 24, S/G2M"])
ax.set_ylim(3.5, -0.5); ax.axvline(0, color="#bbbbbb", lw=0.6); ax.set_xlabel("Module score")
ax.set_title("Up signature,\nepithelial cells by phase", fontsize=7, loc="center"); panel_letter(ax, "b", dx=-1.25)
SIG = [("up_all50", "Up, all 49 genes"), ("up_nonprolif25_G1only", "Up, non-prolif. 24,\nG1 cells only"),
       ("down_cilium", "Down: cilium\n(64 genes)"), ("down_stroma_wnt", "Down: stroma/Wnt\n(94 genes)")]
for k, (col, ttl) in enumerate(SIG):
    ax = fig.add_subplot(grid[1, k]); w = pm.pivot(index="cell_type", columns="patient", values=col).reindex(TYPES)
    for i, ty in enumerate(TYPES):
        v = w.loc[ty]
        for p in PTS:
            if pd.notna(v.get(p)): ax.scatter(v[p], i + rng.uniform(-0.18, 0.18), s=8, color=PCOL[p], zorder=3, linewidths=0)
        if v.notna().any(): ax.vlines(np.nanmedian(v.values), i - 0.32, i + 0.32, color="black", lw=1.3, zorder=4)
    ax.axvline(0, color="#bbbbbb", lw=0.6, zorder=1)
    ax.set_yticks(range(len(TYPES))); ax.set_yticklabels(TYPES if k == 0 else [])
    ax.set_ylim(len(TYPES) - 0.5, -0.5); ax.set_title(ttl, fontsize=7, loc="center"); ax.set_xlabel("Module score")
    panel_letter(ax, "cdef"[k], dx=-0.95 if k == 0 else -0.12)
hh = [plt.Line2D([], [], marker="o", ls="", color=PCOL[p], ms=4, label=p.replace("Patient", "P")) for p in PTS]
hh += [plt.Line2D([], [], marker="^", ls="", color="0.4", ms=4, label="S/G2M (b)"), plt.Line2D([], [], color="black", lw=1.3, label="median of patient means")]
fig.legend(handles=hh, loc="lower center", ncol=7, bbox_to_anchor=(0.5, -0.01), fontsize=7, handletextpad=0.2, columnspacing=1.0)
# Methods: Fig5_single_cell.png
# 1. GSE173682, 5 primary endometrioid tumours; 32,535 cells after per-sample 3-MAD QC and Scrublet (> 0.25); Harmony-corrected UMAP; marker-based cell types.
# 2. Module scores: scanpy score_genes (50 control genes per expression bin, 25 bins) on log-normalised expression.
# 3. b: per-patient mean scores of epithelial cells split by Tirosh 2016 phase (G1 vs S or G2M); shown where >= 20 cells.
# 4. c-f: each point is one patient's mean for a cell type (>= 20 cells); bar = median across patients. d re-scores the 24-gene signature within G1 cells only. No per-cell tests.
fig.savefig(f"{F}/Fig5_single_cell.png"); fig.savefig(f"{F}/Fig5_single_cell.pdf")
print("Fig5", render_check(fig, final_width_in=7.2, min_pt=7)); plt.close(fig)
