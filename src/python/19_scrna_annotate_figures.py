"""19 — canonical marker 기반 군집 주석 + 그림 (통합 전후 UMAP, 세포 유형 UMAP, marker dot plot) + 세포 유형 구성표.
주석 근거: results/tables/stage5_cluster_marker_mean_r1.csv, _frac_r1.csv, _top_genes_r1.json (18번).
상피(Epithelial)는 '상피 세포'로만 부름. CNV 추론 안 함 → 악성 여부 단정 안 함."""
import os, sys
sys.path.insert(0, "src")  # 프로젝트 루트에서 실행
from plot_style import apply_figure_style, set_frame, panel_letter, render_check  # 프로젝트 안 스타일 파일 (2026-12-04)
import sys, json
import numpy as np, pandas as pd, scanpy as sc, matplotlib.pyplot as plt
sys.path.insert(0, "src/python")
from importlib import import_module
MARKERS = import_module("18_scrna_cluster_markers").MARKERS

# 군집 → (세포 유형, 세부 설명, 근거 marker)
ANNOT = {
    "0": ("T/NK", "cytotoxic T/NK", "CD3D, CCL5, NKG7"), "1": ("T/NK", "activated T (BATF, TIGIT)", "CD3D, BATF, TIGIT"),
    "14": ("T/NK", "T (IL7R+)", "CD3D, IL7R"), "4": ("B/plasma", "B/plasma", "CD79A, MZB1, IGKC"),
    "15": ("Myeloid", "macrophage/monocyte", "CD68, LYZ, HLA-DRA, TYROBP"), "19": ("Mast", "mast", "TPSAB1, CPA3"),
    "2": ("Epithelial", "epithelial", "EPCAM, KRT8/18/19, WFDC2"), "3": ("Epithelial", "epithelial (mostly P3)", "EPCAM, PAX8, WFDC2, MSX1"),
    "20": ("Epithelial", "epithelial, cycling", "EPCAM, KRT8, MKI67, TOP2A"),
    "16": ("Ciliated epithelial", "ciliated epithelial", "FOXJ1, CAPS, PIFO, RSPH1 + EPCAM"),
    "7": ("Fibroblast/stromal", "fibroblast (DCN/LUM high)", "DCN, LUM, COL1A1, SFRP4"),
    "11": ("Fibroblast/stromal", "fibroblast (DCN/LUM high)", "DCN, LUM, SFRP4"),
    "8": ("Fibroblast/stromal", "stromal, perivascular-like", "COL4A1, LUM, RGS5"),
    "12": ("Fibroblast/stromal", "stromal (MME/PDGFRA low-mid)", "DCN, LUM, PDGFRA, MME"),
    "13": ("Fibroblast/stromal", "stromal (PAPPA, INHBA)", "DCN, PDGFRA, MME"),
    "17": ("Fibroblast/stromal", "stromal, P1 only, low marker", "DCN; ribosomal genes high"),
    "5": ("Smooth muscle/pericyte", "pericyte/vascular SMC", "RGS5, ACTA2, MYH11"),
    "6": ("Smooth muscle/pericyte", "smooth muscle (DES high)", "DES, ACTA2, MYH11, CNN1"),
    "9": ("Endothelial", "endothelial (venous-like)", "PECAM1, VWF, EMCN"), "10": ("Endothelial", "endothelial", "PECAM1, CLDN5, CD93"),
    "18": ("Endothelial", "endothelial (CCL21+, lymphatic-like)", "PECAM1, CCL21"),
}
TYPES = ["Epithelial", "Ciliated epithelial", "Fibroblast/stromal", "Smooth muscle/pericyte", "Endothelial", "T/NK", "Myeloid", "B/plasma", "Mast"]
COL = dict(zip(TYPES, ["#c0392b", "#e67e22", "#2c7fb8", "#7fcdbb", "#8856a7", "#41ab5d", "#d4a017", "#636363", "#e7298a"]))
PCOL = dict(zip([f"Patient{i}" for i in range(1, 6)], ["#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e"]))

a = sc.read_h5ad("results/scrna/stage5_integrated.h5ad")
cl = a.obs.leiden_r1.astype(str)
assert set(cl.unique()) == set(ANNOT), set(cl.unique()) ^ set(ANNOT)
a.obs["cell_type"] = pd.Categorical(cl.map(lambda c: ANNOT[c][0]), categories=TYPES)
a.obs["cell_subtype"] = cl.map(lambda c: f"{c}: {ANNOT[c][1]}")
pd.DataFrame([(c, *ANNOT[c], int((cl == c).sum())) for c in sorted(ANNOT, key=int)],
             columns=["leiden_r1", "cell_type", "description", "evidence_markers", "n_cells"]).to_csv("results/tables/stage5_cluster_annotation.csv", index=False)
comp = pd.crosstab(a.obs.cell_type, a.obs.patient)
pct = (100 * comp / comp.sum()).round(1)
out = comp.astype(str) + " (" + pct.astype(str) + "%)"
out["total"] = comp.sum(1)
out.to_csv("results/tables/stage5_celltype_composition_by_patient.csv")
a.obs[["sample", "patient", "leiden_pre", "leiden_post", "leiden_r1", "cell_type", "cell_subtype"]].to_csv("results/scrna/stage5_cell_annotation.csv.gz")
a.write_h5ad("results/scrna/stage5_annotated.h5ad", compression="gzip")

apply_figure_style(sizes=(9, 8, 7))
os.makedirs("results/figures", exist_ok=True)
rng = np.random.default_rng(0); idx = rng.permutation(a.n_obs)

# 1) 통합 전후 UMAP (환자 색)
fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.4))
for k, (ax, tag, ttl) in enumerate(zip(axes, ["pre", "post"], ["Before Harmony", "After Harmony"])):
    u = a.obsm[f"X_umap_{tag}"][idx]; p = a.obs.patient.values[idx]
    ax.scatter(u[:, 0], u[:, 1], s=0.3, c=[PCOL[x] for x in p], rasterized=True, linewidths=0)
    ax.set_title(ttl); ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel("UMAP 1"); ax.set_ylabel("UMAP 2"); set_frame(ax, "none")
    panel_letter(ax, "ab"[k])
h = [plt.Line2D([], [], marker="o", ls="", color=PCOL[p], ms=4, label=p.replace("Patient", "P")) for p in PCOL]
axes[1].legend(handles=h, loc="center left", bbox_to_anchor=(1.0, 0.5), title="Patient")
fig.tight_layout()
# Methods: stage5_umap_harmony_before_after.png
# 1. 32,535 cells from 5 patients passed QC (per-sample 3-MAD filters, Scrublet score > 0.25 removed).
# 2. Log-normalised (1e4) expression, 2,000 HVGs selected per sample and combined, scaled, 30 PCs.
# 3. Left: UMAP from the uncorrected PCs; right: UMAP from Harmony-corrected PCs (batch = sample). k = 15 neighbours.
# 4. Cells coloured by patient, drawn in random order.
fig.savefig("results/figures/stage5_umap_harmony_before_after.png", dpi=300); fig.savefig("results/figures/stage5_umap_harmony_before_after.pdf")
print("umap_pp", render_check(fig, final_width_in=7.2, min_pt=7)); plt.close(fig)

# 2) 세포 유형 UMAP (통합 후)
fig, ax = plt.subplots(figsize=(5.2, 3.8))
u = a.obsm["X_umap_post"][idx]; t = a.obs.cell_type.values[idx]
ax.scatter(u[:, 0], u[:, 1], s=0.3, c=[COL[x] for x in t], rasterized=True, linewidths=0)
ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel("UMAP 1"); ax.set_ylabel("UMAP 2"); set_frame(ax, "none")
n = a.obs.cell_type.value_counts()
h = [plt.Line2D([], [], marker="o", ls="", color=COL[ty], ms=5, label=f"{ty} (n={n[ty]:,})") for ty in TYPES]
ax.legend(handles=h, loc="center left", bbox_to_anchor=(1.0, 0.5))
fig.tight_layout()
# Methods: stage5_umap_celltype.png
# 1. Harmony-corrected UMAP of the 32,535 QC-passed cells (5 patients).
# 2. Leiden clusters (resolution 1.0, 21 clusters) labelled by canonical marker expression (see marker dot plot and stage5_cluster_annotation.csv).
# 3. Epithelial cells are not called malignant: no copy-number inference was run.
fig.savefig("results/figures/stage5_umap_celltype.png"); fig.savefig("results/figures/stage5_umap_celltype.pdf")
print("umap_ct", render_check(fig, final_width_in=5.2, min_pt=7)); plt.close(fig)

# 3) marker dot plot (세포 유형 × marker)
sym = a.var["symbol"].astype(str)
groups = {k: v for k, v in MARKERS.items() if k != "Proliferation"}
genes = [g for v in groups.values() for g in v]
ens = [sym.index[sym == g][0] for g in genes]
X = a[:, ens].X; X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
df = pd.DataFrame(X, columns=genes); ct = a.obs.cell_type.values
mean = df.groupby(ct, observed=True).mean().reindex(TYPES); frac = (df > 0).groupby(ct, observed=True).mean().reindex(TYPES)
mean.round(3).to_csv("results/tables/stage5_marker_mean_by_celltype.csv"); frac.round(3).to_csv("results/tables/stage5_marker_frac_by_celltype.csv")
z = (mean - mean.min()) / (mean.max() - mean.min())
fig = plt.figure(figsize=(7.2, 3.3))
ax = fig.add_axes([0.20, 0.27, 0.70, 0.70])
xs, ys = np.meshgrid(np.arange(len(genes)), np.arange(len(TYPES)))
sca = ax.scatter(xs.ravel(), ys.ravel(), s=(frac.values.ravel() * 30) + 0.01, c=z.values.ravel(), cmap="Blues", vmin=0, vmax=1, edgecolors="none")
ax.set_xticks(range(len(genes))); ax.set_xticklabels(genes, rotation=90, fontsize=7, style="italic")
ax.set_yticks(range(len(TYPES))); ax.set_yticklabels(TYPES); ax.invert_yaxis()
pos = 0
for k, v in groups.items():
    pos += len(v)
    if pos < len(genes): ax.axvline(pos - 0.5, color="#bbbbbb", lw=0.5)
ax.set_xlim(-0.6, len(genes) - 0.4)
cax = fig.add_axes([0.925, 0.30, 0.012, 0.28])
cb = fig.colorbar(sca, cax=cax); cb.set_ticks([0, 0.5, 1]); cb.ax.set_title("Scaled\nmean", fontsize=7, loc="left")
for f_, lab in [(0.25, "25%"), (0.5, "50%"), (1.0, "100%")]:
    ax.scatter([], [], s=f_ * 30, c="#555555", label=lab)
ax.legend(title="Cells\nexpressing", loc="upper left", bbox_to_anchor=(1.005, 1.02), labelspacing=0.4, handletextpad=0.2, borderaxespad=0)
# Methods: stage5_marker_dotplot.png
# 1. 32,535 QC-passed cells, log-normalised expression.
# 2. Dot size: fraction of cells of each annotated type with >0 UMI for the gene; colour: mean log expression scaled 0-1 per gene across types.
# 3. Gene groups (left to right): epithelial, EC biomarkers used by Regner 2021 (MUC16, WFDC2), ciliated, fibroblast/stromal, smooth muscle/pericyte, endothelial, T/NK, myeloid, B/plasma, mast.
fig.savefig("results/figures/stage5_marker_dotplot.png", bbox_inches=None); fig.savefig("results/figures/stage5_marker_dotplot.pdf", bbox_inches=None)
print("dot", render_check(fig, bbox_inches=None, final_width_in=7.2, min_pt=7)); plt.close(fig)
print(comp.to_string()); print(pct.to_string())
