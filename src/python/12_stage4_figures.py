"""12 4단계 그림 (11 실행 후)
 - fig_volcano_de_main: 주 모형(고 vs 저 + 아형) volcano, 기준선 FDR 0.05·|log2FC| 1, 상·하향 상위 각 6개 라벨
 - fig_heatmap_top_de: 주 모형 상향·하향 상위 각 25개(moderated t 기준), 506 표본, 유전자별 z-score
   열 순서: stemness 군 → 아형 → mRNAsi; 주석: stemness 군, 아형, 등급
 - fig_gsea_hallmark: Hallmark NES (FDR < 0.05 세트), 증식 관련 세트 표시
실행: 프로젝트 루트에서 python src/python/12_stage4_figures.py
"""
import os, sys
sys.path.insert(0, "src")  # 프로젝트 루트에서 실행
from plot_style import apply_figure_style, set_frame, panel_letter, render_check  # 프로젝트 안 스타일 파일 (2026-12-04)

import json, os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, TwoSlopeNorm
from matplotlib.patches import Patch

ROOT = os.environ.get("UCEC_ROOT", "."); TAB = f"{ROOT}/results/tables"; FIG = f"{ROOT}/results/figures"
de = pd.read_csv(f"{TAB}/stage4_de_main_group_plus_subtype.csv")
gs = pd.read_csv(f"{TAB}/stage4_gsea_hallmark.csv")
ds = pd.read_csv(f"{TAB}/analysis_dataset.csv")
S4 = json.load(open(f"{TAB}/stage4_summary.json"))
SUBTYPES = ["POLE", "MSI", "CN_LOW", "CN_HIGH"]
LABEL = {"POLE": "POLE", "MSI": "MSI", "CN_LOW": "CN-low", "CN_HIGH": "CN-high"}
SCOL = {"POLE": "#0072B2", "MSI": "#009E73", "CN_LOW": "#E69F00", "CN_HIGH": "#CC79A7"}
GCOL = {"High": "#D55E00", "Low": "#56B4E9"}
GRCOL = {"G1": "#d9d9d9", "G2": "#969696", "G3": "#525252", "High Grade": "#000000"}
UP, DOWN, NS = "#B2182B", "#2166AC", "#BDBDBD"

def style():
    if "apply_figure_style" in globals():
        apply_figure_style(sizes=(9, 8, 7))

def fig_volcano():
    style()
    fig, ax = plt.subplots(figsize=(3.5, 3.3))
    y = -np.log10(de["adj.P.Val"].clip(lower=1e-300))
    col = de.direction.map({"up": UP, "down": DOWN, "ns": NS})
    ax.scatter(de.logFC, y, s=3, c=col, lw=0, alpha=0.7, rasterized=True)
    ax.axhline(-np.log10(0.05), color="0.4", lw=0.6, ls="--"); ax.axvline(1, color="0.4", lw=0.6, ls="--"); ax.axvline(-1, color="0.4", lw=0.6, ls="--")
    nu, nd = int((de.direction == "up").sum()), int((de.direction == "down").sum())
    ax.set_xlabel("log2 fold change, High vs Low mRNAsi")
    ax.set_ylabel("−log10 FDR")
    ax.set_title(f"{nu} genes up, {nd} down in high-stemness tumours")
    # 라벨: 빈 영역에 세로 열로 정렬하고 가는 선으로 점과 연결 (하향은 왼쪽 위, 상향은 오른쪽)
    ymax = y.max() * 1.05
    dn = de[de.direction == "down"].nsmallest(6, "logFC").sort_values("adj.P.Val")
    up = de[de.direction == "up"].nlargest(6, "logFC").sort_values("adj.P.Val")
    gap = 0.065 * ymax
    import itertools
    def _cross(p1, p2, q1, q2):
        d = lambda a, b, c: (b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0])
        return (d(p1, p2, q1) * d(p1, p2, q2) < 0) and (d(q1, q2, p1) * d(q1, q2, p2) < 0)
    def place(sub, x_text, y_start):
        # 라벨을 빈 영역(x_text, y_start부터 위로)에 쌓고, 연결선 교차 수가 가장 적은 배정 순서를 선택
        sub = sub.assign(py=-np.log10(sub["adj.P.Val"])).reset_index(drop=True)
        slots = [(x_text, y_start + gap * k) for k in range(len(sub))]
        best = None
        for perm in itertools.permutations(range(len(sub))):
            segs = [(slots[k], (sub.logFC[i], sub.py[i])) for k, i in enumerate(perm)]
            n = sum(_cross(*segs[a], *segs[b]) for a in range(len(segs)) for b in range(a + 1, len(segs)))
            if best is None or n < best[0]: best = (n, perm)
        for k, i in enumerate(best[1]):
            ax.annotate(str(sub.Hugo_Symbol[i]), (sub.logFC[i], sub.py[i]), xytext=slots[k], fontsize=7, style="italic",
                        ha="left", va="center", arrowprops=dict(arrowstyle="-", lw=0.4, color="0.3", shrinkA=1, shrinkB=1))
        return best[0]
    n1 = place(dn, -3.05, 0.55 * ymax)
    n2 = place(up, 1.45, 0.28 * ymax)
    assert n1 == 0 and n2 == 0, "leader lines cross"
    ax.set_xlim(-3.1, 2.3); ax.set_ylim(0, ymax)
    return fig

def fig_heatmap():
    style()
    top = pd.concat([de[de.direction == "up"].nlargest(25, "t"), de[de.direction == "down"].nsmallest(25, "t")])
    smp = ds[ds.in_main & ds.subtype.isin(SUBTYPES)].copy()
    smp["subtype"] = pd.Categorical(smp.subtype, SUBTYPES)
    smp["stemness_group"] = pd.Categorical(smp.stemness_group, ["Low", "High"])
    smp = smp.sort_values(["stemness_group", "subtype", "RNAss"])
    ex = pd.read_csv(f"{ROOT}/data/raw/tcga/cbioportal_ucec_pancan/data_mrna_seq_v2_rsem.txt", sep="\t")
    ex = ex[ex.Hugo_Symbol.notna()]
    dup = ex.Hugo_Symbol.isin(ex.Hugo_Symbol[ex.Hugo_Symbol.duplicated()])
    ex["gene_id"] = np.where(dup, ex.Hugo_Symbol + "|" + ex.Entrez_Gene_Id.astype(str), ex.Hugo_Symbol)
    ex = ex.assign(_m=ex[smp.SAMPLE_ID].astype(float).clip(lower=0).mean(1)).sort_values("_m", ascending=False).drop_duplicates("gene_id")
    X = ex.set_index("gene_id").loc[top.gene_id, smp.SAMPLE_ID].astype(float).clip(lower=0)
    Z = np.log2(X + 1); Z = Z.sub(Z.mean(1), axis=0).div(Z.std(1, ddof=1), axis=0).clip(-2.5, 2.5)
    fig = plt.figure(figsize=(7.2, 6.4))
    gsp = fig.add_gridspec(4, 2, height_ratios=[0.18, 0.18, 0.18, 8], width_ratios=[40, 1], hspace=0.06, wspace=0.03)
    annos = [("mRNAsi group", smp.stemness_group.astype(str).map(GCOL)),
             ("Subtype", smp.subtype.astype(str).map(SCOL)),
             ("Grade", smp.grade4.map(GRCOL))]
    for i, (nm, cols) in enumerate(annos):
        a = fig.add_subplot(gsp[i, 0])
        a.imshow([[matplotlib.colors.to_rgb(c) for c in cols]], aspect="auto", interpolation="nearest")
        a.set_xticks([]); a.set_yticks([0], [nm]); a.tick_params(length=0)
        for sp in a.spines.values(): sp.set_visible(False)
    ah = fig.add_subplot(gsp[3, 0])
    im = ah.imshow(Z.to_numpy(), aspect="auto", cmap="RdBu_r", norm=TwoSlopeNorm(0, -2.5, 2.5), interpolation="nearest")
    ah.set_yticks(range(len(top)), top.Hugo_Symbol, fontsize=7, style="italic")
    ah.set_xticks([]); ah.set_xlabel(f"Tumours (n = {len(smp)}), ordered by mRNAsi group, subtype, mRNAsi")
    n_up = int((top.direction == "up").sum()); ah.axhline(n_up - 0.5, color="black", lw=0.8)
    nlow = int((smp.stemness_group == "Low").sum()); ah.axvline(nlow - 0.5, color="black", lw=0.8)
    cax = fig.add_subplot(gsp[3, 1]); cb = fig.colorbar(im, cax=cax); cb.set_label("Expression z-score (log2 RSEM)", fontsize=7)
    cb.set_ticks([-2, -1, 0, 1, 2])
    handles = [Patch(color=GCOL[g], label=f"mRNAsi {g}") for g in ["Low", "High"]] + \
              [Patch(color=SCOL[s], label=LABEL[s]) for s in SUBTYPES] + \
              [Patch(color=GRCOL[g], label=g) for g in GRCOL]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.45, 0.065), ncol=5, fontsize=7, handlelength=1, columnspacing=0.8)
    fig.suptitle(f"All {n_up} up- and top {len(top) - n_up} down-regulated genes in high-mRNAsi tumours (subtype-adjusted)", x=0.06, ha="left", y=0.995, fontsize=9)
    return fig

def fig_gsea():
    style()
    g = gs[gs.padj < 0.05].sort_values("NES")
    fig, ax = plt.subplots(figsize=(5.2, max(2.2, 0.16 * len(g) + 0.9)))
    yy = np.arange(len(g))
    cols = np.where(g.NES > 0, UP, DOWN)
    ax.barh(yy, g.NES, color=cols, height=0.7)
    for i, (_, r) in enumerate(g.iterrows()):
        if r.proliferation_related:
            ax.text(r.NES + (0.08 if r.NES > 0 else -0.08), i, "P", va="center", ha="left" if r.NES > 0 else "right", fontsize=7, weight="bold")
    ax.set_yticks(yy, [p.replace("HALLMARK_", "").replace("_", " ") for p in g.pathway], fontsize=7)
    ax.axvline(0, color="black", lw=0.6)
    ax.set_xlabel("Normalized enrichment score (NES)")
    ax.set_title(f"{len(g)} of 50 Hallmark sets at FDR < 0.05 (red: higher in high-mRNAsi)")
    lim = np.abs(g.NES).max() * 1.25; ax.set_xlim(-lim, lim)
    ax.text(0.99, 0.01, "P = proliferation-related set", transform=ax.transAxes, ha="right", va="bottom", fontsize=7)
    ax.tick_params(axis="y", length=0)
    return fig

out = {}
for name, fn in [("fig_volcano_de_main", fig_volcano), ("fig_heatmap_top_de", fig_heatmap), ("fig_gsea_hallmark", fig_gsea)]:
    fig = fn()
    for f in ("png", "pdf"):
        fig.savefig(f"{FIG}/{name}.{f}")
    out[name] = fig
