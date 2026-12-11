"""27 — 보충 자료 부록 (원고 끝에 붙임) + 전체 보충 표 파일
출력: reports/supplementary.md (S그림 1–10, S표 1–8; 큰 표는 상위 행만), reports/Supplementary_Tables_full.xlsx (S표 전체)
모든 수치는 results/tables 파일에서 읽어 만듦"""
import json
import numpy as np, pandas as pd
T, F = "results/tables", "results/figures"
def md(df):
    cols = list(df.columns)
    out = ["| " + " | ".join(map(str, cols)) + " |", "|" + "|".join("---" for _ in cols) + "|"]
    for _, r in df.iterrows():
        out.append("| " + " | ".join("" if (isinstance(v, float) and np.isnan(v)) else str(v) for v in r.values) + " |")
    return "\n".join(out)
def sci(p): return f"{p:.2e}" if p < 0.001 else f"{p:.3f}"
def neg(s): return s.replace("-0.000", "0.000").replace("-", "−")
L = []
L.append("## 부록: 보충 자료 (Supplementary Materials)\n")
L.append("보충 그림 S1–S10과 보충 표 S1–S8을 본문 번호 순서대로 싣는다. 행이 많은 표(S2, S3, S5, S7, S8)는 상위 행이나 요약만 싣고, 전체 표는 별도 파일(Supplementary_Tables_full.xlsx, 표 번호별 시트)로 제공한다.\n")

# ---------------- 보충 그림 ----------------
FIGS = [
 ("S1", "qc_rq1_distribution_by_subtype.png", "16cm", "아형별 mRNAsi 분포 점검.", "분자아형이 알려진 506명. 위: 히스토그램, 아래: 정규 Q-Q plot과 Shapiro–Wilk p. CN-low가 정규성 기준(p < 0.05)을 만족하지 않아 사전 규칙에 따라 Kruskal–Wallis 검정을 사용하였다."),
 ("S2", "supp_mrnasi_vs_purity.png", "9cm", "mRNAsi와 종양 순도.", "ABSOLUTE 순도가 있는 주 분석 대상자 513명. 색은 분자아형. Spearman 상관계수를 표시하였다."),
 ("S3", "supp_km_subtype_PFI_OS.png", "16cm", "아형별 Kaplan–Meier 곡선(기술적 제시).", "생존 분석 집단 중 분자아형이 알려진 대상자의 PFI와 OS. 아형 간 검정 결과는 해석하지 않으며 기술적으로만 제시한다."),
 ("S4", "supp_survival_diagnostics.png", "16cm", "생존 모형 진단(martingale·Schoenfeld 잔차).", "(a, b) mRNAsi를 뺀 다변량 모형의 martingale 잔차와 mRNAsi(SD 단위)의 관계(LOWESS), 제목에 제한 3차 스플라인 비선형항 p. (c, d) 다변량 모형 mRNAsi 항의 scaled Schoenfeld 잔차(사건 순위 시간), 제목에 비례위험 검정 p."),
 ("S5", "fig_heatmap_top_de.png", "15cm", "상위 차등발현 유전자 heatmap.", "분자아형 보정 주 모형에서 사전 기준을 만족한 상향 4개와 하향 상위 25개 유전자의 발현 z 점수(n = 506). 종양은 mRNAsi 군, 아형, mRNAsi 순으로 정렬하였다."),
 ("S6", "stage5_qc_violin.png", "16cm", "단일세포 QC 지표 분포와 표본별 임계값.", "GSE173682 자궁내막양암 5명의 필터 전 모든 바코드. 빨간 선은 표본별 임계값(log UMI·log 검출 유전자 수의 중앙값 − 3 MAD, 미토콘드리아 비율의 중앙값 + 3 MAD), 검은 선은 중앙값."),
 ("S7", "stage5_umap_harmony_before_after.png", "16cm", "Harmony 보정 전후 UMAP.", "QC를 통과한 32,535세포를 환자별로 색칠하였다. (a) 보정 전 주성분, (b) Harmony 보정 주성분."),
 ("S8", "stage5_marker_dotplot.png", "16cm", "세포 유형 marker dot plot.", "점 크기는 해당 유전자가 검출된 세포 비율, 색은 유전자별로 0–1로 척도화한 평균 log 발현. MUC16·WFDC2는 원 논문이 종양 군집 선별에 사용한 표지이다."),
 ("S9", "stage5_up_signature_gene_detection.png", "16cm", "상향 시그니처 유전자의 세포 유형별 검출 비율.", "단일세포 자료에 매핑된 49개 유전자(TCGA 1 SD당 log2FC 순). 상피는 분열 상피 군집(Leiden 20)과 나머지로 나누었다. 굵은 유전자 이름은 비증식 시그니처(24개)에 포함된 유전자."),
 ("S10", "stage5_signature_scores_by_celltype.png", "16cm", "단일세포 시그니처 점수 전체(혈관·면역 소시그니처 포함).", "(a–g) 시그니처별 세포 유형 점수의 환자 평균(점, 세포 20개 이상)과 환자 평균의 중앙값(검은 막대); 혈관(f)·면역(g) 소시그니처 포함. (h) 상피 세포를 세포주기 단계로 나눈 상향 시그니처 점수. 세포 단위 검정은 하지 않았다."),
]
L.append("### 보충 그림\n")
for n, f, w, title, desc in FIGS:
    L.append(f"![]({F}/{f}){{width={w}}}\n")
    L.append(f"**Supplementary Fig. {n}. {title}** {desc}\n")

# ---------------- 보충 표 ----------------
L.append("### 보충 표\n")
full = {}
LAB = {"POLE": "POLE", "MSI": "MSI", "CN_LOW": "CN-low", "CN_HIGH": "CN-high"}
# S1
d = pd.read_csv(f"{T}/rq1_descriptives_by_subtype_main.csv")
s1a = pd.DataFrame({"분자아형": d.subtype.map(LAB), "n": d.n, "중앙값 (IQR)": [f"{a:.3f} ({b:.3f}–{c:.3f})" for a, b, c in zip(d["median"], d.q1, d.q3)],
                    "평균 (SD)": [f"{a:.3f} ({b:.3f})" for a, b in zip(d["mean"], d.sd)], "Shapiro–Wilk p": [f"{p:.3f}" for p in d.shapiro_p]})
pw = pd.read_csv(f"{T}/rq1_pairwise_main.csv")
s1b = pd.DataFrame({"비교 (뒤 − 앞)": [f"{LAB[a]} vs {LAB[b]}" for a, b in zip(pw.group1, pw.group2)],
                    "Dunn z": [neg(f"{z:.2f}") for z in pw.z], "p (BH)": [sci(p) for p in pw.p_BH],
                    "중앙값 차이 (95% 부트스트랩 CI)": [neg(f"{m:.3f} ({l:.3f}, {h:.3f})") for m, l, h in zip(pw.median_diff_group2_minus_group1, pw.boot95_lo, pw.boot95_hi)]})
L.append("**Supplementary Table S1. 아형별 mRNAsi 기술통계와 쌍별 비교.** 분자아형이 알려진 506명. Kruskal–Wallis 뒤 Dunn 검정(Benjamini–Hochberg 보정). Dunn z는 앞 − 뒤, 중앙값 차이는 뒤 − 앞 기준이다.\n")
L.append(md(s1a) + "\n"); L.append(md(s1b) + "\n")
full["S1_descriptives"] = d; full["S1_pairwise"] = pw
# S2
cf = pd.read_csv(f"{T}/stage3_cox_full_coefficients.csv")
TERM = {"mRNAsi_perSD": "mRNAsi (1 SD)", "age10": "나이 (10세)", "stage_II": "FIGO II (vs I)", "stage_III": "FIGO III", "stage_IV": "FIGO IV",
        "grade_G3High": "G3·고등급 (vs G1–2)", "sub_POLE": "POLE (vs CN-low)", "sub_MSI": "MSI", "sub_CN_HIGH": "CN-high"}
m2 = cf[cf.model == "M2_multivariable_A"]
terms = m2[m2.endpoint == "PFI"].term.tolist()
s2 = pd.DataFrame({"항": [TERM.get(x, x) for x in terms]})
for ep in ["PFI", "OS"]:
    x = m2[m2.endpoint == ep].set_index("term").reindex(terms)
    s2[f"{ep} HR (95% CI)"] = [f"{h:.2f} ({l:.2f}–{u:.2f})" for h, l, u in zip(x.HR, x.CI_lo, x.CI_hi)]
    s2[f"{ep} p"] = [sci(p) for p in x.p]
L.append("**Supplementary Table S2. Cox 모형 전체 계수.** 아래는 사전 지정 다변량 주 모형(n = 502 ; PFI 사건 113, OS 사건 82). OS 모형은 사건/모수 9.1로 탐색적이다. POLE의 HR은 사건이 적어(PFI 3건) 해석하지 않는다. 모든 모형의 전체 계수는 별도 파일(시트 S2).\n")
L.append(md(s2) + "\n"); full["S2_cox_all_models"] = cf
# S3
cnt = pd.read_csv(f"{T}/stage4_de_counts.csv")
pur = json.load(open(f"{T}/stage5prep_summary.json"))["purity_vs_main"]["purity"]
MOD = {"main_group_plus_subtype": "주 모형: 고/저 + 아형 (n = 506)", "sens_group_unadjusted": "민감도: 고/저, 아형 미보정 (n = 506)", "sens_continuous_plus_subtype": "민감도: 연속형 mRNAsi(1 SD) + 아형 (n = 506)"}
# 캡션 기준(이분형 |log2FC| ≥ 1, 연속형 1 SD당 ≥ 0.5)으로 다시 센 개수가 결과 표와 같은지 확인
for m, thr in [("main_group_plus_subtype", 1.0), ("sens_group_unadjusted", 1.0), ("sens_continuous_plus_subtype", 0.5)]:
    _d = pd.read_csv(f"{T}/stage4_de_{m}.csv")
    _u = int(((_d["adj.P.Val"] < 0.05) & (_d.logFC >= thr)).sum()); _w = int(((_d["adj.P.Val"] < 0.05) & (_d.logFC <= -thr)).sum())
    r = cnt[cnt.model == m].iloc[0]; assert (_u, _w) == (int(r.sig_up), int(r.sig_down)), (m, _u, _w)
s3a = pd.DataFrame({"모형": cnt.model.map(MOD), "검정 유전자": [f"{v:,}" for v in cnt.tested], "FDR < 0.05": [f"{v:,}" for v in cnt["FDR_lt_0.05"]],
                    "상향*": cnt.sig_up, "하향*": [f"{v:,}" for v in cnt.sig_down]})
s3a.loc[len(s3a)] = ["민감도: 주 모형 + ABSOLUTE 순도 (n = 501)", "16,775", f"{pur['FDR05']:,}", pur["up"], pur["down"]]
de = pd.read_csv(f"{T}/stage4_de_main_group_plus_subtype.csv")
sig = de[de.direction != "ns"].copy()
top = pd.concat([sig[sig.direction == "up"].sort_values("logFC", ascending=False), sig[sig.direction == "down"].sort_values("logFC").head(20)])
s3b = pd.DataFrame({"유전자": [f"*{g}*" for g in top.Hugo_Symbol], "방향": top.direction.map({"up": "상향", "down": "하향"}),
                    "log2FC": [neg(f"{v:.2f}") for v in top.logFC], "평균 발현": [f"{v:.2f}" for v in top.AveExpr], "moderated t": [neg(f"{v:.2f}") for v in top.t], "FDR": [sci(p) for p in top["adj.P.Val"]]})
L.append("**Supplementary Table S3. 차등발현 전체 결과(주 모형, 민감도 모형, 순도 보정 모형).** (위) 모형별 유의 유전자 수. *상향·하향은 FDR < 0.05이면서 |log2FC| ≥ 1(연속형 모형은 1 SD당 ≥ 0.5). (아래) 주 모형의 유의 상향 유전자 전체(4개)와 log2FC가 가장 낮은 하향 유전자 20개. 네 모형의 전체 유전자별 결과(16,775행)는 별도 파일(시트 S3).\n")
L.append(md(s3a) + "\n"); L.append(md(s3b) + "\n")
full["S3_main"] = de; full["S3_unadjusted"] = pd.read_csv(f"{T}/stage4_de_sens_group_unadjusted.csv")
full["S3_continuous"] = pd.read_csv(f"{T}/stage4_de_sens_continuous_plus_subtype.csv"); full["S3_purity"] = pd.read_csv(f"{T}/stage5prep_de_sens_purity_adjusted.csv")
# S4
gs = pd.read_csv(f"{T}/stage4_gsea_hallmark.csv").sort_values("NES", ascending=False)
s4 = pd.DataFrame({"Hallmark 세트": [p.replace("HALLMARK_", "") for p in gs.pathway], "크기": gs["size"], "NES": [neg(f"{v:.2f}") for v in gs.NES],
                   "FDR": [sci(p) for p in gs.padj], "증식 세트": np.where(gs.proliferation_related, "예", "")})
L.append("**Supplementary Table S4. Hallmark GSEA 전체 결과.** 주 모형 moderated t 순위, fgseaMultilevel, MSigDB Hallmark v7.5.1 50개 세트. NES 내림차순. 선행 유전자(leading edge)는 별도 파일(시트 S4).\n")
L.append(md(s4) + "\n"); full["S4_gsea"] = gs
# S5
up = pd.read_csv(f"{T}/signature_up_continuous_top50.csv").sort_values("rank")
s5a = pd.DataFrame({"순위": up["rank"], "유전자": [f"*{g}*" + (f" (현 {c})" if c != g else "") for g, c in zip(up.Hugo_Symbol, up.symbol_current.fillna(up.Hugo_Symbol))],
                    "log2FC/SD": [f"{v:.2f}" for v in up.logFC_perSD], "증식 제외": np.where(up.proliferation_excluded, "제외", "비증식판"),
                    "scRNA 매핑": np.where(up.ensembl_scrna.isna(), "실패", "")})
dn = pd.read_csv(f"{T}/signature_down_all_classified.csv")
CAT = {"cilium": "섬모 (GO:0005929)", "stroma_wnt": "기질·Wnt (GO:0062023, GO:0198738, GO:0030111)", "vascular": "혈관 (GO:0001944)", "immune": "면역 (GO:0006955)", "unclassified": "미분류"}
rows = []
for c, lab in CAT.items():
    x = dn[dn.category == c].sort_values("logFC_main")
    rows.append([lab, len(x), ", ".join(f"*{g}*" for g in x.Hugo_Symbol.head(8)), int(x.ensembl_scrna.isna().sum())])
s5b = pd.DataFrame(rows, columns=["하향 소시그니처", "유전자 수", "log2FC가 가장 낮은 8개", "scRNA 매핑 실패"])
L.append("**Supplementary Table S5. 상향·하향 시그니처 유전자 목록과 매핑.** (위) 상향 시그니처 50개: 연속형 mRNAsi + 아형 모형에서 FDR < 0.05이고 1 SD당 log2FC ≥ 0.5인 110개 중 log2FC 상위 50개. '제외'는 Hallmark E2F_TARGETS·G2M_CHECKPOINT 또는 Tirosh 세포주기 유전자. (아래) 주 모형 하향 유전자 639개의 GO 소시그니처(배타 분류, 표 순서가 우선순위). 전체 목록과 매핑 정보는 별도 파일(시트 S5).\n")
L.append(md(s5a) + "\n"); L.append(md(s5b) + "\n")
full["S5_up"] = up; full["S5_down"] = dn
# S6
qc = pd.read_csv(f"{T}/stage5_qc_filter_steps.csv", index_col=0)
s6 = pd.DataFrame({"표본": qc.index, "환자": [p.replace("Patient", "P") for p in qc.patient], "입력": qc.n_input, "저UMI": qc.removed_low_counts, "저유전자": qc.removed_low_genes,
                   "고 mt%": qc.removed_high_mt, "doublet": qc.removed_doublet, "최종": qc.n_final})
s6.loc[len(s6)] = ["합계", "", qc.n_input.sum(), qc.removed_low_counts.sum(), qc.removed_low_genes.sum(), qc.removed_high_mt.sum(), qc.removed_doublet.sum(), qc.n_final.sum()]
s6b = pd.DataFrame({"표본": qc.index, "UMI 하한": [f"{v:.0f}" for v in qc.min_counts], "검출 유전자 하한": [f"{v:.0f}" for v in qc.min_genes],
                    "미토콘드리아 % 상한": [f"{v:.1f}" for v in qc.max_pct_mt], "Scrublet 자동 임계값": [f"{v:.3f}" for v in qc.scrublet_auto_threshold], "적용 임계값": "0.25"})
L.append("**Supplementary Table S6. 단일세포 QC 단계별 제거 수.** (위) 제거는 저UMI → 저유전자 → 고 미토콘드리아 비율 순서로 먼저 걸린 기준에 배정하였다. (아래) 3 MAD 임계값과 Scrublet 임계값. 자동 임계값이 3개 표본에서 실패하여 모든 표본에 Scrublet 점수 > 0.25를 적용하였다(본문 방법).\n")
L.append(md(s6) + "\n"); L.append(md(s6b) + "\n")
full["S6_qc"] = qc.reset_index()
# S7
ann = pd.read_csv(f"{T}/stage5_cluster_annotation.csv")
s7a = pd.DataFrame({"군집": ann.leiden_r1, "세포 수": [f"{v:,}" for v in ann.n_cells], "세포 유형": ann.cell_type, "세부 설명": ann.description, "근거 marker": ann.evidence_markers})
comp = pd.read_csv(f"{T}/stage5_celltype_composition_by_patient.csv", index_col=0)
s7b = comp.rename(columns=lambda c: c.replace("Patient", "P")).reset_index().rename(columns={"cell_type": "세포 유형", "total": "합계"})
L.append("**Supplementary Table S7. 군집 주석 근거와 세포 유형 구성.** (위) Harmony 보정 후 Leiden(해상도 1.0) 21개 군집의 주석. CNV 추론을 하지 않아 상피를 악성으로 판정하지 않았다. (아래) 환자별 세포 유형 세포 수(환자 내 %). 군집별 marker 평균 발현·검출 비율은 별도 파일(시트 S7).\n")
L.append(md(s7a) + "\n"); L.append(md(s7b) + "\n")
full["S7_annotation"] = ann; full["S7_composition"] = comp.reset_index()
full["S7_marker_mean"] = pd.read_csv(f"{T}/stage5_cluster_marker_mean_r1.csv"); full["S7_marker_frac"] = pd.read_csv(f"{T}/stage5_cluster_marker_frac_r1.csv")
# S8
sm = pd.read_csv(f"{T}/stage5_scores_celltype_summary_over_patients.csv", header=[0, 1], index_col=0)
SIGS = [("up_all50", "상향 49"), ("up_nonprolif25", "비증식 24"), ("up_nonprolif25_G1only", "비증식 24, G1"), ("down_cilium", "섬모"), ("down_stroma_wnt", "기질·Wnt"), ("down_vascular", "혈관"), ("down_immune", "면역")]
def s8tab(sigs):
    s = pd.DataFrame({"세포 유형": sm.index})
    for c, lab in sigs:
        s[lab] = [neg(f"{sm.loc[x, (c, 'median')]:.3f} ({sm.loc[x, (c, 'min')]:.3f}, {sm.loc[x, (c, 'max')]:.3f})") for x in sm.index]
    s["환자 수"] = [int(sm.loc[x, (sigs[0][0], "count")]) for x in sm.index]
    return s
L.append("**Supplementary Table S8. 환자 × 세포 유형 시그니처 점수.** 값은 환자 평균의 중앙값 (최솟값, 최댓값). 세포 20개 이상인 환자 × 세포 유형 조합의 환자 평균을 요약하였다. (위) 상향 시그니처, (아래) 하향 소시그니처. 환자 × 세포 유형 평균·중앙값 전체와 세포주기 단계 비율은 별도 파일(시트 S8).\n")
L.append(md(s8tab(SIGS[:3])) + "\n"); L.append(md(s8tab(SIGS[3:])) + "\n")
full["S8_patient_mean"] = pd.read_csv(f"{T}/stage5_scores_patient_celltype_mean.csv"); full["S8_patient_median"] = pd.read_csv(f"{T}/stage5_scores_patient_celltype_median.csv")
full["S8_cellcycle_phase"] = pd.read_csv(f"{T}/stage5_cellcycle_phase_by_patient_celltype.csv")

open("reports/supplementary.md", "w", encoding="utf-8").write("\n".join(L))
with pd.ExcelWriter("reports/Supplementary_Tables_full.xlsx", engine="openpyxl") as w:
    for k, v in full.items():
        v.to_excel(w, sheet_name=k[:31], index=False)
print("supplementary.md lines", len(L), "; xlsx sheets", list(full))
