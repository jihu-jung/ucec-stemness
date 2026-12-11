"""25 — 원고 수치 대조 (v4: 검토 반영 수치 추가): reports/manuscript.md에 적힌 수치를 결과 파일에서 다시 계산해 같은지 확인
각 항목: (id, 원고에 적힌 문자열, 출처 파일, 결과 파일에서 계산한 값을 원고와 같은 형식으로 만든 문자열)
판정: (1) 원고에 그 문자열이 실제로 있는지, (2) 결과 파일에서 만든 문자열과 같은지
출력: reports/manuscript_number_check.csv"""
import json, re
import numpy as np, pandas as pd
T = "results/tables"; MS = open("reports/manuscript.md", encoding="utf-8").read()
J = lambda f: json.load(open(f"{T}/{f}"))
cs, s2, s3, s4, s5p = J("cohort_summary.json"), J("stage2_summary.json"), J("stage3_summary.json"), J("stage4_summary.json"), J("stage5prep_summary.json")
qs, integ, ms = J("stage5_qc_summary.json"), J("stage5_integration_summary.json"), J("stage5_module_score_settings.json")
prolif = J("proliferation_summary.json")
cox = pd.read_csv(f"{T}/stage3_cox_results.csv"); coef = pd.read_csv(f"{T}/stage3_cox_full_coefficients.csv")
km = pd.read_csv(f"{T}/stage3_km_summary.csv"); ph = pd.read_csv(f"{T}/stage3_ph_tests.csv"); lin = pd.read_csv(f"{T}/stage3_linearity_rcs.csv")
desc = pd.read_csv(f"{T}/rq1_descriptives_by_subtype_main.csv").set_index("subtype"); pw = pd.read_csv(f"{T}/rq1_pairwise_main.csv")
cnt = pd.read_csv(f"{T}/stage4_de_counts.csv").set_index("model"); ovl = pd.read_csv(f"{T}/stage4_de_overlap.csv").set_index("comparison")
gs = pd.read_csv(f"{T}/stage4_gsea_hallmark.csv").set_index("pathway")
qc = pd.read_csv(f"{T}/stage5_qc_filter_steps.csv", index_col=0)
comp = pd.read_csv(f"{T}/stage5_celltype_composition_by_patient.csv", index_col=0)
summ = pd.read_csv(f"{T}/stage5_scores_celltype_summary_over_patients.csv", header=[0, 1], index_col=0)
eps = pd.read_csv(f"{T}/stage5_epithelial_scores_by_phase_patient.csv")
ph_ct = pd.read_csv(f"{T}/stage5_cellcycle_phase_by_patient_celltype.csv")
t1 = pd.read_csv(f"{T}/table1_smd.csv", dtype=str, keep_default_na=False)
named = pd.read_csv(f"{T}/stage5prep_named_down_genes_purity.csv")
cells = pd.read_csv("results/scrna/stage5_cell_scores.csv.gz", index_col=0)
mk = pd.read_csv(f"{T}/stage5_cluster_marker_frac_r1.csv", index_col=0)
ann = pd.read_csv(f"{T}/stage5_cluster_annotation.csv")
ds = pd.read_csv(f"{T}/analysis_dataset.csv")

f1, f2, f3 = (lambda x: f"{x:.1f}"), (lambda x: f"{x:.2f}"), (lambda x: f"{x:.3f}")
def sci(p):  # 2.6×10⁻²⁴ 형식
    m, e = f"{p:.1e}".split("e"); sup = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
    return f"{m}×10{str(int(e)).translate(sup)}"
def neg(x, fmt=f3): s = fmt(x); return s.replace("-", "−")
def C(ep, m): return cox[(cox.endpoint == ep) & (cox.model == m)].iloc[0]
def hrci(r): return f"{r.HR:.2f} ({r.CI_lo:.2f}–{r.CI_hi:.2f})"
def hrci_c(r): return f"{r.HR:.2f}({r.CI_lo:.2f}–{r.CI_hi:.2f})"
def cf(term): r = coef[(coef.endpoint == "PFI") & (coef.model == "M2_multivariable_A") & (coef.term == term)].iloc[0]; return f"{r.HR:.2f}({r.CI_lo:.2f}–{r.CI_hi:.2f})"
def S(ct, col, stat="median"): return summ.loc[ct, (col, stat)]
rows = []
def add(i, written, source, computed): rows.append(dict(id=i, written_in_manuscript=written, source=source, from_results=computed))

# 대상자
add("n_all", "표본 529개", "sample_flow.csv", f"표본 {int(pd.read_csv(f'{T}/sample_flow.csv').iloc[0].n_after)}개")
add("n_main", "526명을 주 분석", "cohort_summary.json", f"{cs['n']['main']}명을 주 분석")
add("n_hi_lo", "(각 263명)", "cohort_summary.json", f"(각 {cs['n_by_group_main']['High']}명)" if cs['n_by_group_main']['High'] == cs['n_by_group_main']['Low'] else "")
add("median_cut", "중앙값(0.394)", "cohort_summary.json", f"중앙값({cs['stemness_median_main']:.3f})")
add("n_surv", "524명(PFI 사건 119, OS 사건 87)", "cohort_summary.json", f"{cs['n']['survival']}명(PFI 사건 {cs['events']['PFI_survival']}, OS 사건 {cs['events']['OS_survival']})")
add("n_mv", "502명(PFI 사건 113, OS 사건 82)", "cohort_summary.json", f"{cs['n']['survival_multivariable_A']}명(PFI 사건 {cs['events']['PFI_multivariable_A']}, OS 사건 {cs['events']['OS_multivariable_A']})")
add("n_rq1", "506명을 사용", "stage2_summary.json", f"{s2['rq1_main']['n']}명을 사용")
add("n_purity", "(주 분석 513명, 생존 511명, 다변량 497명, 차등발현 501명)", "cohort_summary.json, stage5prep_summary.json", f"(주 분석 {cs['n']['purity_adjusted']}명, 생존 {cs['n']['purity_adjusted_survival']}명, 다변량 {cs['n']['purity_adjusted_survival_multivariable_A']}명, 차등발현 {s5p['purity_vs_main']['purity']['n']}명)")
s_ = ds[ds.in_survival & ~ds.in_survival_multivariable_A]
add("mv_excl", "분자아형 결측 20명과 나이 결측 2명", "analysis_dataset.csv", f"분자아형 결측 {s_.subtype.isna().sum()}명과 나이 결측 {s_.age.isna().sum()}명")
add("epv", "사건/모수 12.6", "cohort_summary.json", f"사건/모수 {cs['EPV_multivariable_A']['PFI']}")
add("epv_os", "사건/모수가 9.1", "cohort_summary.json", f"사건/모수가 {cs['EPV_multivariable_A']['OS']}")
# Table 1 / 3.1
add("t1_rnass", "0.394(IQR 0.336–0.456)", "table1_smd.csv", t1.iloc[1].Overall.replace(" (", "(IQR ").replace("(IQR ", "(IQR ", 1))
def lvl(v, l): return t1[(t1.variable == v) & (t1.level == l)].iloc[0]
add("t1_g3", "(75.3% 대 38.8%, SMD 0.79)", "table1_smd.csv", f"({lvl('Grade','G3').High.split('(')[1][:-1]} 대 {lvl('Grade','G3').Low.split('(')[1][:-1]}, SMD {lvl('Grade','G3').SMD})")
add("t1_cnlow", "(12.6% 대 45.5%, SMD −0.77)", "table1_smd.csv", f"({lvl('Molecular subtype','CN_LOW').High.split('(')[1][:-1]} 대 {lvl('Molecular subtype','CN_LOW').Low.split('(')[1][:-1]}, SMD {lvl('Molecular subtype','CN_LOW').SMD.replace('-', '−')})")
add("t1_cnhigh", "(45.5% 대 18.6%, SMD 0.60)", "table1_smd.csv", f"({lvl('Molecular subtype','CN_HIGH').High.split('(')[1][:-1]} 대 {lvl('Molecular subtype','CN_HIGH').Low.split('(')[1][:-1]}, SMD {lvl('Molecular subtype','CN_HIGH').SMD})")
add("t1_serous", "(27.8% 대 13.3%, SMD 0.36)", "table1_smd.csv", f"({lvl('Histology','Serous').High.split('(')[1][:-1]} 대 {lvl('Histology','Serous').Low.split('(')[1][:-1]}, SMD {lvl('Histology','Serous').SMD})")
add("t1_purity", "종양 순도(SMD 0.43)", "table1_smd.csv", f"종양 순도(SMD {lvl('ABSOLUTE purity','median (IQR)').SMD})")
add("t1_age", "나이(SMD 0.28)", "table1_smd.csv", f"나이(SMD {lvl('Age (years)','median (IQR)').SMD})")
add("t1_stage", "최대 |SMD| 0.26", "table1_smd.csv", f"최대 |SMD| {lvl('FIGO stage','max |SMD| over levels').SMD}")
# RQ1
r = s2["rq1_main"]
add("kw", f"H = 112.9, df = 3, p = 2.6×10⁻²⁴, ε² = 0.22", "stage2_summary.json", f"H = {r['omnibus_stat_H']:.1f}, df = {r['omnibus_df']}, p = {sci(r['omnibus_p'])}, ε² = {r['epsilon_squared']:.2f}")
add("med_sub", "CN-low 0.333, MSI 0.392, CN-high 0.432, POLE 0.434", "rq1_descriptives_by_subtype_main.csv",
    f"CN-low {desc.loc['CN_LOW','median']:.3f}, MSI {desc.loc['MSI','median']:.3f}, CN-high {desc.loc['CN_HIGH','median']:.3f}, POLE {desc.loc['POLE','median']:.3f}")
q = pw[(pw.group1 == "CN_LOW") & (pw.group2 == "CN_HIGH")].iloc[0]
add("dunn_cn", "0.099(95% CI 0.075–0.123) 높았고(Dunn BH p = 6.0×10⁻²³)", "rq1_pairwise_main.csv", f"{q.median_diff_group2_minus_group1:.3f}(95% CI {q.boot95_lo:.3f}–{q.boot95_hi:.3f}) 높았고(Dunn BH p = {sci(q.p_BH)})")
q = pw[(pw.group1 == "POLE") & (pw.group2 == "CN_HIGH")].iloc[0]
add("dunn_pole", "(BH p = 0.91)", "rq1_pairwise_main.csv", f"(BH p = {q.p_BH:.2f})")
add("sd", "표준편차(0.090)", "cohort_summary.json", f"표준편차({cs['stemness_sd_main']:.3f})")
add("rho_pur", "(ρ = 0.25, n = 513)", "stage2_summary.json", f"(ρ = {s2['purity_spearman_all']['rho']:.2f}, n = {s2['purity_spearman_all']['n']})")
po = s2["purity_adjusted_ols"]
add("wald", "Wald F 129.8 → 129.4", "stage2_summary.json", f"Wald F {po['subtype_wald_unadjusted']['F']:.1f} → {po['subtype_wald_purity_adjusted']['F']:.1f}")
# RQ2
k = km.set_index(["endpoint", "group"])
add("km_p", "PFI(log-rank p = 0.064)와 OS(p = 0.057)", "stage3_km_summary.csv", f"PFI(log-rank p = {k.loc[('PFI','High')].logrank_p:.3f})와 OS(p = {k.loc[('OS','High')].logrank_p:.3f})")
add("km_ev", "70/262, 저 stemness군은 49/262", "stage3_km_summary.csv", f"{int(k.loc[('PFI','High')].events)}/{int(k.loc[('PFI','High')].n)}, 저 stemness군은 {int(k.loc[('PFI','Low')].events)}/{int(k.loc[('PFI','Low')].n)}")
m1 = C("PFI", "M1_univariable")
add("pfi_uni", f"PFI HR은 1.36(95% CI 1.13–1.64, p = 0.0013)", "stage3_cox_results.csv", f"PFI HR은 {m1.HR:.2f}(95% CI {m1.CI_lo:.2f}–{m1.CI_hi:.2f}, p = {m1.p:.4f})")
add("pfi_uni_same", "1.36(1.12–1.65)", "stage3_cox_results.csv", hrci_c(C("PFI", "M1b_univariable_same_n")))
m2 = C("PFI", "M2_multivariable_A")
add("pfi_mv", "1.15(0.92–1.43, p = 0.21)", "stage3_cox_results.csv", f"{m2.HR:.2f}({m2.CI_lo:.2f}–{m2.CI_hi:.2f}, p = {m2.p:.2f})")
add("stage3", "III기(HR 2.31, 1.48–3.60)", "stage3_cox_full_coefficients.csv", "III기(HR {}, {})".format(*cf("stage_III")[:-1].split("(")))
add("stage4", "IV기(4.89, 2.71–8.81)", "stage3_cox_full_coefficients.csv", "IV기({}, {})".format(*cf("stage_IV")[:-1].split("(")))
add("age", "나이 10세당 0.81(0.66–1.00)", "stage3_cox_full_coefficients.csv", f"나이 10세당 {cf('age10')}")
add("grade", "등급 G3·고등급 1.27(0.73–2.22)", "stage3_cox_full_coefficients.csv", f"등급 G3·고등급 {cf('grade_G3High')}")
add("cnh", "CN-high(CN-low 대비) 1.97(0.98–3.94)", "stage3_cox_full_coefficients.csv", f"CN-high(CN-low 대비) {cf('sub_CN_HIGH')}")
add("lin", "비선형항 p = 0.91", "stage3_linearity_rcs.csv", f"비선형항 p = {lin[(lin.endpoint=='PFI')&(lin.model=='M2')].p_nonlinear.iloc[0]:.2f}")
add("ph", "Schoenfeld p = 0.85", "stage3_ph_tests.csv", f"Schoenfeld p = {ph[(ph.endpoint=='PFI')&(ph.model=='M2_multivariable_A')&(ph.term=='mRNAsi_perSD')].p.iloc[0]:.2f}")
surv60 = {s: k.loc[('PFI', f'subtype_{s}')].surv_60mo for s in ["POLE", "CN_LOW", "MSI", "CN_HIGH"]}
add("km60", "POLE 0.92, CN-low 0.80, MSI 0.77, CN-high 0.47", "stage3_km_summary.csv", f"POLE {surv60['POLE']:.2f}, CN-low {surv60['CN_LOW']:.2f}, MSI {surv60['MSI']:.2f}, CN-high {surv60['CN_HIGH']:.2f}")
for m, lab in [("Sa_strat_subtype", "아형 층화"), ("Sb2_purity_multivariable", "순도 추가"), ("Sc_prolif_multivariable", "증식 점수 추가"), ("Sd_histology", "조직형 추가"), ("Se2_incl_neoadj_multivariable", "신보조요법 환자 포함")]:
    add(f"sens_{m}", f"{lab} {hrci_c(C('PFI', m))}", "stage3_cox_results.csv", f"{lab} {hrci_c(C('PFI', m))}")
sens = [C("PFI", m).HR for m in ["Sa_strat_subtype", "Sb2_purity_multivariable", "Sc_prolif_multivariable", "Sd_histology", "Se2_incl_neoadj_multivariable"]]
add("sens_range", "보정 HR은 1.04–1.15", "stage3_cox_results.csv", f"보정 HR은 {min(sens):.2f}–{max(sens):.2f}")
add("x1", "아형만 보정하면 HR 1.22(0.99–1.52)", "stage3_cox_results.csv", f"아형만 보정하면 HR {hrci_c(C('PFI','X1_subtype_only'))}")
add("x2", "임상 공변량만 보정하면 1.11(0.90–1.37)", "stage3_cox_results.csv", f"임상 공변량만 보정하면 {hrci_c(C('PFI','X2_clinical_no_subtype'))}")
add("x3", "MSI 1.30(0.83–2.01), CN-low 1.24(0.72–2.11), CN-high 1.19(0.90–1.57)", "stage3_cox_results.csv",
    f"MSI {hrci_c(C('PFI','X3_within_MSI'))}, CN-low {hrci_c(C('PFI','X3_within_CN_LOW'))}, CN-high {hrci_c(C('PFI','X3_within_CN_HIGH'))}")
add("pole_ev", "사건이 3건", "stage3_cox_results.csv", f"사건이 {int(C('PFI','X3_within_POLE').events)}건")
add("inter", "상호작용은 확인되지 않았다(우도비 p = 0.60)", "stage3_summary.json", f"상호작용은 확인되지 않았다(우도비 p = {s3['interaction_mRNAsi_x_subtype_PFI']['p']:.2f})")
o1, o2 = C("OS", "M1_univariable"), C("OS", "M2_multivariable_A")
add("os", "1.25(1.00–1.56, p = 0.047)였으나 다변량 HR은 0.96(0.74–1.26)", "stage3_cox_results.csv", f"{o1.HR:.2f}({o1.CI_lo:.2f}–{o1.CI_hi:.2f}, p = {o1.p:.3f})였으나 다변량 HR은 {hrci_c(o2)}")
# DE
add("genes", "17,497개 중 16,775개", "stage4_summary.json", f"{s4['genes_before_filter']:,}개 중 {s4['genes_tested']:,}개")
add("nan_rows", "결측값이 있는 행(3,017행), 완전히 중복된 행(4행)", "stage4_summary.json", f"결측값이 있는 행({s4['rows_dropped_NaN']:,}행), 완전히 중복된 행({s4['exact_duplicate_rows_dropped']}행)")
add("neg", "(168,626개 원소)", "stage4_summary.json", f"({s4['negative_values_set_to_0']:,}개 원소)")
add("de_main", "9,042개가 FDR < 0.05", "stage4_de_counts.csv", f"{cnt.loc['main_group_plus_subtype','FDR_lt_0.05']:,}개가 FDR < 0.05")
add("de_updown", "상향 4개(*TNNT1*, *CBS*, *ACTL8*, *UCHL1*), 하향 639개", "stage4_de_counts.csv", f"상향 {cnt.loc['main_group_plus_subtype','sig_up']}개(*TNNT1*, *CBS*, *ACTL8*, *UCHL1*), 하향 {cnt.loc['main_group_plus_subtype','sig_down']}개")
add("de_unadj", "상향 108개, 하향 912개", "stage4_de_counts.csv", f"상향 {cnt.loc['sens_group_unadjusted','sig_up']}개, 하향 {cnt.loc['sens_group_unadjusted','sig_down']}개")
add("de_r", "log2FC 상관은 0.94", "stage4_summary.json", f"log2FC 상관은 {s4['logFC_correlation_main_vs_unadjusted']:.2f}")
add("de_shared", "하향 639개 중 567개가 두 모형에 공통", "stage4_de_overlap.csv", f"하향 {ovl.loc['main vs unadjusted','down_main']}개 중 {ovl.loc['main vs unadjusted','down_shared']}개가 두 모형에 공통")
add("de_cont", "상향 110개, 하향 1,270개", "stage4_de_counts.csv", f"상향 {cnt.loc['sens_continuous_plus_subtype','sig_up']}개, 하향 {cnt.loc['sens_continuous_plus_subtype','sig_down']:,}개")
add("gsea_n", "35개가 FDR < 0.05", "stage4_gsea_hallmark.csv", f"{(gs.padj < 0.05).sum()}개가 FDR < 0.05")
for pth, w in [("E2F_TARGETS", "4.51"), ("MYC_TARGETS_V1", "4.50"), ("G2M_CHECKPOINT", "4.14"), ("OXIDATIVE_PHOSPHORYLATION", "3.76"),
               ("EPITHELIAL_MESENCHYMAL_TRANSITION", "−2.85"), ("UV_RESPONSE_DN", "−2.36"), ("MYOGENESIS", "−2.33"), ("ANGIOGENESIS", "−2.25")]:
    add(f"nes_{pth}", f"{pth}({w})" if pth not in ("E2F_TARGETS",) else f"E2F_TARGETS(NES {w})", "stage4_gsea_hallmark.csv",
        (f"{pth}({gs.loc['HALLMARK_'+pth,'NES']:.2f})" if pth != "E2F_TARGETS" else f"E2F_TARGETS(NES {gs.loc['HALLMARK_E2F_TARGETS','NES']:.2f})").replace("-", "−"))
add("rho_prolif", "ρ = 0.68", "proliferation_summary.json", f"ρ = {prolif['spearman_mRNAsi_vs_prolif']['rho']:.2f}")
add("prolif_n", "327개 유전자", "proliferation_summary.json", f"{prolif['n_genes_used']}개 유전자")
pv = s5p["purity_vs_main"]
add("pur_n", "순도를 추가한 모형(n = 501)", "stage5prep_summary.json", f"순도를 추가한 모형(n = {s5p['purity_model_n']})")
add("pur_r", "전체 유전자의 log2FC 상관은 0.98", "stage5prep_summary.json", f"전체 유전자의 log2FC 상관은 {pv['logFC_pearson_all']:.2f}")
add("pur_keep", "639개 중 502개가 순도 보정 후에도", "stage5prep_summary.json", f"{pv['main']['down']}개 중 {pv['shared_down']}개가 순도 보정 후에도")
add("pur_lost", "나머지 137개도 모두", "stage5prep_summary.json", f"나머지 {pv['main_down_lost_but_FDR05_same_direction']}개도 모두" if pv['main_down_lost_in_purity'] == pv['main_down_lost_but_FDR05_same_direction'] else "")
dc = {d["category"]: d for d in s5p["down_categories"]}
add("pur_cat", "섬모 94%(60/64), 면역 86%(24/28), 기질·Wnt 73%(69/94), 혈관 65%(26/40)", "stage5prep_summary.json",
    ", ".join(f"{lab} {100*dc[c]['retained_strict']/dc[c]['n']:.0f}%({dc[c]['retained_strict']}/{dc[c]['n']})" for c, lab in [("cilium","섬모"),("immune","면역"),("stroma_wnt","기질·Wnt"),("vascular","혈관")]))
nm = named.set_index(named.columns[0]) if "Hugo_Symbol" not in named.columns else named.set_index("Hugo_Symbol")
lfc_cols = [c for c in nm.columns if "logFC" in c]
add("cdhr4", "*CDHR4*의 log2FC는 −2.23에서 −2.26", "stage5prep_named_down_genes_purity.csv", f"*CDHR4*의 log2FC는 {neg(nm.loc['CDHR4', lfc_cols[0]], f2)}에서 {neg(nm.loc['CDHR4', lfc_cols[1]], f2)}")
add("sfrp4", "*SFRP4*는 −2.25에서 −1.83", "stage5prep_named_down_genes_purity.csv", f"*SFRP4*는 {neg(nm.loc['SFRP4', lfc_cols[0]], f2)}에서 {neg(nm.loc['SFRP4', lfc_cols[1]], f2)}")
add("sig_cand", "110개 중 log2FC 상위 50개", "stage5prep_summary.json", f"{s5p['up_signature']['n_candidates']}개 중 log2FC 상위 {s5p['up_signature']['N']}개")
add("sig_np", "제외한 25개", "stage5prep_summary.json", f"제외한 {s5p['up_signature']['n_nonprolif']}개")
add("sig_max", "최대 0.77", "stage5prep_summary.json", f"최대 {s5p['up_signature']['logFC_range'][1]:.2f}")
add("unclass", "639개 중 413개가 미분류", "signature_down_all_classified.csv", f"639개 중 {(pd.read_csv(f'{T}/signature_down_all_classified.csv').category=='unclassified').sum()}개가 미분류")
# scRNA
add("sc_flow", "36,227개 바코드 중 표본별 QC 후 33,077개가 남았고, doublet 542개(표본별 1.0–2.3%)를 추가로 제거해 32,535개 세포와 27,247개 유전자", "stage5_qc_filter_steps.csv, stage5_qc_summary.json",
    f"{qc.n_input.sum():,}개 바코드 중 표본별 QC 후 {qc.n_after_qc.sum():,}개가 남았고, doublet {qc.removed_doublet.sum()}개(표본별 {qc.doublet_rate_pct.min():.1f}–{qc.doublet_rate_pct.max():.1f}%)를 추가로 제거해 {qs['n_cells_final']:,}개 세포와 {qs['n_genes_final']:,}개 유전자")
add("sc_mt", "표본별 상한 12.4–21.9%", "stage5_qc_filter_steps.csv", f"표본별 상한 {qc.max_pct_mt.min():.1f}–{qc.max_pct_mt.max():.1f}%")
add("sc_thr", "(0.255, 0.263)", "stage5_qc_filter_steps.csv", "({:.3f}, {:.3f})".format(*sorted(qc.scrublet_auto_threshold)[:2]))
add("sc_thr_fail", "0.55–0.60", "stage5_qc_filter_steps.csv", f"{sorted(qc.scrublet_auto_threshold)[2]:.2f}–{sorted(qc.scrublet_auto_threshold)[4]:.2f}")
add("harm", "0.51에서 0.82로 올랐고, 한 환자가 90% 이상인 군집은 21개 중 6개에서 16개 중 1개", "stage5_integration_summary.json",
    f"{integ['batch']['pre']['weighted_mean_patient_entropy']:.2f}에서 {integ['batch']['post']['weighted_mean_patient_entropy']:.2f}로 올랐고, 한 환자가 90% 이상인 군집은 {integ['batch']['pre']['n_clusters']}개 중 {integ['batch']['pre']['clusters_single_patient_ge90pct']}개에서 {integ['batch']['post']['n_clusters']}개 중 {integ['batch']['post']['clusters_single_patient_ge90pct']}개")
add("n_clu", "해상도 1.0의 21개 군집", "stage5_cluster_annotation.csv", f"해상도 1.0의 {len(ann)}개 군집")
pct = comp.drop(columns="total").apply(lambda c: c.str.extract(r"\(([\d.]+)%\)")[0].astype(float))
add("comp_ep", "상피 비율은 5.6–47.8%, 섬모 상피 비율은 0.4–19.0%", "stage5_celltype_composition_by_patient.csv",
    f"상피 비율은 {pct.loc['Epithelial'].min():.1f}–{pct.loc['Epithelial'].max():.1f}%, 섬모 상피 비율은 {pct.loc['Ciliated epithelial'].min():.1f}–{pct.loc['Ciliated epithelial'].max():.1f}%")
add("c17", "143개 세포의 작은 기질 군집", "stage5_cluster_annotation.csv", f"{int(ann.loc[ann.leiden_r1==17,'n_cells'].iloc[0])}개 세포의 작은 기질 군집")
up_meds = summ[("up_all50", "median")]
add("up_range", "환자 평균의 중앙값 −0.018 ~ −0.003", "stage5_scores_celltype_summary_over_patients.csv", f"환자 평균의 중앙값 {neg(up_meds.min())} ~ {neg(up_meds.max())}")
c20 = cells[cells.cell_subtype.str.startswith("20:")]
add("c20", "분열 상피 군집(347세포)에 몰려 있었다(군집 평균 0.21)", "stage5_cell_scores.csv.gz", f"분열 상피 군집({len(c20)}세포)에 몰려 있었다(군집 평균 {c20.up_all50.mean():.2f})")
e = eps.set_index(["patient", "cycling"])
g1 = e.xs("G1", level=1).up_all50; sg = e.xs("S/G2M", level=1).up_all50
add("ep_g1", "G1 세포에서 −0.012 ~ −0.006", "stage5_epithelial_scores_by_phase_patient.csv", f"G1 세포에서 {neg(g1.min())} ~ {neg(g1.max())}")
s4p = sg.drop("Patient2")
add("ep_sg", "4명(P1, P3, P4, P5)이 0.079–0.129, 1명(P2)이 −0.002", "stage5_epithelial_scores_by_phase_patient.csv", f"4명(P1, P3, P4, P5)이 {s4p.min():.3f}–{s4p.max():.3f}, 1명(P2)이 {neg(sg['Patient2'])}")
npg = e.xs("S/G2M", level=1).up_nonprolif25
add("ep_np", "S/G2M 상피에서 0.032–0.058로 높았고(P2 −0.0105)", "stage5_epithelial_scores_by_phase_patient.csv", f"S/G2M 상피에서 {npg.drop('Patient2').min():.3f}–{npg.drop('Patient2').max():.3f}로 높았고(P2 {neg(npg['Patient2'], lambda x: f'{x:.4f}')})")
g1o = summ.loc["Epithelial", ("up_nonprolif25_G1only", "min")], summ.loc["Epithelial", ("up_nonprolif25_G1only", "max")]
add("g1only", "상피의 환자 평균이 −0.010–0.000", "stage5_scores_celltype_summary_over_patients.csv", f"상피의 환자 평균이 {neg(g1o[0])}–{abs(g1o[1]):.3f}")
add("cil", "중앙값 0.40, 범위 0.32–0.53", "stage5_scores_celltype_summary_over_patients.csv", f"중앙값 {S('Ciliated epithelial','down_cilium'):.2f}, 범위 {S('Ciliated epithelial','down_cilium','min'):.2f}–{S('Ciliated epithelial','down_cilium','max'):.2f}")
add("str_f", "섬유모세포/기질(0.13, 0.03–0.22)", "stage5_scores_celltype_summary_over_patients.csv", f"섬유모세포/기질({S('Fibroblast/stromal','down_stroma_wnt'):.2f}, {S('Fibroblast/stromal','down_stroma_wnt','min'):.2f}–{S('Fibroblast/stromal','down_stroma_wnt','max'):.2f})")
add("str_s", "평활근/혈관주위세포(0.07, 0.03–0.16)", "stage5_scores_celltype_summary_over_patients.csv", f"평활근/혈관주위세포({S('Smooth muscle/pericyte','down_stroma_wnt'):.2f}, {S('Smooth muscle/pericyte','down_stroma_wnt','min'):.2f}–{S('Smooth muscle/pericyte','down_stroma_wnt','max'):.2f})")
add("imm", "상피(0.09)와 섬유모세포(0.08)", "stage5_scores_celltype_summary_over_patients.csv", f"상피({S('Epithelial','down_immune'):.2f})와 섬유모세포({S('Fibroblast/stromal','down_immune'):.2f})")
tnk = 1 - ph_ct[  # 세포 수 가중 (환자 단순 평균은 49%)
    ph_ct.cell_type == "T/NK"].pipe(lambda d: (d.G1 * d.n_cells).sum() / d.n_cells.sum())
tnk_mk = mk.loc[ann[ann.cell_type == "T/NK"].leiden_r1.values, "MKI67"].max()
add("tnk", "T/NK 세포의 48%가 S/G2M", "stage5_cellcycle_phase_by_patient_celltype.csv", f"T/NK 세포의 {100*tnk:.0f}%가 S/G2M")
add("tnk_mk", "MKI67 검출은 1% 이하", "stage5_cluster_marker_frac_r1.csv", "MKI67 검출은 1% 이하" if tnk_mk <= 0.01 else f"MKI67 검출 최대 {100*tnk_mk:.1f}%")
det = pd.read_csv(f"{T}/stage5_up_signature_gene_detection_by_celltype.csv", index_col=0)
cyc = det["Epithelial (cycling, cl.20)"]
add("det_cyc", "분열 상피에서만 22–61%", "stage5_up_signature_gene_detection_by_celltype.csv", f"분열 상피에서만 {100*cyc[['MCM10','CDCA5','OIP5','ESCO2','SGO1','MND1','FAM83D','NEIL3','DEPDC1B']].min():.0f}–{100*cyc[['MCM10','CDCA5','OIP5','ESCO2','SGO1','MND1','FAM83D','NEIL3','DEPDC1B']].max():.0f}%")
lowg = det.drop(columns="proliferation_excluded").loc[["ACTL8", "TERT", "DUSP9", "KLRG2", "CBS", "GLDC", "DHRS2", "RDM1"]].max(1).max()
add("det_low", "검출 비율이 8% 이하", "stage5_up_signature_gene_detection_by_celltype.csv", f"검출 비율이 {100*lowg:.0f}% 이하")
add("hi_cnh", "45.5%(아형이 알려진 대상자 기준)", "table1_smd.csv", f"{lvl('Molecular subtype','CN_HIGH').High.split('(')[1][:-1]}(아형이 알려진 대상자 기준)")
add("sig_used", "49개 유전자 사용", "stage5_module_score_settings.json", f"{ms['genes']['up_all50']['n_used']}개 유전자 사용")
add("sig_used_np", "24개 사용", "stage5_module_score_settings.json", f"{ms['genes']['up_nonprolif25']['n_used']}개 사용")

# Table 2 행 전체
T2 = [("단변량", "사전", "M1_univariable"), ("다변량 (나이, 병기, 등급, 아형)", "사전, 주 모형", "M2_multivariable_A"), ("a 아형 층화", "사전", "Sa_strat_subtype"),
      ("b + 종양 순도", "사전", "Sb2_purity_multivariable"), ("c + 증식 점수", "사전", "Sc_prolif_multivariable"), ("d + 조직형", "사전", "Sd_histology"),
      ("e 신보조요법 환자 포함", "사전", "Se2_incl_neoadj_multivariable"), ("아형만 보정", "사후", "X1_subtype_only"), ("임상 공변량만 (아형 제외)", "사후", "X2_clinical_no_subtype")]
for lab, kind, m in T2:
    a, b = C("PFI", m), C("OS", m)
    s = f"| {lab} | {kind} | {int(a.n)} ({int(a.events)}) | {hrci(a)} | {int(b.n)} ({int(b.events)}) | {hrci(b)} |"
    add(f"T2_{m}", s, "stage3_cox_results.csv", s)
# Table 1 행 전체 (원고 표 형식으로 다시 만듦)
KO = {"Molecular subtype": "분자아형", "Histology": "조직형", "FIGO stage": "FIGO 병기", "Grade": "등급"}
LV = {"CN_LOW": "CN-low", "CN_HIGH": "CN-high"}
first = set()
for _, r in t1.iterrows():
    if r.level in ("", "max |SMD| over levels", "Missing, n") or r.variable in ("mRNAsi (RNAss)", "Age (years)", "ABSOLUTE purity"): continue
    v = KO[r.variable]; vcell = "" if v in first else v; first.add(v)
    s = (f"| {vcell} |" if vcell else "| |") + f" {LV.get(r.level, r.level)} | {r.Overall} | {r.Low} | {r.High} | {r.SMD.replace('-', '−')} |"
    add(f"T1_{r.variable}_{r.level}", s, "table1_smd.csv", s)
for var, lab in [("mRNAsi (RNAss)", "mRNAsi"), ("Age (years)", "나이 (세)"), ("ABSOLUTE purity", "ABSOLUTE 순도")]:
    r = lvl(var, "median (IQR)")
    s = f"| {lab} | 중앙값 (IQR) | {r.Overall} | {r.Low} | {r.High} | {r.SMD} |"
    add(f"T1_{var}", s, "table1_smd.csv", s)

# v2 추가 수치
add("vif", "VIF 약 2.1", "stage3_summary.json", f"VIF 약 {s3['VIF_prolif_model_PFI']['mRNAsi_perSD']:.1f}")
add("ph_os_s3", "III기 Schoenfeld p = 0.018", "stage3_ph_tests.csv", f"III기 Schoenfeld p = {ph[(ph.endpoint=='OS')&(ph.model=='M2_multivariable_A')&(ph.term=='stage_III')].p.iloc[0]:.3f}")
pa = C("OS", "PHalt_strat_stage")
add("ph_alt", "병기를 층화한 OS 모형(HR 0.97, 0.75–1.27)", "stage3_cox_results.csv", f"병기를 층화한 OS 모형(HR {pa.HR:.2f}, {pa.CI_lo:.2f}–{pa.CI_hi:.2f})")
add("epr1", "*EPR1* 1개가 빠져 상향 49개, 비증식 24개", "stage5_module_score_settings.json",
    f"*{ms['genes']['up_all50']['dropped_not_mapped'][0]}* {len(ms['genes']['up_all50']['dropped_not_mapped'])}개가 빠져 상향 {ms['genes']['up_all50']['n_used']}개, 비증식 {ms['genes']['up_nonprolif25']['n_used']}개")

# v4 추가 수치 (최종 검토 반영)
dcont = pd.read_csv(f"{T}/stage4_de_sens_continuous_plus_subtype.csv")
u5 = int(((dcont["adj.P.Val"] < 0.05) & (dcont.logFC >= 0.5)).sum()); d5 = int(((dcont["adj.P.Val"] < 0.05) & (dcont.logFC <= -0.5)).sum())
add("cont_thr_up", "만족한 110개", "stage4_de_sens_continuous_plus_subtype.csv (FDR<0.05 & logFC/SD≥0.5 재계산)", f"만족한 {u5}개")
add("cont_thr_counts", "상향 110 / 하향 1,270 (stage4_de_counts.csv)", "stage4_de_sens_continuous_plus_subtype.csv (FDR<0.05 & |logFC/SD|≥0.5 재계산)",
    f"상향 {u5} / 하향 {d5:,} (stage4_de_counts.csv)" if (u5, d5) == (int(cnt.loc['sens_continuous_plus_subtype','sig_up']), int(cnt.loc['sens_continuous_plus_subtype','sig_down'])) else "개수 불일치")
add("pur_de_n", "순도 보정 모형(완전 사례 501명)", "stage5prep_summary.json", f"순도 보정 모형(완전 사례 {s5p['purity_vs_main']['purity']['n']}명)")
add("sd_cox", "1 SD(0.090) 단위", "cohort_summary.json (09 스크립트가 주 분석 SD로 표준화)", f"1 SD({cs['stemness_sd_main']:.3f}) 단위")
sigp = pw[pw.p_BH < 0.05].median_diff_group2_minus_group1.abs()
add("pair_diff", "차이가 확인된 아형 쌍의 중앙값 차이(0.04–0.10)", "rq1_pairwise_main.csv (BH p<0.05 쌍)", f"차이가 확인된 아형 쌍의 중앙값 차이({sigp.min():.2f}–{sigp.max():.2f})")
add("ph_os_s3_txt", "FIGO III기 항이 비례위험 가정을 위반하였으나(Schoenfeld p = 0.018)", "stage3_ph_tests.csv",
    f"FIGO III기 항이 비례위험 가정을 위반하였으나(Schoenfeld p = {ph[(ph.endpoint=='OS')&(ph.model=='M2_multivariable_A')&(ph.term=='stage_III')].p.iloc[0]:.3f})")
add("ph_alt_txt", "병기로 층화한 모형에서도 HR은 0.97(0.75–1.27)", "stage3_cox_results.csv", f"병기로 층화한 모형에서도 HR은 {pa.HR:.2f}({pa.CI_lo:.2f}–{pa.CI_hi:.2f})")
cann = pd.read_csv("results/scrna/stage5_cell_annotation.csv.gz")
c20p = cann[cann.leiden_r1.astype(str) == "20"].patient.value_counts()
top2 = c20p.iloc[:2]
add("c20_patients", "분열 상피 군집 347세포 중 319개(91.9%)는 P3(236개)와 P4(83개)에서 나왔다", "results/scrna/stage5_cell_annotation.csv.gz (leiden_r1 = 20)",
    f"분열 상피 군집 {c20p.sum()}세포 중 {top2.sum()}개({100*top2.sum()/c20p.sum():.1f}%)는 {top2.index[0].replace('Patient','P')}({top2.iloc[0]}개)와 {top2.index[1].replace('Patient','P')}({top2.iloc[1]}개)에서 나왔다")
add("c20_lim", "분열 상피 세포는 주로 2명에게서 나왔다", "results/scrna/stage5_cell_annotation.csv.gz", f"분열 상피 세포는 주로 {len(top2)}명에게서 나왔다" if top2.sum() / c20p.sum() > 0.8 else "2명 비중 80% 이하")
add("neg_zero", "음수 값(168,626개 원소)은 0으로", "stage4_summary.json", f"음수 값({s4['negative_values_set_to_0']:,}개 원소)은 0으로")

out = pd.DataFrame(rows)
SUPP = open("reports/supplementary.md", encoding="utf-8").read()
out["in_manuscript"] = [ (s in MS) if i != "cont_thr_counts" else ("1 SD당 ≥ 0.5" in SUPP) for i, s in zip(out.id, out.written_in_manuscript)]
out["matches_results"] = out.written_in_manuscript == out.from_results
out["verdict"] = np.where(out.in_manuscript & out.matches_results, "일치", np.where(~out.in_manuscript, "원고에서 문자열 못 찾음", "불일치"))
out.to_csv("reports/manuscript_number_check.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 90)
print(out.verdict.value_counts().to_string())
print(out[out.verdict != "일치"][["id", "written_in_manuscript", "from_results", "in_manuscript"]].to_string())
