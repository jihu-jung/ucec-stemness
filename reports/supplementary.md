## 부록: 보충 자료 (Supplementary Materials)

보충 그림 S1–S10과 보충 표 S1–S8을 본문 번호 순서대로 싣는다. 행이 많은 표(S2, S3, S5, S7, S8)는 상위 행이나 요약만 싣고, 전체 표는 별도 파일(Supplementary_Tables_full.xlsx, 표 번호별 시트)로 제공한다.

### 보충 그림

![](results/figures/qc_rq1_distribution_by_subtype.png){width=16cm}

**Supplementary Fig. S1. 아형별 mRNAsi 분포 점검.** 분자아형이 알려진 506명. 위: 히스토그램, 아래: 정규 Q-Q plot과 Shapiro–Wilk p. CN-low가 정규성 기준(p < 0.05)을 만족하지 않아 사전 규칙에 따라 Kruskal–Wallis 검정을 사용하였다.

![](results/figures/supp_mrnasi_vs_purity.png){width=9cm}

**Supplementary Fig. S2. mRNAsi와 종양 순도.** ABSOLUTE 순도가 있는 주 분석 대상자 513명. 색은 분자아형. Spearman 상관계수를 표시하였다.

![](results/figures/supp_km_subtype_PFI_OS.png){width=16cm}

**Supplementary Fig. S3. 아형별 Kaplan–Meier 곡선(기술적 제시).** 생존 분석 집단 중 분자아형이 알려진 대상자의 PFI와 OS. 아형 간 검정 결과는 해석하지 않으며 기술적으로만 제시한다.

![](results/figures/supp_survival_diagnostics.png){width=16cm}

**Supplementary Fig. S4. 생존 모형 진단(martingale·Schoenfeld 잔차).** (a, b) mRNAsi를 뺀 다변량 모형의 martingale 잔차와 mRNAsi(SD 단위)의 관계(LOWESS), 제목에 제한 3차 스플라인 비선형항 p. (c, d) 다변량 모형 mRNAsi 항의 scaled Schoenfeld 잔차(사건 순위 시간), 제목에 비례위험 검정 p.

![](results/figures/fig_heatmap_top_de.png){width=15cm}

**Supplementary Fig. S5. 상위 차등발현 유전자 heatmap.** 분자아형 보정 주 모형에서 사전 기준을 만족한 상향 4개와 하향 상위 25개 유전자의 발현 z 점수(n = 506). 종양은 mRNAsi 군, 아형, mRNAsi 순으로 정렬하였다.

![](results/figures/stage5_qc_violin.png){width=16cm}

**Supplementary Fig. S6. 단일세포 QC 지표 분포와 표본별 임계값.** GSE173682 자궁내막양암 5명의 필터 전 모든 바코드. 빨간 선은 표본별 임계값(log UMI·log 검출 유전자 수의 중앙값 − 3 MAD, 미토콘드리아 비율의 중앙값 + 3 MAD), 검은 선은 중앙값.

![](results/figures/stage5_umap_harmony_before_after.png){width=16cm}

**Supplementary Fig. S7. Harmony 보정 전후 UMAP.** QC를 통과한 32,535세포를 환자별로 색칠하였다. (a) 보정 전 주성분, (b) Harmony 보정 주성분.

![](results/figures/stage5_marker_dotplot.png){width=16cm}

**Supplementary Fig. S8. 세포 유형 marker dot plot.** 점 크기는 해당 유전자가 검출된 세포 비율, 색은 유전자별로 0–1로 척도화한 평균 log 발현. MUC16·WFDC2는 원 논문이 종양 군집 선별에 사용한 표지이다.

![](results/figures/stage5_up_signature_gene_detection.png){width=16cm}

**Supplementary Fig. S9. 상향 시그니처 유전자의 세포 유형별 검출 비율.** 단일세포 자료에 매핑된 49개 유전자(TCGA 1 SD당 log2FC 순). 상피는 분열 상피 군집(Leiden 20)과 나머지로 나누었다. 굵은 유전자 이름은 비증식 시그니처(24개)에 포함된 유전자.

![](results/figures/stage5_signature_scores_by_celltype.png){width=16cm}

**Supplementary Fig. S10. 단일세포 시그니처 점수 전체(혈관·면역 소시그니처 포함).** (a–g) 시그니처별 세포 유형 점수의 환자 평균(점, 세포 20개 이상)과 환자 평균의 중앙값(검은 막대); 혈관(f)·면역(g) 소시그니처 포함. (h) 상피 세포를 세포주기 단계로 나눈 상향 시그니처 점수. 세포 단위 검정은 하지 않았다.

### 보충 표

**Supplementary Table S1. 아형별 mRNAsi 기술통계와 쌍별 비교.** 분자아형이 알려진 506명. Kruskal–Wallis 뒤 Dunn 검정(Benjamini–Hochberg 보정). Dunn z는 앞 − 뒤, 중앙값 차이는 뒤 − 앞 기준이다.

| 분자아형 | n | 중앙값 (IQR) | 평균 (SD) | Shapiro–Wilk p |
|---|---|---|---|---|
| POLE | 49 | 0.434 (0.375–0.490) | 0.432 (0.077) | 0.921 |
| MSI | 148 | 0.392 (0.346–0.452) | 0.399 (0.079) | 0.811 |
| CN-low | 147 | 0.333 (0.286–0.384) | 0.334 (0.081) | 0.028 |
| CN-high | 162 | 0.432 (0.381–0.491) | 0.436 (0.080) | 0.627 |

| 비교 (뒤 − 앞) | Dunn z | p (BH) | 중앙값 차이 (95% 부트스트랩 CI) |
|---|---|---|---|
| POLE vs MSI | 2.38 | 0.021 | −0.042 (−0.081, −0.008) |
| POLE vs CN-low | 6.82 | 2.70e-11 | −0.101 (−0.133, −0.069) |
| POLE vs CN-high | −0.11 | 0.910 | −0.002 (−0.040, 0.033) |
| MSI vs CN-low | 6.30 | 6.09e-10 | −0.059 (−0.082, −0.038) |
| MSI vs CN-high | −3.61 | 4.58e-04 | 0.040 (0.011, 0.062) |
| CN-low vs CN-high | −10.04 | 6.02e-23 | 0.099 (0.075, 0.123) |

**Supplementary Table S2. Cox 모형 전체 계수.** 아래는 사전 지정 다변량 주 모형(n = 502 ; PFI 사건 113, OS 사건 82). OS 모형은 사건/모수 9.1로 탐색적이다. POLE의 HR은 사건이 적어(PFI 3건) 해석하지 않는다. 모든 모형의 전체 계수는 별도 파일(시트 S2).

| 항 | PFI HR (95% CI) | PFI p | OS HR (95% CI) | OS p |
|---|---|---|---|---|
| mRNAsi (1 SD) | 1.15 (0.92–1.43) | 0.215 | 0.96 (0.74–1.26) | 0.787 |
| 나이 (10세) | 0.81 (0.66–1.00) | 0.049 | 1.10 (0.87–1.40) | 0.426 |
| FIGO II (vs I) | 0.82 (0.38–1.74) | 0.599 | 1.40 (0.63–3.13) | 0.408 |
| FIGO III | 2.31 (1.48–3.60) | 2.33e-04 | 3.51 (2.01–6.12) | 9.36e-06 |
| FIGO IV | 4.89 (2.71–8.81) | 1.29e-07 | 6.36 (3.23–12.51) | 8.68e-08 |
| G3·고등급 (vs G1–2) | 1.27 (0.73–2.22) | 0.400 | 3.02 (1.48–6.17) | 0.002 |
| POLE (vs CN-low) | 0.17 (0.05–0.63) | 0.008 | 0.15 (0.03–0.72) | 0.019 |
| MSI | 1.06 (0.56–2.00) | 0.857 | 1.06 (0.48–2.32) | 0.884 |
| CN-high | 1.97 (0.98–3.94) | 0.057 | 1.22 (0.54–2.74) | 0.634 |

**Supplementary Table S3. 차등발현 전체 결과(주 모형, 민감도 모형, 순도 보정 모형).** (위) 모형별 유의 유전자 수. *상향·하향은 FDR < 0.05이면서 |log2FC| ≥ 1(연속형 모형은 1 SD당 ≥ 0.5). (아래) 주 모형의 유의 상향 유전자 전체(4개)와 log2FC가 가장 낮은 하향 유전자 20개. 네 모형의 전체 유전자별 결과(16,775행)는 별도 파일(시트 S3).

| 모형 | 검정 유전자 | FDR < 0.05 | 상향* | 하향* |
|---|---|---|---|---|
| 주 모형: 고/저 + 아형 (n = 506) | 16,775 | 9,042 | 4 | 639 |
| 민감도: 고/저, 아형 미보정 (n = 506) | 16,775 | 10,421 | 108 | 912 |
| 민감도: 연속형 mRNAsi(1 SD) + 아형 (n = 506) | 16,775 | 10,840 | 110 | 1,270 |
| 민감도: 주 모형 + ABSOLUTE 순도 (n = 501) | 16,775 | 8,777 | 9 | 548 |

| 유전자 | 방향 | log2FC | 평균 발현 | moderated t | FDR |
|---|---|---|---|---|---|
| *TNNT1* | 상향 | 1.48 | 5.82 | 5.19 | 2.00e-06 |
| *CBS* | 상향 | 1.04 | 8.15 | 5.31 | 1.11e-06 |
| *ACTL8* | 상향 | 1.02 | 2.88 | 4.85 | 9.08e-06 |
| *UCHL1* | 상향 | 1.01 | 7.63 | 4.09 | 1.91e-04 |
| *EDN3* | 하향 | −2.56 | 5.46 | −8.36 | 2.31e-14 |
| *C20orf85* | 하향 | −2.37 | 5.66 | −6.93 | 2.15e-10 |
| *SFRP4* | 하향 | −2.25 | 8.65 | −8.53 | 7.05e-15 |
| *CDHR4* | 하향 | −2.23 | 5.08 | −7.58 | 4.01e-12 |
| *MS4A8B* | 하향 | −2.14 | 5.42 | −6.55 | 1.99e-09 |
| *LTF* | 하향 | −2.11 | 9.08 | −5.69 | 1.84e-07 |
| *GREM2* | 하향 | −2.01 | 5.60 | −7.24 | 3.36e-11 |
| *NBLA00301* | 하향 | −1.94 | 4.41 | −11.09 | 3.50e-23 |
| *VWA3A* | 하향 | −1.91 | 5.39 | −7.58 | 3.82e-12 |
| *C13orf30* | 하향 | −1.90 | 4.38 | −6.20 | 1.30e-08 |
| *SNTN* | 하향 | −1.89 | 4.11 | −6.52 | 2.36e-09 |
| *DPP6* | 하향 | −1.88 | 4.50 | −8.35 | 2.51e-14 |
| *SCGB3A1* | 하향 | −1.88 | 5.69 | −6.11 | 2.10e-08 |
| *IHH* | 하향 | −1.87 | 6.91 | −5.94 | 5.10e-08 |
| *CCDC108* | 하향 | −1.86 | 5.51 | −8.45 | 1.22e-14 |
| *OGN* | 하향 | −1.82 | 3.34 | −7.54 | 5.14e-12 |
| *CCL21* | 하향 | −1.81 | 5.88 | −6.46 | 3.30e-09 |
| *DNAH9* | 하향 | −1.79 | 6.05 | −7.52 | 5.79e-12 |
| *WIF1* | 하향 | −1.78 | 5.17 | −5.60 | 2.82e-07 |
| *DNAI1* | 하향 | −1.78 | 5.51 | −6.37 | 5.35e-09 |

**Supplementary Table S4. Hallmark GSEA 전체 결과.** 주 모형 moderated t 순위, fgseaMultilevel, MSigDB Hallmark v7.5.1 50개 세트. NES 내림차순. 선행 유전자(leading edge)는 별도 파일(시트 S4).

| Hallmark 세트 | 크기 | NES | FDR | 증식 세트 |
|---|---|---|---|---|
| E2F_TARGETS | 200 | 4.51 | 7.27e-96 | 예 |
| MYC_TARGETS_V1 | 200 | 4.50 | 2.24e-95 | 예 |
| G2M_CHECKPOINT | 200 | 4.14 | 5.50e-70 | 예 |
| OXIDATIVE_PHOSPHORYLATION | 200 | 3.76 | 5.01e-51 |  |
| MYC_TARGETS_V2 | 58 | 3.72 | 1.25e-29 | 예 |
| MTORC1_SIGNALING | 200 | 3.47 | 5.75e-40 |  |
| DNA_REPAIR | 150 | 2.98 | 8.19e-21 |  |
| UNFOLDED_PROTEIN_RESPONSE | 112 | 2.77 | 8.52e-15 |  |
| MITOTIC_SPINDLE | 199 | 2.13 | 4.27e-10 | 예 |
| FATTY_ACID_METABOLISM | 148 | 2.06 | 1.63e-07 |  |
| SPERMATOGENESIS | 98 | 1.91 | 3.25e-05 |  |
| GLYCOLYSIS | 196 | 1.71 | 3.25e-05 |  |
| UV_RESPONSE_UP | 154 | 1.69 | 8.71e-05 |  |
| REACTIVE_OXYGEN_SPECIES_PATHWAY | 49 | 1.61 | 0.011 |  |
| ADIPOGENESIS | 193 | 1.48 | 0.002 |  |
| CHOLESTEROL_HOMEOSTASIS | 73 | 1.25 | 0.092 |  |
| PEROXISOME | 99 | 1.13 | 0.255 |  |
| PI3K_AKT_MTOR_SIGNALING | 102 | 1.05 | 0.411 |  |
| PROTEIN_SECRETION | 96 | 0.82 | 0.899 |  |
| INTERFERON_ALPHA_RESPONSE | 97 | −0.63 | 0.991 |  |
| PANCREAS_BETA_CELLS | 24 | −0.67 | 0.930 |  |
| INTERFERON_GAMMA_RESPONSE | 200 | −0.89 | 0.774 |  |
| HEME_METABOLISM | 185 | −0.90 | 0.759 |  |
| ANDROGEN_RESPONSE | 99 | −1.00 | 0.530 |  |
| XENOBIOTIC_METABOLISM | 179 | −1.01 | 0.528 |  |
| P53_PATHWAY | 199 | −1.01 | 0.524 |  |
| ALLOGRAFT_REJECTION | 188 | −1.13 | 0.274 |  |
| ESTROGEN_RESPONSE_LATE | 197 | −1.21 | 0.143 |  |
| BILE_ACID_METABOLISM | 101 | −1.27 | 0.136 |  |
| APICAL_SURFACE | 43 | −1.43 | 0.071 |  |
| APOPTOSIS | 159 | −1.46 | 0.009 |  |
| HYPOXIA | 194 | −1.46 | 0.010 |  |
| KRAS_SIGNALING_DN | 148 | −1.50 | 0.010 |  |
| IL6_JAK_STAT3_SIGNALING | 84 | −1.57 | 0.009 |  |
| COMPLEMENT | 191 | −1.57 | 0.001 |  |
| NOTCH_SIGNALING | 32 | −1.61 | 0.020 |  |
| IL2_STAT5_SIGNALING | 195 | −1.69 | 1.13e-04 |  |
| ESTROGEN_RESPONSE_EARLY | 196 | −1.75 | 3.25e-05 |  |
| WNT_BETA_CATENIN_SIGNALING | 42 | −1.82 | 9.67e-04 |  |
| HEDGEHOG_SIGNALING | 34 | −1.83 | 9.67e-04 |  |
| INFLAMMATORY_RESPONSE | 196 | −1.85 | 1.96e-06 |  |
| TGF_BETA_SIGNALING | 54 | −1.91 | 1.12e-04 |  |
| TNFA_SIGNALING_VIA_NFKB | 197 | −2.08 | 1.66e-10 |  |
| APICAL_JUNCTION | 191 | −2.12 | 8.59e-11 |  |
| KRAS_SIGNALING_UP | 190 | −2.18 | 9.19e-12 |  |
| COAGULATION | 119 | −2.22 | 3.78e-10 |  |
| ANGIOGENESIS | 34 | −2.25 | 5.31e-07 |  |
| MYOGENESIS | 180 | −2.33 | 2.71e-15 |  |
| UV_RESPONSE_DN | 144 | −2.36 | 4.86e-14 |  |
| EPITHELIAL_MESENCHYMAL_TRANSITION | 198 | −2.85 | 6.24e-34 |  |

**Supplementary Table S5. 상향·하향 시그니처 유전자 목록과 매핑.** (위) 상향 시그니처 50개: 연속형 mRNAsi + 아형 모형에서 FDR < 0.05이고 1 SD당 log2FC ≥ 0.5인 110개 중 log2FC 상위 50개. '제외'는 Hallmark E2F_TARGETS·G2M_CHECKPOINT 또는 Tirosh 세포주기 유전자. (아래) 주 모형 하향 유전자 639개의 GO 소시그니처(배타 분류, 표 순서가 우선순위). 전체 목록과 매핑 정보는 별도 파일(시트 S5).

| 순위 | 유전자 | log2FC/SD | 증식 제외 | scRNA 매핑 |
|---|---|---|---|---|
| 1 | *ACTL8* | 0.77 | 비증식판 |  |
| 2 | *MCM10* | 0.69 | 비증식판 |  |
| 3 | *PBK* | 0.68 | 제외 |  |
| 4 | *EPR1* | 0.68 | 비증식판 | 실패 |
| 5 | *DHRS2* | 0.67 | 비증식판 |  |
| 6 | *CDCA5* | 0.67 | 비증식판 |  |
| 7 | *OIP5* | 0.66 | 비증식판 |  |
| 8 | *TNNT1* | 0.65 | 비증식판 |  |
| 9 | *TERT* | 0.65 | 비증식판 |  |
| 10 | *FAM83D* | 0.65 | 비증식판 |  |
| 11 | *MYBL2* | 0.65 | 제외 |  |
| 12 | *ESCO2* | 0.65 | 비증식판 |  |
| 13 | *DLGAP5* | 0.64 | 제외 |  |
| 14 | *EXO1* | 0.64 | 제외 |  |
| 15 | *CDCA2* | 0.64 | 제외 |  |
| 16 | *KIF2C* | 0.63 | 제외 |  |
| 17 | *RRM2* | 0.63 | 제외 |  |
| 18 | *ORC1L* (현 ORC1) | 0.62 | 비증식판 |  |
| 19 | *GLDC* | 0.62 | 비증식판 |  |
| 20 | *DEPDC1* | 0.62 | 제외 |  |
| 21 | *CLSPN* | 0.61 | 제외 |  |
| 22 | *CDKN3* | 0.61 | 제외 |  |
| 23 | *MELK* | 0.61 | 제외 |  |
| 24 | *CDC45* | 0.61 | 제외 |  |
| 25 | *MAD2L1* | 0.60 | 제외 |  |
| 26 | *DEPDC1B* | 0.60 | 비증식판 |  |
| 27 | *BIRC5* | 0.60 | 제외 |  |
| 28 | *RAD51* | 0.60 | 제외 |  |
| 29 | *DUSP9* | 0.59 | 비증식판 |  |
| 30 | *KLRG2* | 0.59 | 비증식판 |  |
| 31 | *C1orf135* (현 AUNIP) | 0.59 | 비증식판 |  |
| 32 | *CCNB2* | 0.59 | 제외 |  |
| 33 | *GSG2* (현 HASPIN) | 0.59 | 비증식판 |  |
| 34 | *GINS2* | 0.59 | 제외 |  |
| 35 | *MT1A* | 0.58 | 비증식판 |  |
| 36 | *FAM64A* (현 PIMREG) | 0.58 | 제외 |  |
| 37 | *SPC24* | 0.58 | 제외 |  |
| 38 | *NMU* | 0.58 | 비증식판 |  |
| 39 | *CENPA* | 0.58 | 제외 |  |
| 40 | *NEIL3* | 0.58 | 비증식판 |  |
| 41 | *SGOL1* (현 SGO1) | 0.58 | 비증식판 |  |
| 42 | *NUF2* | 0.58 | 제외 |  |
| 43 | *E2F2* | 0.57 | 제외 |  |
| 44 | *CBS* | 0.57 | 비증식판 |  |
| 45 | *CKMT1A* | 0.57 | 비증식판 |  |
| 46 | *TPX2* | 0.56 | 제외 |  |
| 47 | *CDC20* | 0.56 | 제외 |  |
| 48 | *MND1* | 0.56 | 비증식판 |  |
| 49 | *RDM1* | 0.56 | 비증식판 |  |
| 50 | *PLK1* | 0.56 | 제외 |  |

| 하향 소시그니처 | 유전자 수 | log2FC가 가장 낮은 8개 | scRNA 매핑 실패 |
|---|---|---|---|
| 섬모 (GO:0005929) | 64 | *SNTN*, *CCDC108*, *DNAH9*, *DNAI1*, *EFCAB1*, *FAM183A*, *DNAI2*, *C9orf171* | 0 |
| 기질·Wnt (GO:0062023, GO:0198738, GO:0030111) | 94 | *SFRP4*, *OGN*, *WIF1*, *ADAMTS8*, *MFAP4*, *SERPINA3*, *SERPINA5*, *TNXB* | 0 |
| 혈관 (GO:0001944) | 40 | *IHH*, *HAND2*, *APOD*, *C4orf31*, *CREB3L1*, *MYOCD*, *ALDH1A2*, *FAM19A5* | 0 |
| 면역 (GO:0006955) | 28 | *LTF*, *CCL21*, *CCL14*, *ENPP3*, *C7*, *DMBT1*, *C6*, *C4BPA* | 0 |
| 미분류 | 413 | *EDN3*, *C20orf85*, *CDHR4*, *MS4A8B*, *GREM2*, *NBLA00301*, *VWA3A*, *C13orf30* | 11 |

**Supplementary Table S6. 단일세포 QC 단계별 제거 수.** (위) 제거는 저UMI → 저유전자 → 고 미토콘드리아 비율 순서로 먼저 걸린 기준에 배정하였다. (아래) 3 MAD 임계값과 Scrublet 임계값. 자동 임계값이 3개 표본에서 실패하여 모든 표본에 Scrublet 점수 > 0.25를 적용하였다(본문 방법).

| 표본 | 환자 | 입력 | 저UMI | 저유전자 | 고 mt% | doublet | 최종 |
|---|---|---|---|---|---|---|---|
| GSM5276933 | P1 | 5697 | 0 | 74 | 259 | 58 | 5306 |
| GSM5276934 | P2 | 7963 | 0 | 122 | 602 | 169 | 7070 |
| GSM5276935 | P3 | 6054 | 91 | 220 | 431 | 54 | 5258 |
| GSM5276936 | P4 | 8110 | 0 | 61 | 480 | 121 | 7448 |
| GSM5276937 | P5 | 8403 | 0 | 130 | 680 | 140 | 7453 |
| 합계 |  | 36227 | 91 | 607 | 2452 | 542 | 32535 |

| 표본 | UMI 하한 | 검출 유전자 하한 | 미토콘드리아 % 상한 | Scrublet 자동 임계값 | 적용 임계값 |
|---|---|---|---|---|---|
| GSM5276933 | 217 | 200 | 21.9 | 0.551 | 0.25 |
| GSM5276934 | 431 | 321 | 21.5 | 0.255 | 0.25 |
| GSM5276935 | 794 | 523 | 20.3 | 0.547 | 0.25 |
| GSM5276936 | 253 | 213 | 12.4 | 0.263 | 0.25 |
| GSM5276937 | 483 | 335 | 17.2 | 0.598 | 0.25 |

**Supplementary Table S7. 군집 주석 근거와 세포 유형 구성.** (위) Harmony 보정 후 Leiden(해상도 1.0) 21개 군집의 주석. CNV 추론을 하지 않아 상피를 악성으로 판정하지 않았다. (아래) 환자별 세포 유형 세포 수(환자 내 %). 군집별 marker 평균 발현·검출 비율은 별도 파일(시트 S7).

| 군집 | 세포 수 | 세포 유형 | 세부 설명 | 근거 marker |
|---|---|---|---|---|
| 0 | 2,073 | T/NK | cytotoxic T/NK | CD3D, CCL5, NKG7 |
| 1 | 532 | T/NK | activated T (BATF, TIGIT) | CD3D, BATF, TIGIT |
| 2 | 3,420 | Epithelial | epithelial | EPCAM, KRT8/18/19, WFDC2 |
| 3 | 1,700 | Epithelial | epithelial (mostly P3) | EPCAM, PAX8, WFDC2, MSX1 |
| 4 | 271 | B/plasma | B/plasma | CD79A, MZB1, IGKC |
| 5 | 1,728 | Smooth muscle/pericyte | pericyte/vascular SMC | RGS5, ACTA2, MYH11 |
| 6 | 2,111 | Smooth muscle/pericyte | smooth muscle (DES high) | DES, ACTA2, MYH11, CNN1 |
| 7 | 2,447 | Fibroblast/stromal | fibroblast (DCN/LUM high) | DCN, LUM, COL1A1, SFRP4 |
| 8 | 1,508 | Fibroblast/stromal | stromal, perivascular-like | COL4A1, LUM, RGS5 |
| 9 | 1,496 | Endothelial | endothelial (venous-like) | PECAM1, VWF, EMCN |
| 10 | 1,973 | Endothelial | endothelial | PECAM1, CLDN5, CD93 |
| 11 | 1,218 | Fibroblast/stromal | fibroblast (DCN/LUM high) | DCN, LUM, SFRP4 |
| 12 | 4,098 | Fibroblast/stromal | stromal (MME/PDGFRA low-mid) | DCN, LUM, PDGFRA, MME |
| 13 | 1,520 | Fibroblast/stromal | stromal (PAPPA, INHBA) | DCN, PDGFRA, MME |
| 14 | 2,212 | T/NK | T (IL7R+) | CD3D, IL7R |
| 15 | 1,734 | Myeloid | macrophage/monocyte | CD68, LYZ, HLA-DRA, TYROBP |
| 16 | 1,485 | Ciliated epithelial | ciliated epithelial | FOXJ1, CAPS, PIFO, RSPH1 + EPCAM |
| 17 | 143 | Fibroblast/stromal | stromal, P1 only, low marker | DCN; ribosomal genes high |
| 18 | 228 | Endothelial | endothelial (CCL21+, lymphatic-like) | PECAM1, CCL21 |
| 19 | 291 | Mast | mast | TPSAB1, CPA3 |
| 20 | 347 | Epithelial | epithelial, cycling | EPCAM, KRT8, MKI67, TOP2A |

| 세포 유형 | P1 | P2 | P3 | P4 | P5 | 합계 |
|---|---|---|---|---|---|---|
| Epithelial | 405 (7.6%) | 688 (9.7%) | 2512 (47.8%) | 1443 (19.4%) | 419 (5.6%) | 5467 |
| Ciliated epithelial | 21 (0.4%) | 157 (2.2%) | 1001 (19.0%) | 136 (1.8%) | 170 (2.3%) | 1485 |
| Fibroblast/stromal | 1111 (20.9%) | 3426 (48.5%) | 572 (10.9%) | 2549 (34.2%) | 3276 (44.0%) | 10934 |
| Smooth muscle/pericyte | 1534 (28.9%) | 430 (6.1%) | 371 (7.1%) | 317 (4.3%) | 1187 (15.9%) | 3839 |
| Endothelial | 1558 (29.4%) | 1055 (14.9%) | 83 (1.6%) | 246 (3.3%) | 755 (10.1%) | 3697 |
| T/NK | 553 (10.4%) | 1123 (15.9%) | 335 (6.4%) | 1717 (23.1%) | 1089 (14.6%) | 4817 |
| Myeloid | 37 (0.7%) | 81 (1.1%) | 356 (6.8%) | 870 (11.7%) | 390 (5.2%) | 1734 |
| B/plasma | 64 (1.2%) | 3 (0.0%) | 23 (0.4%) | 118 (1.6%) | 63 (0.8%) | 271 |
| Mast | 23 (0.4%) | 107 (1.5%) | 5 (0.1%) | 52 (0.7%) | 104 (1.4%) | 291 |

**Supplementary Table S8. 환자 × 세포 유형 시그니처 점수.** 값은 환자 평균의 중앙값 (최솟값, 최댓값). 세포 20개 이상인 환자 × 세포 유형 조합의 환자 평균을 요약하였다. (위) 상향 시그니처, (아래) 하향 소시그니처. 환자 × 세포 유형 평균·중앙값 전체와 세포주기 단계 비율은 별도 파일(시트 S8).

| 세포 유형 | 상향 49 | 비증식 24 | 비증식 24, G1 | 환자 수 |
|---|---|---|---|---|
| Epithelial | −0.003 (−0.009, 0.017) | −0.006 (−0.011, 0.000) | −0.009 (−0.010, 0.000) | 5 |
| Ciliated epithelial | −0.018 (−0.023, −0.002) | −0.014 (−0.020, −0.009) | −0.011 (−0.015, −0.009) | 5 |
| Fibroblast/stromal | −0.010 (−0.014, −0.004) | −0.009 (−0.012, 0.001) | −0.007 (−0.010, 0.002) | 5 |
| Smooth muscle/pericyte | −0.005 (−0.009, 0.001) | −0.003 (−0.006, 0.014) | −0.003 (−0.005, 0.017) | 5 |
| Endothelial | −0.012 (−0.014, −0.006) | −0.011 (−0.011, 0.002) | −0.009 (−0.011, 0.005) | 5 |
| T/NK | −0.006 (−0.007, −0.006) | −0.007 (−0.009, −0.007) | −0.006 (−0.007, −0.003) | 5 |
| Myeloid | −0.006 (−0.014, 0.002) | −0.007 (−0.010, −0.002) | −0.007 (−0.010, −0.004) | 5 |
| B/plasma | −0.008 (−0.011, −0.007) | −0.006 (−0.009, −0.005) | −0.006 (−0.011, −0.003) | 4 |
| Mast | −0.011 (−0.013, −0.006) | −0.009 (−0.011, −0.005) | −0.009 (−0.011, −0.005) | 4 |

| 세포 유형 | 섬모 | 기질·Wnt | 혈관 | 면역 | 환자 수 |
|---|---|---|---|---|---|
| Epithelial | −0.052 (−0.082, −0.047) | −0.079 (−0.123, −0.049) | −0.135 (−0.170, −0.108) | 0.087 (0.001, 0.162) | 5 |
| Ciliated epithelial | 0.399 (0.319, 0.526) | −0.120 (−0.135, −0.107) | −0.165 (−0.188, −0.145) | 0.037 (0.016, 0.083) | 5 |
| Fibroblast/stromal | −0.032 (−0.039, −0.022) | 0.129 (0.029, 0.221) | 0.004 (−0.026, 0.047) | 0.075 (0.001, 0.099) | 5 |
| Smooth muscle/pericyte | −0.036 (−0.061, −0.022) | 0.072 (0.032, 0.155) | −0.015 (−0.087, 0.009) | 0.025 (−0.030, 0.070) | 5 |
| Endothelial | −0.061 (−0.068, −0.056) | −0.043 (−0.073, −0.021) | −0.033 (−0.053, 0.043) | −0.059 (−0.073, −0.012) | 5 |
| T/NK | −0.044 (−0.046, −0.036) | −0.084 (−0.091, −0.075) | −0.111 (−0.112, −0.097) | 0.007 (−0.007, 0.040) | 5 |
| Myeloid | −0.054 (−0.057, −0.046) | −0.098 (−0.107, −0.090) | −0.128 (−0.143, −0.114) | −0.033 (−0.069, −0.004) | 5 |
| B/plasma | −0.034 (−0.034, −0.031) | −0.075 (−0.079, −0.071) | −0.092 (−0.099, −0.087) | −0.061 (−0.065, −0.018) | 4 |
| Mast | −0.050 (−0.053, −0.035) | −0.030 (−0.041, −0.017) | −0.103 (−0.113, −0.071) | −0.059 (−0.071, −0.040) | 4 |
