# 4단계 결과: 차등발현(limma-trend)·GSEA — 2026-12-02

- **탐색적 분석. 연관성만 보고, 인과 해석 안 함.** 사후 탐색은 [사후]로 표기
- 코드: `src/R/11_stage4_limma_gsea.R` (사전 지정) → `src/R/11b_signature_alternatives.R` ([사후]) → `src/python/12_stage4_figures.py`, 검증 `tests/test_stage4.py` (4/4 통과)

## 1. 사전 기준 (분석 전 고정)
- 표본: 주 분석 526명 중 아형 있는 **506명** (High 253 / Low 253, 아형 결측 20명 제외). 세 모형 모두 같은 표본
- 입력: PanCan EB++ RSEM (정규화값) → Hugo 결측 13행 제거 → 중복 기호 14행은 "기호|Entrez"로 구분 → NaN 있는 3,017행 제거 → 음수 168,626개 값 0으로 → 기호·Entrez 완전 중복 4행 중 평균 발현 낮은 쪽 제거 → log2(x+1)
- 저발현 필터: log2(x+1) ≥ 1인 표본 ≥ 253개(작은 군 크기) → 17,497개 중 **16,775개 검정**
- limma: `lmFit` → `eBayes(trend = TRUE, robust = TRUE)`
- 유의: BH-FDR < 0.05 & |log2FC| ≥ 1 (군 모형), |log2FC per SD| ≥ 0.5 (연속형 모형)
- GSEA: fgseaMultilevel, 순위 = 주 모형 moderated t, Hallmark 50 (MSigDB v7.5.1, Entrez 매칭 16,760 유전자), 크기 15–500
- 시그니처: 주 모형 유의 상향 유전자를 log2FC 내림차순으로 상위 N = 50 (analysis_plan 5.7 사전 지정). 비증식판은 Hallmark E2F_TARGETS ∪ G2M_CHECKPOINT 제외

## 2. 차등발현 결과 (`results/tables/stage4_de_counts.csv`, `stage4_de_overlap.csv`)
| 모형 | 설계 | FDR < 0.05 | 유의 상향 | 유의 하향 |
|---|---|---|---|---|
| **주** | ~ 고/저 + 아형 | 9,042 | **4** | **639** |
| 민감도 1 | ~ 고/저 (아형 미보정) | 10,421 | 108 | 912 |
| 민감도 2 | ~ mRNAsi(1 SD) + 아형 | 10,840 | 110 | 1,270 |
- 주 vs 미보정: 상향 4개 모두 공유(미보정 108개 중), 하향 567개 공유(주 639, 미보정 912). 주에만 유의 72개, 미보정에만 유의 449개, 방향 반대 0개. 전체 log2FC 상관 0.94
- 주 vs 연속형: 상향 3개 공유, 하향 619개 공유, 방향 반대 0개
- 해석
  - 아형을 보정하면 상향 유전자가 108개에서 4개로 크게 줄어듦 → 미보정 상향 신호의 대부분은 아형 구성(고 stemness군에 CN-high 많음)과 겹침
  - 아형 보정 후에도 남는 신호는 주로 **하향**(639개): 고 stemness 종양에서 낮게 발현되는 유전자
  - 검정 유전자의 54%가 FDR < 0.05 → n이 커서 작은 차이도 유의. 효과 크기 기준(|log2FC| ≥ 1)이 결과 수를 결정함
- 아형 보정 후 남는 유전자
  - 상향 4개: *TNNT1* (log2FC 1.48), *CBS* (1.04), *ACTL8* (1.02), *UCHL1* (1.01)
  - 하향 상위(log2FC): *EDN3*, *C20orf85*, *SFRP4*, *CDHR4*, *MS4A8B*, *LTF*, *GREM2*, *SNTN*, *DNAH9*, *DNAI1*, *WIF1*, *OGN*, *CCL21* 등
  - [가설 수준 관찰] 하향 상위에는 섬모 관련 유전자(*CDHR4*, *DNAH9*, *DNAI1*, *SNTN*, *C20orf85*)와 기질·Wnt 조절 유전자(*SFRP4*, *WIF1*, *OGN*, *GREM2*)가 섞여 있음. 세포 유형 해석은 단일세포 단계에서 확인 필요 (bulk에서는 세포 구성과 세포 상태를 구분할 수 없음)
- 그림: `results/figures/fig_volcano_de_main.png/.pdf`, `fig_heatmap_top_de.png/.pdf`
- 전체 결과 표: `results/tables/stage4_de_main_group_plus_subtype.csv`, `stage4_de_sens_group_unadjusted.csv`, `stage4_de_sens_continuous_plus_subtype.csv`

## 3. GSEA (Hallmark 50, `results/tables/stage4_gsea_hallmark.csv`)
- FDR < 0.05: **35개** (고 stemness에서 높음 15, 낮음 20)
- 상위 양성: E2F_TARGETS (NES 4.51), MYC_TARGETS_V1 (4.50), G2M_CHECKPOINT (4.14), OXIDATIVE_PHOSPHORYLATION (3.76), MYC_TARGETS_V2 (3.72), MTORC1_SIGNALING (3.47), DNA_REPAIR (2.98), UNFOLDED_PROTEIN_RESPONSE (2.77), MITOTIC_SPINDLE (2.13)
- 상위 음성: EPITHELIAL_MESENCHYMAL_TRANSITION (−2.85), UV_RESPONSE_DN (−2.36), MYOGENESIS (−2.33), ANGIOGENESIS (−2.25), COAGULATION (−2.22), KRAS_SIGNALING_UP (−2.18), APICAL_JUNCTION (−2.12), TNFA_SIGNALING_VIA_NFKB (−2.08), TGF_BETA (−1.91), INFLAMMATORY_RESPONSE (−1.85), ESTROGEN_RESPONSE_EARLY (−1.75)
- **증식 관련 세트(E2F, G2M, MITOTIC_SPINDLE, MYC V1/V2) 농축은 새로운 발견이 아님**: mRNAsi와 증식 점수의 상관(ρ 0.68, 3단계)으로 예상되는 결과
- 아형 보정 후에도 남는 비증식 신호
  - 양성: 산화적 인산화, mTORC1, DNA 수선, UPR, 지방산 대사, 해당 → 대사·생합성 활성 신호
  - 음성: EMT, 혈관신생, 응고, 염증·TNFα·IL6·IL2, TGFβ 등 미세환경 관련 세트
  - 주의: 고 stemness군은 순도가 더 높음(2단계, ρ 0.25). 이 단계 주 모형은 순도 미보정이라 **음성 세트의 상당 부분이 기질·면역 세포 함량 차이를 반영할 가능성**이 큼 (한계 L4)
  - ESTROGEN_RESPONSE_EARLY 음성: 저 stemness군에 저등급 자궁내막양 종양이 많은 것과 맞는 방향 (등급은 이 모형에서 미보정)
- 그림: `results/figures/fig_gsea_hallmark.png/.pdf`

## 4. scRNA용 시그니처
### 4.1 사전 기준 결과 (`stage4_signature_high_stemness_top50.csv`, `stage4_signature_high_stemness_nonprolif.csv`)
- 기준 충족 상향 유전자가 **4개뿐** → 시그니처 4개: *TNNT1*, *CBS*, *ACTL8*, *UCHL1*. E2F/G2M 유전자 0개라 비증식판도 같은 4개
- **문제**: 4개 유전자로는 scRNA module score가 불안정함 (드롭아웃 영향이 큼)
### 4.2 [사후] 대안 후보 — 연구자 선택 전까지 확정 아님 (`stage4_signature_candidate_*`)
| 안 | 기준 | 후보 수 | 50개 중 E2F/G2M | 비증식판 크기 | log2FC 범위 |
|---|---|---|---|---|---|
| 사전 | FDR < 0.05 & log2FC ≥ 1, log2FC 순 | 4 | 0 | 4 | 1.01–1.48 |
| B | FDR < 0.05 & log2FC > 0, moderated t 순 상위 50 | 2,714 | 29 | 21 | 0.43–0.99 |
| C | FDR < 0.05 & log2FC ≥ 0.5, log2FC 순 상위 50 | 315 | 19 | 31 | 0.84–1.48 |
- B는 효과 크기가 작고 세포주기 유전자 위주. C는 사전 4개를 포함하면서 효과 크기 기준을 낮춘 것
- 두 대안의 "비증식판"에도 Hallmark 두 세트에 없는 세포주기 유전자(*MCM10*, *CDCA5*, *RAD51*, *OIP5*, *NCAPG* 등)가 남음 → Hallmark 기반 제외로는 증식 신호를 다 걷어내지 못함 (한계 L16)
- PanCan 발현은 옛 유전자 기호(예: *ORC1L*, *C15orf23*, *PPIL5*)를 포함 → scRNA 데이터(최신 기호)와 맞출 때 Entrez·별칭 매핑 필요

## 5. 사전 계획과의 차이
- analysis_plan 5.5의 "순도 보정 DE(~ purity + group)"는 이번 승인 조건(주 = 군 + 아형)으로 대체됨 → 순도 보정 DE는 수행하지 않음. 필요하면 추가 민감도로 제안
- 시그니처 N=50은 사전 기준으로 채워지지 않음 → 4.2의 대안 중 선택 요청

## 6. 생성 파일
- 표: `stage4_de_main_group_plus_subtype.csv`, `stage4_de_sens_group_unadjusted.csv`, `stage4_de_sens_continuous_plus_subtype.csv`, `stage4_de_counts.csv`, `stage4_de_overlap.csv`, `stage4_gsea_hallmark.csv`, `stage4_signature_high_stemness_top50.csv`, `stage4_signature_high_stemness_nonprolif.csv`, `stage4_signature_candidate_{B_tRank,C_lfc05}_{top50,nonprolif}.csv`, `stage4_signature_alternatives_summary.json`, `stage4_summary.json`
- 그림: `fig_volcano_de_main.png/.pdf`, `fig_heatmap_top_de.png/.pdf`, `fig_gsea_hallmark.png/.pdf`
- 환경: `env/R_sessionInfo_stage4.txt`
