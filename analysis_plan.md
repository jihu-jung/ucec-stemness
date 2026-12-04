# analysis_plan.md — ucec-stemness 사전 분석 계획

- 상태: **승인됨 (2026-12-02 20:11, 조건부)** — 승인 조건은 0절. 0절과 본문이 다르면 0절이 우선
- 작성일: 2026-12-02 / 마감: 2026-12-11
- 데이터 후보 검토 근거: `docs/data_candidates_review.md`
- **모든 분석은 탐색적 분석.** 인과관계 주장 안 함. p-value는 가설 생성용으로 해석

## 0. 승인 조건 (연구자, 2026-12-02 20:11)

1. 차등발현 = **B안**: PanCan 정규화값 log2(x+1) → limma-trend. 저발현 필터 기준 명시(5.5), BH-FDR. DESeq2(raw count)를 쓰지 않은 이유와 한계를 Methods·Limitations에 기록
2. 단일세포 = GSE173682 조건부: 자궁내막암 샘플만, 환자·샘플 수 먼저 보고, 환자 3명 미만이면 GSE278879 대체안 제시 후 대기, scATAC 사용 안 함, 기술적 보조 분석으로만 해석
   - 확인 결과: 환자 5명·샘플 5개 → 조건 충족, GSE173682로 진행 (data/raw/scrna/GSE173682/SOURCE.md)
3. 1차 endpoint = PFI. cBioPortal `PFS_*`와 CDR PFI 정의 일치 여부 확인·기록. OS는 2차 endpoint 겸 민감도 분석
4. 언어: bulk DE·GSEA = R, 나머지 = Python. 패키지 설치 전 목록·버전 제시 후 승인

## 0-2. 추가 승인 (연구자, 2026-12-02 20:42) — 본문보다 우선
5. 다변량 Cox 공변량 A안: 나이 + FIGO 병기(CDR `clinical_stage` 대분류 I/II/III/IV) + 등급 2범주(G1–2 / G3·High) + 분자아형. OS 다변량 탐색적, POLE HR 해석 안 함, 조직형은 민감도만
6. 생존 집단에서 PFI 0일 환자 제외. 신보조요법 환자는 주 분석 제외 + 포함 민감도
7. 확정 n: 주 526 / 생존 524 / 다변량 502 / purity 513 (docs/cohort_definition.md). stemness 고/저 = 주 분석 중앙값 0.393967
8. 실행 = 클라우드 작업공간, 단계별 동기화. 버전 기록 env/
9. 대안 적용: doublet = scanpy 내장 scrublet, Hallmark = MSigDB v7.5.1(msigdbr 7.5.1 내장), 세포 주석 = marker + 원 논문 주석(CellTypist 미사용)

## 1. 연구 질문

- RQ1. TCGA-UCEC에서 stemness 지수(mRNAsi)는 분자아형(POLE, MSI, CN-low, CN-high)에 따라 다른가?
- RQ2. mRNAsi는 나이·병기·등급·분자아형을 보정한 뒤에도 생존과 연관되는가?
- RQ3. 고-stemness 종양에서 상향된 유전자는 단일세포 수준에서 어떤 세포군에 발현되는가?

## 2. 데이터 (승인 시 확정)

| 용도 | 출처 | 비고 |
|---|---|---|
| 임상·분자아형 | cBioPortal `ucec_tcga_pan_can_atlas_2018` | ODbL-1.0 |
| 생존 | TCGA-CDR `TCGA-CDR-SupplementalTableS1.xlsx` | cBioPortal 생존값과 대조 |
| 발현 (점수·시각화) | cBioPortal RSEM batch-normalized (PanCan EB++) | 정규화값 → DESeq2 금지 |
| 발현 (차등발현) | 7절 선택지 참조 | |
| stemness | Xena `StemnessScores_RNAexp_20170127.2.tsv.gz`의 `RNAss`(= mRNAsi, RNA 기반) | UCEC 527샘플 매칭 |
| 순도 | ABSOLUTE `TCGA_mastercalls.abs_tables_JSedit.fixed.txt` (연구자 결정으로 원 계획 파일 대체), `array` 열로 매칭 | UCEC 517샘플, 결측 많으면 ESTIMATE 보조 |
| 단일세포 | GSE173682 자궁내막 종양 5명 (제안) | |

- 저장: `data/raw/<source>/` + 각 폴더 `SOURCE.md` (URL, 다운로드 일시, 파일 크기, md5, 라이선스·이용 조건)

## 3. 분석 대상 집단 (사전 정의)

- 포함: 원발 종양 샘플(바코드 샘플유형 `01`), mRNAsi·분자아형 있음
- 생존분석 추가 조건: 해당 endpoint 시간 > 0, 상태 비결측
- 제외: 신보조요법 이력 Yes, 같은 환자 중복 샘플(있으면 규칙: `01A` 우선, 그다음 분석물 번호 작은 것)
- 단계별 제외 수를 흐름도로 기록 (`results/tables/cohort_flow.csv`)

## 4. 변수 정의

| 역할 | 변수 | 코딩 |
|---|---|---|
| 노출 | mRNAsi | 연속형: **1 SD 증가당** HR (분석 집단 내 표준화). 범주형: **분석 집단 중앙값** 기준 고/저 (사전 고정, 최적 cutoff 탐색 안 함) |
| 결과 (1차) | PFI | CDR `PFI`, `PFI.time` (일 → 월 = 일 / (365/12), cBioPortal과 같은 환산) |
| 결과 (2차) | OS, DSS | 탐색적 |
| 공변량 | 나이 | 연속형 (선형성 확인) |
| 공변량 | 병기 | I / II / III–IV (빈도 보고 후 확정) |
| 공변량 | 등급 | 원자료 범주 확인 후 확정 (serous의 "High grade" 표기 처리 문서화) |
| 공변량 | 분자아형 | 4범주, 기준 = CN-low (가장 큰 군이면. 확인 후 확정) |
| 민감도 | 순도, 조직형 | 6절, 8절 |

## 5. 분석 단계

### 5.1 데이터 확보 (분석 순서 1)
- Xena stemness 파일부터 확인 → 없으면 Table S1 → 둘 다 없으면 **중단하고 재계산 승인 요청**

### 5.2 ID 검증·기술통계 (분석 순서 2)
- 바코드 앞 12자리 = 환자 ID, 15자리까지 = 샘플 ID로 표준화. 출처 간 매칭률 표 작성
- 원발 종양 여부, 환자당 샘플 1개 여부 검증 (`tests/`에 assert)
- 변수별 결측률, 아형별 기술통계표 (Table 1), endpoint별 사건 수·추적기간 중앙값(reverse KM)

### 5.3 아형별 mRNAsi 비교 (RQ1, 분석 순서 3)
- 사전 규칙: 아형별 분포를 히스토그램·Q-Q plot·Shapiro–Wilk와 Levene으로 확인
  - 정규성·등분산 가정 무리 없으면: one-way ANOVA (등분산 아니면 Welch) → Games–Howell
  - 아니면: **Kruskal–Wallis → Dunn 사후검정, Benjamini–Hochberg 보정**
- 효과크기: 아형 쌍별 중앙값 차이 + 95% bootstrap CI (seed 고정), 전체 ε²
- 민감도: 순도 보정 선형모형 `mRNAsi ~ subtype + purity` (6절)

### 5.4 생존분석 (RQ2, 분석 순서 4)
- KM 곡선: 중앙값 기준 고/저군, log-rank, 위험표(number at risk) 포함
- Cox 모형 (mRNAsi 연속형)
  - M1 단변량: PFI ~ mRNAsi
  - M2 다변량: PFI ~ mRNAsi + 나이 + 병기 + 등급 + 분자아형
  - HR, 95% CI, p 보고
- 점검
  - 비례위험: Schoenfeld 잔차 검정·그림. 위반 시 층화(위반 변수) 또는 시간 상호작용 검토
  - EPV: M2 자유도 ≈ 1 + 1 + 2 + (등급 범주-1) + 3 ≈ 8–9 → 사건 수 / 자유도 < 10이면 **결과를 확정적으로 보고하지 않음**, 범주 축약 또는 공변량 수 축소안 제시
  - 선형성: mRNAsi restricted cubic spline (3 knots) 민감도 분석
  - 아형·등급·조직형 공선성: VIF 또는 교차표로 확인
- 2차: OS, DSS로 M1·M2 반복 (탐색적)

### 5.5 차등발현 (분석 순서 5) — 승인안: limma-trend
- 비교: 고-stemness vs 저-stemness (중앙값 기준, 5.4와 같은 분류)
- 입력: cBioPortal `data_mrna_seq_v2_rsem.txt` (PanCan EB++ RSEM batch-normalized, 20,531행 × 527샘플)
- 전처리 (사전 고정)
  1. 분석 집단 샘플만 남김
  2. Hugo_Symbol 결측 행 제거, 중복 Hugo_Symbol은 Entrez ID를 붙여 구분(합치지 않음)
  3. 분석 집단에서 NaN이 하나라도 있는 유전자 제거 (EB++ 배치 보정에서 생긴 결측) — 제거 수 기록
  4. 음수값(배치 보정 산물)은 0으로 바꿈 — 바뀐 값 개수·최솟값 기록
  5. log2(x + 1) 변환
  6. **저발현 필터**: 고·저 두 군 중 작은 군의 크기를 n_min이라 할 때, log2(x+1) ≥ 1 (RSEM ≥ 1)인 샘플이 n_min개 이상인 유전자만 유지 (edgeR filterByExpr의 최소 군 크기 원리를 정규화 척도에 적용 — 기준값 1은 연구자·에이전트 사전 선택). 필터 전후 유전자 수 기록
- 모형: `lmFit(~ purity + stemness_group)` → `eBayes(trend = TRUE, robust = TRUE)`; 순도 결측 샘플 수 기록
- 판정: BH-FDR < 0.05 & |log2FC| ≥ 1 (log2 척도 평균 차이)
- 민감도: `~ purity + subtype + stemness_group`
- Methods·Limitations에 기록할 내용: raw count가 이 출처에 없고 정규화·배치 보정된 값이라 count 모형(DESeq2)의 가정(음이항, 라이브러리 크기 보정)을 만족하지 않음 → 정규화 연속값에 맞는 limma-trend 사용. 한계: count 기반 평균–분산 모형을 쓰지 못함, EB++ 보정이 군 차이 일부를 줄였을 가능성, 음수·결측 처리 규칙이 결과에 영향 가능

### 5.6 GSEA (분석 순서 6)
- MSigDB Hallmark 50개 (msigdbr), 순위 통계량 = DESeq2 Wald stat (또는 limma t)
- fgsea, 순열 seed 고정, FDR(BH) < 0.05 보고. NES와 leading-edge 유전자 표

### 5.7 단일세포 보조 분석 (RQ3, 분석 순서 7)
- 대상: GSE173682 자궁내막 종양 5명의 scRNA-seq만 (난소·ATAC 제외)
- QC: 샘플별 분포 확인 후 기준 확정 (유전자 수, UMI 수, 미토콘드리아 비율), doublet 탐지(scDblFinder 또는 scrublet). 제외 세포 수 기록
- 정규화 → HVG → PCA → 샘플 간 배치 확인 → 필요 시 Harmony, 보정 전후 비교
- 주석: canonical marker + 자동 주석(CellTypist 또는 SingleR) + 원 논문(Regner et al. 2021) 주석과 대조. marker와 문헌 근거를 표로 제시
- 악성 상피: 정상 대조군 없음 → 종양 내 면역·기질 세포를 참조로 inferCNV 수행 여부를 데이터 확인 후 결정
- module score: 5.5 상향 유전자 중 log2FC 상위 50개 (단일세포 데이터에 없는 유전자 수 기록), scanpy `score_genes` / Seurat `AddModuleScore`
- 환자 단위 비교: 환자 × 세포유형별 평균 점수를 단위로 사용. 세포를 독립 표본으로 쓰지 않음
  - n = 5 → 통계 검정은 보조(Friedman 검정 또는 환자 random effect 혼합모형), **주 보고는 환자별 점 + 중앙값 그림**

### 5.8 그림·표 (분석 순서 8)
- Fig: 아형별 mRNAsi boxplot(+점), KM 곡선, forest plot(M2), volcano plot, GSEA 막대/점 그림, UMAP(세포유형), 세포유형별 module score(환자별 점)
- Table: Table 1 기술통계, Cox 결과표, DE 상위 유전자, GSEA 결과
- 모든 그림에 n(환자·세포), 데이터 출처, 생성 코드 경로 기록. PNG + PDF

### 5.9–5.10 문헌 비교·보고서
- Malta et al. 2018 UCEC 결과, TCGA 2013 아형 결과, Regner et al. 2021 세포 주석과 비교
- `reports/final/report.md` → `manuscript/manuscript_draft.md` (Introduction, Methods, Results, Discussion, Limitations)

## 6. 순도 교란 처리

1. mRNAsi–순도 Spearman 상관과 산점도 (아형별 색) 먼저 보고
2. 상관이 있으면
   - RQ1: `mRNAsi ~ subtype + purity` 민감도 모형
   - RQ2: M3 = M2 + 순도 (순도 결측 시 complete case 수 변화 기록)
   - DE: design에 순도 포함 (5.5)
3. 순도 결측이 많으면 ESTIMATE 점수로 대체하고 두 지표의 일치도 보고
- 한계: 순도 보정은 측정된 교란만 다룸. 순도가 stemness와 생존 사이 경로의 일부일 가능성도 Discussion에서 다룸

## 7. 다중검정 원칙

- RQ1 사후검정: BH
- DE·GSEA: BH-FDR
- 생존: 1차 endpoint(PFI) M2의 mRNAsi 항을 주 결과로 사전 지정. 2차 endpoint·민감도 분석은 보정 없이 탐색적으로 표시

## 8. 민감도·탐색 분석 목록 (사전 등록)

- endometrioid 하위집단만으로 M2
- 조직형을 공변량으로 추가
- 순도 보정 (6절)
- 사분위 기준 고/저 분류 (추가 cutoff는 이것만)
- cBioPortal 생존값 vs CDR 값 일치도

## 9. 소프트웨어 (설치 전 승인 요청 예정)

- R (bulk DE·GSEA·stemness 재계산): DESeq2 또는 limma, fgsea, msigdbr, TCGAbiolinks(필요 시), survival
- Python (데이터 정리·생존·단일세포·그림): pandas, numpy, scipy, statsmodels, lifelines, scanpy, scrublet/celltypist, matplotlib, seaborn
- 버전: `requirements.txt` + `sessionInfo.txt`, seed 기록
- 언어 분담 이유: DESeq2·limma·fgsea·TCGAbiolinks는 R 표준 구현이 있고 Python 대체재는 검증 사례가 적음

## 10. 노트북 자원 추정 (가정)

- bulk: 샘플 ~530 × 유전자 ~20k 행렬 → 메모리 문제 없음 [가정]
- GDC raw count (선택지 A): 샘플당 파일 1개, 총 수 GB 수준 [가정 — 다운로드 전 manifest로 크기 확인]
- 단일세포: 5개 샘플. 세포 수 [미확인] (원 논문 전체 11명 기준 RNA+ATAC 15만 세포) → 수만 세포 규모면 16 GB RAM에서 처리 가능 [가정]

## 11. 일정 (안)

| 날짜 | 작업 |
|---|---|
| 12/03 | 승인 반영, 데이터 확보, ID 검증, 기술통계 |
| 12/04 | RQ1, 순도 확인 |
| 12/05 | RQ2 생존분석 |
| 12/06–07 | DE, GSEA |
| 12/07–08 | 단일세포 |
| 12/09 | 그림·표, 문헌 비교 |
| 12/10 | 보고서·원고 초안, 재현성 점검 |
| 12/11 | 연구자 최종 검토·제출 |

## 12. 사전 인지 한계

- 관찰 자료, 연관성만 보고
- TCGA 임상 추적 제한, 치료 정보 불완전 → 미측정 교란
- mRNAsi는 bulk 조직 지수 → 종양세포 고유 특성과 미세환경 신호가 섞임
- 단일세포 환자 5명·endometrioid만 → RQ3는 가설 생성 수준
- 서로 다른 플랫폼(bulk RSEM vs 10x) 간 유전자 세트 이식의 한계
