# covariate_check.md — 공변량 점검 (2026-12-02) · **A안 확정 (2026-12-02 20:42 승인)**

- 생성 코드: `src/python/03_cohort_and_covariates.py`, `src/python/04_covariate_epv.py`
- 표: `results/tables/covariate_missing.csv`, `covariate_levels.csv`, `crosstab_*.csv`, `covariate_association.csv`, `cox_covariate_options_epv.csv`

## 1. 결측 (주 분석 n=527 / 생존 n=525)
| 공변량 | 원천 | 주 분석 결측 | 생존 결측 |
|---|---|---|---|
| SUBTYPE | cBioPortal | 20 | 20 |
| 병기 | cBioPortal `AJCC_PATHOLOGIC_TUMOR_STAGE` | **527 (전부 결측)** | 525 |
| 병기 | **TCGA-CDR `clinical_stage` (FIGO)** | 0 | 0 |
| 등급 | cBioPortal `GRADE` | 0 | 0 |
| 조직형 | cBioPortal `CANCER_TYPE_DETAILED` | 0 | 0 |
| 나이 | cBioPortal `AGE` | 3 | 2 |

- 병기: cBioPortal의 AJCC 병기·pT/pN/pM은 UCEC에서 모두 비어 있음(자궁내막암은 FIGO 병기 사용). CDR `ajcc_pathologic_tumor_stage`도 전부 "[Not Applicable]" → **CDR `clinical_stage`(FIGO) 사용 제안**, 대분류 I/II/III/IV로 묶음 (I 327, II 50, III 121, IV 29)
  - 한계: FIGO 판이 섞여 있음 (cBioPortal `AJCC_STAGING_EDITION`: 2009 276, 1988 153, 1995 26, 결측 72) — "Stage IC"는 1988판에만 있는 범주
- 생존 집단 완전 사례(나이·병기·등급·아형): 503명, PFI 사건 113

## 2. 수준별 n과 PFI 사건 (생존 집단)
- SUBTYPE: CN_HIGH 163(사건 65), MSI 147(25), CN_LOW 146(20), **POLE 49(3)**, 결측 20(6)
- 병기: I 326(48), II 50(8), III 120(43), IV 29(20)
- 등급: G1 97(9), G2 118(19), G3 299(86), **High Grade 11(5)**
- 조직형(주 분석): 자궁내막양 397, 장액성 109, 혼합형 21

## 3. 교차표·연관성 (주 분석)
- Cramér's V: 아형–조직형 **0.48**, 조직형–등급 0.36, 아형–등급 0.33, 조직형–병기 0.23, 아형–병기 0.20, 등급–병기 0.19
- 아형 × 조직형: 장액성 109 중 97(89%)이 CN_HIGH. CN_LOW·MSI·POLE는 거의 자궁내막양 (각 140/147, 141/148, 45/49)
- 아형 × 등급: CN_HIGH 163 중 151이 G3/High Grade. CN_LOW는 G1–2가 113/147
- 조직형 × 등급: G1은 자궁내막양에만 있음. "High Grade" 11은 장액성 10 + 혼합형 1 (장액성 표기용 등급)
- 해석: 조직형은 아형과 상당 부분 겹침 → 주 모형에 함께 넣으면 추정 불안정. 등급도 아형과 중간 정도 겹치나 자궁내막양 안에서 G1–G3로 나뉘어 독립 정보가 있음

## 4. EPV 평가 (생존 완전 사례 n=503, PFI 113 / OS 82)
| 안 | 구성 | 자유도 | PFI EPV | OS EPV |
|---|---|---|---|---|
| A0 원안 | mRNAsi + 나이 + 병기(I/II/III/IV) + 등급 4범주 + 아형 | 11 | 10.3 | 7.5 |
| **A (권장)** | mRNAsi + 나이 + 병기(I/II/III/IV) + 등급 2범주(G1–2 / G3·High) + 아형 | 9 | **12.6** | 9.1 |
| B | A에서 병기 3범주(I / II / III–IV) | 8 | 14.1 | 10.2 |
| C | mRNAsi + 나이 + 병기 4범주 + 아형 (등급 제외) | 8 | 14.1 | 10.2 |

- 판단
  - PFI: A0도 EPV ≥ 10이지만 경계값이고, "High Grade" 11명(사건 5)이 장액성 표기라 G3와 같은 의미 → G3와 합치는 A 권장
  - OS(2차): A에서 EPV 9.1 (<10) → OS 다변량은 탐색적으로만 보고하고 그렇게 명시. 또는 OS에만 B를 적용하는 대안
  - POLE 사건 3건 → POLE HR은 CI가 매우 넓을 것. 공변량이라 모형에는 유지하되 해석하지 않음
  - 조직형: 주 모형 제외, 민감도 분석(조직형 추가 / 자궁내막양 하위집단)으로만
  - 아형 결측 20명: 주 분석은 완전 사례. 민감도로 "결측" 범주 포함 모형
- 기준 범주(제안): 병기 I, 등급 G1–2, 아형 CN_LOW. 나이는 연속형(10세당), 선형성 확인

## 5. 승인 요청 사항
1. 다변량 Cox 공변량 구성: **A안 권장** (A0/B/C 중 선택 가능)
2. OS 다변량: A안 그대로 + "EPV < 10, 탐색적" 명시 (권장) vs OS만 B안
3. 병기 원천: CDR `clinical_stage`(FIGO) 대분류 사용
4. PFI 시간 0일 1명(TCGA-AX-A3FV) 제외 → 생존 n 525
5. 신보조요법 1명(TCGA-B5-A0JN): 주 분석 유지 + 제외 민감도 (권장) vs 전 분석 제외

## 6. 승인 결과 (2026-12-02 20:42)
- 다변량 Cox 공변량 **A안 확정**: 나이(연속) + FIGO 병기(I/II/III/IV, CDR `clinical_stage` 대분류) + 등급 2범주(G1–2 / G3·High Grade) + 분자아형(4범주)
  - 기준 범주: 병기 I, 등급 G1–2, 아형 CN_LOW
  - OS 다변량은 EPV < 10 → 탐색적 분석으로 명시
  - POLE HR은 해석하지 않음 (사건 3건)
  - 조직형은 민감도 분석에만 사용
- 병기 원천: CDR FIGO `clinical_stage`. FIGO 판 혼재(1988·1995·2009)는 한계로 기록
- PFI 시간 0일(TCGA-AX-A3FV) 제외, 신보조요법 환자(TCGA-B5-A0JN) 주 분석 제외 → 갱신 n은 cohort_definition.md
- 갱신 후 다변량 완전 사례: n 502, PFI 113, OS 82 (위 4절 표의 503은 신보조요법 환자 포함 기준)
