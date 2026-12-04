# cohort_definition.md — 분석 대상 집단 (확정, 2026-12-02 20:42 승인 반영)

- 생성 코드: `src/python/05_define_cohort.py` → `results/tables/sample_flow.csv`, `cohort_membership.csv`, `analysis_dataset.csv`, `cohort_summary.json`
- 이전 버전(승인 전, 신보조요법 환자 포함): `*_v1_preapproval.*`로 보관. 생성 코드 `03_cohort_and_covariates.py`는 공변량 점검용으로만 유지
- 매칭: 외부 표는 15자리 샘플 ID 정확 일치, 생존은 12자리 환자 ID로 CDR 매칭

## 샘플 흐름
| 집단 | 단계 | 이전 n | 제외 | 이후 n | 제외 ID |
|---|---|---|---|---|---|
| 전체 | cBioPortal 샘플 (환자당 1개) | – | – | 529 | |
| 주 분석 | 원발 종양(01) | 529 | 0 | 529 | |
| 주 분석 | 발현값 있음 | 529 | 2 | 527 | TCGA-AP-A0LQ-01, TCGA-EY-A1GJ-01 |
| 주 분석 | RNAss 있음 | 527 | 0 | 527 | |
| 주 분석 | 신보조요법 이력 없음 | 527 | 1 | **526** | TCGA-B5-A0JN-01 |
| 생존 | PFI 시간·상태 있음 | 526 | 1 | 525 | TCGA-AJ-A3BH-01 |
| 생존 | PFI 시간 > 0 | 525 | 1 | **524** | TCGA-AX-A3FV-01 |
| 생존 다변량 (A안) | 공변량 완전 사례 | 524 | 22 | **502** | sample_flow.csv 참조 (아형 결측 20, 나이 결측 2) |
| purity 보정 | ABSOLUTE purity 있음 | 526 | 13 | **513** | sample_flow.csv 참조 |
| purity 보정 생존 | ABSOLUTE purity 있음 | 524 | 13 | **511** | |
| purity 보정 생존 다변량 | ABSOLUTE purity 있음 | 502 | 5 | **497** | |
| 민감도 | 주 분석 + 신보조요법 환자 | – | – | **527** | |

## 분석별 고정 n·사건
| 분석 | 집단 | n | 사건 |
|---|---|---|---|
| RQ1 아형별 mRNAsi | 주 분석 중 아형 있음 | 506 | – |
| RQ1 순도 보정 | purity 보정 중 아형 있음 | 501 | – |
| RQ1 민감도 | 민감도 중 아형 있음 | 507 | – |
| RQ2 KM·단변량 Cox | 생존 | 524 | PFI 119, OS 87 |
| RQ2 다변량 Cox (A안) | 생존 다변량 | 502 | PFI 113 (EPV 12.6), OS 82 (EPV 9.1, 탐색적) |
| RQ2 순도 보정 다변량 | purity 보정 생존 다변량 | 497 | PFI 113 |
| DE·GSEA | 주 분석 (고/저) | 526 (263/263) | – |
| DE 순도 보정 | purity 보정 | 513 | – |

## stemness 고/저
- 기준: 주 분석 526명 RNAss 중앙값 **0.393967** (1회 계산, 동점 없음), RNAss > 중앙값 = High
- High 263 / Low 263. 모든 하위 분석(생존·DE·민감도)에 같은 분류 사용
- 신보조요법 환자(TCGA-B5-A0JN)는 이 기준으로 High → 민감도 분석에서 그대로 사용
