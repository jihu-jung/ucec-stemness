# 2단계 결과: 기술통계와 분자아형별 stemness 비교 (2026-12-02)

- **모든 결과는 탐색적 분석. 인과관계 주장 안 함**
- 실행: 클라우드 작업공간 (Python 3.13.18, `env/requirements.txt`) → C:\UCEC\ucec-stemness로 동기화
- 코드: `src/python/05_define_cohort.py` → `06_stage2_descriptives_rq1.py` → `07_stage2_figures.py`, 검증 `tests/test_stage2.py` (6/6 통과, `logs/test_stage2.log`)

## 1. 확정 집단 (`results/tables/sample_flow.csv`, `cohort_summary.json`)
| 집단 | n | 사건 |
|---|---|---|
| 주 분석 (원발·발현·RNAss·신보조요법 없음) | 526 | – |
| 생존 (PFI 시간 있음, > 0) | 524 | PFI 119, OS 87 |
| 다변량 완전 사례 (A안) | 502 | PFI 113 (EPV 12.6), OS 82 (EPV 9.1 → 탐색적) |
| purity 보정 | 513 | – |
| purity 보정 생존 / 다변량 | 511 / 497 | PFI 116 / 113 |
| 민감도 (신보조요법 환자 포함) | 527 | – |
- stemness 고/저 기준: 주 분석 526명의 RNAss 중앙값 **0.394** (동점 없음) → High 263, Low 263. 모든 하위 분석에 같은 분류 사용
- 신보조요법 환자(TCGA-B5-A0JN)의 분류: High

## 2. 기술통계 (`results/tables/table1_by_stemness_group.csv`, 주 분석 n=526)
| 변수 | 전체 | Low (263) | High (263) |
|---|---|---|---|
| mRNAsi 중앙값 (IQR) | 0.394 (0.336–0.456) | 0.336 (0.296–0.364) | 0.456 (0.422–0.500) |
| 나이 중앙값 (IQR) | 64 (57–71) | 61 (55–70) | 65 (58.2–72) |
| CN-low | 147 (27.9%) | 115 (43.7%) | 32 (12.2%) |
| CN-high | 162 (30.8%) | 47 (17.9%) | 115 (43.7%) |
| POLE / MSI | 49 / 148 | 16 / 75 | 33 / 73 |
| 아형 결측 | 20 | 10 | 10 |
| 장액성 조직형 | 108 (20.5%) | 35 (13.3%) | 73 (27.8%) |
| FIGO III–IV | 149 (28.3%) | 62 (23.6%) | 87 (33.1%) |
| G3 + High Grade | 311 (59.1%) | 105 (39.9%) | 206 (78.3%) |
| ABSOLUTE purity 중앙값 (IQR) | 0.76 (0.64–0.85) | 0.72 (0.60–0.82) | 0.80 (0.68–0.88) |
- 기술통계만 제시함 (군 간 기저 특성 검정은 하지 않음)

## 3. RQ1 — 아형별 mRNAsi (n=506, 아형 결측 20명 제외)
- 분포 점검 (사전 규칙): Shapiro p — POLE 0.921, MSI 0.811, **CN-low 0.028**, CN-high 0.627. Brown–Forsythe p = 0.92
  - CN-low가 정규성 기준 미달 → 규칙대로 **Kruskal–Wallis + Dunn(BH)** 선택 (`results/figures/qc_rq1_distribution_by_subtype.png`)
- 아형별 중앙값: POLE 0.434, MSI 0.392, CN-low 0.333, CN-high 0.432
- Kruskal–Wallis H = 112.9 (df 3), p = 2.6×10⁻²⁴, ε² = 0.22
- Dunn 사후검정 (BH 보정, 중앙값 차이 = 뒤 − 앞, 부트스트랩 95% CI)

| 비교 | p (BH) | 중앙값 차이 (95% CI) |
|---|---|---|
| CN-low vs CN-high | 6.0×10⁻²³ | +0.099 (0.075, 0.123) |
| POLE vs CN-low | 2.7×10⁻¹¹ | −0.101 (−0.133, −0.069) |
| MSI vs CN-low | 6.1×10⁻¹⁰ | −0.059 (−0.082, −0.038) |
| MSI vs CN-high | 4.6×10⁻⁴ | +0.040 (0.012, 0.062) |
| POLE vs MSI | 0.021 | −0.042 (−0.081, −0.008) |
| POLE vs CN-high | 0.91 | −0.002 (−0.040, 0.033) |
- 요약: CN-low가 가장 낮고, POLE과 CN-high가 가장 높으며 둘 사이 차이는 확인되지 않음. MSI는 중간
- 효과 크기 해석: 아형 간 중앙값 차이는 0.04–0.10으로, 주 분석 mRNAsi SD(0.090)의 약 0.4–1.1배
- 그림: `results/figures/fig_rq1_mrnasi_by_subtype.png/.pdf`

## 4. 순도(purity)와의 관계
- 전체 Spearman ρ = 0.25 (n=513, p = 5.0×10⁻⁹): 순도가 높을수록 mRNAsi가 약간 높음
- 아형 내: MSI ρ 0.32, CN-low 0.28, CN-high 0.30 (각 p < 0.001), POLE −0.02 (n=48, p 0.88)
- 아형 간 순도 분포 차이: Kruskal–Wallis p = 0.12
- 순도 보정 OLS (n=501, 기준 CN-low, HC3 SE): 아형 계수 거의 그대로
  - POLE +0.097 → +0.097, MSI +0.064 → +0.060, CN-high +0.101 → +0.096
  - 아형 전체 Wald F 129.8 → 129.4. 순도 계수 +0.131 (순도 0→1 기준, p = 2.2×10⁻⁸)
- 해석: 아형 간 mRNAsi 차이는 순도 차이로 설명되지 않음. 다만 mRNAsi가 종양세포 함량과 같은 방향으로 움직이므로 bulk 지수에 세포 구성이 섞여 있다는 점을 한계로 기록
- 그림: `results/figures/supp_mrnasi_vs_purity.png/.pdf`

## 5. 민감도 — 신보조요법 환자 포함 (n=507)
- Kruskal–Wallis H = 113.7, p = 1.7×10⁻²⁴, ε² = 0.22
- 쌍별 결론 동일 (POLE vs CN-high p_BH 0.88, 나머지 5쌍 p_BH ≤ 0.021)
- → 환자 1명 제외가 RQ1 결론에 영향 없음

## 6. 해석 시 주의
- 탐색적 분석. 아형과 mRNAsi의 연관은 인과가 아님
- 아형 결측 20명은 완전 사례로 제외 (결측이 무작위가 아니면 편향 가능)
- mRNAsi는 범암종 [0,1] 척도의 bulk 지수 → 종양세포 고유 특성과 미세환경·순도 신호가 섞임
- CN-high는 장액성·고등급과 겹침이 큼 (covariate_check.md) → "CN-high에서 높다"는 조직형·등급과 분리된 결과가 아님. 생존 모형에서 공변량으로 다룸

## 7. 생성 파일
- 표: `results/tables/table1_by_stemness_group.csv`, `rq1_descriptives_by_subtype_main.csv`, `rq1_pairwise_main.csv`, `rq1_descriptives_by_subtype_sensitivity_incl_neoadjuvant.csv`, `rq1_pairwise_sensitivity_incl_neoadjuvant.csv`, `rq1_purity_spearman_by_subtype.csv`, `rq1_purity_adjusted_ols.csv`, `stage2_summary.json`, `analysis_dataset.csv`, `cohort_membership.csv`, `cohort_summary.json`, `sample_flow.csv`
- 그림: `results/figures/fig_rq1_mrnasi_by_subtype.png/.pdf`, `supp_mrnasi_vs_purity.png/.pdf`, `qc_rq1_distribution_by_subtype.png`
- 환경: `env/requirements.txt`, `env/pip_freeze_full.txt`, `env/R_sessionInfo.txt`, `env/environment_R.yml`
