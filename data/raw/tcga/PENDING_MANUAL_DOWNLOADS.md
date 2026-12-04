# 수동 다운로드 — **완료** (2026-12-02 20:31 KST 연구자 보고, 같은 날 검증)

| # | 파일 | 출처 | 위치 | 상태 |
|---|---|---|---|---|
| 1 | `TCGA-CDR-SupplementalTableS1.xlsx` | GDC PanCanAtlas 페이지 | `tcga_cdr/` | 완료·검증 |
| 2 | `TCGA_mastercalls.abs_tables_JSedit.fixed.txt` (원 계획 `Purity_Ploidy_All_Samples_9_28_16.tsv` 대체) | GDC PanCanAtlas 페이지 ABSOLUTE purity/ploidy | `purity/` | 완료·검증 |
| 3 | `StemnessScores_RNAexp_20170127.2.tsv.gz` | UCSC Xena PanCanAtlas 허브 | `stemness_mrnasi/` | 완료·검증 (RNA 기반 확인) |

- 각 파일 상세: 폴더별 `SOURCE.md`
- 검증 스크립트: `src/python/02_verify_manual_downloads.py` → `results/tables/manual_download_verification.json`
- TCGAbiolinks 재계산 대안은 필요 없음
