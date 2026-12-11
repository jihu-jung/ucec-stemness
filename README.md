# ucec-stemness

- 목적: TCGA-UCEC에서 종양 stemness 지수(mRNAsi)와 분자아형·생존의 연관성 탐색, 고-stemness 상향 유전자의 단일세포 발현 세포군 확인
- 상태: 완료(2026-12). 최종 원고 `reports/manuscript_final.docx`, 보충 표 전체 `reports/Supplementary_Tables_full.xlsx`
- 실행 환경: 클라우드 작업공간 (Python 3.13 `env/requirements.txt`, R 4.5.3 `env/environment_R.yml`, `env/R_sessionInfo.txt`) → 이 폴더로 동기화
- 문서: `analysis_plan.md`, `docs/data_candidates_review.md`, `docs/decision_log.md`
- 실행 방법 (프로젝트 루트에서)
  1. `bash src/download_raw.sh` (GitHub·NCBI FTP 접근 필요) + 수동 다운로드 3건 (`data/raw/tcga/PENDING_MANUAL_DOWNLOADS.md`)
  2. `cd data/raw && md5sum -c md5sums_raw.devicepaths.txt`
  3. `python src/python/01_verify_raw.py` → `pytest tests/test_raw_data.py`
  4. `python src/python/02_verify_manual_downloads.py` → `pytest tests/test_manual_downloads.py`
  5. `python src/python/03_cohort_and_covariates.py`, `python src/python/04_covariate_epv.py` (공변량 점검표)
  6. `mkdir -p env` (R 스크립트가 sessionInfo를 env/에 저장)
- 그림 스크립트(07, 10, 12, 16, 19, 21, 23, 24)는 프로젝트 안 `src/plot_style.py`(matplotlib만 필요)를 불러씀 → 어느 컴퓨터에서도 같은 스타일·400 dpi

## 원본 데이터 받기
- 원본·중간 데이터는 저장소에 없음 (`.gitignore`). 아래 순서로 `data/raw/`에 받음. 폴더별 `SOURCE.md`에 출처·구조·이용 조건 기록
- 자동 다운로드: `bash src/download_raw.sh` (프로젝트 루트, curl, GitHub·NCBI FTP 접근 필요)
  - cBioPortal datahub `public/ucec_tcga_pan_can_atlas_2018` (GitHub, 데이터 파일은 Git LFS) → `data/raw/tcga/cbioportal_ucec_pancan/`
  - GEO GSE173682 자궁내막 종양 5개 샘플(GSM5276933–GSM5276937)의 barcodes·features·matrix (NCBI GEO FTP) → `data/raw/scrna/GSE173682/`
- 수동 다운로드 3건 (브라우저로 받아 해당 폴더에 그대로 둠)

  | 파일 | 출처 | 넣을 위치 |
  |---|---|---|
  | `TCGA-CDR-SupplementalTableS1.xlsx` (Liu et al., Cell 2018) | GDC PanCanAtlas 출판물 페이지 https://gdc.cancer.gov/about-data/publications/pancanatlas | `data/raw/tcga/tcga_cdr/` |
  | `TCGA_mastercalls.abs_tables_JSedit.fixed.txt` (ABSOLUTE purity/ploidy) | 같은 GDC PanCanAtlas 출판물 페이지 | `data/raw/tcga/purity/` |
  | `StemnessScores_RNAexp_20170127.2.tsv.gz` (Malta et al., Cell 2018) | UCSC Xena Pan-Cancer Atlas Hub (https://xenabrowser.net) | `data/raw/tcga/stemness_mrnasi/` (압축 풀지 않음) |

- 유전자 세트 원본 (패키지에 내장된 자료에서 추출)
  - Hallmark v7.5.1: conda-forge `r-msigdbr-7.5.1-r42hc72bb7e_1.tar.bz2` (https://conda.anaconda.org/conda-forge/noarch/r-msigdbr-7.5.1-r42hc72bb7e_1.tar.bz2) → `data/raw/genesets/` → `Rscript src/R/00_extract_hallmark_msigdb751.R`
  - Tirosh 세포주기 유전자: conda-forge `r-seurat` 5.5.1 빌드 `r45h3697838_0` (.conda) → `data/raw/genesets/seurat_ccgenes/` (`SOURCE.md` 참조)
- 무결성 확인: `cd data/raw && md5sum -c md5sums_raw.devicepaths.txt` (`download_time_utc.txt` 3줄은 받은 시각이라 새로 받으면 다르게 나오는 것이 정상). 수동 파일 3건 md5는 각 `SOURCE.md`에도 있음
- 중간 h5ad(각 190–390 MB)와 `data/genesets/`는 아래 실행 순서로 다시 만들어짐

## 폴더
- `data/raw/tcga`, `data/raw/scrna` 원본 (덮어쓰기 금지) / `data/processed`
- `src/R`, `src/python` / `tests`
- `results/tables`, `results/figures` / `reports/final` / `manuscript` / `logs`

## 2단계 실행 순서 (프로젝트 루트, Python 3.13 환경)
1. `python src/python/05_define_cohort.py` — 집단 확정
2. `python src/python/06_stage2_descriptives_rq1.py` — Table 1, RQ1
3. `python src/python/07_stage2_figures.py` — 그림
4. `pytest tests/test_stage2.py`
5. (GSEA 준비) `Rscript src/R/00_extract_hallmark_msigdb751.R`

## 3단계 실행 순서
1. `python src/python/08_proliferation_score.py` — 증식 점수
2. `python src/python/09_stage3_survival.py` — KM·Cox·가정 점검·민감도
3. `python src/python/10_stage3_figures.py` — 그림
4. `pytest tests/test_stage3.py`

## 4단계 실행 순서
1. `Rscript src/R/11_stage4_limma_gsea.R` — limma-trend 3모형, fgsea, 사전 기준 시그니처
2. `Rscript src/R/11b_signature_alternatives.R` — [사후] 시그니처 대안 B·C
3. `python src/python/12_stage4_figures.py` — volcano, heatmap, GSEA
4. `pytest tests/test_stage4.py`

## scRNA 전 준비 (5단계 준비)
1. `Rscript src/R/13_purity_de_and_signatures.R` — 순도 보정 DE, 연속형 상향 시그니처, 하향 GO 소시그니처, 매핑
2. `Rscript src/R/13b_signature_C_with_tirosh.R` — C안·D안 비증식판
3. `pytest tests/test_stage5prep.py`
- 결과: `docs/stage5prep_results.md`

## 5단계 scRNA 실행 순서 (Python 3.13, scanpy 1.13.0 — `logs/stage5_package_versions.txt`)
1. `python src/python/14_scrna_load_qc_metrics.py` — 5샘플 로드, QC 지표 → results/scrna/stage5_raw_merged.h5ad
2. `python src/python/15_scrna_qc_filter.py` — 3 MAD 필터, scrublet (> 0.25)
3. `python src/python/16_scrna_qc_figure.py` — QC 그림
4. `python src/python/17_scrna_integrate_cluster.py` — HVG, PCA, Harmony, Leiden
5. `python src/python/18_scrna_cluster_markers.py` — 군집 marker 표
6. `python src/python/19_scrna_annotate_figures.py` — 주석, UMAP, dot plot, 구성표
7. `python src/python/20_scrna_module_scores.py` — module score, 세포주기, G1 재계산
8. `python src/python/21_scrna_score_figures.py` — 점수 그림·표
9. `pytest tests/test_stage5.py`
- 결과: `docs/stage5_results.md`. 중간 h5ad(각 190–390 MB)는 PC로 옮기지 않음 → 위 순서로 재생성

## 재현성 검증
- 빈 폴더에서 위 순서 전체 재실행 후 `python src/python/99_reproducibility_compare.py <기존 results/tables>` → `results/tables/repro_file_comparison.csv`, `repro_key_numbers.csv`
- 결과: `docs/reproducibility_check.md`

## 논문 (6단계)
1. `python src/python/22_table1_smd.py` — Table 1 (SMD)
2. `python src/python/23_fig1_design_flow.py` — Fig 1 설계·흐름도
3. `python src/python/24_main_figures.py` — Fig 2–5 (Fig 3은 기존 그림 이어 붙임)
4. `python src/python/25_manuscript_number_check.py` — 원고 수치 대조 → `reports/manuscript_number_check.csv`
5. `python src/python/27_supplementary.py` — 보충 자료 부록 → `reports/supplementary.md`, `reports/Supplementary_Tables_full.xlsx`
6. `python src/python/26_build_docx.py` — Word 변환 (본문 + 부록, pandoc + python-docx) → `reports/manuscript_final.docx`
- 원고: `reports/manuscript.md` (최종판. 이전 판 `manuscript_v1.md`·`manuscript_v2.md`·`manuscript_v3.md`는 저장소에는 포함하지 않음), 문헌 확인 기록 `docs/literature_notes.md`
