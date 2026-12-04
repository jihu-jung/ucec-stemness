# SOURCE — Hallmark 유전자 세트 (MSigDB v7.5.1, msigdbr 7.5.1 내장 데이터)

- 파일: `r-msigdbr-7.5.1-r42hc72bb7e_1.tar.bz2` (md5 043d9366f8bc1b932154fad530eb5c96)
- 받은 곳: https://conda.anaconda.org/conda-forge/noarch/r-msigdbr-7.5.1-r42hc72bb7e_1.tar.bz2 (conda-forge 공식 빌드)
- 다운로드 일시(UTC): `download_time_utc.txt` (2026-12-02)
- 이유: 승인된 r-msigdbr 26.1.1은 첫 사용 시 zenodo.org에서 데이터를 받는데 실행 환경에서 HTTP 403으로 차단됨 → 데이터가 패키지에 내장된 7.5.1 판 사용 (승인된 대안 경로, decision_log 참조)
- 추출: `src/R/00_extract_hallmark_msigdb751.R` → `data/genesets/h.all.v7.5.1.symbols.from_msigdbr.gmt` (50 세트), `data/genesets/hallmark_msigdb_v7.5.1_long.csv` (7,321행). 재실행 시 md5 동일 확인
- 라이선스: msigdbr 패키지 MIT. 유전자 세트 자체의 이용 조건은 MSigDB(Broad Institute) 조건을 따름
- 한계: 최신 MSigDB 판이 아니라 v7.5.1(2022) 기준. Hallmark 50개 세트 구성은 같으나 일부 유전자 기호가 최신판과 다를 수 있음
