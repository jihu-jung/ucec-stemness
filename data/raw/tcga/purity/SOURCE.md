# SOURCE — ABSOLUTE purity/ploidy (TCGA PanCanAtlas)

- 파일: `TCGA_mastercalls.abs_tables_JSedit.fixed.txt` (901,812 B, md5 8ea2ca92c8ae58350538999dfa1174da)
- 출처: GDC PanCanAtlas 출판물 페이지의 ABSOLUTE purity/ploidy 파일, 연구자 수동 다운로드
- 다운로드: 2026-12-02 (파일 수정시각 11:23 UTC = 20:23 KST)
- 계획 변경: 원래 계획의 `Purity_Ploidy_All_Samples_9_28_16.tsv` 대신 이 파일 사용 (연구자 결정, 2026-12-02)
- 구조: 탭 구분, 10,786행 × 10열
  - 열: `array`(15자리 샘플 ID), `sample`(aliquot 바코드), `call status`, `purity`, `ploidy`, `Genome doublings`, `Coverage for 80% power`, `Cancer DNA fraction`, `Subclonal genome fraction`, `solution`
  - `array` 고유. 비표준 ID 1개(`TCGA-LUSC-71-01`) — UCEC 무관
  - `sample` 열은 795행이 `GBM-TCGA-02-0001-Tumor` 같은 다른 형식 → **매칭에는 `array` 열만 사용**
- UCEC 매칭 (cBioPortal 샘플 ID와 `array` 정확 일치)
  - 517개 매칭 (모두 `01`). 환자 기준으로는 518행 — 1행은 재발 종양(`02`)이라 제외
  - call status: called 493, maf_call 15, legacy_call 7, snp_call 1, NaN 1
  - purity 값 있음 516개, 범위 0.2–1.0
  - cBioPortal 샘플 중 purity 없음 12개 / 발현 있는 527개 중 purity 있음 515개
- 이용 조건: GDC 공개 데이터 (open access)
