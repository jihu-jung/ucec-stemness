# SOURCE — cBioPortal ucec_tcga_pan_can_atlas_2018

- 연구: Uterine Corpus Endometrial Carcinoma (TCGA, PanCancer Atlas), cBioPortal study id `ucec_tcga_pan_can_atlas_2018`
- 받은 곳: cBioPortal datahub GitHub 저장소 `cBioPortal/datahub`, 경로 `public/ucec_tcga_pan_can_atlas_2018/`
  - 메타 파일: raw.githubusercontent.com / 데이터 파일: media.githubusercontent.com (Git LFS)
- 다운로드 일시(UTC): `download_time_utc.txt` (2026-12-02)
- 받은 방법: `src/download_raw.sh` 1번 블록 (클라우드 작업공간에서 실행 → 연구자 PC로 복사, md5 일치 확인)
- 파일
  - `data_clinical_patient.txt` 환자 529행 (주석행 `#` 4줄: 표시명·설명·형식·우선순위)
  - `data_clinical_sample.txt` 샘플 529행
  - `data_mrna_seq_v2_rsem.txt` RSEM batch-normalized (EB++), 20,531 유전자행 × 527 샘플, 비정수·음수·NaN 포함 → **raw count 아님**
  - `meta_*.txt` cBioPortal 메타데이터
- 원 데이터: GDC PanCanAtlas (meta_study.txt 설명 참조), 관련 논문 PMID는 meta_study.txt
- 라이선스: cBioPortal 데이터 ODbL-1.0 (연구 메타데이터에 추가 조건 없음 — meta_study.txt 확인). datahub 저장소 루트 LICENSE 파일은 경로에서 찾지 못함(404) → 이용 조건은 cBioPortal 공식 안내 기준으로 기록
- md5: `data/raw/md5sums_raw.devicepaths.txt`
