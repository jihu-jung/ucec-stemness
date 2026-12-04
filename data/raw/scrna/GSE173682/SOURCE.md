# SOURCE — GEO GSE173682 (자궁내막 종양 scRNA-seq만)

- 시리즈: GSE173682 "A multi-omic single-cell atlas of human gynecological malignancies", 공개 2021-11-04
- 논문: Regner MJ et al., Mol Cell 2021;81(23):4924-4941.e10, doi:10.1016/j.molcel.2021.10.013, PMID 34739872
- 받은 곳: https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5276nnn/<GSM>/suppl/
- 다운로드 일시(UTC): `download_time_utc.txt` (2026-12-02), 방법: `src/download_raw.sh` 2번 블록
- 포함 (GEO 메타데이터 기준: tissue=Tumor, tumor_site=Endometrium, histology=Endometrioid, Primary/Non-metastatic)

| GSM | 환자 | 라이브러리 ID | 세포(barcode) 수 | 유전자 수 |
|---|---|---|---|---|
| GSM5276933 | Patient 1 | 3533EL | 5,697 | 33,538 |
| GSM5276934 | Patient 2 | 3571DL | 7,963 | 33,538 |
| GSM5276935 | Patient 3 | 36186L | 6,054 | 33,538 |
| GSM5276936 | Patient 4 | 36639L | 8,110 | 33,538 |
| GSM5276937 | Patient 5 | 366C5L | 8,403 | 33,538 |

- **환자 5명, 샘플 5개 (환자당 1개)**. 합계 36,227 barcode (QC 전)
- 형식: 10x MatrixMarket (integer) + barcodes + features(Gene Expression 33,538). barcode 수로 보아 cell-filtered 행렬로 추정 [확인 필요: 원 논문 Methods]
- 제외: 난소 종양 6명(GSM5276938–43), scATAC-seq 11개(GSM5276944–54) — 연구자 지시
- 이용 조건: GEO 공개 처리 데이터. raw read는 dbGaP phs002340.v1.p1 (통제 접근, 사용 안 함). NCBI 정책: https://www.ncbi.nlm.nih.gov/home/about/policies/
- md5: `data/raw/md5sums_raw.devicepaths.txt`
