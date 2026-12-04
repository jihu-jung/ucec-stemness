# SOURCE — TCGA-CDR (Liu et al., Cell 2018)

- 파일: `TCGA-CDR-SupplementalTableS1.xlsx` (2,945,129 B, md5 a4591b2dcee39591f59e5e25a6ce75fa)
- 출처: GDC PanCanAtlas 출판물 페이지 (https://gdc.cancer.gov/about-data/publications/pancanatlas), 연구자가 브라우저로 수동 다운로드
- 다운로드: 2026-12-02 (파일 수정시각 11:24 UTC = 20:24 KST)
- 논문: Liu J et al., Cell 2018;173(2):400-416.e11, doi:10.1016/j.cell.2018.02.052
- 구조
  - 시트 8개: TCGA-CDR, TCGA-CDR_Notes, ExtraEndpoints, ExtraEndpoints_Notes, Table4_PHAssumptionTests, Table5_PHAssumptionTests, TSS_Info, Fig2EFG_AdditionalInfo
  - `TCGA-CDR` 시트: 11,160행 × 34열, 33개 암종. 주요 열 `bcr_patient_barcode`, `type`, 임상변수, `OS/OS.time`, `DSS/DSS.time`, `DFI/DFI.time`, `PFI/PFI.time`(일 단위), `Redaction`
  - `ExtraEndpoints`: PFI.1, PFI.2, PFS, 경쟁위험(.cr) 변형 endpoint
- UCEC: 548행, 환자 바코드(12자리 `TCGA-XX-XXXX`) 고유·형식 정상
  - cBioPortal 환자 529명 전원 매칭. CDR에만 있는 UCEC 환자 19명 (cBioPortal PanCan 집단 밖 → 사용 안 함)
- endpoint 정의 (Notes 시트): PFI = 새 종양 사건(진행, 국소 재발, 원격 전이, 새 원발암) 또는 새 종양 사건 없이 암으로 사망 시 1. 시간 = 사건까지 또는 마지막 접촉/사망까지 일수. Notes는 PFI와 OS 사용을 권고하고, 추적기간이 짧아 PFI를 OS보다 선호한다고 적음
- 이용 조건: GDC 공개 데이터 (open access)
