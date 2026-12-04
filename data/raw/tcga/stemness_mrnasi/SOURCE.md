# SOURCE — PanCanAtlas stemness scores (Malta et al., Cell 2018)

- 파일: `StemnessScores_RNAexp_20170127.2.tsv.gz` (205,357 B, md5 7b6d53a83928a81b8eec1ed8b39fafac)
  - 연구자 메시지의 파일명은 `.tsv`였으나 실제 파일은 gzip 압축본 `.tsv.gz` (gzip 헤더 원파일명 `StemnessScores_RNAexp_20170127.2.tsv`, 원크기 563,599 B). 압축 해제 없이 그대로 읽음
- 출처: UCSC Xena Pan-Cancer Atlas Hub, 연구자 수동 다운로드
- 다운로드: 2026-12-02 (파일 수정시각 11:26 UTC = 20:26 KST)
- 논문: Malta TM et al., Cell 2018;173(2):338-354.e15, doi:10.1016/j.cell.2018.03.034
- 구조: wide 형식, 3행 × 10,886열 (첫 열 `sample` + 샘플 10,885개)
  - 행: `RNAss`, `EREG.EXPss` → 전치해서 샘플 × 점수로 사용
- **RNA 기반 여부: 확인됨**
  - 파일명 `RNAexp`, 두 점수 모두 발현(`RNA`, `EXP`) 기반. DNA 메틸화 지수(mDNAsi)는 이 파일에 없음
  - `RNAss` = 원 논문의 mRNAsi, `EREG.EXPss` = EREG-mRNAsi로 판단 — **이름 기반 대응** (Xena 데이터셋 설명문으로 직접 확인하지 못함)
  - `RNAss` 전체 범위 0–1 → 원 논문의 0(낮음)–1(높음) 스케일과 일치
- 샘플 ID: 15자리(`TCGA-XX-XXXX-NN`), 고유. 비표준 9개(`.1` 접미사, 예 `TCGA-06-0156-01.1`) — UCEC 환자 없음
- 전체 샘플유형: 01 9,551 / 11 710 / 06 394 / 03 173 / 02 45 / 05 11 / 07 1
- UCEC 매칭 (cBioPortal 샘플 ID 정확 일치): **527개** (모두 `01`), RNAss 결측 0, UCEC 범위 0.104–0.673
  - 환자 기준 550행 = 01 527 + 정상(11) 22 + 재발(02) 1 → 01만 사용
  - 발현 527개 샘플과 100% 일치. 점수 없는 cBioPortal 샘플 2개는 발현도 없는 TCGA-AP-A0LQ-01, TCGA-EY-A1GJ-01
- 주의: 점수는 PanCan 전체 샘플 기준으로 0–1 스케일링된 값. 분석에서는 UCEC 집단 내 SD로 다시 표준화 (analysis_plan 4절)
- 이용 조건: UCSC Xena 공개 데이터 / 원자료 GDC open access
