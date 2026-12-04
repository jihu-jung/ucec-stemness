# 1단계 데이터 확보 요약 (2026-12-02)

## 상태
- 완료: cBioPortal 임상·발현, GSE173682 자궁내막 scRNA 5샘플 → `data/raw/`, md5 24/24 일치
- 완료(2026-12-02 20:31 연구자 수동 다운로드 → 검증): TCGA-CDR 표, ABSOLUTE 순도, Xena stemness 점수 — 아래 '추가 검증' 절

## 실행 명령
| 단계 | 명령 | 실행 위치 |
|---|---|---|
| 다운로드 | `bash src/download_raw.sh` | 클라우드 작업공간 (연구자 PC 셸은 해당 사이트 차단) → 연구자 PC로 복사 |
| 무결성 | `cd data/raw && md5sum -c md5sums_raw.devicepaths.txt` | 연구자 PC — 24개 OK |
| 구조 검증 | `python src/python/01_verify_raw.py` | 연구자 PC — 출력 `results/tables/raw_verification.json`, 로그 `logs/01_verify_raw.log` |
| 테스트 | `python tests/test_raw_data.py` | 연구자 PC — 3/3 PASS, 로그 `logs/test_raw_data.log` |

## 검증 결과 (`results/tables/raw_verification.json`)
### TCGA (cBioPortal)
- 환자 529, 샘플 529, 환자·샘플 ID 모두 고유, **환자당 샘플 1개**
- 바코드 샘플유형 코드 `01` 529개 = SAMPLE_TYPE "Primary" 529 → **모두 원발 종양**
- 샘플 ID 앞 12자리 = 환자 ID (529/529)
- 발현: 20,531 유전자행 × 527 샘플. 527개 모두 임상표에 있음. 임상에만 있는 샘플 2개: TCGA-AP-A0LQ-01, TCGA-EY-A1GJ-01
- 발현값 형식: 최소 −0.978, 최대 2,140,613, 비정수 비율 0.943, 음수 175,544개, NaN 1,070,496개 → **정규화(배치 보정) 연속값, raw count 아님** — limma-trend(B안) 사용 근거
- Hugo_Symbol 결측 13행, 중복 19행 → 5.5 전처리 규칙으로 처리
### 단일세포 (GSE173682)
- **자궁내막 종양 환자 5명, 샘플 5개** (환자 3명 이상 조건 충족 → GSE278879 대체 불필요)
- 세포(barcode) 수: 5,697 / 7,963 / 6,054 / 8,110 / 8,403 (합 36,227, QC 전)
- 모든 샘플 유전자 33,538개 (Gene Expression), 행렬은 정수형 MatrixMarket → UMI count
- scATAC·난소 샘플은 받지 않음

## 미해결 문제
3. GSE173682 행렬이 cell-filtered인지 원 논문 Methods로 확인 필요 (barcode 수로는 filtered로 보임)
4. 패키지 설치 승인 (다음 단계 전 목록 제시)

## 환경
- 검증 실행: 연구자 PC 에이전트 셸(Linux VM) Python 3.10.12, pandas 2.3.3, numpy 2.2.6 (`logs/env_device_vm.txt`)

## 추가 검증 — 수동 다운로드 3건 (`src/python/02_verify_manual_downloads.py`)
| 파일 | 구조 | UCEC 매칭 | 비고 |
|---|---|---|---|
| TCGA-CDR xlsx | 시트 8개, 주 시트 11,160×34 | 548행 중 cBioPortal 529명 전원 매칭 | CDR에만 있는 19명 사용 안 함 |
| ABSOLUTE purity | 10,786×10, `array` 15자리 ID | 517샘플(01), purity 값 516 | 재발 1 제외, 발현 샘플 중 515개 보유 |
| Xena stemness .tsv.gz | 3×10,886 wide (RNAss, EREG.EXPss) | 527샘플(01) = 발현 527과 100% 일치 | **RNA 기반 확인**, 정상 22·재발 1 제외 |

- cBioPortal PFS vs CDR PFI: status 529/529 일치, 시간 최대 차 0.0025개월(일/(365/12) 환산) → **같은 정의**. CDR ExtraEndpoints의 PFS와는 status 24명 불일치 → 다른 정의
- 사건 수(cBioPortal 529명 기준, CDR): PFI 119, OS 87. 시간 결측 1명(TCGA-AJ-A3BH)
- 공통 집단(참고): 발현∩mRNAsi 527, +순도 515, +CDR 527
- 테스트: `python tests/test_manual_downloads.py` 4/4 PASS
