# package_plan.md — 설치 요청 패키지 (2026-12-02) · **승인 대기, 아직 아무것도 설치 안 함**

## 실행 위치 (선택 필요)
| | 연구자 PC 에이전트 VM | 클라우드 작업공간 (Claude Science) |
|---|---|---|
| 자원 | CPU 2, RAM 약 3 GB | CPU 2, RAM 약 7 GB |
| Python | 3.10.12 (pandas 2.3.3, numpy 2.2.6, scipy 없음) | 3.13.18 (numpy 2.5.3, pandas 3.0.5, scipy 1.18.1, matplotlib 3.11.2, seaborn 0.13.2, openpyxl 3.1.5 설치됨) |
| R | 없음. CRAN·Bioconductor 차단. conda-forge만 열림 → micromamba를 먼저 들여와야 함 | 없음. conda-forge·bioconda 열림 → 별도 conda 환경으로 설치 가능 |
| 기록 | 수동 로그 | 셀 단위 실행 기록·노트북 자동 생성 |
| 결과 위치 | C:\UCEC 바로 | 클라우드에서 계산 → C:\UCEC로 복사 (md5 확인) |
- **권장: 클라우드 작업공간.** 이유: R 설치 경로가 있고, 단일세포(약 3.6만 세포) 처리에 3 GB는 빠듯함. 코드·결과·로그는 모두 C:\UCEC\ucec-stemness에 복사해 둠

## Python (클라우드 프로젝트 환경, PyPI 현재 버전)
| 패키지 | 버전 | 용도 |
|---|---|---|
| statsmodels | 0.15.0 | 회귀·다중검정(BH)·검정 |
| lifelines | 0.30.3 | KM, Cox, Schoenfeld 검정 |
| scanpy | 1.13.0 | 단일세포 QC·정규화·클러스터링·module score |
| anndata | 0.13.4 | scanpy 의존 |
| igraph | 1.0.0 | Leiden 클러스터링 의존 |
| leidenalg | 0.12.0 | Leiden 클러스터링 |
| scrublet | 0.2.3 | doublet 탐지 |
| celltypist | 1.7.1 | 자동 세포 주석 (아래 위험 참조) |
| harmonypy | 2.1.0 | 샘플 간 배치 보정 (필요할 때만 사용) |
| pytest | 9.2.0 | tests/ 실행 |
- 이미 있음: numpy 2.5.3, pandas 3.0.5, scipy 1.18.1, matplotlib 3.11.2, seaborn 0.13.2, openpyxl 3.1.5

## R (별도 conda 환경, conda-forge + bioconda 현재 버전)
| 패키지 | 버전 | 용도 |
|---|---|---|
| r-base | 4.5.3 | limma·fgsea 빌드가 R 4.5 요구 |
| bioconductor-limma | 3.68.5 | limma-trend 차등발현 |
| bioconductor-fgsea | 1.36.2 | GSEA |
| r-msigdbr | 26.1.1 | Hallmark 유전자 세트 |
| r-data.table | 1.18.6.1 | 표 입출력 |
| r-jsonlite | 2.0.0 | 메타데이터 기록 |

## 알려진 위험
1. **CellTypist 모델 다운로드**: 모델 파일이 별도 서버에 있어 이 환경에서 막혀 있을 수 있음 → 막히면 자동 주석은 빼고 marker + 원 논문 주석 대조로 진행 (analysis_plan 5.7 수정 필요, 그때 보고)
2. **msigdbr Hallmark 데이터**: 최근 msigdbr 판은 일부 컬렉션을 별도 데이터 패키지로 분리했을 수 있음 → 설치 후 Hallmark 50개 로드 확인. 안 되면 대안 보고
3. 버전은 2026-12-02 PyPI·conda 채널 조회값. 실제 설치 시 의존성 해결로 달라지면 `requirements.txt`·`environment.yml`에 실제 버전 기록
