# data_candidates_review.md — 데이터 후보 검토 (계획 단계)

- 작성일: 2026-12-02
- 이 문서는 **메타데이터 조회 결과만** 다룬다. 데이터 파일은 아직 받지 않았다
- 표기: [확인] = 이번에 API·원문으로 직접 확인함 / [미확인] = 다운로드 후 확인 예정 / [가정] = 확인 전 작업 가정

## 1. 본 분석 — cBioPortal `ucec_tcga_pan_can_atlas_2018`

조회: cBioPortal REST API (2026-12-02)

| 항목 | 결과 |
|---|---|
| 환자 / 샘플 | [확인] 529 / 529. 연구 수준에서는 환자당 샘플 1개 |
| mRNA 발현 | [확인] 프로파일 `rna_seq_v2_mrna` = "mRNA Expression, RSEM (Batch normalized from Illumina HiSeq_RNASeqV2)", 527샘플. **raw count가 아니라 정규화된 값** → DESeq2 입력 불가 |
| 그 밖의 발현 프로파일 | [확인] z-score 3종 (diploid 기준, 전체 샘플 기준, 정상 기준). 분석에는 쓰지 않음 |
| 생존 변수 | [확인] OS, DSS, DFS, PFS (`_STATUS`, `_MONTHS`) |
| 공변량 | [확인] `SUBTYPE`, `AGE`, `AJCC_PATHOLOGIC_TUMOR_STAGE`, `GRADE`, `CANCER_TYPE_DETAILED`(조직형), `SAMPLE_TYPE`, `HISTORY_NEOADJUVANT_TRTYN` 등 |
| 값 분포·결측률·`SUBTYPE` 범주 이름 | [미확인] skill API로 임상값은 받을 수 없음 → 2단계에서 파일로 확인 |
| `SAMPLE_TYPE`이 모두 원발 종양인지 | [미확인] → 바코드 14–15번째 자리(`01`)로 검증 |
| 라이선스 | cBioPortal 데이터는 ODbL-1.0 (연구별 추가 조건 있으면 그에 따름) |

## 2. 생존 결과변수 — TCGA-CDR (Liu et al., Cell 2018)

- [확인] 원문 본문에 따르면 UCEC는 **OS, PFI, DFI, DSS 네 endpoint 모두 사용 권고** 대상. TCGA UCEC 원 논문(2013)은 PFI를 사용
- [확인] CDR 표 파일명: `TCGA-CDR-SupplementalTableS1.xlsx` (GDC PanCanStemness-2018 페이지의 관련 파일 목록)
- [미확인] cBioPortal의 `PFS_*`가 CDR의 PFI와 같은 값인지 → **생존 변수는 cBioPortal 대신 CDR 표에서 직접 가져오는 것을 제안** (정의가 논문에 명시되어 있음). 두 출처를 대조해 차이를 기록
- 제안: 1차 endpoint = **PFI**, 2차 = OS, DSS (탐색적)

## 3. stemness 지수 — mRNAsi (Malta et al., Cell 2018)

- [확인] 원문: OCLR로 PCBC 줄기세포 자료에서 학습한 지수, 샘플별 값은 0(낮음)–1(높음) 범위 (원문 Table S1)
- [확인] 원문 결과: UCEC에서 mRNAsi가 조직학·병리 등급과 상관. 단변량 PH 모형에서 PFS와 연관(다중검정 보정 p = 0.03) 보고. 다변량에서 확인된 것은 EREG-mRNAsi(p = 0.05)였고 mRNAsi는 UCEC에서 다변량 확인 목록에 없음 → 본 연구는 이를 공변량·아형 보정으로 재검토하는 의미가 있음
- [확인] GDC PanCanStemness-2018 페이지에는 샘플별 mRNAsi 점수 파일이 따로 없음 (PSEA 분석결과 xlsx, 시그니처 xlsx만 있음)
- [미확인] UCSC Xena Pan-Cancer Atlas Hub(`pancanatlas.xenahubs.net`)의 stemness 점수 파일 존재·파일명·컬럼 → 2단계 첫 작업으로 확인
- 확보 경로 (우선순위)
  1. UCSC Xena Pan-Cancer Atlas Hub 배포본
  2. Malta et al. 원문 Table S1 (Cell 보충자료)
  3. **대안 (실행 전 승인 필요)**: TCGAbiolinks `TCGAanalyze_Stemness(stemSig = SC_PCBC_stemSig, ...)`로 재계산. 주의: 이 함수는 원 논문의 OCLR 지수 자체가 아니라 PCBC 시그니처와의 상관 기반 점수 → 원 mRNAsi와 같은 값이 아님. 사용하면 Methods에 명시하고, 가능하면 1·2번 값과 상관을 보고

## 4. 종양 순도 (purity)

- [확인] Malta et al. 초록: stemness가 면역세포 침윤·면역관문 발현과 상관 → 순도에 의한 교란 가능성 있음
- [확인] 순도 파일 후보: `Purity_Ploidy_All_Samples_9_28_16.tsv` (GDC PanCanStemness-2018 관련 파일 목록)
- **[변경 2026-12-02]** 연구자 결정으로 ABSOLUTE `TCGA_mastercalls.abs_tables_JSedit.fixed.txt`(GDC PanCanAtlas 페이지) 사용. UCEC 517샘플 매칭 — `data/raw/tcga/purity/SOURCE.md`
- 대안: 발현 기반 ESTIMATE 점수 (순도 파일 결측이 많을 때)
- 처리 방안 → analysis_plan.md 6절

## 5. 보조 분석 — 단일세포 데이터 비교

조회: GEO (NCBI E-utilities·acc.cgi), PubMed (2026-12-02)

| 항목 | GSE173682 | GSE278879 |
|---|---|---|
| 제목 | A multi-omic single-cell atlas of human gynecological malignancies | Single nucleus RNA sequencing analysis reveals transcriptional heterogeneity of endometrioid endometrial cancer |
| 원본 논문 | [확인] Regner et al., Mol Cell 2021 (PMID 34739872) | [확인] GEO 레코드에 PMID 없음. PubMed 검색 2회로 해당 논문 찾지 못함 → **동료심사 논문 미확인** |
| 공개일 | 2021-11-04 | 2026-06-01 |
| 기술 | scRNA-seq (+ scATAC-seq 짝), GPL18573 | snRNA-seq, GPL24676 |
| 자궁내막 환자 수 | [확인] **자궁내막 종양 5명** (모두 endometrioid, 원발). 나머지 6명은 난소 종양 → 제외 | [확인] **자궁내막암 7명** (endometrioid; 고등급 3, 중등급 2, 저등급 2) |
| 정상 대조군 | 없음 | [확인] 정상 자궁내막 4명 |
| 데이터 형식 | [확인] 샘플별 10x 형식 `barcodes/features/matrix.mtx.gz`. filtered/raw 여부 [미확인] | [확인] 샘플별 `*_matrix.tar.gz`. 내부 형식 [미확인] |
| 이용 조건 | GEO 공개 처리 데이터 (raw read는 dbGaP phs002340 통제 접근 — 사용 안 함) | GEO 공개 |
| 세포 주석 | 논문에 주석 방법 기술 (원문 확인 예정). GEO에 세포 주석표 [미확인] | [미확인] |

### 선택 제안: **GSE173682** (이유)

1. 원본 논문이 동료심사를 거쳐 출판되어 있어 QC·주석 방법을 문헌과 대조할 수 있음 (GSE278879는 논문 미확인)
2. whole-cell scRNA-seq → bulk RNA-seq와 측정 대상(세포질 mRNA 포함)이 더 가까움. snRNA-seq는 핵 전사체 위주라 bulk 유래 유전자 세트의 점수가 체계적으로 다를 수 있음
3. 형식이 표준 10x 출력이라 노트북에서 처리하기 쉬움

### 선택 시 감수할 한계

- 자궁내막 환자 5명뿐 → 세포 유형 간 비교는 **기술적(descriptive)** 보고만 가능
- 정상 대조군 없음 → 악성 상피 판별(inferCNV)을 하려면 종양 내 비상피 세포를 참조로 써야 함
- 5명 모두 endometrioid → TCGA 고-stemness군이 serous/CN-high에 몰려 있으면 그 유전자들이 이 데이터의 종양세포를 대표하지 못할 수 있음
- GSE278879를 쓰고 싶으면: 환자 수(7+정상4)는 장점이나 논문 미확인 + snRNA 특성을 한계로 명시해야 함

## 6. NCBI 고지

- GEO·PubMed 조회 결과 사용. NCBI 정책: https://www.ncbi.nlm.nih.gov/home/about/policies/
