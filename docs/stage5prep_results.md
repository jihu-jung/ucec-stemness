# scRNA 전 준비 결과 (2026-12-02 21:17 승인 조건) — scRNA 본 분석 전 승인 대기

- 탐색적 분석, 인과 해석 안 함. [사후] = 사후 결정·탐색
- 코드: `src/R/13_purity_de_and_signatures.R` → `src/R/13b_signature_C_with_tirosh.R`, 검증 `tests/test_stage5prep.py` (4/4 통과)

## 1. 순도 보정 DE 민감도 (사전 계획 5.5 복원)
- 설계: ~ 고/저 + 아형 + purity (ABSOLUTE), limma-trend robust, 11과 같은 16,775 유전자·같은 전처리
- 완전 사례 **n = 501** (주 모형 506명 중 purity 결측 5명 제외)

| | 주 모형 (n=506) | 순도 보정 (n=501) |
|---|---|---|
| FDR < 0.05 | 9,042 | 8,777 |
| 유의 상향 (FDR<0.05 & log2FC≥1) | 4 | 9 |
| 유의 하향 (FDR<0.05 & log2FC≤−1) | 639 | 548 |
- 겹침: 상향 4개 모두 유지, 하향 **502개 공유**. 주 모형 하향 중 137개는 순도 보정 후 |log2FC| ≥ 1에서 빠지지만 **137개 모두 FDR < 0.05, 같은 방향** 유지. 순도 보정에서 새로 유의 51개, 방향 반대 0개
- log2FC 상관: 전체 r = 0.98, 주 모형 유의 유전자 r = 0.94. 주 모형 하향 유전자의 log2FC 비(순도/주) 중앙값 0.95
- 소시그니처별 유지 (엄격 = 순도 보정 후에도 FDR<0.05 & log2FC≤−1 / 느슨 = FDR<0.05 같은 방향)

| 소시그니처 | n | 엄격 유지 | 느슨 유지 | 주 log2FC 중앙값 | 순도 보정 log2FC 중앙값 |
|---|---|---|---|---|---|
| 섬모 | 64 | 60 (94%) | 64 | −1.20 | −1.22 |
| 기질·Wnt | 94 | 69 (73%) | 94 | −1.17 | −1.11 |
| 혈관 | 40 | 26 (65%) | 40 | −1.15 | −1.09 |
| 면역 | 28 | 24 (86%) | 28 | −1.24 | −1.18 |
| 미분류 | 413 | 323 (78%) | 413 | −1.17 | −1.12 |
- 지정 유전자 (순도 보정 log2FC, 모두 FDR<0.05 하향 유지): 기질·Wnt *SFRP4* −2.25→−1.83, *OGN* −1.82→−1.53, *WIF1* −1.78→−1.97 / 섬모 *DNAH9* −1.79→−1.84, *DNAI1* −1.78→−1.81, *SNTN* −1.89→−1.94 / GO 미분류 *CDHR4* −2.23→−2.26, *C20orf85* −2.37→−2.41, *GREM2* −2.01→−2.08, *EDN3* −2.56→−2.76 / 면역 *LTF* −2.11→−1.99, *CCL21* −1.81→−1.34
- 해석: 섬모 유전자는 순도 보정에 거의 영향받지 않음 (상피 내부 차이와 맞는 방향). 기질·혈관 유전자는 효과가 다소 줄지만(유지율 65–73%) 방향·유의성은 모두 유지 → 순도만으로 설명되지 않음. 세포 유형 출처는 scRNA로 확인 필요
- 표: `results/tables/stage5prep_de_sens_purity_adjusted.csv`, `stage5prep_named_down_genes_purity.csv`

## 2. scRNA 시그니처
### 2a. 상향 시그니처 (`signature_up_continuous_top50.csv`)
- [사후 결정] 고/저 이분형 대신 **사전 지정된 연속형+아형 모형** 사용. 기준(FDR<0.05 & log2FC/SD≥0.5)은 사전 지정 그대로
- 후보 110개 → log2FC 순 상위 50 (log2FC/SD 0.56–0.77). 4단계 C안과 40개 겹침
### 2b. 비증식판 — **30개 미만 → 승인 대기**
- 제외 목록: Hallmark E2F_TARGETS ∪ G2M_CHECKPOINT (v7.5.1) ∪ Tirosh 2016 S 43 + G2M 54 (Seurat 5.5.1 `cc.genes`·`cc.genes.updated.2019`, 문서상 출처 doi:10.1126/science.aad0501; 103 기호 중 100개 Entrez 매핑, 미매핑 MLF1IP·FAM64A·HN1은 기호로도 대조)
- 50개 중 Hallmark 20, Tirosh 16, 합집합 25 제외 → **비증식판 25개** (`signature_up_continuous_nonprolif.csv`)
- 규칙에 따른 대안 보고 (`signature_up_alt_C_*`, `signature_up_alt_C_summary.json`)

| 안 | 상위 50 | 제외 (Hallmark/Tirosh/합) | 비증식판 |
|---|---|---|---|
| 2a 연속형 (지시안) | 50 | 20 / 16 / 25 | **25** |
| C (4단계 이분형, log2FC≥0.5) | 50 | 19 / 13 / 22 | **28** |
| [사후] D (연속형 후보 110개 전체에서 비증식 상위 30) | – | – | 30 (110개 중 비증식 46) |
- **두 안 모두 30개 미만.** D는 30개를 채우지만 새로 들어오는 5개가 *ASPM*, *FOXM1*, *NCAPG*, *CKMT1B*, *NCAPH*로 대부분 세포주기 유전자
- 핵심 한계: Hallmark+Tirosh 목록에 없는 세포주기 유전자(*MCM10*, *CDCA5*, *OIP5*, *ESCO2*, *NEIL3*, *MND1*, *GSG2/HASPIN* 등)가 비증식판에 남음 → "비증식판"은 완전한 비증식 시그니처가 아님
- 비증식판에 남는 비세포주기 성격 유전자 예: *ACTL8*, *TNNT1*, *DHRS2*, *TERT*, *GLDC*, *DUSP9*, *NMU*, *CBS*, *CKMT1A*, *MT1A*, *KLRG2*

### 2c. 하향 소시그니처 (주 모형 하향 639개, `signature_down_*.csv`)
- 분류 기준: MSigDB v7.5.1 C5 GO, 배타 배정 우선순위 섬모 > 기질·Wnt > 혈관 > 면역
  - 섬모 GO:0005929 (cilium) — 64개
  - 기질·Wnt GO:0062023 (collagen-containing ECM) ∪ GO:0198738 (cell-cell signaling by wnt) ∪ GO:0030111 (regulation of Wnt signaling) — 94개
  - 혈관 GO:0001944 (vasculature development) — 40개
  - 면역 GO:0006955 (immune response) — 28개
  - 미분류 413개. 2개 이상 범주에 걸린 유전자 26개(우선순위로 배정)
- 주의: *CDHR4*, *C20orf85*는 문헌상 섬모 관련으로 알려져 있으나 v7.5.1 GO:0005929 주석에 없어 미분류로 남음 (GO 기준을 그대로 적용, 수동 재배정 안 함)
### 2d. 매핑 (Entrez → Ensembl → GSE173682 features 33,538개)
- 상향 50: Ensembl 매칭 49, 실패 1 (*EPR1*, Entrez 8475 — msigdbr 표에 없음)
- 하향 639: Ensembl 매칭 628, 기호 대체 매칭 1, 실패 10 (모두 미분류: *NAPSB*, *ANXA8L2*, *C12orf63*, *ZNF826*, *C5orf23*, *CXorf30*, *MMP23A*, *FLJ13197*, *COL6A4P2*, *C21orf128*)
- 옛 기호 → 현재 기호 확인 예: *ORC1L*→*ORC1*, *C1orf135*→*AUNIP*, *GSG2*→*HASPIN*, *FAM64A*→*PIMREG*, *SGOL1*→*SGO1*
- 각 시그니처 파일에 `ensembl_scrna`, `symbol_current`, `mapping_status` 열 포함

## 3. scRNA 데이터 확인 — GSE173682 (승인 조건 2)
| 항목 | 결과 |
|---|---|
| 자궁내막암 샘플 | **환자 5명, 샘플 5개** (Patient 1–5, 모두 endometrioid, 원발, GEO tumor_site=Endometrium) |
| 세포 수 | 5,697 / 7,963 / 6,054 / 8,110 / 8,403 = **36,227 barcode** (QC 전) |
| 데이터 형식 | 10x Cell Ranger MatrixMarket (정수 UMI), barcodes, features 33,538개 (Ensembl ID + 기호, Gene Expression). 원 논문 Methods에 "filtered feature-barcode matrix"를 Seurat 입력으로 사용했다고 기술 → GEO 행렬은 Cell Ranger filtered 행렬로 판단 (barcode 수와도 일치) |
| 정상 대조군 | **없음** |
| 원 논문 세포 주석 | GEO에 세포별 주석 파일 **없음** (RAW.tar에 행렬만). 원 논문은 코드를 GitHub `RegnerM2015/scENDO_scOVAR_2020`·Zenodo 10.5281/zenodo.5546110에 공개했다고 기술. 저장소 안에 세포별 주석 표가 있는지는 **확인하지 못함** (GitHub API 접근 차단). 원 논문 QC: 샘플별 MAD 기준(UMI·유전자 수 하한, 미토콘드리아 비율 상한 2 MAD) + DoubletDecon·DoubletFinder 둘 다 doublet인 세포 제거, 주석은 SingleR 계열(Aran et al. 2019)·marker·inferCNV |
| 환자 3명 이상 조건 | 충족 → GSE278879 대체 불필요 |
- 참고: 원 논문은 Patient 6을 "난소로 전이된 자궁내막암"으로 기술하나, GEO 메타데이터는 tumor_site=Ovary, histology=Serous, Metastatic → 원발 자궁내막 조건이 아니어서 제외 상태 유지. 포함 여부는 연구자 판단 사항
- 원문 확인 범위: PubMed Central 전문(PMC8642316)을 키워드(데이터 공개, 주석, QC, doublet, Cell Ranger)로 검색해 해당 부분만 읽음. 전문 전체를 읽지는 않음

## 4. 승인 요청 사항
1. 상향 비증식 시그니처 선택: 2a 연속형 25개 / C안 28개 / D안 30개 (모두 세포주기 유전자 일부 잔존)
2. Patient 6(난소 전이 자궁내막암) 제외 유지 여부
3. scRNA 본 분석(QC·주석·module score) 진행 승인. 세포 주석은 원 논문 주석표를 얻지 못했으므로 marker + 원 논문 기술 대조 방식
