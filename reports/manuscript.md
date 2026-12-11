# 자궁내막암에서 종양 stemness 지수(mRNAsi)와 분자아형·예후의 연관성 및 stemness 관련 발현 프로그램의 단일세포 수준 분포: TCGA-UCEC와 공개 scRNA-seq 자료를 이용한 탐색적 분석

**Tumor stemness index (mRNAsi) in endometrial carcinoma: associations with molecular subtype and prognosis, and single-cell localization of stemness-associated expression programs — an exploratory analysis of TCGA-UCEC and public scRNA-seq data**

정지후¹

¹ 차의과학대학교 생명과학대학 시스템생명과학 전공

작성일: 2026-12-04

---

## 초록

**배경.** 종양 stemness 지수(mRNA expression-based stemness index, mRNAsi)는 다능성 줄기세포 전사체에서 학습한 탈분화 정도의 지표로, 여러 암종에서 불량한 예후와 연관된다고 보고되었다. 자궁내막암(uterine corpus endometrial carcinoma, UCEC)에서는 mRNAsi와 생존의 연관이 보고되었으나, 분자아형·등급·병기와 같은 강한 예후 인자를 보정한 뒤에도 그 연관이 남는지, 그리고 bulk 수준의 stemness 관련 발현 신호가 어떤 세포에서 오는지는 충분히 다뤄지지 않았다.

**방법.** TCGA-UCEC PanCanAtlas 원발 종양 526명에서 Malta 등의 RNA 기반 stemness 지수(RNAss)를 mRNAsi로 사용하였다. 분자아형별 mRNAsi를 Kruskal–Wallis 검정으로 비교하고(RQ1), TCGA-CDR의 progression-free interval(PFI, 1차 종점)과 overall survival(OS)에 대해 mRNAsi 1 SD당 Cox 모형을 단변량·다변량(나이, FIGO 병기, 등급, 분자아형)으로 적합하였다(RQ2). 고/저 mRNAsi군 간 차등발현을 limma-trend로, 경로 농축을 Hallmark preranked GSEA로 분석하고, 도출한 상향·하향 시그니처를 공개 scRNA-seq 자료(GSE173682, 원발 자궁내막양암 5명, 32,535세포)에서 세포 유형별 module score로 기술하였다(RQ3). 모든 분석은 탐색적이다.

**결과.** mRNAsi는 분자아형에 따라 크게 달랐다(Kruskal–Wallis H = 112.9, p = 2.6×10⁻²⁴, ε² = 0.22). CN-low가 가장 낮고(중앙값 0.333) POLE(0.434)과 CN-high(0.432)가 가장 높았다. 단변량에서 mRNAsi 1 SD 증가는 PFI 위험 증가와 연관되었으나(HR 1.36, 95% CI 1.13–1.64, n = 524, 사건 119), 다변량 모형에서는 HR 1.15(0.92–1.43, n = 502, 사건 113)로 줄었고 신뢰구간이 1을 포함하였다. 사전 지정한 민감도 분석 5개에서도 보정 HR은 1.04–1.15였다. 분자아형 보정 차등발현에서는 하향 유전자(639개)가 상향(4개)보다 훨씬 많았고, Hallmark GSEA에서는 E2F_TARGETS(NES 4.51)·G2M_CHECKPOINT(4.14) 등 증식 관련 세트가 양성, EPITHELIAL_MESENCHYMAL_TRANSITION(−2.85) 등 미세환경 관련 세트가 음성으로 농축되었다. 하향 유전자에는 섬모 관련 유전자(*CDHR4*, *DNAH9*, *DNAI1*)와 기질·Wnt 관련 유전자(*SFRP4*, *WIF1*, *OGN*)가 포함되었고, 종양 순도를 보정해도 방향이 유지되었다. 단일세포 자료에서 상향 시그니처 점수는 분열 중인 상피 세포에 몰려 있었고, G1 세포만으로 다시 계산한 비증식 시그니처는 상피에서 다른 세포 유형과 구분되지 않았다. 섬모 소시그니처는 섬모 상피에, 기질·Wnt 소시그니처는 섬유모세포·평활근 계열에 국한되었다.

**결론.** UCEC에서 mRNAsi는 분자아형과 강하게 연관되고 단변량에서 PFI 악화와 연관되지만, 그 연관은 등급·병기·아형 보정 후 독립적으로 확인되지 않았다. bulk와 단일세포 결과는 mRNAsi가 상피 증식과 섬모 상피 프로그램의 감소를 함께 반영할 가능성을 시사한다. 섬모 신호가 섬모 상피 비율 감소, 세포당 발현 감소, 정상 자궁내막 혼입 차이 중 무엇에서 오는지는 이 자료로 구분할 수 없으며, 단일세포 결과는 자궁내막양암 5명에 한정된다.

**주요어:** endometrial carcinoma, stemness, mRNAsi, TCGA, molecular subtype, single-cell RNA-seq

---

## 1. 서론

자궁내막암은 조직형과 등급에 따라 예후가 크게 다르며, The Cancer Genome Atlas(TCGA) 연구는 유전체 특성에 따라 자궁내막암을 POLE 초돌연변이(POLE), 미세부수체 불안정 고돌연변이(MSI), copy-number low(CN-low), copy-number high(CN-high)의 네 아형으로 분류하였다[1]. 이 분자 분류는 면역조직화학과 POLE 서열분석에 기반한 임상 분류기로 옮겨져 예후 층화에 쓰이고 있고[2], 유럽 진료지침은 분자 표지를 통합한 예후 위험군을 정의한다[3]. 따라서 새로운 분자 지표가 자궁내막암의 예후에 대해 추가 정보를 주는지 평가하려면, 분자아형을 포함한 기존 예후 인자를 함께 고려해야 한다.

종양의 탈분화, 즉 분화된 표현형을 잃고 전구세포·줄기세포와 비슷한 특성을 얻는 현상은 오래전부터 공격적 종양의 특징으로 여겨져 왔다. 저분화 종양에서 배아줄기세포 유사 유전자 발현 신호가 높고 이 신호가 불량한 예후와 연관된다는 보고가 대표적이다[4]. Malta 등은 비형질전환 다능성 줄기세포와 그 분화 자손의 전사체·후성유전체 특성으로 one-class logistic regression(OCLR) 모형을 학습하여, TCGA 종양마다 탈분화 정도를 나타내는 stemness 지수를 제시하였다[5]. 이 중 전사체 기반 지수(mRNAsi, RNAss)는 이후 여러 암종에서 임상 특성·예후와의 연관 분석에 널리 쓰였다. PanCanAtlas 분석은 TCGA 종양의 분자 분류가 주로 기원 세포 유형에 따라 조직되며, stemness 특성 역시 암종을 묶는 축 중 하나라고 보고하였다[6].

자궁내막암에서도 mRNAsi를 이용한 연구가 있다. TCGA 자료에서 mRNAsi가 FIGO 병기, 병리 등급, OS와 관련된다는 보고[7], 고 mRNAsi군의 OS가 짧다는 log-rank 분석[8], 그리고 mRNAsi가 IV기·고등급 종양에서 높다는 보고[9]가 확인된다. 이들 연구는 mRNAsi와 임상병리 특성·생존의 관계, mRNAsi 관련 유전자를 이용한 위험 시그니처나 공발현 네트워크를 다루었다. mRNAsi 자체가 분자아형·등급·병기를 함께 보정한 모형에서도 예후와 연관되는지는 이들 연구의 주된 질문이 아니었다. 분자아형별로 예후가 크게 다르고(특히 POLE은 예후가 좋고 CN-high는 나쁨) mRNAsi가 아형에 따라 다르다면, 단변량 연관의 상당 부분이 아형·등급 구성의 차이로 설명될 수 있다.

또한 bulk 전사체에서 계산한 지수는 종양세포의 상태뿐 아니라 조직을 이루는 세포 구성의 영향을 함께 받는다. mRNAsi가 높은 종양에서 낮게 발현되는 유전자가 종양 상피의 분화 소실을 반영하는지, 아니면 기질·면역 세포 비율의 차이를 반영하는지는 bulk 자료만으로 구분하기 어렵다. 단일세포 RNA-seq(scRNA-seq)은 이 질문에 대한 단서를 줄 수 있다. Regner 등은 원발 자궁내막암과 난소암에서 scRNA-seq과 scATAC-seq을 함께 측정한 자료를 공개하였고[10], 정상 자궁내막 단일세포 지도는 섬모 상피를 독립된 세포 유형으로 기술하였다[11].

이 연구는 공개 자료만을 사용하여 다음 세 가지를 탐색적으로 조사하였다. RQ1, mRNAsi가 UCEC 분자아형에 따라 다른가. RQ2, mRNAsi가 나이·병기·등급·분자아형을 보정한 뒤에도 PFI와 연관되는가. RQ3, 고 stemness 종양에서 달라지는 유전자가 단일세포 수준에서 어떤 세포 유형에서 발현되는가. 모든 분석은 가설 생성을 위한 탐색적 분석이며, 관찰된 연관을 인과 관계로 해석하지 않는다.

## 2. 방법

### 2.1 연구 설계와 자료

연구 설계와 대상자 흐름은 Fig. 1에 요약하였다. 분석 계획(연구 질문, 집단 정의, 종점, 공변량, 주 분석·민감도 분석, 유의 기준)은 자료 분석 전에 사전 분석 계획서로 문서화하였고, 계획과 달라진 결정은 날짜와 함께 결정 기록에 남겼다. 본문에서 [사전]은 사전 지정 분석, [사후]는 결과를 본 뒤 추가한 분석을 뜻한다.

bulk 자료는 cBioPortal[12,13]의 TCGA-UCEC PanCanAtlas 연구(ucec_tcga_pan_can_atlas_2018)에서 RNA-seq 발현(RSEM, batch-normalized), 분자아형, 임상 정보를 내려받았다. 생존 정보는 TCGA Pan-Cancer Clinical Data Resource(TCGA-CDR)를 사용하였다[14]. TCGA-CDR은 암종별 종점 사용 권고를 제시하며[14], 이 연구는 PFI를 1차 종점, OS를 2차 종점으로 정하였다. cBioPortal의 PFS는 TCGA-CDR PFI와 일치함을 확인하였다. mRNAsi는 UCSC Xena[15]에 공개된 Malta 등의 StemnessScores_RNAexp(RNAss)를 사용하였고[5], 종양 순도는 ABSOLUTE 추정값을 사용하였다[16].

단일세포 자료는 GEO GSE173682 중 자궁내막 원발 종양 5개 표본(5명, GSM5276933–GSM5276937, 모두 자궁내막양암)의 Cell Ranger filtered 발현 행렬을 사용하였다[10]. 난소 표본, 난소로 전이된 자궁내막암 1명(Patient 6), scATAC-seq 자료는 사용하지 않았다. 이 자료에는 정상 자궁내막 대조군이 없고, GEO에는 세포별 주석 파일이 제공되지 않았다.

### 2.2 대상자

cBioPortal의 환자당 원발 종양 표본 529개에서 발현값이 없는 2명과 신보조요법 이력이 있는 1명을 제외한 526명을 주 분석 집단으로 하였다[사전]. mRNAsi 중앙값(0.394)으로 고/저 stemness군(각 263명)을 나누었다. 생존 분석 집단은 PFI 시간이 없거나 0인 2명을 제외한 524명(PFI 사건 119, OS 사건 87)이고, 다변량 모형은 공변량 완전 사례 502명(PFI 사건 113, OS 사건 82)에서 적합하였다. RQ1과 차등발현 분석은 분자아형이 알려진 506명을 사용하였다. 순도 보정 분석은 ABSOLUTE 순도가 있는 대상자로 한정하였다(주 분석 513명, 생존 511명, 다변량 497명, 차등발현 501명).

공변량은 생존 결과를 분석하기 전에, 공변량 결측·공선성·사건 수 점검을 거쳐 정한 A안을 사용하였다. 나이는 10세 단위 연속 변수로, FIGO 병기는 TCGA-CDR의 임상 병기를 I–IV기 네 범주로(기준 I기), 등급은 G1–2와 G3·고등급(high grade) 두 범주로, 분자아형은 cBioPortal의 TCGA 아형 네 범주로(기준 CN-low) 넣었다. 병기와 등급을 더 세분하면 범주별 사건 수가 너무 작아지므로 이 구성을 택하였다. 다변량 완전 사례에서 제외된 22명은 분자아형 결측 20명과 나이 결측 2명이었다.

### 2.3 통계 분석

**기저 특성.** 고/저 stemness군의 기저 특성은 기술통계로 제시하고, 군 간 차이는 p-value 대신 표준화 평균차(standardized mean difference, SMD)로 나타냈다[17]. 연속형 변수는 두 군 표준편차의 제곱평균제곱근으로 나눈 평균 차이, 범주형 변수는 수준별 이진 SMD를 계산하였다.

**RQ1.** 사전 규칙에 따라 아형별 정규성(Shapiro–Wilk)과 등분산성(Brown–Forsythe)을 점검한 뒤, CN-low에서 정규성 기준을 만족하지 않아 Kruskal–Wallis 검정과 Dunn 사후검정(Benjamini–Hochberg 보정)을 사용하였다. 효과 크기는 ε²와 아형 간 중앙값 차이(부트스트랩 95% CI)로 제시하였다. 순도의 영향은 순도를 공변량으로 넣은 선형 모형(HC3 표준오차)으로 확인하였다.

**RQ2.** 생존 분석은 Python lifelines[18]를 사용하였다. 고/저군 Kaplan–Meier 곡선과 log-rank 검정을 제시하고, Cox 비례위험 모형에서 mRNAsi를 1 SD(0.090) 단위로 넣었다. 주 모형[사전]은 나이(10세당), FIGO 병기(I–IV), 등급(G1–2 대 G3·고등급), 분자아형(기준 CN-low)을 보정하였다(PFI 사건/모수 12.6). 선형성은 제한 3차 스플라인과의 우도비 검정으로, 비례위험 가정은 scaled Schoenfeld 잔차로 점검하였다. 사전 지정 민감도 분석은 (a) 아형 층화, (b) 종양 순도 추가, (c) 증식 점수(Hallmark E2F_TARGETS ∪ G2M_CHECKPOINT 327개 유전자의 log2 발현 z 점수 평균) 추가, (d) 조직형 추가, (e) 신보조요법 환자 포함이다. 아형만 보정한 모형, 아형을 뺀 임상 공변량 모형, 아형 내 단변량 모형은 [사후]로 추가하였다. OS 다변량 모형은 사건/모수가 9.1로 10에 못 미쳐 탐색적으로만 해석하였다.

**차등발현과 GSEA.** 발현 행렬 20,531행에서 유전자 기호가 없는 행, 결측값이 있는 행(3,017행), 완전히 중복된 행(4행)을 제거하고, batch 보정 자료에 포함된 음수 값(168,626개 원소)은 0으로 바꾸었다. 발현값을 log2(x+1)로 변환하고, 작은 군 크기(253명) 이상의 표본에서 log2 값이 1 이상인 유전자만 남겨 17,497개 중 16,775개를 검정하였다. 입력이 count가 아닌 정규화 값이므로 limma-trend(eBayes, trend = TRUE, robust = TRUE)를 사용하였다[19–21]. 주 모형[사전]은 고/저 mRNAsi군과 분자아형을 포함하였고, 아형 미보정 모형과 연속형 mRNAsi + 아형 모형을 민감도 분석으로 적합하였다[사전]. 유의 기준은 FDR < 0.05이면서 |log2 fold change| ≥ 1로 사전 지정하였다. 연속형 mRNAsi 모형에는 1 SD당 |log2FC| ≥ 0.5를 사전 지정하였다. 주 모형에 ABSOLUTE 순도를 추가한 순도 보정 모형(완전 사례 501명)은 사전 계획서에 있었으나 처음에는 수행하지 않았고, 주 모형 결과를 확인한 뒤 민감도 분석으로 적합하였다. 경로 농축은 주 모형의 moderated t를 순위로 한 fgseaMultilevel[22,23]로 MSigDB Hallmark v7.5.1 50개 세트[24]에서 계산하였다. mRNAsi는 증식 점수와 강하게 상관하므로(Spearman ρ = 0.68), 증식 관련 세트의 농축은 예상된 결과로 보고 새로운 발견으로 해석하지 않았다. 유전자 기호는 TCGA PanCanAtlas 발현 자료의 기호를 그대로 사용하였다(일부는 현재 HGNC 기호와 다름).

**단일세포용 시그니처.** 사전 기준을 충족한 주 모형의 상향 유전자가 4개뿐이어서, 사전 지정한 연속형 mRNAsi + 아형 모형에서 연속형 모형에 사전 지정한 기준(FDR < 0.05, 1 SD당 log2FC ≥ 0.5)을 만족한 110개 중 log2FC 상위 50개를 상향 시그니처로 정하였다[사후 결정]. 비증식판은 이 50개에서 Hallmark E2F_TARGETS·G2M_CHECKPOINT와 Tirosh 등의 세포주기 유전자[25](Seurat cc.genes 목록)를 제외한 25개로 정하였다. 단일세포 자료에서는 Entrez → Ensembl 매핑에 실패한 *EPR1* 1개가 빠져 상향 49개, 비증식 24개를 사용하였다. 비증식판이 사전에 정한 하한(30개)보다 작았으나 연구자 검토 후 25개를 그대로 사용하였다. 하향 시그니처는 주 모형 하향 유전자 639개를 MSigDB v7.5.1 GO 주석으로 섬모(GO:0005929), 기질·Wnt(GO:0062023, GO:0198738, GO:0030111), 혈관(GO:0001944), 면역(GO:0006955) 소시그니처로 배타 분류하였다(우선순위 순서대로).

**단일세포 분석.** scanpy[26]로 분석하였다. 표본별로 log UMI 수와 log 검출 유전자 수가 중앙값 − 3 MAD 미만(검출 유전자 200개 미만 포함)이거나 미토콘드리아 비율이 중앙값 + 3 MAD를 넘는 세포를 제거하였다(scater의 이상치 방식[27]; 원 논문의 2 MAD보다 완화). doublet은 Scrublet[28] 알고리즘의 scanpy 구현(sc.pp.scrublet)을 표본별로 실행하였다. 자동 임계값이 5개 표본 중 3개에서 이봉 분포를 찾지 못해 0.55–0.60으로 설정되었으므로, 자동 임계값이 정상 작동한 2개 표본의 값(0.255, 0.263)을 근거로 doublet 점수 0.25 초과를 모든 표본에서 제거하였다[계획 대비 변경]. 정규화(총 10⁴, log1p), 표본별 고변동 유전자 2,000개, 주성분 30개 뒤 Harmony[29]로 표본 간 배치를 보정하고, Leiden 군집화[30](해상도 1.0) 후 canonical marker 유전자로 세포 유형을 주석하였다. CNV 추론은 하지 않았으므로 상피 세포를 악성으로 단정하지 않았다. 시그니처 점수는 scanpy score_genes(발현 구간 25개, 구간당 대조 유전자 50개)로, 세포주기 단계는 Tirosh 등의 S·G2M 유전자로 계산하였다[25]. 비증식 시그니처는 G1 세포만으로 다시 계산하였다. 환자가 5명이므로 세포 유형별 점수는 환자 단위 평균(세포 20개 이상)으로 요약하고, 군 간 검정이나 세포 단위 p-value는 계산하지 않았다.

**재현성.** 원자료에서 시작하는 전체 파이프라인을 빈 작업 폴더에서 다시 실행하여, 결과 표 85개가 바이트 단위로 같고 주요 수치 83개가 일치함을 확인하였다(재현성 점검 기록).

## 3. 결과

### 3.1 대상자 특성

주 분석 526명의 mRNAsi 중앙값은 0.394(IQR 0.336–0.456)였다(Table 1). 고 stemness군은 저 stemness군보다 G3 비율이 높고(75.3% 대 38.8%, SMD 0.79), CN-low가 적고(12.6% 대 45.5%, SMD −0.77) CN-high가 많았다(45.5% 대 18.6%, SMD 0.60). 장액성 조직형(27.8% 대 13.3%, SMD 0.36)과 종양 순도(SMD 0.43)도 고 stemness군에서 높았고, 나이(SMD 0.28)와 병기(수준별 최대 |SMD| 0.26)의 차이는 상대적으로 작았다. 즉 고 stemness군은 분자아형·등급 구성이 저 stemness군과 크게 달랐다.

### 3.2 분자아형별 mRNAsi (RQ1)

mRNAsi는 아형에 따라 달랐다(n = 506, Kruskal–Wallis H = 112.9, df = 3, p = 2.6×10⁻²⁴, ε² = 0.22; Fig. 2). 중앙값은 CN-low 0.333, MSI 0.392, CN-high 0.432, POLE 0.434였다. CN-high는 CN-low보다 중앙값이 0.099(95% CI 0.075–0.123) 높았고(Dunn BH p = 6.0×10⁻²³), POLE과 CN-high 사이에는 차이가 확인되지 않았다(BH p = 0.91). 차이가 확인된 아형 쌍의 중앙값 차이(0.04–0.10)는 mRNAsi 표준편차(0.090)의 약 0.4–1.1배였다. mRNAsi는 종양 순도와 약한 양의 상관을 보였으나(ρ = 0.25, n = 513), 순도를 보정해도 아형 효과는 거의 변하지 않았다(아형 Wald F 129.8 → 129.4).

### 3.3 mRNAsi와 생존 (RQ2)

중앙값으로 나눈 고/저군의 Kaplan–Meier 곡선은 PFI(log-rank p = 0.064)와 OS(p = 0.057)에서 모두 약하게만 벌어졌다(Fig. 3a, b). 고 stemness군의 PFI 사건은 70/262, 저 stemness군은 49/262였다.

연속형 mRNAsi를 넣은 단변량 Cox 모형에서 1 SD 증가당 PFI HR은 1.36(95% CI 1.13–1.64, p = 0.0013)이었다(Fig. 3c). 다변량과 같은 502명에서 적합해도 단변량 HR은 1.36(1.12–1.65)으로 같아, 보정 후 감소가 표본 차이 때문은 아니었다. 나이·병기·등급·아형을 보정한 주 모형에서 HR은 1.15(0.92–1.43, p = 0.21)로 줄고 신뢰구간이 1을 포함하였다. 같은 모형에서 FIGO III기(HR 2.31, 1.48–3.60)와 IV기(4.89, 2.71–8.81)는 PFI와 뚜렷이 연관되었다. 그 밖의 공변량 HR은 나이 10세당 0.81(0.66–1.00), 등급 G3·고등급 1.27(0.73–2.22), CN-high(CN-low 대비) 1.97(0.98–3.94)이었다. 선형성(스플라인 비선형항 p = 0.91)과 비례위험 가정(mRNAsi Schoenfeld p = 0.85)에서 뚜렷한 위반은 보이지 않았다(Supplementary Fig. S4).

분자아형별 Kaplan–Meier 추정 60개월 무진행 비율(기술적 제시, Supplementary Fig. S3)은 POLE 0.92, CN-low 0.80, MSI 0.77, CN-high 0.47이었다. mRNAsi가 가장 높은 두 아형(POLE과 CN-high)이 예후에서는 양 끝에 있다는 점이 이후 해석의 핵심이다.

사전 지정 민감도 분석에서 보정 HR은 1.04–1.15 범위였고 모두 신뢰구간이 1을 포함하였다: 아형 층화 1.15(0.92–1.43), 순도 추가 1.04(0.82–1.31), 증식 점수 추가 1.11(0.85–1.44), 조직형 추가 1.15(0.92–1.43), 신보조요법 환자 포함 1.14(0.91–1.42). [사후] 분석에서 아형만 보정하면 HR 1.22(0.99–1.52), 아형을 뺀 임상 공변량만 보정하면 1.11(0.90–1.37)이었다. 아형 내 단변량 HR은 MSI 1.30(0.83–2.01), CN-low 1.24(0.72–2.11), CN-high 1.19(0.90–1.57)였고 POLE은 사건이 3건이어서 추정하지 않았다. mRNAsi × 아형 상호작용은 확인되지 않았다(우도비 p = 0.60).

OS에서도 단변량 HR은 1.25(1.00–1.56, p = 0.047)였으나 다변량 HR은 0.96(0.74–1.26)이었다(탐색적, 사건/모수 9.1). OS 다변량 모형에서는 FIGO III기 항이 비례위험 가정을 위반하였으나(Schoenfeld p = 0.018), 병기로 층화한 모형에서도 HR은 0.97(0.75–1.27)이었다.

### 3.4 고 stemness 종양의 bulk 발현 프로그램

분자아형을 보정한 주 모형(n = 506)에서 16,775개 유전자 중 9,042개가 FDR < 0.05였으나, 사전 크기 기준(|log2FC| ≥ 1)을 함께 만족한 유전자는 상향 4개(*TNNT1*, *CBS*, *ACTL8*, *UCHL1*), 하향 639개로 하향 쪽으로 크게 치우쳤다(Fig. 4a). 아형을 보정하지 않으면 상향 108개, 하향 912개였고, 두 모형의 log2FC 상관은 0.94, 방향이 바뀐 유전자는 없었다. 주 모형의 상향 4개는 모두 미보정 모형에서도 유의하였고, 하향 639개 중 567개가 두 모형에 공통이었다. 즉 미보정 모형에서만 보이던 상향 유전자 대부분은 아형 구성 차이와 겹치는 신호였다. 연속형 mRNAsi + 아형 모형에서는 1 SD당 기준으로 상향 110개, 하향 1,270개가 유의하였고, 주 모형과 방향이 바뀐 유전자는 없었다. 하향 상위에는 섬모 관련 유전자(*CDHR4*, *C20orf85*, *DNAH9*, *DNAI1*, *SNTN*), 기질·Wnt 조절 유전자(*SFRP4*, *WIF1*, *OGN*, *GREM2*), 그리고 *EDN3*, *LTF*, *CCL21* 등이 포함되었다.

Hallmark 50개 세트 중 35개가 FDR < 0.05였다(Fig. 4b). 양성 방향으로는 E2F_TARGETS(NES 4.51), MYC_TARGETS_V1(4.50), G2M_CHECKPOINT(4.14), OXIDATIVE_PHOSPHORYLATION(3.76) 등 증식·대사 관련 세트가, 음성 방향으로는 EPITHELIAL_MESENCHYMAL_TRANSITION(−2.85), UV_RESPONSE_DN(−2.36), MYOGENESIS(−2.33), ANGIOGENESIS(−2.25) 등 기질·미세환경 관련 세트가 농축되었다.

하향 신호가 종양 순도 차이로 설명되는지 확인하기 위해 순도를 추가한 모형(n = 501)을 적합하였다(Fig. 4c). 전체 유전자의 log2FC 상관은 0.98이었다. 주 모형 하향 유전자 639개 중 502개가 순도 보정 후에도 같은 기준을 만족하였고, 나머지 137개도 모두 FDR < 0.05에서 같은 방향을 유지하였으며 방향이 바뀐 유전자는 없었다. GO 소시그니처별로 보면 엄격 기준 유지율은 섬모 94%(60/64), 면역 86%(24/28), 기질·Wnt 73%(69/94), 혈관 65%(26/40)였다. 예컨대 *CDHR4*의 log2FC는 −2.23에서 −2.26으로 거의 같았고, *SFRP4*는 −2.25에서 −1.83으로 줄었으나 하향을 유지하였다.

### 3.5 단일세포 수준의 분포 (RQ3)

GSE173682의 자궁내막양암 5명에서 36,227개 바코드 중 표본별 QC 후 33,077개가 남았고, doublet 542개(표본별 1.0–2.3%)를 추가로 제거해 32,535개 세포와 27,247개 유전자가 남았다(Fig. 1b, Supplementary Fig. S6). 모든 표본의 UMI 최솟값이 500 이상이어서 GEO 행렬은 이미 걸러진 상태로 보였고, 제거된 세포의 대부분은 미토콘드리아 비율 기준(표본별 상한 12.4–21.9%)에 의한 것이었다. Harmony 보정으로 군집 내 환자 구성의 균등도(Leiden 해상도 0.5 군집 기준, 정규화 엔트로피 가중 평균)는 0.51에서 0.82로 올랐고, 한 환자가 90% 이상인 군집은 21개 중 6개에서 16개 중 1개로 줄었다(Supplementary Fig. S7). 해상도 1.0의 21개 군집을 marker 유전자로 상피, 섬모 상피, 섬유모세포/기질, 평활근/혈관주위세포, 내피, T/NK, 골수계, B/형질세포, 비만세포의 9개 유형으로 주석하였다(Fig. 5a). 상피 세포는 원 논문이 종양 군집 선별에 사용한 *MUC16*, *WFDC2*를 발현하였다[10](Supplementary Fig. S8). 한 환자에서만 나온 143개 세포의 작은 기질 군집은 marker 발현이 약하고 리보솜 유전자가 높아 저품질 가능성이 있으나, 사전 규칙대로 제거하지 않고 기질로 분류하였다. 세포 유형 구성은 환자마다 크게 달라 상피 비율은 5.6–47.8%, 섬모 상피 비율은 0.4–19.0%였다.

상향 시그니처(49개 유전자 사용) 점수는 세포 유형 단위의 환자 평균에서는 모든 유형이 0 근처였고(환자 평균의 중앙값 −0.018 ~ −0.003; Fig. 5c), 높은 점수는 MKI67·TOP2A를 발현하는 분열 상피 군집(347세포)에 몰려 있었다(군집 평균 0.21). 상피 세포를 세포주기 단계로 나누면, 상향 시그니처의 환자 평균은 G1 세포에서 −0.012 ~ −0.006이었고, S/G2M 세포에서는 4명(P1, P3, P4, P5)이 0.079–0.129, 1명(P2)이 −0.002였다(Fig. 5b). 분열 상피 군집 347세포 중 319개(91.9%)는 P3(236개)와 P4(83개)에서 나왔다. 비증식 시그니처(24개 사용)도 같은 4명의 S/G2M 상피에서 0.032–0.058로 높았고(P2 −0.0105), G1 세포만으로 다시 계산하면 상피의 환자 평균이 −0.010–0.000으로 다른 세포 유형과 구분되지 않았다(Fig. 5d). 비증식 시그니처에 남은 유전자 다수(*MCM10*, *CDCA5*, *OIP5*, *ESCO2* 등)는 분열 상피에서만 22–61%의 세포에서 검출되었고, *ACTL8*, *TERT*, *DUSP9* 등은 어느 세포 유형에서도 검출 비율이 8% 이하여서 출처를 판정할 수 없었다(Supplementary Fig. S9).

하향 소시그니처 중 섬모 소시그니처는 5명 모두에서 섬모 상피에 국한되었다(환자 평균의 중앙값 0.40, 범위 0.32–0.53; 다른 유형은 0 미만; Fig. 5e). 기질·Wnt 소시그니처는 섬유모세포/기질(0.13, 0.03–0.22)과 평활근/혈관주위세포(0.07, 0.03–0.16)에서 높았다(Fig. 5f). 혈관 소시그니처는 기질·평활근·내피 계열에 걸쳐 약하게 분포하였고, 면역 소시그니처는 면역 세포가 아니라 상피(0.09)와 섬유모세포(0.08)에서 높았다(Supplementary Fig. S10).

## 4. 고찰

이 연구에서 UCEC의 mRNAsi는 분자아형과 강하게 연관되었고 단변량에서 PFI 악화와 연관되었으나, 나이·병기·등급·아형을 보정한 뒤에는 독립적인 연관이 확인되지 않았다. 이 결과는 사전 지정한 다섯 가지 민감도 분석에서 일관되었다. bulk 발현 분석과 단일세포 분석은 mRNAsi가 높은 종양이 상피 증식 신호가 높고 섬모 상피 프로그램과 기질 관련 프로그램이 낮은 상태임을 시사하였다.

### 4.1 단변량 연관이 보정 후 줄어든 이유

mRNAsi는 아형에 따라 표준편차의 최대 약 1배 차이가 났고, 고 stemness군은 G3와 CN-high 비율이 높았다(Table 1). 따라서 단변량 HR 1.36의 상당 부분이 등급과 아형 구성의 차이와 겹친다고 볼 수 있다. 실제로 아형만 보정한 [사후] 모형의 HR(1.22)은 단변량과 주 모형 사이에 있었고, 임상 공변량과 아형을 함께 넣으면 1.15로 줄었다. 아형 내 단변량 HR도 1.19–1.30으로 모두 신뢰구간이 1을 포함하였다. 다만 아형 내 사건이 20–65건으로 적어 "아형 안에서 연관이 없다"고 결론 내릴 수는 없다.

특히 주목할 점은 POLE과 CN-high가 mRNAsi 중앙값이 거의 같지만(0.434와 0.432) 예후는 정반대라는 것이다. POLE 종양은 예후가 가장 좋은 반면 CN-high에 대체로 대응하는 p53 이상 아형은 가장 나쁘다[2]. 이 연구에서도 POLE의 PFI 사건은 49명 중 3건이었다. mRNAsi만으로는 두 아형이 구분되지 않아, 이 지수로 층화하면 생물학적으로 다른 종양이 섞인다. 이는 mRNAsi가 분자아형과 독립적인 예후 정보를 거의 더하지 못한다는 이번 결과와 맞는다.

선행 연구들은 TCGA UCEC에서 mRNAsi가 병기·등급·OS와 관련된다고 보고하였다[7–9]. 이번 단변량 결과(PFI HR 1.36, OS HR 1.25)는 이와 같은 방향이다. 차이는 이번 연구가 분자아형을 포함한 다변량 모형을 사전에 지정하고 그 결과를 주 결과로 삼았다는 데 있다. 단변량 연관만으로 mRNAsi의 예후적 가치를 주장하기는 어렵고, 기존 위험 인자를 넘어서는 추가 정보가 있는지는 독립 코호트에서 판별·보정 능력(예: C-index 증가)으로 평가되어야 한다.

### 4.2 mRNAsi가 반영하는 발현 프로그램

Malta 등은 mRNAsi를 탈분화의 지표로 제시하였다[5]. 이번 bulk 분석에서 고 stemness 종양은 증식 세트가 강하게 양성 농축되었고, mRNAsi는 증식 점수와 ρ = 0.68로 상관하였다. 증식 점수를 추가한 모형의 PFI HR은 1.11이었으나, mRNAsi와 증식 점수가 강하게 상관하고(ρ = 0.68, VIF 약 2.1) 다른 공변량을 보정한 HR이 이미 1에 가까워, 이 자료로는 두 변수의 효과를 분리할 수 없다.

아형 보정 후 남은 차등발현 신호가 주로 하향이라는 점도 중요하다. 하향 유전자에는 섬모 구조 유전자와 기질·Wnt 조절 유전자가 많았고, 단일세포 자료에서 이 두 프로그램은 서로 다른 세포에 있었다. 섬모 소시그니처는 섬모 상피에만 국한되어 5명 모두에서 같은 양상을 보였다. 정상 자궁내막에서 섬모 상피는 독립된 세포 유형으로 기술되어 있으므로[11], 고 stemness 종양에서 섬모 프로그램이 낮다는 것은 종양 조직 안의 섬모 상피 구성 요소가 적다는 것과 연결될 수 있다. 이 신호는 종양 순도를 보정해도 거의 그대로였다(유지율 94%).

그러나 이 결과는 **섬모 상피 프로그램의 감소**로 기술하는 것이 정확하며, 가능한 설명은 세 가지이다: ① 종양 상피 중 섬모 상피 비율 감소, ② 섬모 상피의 세포당 섬모 유전자 발현 감소, ③ 저 stemness 종양에 정상 자궁내막이 더 많이 섞임. 이 연구는 CNV 추론을 하지 않았으므로 단일세포 자료의 섬모 상피가 종양세포인지 종양 조직에 섞인 정상 자궁내막인지 구분할 수 없다. 순도 보정 후에도 섬모 신호가 유지된 것은 ③을 일부 약화하지만 배제하지는 못한다. ABSOLUTE 순도는 비종양 세포 전체의 비율을 반영할 뿐 정상 상피의 비율을 따로 추정하지 않기 때문이다. bulk 자료는 세포 비율과 세포당 발현을 분리하지 못한다. 단일세포 자료는 섬모 프로그램이 어느 세포에 있는지는 보여 주지만, 환자가 5명이고 섬모 상피 비율 자체가 0.4–19.0%로 크게 달라 고/저 stemness 비교를 할 수 없으며, 이 5명의 mRNAsi도 알 수 없다. 따라서 "고 stemness 종양에서 상피가 섬모 분화를 잃는다"는 해석은 세 가능성 중 하나로만 제시한다.

기질·Wnt 소시그니처는 섬유모세포·평활근 계열에서 발현되었으므로 조직 구성(기질 비율)과 관련될 가능성이 크다. 순도 보정 후 효과 크기가 다소 줄었지만(유지율 73%) 방향과 유의성은 모두 유지되어, ABSOLUTE 순도만으로는 이 신호가 다 설명되지 않았다. 순도 추정이 기질 세포의 상태 차이까지 반영하지는 못하므로, 기질 세포의 양과 상태 중 무엇이 다른지는 남은 질문이다. 면역 소시그니처는 GO "immune response" 주석을 따랐으나 실제로는 상피·섬유모세포에서 높았으므로, 이를 면역 세포 감소로 해석해서는 안 된다.

상향 시그니처는 분열 중인 상피 세포에 몰려 있었고, 증식 유전자를 뺀 비증식판도 G1 세포만으로 계산하면 상피에서 신호가 거의 남지 않았다. 이는 Hallmark와 Tirosh 목록으로 세포주기 유전자를 제외해도 다른 세포주기 관련 유전자가 남는다는 점과 맞는다. 따라서 이 자료에서 고 stemness 종양의 상향 신호는 상피 증식 상태와 분리되지 않았다.

종합하면, bulk와 단일세포 결과는 mRNAsi가 (1) 상피 증식과 (2) 섬모 상피 프로그램의 감소(섬모 상피 비율 감소, 세포당 발현 감소, 또는 정상 자궁내막 혼입 차이)를 함께 반영할 가능성을 시사한다. 기질 관련 신호는 조직 구성의 영향을 받을 수 있다. 이 해석은 TCGA bulk와 별도 환자의 단일세포 자료를 연결한 것으로, 같은 종양에서 검증한 것은 아니다.

### 4.3 방법론적 고려

중앙값 이분형 비교는 정보 손실이 있어 연속형 1 SD당 HR을 주 지표로 삼았고, 스플라인 검정에서 비선형성의 근거는 없었다. 차등발현은 이분형 주 모형과 연속형 모형의 결과가 같은 방향이었으나, 사전 크기 기준(|log2FC| ≥ 1)은 상향 유전자에 대해 매우 엄격하게 작동하였다. 연속형 모형에서 1 SD당 log2FC ≥ 0.5를 만족한 상향 유전자 110개도 효과 크기가 최대 0.77에 그쳤다. 이 때문에 상향 시그니처는 연속형 모형에서 [사후]로 선정하였다(한계 5).

단일세포 점수는 실제 반복 단위가 환자 5명이므로 환자 단위로 요약하였다. module score는 시그니처 유전자의 검출 비율이 낮으면 범위가 작아지므로, 유전자별 검출 비율(Supplementary Fig. S9)을 함께 제시하였다.

### 4.4 의의와 향후 과제

이 연구의 강점은 분석 계획을 사전에 문서화하고, 예후 연관을 분자아형까지 보정한 모형과 다섯 가지 민감도 분석으로 평가하였으며, 원자료부터 전체 파이프라인을 다시 실행해 결과의 재현성을 확인했다는 점이다. 또한 bulk 수준의 하향 신호를 단일세포 자료로 세포 유형에 연결하여, "stemness 지수가 높다"는 결과가 어떤 조직 상태를 뜻하는지 해석의 단서를 제공하였다. 결과적으로 mRNAsi를 UCEC의 독립 예후 지표로 제시하기보다는, 분자아형·등급과 겹치는 종양 상태(증식, 섬모 상피 프로그램 감소)를 요약하는 지수로 보는 것이 이 자료와 더 잘 맞는다.

향후에는 분자 분류 정보가 있는 독립 코호트에서 mRNAsi의 추가 판별력을 평가하고, CN-high·장액성 종양과 정상 자궁내막을 포함하며 CNV로 종양세포를 판정한 단일세포·공간 전사체 자료에서 섬모 신호의 세 가능성을 구분해야 한다. stemness 지수는 단일세포 자료에도 적용할 수 있으므로[5], 같은 종양 안에서 세포별 지수와 세포 유형·세포주기의 관계를 직접 볼 수도 있다.

## 5. 한계

1. **탐색적 분석, 인과 해석 불가.** 모든 결과는 관찰 자료의 연관이며 가설 생성용이다. 여러 분석을 수행하였고 일부는 [사후]이다.
2. **단일세포 자료의 규모와 일반화.** 단일세포 분석은 원발 자궁내막양암 5명뿐이고 정상 대조군이 없어 기술적 분석에 그쳤다. bulk 고 stemness군의 45.5%(아형이 알려진 대상자 기준)를 차지하는 CN-high, 그리고 장액성 종양에는 일반화할 수 없다. 이 5명의 mRNAsi는 알 수 없어 고/저 stemness 비교를 하지 못하였다. 상향 시그니처의 근거가 된 분열 상피 세포는 주로 2명에게서 나왔다.
3. **섬모 상피 프로그램 감소의 원인 구분 불가.** 섬모 상피 비율 감소, 세포당 발현 감소, 저 stemness 종양의 정상 자궁내막 혼입 증가의 세 가능성을 bulk와 이 단일세포 자료로 구분할 수 없다. CNV 추론을 하지 않아 단일세포 자료의 섬모 상피가 종양세포인지 정상 자궁내막인지도 알 수 없다.
4. **bulk 지수의 세포 구성 의존성.** mRNAsi는 종양 순도와 상관하였고(ρ = 0.25), 기질 관련 하향 신호는 조직 구성의 영향을 받을 수 있다. ABSOLUTE 순도 보정은 기질 세포의 상태 차이까지 보정하지 못한다. 발현 자료가 raw count가 아닌 batch 보정 RSEM 정규화값이어서 count 기반 방법(DESeq2 등)을 쓸 수 없어 limma-trend를 사용하였고, 보정 과정에서 생긴 음수 값은 0으로 바꾸었다.
5. **비증식 시그니처의 불완전성.** 비증식판에 세포주기 관련 유전자가 남았고 크기가 사전 하한(30개)보다 작았다(25개). 상향 시그니처는 사전 지정 이분형 모형이 아닌 연속형 모형에서 [사후]로 선정하였다.
6. **단일세포 처리 결정.** 상피를 악성으로 판정하는 CNV 추론을 하지 않았고, 원 논문의 세포별 주석을 쓰지 못해 marker 기반으로 자체 주석하였다. QC 기준(3 MAD)과 doublet 임계값(0.25)은 연구자가 정했고, Harmony가 환자 특이적 종양 상태를 과보정했을 가능성이 있다. 저UMI 세포에서는 세포주기 단계 판정이 불안정하였다(T/NK 세포의 48%가 S/G2M으로 판정되었으나 MKI67 검출은 1% 이하). 원 논문 세포 유형 목록과의 일대일 대조는 하지 못하였다.
7. **생존 분석의 검정력과 종점.** 다변량 PFI 모형의 사건은 113건(사건/모수 12.6)이고 OS 모형은 9.1로 낮다. 아형 내 분석은 사건이 20–65건이고 POLE은 추정할 수 없었다. TCGA 임상 자료의 추적 기간과 치료 정보는 표준화되어 있지 않다. 병기는 TCGA-CDR 임상 병기를 사용하였으며 FIGO 1988·1995·2009 판이 섞여 있다.
8. **하향 소시그니처 분류의 한계.** GO 기반 배타 분류는 주석 누락의 영향을 받는다(예: 문헌상 섬모 관련인 *CDHR4*, *C20orf85*가 GO 섬모 주석에 없어 미분류). 639개 중 413개가 미분류였다.

## 6. 결론

TCGA-UCEC에서 mRNAsi는 분자아형과 강하게 연관되고 단변량에서 PFI 악화와 연관되지만, 그 연관은 등급·병기·아형 보정 후 독립적으로 확인되지 않았다. bulk 발현과 공개 단일세포 자료는 mRNAsi가 상피 증식과 섬모 상피 프로그램의 감소를 함께 반영할 가능성을 시사하며, 섬모 신호의 원인(섬모 상피 비율 감소, 세포당 발현 감소, 정상 자궁내막 혼입 차이)은 이 자료로 구분할 수 없다. 이 해석은 탐색적이며, 같은 종양에서 stemness 지수와 세포 구성을 함께 측정한 더 큰 단일세포·공간 전사체 자료로 확인되어야 한다.

---

## 그림 설명

**Fig. 1. 연구 설계와 대상자 흐름.** (a) 공개 자료원과 연구 질문별 분석. (b) TCGA-UCEC bulk 자료(왼쪽)와 GSE173682 단일세포 자료(오른쪽)의 대상자·세포 흐름. 모든 수치는 결과 파일에서 직접 읽어 그렸다. QC 제거 수는 낮은 UMI → 낮은 검출 유전자 수 → 높은 미토콘드리아 비율 순서로 점검해 먼저 걸린 기준에 배정하였고, 그림에도 같은 순서로 표기하였다.

**Fig. 2. 분자아형별 mRNAsi.** 분자아형이 알려진 주 분석 대상자 506명. 점은 개별 종양, 상자는 중앙값과 사분위범위. Kruskal–Wallis H = 112.9, p = 2.6×10⁻²⁴, ε² = 0.22; 쌍별 Dunn 검정(Benjamini–Hochberg 보정) 결과는 Supplementary Table S1.

**Fig. 3. mRNAsi와 생존.** (a, b) mRNAsi 중앙값으로 나눈 고/저군의 PFI(a)와 OS(b) Kaplan–Meier 곡선과 위험 노출 수(n = 524). (c) mRNAsi 1 SD당 Cox HR(95% CI). 채운 사각형은 사전 지정 주 모형(나이, FIGO 병기, 등급, 분자아형 보정), 열린 원은 단변량과 민감도 분석, 회색은 [사후] 모형. "Stratified by FIGO stage (OS)" 행은 OS 다변량 모형에서 병기 항의 비례위험 가정 위반(III기 Schoenfeld p = 0.018)에 대한 대안으로, 병기를 층화한 OS 모형(HR 0.97, 0.75–1.27)이며 PFI에는 해당하지 않는다(n.a.). OS 다변량 모형은 사건/모수 9.1로 탐색적이다.

**Fig. 4. 고 stemness 종양의 bulk 발현 프로그램.** (a) 분자아형 보정 limma-trend 주 모형의 volcano plot(n = 506, 16,775개 유전자). 색은 FDR < 0.05이면서 |log2FC| ≥ 1인 유전자(빨강 상향, 파랑 하향). (b) 주 모형 moderated t 순위의 Hallmark preranked GSEA 중 FDR < 0.05인 35개 세트. P는 증식 관련 세트(E2F_TARGETS, G2M_CHECKPOINT, MITOTIC_SPINDLE, MYC_TARGETS_V1·V2). 긴 세트 이름은 줄여 표기(EMT = EPITHELIAL_MESENCHYMAL_TRANSITION, ROS = REACTIVE_OXYGEN_SPECIES, OXIDATIVE PHOSPHORYL. = OXIDATIVE_PHOSPHORYLATION). (c) 주 모형과 순도 보정 모형(n = 501)의 유전자별 log2FC. 점선은 y = x.

**Fig. 5. stemness 관련 시그니처의 단일세포 분포.** GSE173682 원발 자궁내막양암 5명, 32,535세포. (a) Harmony 보정 UMAP과 marker 기반 세포 유형. (b) 상피 세포를 세포주기 단계(G1 대 S/G2M)로 나눈 상향 시그니처의 환자 평균. (c–f) 세포 유형별 시그니처 점수의 환자 평균(점, 세포 20개 이상)과 환자 평균의 중앙값(검은 막대). (d)는 비증식 시그니처를 G1 세포만으로 다시 계산한 값. 세포 단위 검정은 하지 않았다.

**보충 그림 (Supplementary Figures; 부록 수록).** S1 아형별 mRNAsi 분포 점검; S2 mRNAsi와 종양 순도; S3 아형별 Kaplan–Meier 곡선(기술적 제시); S4 생존 모형 진단(martingale·Schoenfeld 잔차); S5 상위 차등발현 유전자 heatmap; S6 단일세포 QC 지표 분포와 표본별 임계값; S7 Harmony 보정 전후 UMAP; S8 세포 유형 marker dot plot; S9 상향 시그니처 유전자의 세포 유형별 검출 비율; S10 단일세포 시그니처 점수 전체(혈관·면역 소시그니처 포함).

## 표

**Table 1. 고/저 stemness군의 기저 특성 (주 분석 526명).** 범주형 백분율은 해당 변수 결측을 뺀 분모 기준. p-value 대신 SMD를 제시한다.

| 변수 | 수준 | 전체 | 저 stemness | 고 stemness | SMD |
|---|---|---|---|---|---|
| n | | 526 | 263 | 263 | |
| mRNAsi | 중앙값 (IQR) | 0.394 (0.336–0.456) | 0.336 (0.296–0.364) | 0.456 (0.422–0.500) | 2.63 |
| 나이 (세) | 중앙값 (IQR) | 64.0 (57.0–71.0) | 61.0 (55.0–70.0) | 65.0 (58.2–72.0) | 0.28 |
| ABSOLUTE 순도 | 중앙값 (IQR) | 0.760 (0.640–0.850) | 0.725 (0.600–0.818) | 0.800 (0.675–0.880) | 0.43 |
| 분자아형 | POLE | 49 (9.7%) | 16 (6.3%) | 33 (13.0%) | 0.23 |
| | MSI | 148 (29.2%) | 75 (29.6%) | 73 (28.9%) | −0.02 |
| | CN-low | 147 (29.1%) | 115 (45.5%) | 32 (12.6%) | −0.77 |
| | CN-high | 162 (32.0%) | 47 (18.6%) | 115 (45.5%) | 0.60 |
| | 결측 | 20 | 10 | 10 | |
| 조직형 | Endometrioid | 397 (75.5%) | 221 (84.0%) | 176 (66.9%) | −0.41 |
| | Serous | 108 (20.5%) | 35 (13.3%) | 73 (27.8%) | 0.36 |
| | Mixed | 21 (4.0%) | 7 (2.7%) | 14 (5.3%) | 0.14 |
| FIGO 병기 | I | 327 (62.2%) | 180 (68.4%) | 147 (55.9%) | −0.26 |
| | II | 50 (9.5%) | 21 (8.0%) | 29 (11.0%) | 0.10 |
| | III | 121 (23.0%) | 54 (20.5%) | 67 (25.5%) | 0.12 |
| | IV | 28 (5.3%) | 8 (3.0%) | 20 (7.6%) | 0.20 |
| 등급 | G1 | 97 (18.4%) | 83 (31.6%) | 14 (5.3%) | −0.72 |
| | G2 | 118 (22.4%) | 75 (28.5%) | 43 (16.3%) | −0.29 |
| | G3 | 300 (57.0%) | 102 (38.8%) | 198 (75.3%) | 0.79 |
| | High Grade | 11 (2.1%) | 3 (1.1%) | 8 (3.0%) | 0.13 |

결측: 나이 3명(저 2, 고 1), ABSOLUTE 순도 13명(저 9, 고 4). mRNAsi의 SMD는 군 정의에 따른 것으로 해석하지 않는다.

**Table 2. mRNAsi 1 SD당 Cox 모형 요약.**

| 모형 | 구분 | PFI n (사건) | PFI HR (95% CI) | OS n (사건) | OS HR (95% CI) |
|---|---|---|---|---|---|
| 단변량 | 사전 | 524 (119) | 1.36 (1.13–1.64) | 524 (87) | 1.25 (1.00–1.56) |
| 다변량 (나이, 병기, 등급, 아형) | 사전, 주 모형 | 502 (113) | 1.15 (0.92–1.43) | 502 (82) | 0.96 (0.74–1.26) |
| a 아형 층화 | 사전 | 502 (113) | 1.15 (0.92–1.43) | 502 (82) | 0.96 (0.74–1.25) |
| b + 종양 순도 | 사전 | 497 (113) | 1.04 (0.82–1.31) | 497 (81) | 0.88 (0.67–1.16) |
| c + 증식 점수 | 사전 | 502 (113) | 1.11 (0.85–1.44) | 502 (82) | 0.92 (0.68–1.26) |
| d + 조직형 | 사전 | 502 (113) | 1.15 (0.92–1.43) | 502 (82) | 0.96 (0.74–1.25) |
| e 신보조요법 환자 포함 | 사전 | 503 (113) | 1.14 (0.91–1.42) | 503 (82) | 0.94 (0.73–1.23) |
| 아형만 보정 | 사후 | 502 (113) | 1.22 (0.99–1.52) | 502 (82) | 1.07 (0.83–1.38) |
| 임상 공변량만 (아형 제외) | 사후 | 502 (113) | 1.11 (0.90–1.37) | 502 (82) | 0.91 (0.71–1.17) |

OS 다변량 모형은 사건/모수 9.1로 탐색적이다.

**보충 표 (Supplementary Tables; 부록 수록).** S1 아형별 mRNAsi 기술통계와 쌍별 비교; S2 Cox 모형 전체 계수; S3 차등발현 전체 결과(주 모형, 민감도 모형, 순도 보정 모형); S4 Hallmark GSEA 전체 결과; S5 상향·하향 시그니처 유전자 목록과 매핑; S6 단일세포 QC 단계별 제거 수; S7 군집 주석 근거와 세포 유형 구성; S8 환자 × 세포 유형 시그니처 점수.

## 자료 및 코드 가용성

사용한 자료는 모두 공개 자료이다: cBioPortal TCGA-UCEC PanCanAtlas(ucec_tcga_pan_can_atlas_2018), TCGA-CDR(TCGA-CDR-SupplementalTableS1.xlsx), UCSC Xena StemnessScores_RNAexp, ABSOLUTE 순도(TCGA_mastercalls.abs_tables_JSedit.fixed.txt), GEO GSE173682, MSigDB v7.5.1(r-msigdbr 7.5.1 패키지 내장 자료). 원자료의 md5 체크섬, 분석 코드(Python 3.13, R 4.5.3), 패키지 버전, 결과 표와 그림 생성 스크립트, 재현성 검증 기록은 https://github.com/jihu-jung/ucec-stemness 에 공개되어 있다.

## 생성형 AI 활용 명시

이 연구의 자료 수집 스크립트 작성, 분석 코드 작성과 실행, 그림 생성, 문헌 서지 확인, 원고 초안 작성과 원고 검토(수정 제안)에 Anthropic Claude(Claude 데스크톱 앱의 생성형 AI 에이전트)를 사용하였다. 연구 질문, 분석 계획, 공변량·종점·시그니처 선택, 계획 변경은 모두 저자가 검토하고 승인하였으며, 모든 수치는 분석 결과 파일과 대조하였다(수치 대조표). 참고문헌은 PubMed PMID 또는 DOI로 존재와 서지를 확인하였다. 검토 의견의 반영 여부는 저자가 판단하였다. 최종 내용에 대한 책임은 저자에게 있다.

## 참고문헌

1. Cancer Genome Atlas Research Network. Integrated genomic characterization of endometrial carcinoma. Nature. 2013;497(7447):67-73. doi:10.1038/nature12113. PMID: 23636398.
2. Talhouk A, McConechy MK, Leung S, et al. Confirmation of ProMisE: A simple, genomics-based clinical classifier for endometrial cancer. Cancer. 2017;123(5):802-813. doi:10.1002/cncr.30496. PMID: 28061006.
3. Concin N, Creutzberg CL, Vergote I, et al. ESGO/ESTRO/ESP guidelines for the management of patients with endometrial carcinoma. Virchows Arch. 2021;478(2):153-190. doi:10.1007/s00428-020-03007-z. PMID: 33604759. (동시 게재: Int J Gynecol Cancer. 2021;31(1):12-39. doi:10.1136/ijgc-2020-002230. PMID: 33397713.)
4. Ben-Porath I, Thomson MW, Carey VJ, et al. An embryonic stem cell-like gene expression signature in poorly differentiated aggressive human tumors. Nat Genet. 2008;40(5):499-507. doi:10.1038/ng.127. PMID: 18443585.
5. Malta TM, Sokolov A, Gentles AJ, et al. Machine learning identifies stemness features associated with oncogenic dedifferentiation. Cell. 2018;173(2):338-354.e15. doi:10.1016/j.cell.2018.03.034. PMID: 29625051.
6. Hoadley KA, Yau C, Hinoue T, et al. Cell-of-origin patterns dominate the molecular classification of 10,000 tumors from 33 types of cancer. Cell. 2018;173(2):291-304.e6. doi:10.1016/j.cell.2018.03.022. PMID: 29625048.
7. Xu H, Zou R, Liu J, Zhu L. A risk signature with nine stemness index-associated genes for predicting survival of patients with uterine corpus endometrial carcinoma. J Oncol. 2021;2021:6653247. doi:10.1155/2021/6653247. PMID: 33747079.
8. Zheng J, Zhang YW, Pan ZF. [Dysregulation of MAD2L1/CAMK2A/PTTG1 gene cluster maintains the stemness characteristics of uterine corpus endometrial carcinoma]. Zhongguo Yi Xue Ke Xue Yuan Xue Bao. 2021;43(5):685-695. doi:10.3881/j.issn.1000-503X.13271. PMID: 34728029. (중국어 논문, 영문 초록 기준으로 인용)
9. Liu Y, Chen P, Li M, et al. Comprehensive analysis of the control of cancer stem cell characteristics in endometrial cancer by network analysis. Comput Math Methods Med. 2021;2021:6653295. doi:10.1155/2021/6653295. PMID: 33859719.
10. Regner MJ, Wisniewska K, Garcia-Recio S, et al. A multi-omic single-cell landscape of human gynecologic malignancies. Mol Cell. 2021;81(23):4924-4941.e10. doi:10.1016/j.molcel.2021.10.013. PMID: 34739872.
11. Wang W, Vilella F, Alama P, et al. Single-cell transcriptomic atlas of the human endometrium during the menstrual cycle. Nat Med. 2020;26(10):1644-1653. doi:10.1038/s41591-020-1040-z. PMID: 32929266.
12. Cerami E, Gao J, Dogrusoz U, et al. The cBio cancer genomics portal: an open platform for exploring multidimensional cancer genomics data. Cancer Discov. 2012;2(5):401-404. doi:10.1158/2159-8290.CD-12-0095. PMID: 22588877.
13. Gao J, Aksoy BA, Dogrusoz U, et al. Integrative analysis of complex cancer genomics and clinical profiles using the cBioPortal. Sci Signal. 2013;6(269):pl1. doi:10.1126/scisignal.2004088. PMID: 23550210.
14. Liu J, Lichtenberg T, Hoadley KA, et al. An integrated TCGA pan-cancer clinical data resource to drive high-quality survival outcome analytics. Cell. 2018;173(2):400-416.e11. doi:10.1016/j.cell.2018.02.052. PMID: 29625055.
15. Goldman MJ, Craft B, Hastie M, et al. Visualizing and interpreting cancer genomics data via the Xena platform. Nat Biotechnol. 2020;38(6):675-678. doi:10.1038/s41587-020-0546-8. PMID: 32444850.
16. Carter SL, Cibulskis K, Helman E, et al. Absolute quantification of somatic DNA alterations in human cancer. Nat Biotechnol. 2012;30(5):413-421. doi:10.1038/nbt.2203. PMID: 22544022.
17. Austin PC. Balance diagnostics for comparing the distribution of baseline covariates between treatment groups in propensity-score matched samples. Stat Med. 2009;28(25):3083-3107. doi:10.1002/sim.3697. PMID: 19757444.
18. Davidson-Pilon C. lifelines: survival analysis in Python. J Open Source Softw. 2019;4(40):1317. doi:10.21105/joss.01317.
19. Ritchie ME, Phipson B, Wu D, et al. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Res. 2015;43(7):e47. doi:10.1093/nar/gkv007. PMID: 25605792.
20. Law CW, Chen Y, Shi W, Smyth GK. voom: precision weights unlock linear model analysis tools for RNA-seq read counts. Genome Biol. 2014;15(2):R29. doi:10.1186/gb-2014-15-2-r29. PMID: 24485249.
21. Phipson B, Lee S, Majewski IJ, Alexander WS, Smyth GK. Robust hyperparameter estimation protects against hypervariable genes and improves power to detect differential expression. Ann Appl Stat. 2016;10(2):946-963. doi:10.1214/16-AOAS920. PMID: 28367255.
22. Korotkevich G, Sukhov V, Budin N, Shpak B, Artyomov MN, Sergushichev A. Fast gene set enrichment analysis. bioRxiv. 2021 (version posted February 1, 2021). doi:10.1101/060012.
23. Subramanian A, Tamayo P, Mootha VK, et al. Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles. Proc Natl Acad Sci U S A. 2005;102(43):15545-15550. doi:10.1073/pnas.0506580102. PMID: 16199517.
24. Liberzon A, Birger C, Thorvaldsdóttir H, Ghandi M, Mesirov JP, Tamayo P. The Molecular Signatures Database (MSigDB) hallmark gene set collection. Cell Syst. 2015;1(6):417-425. doi:10.1016/j.cels.2015.12.004. PMID: 26771021.
25. Tirosh I, Izar B, Prakadan SM, et al. Dissecting the multicellular ecosystem of metastatic melanoma by single-cell RNA-seq. Science. 2016;352(6282):189-196. doi:10.1126/science.aad0501. PMID: 27124452.
26. Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene expression data analysis. Genome Biol. 2018;19(1):15. doi:10.1186/s13059-017-1382-0. PMID: 29409532.
27. McCarthy DJ, Campbell KR, Lun ATL, Wills QF. Scater: pre-processing, quality control, normalization and visualization of single-cell RNA-seq data in R. Bioinformatics. 2017;33(8):1179-1186. doi:10.1093/bioinformatics/btw777. PMID: 28088763.
28. Wolock SL, Lopez R, Klein AM. Scrublet: computational identification of cell doublets in single-cell transcriptomic data. Cell Syst. 2019;8(4):281-291.e9. doi:10.1016/j.cels.2018.11.005. PMID: 30954476.
29. Korsunsky I, Millard N, Fan J, et al. Fast, sensitive and accurate integration of single-cell data with Harmony. Nat Methods. 2019;16(12):1289-1296. doi:10.1038/s41592-019-0619-0. PMID: 31740819.
30. Traag VA, Waltman L, van Eck NJ. From Louvain to Leiden: guaranteeing well-connected communities. Sci Rep. 2019;9(1):5233. doi:10.1038/s41598-019-41695-z. PMID: 30914743.
