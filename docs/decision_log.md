# decision_log.md

| 날짜 | 결정 | 근거 | 상태 |
|---|---|---|---|
| 2026-12-02 | 프로젝트명 ucec-stemness, 폴더 C:\UCEC\ucec-stemness | 연구자 지시 | 확정 |
| 2026-12-02 | 이전 A안 초안(분자아형 × PFS)은 `C:\UCEC\_superseded_draft_20261202`로 이동, 사용 안 함 | 연구자가 새 연구 질문 제시 | 확정 |
| 2026-12-02 | 모든 분석 탐색적, 인과 주장 안 함 | 연구자 지시 | 확정 |
| 2026-12-02 | stemness 고/저 = 분석 집단 중앙값, 최적 cutoff 탐색 안 함 | 연구자 지시 | 확정 |
| 2026-12-02 | 1차 endpoint PFI (CDR 표), 2차 OS·DSS | CDR이 UCEC에 4개 endpoint 모두 권고, TCGA 2013은 PFI 사용 | 제안 — 승인 대기 |
| 2026-12-02 | 단일세포 데이터 GSE173682 | 출판 논문 확인, scRNA(whole-cell), 표준 10x 형식 | 제안 — 승인 대기 |
| 2026-12-02 | DE 방법: A(GDC count + DESeq2) 제안, B(limma-trend) 대안 | cBioPortal 발현은 RSEM 정규화값이라 DESeq2 불가 | 선택 대기 |
| 2026-12-02 | mRNAsi 확보 순서: Xena → Malta Table S1 → 재계산(승인 필요) | 연구자 지시 + GDC 페이지에 점수 파일 없음 확인 | 제안 |
| 2026-12-02 20:11 | 계획 조건부 승인: DE=limma-trend(B안), scRNA=GSE173682(조건부), 1차 endpoint=PFI(cBioPortal PFS와 CDR PFI 대조), R(DE·GSEA)/Python(나머지) | 연구자 승인 | 확정 |
| 2026-12-02 | GSE173682 자궁내막 종양 환자 5명·샘플 5개 확인 → 3명 이상 조건 충족, 대체안 불필요 | GEO 메타데이터 + 행렬 검증 | 확정 |
| 2026-12-02 | 저발현 필터: log2(x+1) ≥ 1 인 샘플이 작은 군 크기 이상인 유전자 유지. NaN 유전자 제거, 음수 → 0 | analysis_plan 5.5 | 확정(사전 고정) |
| 2026-12-02 | 데이터 사이트 접근: 클라우드 작업공간에서 GitHub(cBioPortal datahub)·NCBI FTP만 가능, GDC·Xena 불가 → CDR·순도·mRNAsi는 연구자 수동 다운로드 요청 | 접속 시험 결과 | 진행 중 |
| 2026-12-02 | cBioPortal 임상 529명 중 발현 없는 샘플 2개(TCGA-AP-A0LQ-01, TCGA-EY-A1GJ-01) → 발현·mRNAsi 필요 분석에서 제외 예정 | raw_verification.json | 기록 |
| 2026-12-02 20:31 | 순도 파일을 ABSOLUTE `TCGA_mastercalls.abs_tables_JSedit.fixed.txt`로 대체 | 연구자 결정 (수동 다운로드 파일) | 확정 |
| 2026-12-02 | stemness 점수 = Xena 파일 `RNAss` 행 (mRNAsi 대응, RNA 기반). `EREG.EXPss`는 사용 안 함(탐색 필요 시 별도 승인) | 파일명·행 이름·0–1 범위 확인. Xena 설명문 직접 확인은 못 함 | 확정 |
| 2026-12-02 | **cBioPortal PFS = TCGA-CDR PFI** 로 판정 | 529명 status 529/529 일치, 시간은 일/(365/12) 환산 시 최대 차 0.0025개월. CDR ExtraEndpoints의 PFS와는 status 24명 불일치(cBio 0 vs CDR 1) → 같은 정의 아님 | 확정 |
| 2026-12-02 | 생존값은 CDR 표에서 직접 사용 (cBioPortal 값과 동일함 확인). TCGA-AJ-A3BH는 PFI·OS 시간 결측 → 생존분석 제외 | `results/tables/pfs_cbioportal_vs_cdr.csv` | 확정 |
| 2026-12-02 | 모든 외부 표는 15자리 샘플 ID 정확 일치로만 매칭, 샘플유형 `01`만 사용 (stemness의 정상 22·재발 1, purity 재발 1 제외) | 매칭 검증 | 확정 |
| 2026-12-02 | **RNAss를 mRNAsi로 사용하는 근거 (Malta et al. 2018 STAR Methods 대조)** — 원문 정의: PCBC 다능성 줄기세포(ESC·iPSC) mRNA 발현으로 OCLR 학습 → 새 샘플은 모형 가중치 벡터와 발현 프로필의 **Spearman 상관**으로 점수화 → TCGA PanCancer 전체에서 최솟값을 빼고 최댓값으로 나누는 선형 변환으로 **[0,1]** 매핑. 원문은 mRNAsi를 "RNA-based stemness index", 샘플별 값은 Table S1이라고 기술. 대조 결과: (1) 파일명 `StemnessScores_RNAexp`과 행 이름 `RNAss`가 RNA 발현 기반 점수임과 일치, (2) 10,885 샘플 전체에서 RNAss 최솟값 0·최댓값 1 → 범암종 [0,1] 선형 매핑과 일치, (3) 두 번째 행 `EREG.EXPss`는 원문의 EREG-mRNAsi(후성유전 조절 유전자 기반 RNA 지수)와 대응. **확인되지 않은 것**: 원문 본문·Methods 어디에도 "RNAss"라는 이름이나 Xena 배포본에 대한 언급이 없음 → RNAss = mRNAsi는 **정의·범위 일치에 근거한 판단이며 직접 확인은 안 됨**. 원문은 TCGA 샘플 10,852개를 언급하나 이 파일은 10,885열(비표준 `.1` 접미사 9개 포함) → 수치 차이 원인 미확인. 직접 확인 방법: Malta Table S1의 UCEC 값과 RNAss 대조 (Table S1 미보유) | PubMed Central 원문(PMC5902191) Methods "Stemness Index Derived Using OCLR" | 기록 — 직접 확인은 미완 |
| 2026-12-02 | 분석 대상 집단 고정: 주 527, 생존 525, purity 보정 514, purity 보정 생존 512. 중앙값 기준은 주 분석 527에서 1회 계산 | docs/cohort_definition.md, results/tables/sample_flow.csv | 확정 (PFI 시간 0일 1명 제외는 확인 요청) |
| 2026-12-02 | cBioPortal 병기 열은 UCEC에서 전부 결측 → CDR `clinical_stage`(FIGO) 대분류 사용 제안 | covariate_check.md | 승인 대기 |
| 2026-12-02 | 다변량 Cox 공변량 A안 권장 (df 9, PFI EPV 12.6) | covariate_check.md 4절 | 승인 대기 |
| 2026-12-02 20:42 | 다변량 Cox 공변량 A안 확정 (나이 + FIGO 병기 I–IV + 등급 2범주 + 아형). OS 다변량 탐색적, POLE HR 해석 안 함, 조직형은 민감도만 | 연구자 승인 | 확정 |
| 2026-12-02 20:42 | 병기 = CDR FIGO `clinical_stage` 대분류. FIGO 판 혼재는 한계(L2) | 연구자 승인 | 확정 |
| 2026-12-02 20:42 | TCGA-AX-A3FV(PFI 0일) 제외, TCGA-B5-A0JN(신보조요법) 주 분석 제외 + 포함 민감도 → 주 526 / 생존 524 / 다변량 502 / purity 513 | 연구자 승인, 05_define_cohort.py | 확정 |
| 2026-12-02 | stemness 중앙값 재계산(주 분석 526명) = 0.393967, High/Low 263/263 | cohort_summary.json | 확정 |
| 2026-12-02 20:42 | 실행 위치 = 클라우드 작업공간, Python·R 패키지 설치 승인. 단계마다 C:\UCEC\ucec-stemness로 동기화 | 연구자 승인 | 확정 |
| 2026-12-02 | **scrublet 0.2.3 설치 실패** (의존 패키지 annoy가 Python 3.13용 배포본 없음) → 제외. doublet 탐지는 scanpy 1.13.0 내장 `sc.pp.scrublet`(같은 Scrublet 알고리즘)으로 대체 | 설치 로그 | 확정 (대체) |
| 2026-12-02 | 설치 시 pandas 3.0.5 → 2.3.3으로 조정됨 (의존성 해결 결과). 실제 버전은 env/requirements.txt | env/requirements.txt | 기록 |
| 2026-12-02 | **Hallmark 로드 실패**: msigdbr 26.1.1이 zenodo.org에서 데이터 다운로드 시 HTTP 403 → 대안: conda-forge r-msigdbr 7.5.1(데이터 내장)에서 MSigDB v7.5.1 Hallmark 50세트 추출 (`src/R/00_extract_hallmark_msigdb751.R`, 재실행 md5 동일) | data/raw/genesets/SOURCE.md | 확정 (대안, 한계 L8) |
| 2026-12-02 | **CellTypist 모델 다운로드 실패**: celltypist.cog.sanger.ac.uk 접속 거부(프록시 403) → 계획대로 자동 주석 제외, marker + Regner et al. 2021 원 논문 주석 대조로 진행 (analysis_plan 5.7) | 실행 로그 | 확정 (대안, 한계 L9) |
| 2026-12-02 | stemness 파일 10,885 vs 원문 10,852 샘플 수 차이를 Limitations 후보(L1)로 기록 | limitations_candidates.md | 기록 |
| 2026-12-02 | RQ1 검정: 사전 규칙상 CN-low Shapiro p=0.028 → Kruskal–Wallis + Dunn(BH) 선택 | stage2_results.md | 확정 (규칙 적용) |
| 2026-12-02 | 그림 형식: PNG + PDF (연구자 지침 "PNG와 필요한 경우 PDF/SVG"). 아형 색 고정 (Okabe–Ito): POLE #0072B2, MSI #009E73, CN-low #E69F00, CN-high #CC79A7 | 07_stage2_figures.py | 확정 |
| 2026-12-02 | 동기화 검증: 32개 중 29개 바이트 md5 일치, PNG 3개는 전송 중 재압축으로 바이트만 다르고 픽셀 md5 일치 | logs/sync_stage2_md5.txt | 기록 |
| 2026-12-02 20:55 | 3단계 생존분석 승인 조건: PFI 주 분석(524/502), OS 2차(다변량 탐색적), 민감도 a–e 사전 지정, 아형별 KM 기술적, 인과 해석 금지 | 연구자 승인 | 확정 |
| 2026-12-02 | mRNAsi HR 단위 = 1 SD 증가당, SD 0.0896 (주 분석 526명). 나이 10세당, 순도 0.1당 | 09_stage3_survival.py | 확정 |
| 2026-12-02 | **증식 점수 = Hallmark E2F_TARGETS ∪ G2M_CHECKPOINT 유전자별 z-score 평균** (327개, Entrez 매칭, MKI67 대신). 근거: 단일 유전자보다 잡음에 덜 민감, 세포주기 두 축 반영. mRNAsi와 Spearman ρ 0.68 (먼저 보고), VIF 약 2.1 | proliferation_summary.json | 확정 |
| 2026-12-02 | 선형성: RCS(3 knots, 주 분석 10/50/90 백분위) LRT + martingale 잔차 → 선형 유지 (모든 p ≥ 0.52) | stage3_linearity_rcs.csv | 확정 |
| 2026-12-02 | PH: PFI 다변량 위반 없음. OS 다변량 병기 III 위반(p=0.018) → 대안으로 FIGO 병기 층화 OS 모형 추가 실행(HR 0.97), 결론 동일 | stage3_ph_tests.csv | 확정 (대안 적용) |
| 2026-12-02 | 사후 탐색 추가 (연구자 해석 원칙 검토용, 탐색적으로만 표시): 아형만 보정 / 임상 공변량만 보정 / 아형 내 단변량 HR(사건 ≥ 10인 아형만, POLE 제외) / mRNAsi × 아형 상호작용 LRT | stage3_cox_results.csv (X1–X3) | 기록 |
| 2026-12-02 | 주 결과: PFI 다변량 mRNAsi HR 1.15 (0.92–1.43), p 0.21 — 단변량 1.36 (1.13–1.64)에서 감쇠. 민감도 8개 모형 모두 CI가 1 포함 | stage3_results.md | 기록 |
| 2026-12-02 | 아형별 KM 그림: 범례가 곡선과 겹쳐 제거하고 number-at-risk 행 이름(아형 색)에 사건/n 표기. 검정값은 그림에 넣지 않음 | 10_stage3_figures.py | 확정 |
| 2026-12-02 21:07 | 4단계 승인 조건: 주 DE = ~ 고/저 + 아형(506명), 민감도 = 아형 미보정·연속형(+아형), GSEA preranked(moderated t), 시그니처 상위 N + 비증식판 | 연구자 승인 | 확정 |
| 2026-12-02 | analysis_plan 5.5의 순도 보정 DE 설계(~ purity + group)는 4단계 승인 조건으로 대체되어 수행하지 않음 | 승인 조건 우선 | 기록 |
| 2026-12-02 | DE 사전 기준: 506명(같은 표본으로 세 모형), 저발현 필터 log2(x+1)≥1 표본 ≥253, 16,775개 검정, FDR<0.05 & |log2FC|≥1 (연속형 |log2FC/SD|≥0.5), limma eBayes(trend, robust) | 11_stage4_limma_gsea.R | 확정 |
| 2026-12-02 | 실행 중 수정: 기호·Entrez가 같은 완전 중복 4행(PALM2AKAP2, SNAP47, TMEM8B 등) → 평균 발현 높은 행 1개 유지 (08 증식 점수와 같은 규칙). limma가 중복 행 이름을 ID 열에 넣어 첫 실행 결과가 비었던 문제를 이 수정으로 해결 | stage4_summary.json | 확정 |
| 2026-12-02 | 시그니처 N=50, log2FC 순 (analysis_plan 5.7 사전 지정). **사전 기준 충족 상향 유전자 4개뿐** → 시그니처 4개(TNNT1, CBS, ACTL8, UCHL1)로 저장 | stage4_signature_high_stemness_top50.csv | 기록 — 대안 선택 필요 |
| 2026-12-02 | [사후] 시그니처 대안 B(FDR<0.05 & log2FC>0, t 순 50), C(FDR<0.05 & log2FC≥0.5, log2FC 순 50) 계산·저장. scRNA 단계 전 연구자 선택 필요 | 11b_signature_alternatives.R | 승인 대기 |
| 2026-12-02 | GSEA 증식 관련 세트(E2F, G2M, MITOTIC_SPINDLE, MYC V1/V2) 농축은 mRNAsi–증식 상관(ρ 0.68)으로 예상된 결과로 해석, 새 발견으로 보지 않음 | stage4_results.md 3절 | 확정 |
| 2026-12-02 | 순도 보정 DE 민감도 (~고/저+아형+purity, n=501, purity 결측 5명 제외). 유의 8,777 (주 9,042), 하향 공유 502/639, 탈락 137개도 모두 FDR<0.05 같은 방향, 반대 방향 0, log2FC r 0.98 | 13_purity_de_and_signatures.R, stage5prep_results.md 1절 | 확정 |
| 2026-12-02 | [사후 결정] scRNA 상향 시그니처를 이분형 대신 사전 지정 연속형+아형 모형에서 선정 (FDR<0.05 & log2FC/SD≥0.5, log2FC 순 50). 사유: 이분형 사전 기준 충족 상향 4개뿐 | signature_up_continuous_top50.csv | 확정 (사용자 지시) |
| 2026-12-02 | 증식 제외 목록 = Hallmark E2F_TARGETS ∪ G2M_CHECKPOINT (v7.5.1) ∪ Tirosh 2016 S/G2M (Seurat 5.5.1 cc.genes + cc.genes.updated.2019; zenodo·scanpy 경로 접근 불가로 대체) | tirosh2016_cell_cycle_genes_seurat.csv | 확정 |
| 2026-12-02 | 비증식판 25개 < 30 → 규칙에 따라 C안(비증식 28개, 역시 <30) 대안 보고. [사후] D안(연속형 후보 110개 중 비증식 상위 30) 참고 계산 | 13b_signature_C_with_tirosh.R, signature_up_alt_C_summary.json | 종결 (아래 승인) |
| 2026-12-02 | 하향 소시그니처 GO 분류 (C5 v7.5.1, 배타, 우선순위 섬모 GO:0005929 > 기질·Wnt GO:0062023/0198738/0030111 > 혈관 GO:0001944 > 면역 GO:0006955). 수동 재배정 안 함 → CDHR4, C20orf85(문헌상 섬모)는 미분류 | signature_down_*.csv | 확정 |
| 2026-12-02 | GSE173682 확인: 자궁내막 환자 5·샘플 5·barcode 36,227, 정상 대조 없음, GEO에 세포 주석 없음 (원 논문 GitHub/Zenodo 주석표 유무 미확인). 3명 이상 → GSE278879 대체 불필요 | stage5prep_results.md 3절 | 확정 |
| 2026-12-02 | Patient 6 (GEO: Ovary/Serous/Metastatic, 원 논문: 난소 전이 자궁내막암) 제외 유지 | stage5prep_results.md 3절 | 종결 (아래 승인) |
| 2026-12-02 21:23 | [승인] 상향 비증식 시그니처 = 지시안 25개 확정. 사전 하한 30개 대신 25개 사용 (사용자 결정). 남은 세포주기 유전자 영향은 scRNA에서 G1 세포 한정 재계산으로 확인 | signature_up_continuous_nonprolif.csv | 확정 |
| 2026-12-02 21:23 | [승인] Patient 6 (난소 전이 병소) 제외 확정, scRNA 분석 대상 환자 5명 (GSM5276933–37) | stage5_results.md | 확정 |
| 2026-12-02 21:23 | [승인] scRNA 본 분석: 기술적 분석만, 군 간 검정·세포 단위 p-value 없음, CNV 추론 없음 → 상피를 악성으로 단정 안 함. 세포 유형 점수는 환자 단위 요약 | stage5_results.md | 확정 |
| 2026-12-02 | scRNA QC: 샘플별 3 MAD (log UMI·log 유전자 하한, mt % 상한) + 유전자 200 하한. 원 논문 2 MAD 대신 3 MAD로 완화 (종양 이질성 보존) | 15_scrna_qc_filter.py | 확정 |
| 2026-12-02 | [실행 중 수정] scrublet 자동 임계값이 P1·P3·P5에서 실패 (0.55–0.60, 1–3개 제거) → 정상 작동한 P2·P4 값(0.255, 0.263) 근거로 doublet_score > 0.25 공통 적용. 최종 32,535세포 | stage5_qc_filter_steps.csv | 확정 |
| 2026-12-02 | [실행 중 수정] scrublet batch_key 일괄 실행이 메모리 부족(7.8 GB)으로 종료 → 샘플별 루프로 같은 계산 | 15_scrna_qc_filter.py | 기록 |
| 2026-12-02 | Harmony 적용 (sample 기준): 군집 환자 엔트로피 가중평균 0.51 → 0.82, 단일 환자 군집 6 → 1 | stage5_integration_summary.json | 확정 |
| 2026-12-02 | 세포 유형 주석: Leiden res 1.0 21군집 → canonical marker 9유형. 원 논문 세포별 주석표 미확보로 자체 marker 주석 | stage5_cluster_annotation.csv | 확정 |
| 2026-12-02 | module score: score_genes ctrl_size 50, n_bins 25, seed 0, log 정규화. 세포주기 Tirosh 2016 (cc.genes.updated.2019 기호). 요약 = 환자 × 세포 유형 평균, 20세포 미만 제외 | stage5_module_score_settings.json | 확정 |
| 2026-12-02 | [사후·탐색] 상피 세포를 세포주기 단계(G1 vs S/G2M)로 나눈 환자 평균, 상향 유전자 세포 유형별 검출 비율 추가 (상향 신호 출처 기술용) | 21_scrna_score_figures.py | 기록 |
| 2026-12-02 21:49 | [계획 대비 변경 기록] doublet 처리: 승인 계획 = sc.pp.scrublet 샘플별 + 자동 임계값. 실제 = (1) 일괄 batch_key 실행이 메모리 부족으로 종료 → 샘플별 루프 실행 (계산 동일), (2) 자동 임계값이 P1·P3·P5에서 실패 (0.551/0.547/0.598, 1–3개만 제거) → P2·P4 자동값(0.255/0.263) 근거로 doublet_score > 0.25 공통 적용 (제거 1.0–2.3%). 결과 해석에 미치는 영향은 L25 | 15_scrna_qc_filter.py, stage5_qc_filter_steps.csv | 확정 (사용자 확인) |
| 2026-12-02 | 재현성 검증: 빈 폴더 전체 재실행 → 표 85/85 바이트 동일, 그림 16/16 픽셀 동일, 주요 수치 83/83 일치 | docs/reproducibility_check.md | 확정 |
| 2026-12-02 | [재현성 수정] 02 스크립트에 대화형으로만 추가됐던 365/12 환산 대조 블록 이식 (출력 JSON 기존과 동일). 07·10·12 그림 스크립트에 헬퍼 로더 추가 (단독 실행 그림이 기존과 픽셀 동일). 이전 판은 *_v1_prerepro.py로 보관 | src/python/02, 07, 10, 12 | 확정 |
| 2026-12-04 19:42 | [승인] 그림 스타일을 프로젝트 안 `src/plot_style.py`로 옮김 (에이전트 도구 의존 제거). 그림 스크립트 6개가 이 파일을 불러씀 → 재실행 그림 16/16 기존과 픽셀 동일. 이전 판은 *_v2_prestyle.py로 보관 | src/plot_style.py | 확정 |
| 2026-12-04 | [승인] 원고: 본문 한국어, 영문 제목 병기, 본문 A4 12–15쪽, 유전자·통계·데이터셋 이름은 원어 | reports/manuscript.md | 확정 |
| 2026-12-04 | [승인] Table 1은 p-value 대신 SMD (연속형: 평균차/합동 SD, 범주형: 수준별 이진 SMD, Austin 2009). 범주 백분율 분모는 결측 제외 | src/python/22_table1_smd.py | 확정 |
| 2026-12-04 | [승인] 핵심 메시지 표현: "섬모 상피 프로그램의 감소(섬모 상피 비율 감소 또는 세포당 발현 감소)", 두 가능성 구분 불가를 고찰·한계에 명시 | reports/manuscript.md | 확정 |
| 2026-12-04 | 본문 그림: Fig 1 새로 생성(23), Fig 2 기존 그림, Fig 3 기존 KM·forest를 축소 없이 이어 붙임, Fig 4·5는 결과 표에서 새로 그림(24). Fig 4c(주 모형 vs 순도 보정 log2FC)는 사전 계획 민감도 결과 표시 | src/python/23, 24 | 확정 |
| 2026-12-04 | 원고 수치 대조: 134항목 모두 결과 파일과 일치 (자동 대조 스크립트 25). 대조 중 T/NK S/G2M 비율을 세포 가중 48%로 정정 (stage5_results의 49%는 환자 단순 평균), P2 비증식 S/G2M 점수를 −0.0105로 표기 | reports/manuscript_number_check.csv | 확정 |
| 2026-12-04 | 참고문헌 30개 모두 PubMed 메타데이터(PMID·DOI·저자·권호) 또는 출판사 페이지(fgsea bioRxiv, lifelines JOSS)로 확인. ESGO/ESTRO/ESP 지침의 '분자 분류 위험군 포함' 진술은 초록에 없어 [확인 필요] 표시 | reports/manuscript.md | 확인 필요 1건 |
| 2026-12-04 20:00 | 원고 v2 (사용자 검토 반영): 공변량 A안 서술 정정(생존 결과 분석 전, 결측·공선성·사건 수 점검 후 확정), 섬모 신호 세 가능성(① 섬모 상피 비율 감소 ② 세포당 발현 감소 ③ 저 stemness 종양의 정상 자궁내막 혼입) 반영, 증식 보정 논리 수정(ρ 0.68, VIF 약 2.1 → 효과 분리 불가), 참고문헌 [3]을 Virchows Arch 판(PMID 33604759, 초록에 'prognostic risk groups integrating molecular markers' 확인)으로 교체·IJGC 판 병기, 서론 선행연구 서술 중립화, EPR1 매핑 실패 명시, Fig 3 설명에 OS 병기 층화 행 설명, Fig 4b 라벨 축약·여백, Fig 1b QC 표기 순서 일치. 본문 분량 v1 수준 유지 (17,265 → 17,303자) | reports/manuscript.md, manuscript_v1.md | 확정 |
| 2026-12-04 | Word 변환: pandoc 3.1 + python-docx (src/python/26_build_docx.py), A4·여백 2.5 cm·본문 11 pt 맑은 고딕·줄간격 1.5, 그림 5개 삽입. LibreOffice 렌더 기준 25쪽 (본문 서론~결론 약 2–14쪽) | reports/manuscript_v2.docx | 검토 대기 |
| 2026-12-04 20:52 | 원고 최종판 (사용자 지시): "작성일: 2026-12-04"로 변경, 본문의 프로젝트 파일 경로를 일반 명칭으로 교체(사전 분석 계획서·결정 기록·재현성 점검 기록·수치 대조표), Table 1·2 설명의 "출처: …csv" 삭제, AI 도구 표기 "Anthropic Claude(Claude 데스크톱 앱의 생성형 AI 에이전트)". 소속·교신저자·저장소 [기입 필요]는 사용자가 기입 | reports/manuscript.md (이전 판 manuscript_v2.md) | 확정 |
| 2026-12-04 | 보충 자료 부록: 참고문헌 뒤에 그림 S1–S10·표 S1–S8을 번호 순서대로 수록 (27 스크립트가 결과 표에서 생성). 큰 표(S2 주 모형만, S3 모형별 개수 + 상향 4개·하향 상위 20개, S5 하향은 소시그니처별 요약, S7·S8 요약)는 일부만 싣고 전체는 Supplementary_Tables_full.xlsx(18시트). 부록 제목과 본문 보충 자료 목록 문구 18/18 일치 확인, 본문 인용(Fig. S3, S4, S6–S10, Table S1) 모두 부록에 있음 | reports/supplementary.md, Supplementary_Tables_full.xlsx, src/python/27_supplementary.py | 확정 |
| 2026-12-04 | 수치 대조 재실행: 138/138 일치. Word 변환 시 "[30](해상도 1.0)"처럼 인용 번호 뒤 괄호가 링크로 바뀌어 대괄호가 사라지던 문제(v2 docx의 [10]·[25]·[30]) 수정. 최종 docx LibreOffice 렌더 39쪽: 본문 1–14, 그림 15–19, 표 20–21, 참고문헌 22–25, 부록 그림 26–32, 부록 표 33–39 | reports/manuscript_final.docx, src/python/26_build_docx.py (이전 판 26_build_docx_v2.py) | 검토 대기 |
| 2026-12-11 | 최종 검토 반영 수정본 (사용자 지시 16항목). 필수: 보충 표 S3 연속형 기준 "1 SD당 ≥ 0.5"로 정정(결과 110/1,270개가 이 기준과 일치, 27 스크립트에 자체 점검 추가), 방법 2.3 연속형 기준(1 SD당 \|log2FC\| ≥ 0.5) 명시·순도 보정 DE를 "사전 계획에 있었으나 처음에는 수행하지 않았고 주 모형 확인 후 적합"으로 정정, 단일세포 시그니처 기준 문구, 3.5 첫 문장, 분열 상피 군집(Leiden 20) 347세포 중 319개(91.9%)가 P3(236)·P4(83) 출처임을 결과·한계 2에 추가, 한계 4·6·7 보완(RSEM 정규화값·음수 0 처리, 원 논문 주석과 일대일 대조 못 함, FIGO 1988·1995·2009 판 혼재). 권장: sc.pp.scrublet 명시, 1 SD(0.090), 차이가 확인된 아형 쌍 문구, OS 병기 III PH 위반(p = 0.018)·병기 층화 HR 0.97(0.75–1.27), POLE/p53 인용 정리, 순도 n 목록에 차등발현 501명, 유전자 기호 출처, S1 부호 기준, AI 명시 문구 | reports/manuscript.md (이전 판 manuscript_v3.md) | 확정 |
| 2026-12-11 | 사용자가 Word(manuscript_final.docx, 12-04 21:14 저장)에서 직접 고친 3곳을 manuscript.md에 옮김: 소속(차의과학대학교 생명과학대학 시스템생명과학 전공), 교신저자 줄 삭제, 저장소 위치 https://github.com/jihu-jung/ucec-stemness. 같은 Word 편집에서 '생성형 AI 활용 명시' 제목이 본문 스타일(First Paragraph)로 바뀌어 있었음 → 다시 생성한 docx는 '자료 및 코드 가용성'과 같은 Heading 2 (26 스크립트에 확인 추가). 사용자 Word 판은 manuscript_final_v3.docx로 보관 | reports/manuscript.md, manuscript_final_v3.docx | 확정 |
| 2026-12-11 | 수치 대조 148/148 일치 (v4 추가 10항목). Word 재변환: LibreOffice 렌더 40쪽 (본문 1–14, 그림 15–19, 표 20–21, 자료·AI 명시 22, 참고문헌 23–26, 부록 그림 27–33, 부록 표 34–40). '자료 및 코드 가용성'을 새 쪽에서 시작하도록 변경(AI 명시 끝 2줄이 따로 넘어가던 문제). 본문(서론~결론) 17,259 → 17,893자(+3.7%, 지시된 추가 문장 분량) | reports/manuscript_final.docx | 검토 대기 |
