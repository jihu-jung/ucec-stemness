# limitations_candidates.md — Limitations 후보 (누적 기록)

| # | 항목 | 내용 | 근거 파일 | 기록일 |
|---|---|---|---|---|
| L1 | stemness 파일 샘플 수 | Xena `StemnessScores_RNAexp_20170127.2.tsv.gz`는 10,885열(비표준 `.1` 접미사 9개 포함). Malta et al. 2018 본문은 TCGA 샘플 10,852개 언급 → 차이 원인 미확인. RNAss = mRNAsi 대응은 정의·범위 일치에 근거한 판단이며 Table S1과 직접 대조하지 않음 | decision_log.md, data/raw/tcga/stemness_mrnasi/SOURCE.md | 2026-12-02 |
| L2 | FIGO 판 혼재 | CDR `clinical_stage`가 FIGO 1988·1995·2009 판 혼재 (cBioPortal `AJCC_STAGING_EDITION`: 2009 276, 1988 153, 1995 26, 결측 72). 대분류 I–IV로 묶었으나 판별 기준 차이가 남음 | covariate_check.md | 2026-12-02 |
| L3 | DE 입력 | raw count 없음 → PanCan EB++ 정규화값 limma-trend. count 모형(DESeq2) 미사용, 배치 보정이 군 차이 일부를 줄였을 가능성, 음수·NaN 처리 규칙의 영향 | analysis_plan.md 5.5 | 2026-12-02 |
| L4 | bulk 지수의 세포 구성 혼입 | mRNAsi와 ABSOLUTE 순도 Spearman ρ 0.25 (n=513). 아형 비교 결론은 순도 보정 후에도 유지되나 mRNAsi가 종양세포 함량을 일부 반영 | stage2_results.md 4절 | 2026-12-02 |
| L5 | 아형 결측 | 주 분석 526명 중 20명 아형 결측 → 완전 사례 분석 | stage2_results.md | 2026-12-02 |
| L6 | 아형–조직형–등급 중복 | Cramér's V 아형–조직형 0.48. CN-high의 높은 mRNAsi는 장액성·고등급과 분리되지 않음 | covariate_check.md | 2026-12-02 |
| L7 | OS 다변량 EPV | A안에서 OS EPV 9.1 (<10) → 탐색적 | cohort_definition.md | 2026-12-02 |
| L8 | Hallmark 판 | MSigDB v7.5.1(msigdbr 7.5.1 내장) 사용, 최신판 아님 | data/raw/genesets/SOURCE.md | 2026-12-02 |
| L9 | 단일세포 자동 주석 | CellTypist 모델 서버 접속 차단 → 자동 주석 없이 marker + 원 논문 주석 대조만 사용 | decision_log.md | 2026-12-02 |
| L10 | 단일세포 규모 | GSE173682 자궁내막 종양 5명, 모두 endometrioid, 정상 대조군 없음 → 기술적 보조 분석 | data/raw/scrna/GSE173682/SOURCE.md | 2026-12-02 |
| L11 | OS 비례위험 | OS 다변량에서 병기 III 항 Schoenfeld p=0.018. 병기 층화 모형으로 mRNAsi 결론 동일 확인 | stage3_ph_tests.csv | 2026-12-02 |
| L12 | 증식 점수와의 공선성 | mRNAsi–증식 점수 ρ 0.68, VIF 약 2.1 → 증식 보정 모형에서 두 변수의 독립 효과 분리 제한 | proliferation_summary.json | 2026-12-02 |
| L13 | 아형 내 검정력 | 아형 내 PFI 사건 20–65건, POLE 3건 → 아형 내 연관·상호작용 검정력 낮음 | stage3_results.md 6절 | 2026-12-02 |
| L14 | 보정 감쇠의 분해 불가 | 아형·등급·조직형·병기 상호 중복으로 단변량→다변량 감쇠를 요인별로 분리할 수 없음 | stage3_results.md 6절 | 2026-12-02 |
| L15 | DE 효과 크기 | n=506에서 검정 유전자의 54%가 FDR<0.05 → 통계적 유의와 생물학적 크기 구분 필요. 아형 보정 후 |log2FC|≥1 상향은 4개뿐 | stage4_results.md | 2026-12-02 |
| L16 | 비증식 시그니처의 한계 | Hallmark E2F/G2M 제외 후에도 다른 세포주기 유전자(MCM10, CDCA5, RAD51 등)가 남음 | stage4_results.md 4.2 | 2026-12-02 |
| L17 | DE 순도 미보정 | 주 DE 모형은 순도 미보정 → 하향 유전자·음성 GSEA 세트(EMT, 혈관신생, 염증 등)의 일부는 기질·면역 함량 차이일 수 있음 | stage4_results.md 3절 | 2026-12-02 |
| L18 | 유전자 기호 판 차이 | PanCan 발현의 옛 기호(ORC1L, C15orf23 등) → scRNA(최신 기호) 매칭 시 Entrez·별칭 매핑 필요 | stage4_results.md 4.2 | 2026-12-02 |
| L19 | 비증식판 시그니처의 세포주기 잔존 | Hallmark+Tirosh 목록 밖 세포주기 유전자(MCM10, CDCA5, OIP5, ESCO2, NEIL3, MND1, HASPIN 등) 잔존 → 증식과 완전 분리 안 됨 | stage5prep_results.md 2b | 2026-12-02 |
| L20 | GO 기반 하향 분류 한계 | 배타 우선순위 배정, GO 주석 누락(CDHR4, C20orf85 섬모 미분류), 413/639 미분류 | stage5prep_results.md 2c | 2026-12-02 |
| L21 | 시그니처 매핑 실패 | 상향 EPR1 1개, 하향 10개 scRNA 매칭 실패 | stage5prep_results.md 2d | 2026-12-02 |
| L22 | scRNA 세포 주석 재현 불가 가능성 | 원 논문 세포 주석표 미확보 → marker 기반 자체 주석, 정상 대조 없음, 환자 5명 | stage5prep_results.md 3절 | 2026-12-02 |
| L23 | scRNA 표본 수·대조군 | 환자 5명, 정상 대조 없음 → 기술적 분석만, 일반화 불가 | stage5_results.md | 2026-12-02 |
| L24 | 상피 악성 여부 미판정 | CNV 추론 안 함 → 상피 = 종양 단정 못 함, 정상 상피 혼재 가능 | stage5_results.md 3절 | 2026-12-02 |
| L25 | QC·doublet 임계값 수동 결정 | 3 MAD (원 논문 2 MAD), scrublet 0.25 공통 (자동 임계값 실패) | stage5_results.md 1절 | 2026-12-02 |
| L26 | Harmony 과보정 가능성 | 환자 특이적 종양·기질 상태를 합쳤을 수 있음 | stage5_results.md 2절 | 2026-12-02 |
| L27 | module score·세포주기 판정 불안정 | 상향 유전자 저발현으로 점수 작음, T/NK 등 저UMI 세포의 S/G2M 오분류 (T/NK 49% S/G2M vs MKI67 ≤1%), cycling 상피가 P3·P4에 편중 | stage5_results.md 4절 | 2026-12-02 |
| L28 | scRNA 결과의 일반화 범위 | scRNA는 원발 자궁내막양암(endometrioid) 5명뿐 → bulk 고 stemness군의 큰 비중을 차지하는 CN-high(serous-like)·장액성 종양에 일반화 불가 | stage5_results.md, stage2_results.md | 2026-12-02 |
