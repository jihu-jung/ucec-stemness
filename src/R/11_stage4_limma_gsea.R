# 11 4단계: 차등발현(limma-trend) + GSEA(fgsea) + scRNA용 시그니처 — 탐색적 분석, 인과 해석 안 함
# 사전 기준 (2026-12-02 21:07 승인 조건 + analysis_plan 5.5):
#   집단: 주 분석 526명 중 분자아형 있는 506명 (세 모형 모두 같은 표본)
#   입력: cBioPortal PanCan EB++ RSEM (data_mrna_seq_v2_rsem.txt) — 정규화값, raw count 아님
#   전처리: Hugo 결측 행 제거 → 중복 Hugo는 "기호|Entrez"로 구분 → 분석 표본에서 NaN 있는 유전자 제거
#           → 음수 0으로 → 기호·Entrez 완전 중복 행은 평균 발현 높은 1개 → log2(x+1)
#   저발현 필터: log2(x+1) >= 1 인 표본 수 >= n_min (n_min = 506명 중 고/저 작은 군 크기)
#   모형: 주    ~ stemness_group(High vs Low) + subtype (기준 CN_LOW)
#         민감도1 ~ stemness_group (아형 미보정)
#         민감도2 ~ mRNAsi_perSD + subtype (연속형, 1 SD 당)
#   limma: lmFit → eBayes(trend = TRUE, robust = TRUE)
#   유의: BH-FDR < 0.05 & |log2FC| >= 1 (군 모형) / |log2FC per SD| >= 0.5 (연속형 모형)
#   GSEA: fgseaMultilevel, 순위 = 주 모형 moderated t, Hallmark 50 (MSigDB v7.5.1, Entrez 매칭),
#         minSize 15, maxSize 500, eps 0, seed 20261202, BH-FDR 보고
#   시그니처: 주 모형 FDR<0.05 & log2FC>=1 상향 유전자를 log2FC 내림차순 상위 N=50 (analysis_plan 5.7 사전 지정)
#             비증식 시그니처 = 위 50개에서 Hallmark E2F_TARGETS ∪ G2M_CHECKPOINT (Entrez) 제외
# 실행: 프로젝트 루트에서 Rscript src/R/11_stage4_limma_gsea.R
suppressPackageStartupMessages({library(data.table); library(limma); library(fgsea); library(jsonlite)})
set.seed(20261202)
OUT <- "results/tables"
ds <- fread(file.path(OUT, "analysis_dataset.csv"))
cs <- fromJSON(file.path(OUT, "cohort_summary.json"))
smp <- ds[in_main == TRUE & subtype %in% c("POLE", "MSI", "CN_LOW", "CN_HIGH")]
setorder(smp, SAMPLE_ID)
smp[, mRNAsi_perSD := (RNAss - cs$stemness_mean_main) / cs$stemness_sd_main]
smp[, group := factor(stemness_group, levels = c("Low", "High"))]
smp[, subtype := factor(subtype, levels = c("CN_LOW", "POLE", "MSI", "CN_HIGH"))]
info <- list(n_samples = nrow(smp), n_High = sum(smp$group == "High"), n_Low = sum(smp$group == "Low"),
             n_subtype_missing_excluded = sum(ds$in_main) - nrow(smp))

ex <- fread("data/raw/tcga/cbioportal_ucec_pancan/data_mrna_seq_v2_rsem.txt")
info$rows_input <- nrow(ex)
ex <- ex[!is.na(Hugo_Symbol) & Hugo_Symbol != ""]
info$rows_after_hugo_missing <- nrow(ex)
dup <- ex$Hugo_Symbol %in% ex$Hugo_Symbol[duplicated(ex$Hugo_Symbol)]
ex[, gene_id := ifelse(dup, paste0(Hugo_Symbol, "|", Entrez_Gene_Id), Hugo_Symbol)]
info$duplicated_hugo_rows_relabelled <- sum(dup)
M <- as.matrix(ex[, smp$SAMPLE_ID, with = FALSE]); rownames(M) <- ex$gene_id
nan_rows <- rowSums(is.na(M)) > 0
info$rows_dropped_NaN <- sum(nan_rows); M <- M[!nan_rows, ]
info$negative_values_set_to_0 <- sum(M < 0); M[M < 0] <- 0
# 같은 기호·Entrez의 완전 중복 행(gene_id 동일): 분석 표본 평균 발현이 높은 행 1개만 유지 (08 증식 점수와 같은 규칙)
o <- order(rownames(M), -rowMeans(M)); M <- M[o, ]
dup_exact <- duplicated(rownames(M)); info$exact_duplicate_rows_dropped <- sum(dup_exact); M <- M[!dup_exact, ]
L <- log2(M + 1)
n_min <- min(info$n_High, info$n_Low)
keep <- rowSums(L >= 1) >= n_min
info$filter_rule <- sprintf("log2(x+1) >= 1 in >= %d samples (smaller group size)", n_min)
info$genes_before_filter <- nrow(L); info$genes_tested <- sum(keep); L <- L[keep, ]
gmap <- ex[match(rownames(L), gene_id), .(gene_id, Hugo_Symbol, Entrez_Gene_Id)]

fit_model <- function(design, coef, lfc_cut, label) {
  f <- eBayes(lmFit(L, design), trend = TRUE, robust = TRUE)
  tt <- as.data.table(topTable(f, coef = coef, number = Inf, sort.by = "none"), keep.rownames = "gene_id")
  if ("ID" %in% names(tt)) { tt[, gene_id := ID]; tt[, ID := NULL] }
  stopifnot(nrow(tt) == nrow(L), !anyDuplicated(tt$gene_id))
  tt <- merge(gmap, tt, by = "gene_id")
  tt[, sig := adj.P.Val < 0.05 & abs(logFC) >= lfc_cut]
  tt[, direction := fifelse(sig & logFC > 0, "up", fifelse(sig & logFC < 0, "down", "ns"))]
  tt[, model := label]
  setorder(tt, P.Value)
  tt
}
d_main <- model.matrix(~ group + subtype, smp)
d_unadj <- model.matrix(~ group, smp)
d_cont <- model.matrix(~ mRNAsi_perSD + subtype, smp)
de_main <- fit_model(d_main, "groupHigh", 1, "main_group_plus_subtype")
de_unadj <- fit_model(d_unadj, "groupHigh", 1, "sens_group_unadjusted")
de_cont <- fit_model(d_cont, "mRNAsi_perSD", 0.5, "sens_continuous_plus_subtype")
fwrite(de_main, file.path(OUT, "stage4_de_main_group_plus_subtype.csv"))
fwrite(de_unadj, file.path(OUT, "stage4_de_sens_group_unadjusted.csv"))
fwrite(de_cont, file.path(OUT, "stage4_de_sens_continuous_plus_subtype.csv"))

cnt <- rbindlist(lapply(list(de_main, de_unadj, de_cont), function(t)
  data.table(model = t$model[1], tested = nrow(t), FDR_lt_0.05 = sum(t$adj.P.Val < 0.05),
             sig_up = sum(t$direction == "up"), sig_down = sum(t$direction == "down"))))
up_m <- de_main[direction == "up", gene_id]; dn_m <- de_main[direction == "down", gene_id]
up_u <- de_unadj[direction == "up", gene_id]; dn_u <- de_unadj[direction == "down", gene_id]
up_c <- de_cont[direction == "up", gene_id]; dn_c <- de_cont[direction == "down", gene_id]
ovl <- data.table(
  comparison = c("main vs unadjusted", "main vs continuous"),
  up_main = length(up_m), up_other = c(length(up_u), length(up_c)), up_shared = c(length(intersect(up_m, up_u)), length(intersect(up_m, up_c))),
  down_main = length(dn_m), down_other = c(length(dn_u), length(dn_c)), down_shared = c(length(intersect(dn_m, dn_u)), length(intersect(dn_m, dn_c))),
  sig_only_in_main = c(length(setdiff(c(up_m, dn_m), c(up_u, dn_u))), length(setdiff(c(up_m, dn_m), c(up_c, dn_c)))),
  sig_only_in_other = c(length(setdiff(c(up_u, dn_u), c(up_m, dn_m))), length(setdiff(c(up_c, dn_c), c(up_m, dn_m)))),
  opposite_direction = c(length(intersect(up_m, dn_u)) + length(intersect(dn_m, up_u)), length(intersect(up_m, dn_c)) + length(intersect(dn_m, up_c))))
lfc_cor <- cor(de_main[order(gene_id), logFC], de_unadj[order(gene_id), logFC])
fwrite(cnt, file.path(OUT, "stage4_de_counts.csv")); fwrite(ovl, file.path(OUT, "stage4_de_overlap.csv"))

# ---------- GSEA ----------
hm <- fread("data/genesets/hallmark_msigdb_v7.5.1_long.csv")
pw <- split(as.character(hm$human_entrez_gene), hm$gs_name)
r <- de_main[!is.na(Entrez_Gene_Id)]
r <- r[order(-abs(t))][!duplicated(Entrez_Gene_Id)]   # Entrez 중복 시 |t| 큰 행 1개
stats_vec <- setNames(r$t, as.character(r$Entrez_Gene_Id))
info$gsea_ranked_genes <- length(stats_vec)
gs <- as.data.table(fgseaMultilevel(pw, stats_vec, minSize = 15, maxSize = 500, eps = 0))
prolif_sets <- c("HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT", "HALLMARK_MITOTIC_SPINDLE", "HALLMARK_MYC_TARGETS_V1", "HALLMARK_MYC_TARGETS_V2")
gs[, proliferation_related := pathway %in% prolif_sets]
gs[, leadingEdge_symbols := sapply(leadingEdge, function(e) paste(gmap[match(e, as.character(Entrez_Gene_Id)), Hugo_Symbol], collapse = ";"))]
gs[, leadingEdge := NULL]
setorder(gs, padj, -NES)
fwrite(gs, file.path(OUT, "stage4_gsea_hallmark.csv"))

# ---------- 시그니처 ----------
prolif_entrez <- unique(c(pw$HALLMARK_E2F_TARGETS, pw$HALLMARK_G2M_CHECKPOINT))
cand <- de_main[direction == "up"][order(-logFC)]
N <- 50
sig <- head(cand, N)[, .(rank = seq_len(min(N, .N)), gene_id, Hugo_Symbol, Entrez_Gene_Id, logFC, t, adj.P.Val)]
sig[, in_E2F_or_G2M := as.character(Entrez_Gene_Id) %in% prolif_entrez]
fwrite(sig, file.path(OUT, "stage4_signature_high_stemness_top50.csv"))
fwrite(sig[in_E2F_or_G2M == FALSE], file.path(OUT, "stage4_signature_high_stemness_nonprolif.csv"))
info$signature <- list(n_candidates_up = nrow(cand), N = nrow(sig), n_E2F_G2M_removed = sum(sig$in_E2F_or_G2M),
                       n_nonprolif = sum(!sig$in_E2F_or_G2M), logFC_min_in_top50 = min(sig$logFC))
info$logFC_correlation_main_vs_unadjusted <- lfc_cor
write_json(info, file.path(OUT, "stage4_summary.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
print(info[setdiff(names(info), "signature")]); print(info$signature)
print(cnt); print(ovl)
print(gs[padj < 0.05, .(pathway, NES = round(NES, 2), padj = signif(padj, 2), size, proliferation_related)])
print(sig[, .(rank, Hugo_Symbol, logFC = round(logFC, 2), in_E2F_or_G2M)])
writeLines(capture.output(sessionInfo()), "env/R_sessionInfo_stage4.txt")
