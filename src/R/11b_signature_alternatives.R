# 11b 시그니처 대안 후보 (사후 탐색 — 사전 기준으로 상향 유전자 4개만 남아 추가, 연구자 선택 전까지 확정 아님)
# 입력: results/tables/stage4_de_main_group_plus_subtype.csv (11 산출물)
# 대안 B: 주 모형 FDR < 0.05 & log2FC > 0 상향 유전자를 moderated t 내림차순 상위 50
# 대안 C: 주 모형 FDR < 0.05 & log2FC >= 0.5 상향 유전자를 log2FC 내림차순 상위 50
# 각 대안의 비증식판: Hallmark E2F_TARGETS ∪ G2M_CHECKPOINT(Entrez) 제외
# 실행: 프로젝트 루트에서 Rscript src/R/11b_signature_alternatives.R
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
OUT <- "results/tables"
de <- fread(file.path(OUT, "stage4_de_main_group_plus_subtype.csv"))
hm <- fread("data/genesets/hallmark_msigdb_v7.5.1_long.csv")
prolif <- unique(hm[gs_name %in% c("HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT"), human_entrez_gene])
mk <- function(cand, label) {
  s <- head(cand, 50)[, .(rank = seq_len(.N), gene_id, Hugo_Symbol, Entrez_Gene_Id, logFC, t, adj.P.Val)]
  s[, in_E2F_or_G2M := Entrez_Gene_Id %in% prolif]
  fwrite(s, file.path(OUT, sprintf("stage4_signature_candidate_%s_top50.csv", label)))
  fwrite(s[in_E2F_or_G2M == FALSE], file.path(OUT, sprintf("stage4_signature_candidate_%s_nonprolif.csv", label)))
  list(n_candidates = nrow(cand), N = nrow(s), n_E2F_G2M = sum(s$in_E2F_or_G2M), n_nonprolif = sum(!s$in_E2F_or_G2M),
       logFC_range = range(s$logFC), t_range = range(s$t))
}
res <- list(
  n_up_FDR05_any_lfc = de[adj.P.Val < 0.05 & logFC > 0, .N],
  n_up_FDR05_lfc0.5 = de[adj.P.Val < 0.05 & logFC >= 0.5, .N],
  n_up_FDR05_lfc1 = de[adj.P.Val < 0.05 & logFC >= 1, .N],
  n_down_FDR05_lfc1 = de[adj.P.Val < 0.05 & logFC <= -1, .N],
  B_tRank = mk(de[adj.P.Val < 0.05 & logFC > 0][order(-t)], "B_tRank"),
  C_lfc0.5 = mk(de[adj.P.Val < 0.05 & logFC >= 0.5][order(-logFC)], "C_lfc05"))
write_json(res, file.path(OUT, "stage4_signature_alternatives_summary.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
str(res)
for (l in c("B_tRank", "C_lfc05")) { s <- fread(file.path(OUT, sprintf("stage4_signature_candidate_%s_top50.csv", l))); cat(l, ":", paste0(s$Hugo_Symbol, ifelse(s$in_E2F_or_G2M, "*", "")), "\n") }
