# 13b 대안 C안(4단계 사후 후보: 주 이분형 모형 FDR<0.05 & log2FC>=0.5, log2FC 순 상위 50)에
#     13과 같은 증식 제외(Hallmark E2F ∪ G2M ∪ Tirosh 2016)를 적용 — 비증식판 30개 미만 규칙에 따른 대안 보고용
# 입력: results/tables/stage4_signature_candidate_C_lfc05_top50.csv, signature_up_continuous_top50.csv(13), tirosh2016_cell_cycle_genes_seurat.csv
# 실행: 프로젝트 루트에서 Rscript src/R/13b_signature_C_with_tirosh.R (13 실행 후)
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
OUT <- "results/tables"
C <- fread(file.path(OUT, "stage4_signature_candidate_C_lfc05_top50.csv"))
up <- fread(file.path(OUT, "signature_up_continuous_top50.csv"))
tir <- fread(file.path(OUT, "tirosh2016_cell_cycle_genes_seurat.csv")); tir_sym <- unique(c(tir$symbol_2016, tir$symbol_2019))
tmp <- tempfile(); dir.create(tmp); untar("data/raw/genesets/r-msigdbr-7.5.1-r42hc72bb7e_1.tar.bz2", exdir = tmp)
m <- new.env(); lazyLoad(file.path(tmp, "lib/R/library/msigdbr/R/sysdata"), envir = m)
gn <- as.data.table(get("msigdbr_genes", m))
tir_entrez <- unique(gn[human_gene_symbol %in% tir_sym, human_entrez_gene])
C[, in_tirosh_cc := Entrez_Gene_Id %in% tir_entrez | Hugo_Symbol %in% tir_sym]
C[, proliferation_excluded := in_E2F_or_G2M | in_tirosh_cc]
fwrite(C, file.path(OUT, "signature_up_alt_C_top50_with_tirosh_flag.csv"))
fwrite(C[proliferation_excluded == FALSE], file.path(OUT, "signature_up_alt_C_nonprolif_hallmark_tirosh.csv"))
s <- list(C_N = nrow(C), C_hallmark = sum(C$in_E2F_or_G2M), C_tirosh = sum(C$in_tirosh_cc), C_excluded = sum(C$proliferation_excluded),
          C_nonprolif = sum(!C$proliferation_excluded), overlap_C_vs_continuous_top50 = length(intersect(C$gene_id, up$gene_id)),
          overlap_nonprolif = length(intersect(C[proliferation_excluded == FALSE, gene_id], up[proliferation_excluded == FALSE, gene_id])))
write_json(s, file.path(OUT, "signature_up_alt_C_summary.json"), auto_unbox = TRUE, pretty = TRUE)
str(s); cat("C nonprolif:", paste(C[proliferation_excluded == FALSE, Hugo_Symbol], collapse = " "), "\n")
cat("continuous nonprolif:", paste(up[proliferation_excluded == FALSE, Hugo_Symbol], collapse = " "), "\n")

# 대안 D (참고용): 연속형+아형 모형 후보(FDR<0.05 & log2FC/SD>=0.5) 전체에서 증식 제외 후 log2FC 순 상위 30
gs_ <- as.data.table(get("msigdbr_genesets", m)); gg_ <- as.data.table(get("msigdbr_geneset_genes", m))
hall <- unique(gn[gene_id %in% gg_[gs_id %in% gs_[gs_name %in% c("HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT"), gs_id], gene_id], human_entrez_gene])
de_cont <- fread(file.path(OUT, "stage4_de_sens_continuous_plus_subtype.csv"))
cand <- de_cont[adj.P.Val < 0.05 & logFC >= 0.5][order(-logFC)]
cand[, excl := Entrez_Gene_Id %in% union(tir_entrez, hall) | Hugo_Symbol %in% tir_sym]
np <- cand[excl == FALSE]
fwrite(np[1:30, .(rank_nonprolif = 1:30, gene_id, Hugo_Symbol, Entrez_Gene_Id, logFC_perSD = logFC, t, adj.P.Val)],
       file.path(OUT, "signature_up_alt_D_continuous_nonprolif_top30.csv"))
sD <- list(D_candidates = nrow(cand), D_nonprolif_available = nrow(np), D_rank_of_30th_in_candidates = which(!cand$excl)[30],
           D_logFC_30th = np$logFC[30], D_added_beyond_top50 = setdiff(np$Hugo_Symbol[1:30], up[proliferation_excluded == FALSE, Hugo_Symbol]))
write_json(c(s, sD), file.path(OUT, "signature_up_alt_C_summary.json"), auto_unbox = TRUE, pretty = TRUE)
str(sD)
