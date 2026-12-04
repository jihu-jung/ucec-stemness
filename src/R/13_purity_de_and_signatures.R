# 13 scRNA 전 준비 (2026-12-02 21:17 승인 조건) — 탐색적 분석, 인과 해석 안 함
# 1) 순도 보정 DE 민감도: ~ 고/저 + 아형 + purity (완전 사례), 주 모형과 비교
#    전처리·필터·limma 설정은 11과 동일 (필터는 11의 검정 유전자 16,775개를 그대로 사용해 비교 가능하게 함)
# 2) scRNA 시그니처
#    a 상향: 연속형+아형 모형(11 민감도2) FDR<0.05 & log2FC/SD >= 0.5 상향을 log2FC 내림차순 상위 50 [사후 결정: 이분형 대신 사전 지정 연속형 모형]
#    b 비증식판: a에서 Hallmark E2F_TARGETS ∪ G2M_CHECKPOINT (MSigDB v7.5.1) ∪ Tirosh 2016 S/G2M(Seurat 5.5.1 cc.genes + cc.genes.updated.2019) 제외
#    c 하향 소시그니처: 주 모형 유의 하향 639개를 GO(MSigDB v7.5.1 C5)로 배타 분류, 우선순위 섬모 > 기질·Wnt > 혈관 > 면역
#       섬모 = GO:0005929 cilium (GOCC_CILIUM)
#       기질·Wnt = GO:0062023 collagen-containing ECM ∪ GO:0198738 cell-cell signaling by wnt ∪ GO:0030111 regulation of Wnt signaling
#       혈관 = GO:0001944 vasculature development
#       면역 = GO:0006955 immune response
#    d 매핑: Entrez → Ensembl (msigdbr 7.5.1 유전자 표) → GSE173682 features.tsv의 Ensembl ID. 실패 유전자 보고
# 실행: 프로젝트 루트에서 Rscript src/R/13_purity_de_and_signatures.R
suppressPackageStartupMessages({library(data.table); library(limma); library(jsonlite)})
OUT <- "results/tables"; info <- list()
ds <- fread(file.path(OUT, "analysis_dataset.csv"))
de_main <- fread(file.path(OUT, "stage4_de_main_group_plus_subtype.csv"))
de_cont <- fread(file.path(OUT, "stage4_de_sens_continuous_plus_subtype.csv"))

# ---------- 1. 순도 보정 DE ----------
smp <- ds[in_main == TRUE & subtype %in% c("POLE", "MSI", "CN_LOW", "CN_HIGH") & !is.na(purity)]
setorder(smp, SAMPLE_ID)
smp[, group := factor(stemness_group, levels = c("Low", "High"))]
smp[, subtype := factor(subtype, levels = c("CN_LOW", "POLE", "MSI", "CN_HIGH"))]
info$purity_model_n <- nrow(smp); info$purity_model_n_High <- sum(smp$group == "High"); info$purity_model_n_Low <- sum(smp$group == "Low")
info$purity_model_excluded_no_purity <- 506 - nrow(smp)
ex <- fread("data/raw/tcga/cbioportal_ucec_pancan/data_mrna_seq_v2_rsem.txt")
ex <- ex[!is.na(Hugo_Symbol) & Hugo_Symbol != ""]
dup <- ex$Hugo_Symbol %in% ex$Hugo_Symbol[duplicated(ex$Hugo_Symbol)]
ex[, gene_id := ifelse(dup, paste0(Hugo_Symbol, "|", Entrez_Gene_Id), Hugo_Symbol)]
M <- as.matrix(ex[, smp$SAMPLE_ID, with = FALSE]); rownames(M) <- ex$gene_id
M[M < 0] <- 0
o <- order(rownames(M), -rowMeans(M, na.rm = TRUE)); M <- M[o, ]; M <- M[!duplicated(rownames(M)), ]
M <- M[de_main$gene_id, ]                       # 11과 같은 16,775개 유전자
stopifnot(!anyNA(M))
L <- log2(M + 1)
d_pur <- model.matrix(~ group + subtype + purity, smp)
f <- eBayes(lmFit(L, d_pur), trend = TRUE, robust = TRUE)
tp <- as.data.table(topTable(f, coef = "groupHigh", number = Inf, sort.by = "none"), keep.rownames = "gene_id")
if ("ID" %in% names(tp)) { tp[, gene_id := ID]; tp[, ID := NULL] }
tp <- merge(de_main[, .(gene_id, Hugo_Symbol, Entrez_Gene_Id)], tp, by = "gene_id")
tp[, sig := adj.P.Val < 0.05 & abs(logFC) >= 1]
tp[, direction := fifelse(sig & logFC > 0, "up", fifelse(sig & logFC < 0, "down", "ns"))]
tp[, model := "sens_group_plus_subtype_plus_purity"]; setorder(tp, P.Value)
fwrite(tp, file.path(OUT, "stage5prep_de_sens_purity_adjusted.csv"))
mm <- merge(de_main[, .(gene_id, logFC_main = logFC, padj_main = adj.P.Val, dir_main = direction)],
            tp[, .(gene_id, logFC_pur = logFC, padj_pur = adj.P.Val, dir_pur = direction)], by = "gene_id")
cmp <- list(
  main = list(n = 506, FDR05 = sum(mm$padj_main < 0.05), up = sum(mm$dir_main == "up"), down = sum(mm$dir_main == "down")),
  purity = list(n = nrow(smp), FDR05 = sum(mm$padj_pur < 0.05), up = sum(mm$dir_pur == "up"), down = sum(mm$dir_pur == "down")),
  shared_up = sum(mm$dir_main == "up" & mm$dir_pur == "up"), shared_down = sum(mm$dir_main == "down" & mm$dir_pur == "down"),
  main_down_lost_in_purity = sum(mm$dir_main == "down" & mm$dir_pur != "down"),
  main_down_lost_but_FDR05_same_direction = sum(mm$dir_main == "down" & mm$dir_pur != "down" & mm$padj_pur < 0.05 & mm$logFC_pur < 0),
  new_in_purity = sum(mm$dir_main == "ns" & mm$dir_pur != "ns"), opposite = sum(mm$dir_main == "up" & mm$dir_pur == "down") + sum(mm$dir_main == "down" & mm$dir_pur == "up"),
  logFC_pearson_all = cor(mm$logFC_main, mm$logFC_pur),
  logFC_pearson_main_sig = cor(mm[dir_main != "ns", logFC_main], mm[dir_main != "ns", logFC_pur]),
  median_logFC_ratio_main_down = median(mm[dir_main == "down", logFC_pur / logFC_main]))
info$purity_vs_main <- cmp

# ---------- 공통: 유전자 집합 ----------
tmp <- tempfile(); dir.create(tmp); untar("data/raw/genesets/r-msigdbr-7.5.1-r42hc72bb7e_1.tar.bz2", exdir = tmp)
m <- new.env(); lazyLoad(file.path(tmp, "lib/R/library/msigdbr/R/sysdata"), envir = m)
gsets <- as.data.table(get("msigdbr_genesets", m)); gg <- as.data.table(get("msigdbr_geneset_genes", m)); gn <- as.data.table(get("msigdbr_genes", m))
set_entrez <- function(name) unique(gn[gene_id %in% gg[gs_id == gsets[gs_name == name, gs_id], gene_id], human_entrez_gene])
hall_prolif <- union(set_entrez("HALLMARK_E2F_TARGETS"), set_entrez("HALLMARK_G2M_CHECKPOINT"))
sz <- "data/raw/genesets/seurat_ccgenes/r-seurat-5.5.1-r45h3697838_0.conda"
tmp2 <- tempfile(); dir.create(tmp2); unzip(sz, exdir = tmp2)
zbin <- Sys.which("zstd"); stopifnot(nzchar(zbin))
system2(zbin, c("-dc", shQuote(list.files(tmp2, "^pkg-.*tar.zst$", full.names = TRUE)), "|", "tar", "-x", "-C", shQuote(tmp2)))
sv <- new.env(); lazyLoad(file.path(tmp2, "lib/R/library/Seurat/data/Rdata"), envir = sv)
cc <- get("cc.genes", sv); cc19 <- get("cc.genes.updated.2019", sv)
tirosh_sym <- unique(c(unlist(cc), unlist(cc19)))
tirosh_map <- unique(gn[human_gene_symbol %in% tirosh_sym, .(human_gene_symbol, human_entrez_gene)])
info$tirosh <- list(source = "Seurat 5.5.1 cc.genes / cc.genes.updated.2019 (doc source doi:10.1126/science.aad0501)",
                    n_S = length(cc$s.genes), n_G2M = length(cc$g2m.genes), n_symbols_union = length(tirosh_sym),
                    n_symbols_mapped_to_entrez = uniqueN(tirosh_map$human_gene_symbol),
                    unmapped_symbols = setdiff(tirosh_sym, tirosh_map$human_gene_symbol))
tirosh_entrez <- unique(tirosh_map$human_entrez_gene)
fwrite(data.table(phase = rep(c("S", "G2M"), c(length(cc$s.genes), length(cc$g2m.genes))), symbol_2016 = unlist(cc),
                  symbol_2019 = unlist(cc19)), file.path(OUT, "tirosh2016_cell_cycle_genes_seurat.csv"))

# ---------- d. Ensembl 매핑 준비 ----------
feat <- as.data.table(read.table(gzfile(list.files("data/raw/scrna/GSE173682", "features", recursive = TRUE, full.names = TRUE)[1]), sep = "\t", header = FALSE, quote = "", stringsAsFactors = FALSE))
setnames(feat, c("ensembl", "symbol", "type")[seq_len(ncol(feat))])
info$scrna_features <- list(n = nrow(feat), ensembl_prefix_ok = all(grepl("^ENSG", feat$ensembl)))
map_genes <- function(dt) {
  dt <- copy(dt)
  ens <- gn[, .(Entrez_Gene_Id = human_entrez_gene, ensembl = human_ensembl_gene, symbol_msigdb = human_gene_symbol)]
  ens <- unique(ens[!is.na(ensembl) & ensembl != ""])
  x <- merge(dt, ens, by = "Entrez_Gene_Id", all.x = TRUE, allow.cartesian = TRUE)
  x[, in_scrna := ensembl %in% feat$ensembl]
  best <- x[, .(ensembl_scrna = paste(unique(ensembl[in_scrna]), collapse = ";"),
                symbol_current = symbol_msigdb[1],
                entrez_found_in_msigdb = any(!is.na(ensembl)), found_in_scrna_by_ensembl = any(in_scrna)), by = Entrez_Gene_Id]
  out <- merge(dt, best, by = "Entrez_Gene_Id", all.x = TRUE)
  out[, found_in_scrna_by_symbol := Hugo_Symbol %in% feat$symbol | symbol_current %in% feat$symbol]
  out[, mapping_status := fifelse(found_in_scrna_by_ensembl, "ensembl",
                          fifelse(found_in_scrna_by_symbol, "symbol_fallback", fifelse(entrez_found_in_msigdb, "not_in_scrna", "entrez_unmapped")))]
  out
}

# ---------- a, b. 상향 시그니처 ----------
cand_up <- de_cont[adj.P.Val < 0.05 & logFC >= 0.5][order(-logFC)]
up50 <- head(cand_up, 50)[, .(rank = seq_len(.N), gene_id, Hugo_Symbol, Entrez_Gene_Id, logFC_perSD = logFC, t, adj.P.Val)]
up50[, in_hallmark_E2F_G2M := Entrez_Gene_Id %in% hall_prolif]
up50[, in_tirosh_cc := Entrez_Gene_Id %in% tirosh_entrez | Hugo_Symbol %in% tirosh_sym]
up50[, proliferation_excluded := in_hallmark_E2F_G2M | in_tirosh_cc]
up50 <- map_genes(up50)[order(rank)]
fwrite(up50, file.path(OUT, "signature_up_continuous_top50.csv"))
nonp <- up50[proliferation_excluded == FALSE]
fwrite(nonp, file.path(OUT, "signature_up_continuous_nonprolif.csv"))
info$up_signature <- list(model = "sens_continuous_plus_subtype", n_candidates = nrow(cand_up), N = nrow(up50),
                          logFC_range = range(up50$logFC_perSD), n_hallmark_E2F_G2M = sum(up50$in_hallmark_E2F_G2M),
                          n_tirosh = sum(up50$in_tirosh_cc), n_excluded = sum(up50$proliferation_excluded), n_nonprolif = nrow(nonp),
                          nonprolif_below_30 = nrow(nonp) < 30,
                          overlap_with_stage4_candidate_C = sum(up50$gene_id %in% fread(file.path(OUT, "stage4_signature_candidate_C_lfc05_top50.csv"))$gene_id))

# ---------- c. 하향 소시그니처 ----------
cats <- list(cilium = list(go = "GO:0005929", sets = "GOCC_CILIUM"),
             stroma_wnt = list(go = "GO:0062023; GO:0198738; GO:0030111",
                               sets = c("GOCC_COLLAGEN_CONTAINING_EXTRACELLULAR_MATRIX", "GOBP_CELL_CELL_SIGNALING_BY_WNT", "GOBP_REGULATION_OF_WNT_SIGNALING_PATHWAY")),
             vascular = list(go = "GO:0001944", sets = "GOBP_VASCULATURE_DEVELOPMENT"),
             immune = list(go = "GO:0006955", sets = "GOBP_IMMUNE_RESPONSE"))
dn <- de_main[direction == "down", .(gene_id, Hugo_Symbol, Entrez_Gene_Id, logFC_main = logFC, t_main = t, padj_main = adj.P.Val)]
for (k in names(cats)) dn[, (paste0("go_", k)) := Entrez_Gene_Id %in% unique(unlist(lapply(cats[[k]]$sets, set_entrez)))]
dn[, category := fifelse(go_cilium, "cilium", fifelse(go_stroma_wnt, "stroma_wnt", fifelse(go_vascular, "vascular", fifelse(go_immune, "immune", "unclassified"))))]
dn[, n_categories_hit := go_cilium + go_stroma_wnt + go_vascular + go_immune]
dn <- merge(dn, mm[, .(gene_id, logFC_purity = logFC_pur, padj_purity = padj_pur, dir_purity = dir_pur)], by = "gene_id")
dn[, retained_purity_strict := dir_purity == "down"]
dn[, retained_purity_fdr_same_dir := padj_purity < 0.05 & logFC_purity < 0]
dn <- map_genes(dn)
setorder(dn, category, logFC_main)
fwrite(dn, file.path(OUT, "signature_down_all_classified.csv"))
for (k in c(names(cats), "unclassified")) fwrite(dn[category == k], file.path(OUT, sprintf("signature_down_%s.csv", k)))
info$down_categories <- dn[, .(n = .N, multi_category = sum(n_categories_hit > 1), retained_strict = sum(retained_purity_strict),
                               retained_fdr_same_dir = sum(retained_purity_fdr_same_dir),
                               median_logFC_main = median(logFC_main), median_logFC_purity = median(logFC_purity),
                               mapped_ensembl = sum(mapping_status == "ensembl"), symbol_fallback = sum(mapping_status == "symbol_fallback"),
                               not_found = sum(mapping_status %in% c("not_in_scrna", "entrez_unmapped"))), by = category]
named <- c("SFRP4", "WIF1", "OGN", "GREM2", "CDHR4", "DNAH9", "DNAI1", "SNTN", "C20orf85", "EDN3", "LTF", "CCL21")
info$named_genes <- dn[Hugo_Symbol %in% named, .(Hugo_Symbol, category, logFC_main, logFC_purity, padj_purity, dir_purity)]
fwrite(info$named_genes, file.path(OUT, "stage5prep_named_down_genes_purity.csv"))

# ---------- 매핑 실패 요약 ----------
info$mapping <- list(up = up50[, .N, by = mapping_status], down = dn[, .N, by = mapping_status],
                     up_failed = up50[mapping_status %in% c("not_in_scrna", "entrez_unmapped"), .(Hugo_Symbol, Entrez_Gene_Id, mapping_status)],
                     down_failed = dn[mapping_status %in% c("not_in_scrna", "entrez_unmapped"), .(Hugo_Symbol, Entrez_Gene_Id, category, mapping_status)],
                     up_symbol_changed = up50[!is.na(symbol_current) & symbol_current != Hugo_Symbol, .(Hugo_Symbol, symbol_current)])
write_json(info, file.path(OUT, "stage5prep_summary.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
str(info[c("purity_model_n", "purity_model_excluded_no_purity", "tirosh", "scrna_features", "up_signature")])
print(as.data.table(cmp[c("shared_up", "shared_down", "main_down_lost_in_purity", "main_down_lost_but_FDR05_same_direction", "new_in_purity", "opposite")]))
print(rbind(as.data.table(cmp$main), as.data.table(cmp$purity)))
cat("logFC r all:", cmp$logFC_pearson_all, " main-sig:", cmp$logFC_pearson_main_sig, " median ratio:", cmp$median_logFC_ratio_main_down, "\n")
print(info$down_categories); print(info$named_genes)
print(info$mapping$up); print(info$mapping$down); print(info$mapping$up_failed); print(info$mapping$down_failed); print(info$mapping$up_symbol_changed)
print(up50[, .(rank, Hugo_Symbol, logFC_perSD = round(logFC_perSD, 2), in_hallmark_E2F_G2M, in_tirosh_cc)])
