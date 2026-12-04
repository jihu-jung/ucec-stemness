# Hallmark 유전자 세트 추출 (대안 경로, 2026-12-02)
# 이유: msigdbr 26.1.1은 첫 사용 시 zenodo.org에서 데이터를 받는데 실행 환경에서 403 차단
# 대안: conda-forge 공식 패키지 r-msigdbr 7.5.1(데이터 내장)의 sysdata에서 MSigDB v7.5.1 Hallmark(H) 추출
# 입력: data/raw/genesets/r-msigdbr-7.5.1-r42hc72bb7e_1.tar.bz2
#   받은 곳: https://conda.anaconda.org/conda-forge/noarch/r-msigdbr-7.5.1-r42hc72bb7e_1.tar.bz2
#   md5 043d9366f8bc1b932154fad530eb5c96
# 출력: data/genesets/hallmark_msigdb_v7.5.1_long.csv, data/genesets/h.all.v7.5.1.symbols.from_msigdbr.gmt
# 실행: 프로젝트 루트에서 Rscript src/R/00_extract_hallmark_msigdb751.R
suppressPackageStartupMessages(library(data.table))
tmp <- tempfile(); dir.create(tmp)
untar("data/raw/genesets/r-msigdbr-7.5.1-r42hc72bb7e_1.tar.bz2", exdir = tmp)
p <- file.path(tmp, "lib/R/library/msigdbr")
e <- new.env(); lazyLoad(file.path(p, "R", "sysdata"), envir = e)
gs <- as.data.table(get("msigdbr_genesets", e))[gs_cat == "H"]
gg <- as.data.table(get("msigdbr_geneset_genes", e))[gs_id %in% gs$gs_id]
gn <- as.data.table(get("msigdbr_genes", e))
long <- unique(merge(merge(gg, gn, by = "gene_id"), gs[, .(gs_id, gs_name)], by = "gs_id")[,
               .(gs_name, gs_id, human_gene_symbol, human_entrez_gene)])
stopifnot(uniqueN(long$gs_name) == 50)
dir.create("data/genesets", showWarnings = FALSE)
fwrite(long[order(gs_name, human_gene_symbol)], "data/genesets/hallmark_msigdb_v7.5.1_long.csv")
con <- file("data/genesets/h.all.v7.5.1.symbols.from_msigdbr.gmt", "w")
for (s in sort(unique(long$gs_name)))
  writeLines(paste(c(s, "msigdbr_7.5.1_bundled", sort(unique(long[gs_name == s, human_gene_symbol]))), collapse = "\t"), con)
close(con)
cat("Hallmark sets:", uniqueN(long$gs_name), " gene-set rows:", nrow(long), "\n")
