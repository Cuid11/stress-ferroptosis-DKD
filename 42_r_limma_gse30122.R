# GSE30122 limma DEG（肾小球 + 肾小管间质），与 GSE96804 limma 口径统一（2026-12-02 终稿复核 P0-3）
library(limma); library(data.table)

GEO <- "D:/投稿/双热点基因/双热点基因/data/geo"
RES <- "D:/投稿/双热点基因/双热点基因/data/results"

# ---- 解析 series matrix ----
con <- gzfile(file.path(GEO, "GSE30122_series_matrix.txt.gz"), "rt")
lines <- readLines(con); close(con)
tb0 <- which(lines == "!series_matrix_table_begin")
tb1 <- which(lines == "!series_matrix_table_end")
tab <- fread(text = lines[(tb0+1):(tb1-1)])
src_line <- lines[grepl("^!Sample_source_name_ch1", lines)]
gsm_line <- lines[grepl("^!Sample_geo_accession", lines)]
src <- gsub('"', '', strsplit(src_line, "\t")[[1]][-1])
gsm <- gsub('"', '', strsplit(gsm_line, "\t")[[1]][-1])
probe <- tab[[1]]
mat <- as.matrix(tab[, -1, with = FALSE])
mat <- apply(mat, 2, as.numeric)
rownames(mat) <- probe
colnames(mat) <- gsm

# ---- 探针→基因（最高均值探针） ----
ann <- fread(file.path(GEO, "gpl571_probe2gene.csv"))
ann <- ann[!is.na(gene_symbol) & gene_symbol != ""]
ann <- ann[!duplicated(probe_id)]
keep <- intersect(rownames(mat), ann$probe_id)
mat <- mat[keep, ]
sym <- ann$gene_symbol[match(rownames(mat), ann$probe_id)]
ord <- order(rowMeans(mat), decreasing = TRUE)
mat <- mat[ord, ]; sym <- sym[ord]
dup <- duplicated(sym)
mat <- mat[!dup, ]; rownames(mat) <- sym[!dup]

# ---- 分组 ----
is_glom <- grepl("glomerul", tolower(src))
is_ti   <- grepl("tubul", tolower(src))
is_dkd  <- grepl("dkd", tolower(src))
run_limma <- function(sel, label, outfile) {
  g <- factor(ifelse(is_dkd[sel], "DKD", "CTRL"), levels = c("CTRL","DKD"))
  cat(label, ":", table(g), "\n")
  m <- mat[, sel]
  design <- model.matrix(~g)
  fit <- eBayes(lmFit(m, design))
  tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
  tt$gene <- rownames(tt)
  fwrite(tt[, c("gene","logFC","t","P.Value","adj.P.Val")], file.path(RES, outfile))
  ndeg <- sum(tt$adj.P.Val < 0.05 & abs(tt$logFC) > 0.585)
  cat(label, "limma DEGs (FDR<0.05 & |logFC|>0.585):", ndeg, "\n")
  for (g0 in c("HMOX1","NFE2L2","ATF4","PER1","IGFBP6","AMFR")) {
    r <- tt[g0, ]
    cat(sprintf("  %-7s logFC %+.3f  FDR %.3g\n", g0, r$logFC, r$adj.P.Val))
  }
}
run_limma(is_glom, "glomerulus", "limma_gse30122_glomerulus_deg.csv")
run_limma(is_ti,   "tubulointerstitium", "limma_gse30122_tubulointerstitium_deg.csv")
cat("DONE\n")
