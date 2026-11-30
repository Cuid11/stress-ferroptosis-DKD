# R 复核：GSE96804 limma DEG 分析，与 Python 版逐基因对照
library(limma)
library(data.table)

GEO <- "D:/投稿/双热点基因/双热点基因/data/geo"
RES <- "D:/投稿/双热点基因/双热点基因/data/results"

expr <- fread(file.path(GEO, "GSE96804_expr_genelevel.csv"))
mat <- as.matrix(expr[, -1, with = FALSE])
rownames(mat) <- expr[[1]]

grp <- fread(file.path(GEO, "GSE96804_groups.csv"))
stopifnot(all(colnames(mat) == grp$gsm))
group <- factor(grp$group, levels = c("CTRL", "DN"))
cat("样本:", table(group), "\n")

design <- model.matrix(~ group)
fit <- lmFit(mat, design)
fit <- eBayes(fit)
tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
tt$gene <- rownames(tt)

fwrite(tt[, c("gene","logFC","t","P.Value","adj.P.Val")],
       file.path(RES, "limma_gse96804_deg.csv"))

# 与 Python 结果对照
py <- fread(file.path(RES, "deg_gse96804_glomerulus.csv"))
m <- merge(py, tt[, c("gene","logFC","t","adj.P.Val")], by = "gene", suffixes = c("_py","_r"))
cat("\n=== 与 Python 对照（n=", nrow(m), "基因）===\n")
cat("logFC 相关:", round(cor(m$logFC_py, m$logFC_r), 6), "\n")
cat("t 相关:", round(cor(m$t_py, m$t_r), 6), "\n")
cat("logFC 最大绝对差:", round(max(abs(m$logFC_py - m$logFC_r)), 6), "\n")
cat("Python FDR<0.05 数:", sum(m$FDR < 0.05), "  R FDR<0.05 数:", sum(m$adj.P.Val < 0.05), "\n")
cat("两者交集:", sum(m$FDR < 0.05 & m$adj.P.Val < 0.05), "\n")

# 重点基因：60 交集 + 铁死亡标志 + 6 签名基因
inter <- fread(file.path(GEO, "intersection_genes.csv"))$gene
sig   <- fread(file.path(RES, "signature_genes.csv"))
sig   <- sig[[1]]
focus <- unique(c("GPX4","FTH1","FTL","ACSL4","TFRC","SLC7A11","SLC3A2","SAT1","GOT1",
                  inter[inter %in% m$gene], sig[sig %in% m$gene]))
fp <- m[m$gene %in% focus]
fp <- fp[order(-abs(fp$logFC_r))]
cat("\n=== 重点基因对照 ===\n")
print(fp[, .(gene, logFC_py, logFC_r, FDR, adj.P.Val)], nrows = Inf)
