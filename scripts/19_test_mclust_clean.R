# 复测: 与管线完全相同的读取路径 (reticulate) 下 Mclust 是否失败
.libPaths(c("D:/program/bioinformaticsEnv/R/library", .libPaths()))
suppressMessages(library(reticulate))
use_python("D:/program/bioinformaticsEnv/envs/mptr/python.exe", required = TRUE)
an <- import("anndata", convert = TRUE)
ad <- an$read_h5ad("results/netID_grn/Astrocyte_qNSC_old_control/output/FateRes.h5ad")
fp <- ad$obs; fp$pseudotime <- NULL
m <- as.matrix(fp)
cat("dim:", dim(m), " any NA:", any(is.na(m)), "\n")
fateprob.v <- log2(1.000001 + m/(1.000001 - m))
for (g in c(2, 3, 5)) {
  o <- try(mclust::Mclust(fateprob.v, G = g), silent = TRUE)
  cat("G =", g, ":", if (inherits(o, "try-error")) as.character(o) else "OK\n")
}
