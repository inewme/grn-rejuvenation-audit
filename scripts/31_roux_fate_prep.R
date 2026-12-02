# Roux 每 label 数据准备: palantir(FateRes) -> pruneKnn(varID) -> prep.rds
# 用法: Rscript 31_roux_fate_prep.R <label>
# 产出: results/netID_grn_roux/<label>/prep.rds (含 Xg/varID_res/g/ncell_adj/threshold_num)
# 断点续跑: prep.rds 存在则 SKIP
.libPaths(c("D:/program/bioinformaticsEnv/R/library", .libPaths()))
Sys.setenv(RETICULATE_PYTHON = "D:/program/bioinformaticsEnv/envs/mptr/python.exe")
suppressMessages({library(SingleCellExperiment); library(SummarizedExperiment); library(reticulate)})
PYPY <- "D:/program/bioinformaticsEnv/envs/mptr/python.exe"
BASE <- "D:/code/bioinformatics/yinguojiyintiaokongwangluo"
use_python(PYPY, required = TRUE)
sc <- import("scanpy", convert = FALSE)
an <- reticulate::import("anndata", convert = TRUE)

args <- commandArgs(trailingOnly = TRUE)
lab <- args[1]
man <- read.csv(file.path(BASE, "data/roux_grn/manifest_roux.csv"), stringsAsFactors = FALSE)
row <- man[man$label == lab, ]
if (nrow(row) == 0 || row$skip != "") { cat("SKIP (manifest):", lab, "\n"); quit(status = 0) }

wd <- file.path(BASE, "results/netID_grn_roux", lab)
dir.create(file.path(wd, "output"), recursive = TRUE, showWarnings = FALSE)
done <- file.path(wd, "prep.rds")
if (file.exists(done)) { cat("SKIP (done):", lab, "\n"); quit(status = 0) }
setwd(wd)

# 1) palantir (robust 版)
if (!file.exists(file.path(wd, "output", "FateRes.h5ad"))) {
  system2(PYPY, c(file.path(BASE, "scripts/fate_dynamic_robust.py"),
                  shQuote(row$h5ad), "celltype", row$root, shQuote(file.path(wd, "output"))),
          wait = TRUE)
}
if (!file.exists(file.path(wd, "output", "FateRes.h5ad"))) {
  cat("PALANTIR FAILED:", lab, "\n"); quit(status = 1)
}

# 2) FateRes -> GEP 与基因集 g
adata_exp <- sc$read_h5ad(file.path(wd, "output", "FateRes.h5ad"))
GEP <- t(reticulate::py_to_r(adata_exp$X))
rownames(GEP) <- rownames(reticulate::py_to_r(adata_exp$var))
colnames(GEP) <- rownames(reticulate::py_to_r(adata_exp$obs))
g <- rownames(GEP)
cat("FateRes loaded | genes:", length(g), "| cells:", ncol(GEP), "\n", flush = TRUE)

# 3) 原始计数 X (与 SVZ 管线一致: 去重 + 过滤全零)
ad <- an$read_h5ad(row$h5ad)
X <- t(as.matrix(ad$X))
colnames(X) <- as.character(reticulate::py_to_r(ad$obs_names$tolist()))
rownames(X) <- as.character(reticulate::py_to_r(ad$var_names$tolist()))
X <- X[!duplicated(rownames(X)), ]
X <- X[, colSums(X) > 0]

# 4) pruneKnn (缓存复用), no_cores=2 防 OOM
t1 <- Sys.time()
vcache <- file.path(wd, "varID_res.rds")
if (file.exists(vcache)) {
  varID_res <- readRDS(vcache)
} else {
  varID_res <- RaceID::pruneKnn(X[g, ], knn = 30, do.prune = TRUE,
                                no_cores = 2, pca.scale = TRUE, FSelect = TRUE)
  saveRDS(varID_res, vcache)
}
cat("pruneKnn:", round(as.numeric(difftime(Sys.time(), t1, units = "mins")), 1), "min\n", flush = TRUE)

# 5) 参数: n<250 全量 sketch + Threshold_Num=0
n_cells <- as.integer(row$n_cells)
if (n_cells < 250) { ncell_adj <- n_cells; threshold_num <- 0 } else {
  ncell_adj <- max(50, min(200, as.integer(n_cells / 3))); threshold_num <- 2 }

saveRDS(list(Xg = X[g, ], varID_res = varID_res, g = g,
             ncell_adj = ncell_adj, threshold_num = threshold_num), done)
cat("ROUX PREP DONE:", lab, "| Xg:", nrow(X[g, ]), "x", ncol(X[g, ]), "\n", flush = TRUE)
