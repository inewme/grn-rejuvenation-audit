# myo fate prep: palantir -> pruneKnn -> prep.rds (31_roux_fate_prep.R 的 myo 版)
# 用法: Rscript 54b_myofate_prep.R <label>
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
man <- read.csv(file.path(BASE, "data/myo_grn/manifest_myo.csv"), stringsAsFactors = FALSE)
row <- man[man$label == lab, ]
if (nrow(row) == 0 || is.na(row$skip[1]) || row$skip[1] != "ok") { cat("SKIP (manifest):", lab, "\n"); quit(status = 0) }

wd <- file.path(BASE, "results/netID_grn_myo", lab)
dir.create(file.path(wd, "output"), recursive = TRUE, showWarnings = FALSE)
done <- file.path(wd, "prep.rds")
if (file.exists(done)) { cat("SKIP (done):", lab, "\n"); quit(status = 0) }
setwd(wd)

if (!file.exists(file.path(wd, "output", "FateRes.h5ad"))) {
  system2(PYPY, c(file.path(BASE, "scripts/fate_dynamic_robust.py"),
                  shQuote(row$h5ad), "celltype", row$root, shQuote(file.path(wd, "output"))),
          wait = TRUE)
}
if (!file.exists(file.path(wd, "output", "FateRes.h5ad"))) {
  cat("PALANTIR FAILED:", lab, "\n"); quit(status = 1)
}

adata_exp <- sc$read_h5ad(file.path(wd, "output", "FateRes.h5ad"))
GEP <- t(reticulate::py_to_r(adata_exp$X))
rownames(GEP) <- rownames(reticulate::py_to_r(adata_exp$var))
colnames(GEP) <- rownames(reticulate::py_to_r(adata_exp$obs))
g <- rownames(GEP)
cat("FateRes loaded | genes:", length(g), "| cells:", ncol(GEP), "\n", flush = TRUE)

ad <- an$read_h5ad(row$h5ad)
X <- t(as.matrix(ad$X))
colnames(X) <- as.character(reticulate::py_to_r(ad$obs_names$tolist()))
rownames(X) <- as.character(reticulate::py_to_r(ad$var_names$tolist()))
X <- X[!duplicated(rownames(X)), ]
X <- X[, colSums(X) > 0]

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

n_cells <- as.integer(row$n_cells)
if (n_cells < 250) { ncell_adj <- n_cells; threshold_num <- 0 } else {
  ncell_adj <- max(50, min(200, as.integer(n_cells / 3))); threshold_num <- 2 }

saveRDS(list(Xg = X[g, ], varID_res = varID_res, g = g,
             ncell_adj = ncell_adj, threshold_num = threshold_num), done)
cat("MYO PREP DONE:", lab, "| Xg:", nrow(X[g, ]), "x", ncol(X[g, ]), "\n", flush = TRUE)
