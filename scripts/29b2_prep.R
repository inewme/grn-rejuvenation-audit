# 每 run 一次性数据准备 -> prep.rds (29c 每 seed 进程秒级加载, 避免重复 python 读盘)
# 用法: Rscript 29b2_prep.R <label>
.libPaths(c("D:/program/bioinformaticsEnv/R/library", .libPaths()))
Sys.setenv(RETICULATE_PYTHON = "D:/program/bioinformaticsEnv/envs/mptr/python.exe")
suppressMessages({library(SingleCellExperiment); library(SummarizedExperiment); library(reticulate)})
BASE <- "D:/code/bioinformatics/yinguojiyintiaokongwangluo"
use_python(Sys.getenv("RETICULATE_PYTHON"), required = TRUE)
sc <- import("scanpy", convert = FALSE)
an <- reticulate::import("anndata", convert = TRUE)

args <- commandArgs(trailingOnly = TRUE)
lab <- args[1]
man <- read.csv(file.path(BASE, "data/metacells/manifest.csv"), stringsAsFactors = FALSE)
row <- man[gsub("[|]", "_", man$label) == lab, ]
if (nrow(row) == 0) { cat("LABEL NOT FOUND:", lab, "\n"); quit(status = 1) }
old_wd <- file.path(BASE, "results/netID_grn", lab)
new_wd <- file.path(BASE, "results/netID_grn_ensemble", lab)
dir.create(new_wd, recursive = TRUE, showWarnings = FALSE)

adata_exp <- sc$read_h5ad(file.path(old_wd, "output", "FateRes.h5ad"))
GEP <- t(reticulate::py_to_r(adata_exp$X))
rownames(GEP) <- rownames(reticulate::py_to_r(adata_exp$var))
colnames(GEP) <- rownames(reticulate::py_to_r(adata_exp$obs))
g <- rownames(GEP)

ad <- an$read_h5ad(row$h5ad)
X <- t(as.matrix(ad$X))
colnames(X) <- as.character(reticulate::py_to_r(ad$obs_names$tolist()))
rownames(X) <- as.character(reticulate::py_to_r(ad$var_names$tolist()))
X <- X[!duplicated(rownames(X)), ]
X <- X[, colSums(X) > 0]

varID_res <- readRDS(file.path(old_wd, "varID_res.rds"))
if (row$n_cells < 250) { ncell_adj <- row$n_cells; threshold_num <- 0 } else {
  ncell_adj <- max(50, min(200, as.integer(row$n_cells / 3))); threshold_num <- 2 }

saveRDS(list(Xg = X[g, ], varID_res = varID_res, g = g,
             ncell_adj = ncell_adj, threshold_num = threshold_num),
        file.path(new_wd, "prep.rds"))
cat("PREP DONE:", lab, "| Xg:", nrow(X[g, ]), "x", ncol(X[g, ]), "\n")
