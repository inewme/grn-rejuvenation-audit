# 调试: RunNetID2 g_net 全零的原因 (对比 12b 与诊断脚本的输入差异)
.libPaths(c("D:/program/bioinformaticsEnv/R/library", .libPaths()))
Sys.setenv(RETICULATE_PYTHON = "D:/program/bioinformaticsEnv/envs/mptr/python.exe")
suppressMessages({library(NetID); library(SingleCellExperiment); library(SummarizedExperiment); library(reticulate)})
BASE <- "D:/code/bioinformatics/yinguojiyintiaokongwangluo"
TF <- read.csv(file.path(BASE, "tools/NetID_package/vignettes/mouse-tfs.csv"), header = TRUE)
use_python(Sys.getenv("RETICULATE_PYTHON"), required = TRUE)
sc <- import("scanpy", convert = FALSE)

wd <- file.path(BASE, "results/netID_grn/Oligodendrocyte_old_control"); setwd(wd)
adata_exp <- sc$read_h5ad("./output/FateRes.h5ad")
GEP <- t(reticulate::py_to_r(adata_exp$X))
rownames(GEP) <- rownames(reticulate::py_to_r(adata_exp$var))
colnames(GEP) <- rownames(reticulate::py_to_r(adata_exp$obs))
g <- rownames(GEP)
cat("g (FateRes) genes:", length(g), "\n", flush = TRUE)

an <- reticulate::import("anndata", convert = TRUE)
ad <- an$read_h5ad(file.path(BASE, "data/metacells/Oligodendrocyte_old_control_cells.h5ad"))
X <- t(as.matrix(ad$X))
colnames(X) <- as.character(reticulate::py_to_r(ad$obs_names$tolist()))
rownames(X) <- as.character(reticulate::py_to_r(ad$var_names$tolist()))
X <- X[!duplicated(rownames(X)), ]
X <- X[, colSums(X) > 0]
cat("X dim:", nrow(X), "x", ncol(X), "\n", flush = TRUE)

varID_res <- readRDS("varID_res.rds")
cat("varID_res NN dim:", paste(dim(varID_res$NN), collapse = "x"), "\n", flush = TRUE)

set.seed(42)
sk <- NetID:::RunNetID2(spliced = X[g, ], varID_obj = varID_res, var = FALSE,
                        sampled_cells = NULL, sketch.method = "random",
                        n_cell = 120, ndim = 30, Threshold_Num = 2,
                        regulators = intersect(TF[, 1], g),
                        targets = intersect(TF[, 1], g),
                        normalize = FALSE, prior_net = NULL)
cat("skeleton sum:", sum(sk$skeleton != 0), "| g_net sum:", sum(sk$g_net != 0),
    "| GENIE3_net max:", max(sk$GENIE3_net), "\n", flush = TRUE)
cat("metaExp dim:", paste(dim(sk$metaExp), collapse = "x"), "\n", flush = TRUE)
