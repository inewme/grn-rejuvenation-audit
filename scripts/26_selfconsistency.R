# 关键对照实验: 同一条件两次独立推理 (不同随机种子) 的自稳定性
# 若 self-Jaccard ~ 跨条件 Jaccard (~0.05), 则网络由推断噪声主导;
# 若 self-Jaccard >> 跨条件, 则 ctrl/PR 差异可信。
# 用 Oligodendrocyte_old_control (中等大小 ~2min/run) 测试
.libPaths(c("D:/program/bioinformaticsEnv/R/library", .libPaths()))
Sys.setenv(RETICULATE_PYTHON = "D:/program/bioinformaticsEnv/envs/mptr/python.exe")
suppressMessages({library(NetID); library(SingleCellExperiment); library(SummarizedExperiment); library(reticulate)})
BASE <- "D:/code/bioinformatics/yinguojiyintiaokongwangluo"
TF <- read.csv(file.path(BASE, "tools/NetID_package/vignettes/mouse-tfs.csv"), header = TRUE)
use_python(Sys.getenv("RETICULATE_PYTHON"), required = TRUE)
sc <- import("scanpy", convert = FALSE)

wd <- file.path(BASE, "results/netID_grn/Oligodendrocyte_old_control")
setwd(wd)
row <- list(n_cells = 361)
ncell_adj <- max(50, min(200, as.integer(row$n_cells / 3))); threshold_num <- 2

# 输入数据 (与 12b 相同)
adata_exp <- sc$read_h5ad("./output/FateRes.h5ad")
GEP <- t(reticulate::py_to_r(adata_exp$X))
rownames(GEP) <- rownames(reticulate::py_to_r(adata_exp$var))
colnames(GEP) <- rownames(reticulate::py_to_r(adata_exp$obs))
g <- rownames(GEP)
an <- reticulate::import("anndata", convert = TRUE)
ad <- an$read_h5ad(file.path(BASE, "data/metacells/Oligodendrocyte_old_control_cells.h5ad"))
X <- t(as.matrix(ad$X))
cells <- as.character(reticulate::py_to_r(ad$obs_names$tolist()))
genes_r <- as.character(reticulate::py_to_r(ad$var_names$tolist()))
colnames(X) <- cells; rownames(X) <- genes_r
X <- X[, colSums(X) > 0]
varID_res <- readRDS("varID_res.rds")

run_once <- function(seed) {
  set.seed(seed)  # 同时控制 sketch 采样与 GENIE3 森林
  sk <- NetID:::RunNetID2(spliced = X[g, ], varID_obj = varID_res,
                          var = FALSE, sampled_cells = NULL, sketch.method = "random",
                          n_cell = ncell_adj, ndim = 30, Threshold_Num = threshold_num,
                          regulators = intersect(TF[,1], g), targets = intersect(TF[,1], g),
                          normalize = FALSE, prior_net = NULL)
  fate_prob <- matrix(1, nrow = ncol(GEP), ncol = 1, dimnames = list(colnames(GEP), "fate1"))
  dyn.out <- list(skeleton = sk, varID_res = varID_res, GEP = GEP,
                  fate_prob = fate_prob, LineageClass = list(fate1 = colnames(sk$metaExp)),
                  pseudotime = rep(0, ncol(GEP)))
  grn <- FateCausal(dyn.out, L = 30, n.cores = 1)
  as.matrix(grn$grn[[1]])
}

cat("run A (seed 1)...\n", flush = TRUE); t0 <- Sys.time()
mA <- run_once(1)
cat("  done", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min, dim:", nrow(mA), "\n", flush = TRUE)
cat("run B (seed 999)...\n", flush = TRUE); t1 <- Sys.time()
mB <- run_once(999)
cat("  done", round(as.numeric(difftime(Sys.time(), t1, units = "mins")), 1), "min, dim:", nrow(mB), "\n", flush = TRUE)

tfs <- intersect(colnames(mA), colnames(mB))
a <- mA[tfs, tfs]; b <- mB[tfs, tfs]
both <- a != 0 & b != 0
jacc <- sum(both) / sum(a != 0 | b != 0)
corv <- if (sum(both) > 10) cor(a[both], b[both]) else NA
ta <- head(order(-abs(a)), 1000); tb <- head(order(-abs(b)), 1000)
cat(sprintf("\nSELF-CONSISTENCY (Oligodendrocyte_old_control): jaccard=%.3f cor=%.3f top1000_overlap=%.3f\n",
            jacc, corv, length(intersect(ta, tb)) / 1000), flush = TRUE)
cat("(对比: 跨条件 ctrl vs PR jaccard=0.034, top1000_overlap=0.007)\n")
saveRDS(list(A = mA, B = mB), file.path(BASE, "results/grn_diff/OL_ctrl_selfconsistency.rds"))
