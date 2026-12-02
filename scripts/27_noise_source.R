# 定位噪声主源: 固定 sketch (sampled_cells 相同) 只变 GENIE3 种子
# 若稳定性大幅回升 → GENIE3 种子是主因 (增树即可); 否则 sketch 采样是主因 (需 bootstrap)
.libPaths(c("D:/program/bioinformaticsEnv/R/library", .libPaths()))
Sys.setenv(RETICULATE_PYTHON = "D:/program/bioinformaticsEnv/envs/mptr/python.exe")
suppressMessages({library(NetID); library(SingleCellExperiment); library(SummarizedExperiment); library(reticulate)})
BASE <- "D:/code/bioinformatics/yinguojiyintiaokongwangluo"
TF <- read.csv(file.path(BASE, "tools/NetID_package/vignettes/mouse-tfs.csv"), header = TRUE)
use_python(Sys.getenv("RETICULATE_PYTHON"), required = TRUE)

wd <- file.path(BASE, "results/netID_grn/Oligodendrocyte_old_control"); setwd(wd)
adata_exp <- NULL  # skeleton 阶段不需要 GEP
an <- reticulate::import("anndata", convert = TRUE)
ad <- an$read_h5ad(file.path(BASE, "data/metacells/Oligodendrocyte_old_control_cells.h5ad"))
X <- t(as.matrix(ad$X))
colnames(X) <- as.character(reticulate::py_to_r(ad$obs_names$tolist()))
rownames(X) <- as.character(reticulate::py_to_r(ad$var_names$tolist()))
X <- X[, colSums(X) > 0]
varID_res <- readRDS("varID_res.rds")
ncell_adj <- 120; threshold_num <- 2

run_skeleton <- function(seed, fixed_sample = NULL) {
  set.seed(seed)
  NetID:::RunNetID2(spliced = X, varID_obj = varID_res, var = FALSE,
                    sampled_cells = fixed_sample, sketch.method = "random",
                    n_cell = ncell_adj, ndim = 30, Threshold_Num = threshold_num,
                    regulators = intersect(TF[,1], rownames(X)),
                    targets = intersect(TF[,1], rownames(X)),
                    normalize = FALSE, prior_net = NULL)
}

cat("[1] 先跑一次获取固定 sketch...\n", flush = TRUE)
sk0 <- run_skeleton(42)
fixed_cells <- sk0$metaCells

cat("[2] 固定 sketch, seed 42 vs 999 (仅 GENIE3 种子不同)...\n", flush = TRUE)
sA <- run_skeleton(42, fixed_cells)$skeleton
sB <- run_skeleton(999, fixed_cells)$skeleton
cat("[3] sketch 也不同: seed 7 vs 999 (双随机源)...\n", flush = TRUE)
sC <- run_skeleton(7)$skeleton

cmp <- function(m1, m2, tag) {
  tfs <- intersect(rownames(m1), rownames(m2))
  a <- m1[tfs, tfs] != 0; b <- m2[tfs, tfs] != 0
  both <- a & b
  cat(sprintf("%-28s jaccard=%.3f overlap=%d\n", tag,
              sum(both) / sum(a | b), sum(both)), flush = TRUE)
}
cmp(sA, sB, "fixed-sketch (GENIE3 only)")
cmp(sA, sC, "both-random")
cmp(sB, sC, "both-random (vs B)")
