# NetID 完整管线冒烟测试 v2: (palantir robust python) -> RunNetID -> FateCausal
.libPaths(c("D:/program/bioinformaticsEnv/R/library", .libPaths()))
Sys.setenv(RETICULATE_PYTHON = "D:/program/bioinformaticsEnv/envs/mptr/python.exe")
suppressMessages({library(NetID); library(SingleCellExperiment); library(SummarizedExperiment)})

wd <- "D:/code/bioinformatics/yinguojiyintiaokongwangluo/results/netID_smoke"
dir.create(file.path(wd, "output"), recursive = TRUE, showWarnings = FALSE)
src <- "D:/code/bioinformatics/yinguojiyintiaokongwangluo/tools/NetID_package/vignettes/varID_res.rds"
if (file.exists(src) && !file.exists(file.path(wd, "varID_res.rds"))) {
  file.copy(src, file.path(wd, "varID_res.rds")); cat("varID cache copied\n")
}
setwd(wd)
PYPY <- "D:/program/bioinformaticsEnv/envs/mptr/python.exe"

sce <- readRDS("D:/code/bioinformatics/yinguojiyintiaokongwangluo/tools/NetID_package/vignettes/blood_sce.rds")
TF <- read.csv("D:/code/bioinformatics/yinguojiyintiaokongwangluo/tools/NetID_package/vignettes/mouse-tfs.csv", header = TRUE)
cat("cells:", dim(sce)[2], " TFs:", nrow(TF), "\n")

# 1) 导出 h5ad 供 python palantir 使用
if (!file.exists(file.path(wd, "input.h5ad"))) {
  an <- reticulate::import("anndata", convert = TRUE)
  X <- t(as.matrix(assays(sce)$spliced))  # cells x genes
  obs <- data.frame(celltype = as.character(SingleCellExperiment::colData(sce)$celltype))
  rownames(obs) <- colnames(sce)
  var <- data.frame(row.names = rownames(sce))  # 必须带基因名，否则下游对不上
  adata <- an$AnnData(X = X, obs = obs, var = var)
  adata$write(file.path(wd, "input.h5ad"))
  cat("input.h5ad written\n")
}

# 2) palantir（ARPACK 兜底版）
t0 <- Sys.time()
system2(PYPY, c("D:/code/bioinformatics/yinguojiyintiaokongwangluo/scripts/fate_dynamic_robust.py",
                shQuote(file.path(wd, "input.h5ad")), "celltype", "TGATACGTGCTAGGAGCTT",
                shQuote(file.path(wd, "output"))), wait = TRUE)
stopifnot(file.exists(file.path(wd, "output", "FateRes.h5ad")))
cat("palantir done in", round(as.numeric(difftime(Sys.time(), t0, units="mins")),1), "min\n")

# 3) RunNetID，读回 FateRes.h5ad
t0 <- Sys.time()
dyn.out <- RunNetID(sce, regulators = TF[,1], targets = TF[,1],
                    netID_params = list(normalize = FALSE),
                    dynamicInfer = TRUE, velo = FALSE, no_cores = 2)
cat("RunNetID done in", round(as.numeric(difftime(Sys.time(), t0, units="mins")),1), "min\n")

# 4) FateCausal
t0 <- Sys.time()
GRN <- FateCausal(dyn.out, L = 30, n.cores = 1)  # Windows 不支持 mclapply 多核
cat("FateCausal done in", round(as.numeric(difftime(Sys.time(), t0, units="mins")),1), "min\n")

cat("GRN list length:", length(GRN), "\n")
saveRDS(GRN, file.path(wd, "smoke_GRN.rds"))
cat("SMOKE TEST PASSED\n")
