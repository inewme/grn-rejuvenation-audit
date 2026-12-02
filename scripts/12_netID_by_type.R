# NetID GRN 正式管线: 逐细胞类型 x 条件 (metacell)
# 顺序: manifest.csv 前 10 个 (优先类型在前), 每个独立工作目录, 可断点续跑
.libPaths(c("D:/program/bioinformaticsEnv/R/library", .libPaths()))
Sys.setenv(RETICULATE_PYTHON = "D:/program/bioinformaticsEnv/envs/mptr/python.exe")
suppressMessages({library(NetID); library(SingleCellExperiment); library(SummarizedExperiment)})
PYPY <- "D:/program/bioinformaticsEnv/envs/mptr/python.exe"
BASE <- "D:/code/bioinformatics/yinguojiyintiaokongwangluo"
TF <- read.csv(file.path(BASE, "tools/NetID_package/vignettes/mouse-tfs.csv"), header = TRUE)

man <- read.csv(file.path(BASE, "data/metacells/manifest.csv"), stringsAsFactors = FALSE)

for (i in seq_len(nrow(man))) {
  row <- man[i, ]
  lab <- gsub("[|]", "_", row$label)
  wd <- file.path(BASE, "results", "netID_grn", lab)
  done <- file.path(wd, "GRN.rds")
  if (file.exists(done)) { cat("SKIP (done):", lab, "\n"); next }
  cat("\n==== RUN:", lab, "| n_cells:", row$n_cells, "| meta:", row$n_meta, "====\n", flush = TRUE)
  dir.create(file.path(wd, "output"), recursive = TRUE, showWarnings = FALSE)
  setwd(wd)

  t0 <- Sys.time()
  # 1) metacell h5ad -> palantir (FateRes.h5ad); 已有则跳过
  if (!file.exists(file.path(wd, "output", "FateRes.h5ad"))) {
    system2(PYPY, c(file.path(BASE, "scripts/fate_dynamic_robust.py"),
                    shQuote(row$h5ad), "celltype", row$root, shQuote(file.path(wd, "output"))),
            wait = TRUE)
  }
  if (!file.exists(file.path(wd, "output", "FateRes.h5ad"))) {
    cat("PALANTIR FAILED:", lab, "\n"); next
  }
  cat("palantir:", round(as.numeric(difftime(Sys.time(), t0, units="mins")),1), "min\n", flush = TRUE)

  # 2) h5ad -> SCE (genes x metacells, spliced assay)
  an <- reticulate::import("anndata", convert = TRUE)
  ad <- an$read_h5ad(row$h5ad)
  X <- t(as.matrix(ad$X))  # genes x metacells
  cells <- as.character(reticulate::py_to_r(ad$obs_names$tolist()))
  genes_r <- as.character(reticulate::py_to_r(ad$var_names$tolist()))
  colnames(X) <- cells
  rownames(X) <- genes_r
  cd <- data.frame(celltype = as.character(ad$obs$celltype), row.names = cells)
  sce <- SingleCellExperiment(assays = list(spliced = X), colData = cd)

  # 3) RunNetID + FateCausal
  t1 <- Sys.time()
  ncell_adj <- max(50, min(200, as.integer(row$n_cells / 3)))
  dyn.out <- try(RunNetID(sce, knn = 30, regulators = TF[,1], targets = TF[,1],
                          netID_params = list(normalize = FALSE, n_cell = ncell_adj),
                          dynamicInfer = TRUE, velo = FALSE, no_cores = 2), silent = TRUE)
  if (inherits(dyn.out, "try-error")) { cat("RunNetID FAILED:", lab, "\n"); cat(as.character(dyn.out), "\n", flush = TRUE); next }
  cat("RunNetID:", round(as.numeric(difftime(Sys.time(), t1, units="mins")),1), "min\n", flush = TRUE)

  t2 <- Sys.time()
  GRN <- try(FateCausal(dyn.out, L = 30, n.cores = 1), silent = TRUE)
  if (inherits(GRN, "try-error")) { cat("FateCausal FAILED:", lab, "\n"); next }
  cat("FateCausal:", round(as.numeric(difftime(Sys.time(), t2, units="mins")),1), "min\n", flush = TRUE)

  saveRDS(GRN, done)
  # 尽力导出边表
  for (j in seq_along(GRN)) {
    el <- try(as.data.frame(as.table(as.matrix(GRN[[j]]))), silent = TRUE)
    if (!inherits(el, "try-error")) {
      write.csv(el, file.path(wd, sprintf("edges_%d.csv", j)), row.names = FALSE)
    }
  }
  cat("DONE:", lab, "| total", round(as.numeric(difftime(Sys.time(), t0, units="mins")),1), "min\n", flush = TRUE)
}
cat("ALL_GRN_RUNS_FINISHED\n")
