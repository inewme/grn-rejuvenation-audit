# NetID GRN 管线 v2: 单 lineage 全局 GRN (绕过 LineageClassifier/Mclust 脆弱点)
# 背景: 单细胞类型数据无真实谱系分支, NetID 的 per-lineage 拆分对本研究无意义且
#       Mclust(G=5) 在退化 fate 概率上频繁崩溃 (LineageClassifier 内 if/else 两分支相同,
#       单列 fate 也躲不过)。研究需要的是 per celltype x condition 的全局 GRN 用于
#       ctrl vs PR 边差异对比, 故直接复刻 RunNetID 内部步骤并手造单 lineage。
# 步骤 (照抄 RunNetID 源码, 省略其 fate/lineage 部分):
#   1) palantir -> FateRes.h5ad (fate_dynamic_robust.py, 已存在则跳过)
#   2) FateRes 提供 GEP (genes x cells) 与基因集 g
#   3) varID_res <- RaceID::pruneKnn (有缓存则复用)
#   4) skeleton <- NetID:::RunNetID2 (sketch.method="random", Threshold_Num=2, normalize=FALSE)
#   5) 手造单 lineage: fate_prob 单列全 1, LineageClass = list(fate1 = colnames(metaExp))
#   6) FateCausal -> GRN.rds + edges_1.csv
# 断点续跑: GRN.rds 存在则 SKIP
.libPaths(c("D:/program/bioinformaticsEnv/R/library", .libPaths()))
Sys.setenv(RETICULATE_PYTHON = "D:/program/bioinformaticsEnv/envs/mptr/python.exe")
suppressMessages({library(NetID); library(SingleCellExperiment); library(SummarizedExperiment); library(reticulate)})
PYPY <- "D:/program/bioinformaticsEnv/envs/mptr/python.exe"
BASE <- "D:/code/bioinformatics/yinguojiyintiaokongwangluo"
TF <- read.csv(file.path(BASE, "tools/NetID_package/vignettes/mouse-tfs.csv"), header = TRUE)
use_python(PYPY, required = TRUE)
sc <- import("scanpy", convert = FALSE)

man <- read.csv(file.path(BASE, "data/metacells/manifest.csv"), stringsAsFactors = FALSE)

for (i in seq_len(nrow(man))) {
  row <- man[i, ]
  lab <- gsub("[|]", "_", row$label)
  wd <- file.path(BASE, "results", "netID_grn", lab)
  done <- file.path(wd, "GRN.rds")
  if (file.exists(done)) { cat("SKIP (done):", lab, "\n", flush = TRUE); next }
  cat("\n==== RUN:", lab, "| n_cells:", row$n_cells, "====\n", flush = TRUE)
  dir.create(file.path(wd, "output"), recursive = TRUE, showWarnings = FALSE)
  setwd(wd)
  t0 <- Sys.time()

  # 1) palantir
  if (!file.exists(file.path(wd, "output", "FateRes.h5ad"))) {
    system2(PYPY, c(file.path(BASE, "scripts/fate_dynamic_robust.py"),
                    shQuote(row$h5ad), "celltype", row$root, shQuote(file.path(wd, "output"))),
            wait = TRUE)
  }
  if (!file.exists(file.path(wd, "output", "FateRes.h5ad"))) { cat("PALANTIR FAILED:", lab, "\n", flush = TRUE); next }

  # 2) FateRes -> GEP 与基因集 g (照抄 RunNetID dynamicInfer 分支)
  adata_exp <- sc$read_h5ad("./output/FateRes.h5ad")
  GEP <- t(reticulate::py_to_r(adata_exp$X))
  rownames(GEP) <- rownames(reticulate::py_to_r(adata_exp$var))
  colnames(GEP) <- rownames(reticulate::py_to_r(adata_exp$obs))
  g <- rownames(GEP)
  cat("FateRes loaded | genes:", length(g), "| cells:", ncol(GEP), "\n", flush = TRUE)

  # 3) SCE -> X (原始计数), 过滤后取 X[g,]
  an <- reticulate::import("anndata", convert = TRUE)
  ad <- an$read_h5ad(row$h5ad)
  X <- t(as.matrix(ad$X))  # genes x cells
  cells <- as.character(reticulate::py_to_r(ad$obs_names$tolist()))
  genes_r <- as.character(reticulate::py_to_r(ad$var_names$tolist()))
  colnames(X) <- cells; rownames(X) <- genes_r
  cd <- data.frame(celltype = as.character(ad$obs$celltype), row.names = cells)
  sce <- SingleCellExperiment(assays = list(spliced = X), colData = cd)
  X <- as.matrix(SummarizedExperiment::assays(sce)$spliced)
  X <- X[!duplicated(rownames(X)), ]
  X <- X[, colSums(X) > 0]

  # 4) varID_res (缓存复用) + skeleton
  t1 <- Sys.time()
  if (file.exists("varID_res.rds")) {
    cat("Reuse cached varID_res.rds\n", flush = TRUE)
    varID_res <- readRDS("varID_res.rds")
  } else {
    varID_res <- RaceID::pruneKnn(X[g, ], knn = 30, do.prune = TRUE,
                                  no_cores = 2, pca.scale = TRUE, FSelect = TRUE)
    saveRDS(varID_res, "varID_res.rds")
  }
  cat("pruneKnn:", round(as.numeric(difftime(Sys.time(), t1, units = "mins")), 1), "min\n", flush = TRUE)

  # 小数据集 (<200 细胞): 全量 sketch + Threshold_Num=0 (过滤条件为 count > Threshold_Num,
  # 须 >=1 条边保留), 否则稀疏小数据过滤后 meta cells 为空或 < L=30 导致 iLasso 越界
  if (row$n_cells < 250) {
    ncell_adj <- row$n_cells; threshold_num <- 0
  } else {
    ncell_adj <- max(50, min(200, as.integer(row$n_cells / 3))); threshold_num <- 2
  }
  t2 <- Sys.time()
  skeleton <- try(NetID:::RunNetID2(spliced = X[g, ], varID_obj = varID_res,
                                    var = FALSE, sampled_cells = NULL,
                                    sketch.method = "random", n_cell = ncell_adj, ndim = 30,
                                    Threshold_Num = threshold_num, regulators = intersect(TF[,1], g),
                                    targets = intersect(TF[,1], g),
                                    normalize = FALSE, prior_net = NULL), silent = TRUE)
  if (inherits(skeleton, "try-error")) {
    cat("RunNetID2 FAILED:", lab, "\n"); cat(as.character(skeleton), "\n", flush = TRUE); next
  }
  cat("RunNetID2:", round(as.numeric(difftime(Sys.time(), t2, units = "mins")), 1),
      "min | meta cells:", ncol(skeleton$metaExp), "\n", flush = TRUE)

  # 5) 手造单 lineage (全部 meta cells)
  fate_prob <- matrix(1, nrow = ncol(GEP), ncol = 1,
                      dimnames = list(colnames(GEP), "fate1"))
  pseudotime <- reticulate::py_to_r(adata_exp$obs)$pseudotime
  names(pseudotime) <- rownames(reticulate::py_to_r(adata_exp$obs))
  dyn.out <- list(
    skeleton = skeleton, varID_res = varID_res, GEP = GEP,
    fate_prob = fate_prob,
    LineageClass = list(fate1 = colnames(skeleton$metaExp)),
    pseudotime = pseudotime
  )

  # 6) FateCausal
  t3 <- Sys.time()
  GRN <- try(FateCausal(dyn.out, L = 30, n.cores = 1), silent = TRUE)
  if (inherits(GRN, "try-error")) {
    cat("FateCausal FAILED:", lab, "\n"); cat(as.character(GRN), "\n", flush = TRUE); next
  }
  cat("FateCausal:", round(as.numeric(difftime(Sys.time(), t3, units = "mins")), 1), "min\n", flush = TRUE)

  saveRDS(GRN, done)
  for (j in seq_along(GRN)) {
    el <- try(as.data.frame(as.table(as.matrix(GRN[[j]]))), silent = TRUE)
    if (!inherits(el, "try-error")) {
      write.csv(el, file.path(wd, sprintf("edges_%d.csv", j)), row.names = FALSE)
    }
  }
  cat("DONE:", lab, "| total", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n", flush = TRUE)
}
cat("ALL_GRN_RUNS_FINISHED\n")
