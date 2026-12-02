# GRN bootstrap 集成管线: 每跑 5 个 seed 的 RunNetID2, 共识骨架(边频率>=3/5)后跑一次 FateCausal
# 噪声定位结论 (scripts/27): sketch 随机采样是主噪声源 (固定 sketch jaccard=0.485 vs 双随机 0.110)
# 产出: results/netID_grn_ensemble/<type>_<cond>/
#   freq_edges.csv  (TF 对, 检测频率, 平均 GENIE3 importance)
#   GRN.rds         (FateCausal on consensus skeleton)
#   edges.csv / edges_signed.csv
# 断点续跑: GRN.rds 存在则 SKIP
.libPaths(c("D:/program/bioinformaticsEnv/R/library", .libPaths()))
Sys.setenv(RETICULATE_PYTHON = "D:/program/bioinformaticsEnv/envs/mptr/python.exe")
suppressMessages({library(NetID); library(SingleCellExperiment); library(SummarizedExperiment); library(reticulate)})
PYPY <- "D:/program/bioinformaticsEnv/envs/mptr/python.exe"
BASE <- "D:/code/bioinformatics/yinguojiyintiaokongwangluo"
TF <- read.csv(file.path(BASE, "tools/NetID_package/vignettes/mouse-tfs.csv"), header = TRUE)
use_python(PYPY, required = TRUE)
sc <- import("scanpy", convert = FALSE)
NSEED <- 5
MIN_FREQ <- 3
SEEDS <- c(11, 101, 1001, 4242, 987654)

# 支持单 run 调用 (Windows 内存治理: 每 run 独立进程, 退出即释放)
# 用法: Rscript 29_grn_ensemble.R "<label>"; 无参数则顺序跑全部
args <- commandArgs(trailingOnly = TRUE)

man <- read.csv(file.path(BASE, "data/metacells/manifest.csv"), stringsAsFactors = FALSE)
if (length(args) > 0) {
  man <- man[gsub("[|]", "_", man$label) == args[1], ]
  if (nrow(man) == 0) { cat("LABEL NOT FOUND:", args[1], "\n"); quit(status = 1) }
}

for (i in seq_len(nrow(man))) {
  row <- man[i, ]
  lab <- gsub("[|]", "_", row$label)
  old_wd <- file.path(BASE, "results/netID_grn", lab)          # 复用 varID_res / FateRes 缓存
  new_wd <- file.path(BASE, "results/netID_grn_ensemble", lab)
  done <- file.path(new_wd, "GRN.rds")
  if (file.exists(done)) { cat("SKIP (done):", lab, "\n", flush = TRUE); next }
  cat("\n==== ENSEMBLE RUN:", lab, "| n_cells:", row$n_cells, "====\n", flush = TRUE)
  dir.create(new_wd, recursive = TRUE, showWarnings = FALSE)
  t0 <- Sys.time()

  # 1) palantir (复用旧管线产物; 不存在才重跑)
  if (!file.exists(file.path(old_wd, "output", "FateRes.h5ad"))) {
    dir.create(file.path(old_wd, "output"), recursive = TRUE, showWarnings = FALSE)
    system2(PYPY, c(file.path(BASE, "scripts/fate_dynamic_robust.py"),
                    shQuote(row$h5ad), "celltype", row$root,
                    shQuote(file.path(old_wd, "output"))), wait = TRUE)
  }

  # 2) 输入数据 (与 12b 完全一致)
  setwd(old_wd)
  adata_exp <- sc$read_h5ad("./output/FateRes.h5ad")
  GEP <- t(reticulate::py_to_r(adata_exp$X))
  rownames(GEP) <- rownames(reticulate::py_to_r(adata_exp$var))
  colnames(GEP) <- rownames(reticulate::py_to_r(adata_exp$obs))
  g <- rownames(GEP)
  an <- reticulate::import("anndata", convert = TRUE)
  ad <- an$read_h5ad(row$h5ad)
  X <- t(as.matrix(ad$X))
  cells <- as.character(reticulate::py_to_r(ad$obs_names$tolist()))
  genes_r <- as.character(reticulate::py_to_r(ad$var_names$tolist()))
  colnames(X) <- cells; rownames(X) <- genes_r
  X <- X[!duplicated(rownames(X)), ]
  X <- X[, colSums(X) > 0]
  varID_res <- readRDS(file.path(old_wd, "varID_res.rds"))

  if (row$n_cells < 250) {
    ncell_adj <- row$n_cells; threshold_num <- 0
  } else {
    ncell_adj <- max(50, min(200, as.integer(row$n_cells / 3))); threshold_num <- 2
  }

  # 3) N 个 seed 的骨架推理
  t1 <- Sys.time()
  sk_list <- list()
  for (k in seq_along(SEEDS)) {
    set.seed(SEEDS[k])
    sk_list[[k]] <- try(NetID:::RunNetID2(spliced = X[g, ], varID_obj = varID_res,
                                          var = FALSE, sampled_cells = NULL,
                                          sketch.method = "random", n_cell = ncell_adj,
                                          ndim = 30, Threshold_Num = threshold_num,
                                          regulators = intersect(TF[, 1], g),
                                          targets = intersect(TF[, 1], g),
                                          normalize = FALSE, prior_net = NULL), silent = TRUE)
    if (inherits(sk_list[[k]], "try-error")) {
      cat("seed", SEEDS[k], "FAILED\n", flush = TRUE); sk_list[[k]] <- NULL
    } else {
      cat("  seed", SEEDS[k], ": edges =", sum(sk_list[[k]]$skeleton != 0),
          "| meta cells =", ncol(sk_list[[k]]$metaExp), "\n", flush = TRUE)
    }
  }
  sk_list <- Filter(Negate(is.null), sk_list)
  if (length(sk_list) < 3) { cat("ENSEMBLE FAILED (too few seeds):", lab, "\n", flush = TRUE); next }

  # 4) 共识骨架: 对齐到 TF 全集, 频率 = 出现次数/N
  tfs_all <- sort(unique(unlist(lapply(sk_list, function(sk) rownames(sk$skeleton)))))
  freq <- matrix(0, length(tfs_all), length(tfs_all), dimnames = list(tfs_all, tfs_all))
  imp_sum <- freq  # 平均 GENIE3 importance (骨架边上的)
  for (sk in sk_list) {
    m <- sk$skeleton[tfs_all, tfs_all]
    gm <- sk$GENIE3_net[tfs_all, tfs_all]
    freq <- freq + (m != 0)
    imp_sum <- imp_sum + gm
  }
  n_ok <- length(sk_list)
  freq_avg <- freq / n_ok
  imp_avg <- imp_sum / n_ok
  consensus <- freq_avg >= MIN_FREQ / NSEED
  cat("consensus edges:", sum(consensus), "of", sum(freq > 0), "union edges\n", flush = TRUE)

  # 频率表导出
  el <- which(freq > 0, arr.ind = TRUE)
  fdf <- data.frame(target = tfs_all[el[, 1]], regulator = tfs_all[el[, 2]],
                    freq = freq_avg[el], mean_imp = imp_avg[el])
  fdf <- fdf[order(-fdf$freq, -fdf$mean_imp), ]
  write.csv(fdf, file.path(new_wd, "freq_edges.csv"), row.names = FALSE)

  # 5) 对共识骨架跑一次 FateCausal (skeleton=共识0/1, GENIE3_net=平均 importance)
  sk_ref <- sk_list[[1]]
  sk_ens <- list(skeleton = consensus * 1, g_c = imp_avg * consensus,
                 GENIE3_net = imp_avg, metaExp = sk_ref$metaExp,
                 metaCells = sk_ref$metaCells, y.final = sk_ref$y.final)
  fate_prob <- matrix(1, nrow = ncol(GEP), ncol = 1, dimnames = list(colnames(GEP), "fate1"))
  pseudotime <- reticulate::py_to_r(adata_exp$obs)$pseudotime
  names(pseudotime) <- rownames(reticulate::py_to_r(adata_exp$obs))
  dyn.out <- list(skeleton = sk_ens, varID_res = varID_res, GEP = GEP,
                  fate_prob = fate_prob,
                  LineageClass = list(fate1 = colnames(sk_ref$metaExp)),
                  pseudotime = pseudotime)

  t2 <- Sys.time()
  GRN <- try(FateCausal(dyn.out, L = 30, n.cores = 1), silent = TRUE)
  if (inherits(GRN, "try-error")) {
    cat("FateCausal FAILED:", lab, "\n"); cat(as.character(GRN), "\n", flush = TRUE); next
  }
  cat("FateCausal:", round(as.numeric(difftime(Sys.time(), t2, units = "mins")), 1), "min\n", flush = TRUE)
  saveRDS(GRN, done)

  # 6) 边表导出
  for (nm in c("grn", "sign_grn")) {
    m <- try(as.matrix(GRN[[nm]][[1]]), silent = TRUE)
    if (inherits(m, "try-error") || !all(c(nrow(m), ncol(m)) > 0)) next
    out <- file.path(new_wd, if (nm == "grn") "edges.csv" else "edges_signed.csv")
    e <- which(m != 0, arr.ind = TRUE)
    if (nrow(e) > 0) {
      df <- data.frame(target = rownames(m)[e[, 1]], regulator = colnames(m)[e[, 2]], weight = m[e])
      df <- df[order(-abs(df$weight)), ]
      write.csv(df, out, row.names = FALSE)
    }
  }
  cat("DONE:", lab, "| total", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n", flush = TRUE)
}
cat("ALL_ENSEMBLE_RUNS_FINISHED\n")
