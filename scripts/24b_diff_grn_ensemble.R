# ctrl vs PR 差异 GRN 分析 (ensemble v2 版): 读 netID_grn_ensemble 的 GRN.rds
# 集成降噪后, 共享边比例与权重相关性应显著高于 v1
# 产出: results/grn_diff_ensemble/<type>_diff_edges.csv + grn_diff_summary.csv + <type>_top_edges.csv
.libPaths(c("D:/program/bioinformaticsEnv/R/library", .libPaths()))
BASE <- "D:/code/bioinformatics/yinguojiyintiaokongwangluo"
out_dir <- file.path(BASE, "results/grn_diff_ensemble")
dir.create(out_dir, showWarnings = FALSE)

types <- c("Astrocyte_qNSC", "OPC", "Oligodendrocyte", "Microglia",
           "Neuroblast", "Endothelial", "Cycling")
summary_rows <- list()

for (ty in types) {
  f_c <- file.path(BASE, "results/netID_grn_ensemble", paste0(ty, "_old_control"), "GRN.rds")
  f_p <- file.path(BASE, "results/netID_grn_ensemble", paste0(ty, "_old_svz_PR"), "GRN.rds")
  if (!file.exists(f_c) || !file.exists(f_p)) { cat("MISSING:", ty, "\n"); next }
  gc_ <- readRDS(f_c)$grn[[1]]
  gp_ <- readRDS(f_p)$grn[[1]]

  tfs <- intersect(colnames(gc_), colnames(gp_))
  Mc <- gc_[tfs, tfs]; Mp <- gp_[tfs, tfs]

  diff <- Mp - Mc           # PR - ctrl, 正 = PR 增强
  el <- which(Mc != 0 | Mp != 0, arr.ind = TRUE)
  df <- data.frame(
    target = tfs[el[, 1]], regulator = tfs[el[, 2]],
    w_ctrl = Mc[el], w_pr = Mp[el], diff = diff[el]
  )
  df <- df[order(-abs(df$diff)), ]
  write.csv(df, file.path(out_dir, paste0(ty, "_diff_edges.csv")), row.names = FALSE)
  write.csv(head(df, 200), file.path(out_dir, paste0(ty, "_top_edges.csv")), row.names = FALSE)

  n_only_c <- sum(df$w_ctrl != 0 & df$w_pr == 0)
  n_only_p <- sum(df$w_pr != 0 & df$w_ctrl == 0)
  n_both <- sum(df$w_ctrl != 0 & df$w_pr != 0)
  cor_w <- suppressWarnings(cor(df$w_ctrl[df$w_ctrl != 0 & df$w_pr != 0],
                                df$w_pr[df$w_ctrl != 0 & df$w_pr != 0]))
  summary_rows[[ty]] <- data.frame(
    type = ty, n_TF_common = length(tfs), n_TF_ctrl = ncol(gc_), n_TF_pr = ncol(gp_),
    edges_ctrl = sum(Mc != 0), edges_pr = sum(Mp != 0),
    edges_both = n_both, edges_ctrl_only = n_only_c, edges_pr_only = n_only_p,
    weight_cor_shared = round(cor_w, 3),
    median_abs_diff = round(median(abs(df$diff)), 4)
  )
  cat("==", ty, "| common TFs:", length(tfs), "| both:", n_both,
      "| ctrl-only:", n_only_c, "| pr-only:", n_only_p, "| cor:", round(cor_w, 3), "\n", flush = TRUE)
}
sm <- do.call(rbind, summary_rows)
write.csv(sm, file.path(out_dir, "grn_diff_summary.csv"), row.names = FALSE)
cat("DIFF_ANALYSIS_DONE\n")
