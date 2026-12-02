# ensemble v2 稳定性验证: 集成降噪后 ctrl vs PR 的共享边比例/权重相关应显著提升
# 对照: v1 结果 jaccard≈0.034, top1000 重叠≈0.007
# 同时用 freq_edges.csv (5 seeds 中出现频率) 做高置信差异边参考
.libPaths(c("D:/program/bioinformaticsEnv/R/library", .libPaths()))
BASE <- "D:/code/bioinformatics/yinguojiyintiaokongwangluo"
types <- c("Astrocyte_qNSC", "OPC", "Oligodendrocyte", "Microglia",
           "Neuroblast", "Endothelial", "Cycling")
rows <- list()
for (ty in types) {
  fc <- file.path(BASE, "results/netID_grn_ensemble", paste0(ty, "_old_control"), "GRN.rds")
  fp <- file.path(BASE, "results/netID_grn_ensemble", paste0(ty, "_old_svz_PR"), "GRN.rds")
  if (!file.exists(fc) || !file.exists(fp)) { cat("MISSING:", ty, "\n"); next }
  gc_all <- readRDS(fc); gp_all <- readRDS(fp)
  tfs <- intersect(colnames(gc_all$grn[[1]]), colnames(gp_all$grn[[1]]))

  sc <- as.matrix(gc_all$sign_grn[[1]])[tfs, tfs]
  sp <- as.matrix(gp_all$sign_grn[[1]])[tfs, tfs]
  both <- sc != 0 & sp != 0
  cor_sign <- if (sum(both) > 10) cor(sc[both], sp[both]) else NA
  jc <- sum(both) / sum(sc != 0 | sp != 0)
  tc <- head(order(-abs(sc)), 1000); tp <- head(order(-abs(sp)), 1000)
  top_overlap <- length(intersect(tc, tp)) / 1000

  cat(sprintf("%-16s shared_edges=%5d jaccard=%.3f cor_sign=%.3f top1000_overlap=%.3f\n",
              ty, sum(both), jc, cor_sign, top_overlap), flush = TRUE)
  rows[[ty]] <- data.frame(type = ty, n_TF_common = length(tfs),
                           shared_edges = sum(both), jaccard = round(jc, 3),
                           cor_sign = round(cor_sign, 3), top1000_overlap = round(top_overlap, 3))
}
write.csv(do.call(rbind, rows), file.path(BASE, "results/grn_diff_ensemble/stability_ensemble.csv"), row.names = FALSE)
cat("STABILITY_ENSEMBLE_DONE\n")
