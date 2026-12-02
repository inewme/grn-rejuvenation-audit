# 诊断: GRN 差异是生物学信号还是推断噪声?
# ① sign_grn (原始 GENIE3 权重) 的共享边相关
# ② 拓扑稳定性: ctrl vs PR 骨架边的 Jaccard
# ③ 权重分布对比 (rankScore 后 vs 原始)
.libPaths(c("D:/program/bioinformaticsEnv/R/library", .libPaths()))
BASE <- "D:/code/bioinformatics/yinguojiyintiaokongwangluo"
types <- c("Astrocyte_qNSC", "OPC", "Oligodendrocyte", "Microglia",
           "Neuroblast", "Endothelial", "Cycling")
for (ty in types) {
  fc <- file.path(BASE, "results/netID_grn", paste0(ty, "_old_control"), "GRN.rds")
  fp <- file.path(BASE, "results/netID_grn", paste0(ty, "_old_svz_PR"), "GRN.rds")
  gc_all <- readRDS(fc); gp_all <- readRDS(fp)
  tfs <- intersect(colnames(gc_all$grn[[1]]), colnames(gp_all$grn[[1]]))

  # sign_grn: 原始 GENIE3 权重 (未 rankScore)
  sc <- as.matrix(gc_all$sign_grn[[1]])[tfs, tfs]
  sp <- as.matrix(gp_all$sign_grn[[1]])[tfs, tfs]
  both <- sc != 0 & sp != 0
  cor_sign <- if (sum(both) > 10) cor(sc[both], sp[both]) else NA
  # 拓扑 Jaccard (GENIE3 > 0.001 阈值后的骨架)
  jc <- sum(both) / sum(sc != 0 | sp != 0)
  # top 边稳定性: 各取前 1000 条权重边, 看交集比例
  tc <- head(order(-abs(sc)), 1000); tp <- head(order(-abs(sp)), 1000)
  top_overlap <- length(intersect(tc, tp)) / 1000

  cat(sprintf("%-16s shared_edges=%5d jaccard=%.3f cor_sign=%.3f top1000_overlap=%.3f\n",
              ty, sum(both), jc, cor_sign, top_overlap), flush = TRUE)
}
