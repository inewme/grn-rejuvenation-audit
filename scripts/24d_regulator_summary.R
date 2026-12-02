# 调控因子层面解读: 从高置信差异边聚合 regulator 的 PR 增强/减弱信号
# 输入: results/grn_diff_ensemble/<type>_highconf_diff.csv (双条件 freq>=0.6)
# 逻辑: 每个 regulator 汇总其 target 边的 imp_diff (正=PR 增强), 按增强/减弱分别排序
# 输出: results/grn_diff_ensemble/regulator_summary.csv + 控制台 top 报告 + OSKM 标注
.libPaths(c("D:/program/bioinformaticsEnv/R/library", .libPaths()))
BASE <- "D:/code/bioinformatics/yinguojiyintiaokongwangluo"
ENS <- file.path(BASE, "results/grn_diff_ensemble")
OSKM <- c("Myc", "Pou5f1", "Sox2", "Klf4", "MYC", "POU5F1", "SOX2", "KLF4")

types <- c("Astrocyte_qNSC", "OPC", "Oligodendrocyte", "Microglia",
           "Neuroblast", "Endothelial", "Cycling")
all_reg <- list()
for (ty in types) {
  f <- file.path(ENS, paste0(ty, "_highconf_diff.csv"))
  if (!file.exists(f)) { cat("MISSING:", ty, "\n"); next }
  hc <- read.csv(f)
  reg <- aggregate(imp_diff ~ regulator, data = hc,
                   FUN = function(x) c(mean = mean(x), sum = sum(x), n = length(x)))
  # aggregate 嵌套列展开
  reg2 <- do.call(data.frame, reg)
  names(reg2) <- c("regulator", "imp_diff_mean", "imp_diff_sum", "n_edges")
  reg2$type <- ty
  reg2$is_OSKM <- reg2$regulator %in% OSKM
  all_reg[[ty]] <- reg2
}
res <- do.call(rbind, all_reg)
res <- res[order(res$type, -abs(res$imp_diff_mean)), ]
write.csv(res, file.path(ENS, "regulator_summary.csv"), row.names = FALSE)

cat("\n==== 每类型 Top10 增强 regulators (PR 增强) ====\n")
for (ty in names(all_reg)) {
  d <- res[res$type == ty, ]
  up <- head(d[order(-d$imp_diff_mean), ], 10)
  dn <- head(d[order(d$imp_diff_mean), ], 10)
  cat("\n--", ty, "(高置信边", sum(d$n_edges), "条,", sum(d$is_OSKM & d$n_edges > 0), "个 OSKM 因子参与) --\n")
  cat(" UP  :", paste0(up$regulator, "(", round(up$imp_diff_mean, 3), ", n=", up$n_edges, ")", collapse = "  "), "\n")
  cat(" DOWN:", paste0(dn$regulator, "(", round(dn$imp_diff_mean, 3), ", n=", dn$n_edges, ")", collapse = "  "), "\n")
  oskm_hit <- d[d$is_OSKM, ]
  if (nrow(oskm_hit) > 0) {
    cat(" OSKM:", paste0(oskm_hit$regulator, "(mean_diff=", round(oskm_hit$imp_diff_mean, 3),
                          ", n=", oskm_hit$n_edges, ")", collapse = "  "), "\n")
  }
}
cat("\nREGULATOR_SUMMARY_DONE\n")
