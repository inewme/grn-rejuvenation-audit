# 高置信差异边分析 (ensemble): 用 freq_edges.csv 的检测频率过滤
# 原则: 单次运行的单边权重不可信 (v1 诊断结论), 只有在双条件多个 seeds 中都稳定检出的边
#       才纳入差异分析; 差异值用平均 GENIE3 重要性 + FateCausal 权重双重给出
# 产出: results/grn_diff_ensemble/<type>_freq_diff_edges.csv  全部并集边 (含 freq 列)
#       results/grn_diff_ensemble/<type>_highconf_diff.csv    双条件 freq>=0.6 的稳定边
#       results/grn_diff_ensemble/freq_diff_summary.csv       每类型统计
.libPaths(c("D:/program/bioinformaticsEnv/R/library", .libPaths()))
BASE <- "D:/code/bioinformatics/yinguojiyintiaokongwangluo"
ENS <- file.path(BASE, "results/netID_grn_ensemble")
out_dir <- file.path(BASE, "results/grn_diff_ensemble")
MIN_FREQ <- 0.6  # 5 seeds 中 >=3 次检出

types <- c("Astrocyte_qNSC", "OPC", "Oligodendrocyte", "Microglia",
           "Neuroblast", "Endothelial", "Cycling")
summary_rows <- list()

for (ty in types) {
  ffc <- file.path(ENS, paste0(ty, "_old_control"), "freq_edges.csv")
  ffp <- file.path(ENS, paste0(ty, "_old_svz_PR"), "freq_edges.csv")
  if (!file.exists(ffc) || !file.exists(ffp)) { cat("MISSING:", ty, "\n"); next }
  fc <- read.csv(ffc); fp <- read.csv(ffp)

  key <- function(d) paste(d$target, d$regulator, sep = "->")
  m <- merge(fc[, c("target", "regulator", "freq", "mean_imp")],
             fp[, c("target", "regulator", "freq", "mean_imp")],
             by = c("target", "regulator"), all = TRUE,
             suffixes = c("_ctrl", "_pr"))
  m$freq_ctrl[is.na(m$freq_ctrl)] <- 0
  m$freq_pr[is.na(m$freq_pr)] <- 0
  m$mean_imp_ctrl[is.na(m$mean_imp_ctrl)] <- 0
  m$mean_imp_pr[is.na(m$mean_imp_pr)] <- 0
  m$imp_diff <- m$mean_imp_pr - m$mean_imp_ctrl   # 正 = PR 增强的重要性
  m <- m[order(-abs(m$imp_diff)), ]
  write.csv(m, file.path(out_dir, paste0(ty, "_freq_diff_edges.csv")), row.names = FALSE)

  # 高置信稳定边: 双条件都 >=MIN_FREQ
  hc <- m[m$freq_ctrl >= MIN_FREQ & m$freq_pr >= MIN_FREQ, ]
  write.csv(hc, file.path(out_dir, paste0(ty, "_highconf_diff.csv")), row.names = FALSE)

  # 条件特异高置信边 (只在一边稳定检出 = 条件特异边, 也算高置信信号)
  spec_c <- m[m$freq_ctrl >= MIN_FREQ & m$freq_pr < MIN_FREQ, ]
  spec_p <- m[m$freq_pr >= MIN_FREQ & m$freq_ctrl < MIN_FREQ, ]

  cor_imp <- if (nrow(hc) > 10) suppressWarnings(cor(hc$mean_imp_ctrl, hc$mean_imp_pr)) else NA
  summary_rows[[ty]] <- data.frame(
    type = ty,
    edges_union = nrow(m),
    edges_highconf = nrow(hc),
    edges_spec_ctrl = nrow(spec_c),
    edges_spec_pr = nrow(spec_p),
    imp_cor_highconf = round(cor_imp, 3),
    median_abs_diff = round(median(abs(hc$imp_diff)), 4)
  )
  cat(sprintf("== %-16s union=%6d highconf=%5d ctrl-spec=%5d pr-spec=%5d cor=%.3f\n",
              ty, nrow(m), nrow(hc), nrow(spec_c), nrow(spec_p), cor_imp), flush = TRUE)
}
sm <- do.call(rbind, summary_rows)
write.csv(sm, file.path(out_dir, "freq_diff_summary.csv"), row.names = FALSE)
cat("FREQ_DIFF_DONE\n")
