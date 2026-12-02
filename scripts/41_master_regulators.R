# 主调控子排名 v2 (研究计划 4.1/4.2): score = 模块调控权重(sum|rho|) x GRN 中心性(eigen)
# 输入: results/modules_svz/<ty>_module_tf_edges.csv + netID_grn_ensemble/<lab>/edges_signed.csv
# 输出: results/modules_svz/master_regulators.csv + 候选 TF 池 pool(aging 高/identity 低, 排除 OSK)
.libPaths(c("D:/program/bioinformaticsEnv/R/library", .libPaths()))
BASE <- "D:/code/bioinformatics/yinguojiyintiaokongwangluo"
OSKM <- c("Myc", "Pou5f1", "Sox2", "Klf4")
types <- c("Astrocyte_qNSC", "OPC", "Oligodendrocyte", "Microglia",
           "Neuroblast", "Endothelial", "Cycling")
rows <- list(); pool <- list()
for (ty in types) {
  me <- read.csv(file.path(BASE, "results/modules_svz", paste0(ty, "_module_tf_edges.csv")))
  for (cond in c("old_control", "old_svz_PR")) {
    f <- file.path(BASE, "results/netID_grn_ensemble", paste0(ty, "_", cond), "edges_signed.csv")
    if (!file.exists(f)) next
    e <- read.csv(f)
    tfs <- sort(unique(c(e$target, e$regulator)))
    A <- matrix(0, length(tfs), length(tfs), dimnames = list(tfs, tfs))
    A[cbind(e$target, e$regulator)] <- abs(e$weight)
    A <- A + t(A); A[A > 0] <- 1  # 对称无向用于中心性
    ev <- try(suppressWarnings(eigen(A, only.values = FALSE)$vectors[, 1]), silent = TRUE)
    cent <- if (inherits(ev, "try-error")) rep(1, length(tfs)) else abs(as.numeric(ev))
    names(cent) <- tfs; cent <- cent / max(cent)
    me$abs_rho <- abs(me$rho)
    for (m in c("aging_driver", "identity")) {
      mm <- me[me$module == m, ]
      inf <- tapply(mm$abs_rho, mm$regulator, sum)
      d <- data.frame(type = ty, cond = cond, module = m,
                      regulator = names(inf), module_weight = as.numeric(inf))
      d$centrality <- cent[d$regulator]
      d$score <- d$module_weight * d$centrality
      d <- d[order(-d$score), ]
      rows[[paste(ty, cond, m)]] <- d
    }
    # 候选池: PR GRN 的 aging top50 减去 identity top30, 排除 OSK
    if (cond == "old_svz_PR") {
      ag <- rows[[paste(ty, cond, "aging_driver")]]
      id <- rows[[paste(ty, cond, "identity")]]
      cand <- setdiff(head(ag$regulator, 50), head(id$regulator, 30))
      cand <- setdiff(cand, OSKM)
      pool[[ty]] <- data.frame(type = ty, regulator = cand,
                               rank = seq_along(cand))
    }
  }
}
res <- do.call(rbind, rows)
res$in_pool <- paste2 <- mapply(function(t, r) r %in% pool[[t]]$regulator, res$type, res$regulator)
write.csv(res[, c("type", "cond", "module", "regulator", "module_weight", "centrality", "score", "in_pool")],
          file.path(BASE, "results/modules_svz/master_regulators.csv"), row.names = FALSE)
poold <- do.call(rbind, pool)
write.csv(poold, file.path(BASE, "results/modules_svz/candidate_pool.csv"), row.names = FALSE)
for (ty in types) {
  d <- res[res$type == ty & res$cond == "old_svz_PR" & res$module == "aging_driver", ]
  cat("\n--", ty, "top10 aging (PR GRN) --\n", paste(head(d$regulator, 10), collapse = ", "), "\n")
  p <- pool[[ty]]; cat("pool size:", nrow(p), "\n")
}
cat("MASTER_REGULATORS_V2_DONE\n")
