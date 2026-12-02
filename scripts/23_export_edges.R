# QC + 重新导出边表: GRN[[j]] 是 list, 取 [[1]] 后再导出
# 输出: edges.csv (target,regulator,weight) + edges_signed.csv (含符号)
.libPaths(c("D:/program/bioinformaticsEnv/R/library", .libPaths()))
BASE <- "D:/code/bioinformatics/yinguojiyintiaokongwangluo"
dirs <- list.dirs(file.path(BASE, "results/netID_grn"), recursive = FALSE)
for (d in dirs) {
  f <- file.path(d, "GRN.rds")
  if (!file.exists(f)) next
  lab <- basename(d)
  grn <- readRDS(f)
  for (nm in c("grn", "sign_grn")) {
    m <- as.matrix(grn[[nm]][[1]])
    nz <- sum(m != 0)
    cat(sprintf("%-30s %-9s dim=%dx%d edges=%d\n", lab, nm, nrow(m), ncol(m), nz), flush = TRUE)
    out <- file.path(d, if (nm == "grn") "edges.csv" else "edges_signed.csv")
    if (!file.exists(out)) {
      el <- which(m != 0, arr.ind = TRUE)
      if (nrow(el) > 0) {
        df <- data.frame(target = rownames(m)[el[, 1]],
                         regulator = colnames(m)[el[, 2]],
                         weight = m[el])
        df <- df[order(-abs(df$weight)), ]
        write.csv(df, out, row.names = FALSE)
      }
    }
  }
}
cat("EXPORT_DONE\n")
