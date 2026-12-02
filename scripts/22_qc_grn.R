# QC: 检查全部 GRN.rds 结构 (v2, 防御性打印)
.libPaths(c("D:/program/bioinformaticsEnv/R/library", .libPaths()))
BASE <- "D:/code/bioinformatics/yinguojiyintiaokongwangluo"
dirs <- list.dirs(file.path(BASE, "results/netID_grn"), recursive = FALSE)
for (d in dirs) {
  f <- file.path(d, "GRN.rds")
  if (!file.exists(f)) next
  grn <- readRDS(f)
  lab <- basename(d)
  cat("==", lab, "| names:", paste(names(grn), collapse = ","), "\n", flush = TRUE)
  for (nm in names(grn)) {
    obj <- grn[[nm]]
    cat("   [", nm, "] class:", paste(class(obj), collapse = ","), flush = TRUE)
    if (is.list(obj) && !is.data.frame(obj)) {
      cat(" | inner list len:", length(obj), "| inner class:", paste(class(obj[[1]]), collapse = ","), "\n", flush = TRUE)
      obj <- obj[[1]]
    }
    cat(" | dim:", paste(dim(as.matrix(obj)), collapse = "x"), "\n", flush = TRUE)
  }
}
