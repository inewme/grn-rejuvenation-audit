# dump NetID 包函数源码, 定位 mu.v 与 FateCausal 内部
.libPaths(c("D:/program/bioinformaticsEnv/R/library", .libPaths()))
ns <- asNamespace("NetID")
fns <- ls(ns, all.names = TRUE)
out <- file("results/netID_src_dump.txt", "w")
for (f in fns) {
  obj <- try(get(f, envir = ns), silent = TRUE)
  if (inherits(obj, "try-error") || !is.function(obj)) next
  src <- try(deparse(obj), silent = TRUE)
  if (inherits(src, "try-error")) next
  if (any(grepl("mu\\.v|Inferring GRN|nrow\\(mu", src))) {
    cat("===== FUNCTION:", f, "=====\n", file = out)
    writeLines(src, out)
    cat("\n\n", file = out)
  }
}
close(out)
cat("dump done\n")
# 同时列出所有函数名
cat(paste(fns, collapse = "\n"), "\n")
