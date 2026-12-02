.libPaths(c("D:/program/bioinformaticsEnv/R/library", .libPaths()))
ns <- asNamespace("NetID")
for (f in c("RunNetID", "RunNetID2")) {
  cat("===== FUNCTION:", f, "=====\n")
  cat(deparse(get(f, envir = ns)), sep = "\n")
  cat("\n\n")
}
