.libPaths(c("D:/program/bioinformaticsEnv/R/library", .libPaths()))
ns <- asNamespace("NetID")
cat(deparse(get("check_netID_params", envir = ns)), sep = "\n")
