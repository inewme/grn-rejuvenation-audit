# 安装 NetID 及其依赖（通过本地代理）
.libPaths(c("D:/program/bioinformaticsEnv/R/library", .libPaths()))
options(repos = c(CRAN = "https://cloud.r-project.org"))
Sys.setenv(https_proxy = "http://127.0.0.1:7890", http_proxy = "http://127.0.0.1:7890")

cran_pkgs <- c("lmtest","glmnet","RobustRankAggreg","irlba","rsvd","reticulate",
               "Seurat","Hmisc","mclust","pracma","doParallel","doRNG","igraph",
               "Matrix","mclust")
missing <- setdiff(cran_pkgs, rownames(installed.packages()))
cat("Installing CRAN pkgs:", paste(missing, collapse=", "), "\n")
if (length(missing)) install.packages(missing)

# rARPACK 已从 CRAN 存档：从 archive 安装
if (!requireNamespace("rARPACK", quietly = TRUE)) {
  url <- "https://cran.r-project.org/src/contrib/Archive/rARPACK/rARPACK_0.11-0.tar.gz"
  try(install.packages(url, repos = NULL, type = "source"), silent = FALSE)
}

# RaceID (== 0.3.9) 来自 GitHub
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
if (!requireNamespace("RaceID", quietly = TRUE)) {
  try(remotes::install_github("dgrun/RaceID", upgrade = "never"), silent = FALSE)
}

# NetID 本体
try(remotes::install_local("D:/code/bioinformatics/yinguojiyintiaokongwangluo/tools/NetID_package",
                           upgrade = "never"), silent = FALSE)

for (p in c(cran_pkgs, "rARPACK", "RaceID", "NetID")) {
  cat(p, ": ", if (requireNamespace(p, quietly = TRUE)) "OK" else "FAIL", "\n", sep = "")
}
