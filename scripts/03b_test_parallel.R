# 最小 doParallel 冒烟测试：验证并行 socket 是否被沙箱阻断
.libPaths(c("D:/program/bioinformaticsEnv/R/library", .libPaths()))
library(doParallel)
library(doRNG)
cat("cores:", parallel::detectCores(), "\n")
cl <- makeCluster(4)
cat("cluster made\n")
registerDoParallel(cl)
cat("registered\n")
r <- foreach(i = 1:4, .packages = "Matrix") %dorng% {
  suppressWarnings(library(Matrix))
  sum(Matrix::Matrix(0+1:9, 3, 3) * 2)
}
cat("foreach result:", sum(unlist(r)), "\n")
stopCluster(cl)
cat("PARALLEL OK\n")
