# 复现 LineageClassifier 的 Mclust 失败
.libPaths(c("D:/program/bioinformaticsEnv/R/library", .libPaths()))
suppressMessages(library(reticulate))
use_python("D:/program/bioinformaticsEnv/envs/mptr/python.exe", required = TRUE)
an <- import("anndata", convert = TRUE)

ad <- an$read_h5ad("results/netID_grn/Astrocyte_qNSC_old_control/output/FateRes.h5ad")
fp <- ad$obs  # 自动转 R data.frame
fp$pseudotime <- NULL
m <- as.matrix(fp)
cat("dim:", dim(m), " class:", class(m), "\n")

fateprob.v <- log2(1.000001 + m/(1.000001 - m))
cat("fateprob summary:\n"); print(summary(fateprob.v))

o1 <- try(mclust::Mclust(fateprob.v, G = 5), silent = TRUE)
cat("G=5 diffvar: ", if (inherits(o1, "try-error")) as.character(o1) else paste("ok, mean dim:", paste(dim(o1$param$mean), collapse="x")), "\n")
o2 <- try(mclust::Mclust(fateprob.v, G = 2), silent = TRUE)
cat("G=2 diffvar: ", if (inherits(o2, "try-error")) as.character(o2) else paste("ok, mean dim:", paste(dim(o2$param$mean), collapse="x")), "\n")
o3 <- try(mclust::Mclust(fateprob.v, G = 3), silent = TRUE)
cat("G=3: ", if (inherits(o3, "try-error")) as.character(o3) else paste("ok, mean dim:", paste(dim(o3$param$mean), collapse="x")), "\n")
