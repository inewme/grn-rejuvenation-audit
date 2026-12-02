# 单会话对照: 随机数据 vs Astrocyte 数据, 分离环境与数据变量
.libPaths(c("D:/program/bioinformaticsEnv/R/library", .libPaths()))
suppressMessages(library(reticulate)); suppressMessages(library(mclust))
use_python("D:/program/bioinformaticsEnv/envs/mptr/python.exe", required = TRUE)

set.seed(1)
x <- matrix(rnorm(598), 299, 2)
o <- try(Mclust(x, G = 5), silent = TRUE)
cat("[random] Mclust:", if (inherits(o, "try-error")) as.character(o) else "OK\n")

b <- try(mclustBIC(x, G = 5), silent = TRUE)
cat("[random] mclustBIC:", if (inherits(b, "try-error")) as.character(b) else paste0("OK, best=", as.character(summary(b)), "\n"))

an <- import("anndata", convert = TRUE)
ad <- an$read_h5ad("results/netID_grn/Astrocyte_qNSC_old_control/output/FateRes.h5ad")
fp <- ad$obs; fp$pseudotime <- NULL
m <- as.matrix(fp)
fateprob.v <- log2(1.000001 + m/(1.000001 - m))

b2 <- try(mclustBIC(fateprob.v, G = 5), silent = TRUE)
cat("[astro] mclustBIC:", if (inherits(b2, "try-error")) as.character(b2) else "OK\n")

# 检查数据分布特性
cat("unique values:", length(unique(as.vector(fateprob.v))), "\n")
print(table(round(fateprob.v, 3)))
# 用 tiny 噪声打破常数
f2 <- fateprob.v + matrix(rnorm(length(fateprob.v), 0, 1e-4), nrow(fateprob.v), ncol(fateprob.v))
b3 <- try(mclustBIC(f2, G = 5), silent = TRUE)
cat("[astro+jitter] mclustBIC:", if (inherits(b3, "try-error")) as.character(b3) else "OK\n")
o3 <- try(Mclust(f2, G = 5), silent = TRUE)
cat("[astro+jitter] Mclust:", if (inherits(o3, "try-error")) as.character(o3) else "OK\n")
