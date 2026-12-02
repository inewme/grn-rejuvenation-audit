# 聚合 seeds -> 共识骨架 -> FateCausal -> GRN.rds + 边表
# 用法: Rscript 29d_aggregate.R <label>
.libPaths(c("D:/program/bioinformaticsEnv/R/library", .libPaths()))
Sys.setenv(RETICULATE_PYTHON = "D:/program/bioinformaticsEnv/envs/mptr/python.exe")
suppressMessages({library(NetID); library(reticulate)})
BASE <- "D:/code/bioinformatics/yinguojiyintiaokongwangluo"
NSEED_MIN <- 3
MIN_FREQ <- 3
NSEED <- 5

args <- commandArgs(trailingOnly = TRUE)
lab <- args[1]
ens_dir <- Sys.getenv("GRN_ENS_DIR", file.path(BASE, "results/netID_grn_ensemble"))
new_wd <- file.path(ens_dir, lab)
done <- file.path(new_wd, "GRN.rds")
if (file.exists(done)) { cat("SKIP (done):", lab, "\n"); quit(status = 0) }

seed_files <- list.files(file.path(new_wd, "seeds"), pattern = "^seed_.*\\.rds$", full.names = TRUE)
if (length(seed_files) < NSEED_MIN) { cat("TOO FEW SEEDS:", lab, length(seed_files), "\n"); quit(status = 1) }
sk_list <- lapply(seed_files, readRDS)

tfs_all <- sort(unique(unlist(lapply(sk_list, function(sk) rownames(sk$skeleton)))))
freq <- matrix(0, length(tfs_all), length(tfs_all), dimnames = list(tfs_all, tfs_all))
imp_sum <- freq
for (sk in sk_list) {
  m <- sk$skeleton[tfs_all, tfs_all]
  freq <- freq + (m != 0)
  imp_sum <- imp_sum + sk$GENIE3_net[tfs_all, tfs_all]
}
n_ok <- length(sk_list)
imp_avg <- imp_sum / n_ok
consensus <- (freq / n_ok) >= MIN_FREQ / NSEED
cat("consensus edges:", sum(consensus), "of", sum(freq > 0), "union | seeds:", n_ok, "\n")

el <- which(freq > 0, arr.ind = TRUE)
fdf <- data.frame(target = tfs_all[el[, 1]], regulator = tfs_all[el[, 2]],
                  freq = (freq / n_ok)[el], mean_imp = imp_avg[el])
fdf <- fdf[order(-fdf$freq, -fdf$mean_imp), ]
write.csv(fdf, file.path(new_wd, "freq_edges.csv"), row.names = FALSE)

# FateCausal 输入
prep <- readRDS(file.path(new_wd, "prep.rds"))
sk_ref <- sk_list[[1]]
cells <- colnames(prep$varID_res$NN)  # 全部细胞条形码 (NN 为 cell x cell)
fate_prob <- matrix(1, nrow = length(cells), ncol = 1, dimnames = list(cells, "fate1"))
sk_ens <- list(skeleton = consensus * 1, g_c = imp_avg * consensus,
               GENIE3_net = imp_avg, metaExp = sk_ref$metaExp,
               metaCells = sk_ref$metaCells, y.final = sk_ref$y.final)
dyn.out <- list(skeleton = sk_ens, varID_res = prep$varID_res,
                fate_prob = fate_prob,
                LineageClass = list(fate1 = colnames(sk_ref$metaExp)),
                pseudotime = setNames(rep(0, length(cells)), cells))

GRN <- try(FateCausal(dyn.out, L = 30, n.cores = 1), silent = TRUE)
if (inherits(GRN, "try-error")) { cat("FateCausal FAILED:", lab, "\n"); cat(as.character(GRN), "\n"); quit(status = 1) }
saveRDS(GRN, done)

for (nm in c("grn", "sign_grn")) {
  m <- try(as.matrix(GRN[[nm]][[1]]), silent = TRUE)
  if (inherits(m, "try-error") || !all(dim(m) > 0)) next
  out <- file.path(new_wd, if (nm == "grn") "edges.csv" else "edges_signed.csv")
  e <- which(m != 0, arr.ind = TRUE)
  if (nrow(e) > 0) {
    df <- data.frame(target = rownames(m)[e[, 1]], regulator = colnames(m)[e[, 2]], weight = m[e])
    df <- df[order(-abs(df$weight)), ]
    write.csv(df, out, row.names = FALSE)
  }
}
cat("AGG DONE:", lab, "\n")
