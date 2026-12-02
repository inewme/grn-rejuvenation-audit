# 49a_seed_edges.R: export per-seed TF-TF edge lists (GENIE3 importance * skeleton)
# from each seed rds of the SVZ PR ensemble runs, for seed-level frontier stability.
# Usage: Rscript 49a_seed_edges.R
.libPaths(c("D:/program/bioinformaticsEnv/R/library", .libPaths()))
BASE <- "D:/code/bioinformatics/yinguojiyintiaokongwangluo"
ens_dir <- file.path(BASE, "results/netID_grn_ensemble")

labs <- list.dirs(ens_dir, recursive = FALSE)
labs <- labs[grepl("old_svz_PR$", labs)]
for (lab_path in labs) {
  lab <- basename(lab_path)
  seed_dir <- file.path(lab_path, "seeds")
  if (!dir.exists(seed_dir)) { cat("NO SEEDS:", lab, "\n"); next }
  sds <- list.files(seed_dir, pattern = "^seed_.*\\.rds$", full.names = TRUE)
  for (sd in sds) {
    out_csv <- sub("\\.rds$", "_edges.csv", sd)
    if (file.exists(out_csv)) { cat("SKIP:", out_csv, "\n"); next }
    sk <- try(readRDS(sd), silent = TRUE)
    if (inherits(sk, "try-error")) { cat("READ FAIL:", sd, "\n"); next }
    skl <- sk$skeleton; imp <- sk$GENIE3_net
    tfs <- rownames(skl)
    e <- which(skl != 0, arr.ind = TRUE)
    if (nrow(e) == 0) { cat("EMPTY:", sd, "\n"); next }
    df <- data.frame(target = tfs[e[, 1]], regulator = tfs[e[, 2]],
                     weight = imp[e])
    df <- df[order(-abs(df$weight)), ]
    write.csv(df, out_csv, row.names = FALSE)
    cat("OK:", basename(out_csv), nrow(df), "edges\n")
  }
}
cat("SEED_EDGES_DONE\n")
