# 65c_pdx_one_seed.R: single-seed NetID skeleton inference, perturb-seq control arm
# (29c_one_seed.R recipe; TF universe = pdx_tfs.csv, human perturbation targets)
# 用法: Rscript 65c_pdx_one_seed.R <label> <seed>
.libPaths(c("D:/program/bioinformaticsEnv/R/library", .libPaths()))
suppressMessages({library(NetID)})
BASE <- "D:/code/bioinformatics/yinguojiyintiaokongwangluo"
TF <- read.csv(file.path(BASE, "results/netID_grn_pdx/pdx_tfs.csv"), header = TRUE)

args <- commandArgs(trailingOnly = TRUE)
lab <- args[1]; seed <- as.integer(args[2])
ens_dir <- Sys.getenv("GRN_ENS_DIR", file.path(BASE, "results/netID_grn_pdx"))
new_wd <- file.path(ens_dir, lab)
out <- file.path(new_wd, "seeds", paste0("seed_", seed, ".rds"))
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
if (file.exists(out)) { cat("SKIP seed", seed, "\n"); quit(status = 0) }

prep <- readRDS(file.path(new_wd, "prep.rds"))
reg <- intersect(TF[, 1], prep$g)
cat("regulators/targets:", length(reg), "\n", flush = TRUE)
set.seed(seed)
sk <- NetID:::RunNetID2(spliced = prep$Xg, varID_obj = prep$varID_res,
                        var = FALSE, sampled_cells = NULL, sketch.method = "random",
                        n_cell = prep$ncell_adj, ndim = 30,
                        Threshold_Num = prep$threshold_num,
                        regulators = reg, targets = reg,
                        normalize = FALSE, prior_net = NULL)
saveRDS(list(skeleton = sk$skeleton, GENIE3_net = sk$GENIE3_net,
             metaExp = sk$metaExp, metaCells = sk$metaCells, y.final = sk$y.final),
        out)
cat("SEED DONE:", lab, seed, "| edges:", sum(sk$skeleton != 0),
    "| meta cells:", ncol(sk$metaExp), "\n")
