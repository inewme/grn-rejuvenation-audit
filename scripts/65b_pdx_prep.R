# 65b_pdx_prep.R: PD32 WT+NT perturb-seq control arm -> palantir -> pruneKnn -> prep.rds
# (54b_myofate_prep.R recipe; TF universe = 200 perturbed TFs from guide assignment)
# 用法: Rscript 65b_pdx_prep.R
.libPaths(c("D:/program/bioinformaticsEnv/R/library", .libPaths()))
Sys.setenv(RETICULATE_PYTHON = "D:/program/bioinformaticsEnv/envs/mptr/python.exe")
suppressMessages({library(SingleCellExperiment); library(SummarizedExperiment); library(reticulate)})
PYPY <- "D:/program/bioinformaticsEnv/envs/mptr/python.exe"
BASE <- "D:/code/bioinformatics/yinguojiyintiaokongwangluo"
use_python(PYPY, required = TRUE)
sc <- import("scanpy", convert = FALSE)
an <- reticulate::import("anndata", convert = TRUE)

man <- read.csv(file.path(BASE, "data/sengstack_perturbseq/manifest_netid.csv"), stringsAsFactors = FALSE)
row <- man[man$label == "PD32_control", ]
wd <- file.path(BASE, "results/netID_grn_pdx", row$label)
dir.create(file.path(wd, "output"), recursive = TRUE, showWarnings = FALSE)
done <- file.path(wd, "prep.rds")
if (file.exists(done)) { cat("SKIP (done)\n"); quit(status = 0) }
setwd(wd)

if (!file.exists(file.path(wd, "output", "FateRes.h5ad"))) {
  system2(PYPY, c(file.path(BASE, "scripts/fate_dynamic_robust.py"),
                  shQuote(row$h5ad), "celltype", row$root, shQuote(file.path(wd, "output"))),
          wait = TRUE)
}
if (!file.exists(file.path(wd, "output", "FateRes.h5ad"))) {
  cat("PALANTIR FAILED\n"); quit(status = 1)
}

adata_exp <- sc$read_h5ad(file.path(wd, "output", "FateRes.h5ad"))
GEP <- t(reticulate::py_to_r(adata_exp$X))
rownames(GEP) <- rownames(reticulate::py_to_r(adata_exp$var))
colnames(GEP) <- rownames(reticulate::py_to_r(adata_exp$obs))
g <- rownames(GEP)
cat("FateRes loaded | genes:", length(g), "| cells:", ncol(GEP), "\n", flush = TRUE)

ad <- an$read_h5ad(row$h5ad)
X <- t(as.matrix(ad$X))
colnames(X) <- as.character(reticulate::py_to_r(ad$obs_names$tolist()))
rownames(X) <- as.character(reticulate::py_to_r(ad$var_names$tolist()))
X <- X[!duplicated(rownames(X)), ]
X <- X[, colSums(X) > 0]

# TF universe: the 200 perturbed TFs (guide assignment, script 63)
pc <- read.csv(file.path(BASE, "results/sengstack_perturbseq/percell_assigned.csv"), stringsAsFactors = FALSE)
tfs <- sort(unique(pc$tf[pc$tf != ""]))
write.csv(data.frame(tf = tfs), file.path(BASE, "results/netID_grn_pdx/pdx_tfs.csv"),
          row.names = FALSE)
cat("pdx TF universe:", length(tfs), "| in palantir gene set:",
    sum(tfs %in% g), "\n", flush = TRUE)

t1 <- Sys.time()
vcache <- file.path(wd, "varID_res.rds")
if (file.exists(vcache)) {
  varID_res <- readRDS(vcache)
} else {
  varID_res <- RaceID::pruneKnn(X[g, ], knn = 30, do.prune = TRUE,
                                no_cores = 2, pca.scale = TRUE, FSelect = TRUE)
  saveRDS(varID_res, vcache)
}
cat("pruneKnn:", round(as.numeric(difftime(Sys.time(), t1, units = "mins")), 1), "min\n", flush = TRUE)

n_cells <- as.integer(row$n_cells)
if (n_cells < 250) { ncell_adj <- n_cells; threshold_num <- 0 } else {
  ncell_adj <- max(50, min(200, as.integer(n_cells / 3))); threshold_num <- 2 }

saveRDS(list(Xg = X[g, ], varID_res = varID_res, g = g,
             ncell_adj = ncell_adj, threshold_num = threshold_num), done)
cat("PDX PREP DONE | Xg:", nrow(X[g, ]), "x", ncol(X[g, ]), "\n", flush = TRUE)
