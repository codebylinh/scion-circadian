###############################################################################
# Build the bundled example data in inst/extdata/arabidopsis/ from the full
# WT circadian SCION inputs.
#
# The full inputs (9,833 targets x 611 TFs x 48 samples) take hours to run
# with the app's defaults (10,000 trees), so the bundled example is a subset:
#   - every TF regulator (protein) and every TF phosphosite (phospho), unchanged
#   - the N_TARGETS most strongly rhythmic RNA targets, plus the core clock genes
# Rows are copied as-is (already z-scored per row), so values and file format are
# identical to the full inputs, just with fewer target rows.
#
# Rhythmicity score: share of a gene's variance explained by time of day
# (one-way ANOVA R^2 across the 12 ZTs, using the 4 replicates). It rewards
# genes whose ZT pattern is strong and reproducible across replicates.
#
# Usage (from the SCION repo root):
#   Rscript data-raw/make_example_data.R [path/to/SCION_inputs] [N_TARGETS]
# Default input folder: ../SCION_data_prep/output/SCION_inputs
# (written by SCION_data_prep/prep_all_inputs.R)
###############################################################################

args      <- commandArgs(trailingOnly = TRUE)
IN_DIR    <- if (length(args) >= 1) args[1] else "../SCION_data_prep/output/SCION_inputs"
N_TARGETS <- if (length(args) >= 2) as.integer(args[2]) else 300L
OUT_DIR   <- "inst/extdata/arabidopsis"
stopifnot(dir.exists(IN_DIR), dir.exists(OUT_DIR))

# core clock genes: always kept as targets so the example network shows them
CLOCK <- c(LHY = "AT1G01060", CCA1 = "AT2G46830", TOC1 = "AT5G61380",
           PRR5 = "AT5G24470", PRR7 = "AT5G02810", PRR9 = "AT2G46790",
           GI = "AT1G22770", ELF3 = "AT2G25930", ELF4 = "AT2G40080",
           LUX = "AT3G46640", RVE8 = "AT3G09600", LNK1 = "AT5G64170")

read_mat  <- function(f) as.matrix(read.csv(file.path(IN_DIR, f), row.names = 1, check.names = FALSE))
read_list <- function(f) read.csv(file.path(IN_DIR, f))[[1]]
write_list <- function(ids, f) write.csv(data.frame(x = ids), file.path(OUT_DIR, f), row.names = FALSE)

target_mat <- read_mat("target_mat_RNA.csv")
targets    <- read_list("target_list_RNA.csv")

# --- rank targets by ANOVA R^2 of expression on ZT -------------------------------
zt <- factor(sub("_.*$", "", colnames(target_mat)))
r2 <- apply(target_mat[targets, , drop = FALSE], 1, function(y) {
  y  <- y - mean(y)
  ss_between <- sum(tapply(y, zt, function(v) length(v) * mean(v)^2))
  ss_between / sum(y^2)
})
r2[!is.finite(r2)] <- 0
clock_kept <- intersect(CLOCK, targets)
ranked     <- setdiff(names(sort(r2, decreasing = TRUE)), clock_kept)
keep       <- c(clock_kept, head(ranked, N_TARGETS - length(clock_kept)))
keep       <- targets[targets %in% keep]          # preserve original order
cat(sprintf("Targets: %d of %d (min R^2 %.2f; clock genes kept: %s)\n",
            length(keep), length(targets), min(r2[keep]),
            paste(names(CLOCK)[CLOCK %in% clock_kept], collapse = ", ")))

# --- write the 8 files ----------------------------------------------------------
write.csv(target_mat[keep, , drop = FALSE], file.path(OUT_DIR, "target_mat_RNA.csv"))
write_list(keep, "target_list_RNA.csv")

for (type in c("protein", "phospho")) {
  regs <- read_list(sprintf("reg_list_%s.csv", type))
  file.copy(file.path(IN_DIR, sprintf("reg_mat_%s.csv", type)), OUT_DIR, overwrite = TRUE)
  file.copy(file.path(IN_DIR, sprintf("reg_list_%s.csv", type)), OUT_DIR, overwrite = TRUE)
  # clustering matrix: regulator rows + the kept targets (each row once)
  cl <- read_mat(sprintf("cluster_mat_%s.csv", type))
  cl <- cl[rownames(cl) %in% union(regs, keep), , drop = FALSE]
  stopifnot(all(regs %in% rownames(cl)), all(keep %in% rownames(cl)))
  write.csv(cl, file.path(OUT_DIR, sprintf("cluster_mat_%s.csv", type)))
  cat(sprintf("%s: %d regulators, clustering matrix %d rows\n", type, length(regs), nrow(cl)))
}
