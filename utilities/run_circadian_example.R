# Run SCION on the bundled Arabidopsis circadian example data.
#
# Output always goes to <SCION folder>/output/, no matter where this is run from:
#   - RStudio: open SCION.Rproj, open this file, click "Source"
#   - Terminal: Rscript utilities/run_circadian_example.R [phospho|protein] [dtw_threshold] [min_weight]
#
# Writes, for each run:
#   circadian_<reg_type>_network_unfiltered.txt  every edge SCION inferred
#   circadian_<reg_type>_network.txt             edges with Weight >= min_weight, self-edges
#                                                (a TF predicting its own transcript) removed,
#                                                duplicate cluster/hub-step edges merged;
#                                                tab-separated, Cytoscape-importable
# plus weight / out-degree diagnostic PDFs of the filtered network.

# ---- settings --------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
reg_type  <- if (length(args) >= 1) args[1] else "phospho"   # "phospho" (~1-2 min) or "protein"
# DTW clustering threshold: share of aligned time points two profiles must match to share
# a cluster. With 12 time points the package default (0.5) splits the data into many small
# clusters, and clusters with fewer than 3 TFs get no edges at all; 0.3 merges them.
dtw_threshold <- if (length(args) >= 2) as.numeric(args[2]) else 0.3
min_weight    <- if (length(args) >= 3) as.numeric(args[3]) else 0.33   # edge weight cut-off
num_cores <- max(1, parallel::detectCores() - 2)
stopifnot(reg_type %in% c("phospho", "protein"), dtw_threshold > 0, dtw_threshold <= 1)

# ---- locate the SCION folder (the one holding DESCRIPTION) ------------------
find_scion_root <- function() {
  starts <- getwd()
  # When run via Rscript, also start from this script's own location.
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(file_arg)) starts <- c(dirname(normalizePath(sub("^--file=", "", file_arg[1]))), starts)
  # When sourced in RStudio, start from the sourced file's location.
  if (!is.null(sys.frames()[[1]]$ofile)) starts <- c(dirname(normalizePath(sys.frames()[[1]]$ofile)), starts)

  for (dir in starts) {
    dir <- normalizePath(dir, winslash = "/")
    repeat {
      desc <- file.path(dir, "DESCRIPTION")
      if (file.exists(desc) && identical(unname(read.dcf(desc, "Package")[1, 1]), "SCION")) return(dir)
      parent <- dirname(dir)
      if (parent == dir) break
      dir <- parent
    }
  }
  stop("Could not find the SCION folder. Open SCION.Rproj in RStudio (or cd into it) and try again.")
}

scion_root <- find_scion_root()
out_dir <- file.path(scion_root, "output")
dir.create(out_dir, showWarnings = FALSE)

# ---- run -------------------------------------------------------------------
pkgload::load_all(scion_root, quiet = TRUE)
d <- file.path(scion_root, "inst", "extdata", "arabidopsis")
output_file     <- file.path(out_dir, paste0("circadian_", reg_type, "_network.txt"))
unfiltered_file <- file.path(out_dir, paste0("circadian_", reg_type, "_network_unfiltered.txt"))

message("Running SCION (", reg_type, " regulators, DTW threshold ", dtw_threshold, ", ",
        num_cores, " cores)...")
res <- run_scion(
  target_data_file     = file.path(d, "target_mat_RNA.csv"),
  reg_data_file        = file.path(d, paste0("reg_mat_", reg_type, ".csv")),
  target_genes_file    = file.path(d, "target_list_RNA.csv"),
  reg_genes_file       = file.path(d, paste0("reg_list_", reg_type, ".csv")),
  clustering_method    = "dtw",
  clustering_data_file = file.path(d, paste0("cluster_mat_", reg_type, ".csv")),
  clustering_threshold = dtw_threshold,
  num.cores            = num_cores
)

# ---- filter: weight cut-off, no self-edges ------------------------------------
# Applied after inference rather than via run_scion(weightthreshold = ...), so the
# per-cluster hub picking (and so the hub network) is the same as in the unfiltered run.
raw  <- res$network
self <- raw$Regulator == raw$Target   # phospho networks keep the site in their own Site column
net  <- raw[raw$Weight >= min_weight & !self, ]
# a pair of hubs can get an edge both from its cluster and from the hub network:
# keep one edge per pair (per site, for phospho), the stronger one
key_cols <- intersect(c("Regulator", "Site", "Target"), names(net))
net <- net[order(-net$Weight), ]
n_dup <- sum(duplicated(net[key_cols]))
net <- net[!duplicated(net[key_cols]), ]
rownames(net) <- NULL

write_scion_network(raw, unfiltered_file)
write_scion_network(net, output_file)
res$network <- net
save_diagnostic_plots(res, out_dir, prefix = tools::file_path_sans_ext(basename(output_file)))

summarize <- function(x) sprintf("%d edges, %d regulators, %d targets", nrow(x),
                                 length(unique(x$Regulator)), length(unique(x$Target)))
n_targets <- length(utils::read.csv(file.path(d, "target_list_RNA.csv"))[[1]])
message("Clusters: ", length(unique(res$cluster_assignment$clusters)))
message("Unfiltered: ", summarize(raw), " (", sum(self), " self-edges)")
message("Filtered (weight >= ", min_weight, ", no self-edges, ", n_dup, " duplicate pairs merged): ",
        summarize(net), " -- ",
        length(unique(net$Target)), " of ", n_targets, " targets covered")
message("Output written to: ", out_dir)
