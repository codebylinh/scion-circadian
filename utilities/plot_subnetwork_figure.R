# Two-panel network figure for the circadian example, laid out like Fig. 3 of the
# SCION paper ("Integration of TF-centered and kinase-signaling networks"):
#   top    -- the whole merged network, arranged by time (early peaks at the top),
#             with a box around the hub gene
#   bottom -- the hub's first-neighbor subnetwork, hub in the middle
#
# Needs the network files written by utilities/run_circadian_example.R:
#   output/circadian_protein_network.txt  (edges drawn as "Abundance", blue solid)
#   output/circadian_phospho_network.txt  (edges drawn as "Phosphosite", green dashed)
# Either one alone also works.
#
#   Rscript utilities/plot_subnetwork_figure.R            # auto-picks the hub
#   Rscript utilities/plot_subnetwork_figure.R AT5G61380  # a gene of your choice
#
# Writes output/subnetwork_<gene>.pdf and .png.

args <- commandArgs(trailingOnly = TRUE)
hub <- if (length(args) >= 1) toupper(args[1]) else NA
weight_quantile <- 0     # subnetwork: extra per-network weight quantile cut (0 = keep all;
                         # the network files are already filtered at Weight >= 0.33)
max_neighbors   <- 180   # subnetwork: at most this many of the hub's strongest neighbors
extra_edges     <- 2     # subnetwork: neighbor-neighbor edges kept = extra_edges x neighbors

# ---- locate the SCION folder ------------------------------------------------
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
here <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
root <- normalizePath(here, winslash = "/")
while (!file.exists(file.path(root, "DESCRIPTION")) && dirname(root) != root) root <- dirname(root)
out_dir <- file.path(root, "output")
ext_dir <- file.path(root, "inst", "extdata", "arabidopsis")

# ---- read networks -----------------------------------------------------------
read_net <- function(file, type) {
  path <- file.path(out_dir, file)
  if (!file.exists(path)) return(NULL)
  net <- utils::read.delim(path, stringsAsFactors = FALSE)
  # a phospho regulator can have several sites on the same gene -> one edge per gene pair
  net <- stats::aggregate(Weight ~ Regulator + Target, data = net, FUN = max)
  net$Strong <- net$Weight >= stats::quantile(net$Weight, weight_quantile)
  net$Type <- type
  net
}
all_edges <- rbind(read_net("circadian_protein_network.txt", "Abundance"),
                   read_net("circadian_phospho_network.txt", "Phosphosite"))
if (is.null(all_edges)) stop("No network files in ", out_dir, ". Run utilities/run_circadian_example.R first.")
all_edges <- all_edges[all_edges$Regulator != all_edges$Target, ]
edges <- all_edges[all_edges$Strong, ]

# ---- peak time of each gene (for the temporal layout) ------------------------
read_cluster <- function(file) {
  path <- file.path(ext_dir, file)
  if (!file.exists(path)) return(NULL)
  m <- as.matrix(utils::read.csv(path, row.names = 1, check.names = FALSE))
  gene <- sub("\\..*$", "", rownames(m))           # phosphosite rows -> their gene
  s <- rowsum(m, gene)                              # mean over a gene's sites
  s / as.vector(table(gene)[rownames(s)])
}
cm <- rbind(read_cluster("cluster_mat_protein.csv"), read_cluster("cluster_mat_phospho.csv"))
cm <- cm[!duplicated(rownames(cm)), , drop = FALSE]
zt <- as.numeric(sub("^ZT", "", colnames(cm)))
# cosinor phase: hour of day (0-24) at which the gene peaks
phase <- (atan2(cm %*% sin(2 * pi * zt / 24), cm %*% cos(2 * pi * zt / 24)) * 24 / (2 * pi)) %% 24
phase <- stats::setNames(as.vector(phase), rownames(cm))

# ---- pick the hub ------------------------------------------------------------
if (is.na(hub)) {
  # TOC1 (a core clock TF, like BES1 in the paper) if it is a regulator here,
  # else the regulator with the most strong edges (as regulator or as target)
  deg <- table(c(edges$Regulator, edges$Target))
  deg <- deg[names(deg) %in% edges$Regulator]
  hub <- if ("AT5G61380" %in% names(deg)) "AT5G61380" else names(sort(deg, decreasing = TRUE))[1]
}
# genes in the bundled RNA target list: the most strongly rhythmic ones (core clock genes included)
rhythmic <- utils::read.csv(file.path(ext_dir, "target_list_RNA.csv"))[[1]]
hub_edges <- edges[edges$Regulator == hub | edges$Target == hub, ]
if (!nrow(hub_edges)) stop(hub, " has no edges in the network.")
hub_edges <- hub_edges[order(-hub_edges$Weight), ]
hub_edges$Other <- ifelse(hub_edges$Regulator == hub, hub_edges$Target, hub_edges$Regulator)
neighbors <- utils::head(unique(hub_edges$Other), max_neighbors)
nodes <- c(hub, neighbors)
hub_edges <- hub_edges[hub_edges$Other %in% neighbors, names(edges)]
among <- edges[edges$Regulator %in% neighbors & edges$Target %in% neighbors, ]
among <- utils::head(among[order(-among$Weight), ], extra_edges * length(neighbors))
sub <- rbind(hub_edges, among)

# ---- styling -----------------------------------------------------------------
clock <- c(LHY = "AT1G01060", CCA1 = "AT2G46830", TOC1 = "AT5G61380", PRR5 = "AT5G24470",
           PRR7 = "AT5G02810", PRR9 = "AT2G46790", GI = "AT1G22770", ELF3 = "AT2G25930",
           ELF4 = "AT2G40080", LUX = "AT3G46640", RVE8 = "AT3G09600", LNK1 = "AT5G64170")
col_abund <- "#3d3df5"; col_phos <- "#7cbf3f"
col_clock <- "#eba574"; col_gene <- "#dcdcdc"
label_of <- function(id) ifelse(id %in% clock, names(clock)[match(id, clock)], id)
edge_col <- function(type, alpha) grDevices::adjustcolor(ifelse(type == "Abundance", col_abund, col_phos), alpha)

# ---- top panel layout: whole network, y = peak time --------------------------
all_nodes <- unique(c(all_edges$Regulator, all_edges$Target))
g_all <- igraph::graph_from_data_frame(all_edges[, c("Regulator", "Target")], directed = FALSE,
                                       vertices = data.frame(name = all_nodes))
g_all <- igraph::simplify(g_all)
set.seed(1)
lay_all <- igraph::layout_with_fr(g_all, niter = 500)
lay_all <- lay_all - matrix(colMeans(lay_all), nrow(lay_all), 2, byrow = TRUE)
# keep the hairball's shape but reorder heights by peak time: earliest peak gets the top
# height, latest the bottom (genes with no time course keep their own height)
ph <- phase[all_nodes]; known <- !is.na(ph)
lay_all[known, 2] <- sort(lay_all[known, 2], decreasing = TRUE)[rank(ph[known], ties.method = "first")]
lay_all <- lay_all / max(abs(lay_all))
rownames(lay_all) <- all_nodes

# ---- bottom panel layout: hub in the center, neighbors spread over a disc ----
g <- igraph::graph_from_data_frame(sub[, c("Regulator", "Target")], directed = TRUE,
                                   vertices = data.frame(name = nodes))
set.seed(1)
lay <- igraph::layout_with_fr(igraph::as_undirected(g, mode = "collapse"), niter = 3000)
lay <- lay - matrix(lay[1, ], nrow(lay), 2, byrow = TRUE)
ang <- atan2(lay[, 2], lay[, 1])
r <- sqrt(rowSums(lay^2))
n <- length(neighbors)
r_new <- c(0, 0.12 + 0.88 * sqrt((rank(r[-1]) - 0.5) / n))  # even density, empty ring around the hub
lay <- cbind(r_new * cos(ang), r_new * sin(ang))
# nudge apart nodes that sit on top of each other so their labels stay readable
for (it in 1:200) {
  d <- as.matrix(stats::dist(lay)); diag(d) <- Inf
  close <- which(d < 0.075, arr.ind = TRUE)
  if (!nrow(close)) break
  for (k in seq_len(nrow(close))) {
    i <- close[k, 1]; j <- close[k, 2]
    if (i == 1) next
    v <- lay[i, ] - lay[j, ]; if (all(v == 0)) v <- stats::runif(2) - 0.5
    lay[i, ] <- lay[i, ] + 0.01 * v / sqrt(sum(v^2))
  }
}
lay[, 1] <- lay[, 1] * 1.15                          # a little wider than tall, like the paper

# ---- draw --------------------------------------------------------------------
draw_edges <- function(xy, e, alpha, lwd, arrow_len, shorten) {
  from <- xy[e$Regulator, , drop = FALSE]; to <- xy[e$Target, , drop = FALSE]
  v <- to - from; len <- sqrt(rowSums(v^2)); len[len == 0] <- 1
  to <- to - v / len * shorten
  lty <- ifelse(e$Type == "Abundance", 1, 2)
  ord <- order(e$Type == "Abundance")                  # phosphosite edges underneath
  if (arrow_len > 0) {
    graphics::arrows(from[ord, 1], from[ord, 2], to[ord, 1], to[ord, 2], length = arrow_len, angle = 20,
                     col = edge_col(e$Type[ord], alpha), lty = lty[ord], lwd = lwd)
  } else {
    graphics::segments(from[ord, 1], from[ord, 2], to[ord, 1], to[ord, 2],
                       col = edge_col(e$Type[ord], alpha), lty = lty[ord], lwd = lwd)
  }
}

draw <- function() {
  graphics::par(mar = c(0, 0, 0, 0), oma = c(0, 0, 0, 0), family = "sans")
  graphics::plot.new()

  # figure regions (fractions of the page): top box, bottom box, caption
  top_fig <- c(0.10, 0.39, 0.735, 0.985)
  bot_fig <- c(0.10, 0.92, 0.085, 0.725)

  # --- top: whole network ---
  graphics::par(fig = top_fig, new = TRUE, mar = c(0.3, 0.3, 0.3, 0.3))
  graphics::plot(NA, xlim = c(-1.1, 1.1), ylim = c(-1.1, 1.45), axes = FALSE, xlab = "", ylab = "")
  graphics::box(lwd = 1.2)
  graphics::text(0, 1.27, "TF-centered regulatory\nnetworks (protein + phospho)", cex = 1.0)
  draw_edges(lay_all, all_edges, alpha = 0.035, lwd = 0.35, arrow_len = 0, shorten = 0)
  graphics::points(lay_all, pch = 16, cex = 0.15, col = grDevices::adjustcolor("#4a6b3a", 0.6))
  # time arrow
  graphics::polygon(c(-0.98, -0.82, -0.82, -0.72, -0.90, -1.08, -0.98),
                    c(0.75, 0.75, -0.30, -0.30, -0.65, -0.30, -0.30),
                    col = "#9e9e9e", border = "#333333", lwd = 1.5)
  graphics::text(-0.90, 0.25, "Time", srt = 90, cex = 1.0)
  # zoom box around the hub
  hx <- lay_all[hub, 1]; hy <- lay_all[hub, 2]; bw <- 0.15
  graphics::rect(hx - bw, hy - bw, hx + bw, hy + bw, lwd = 2, border = "#222222")
  box_ndc <- cbind(graphics::grconvertX(c(hx - bw, hx + bw), "user", "ndc"),
                   graphics::grconvertY(c(hy - bw, hy - bw), "user", "ndc"))

  # --- bottom: first-neighbor subnetwork ---
  graphics::par(fig = bot_fig, new = TRUE, mar = c(0.3, 0.3, 2.2, 0.3))
  xy <- lay; rownames(xy) <- nodes
  graphics::plot(NA, xlim = range(xy[, 1]) + c(-0.08, 0.08), ylim = range(xy[, 2]) + c(-0.05, 0.03),
                 axes = FALSE, xlab = "", ylab = "")
  graphics::box(lwd = 2)
  hub_name <- if (hub %in% clock) label_of(hub) else hub
  graphics::mtext(paste(hub_name, "first-neighbor subnetwork"), side = 3, line = 0.5, cex = 1.15)
  draw_edges(xy, sub, alpha = 0.6, lwd = 1, arrow_len = 0.05, shorten = 0.022)
  # every target is one of the rhythmic genes by design, so highlight the core clock genes instead
  is_clock <- nodes %in% clock
  is_tf <- is_clock & nodes != hub              # highlighted (orange) genes
  graphics::points(xy, pch = 21, bg = ifelse(is_tf, col_clock, col_gene), col = NA,
                   cex = ifelse(nodes == hub, 2.6, ifelse(is_tf, 2.4, 1.9)))
  graphics::text(xy, labels = label_of(nodes), cex = ifelse(nodes == hub, 0.62, 0.45),
                 font = ifelse(nodes == hub | is_clock, 2, 1))
  usr <- graphics::par("usr")
  panel_ndc <- cbind(graphics::grconvertX(usr[1:2], "user", "ndc"),
                     graphics::grconvertY(c(usr[4], usr[4]), "user", "ndc"))
  graphics::legend("bottomleft", bty = "n", cex = 0.95, inset = c(0.005, 0.005), y.intersp = 1.05,
                   legend = c("Abundance", "Phosphosite", "Core clock gene"),
                   col = c(col_abund, col_phos, col_clock), lty = c(1, 2, NA), lwd = c(2.5, 2.5, NA),
                   pch = c(NA, NA, 16), pt.cex = c(NA, NA, 2.2))

  # --- zoom connector lines, drawn on the whole page ---
  graphics::par(fig = c(0, 1, 0, 1), new = TRUE, mar = c(0, 0, 0, 0))
  graphics::plot(NA, xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i", axes = FALSE, xlab = "", ylab = "")
  graphics::segments(box_ndc[, 1], box_ndc[, 2], panel_ndc[, 1], panel_ndc[, 2], lwd = 1.2)

  # --- caption ---
  graphics::text(0.06, 0.06, adj = c(0, 1), cex = 0.78, xpd = NA, labels = paste0(
    "Integration of TF-centered networks. (Top) Merged networks: TF abundance, blue solid; TF phosphosite, ",
    "green dashed.\nThe network is arranged temporally, with genes peaking early in the day at the top and later ",
    "towards the bottom.\n(Bottom) First-neighbor subnetwork of ", hub_name,
    sprintf(" (%d genes, %d edges; edge weight >= 0.33, self-edges removed). Genes are gray circles;\ncore clock genes (LHY, CCA1, TOC1, PRR5/7/9, GI, ELF3/4, LUX, RVE8, LNK1) are orange and named in bold.",
            length(nodes), nrow(sub))))
}

base <- file.path(out_dir, paste0("subnetwork_", hub))
grDevices::pdf(paste0(base, ".pdf"), width = 10, height = 12); draw(); invisible(grDevices::dev.off())
grDevices::png(paste0(base, ".png"), width = 10, height = 12, units = "in", res = 200); draw(); invisible(grDevices::dev.off())
message("Hub: ", hub, " | ", length(nodes), " genes, ", nrow(sub), " edges")
message("Written: ", base, ".pdf / .png")
