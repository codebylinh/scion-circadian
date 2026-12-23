# SC-ION: finding plant clock regulators step by step

SC-ION (Spatiotemporal Clustering and Inference of Omics Networks) is an R package that predicts
which transcription factors (TFs) regulate which genes from multi-omics data.

[![DOI](https://zenodo.org/badge/232898677.svg)](https://zenodo.org/badge/latestdoi/232898677)

This README is a protocol. Follow it from top to bottom to replicate our analysis of a wild-type
*Arabidopsis* circadian time course. To use SC-ION on your own data instead, see
[Using SC-ION on your own data](#using-sc-ion-on-your-own-data).

![SCION workflow: input target and regulator data, optionally cluster genes, infer a network per cluster, connect cluster hubs, threshold by permutation FDR, visualize the network, and optionally score network motifs (NMS) in Cytoscape](man/figures/workflow_schematic.svg)

**Contents:** [Protocol](#protocol) · [Software](#software) · [Sample dataset](#sample-dataset) ·
[Stage 1](#stage-1---check-the-input-data) · [Stage 2](#stage-2---infer-the-networks) ·
[Stage 3](#stage-3---analyse-the-networks) · [Troubleshooting](#troubleshooting)

## Protocol

**Question:** which TFs drive the 24-hour rhythm of gene expression, and does SC-ION find the known
clock genes without being told what they are?

The protocol has three stages:

- **Stage 1 - Check the input data.** The prepared data are included, so nothing needs to be downloaded separately.
- **Stage 2 - Infer the networks.** Run SC-ION twice on the same 300 target genes: once with TF
  abundance and once with TF phosphosites as regulators.
- **Stage 3 - Analyse the networks.** Rank the TFs, test whether clock genes are enriched among the
  top hubs, look up known links, and draw subnetworks.

After the software is installed, the whole protocol takes about 5 minutes on a desktop computer.

## Software

### 1. Install R and Git

Install [R](https://cran.r-project.org) (version 4.0 or later) and [Git](https://git-scm.com).
RStudio is optional. Check both from a terminal:

```bash
Rscript --version
git --version
```

This protocol was tested with R 4.6.1 on Windows 11.

### 2. Download the code and data

```bash
git clone --branch example-data-circadian https://github.com/codebylinh/scion-circadian.git
cd scion-circadian
```

Run every later command from inside this `scion-circadian` folder.

### 3. Install the R packages

Start R in the same folder (type `R` in Bash or `R.exe` in PowerShell, or open `SCION.Rproj` in
RStudio) and run:

```r
install.packages("devtools")
devtools::install_deps()
```

This installs the packages listed in [DESCRIPTION](DESCRIPTION). The main ones are:

| Package | Used for |
|---|---|
| `dtw`, `dtwclust` | grouping genes with a similar rhythm |
| `randomForest` | scoring TF → target links (GENIE3 method) |
| `igraph` | drawing networks |

### 4. Check that SC-ION loads

You do not need to install SC-ION itself, because the scripts load it from the folder. In R:

```r
pkgload::load_all()
packageVersion("SCION")   # should print 5.0
```

## Sample dataset

Wild-type *Arabidopsis* was sampled every 2 hours for one day (ZT01, ZT03, ..., ZT23) with 4
biological replicates: 12 time points x 4 replicates = 48 samples. RNA, protein and phosphosites were
measured. All values are z-scored per row.

The files are in [`inst/extdata/arabidopsis/`](inst/extdata/arabidopsis/README.md):

| File | Contents |
|---|---|
| `target_mat_RNA.csv`, `target_list_RNA.csv` | 300 strongly rhythmic target genes (RNA) |
| `reg_mat_protein.csv`, `reg_list_protein.csv` | 611 TFs: 192 measured as protein, 419 filled in from RNA |
| `reg_mat_phospho.csv`, `reg_list_phospho.csv` | 178 rhythmic TF phosphosites |
| `cluster_mat_protein.csv`, `cluster_mat_phospho.csv` | mean of each time point, used for clustering |

## Procedure

### Stage 1 - Check the input data

In R, check that the three main tables have the expected size:

```r
d <- "inst/extdata/arabidopsis/"
dim(read.csv(paste0(d, "target_mat_RNA.csv"), row.names = 1))    # 300 genes, 48 samples
dim(read.csv(paste0(d, "reg_mat_protein.csv"), row.names = 1))   # 611 TFs, 48 samples
dim(read.csv(paste0(d, "reg_mat_phospho.csv"), row.names = 1))   # 178 sites, 48 samples
```

<details>
<summary>Optional: how the 300 target genes were chosen</summary>

The full dataset has 9,833 rhythmic genes and takes hours to run. The 300 genes were picked by how much
of their variation is explained by time of day, and the core clock genes were always kept. The command
was:

```bash
Rscript data-raw/make_example_data.R path/to/SCION_inputs 300
```

The full input tables are **not** in this repository, so you cannot run this step without them. You do
not need it for the rest of the protocol.

</details>

### Stage 2 - Infer the networks

#### 2a. Run SC-ION

In a terminal, run these commands one after the other. Each takes about 1 to 2 minutes.

```bash
Rscript utilities/run_circadian_example.R protein 0.3 0.33
Rscript utilities/run_circadian_example.R phospho 0.3 0.33
```

#### Explanation of the parameters used

1. **`protein` or `phospho`** is the type of regulator: TF abundance or TF phosphosites.
2. **`0.3` is the clustering threshold:** the share of time points that must line up for two genes to
   join the same cluster. The package default is 0.5. With only 12 time points, 0.5 gives many small
   clusters, and clusters with fewer than 3 TFs get no links at all.
3. **`0.33` is the minimum edge weight.** SC-ION scores every link from 0 to 1, and links below 0.33 are
   removed as weak. See the next section for why.

#### Why 0.33?

**Where it comes from.** 0.33 is the default in the [SC-ION v3.2 tutorial](legacy/SCION_v3.2_vignette.html).
The published version of the tutorial uses it for both the protein and the phosphosite network
([Clark et al. 2023](https://doi.org/10.1007/978-1-0716-3354-0_15), Figure 3). The authors do not explain
the exact number, so treat it as a convention, not a statistical threshold.

**Why a cut-off is needed.** Without one, SC-ION links nearly every TF to every gene in its cluster. In the
protein network, 157 TFs tie at 86 targets, so the ranking only shows cluster size, not which TFs matter.

**Why 0.33 suits these data.** We compared it with no cut-off, a looser one and a stricter one:

| Cut-off | Protein: edges | Protein: TFs | Protein: targets | Phospho: edges | Phospho: targets | Clock TFs in top 10% |
|---|---|---|---|---|---|---|
| none | 43,579 | 606 | 291 | 8,099 | 280 | 0 of 8 |
| 0.2 | 16,692 | 564 | 291 | 4,340 | 278 | 6 of 8 |
| **0.33** | **6,318** | **402** | **290** | **2,183** | **276** | **6 of 8** |
| 0.5 | 2,180 | 226 | 289 | 753 | 263 | 5 of 8 |

Self-links and duplicates are already removed here, so the "none" row is smaller than "All edges" in step 2b.

- **It removes weak links.** Weights peak at about 0.1 to 0.15, and 86% of protein links and 73% of phosphosite links are below 0.33.
- **It loses almost no targets:** 1 in the protein network and 4 in the phosphosite network.
- **A looser cut-off adds little.** 0.2 keeps 2.6 times more protein edges but no extra clock TFs in the top 10%.
- **A stricter cut-off removes too much.** 0.5 drops 44% of the TFs in the protein network.
- **The main result does not depend on the exact value.** It holds from 0.2 to 0.5, but not with no cut-off or a
  very low one. Step 3c lets you check the range from 0.2 to 0.5.

For a cut-off calculated from the data, SC-ION version 5 also offers permutation-based FDR thresholding. We
did not use it here.

#### Other details

The script also removes links from a TF to itself, and keeps only the stronger link when a pair appears
twice. The random seed is fixed, so repeated runs give the same result.

#### 2b. Check the result

Each run prints a summary. It should match:

| Run | Clusters | All edges | Edges kept | TFs kept | Targets covered |
|---|---|---|---|---|---|
| `protein` | 20 | 47,261 | 6,318 | 402 | 290 of 300 |
| `phospho` | 22 | 8,264 | 2,183 | 110 | 276 of 300 |

The results are written to `output/`:

| File | Contents |
|---|---|
| `circadian_<type>_network.txt` | the filtered network, used in Stage 3 |
| `circadian_<type>_network_unfiltered.txt` | every link SC-ION scored |
| `circadian_<type>_network_weight_distribution.pdf` | histogram of edge weights |
| `circadian_<type>_network_outdegree_distribution.pdf` | number of targets per TF |

Each row of a network file is one predicted link: `Regulator`, `Target` and `Weight` (plus `Site` for
phosphosites).

### Stage 3 - Analyse the networks

Run steps 3a to 3d in the same R session.

#### 3a. Rank the TFs

TFs are ranked by out-degree, the number of different genes each one is predicted to regulate:

```r
net <- read.delim("output/circadian_protein_network.txt")

hubs <- aggregate(Target ~ Regulator, net, function(x) length(unique(x)))
hubs$Median_weight <- round(tapply(net$Weight, net$Regulator, median)[hubs$Regulator], 2)
hubs <- hubs[order(-hubs$Target), ]
hubs$Rank <- rank(-hubs$Target, ties.method = "min")
head(hubs, 13)
```

The top TFs should be AT3G59060 (PIF5) and AT5G48250 (BBX8), with 64 targets each. Four TFs tie at
rank 10 with 56 targets, including the clock gene RVE4 (AT5G02840).

#### 3b. Test whether clock genes are hubs

```r
clock <- c(RVE4 = "AT5G02840", TOC1 = "AT5G61380", LHY = "AT1G01060", PRR9 = "AT2G46790",
           RVE1 = "AT5G17300", PRR7 = "AT5G02810", LUX = "AT3G46640", CCA1 = "AT2G46830")
setNames(hubs$Rank[match(clock, hubs$Regulator)], names(clock))
# RVE4 TOC1  LHY PRR9 RVE1 PRR7  LUX CCA1
#   10   14   15   15   18   36   58   70

# chance of 6 or more of the 8 clock TFs being in the top 40 of 402
phyper(5, 8, 402 - 8, 40, lower.tail = FALSE)   # 1.6e-05
```

Six of the eight clock TFs are in the top 10% (40 TFs). By chance you would expect 0.8.

#### 3c. Check that the result does not depend on the 0.33 cut-off

```r
all_edges <- read.delim("output/circadian_protein_network_unfiltered.txt")
all_edges <- all_edges[all_edges$Regulator != all_edges$Target, ]

for (cutoff in c(0.2, 0.25, 0.3, 0.33, 0.4, 0.5)) {
  kept <- unique(all_edges[all_edges$Weight >= cutoff, c("Regulator", "Target")])
  n <- sort(table(kept$Regulator), decreasing = TRUE)
  top <- names(n)[n >= n[floor(length(n) / 10)]]   # top 10%, ties included
  cat("cut-off", cutoff, ":", sum(clock %in% top), "of 8 clock TFs in the top 10%\n")
}
```

You should get 6 of 8 for cut-offs from 0.2 to 0.33, and 5 of 8 for 0.4 and 0.5.

#### 3d. Look up known clock links

```r
phos <- read.delim("output/circadian_phospho_network.txt")

subset(net,  Regulator == "AT1G01060" & Target == "AT3G09600")   # LHY  -> RVE8, 0.92
subset(net,  Regulator == "AT5G61380" & Target == "AT2G46830")   # TOC1 -> CCA1, 0.47
subset(net,  Regulator == "AT2G46830" & Target == "AT5G61380")   # CCA1 -> TOC1, 0.59
subset(phos, Regulator == "AT5G61380" & Target == "AT1G01060")   # TOC1 -> LHY,  0.35
subset(phos, Regulator == "AT2G19810" & Target == "AT5G61380")   # OZF1 -> TOC1, 0.39 and 0.35
```

The first four links are known from the literature. The last one is a new candidate.

#### 3e. Draw the subnetworks

In a terminal, give the script the ID of the gene you want in the centre:

```bash
Rscript utilities/plot_subnetwork_figure.R AT5G61380
Rscript utilities/plot_subnetwork_figure.R AT2G19810
```

| Gene | Why | Expected size |
|---|---|---|
| AT5G61380 (TOC1) | positive control, a known clock gene | 147 genes, 451 edges |
| AT2G19810 (OZF1) | new candidate regulator | 54 genes, 164 edges |

Each figure is saved in `output/` as `subnetwork_<gene>.pdf` and `.png`. The script also prints the
number of genes and edges, which should match the table.

#### 3f. Optional: use Cytoscape, as in the original paper

[Clark et al. (2021)](https://doi.org/10.1038/s41467-021-26165-3) drew their networks in Cytoscape and
ranked TFs with a Network Motif Score (NMS) instead of out-degree. We did not run this step. To try it:

1. Import `output/circadian_protein_network.txt` into [Cytoscape](https://cytoscape.org), with
   `Regulator` as the source, `Target` as the target and `Weight` as an edge attribute.
2. Count feed-forward loops, feedback loops, diamonds and bi-fans with the NetMatchStar app. Save each
   result as a text file.
3. Export the node table as `node-table.csv` into the same folder as the motif files.
4. From that folder, run [`utilities/NMS.R`](utilities/NMS.R) to calculate the scores.

### How to read the results

An edge weight says how well a TF predicts a target. It does not prove that the TF binds the gene, and it
does not say whether the TF switches the gene on or off. New links need to be tested in the lab.

## Troubleshooting

| Problem | Solution |
|---|---|
| `Rscript` is not recognised (Windows) | Add the R `bin` folder to your PATH, for example `C:\Program Files\R\R-4.6.1\bin`, then reopen the terminal. |
| `git clone` stops with `early EOF` or `Connection was reset` | The download was interrupted. Run it again, or add `--depth 1` for a smaller download. |
| `there is no package called ...` | Start R in the `scion-circadian` folder and run `devtools::install_deps()` again. |
| `Could not find the SCION folder` | Run `cd scion-circadian` first. |
| `No network files in ...` | Run Stage 2 before Stage 3. |
| Stage 2 takes much longer than 2 minutes | Plug in your laptop and turn off battery-saving or silent mode. The script uses all but two CPU cores. |
| Your numbers differ from the tables | Check that you used `0.3 0.33` and the `example-data-circadian` branch. A different R or package version can also cause small changes. |

## Using SC-ION on your own data

**With the app.** Install the packages the app needs, then start it from R in this folder:

```r
devtools::install_deps(dependencies = TRUE)
pkgload::load_all()
launchApp()
```

Click "Load example data" to try it. The Help tab explains every option.

**From a script:**

```r
result <- run_scion(
  target_data_file = "target.csv",
  reg_data_file = "regulators.csv"
)
```

Inputs can be CSV, TSV, tab-delimited text, SSV (semicolon-delimited), or GCT. See `?run_scion` for all
options, or [SCION.pdf](SCION.pdf) for the full manual.

## More

- **Original package:** [nmclark2/SCION](https://github.com/nmclark2/SCION)
- **Tutorial:** [book chapter](https://doi.org/10.1007/978-1-0716-3354-0_15)
  ([free pre-print](https://doi.org/10.5281/zenodo.8339502)). It uses version 3.2
  ([old vignette](legacy/SCION_v3.2_vignette.html)); to replicate its results in version 5+, keep
  newer parameters at their defaults and enter its 0.33 edge-weight cutoff on the Network
  Diagnostics tab.
- **Terra:** SCION is also a task in [PANOPLY](https://github.com/broadinstitute/PANOPLY).
- **Version history:** [NEWS.md](NEWS.md)

## Citation

Please cite this repository (DOI badge above) and:

Clark, N.M., Nolan, T.M., Wang, P. et al. Integrated omics networks reveal the temporal signaling events of brassinosteroid response in Arabidopsis. Nat Commun 12, 5858 (2021). https://doi.org/10.1038/s41467-021-26165-3
