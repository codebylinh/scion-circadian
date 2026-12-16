# SC-ION
Spatiotemporal Clustering and Inference of Omics Networks

[![DOI](https://zenodo.org/badge/232898677.svg)](https://zenodo.org/badge/latestdoi/232898677)

![SCION workflow: input target and regulator data, optionally cluster genes, infer a network per cluster, connect cluster hubs, threshold by permutation FDR, visualize the network, and optionally score network motifs (NMS) in Cytoscape](man/figures/workflow_schematic.svg)

## Installation

```r
install.packages("devtools")
devtools::install_github("nmclark2/SCION")
```

## Quick start

Shiny app:

```r
SCION::launchApp()
```

Click "Load example data" to try it with an
[Arabidopsis circadian time course](inst/extdata/arabidopsis/README.md), then run a network,
threshold it, and visualize it. The app's Help tab explains every option.

From a script:

```r
library(SCION)
result <- run_scion(
  target_data_file = "target.csv",
  reg_data_file = "regulators.csv"
)
```

Inputs can be CSV, TSV, tab-delimited text, SSV (semicolon-delimited), or GCT. See `?run_scion`
for all options, or [SCION.pdf](SCION.pdf) for the full reference manual.

## More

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
