# Arabidopsis example data

Used by the Shiny app's "Load example data" button and available via
`system.file("extdata", "arabidopsis", package = "SCION")`.

Wild-type Arabidopsis circadian time course: 12 time points (ZT01, ZT03, ..., ZT23) x 4
biological replicates = 48 samples, with column names like `ZT01_1`. All expression
matrices are z-scored per row.

- `target_mat_RNA.csv` / `target_list_RNA.csv` -- RNA-seq (TPM, rhythmic by cosinor,
  q < 0.05), 300 target genes (see "Subset" below).
- `reg_mat_protein.csv` / `reg_list_protein.csv` -- 611 TF regulators (AGRIS TF list):
  192 measured at protein level (MS2 quantity), 419 filled in from RNA.
- `reg_mat_phospho.csv` / `reg_list_phospho.csv` -- 178 rhythmic TF phosphosites
  (q < 0.2), named in dot notation as gene + phosphopeptide, e.g. `AT1G04990.sSDKIEDAFR`.
  The app's "Example regulator type" selector picks between this and the protein variant
  above; both pair with the same RNA target matrix/list.
- `cluster_mat_protein.csv` / `cluster_mat_phospho.csv` -- clustering matrices (12 per-ZT
  means, z-scored), one per regulator type, used when the "Load example data" button's
  default temporal (DTW) clustering step runs. Each holds that type's regulator rows plus
  the 300 targets.

**Subset**: the full dataset has 9,833 rhythmic targets and takes hours to run with the
app's defaults (10,000 trees). To keep the example quick, only the 300 most strongly
rhythmic targets are bundled. Rhythmicity is ranked by the share of a gene's variance
explained by time of day (one-way ANOVA R^2 across the 12 ZTs). The core clock genes
(LHY, CCA1, TOC1, PRR7, PRR9, GI, ELF3, ELF4, LUX, RVE8, LNK1) are always kept. All
regulators are kept, and rows are copied unchanged. With the app's settings and 6 cores,
a run takes about 1.5 minutes (protein) or under 1 minute (phospho).

**Provenance**: the full inputs are written by `SCION_data_prep/prep_all_inputs.R`
(kept outside this repo) from the raw RNA, proteome and phosphoproteome files listed in
that script's header. `data-raw/make_example_data.R` then builds this subset from them:

    Rscript data-raw/make_example_data.R path/to/SCION_inputs 300

These files replace the earlier jasmonic acid (JA) example (Zander et al. 2020, *Nature
Plants* 6, 290-302), which is still in git history.
