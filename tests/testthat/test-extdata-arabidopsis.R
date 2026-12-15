test_that("bundled Arabidopsis example data has both protein and phospho regulator variants", {
  example_dir <- system.file("extdata", "arabidopsis", package = "SCION")
  skip_if(!nzchar(example_dir), "package not installed")

  expected_files <- c(
    "target_mat_RNA.csv", "target_list_RNA.csv",
    "reg_mat_protein.csv", "reg_list_protein.csv",
    "reg_mat_phospho.csv", "reg_list_phospho.csv",
    "cluster_mat_protein.csv", "cluster_mat_phospho.csv"
  )
  expect_true(all(file.exists(file.path(example_dir, expected_files))))
})

test_that("bundled Arabidopsis example files are mutually consistent", {
  example_dir <- system.file("extdata", "arabidopsis", package = "SCION")
  skip_if(!nzchar(example_dir), "package not installed")

  read_mat <- function(f) read.csv(file.path(example_dir, f), row.names = 1, check.names = FALSE)
  read_list <- function(f) read.csv(file.path(example_dir, f))[[1]]

  target_mat <- read_mat("target_mat_RNA.csv")
  targets <- read_list("target_list_RNA.csv")
  expect_setequal(targets, rownames(target_mat))

  for (type in c("protein", "phospho")) {
    reg_mat <- read_mat(sprintf("reg_mat_%s.csv", type))
    regs <- read_list(sprintf("reg_list_%s.csv", type))
    cl <- read_mat(sprintf("cluster_mat_%s.csv", type))

    # regulators and targets are measured on the same samples, in the same order
    expect_identical(colnames(reg_mat), colnames(target_mat), info = type)
    expect_setequal(regs, rownames(reg_mat))
    # every regulator and target has a row in the clustering matrix
    expect_true(all(c(regs, targets) %in% rownames(cl)), info = type)
    expect_false(anyNA(reg_mat), info = type)
  }
  expect_false(anyNA(target_mat))
})
