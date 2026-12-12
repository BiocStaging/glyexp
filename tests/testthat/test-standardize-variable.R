test_that("standardize_variable works for glycomics", {
  # Create a glycomics experiment with the same glycan composition for both proteins
  expr_mat <- matrix(1:6, nrow = 2)
  rownames(expr_mat) <- c("V1", "V2")
  colnames(expr_mat) <- c("S1", "S2", "S3")
  row_data <- S4Vectors::DataFrame(
    glycan_composition = rep(
      glyrepr::glycan_composition(c(Hex = 5, HexNAc = 2)),
      2
    )
  )
  exp <- GlycomicSE(
    expr_mat,
    rowData = row_data,
    metadata = list(glycan_type = "N")
  )

  # Use custom format with protein column to ensure unique IDs
  rowData(exp)$protein <- c("ProtA", "ProtB")
  res <- standardize_variable(exp, format = "{protein}-{glycan_composition}")

  expect_equal(
    rownames(res),
    c("ProtA-Hex(5)HexNAc(2)", "ProtB-Hex(5)HexNAc(2)")
  )
  expect_equal(
    rownames(rowData(res)),
    c("ProtA-Hex(5)HexNAc(2)", "ProtB-Hex(5)HexNAc(2)")
  )
})

test_that("standardize_variable makes IDs unique with suffix", {
  # Same composition for both -> should get suffix
  expr_mat <- matrix(1:6, nrow = 2)
  rownames(expr_mat) <- c("V1", "V2")
  colnames(expr_mat) <- c("S1", "S2", "S3")
  row_data <- S4Vectors::DataFrame(
    glycan_composition = rep(
      glyrepr::glycan_composition(c(Hex = 5, HexNAc = 2)),
      2
    )
  )
  exp <- GlycomicSE(
    expr_mat,
    rowData = row_data,
    metadata = list(glycan_type = "N")
  )

  res <- standardize_variable(exp)

  expect_equal(
    sort(rownames(res)),
    c("Hex(5)HexNAc(2)-1", "Hex(5)HexNAc(2)-2")
  )
})

test_that("standardize_variable works for glycoproteomics", {
  expr_mat <- matrix(1:6, nrow = 2)
  rownames(expr_mat) <- c("GP1", "GP2")
  colnames(expr_mat) <- c("S1", "S2", "S3")
  row_data <- S4Vectors::DataFrame(
    protein = c("P12345", "P12345"),
    protein_site = c(32L, 45L),
    glycan_composition = rep(
      glyrepr::glycan_composition(c(Hex = 5, HexNAc = 2)),
      2
    )
  )
  exp <- GlycoproteomicSE(
    expr_mat,
    rowData = row_data,
    metadata = list(glycan_type = "N")
  )

  res <- standardize_variable(exp)

  expect_equal(
    rownames(res),
    c("P12345-32-Hex(5)HexNAc(2)", "P12345-45-Hex(5)HexNAc(2)")
  )
})

test_that("standardize_variable works with custom format", {
  expr_mat <- matrix(1:4, nrow = 2)
  rownames(expr_mat) <- c("V1", "V2")
  colnames(expr_mat) <- c("S1", "S2")
  row_data <- S4Vectors::DataFrame(
    protein = c("P12345", "P67890"),
    gene = c("GENE_A", "GENE_B"),
    glycan_composition = rep(
      glyrepr::glycan_composition(c(Hex = 5, HexNAc = 2)),
      2
    )
  )
  exp <- GlycomicSE(
    expr_mat,
    rowData = row_data,
    metadata = list(glycan_type = "N")
  )

  res <- standardize_variable(exp, format = "{gene}-{glycan_composition}")

  expect_equal(
    rownames(res),
    c("GENE_A-Hex(5)HexNAc(2)", "GENE_B-Hex(5)HexNAc(2)")
  )
})

test_that("standardize_variable works with custom unique_suffix", {
  expr_mat <- matrix(1:4, nrow = 2)
  rownames(expr_mat) <- c("V1", "V2")
  colnames(expr_mat) <- c("S1", "S2")
  row_data <- S4Vectors::DataFrame(
    glycan_composition = rep(
      glyrepr::glycan_composition(c(Hex = 5, HexNAc = 2)),
      2
    )
  )
  exp <- GlycomicSE(
    expr_mat,
    rowData = row_data,
    metadata = list(glycan_type = "N")
  )

  res <- standardize_variable(exp, unique_suffix = "_v{N}")

  expect_equal(
    sort(rownames(res)),
    c("Hex(5)HexNAc(2)_v1", "Hex(5)HexNAc(2)_v2")
  )
})

test_that("standardize_variable supports GlycomicSE without exp_type metadata", {
  abundance <- matrix(
    1:4,
    nrow = 2,
    dimnames = list(c("V1", "V2"), c("S1", "S2"))
  )
  row_data <- S4Vectors::DataFrame(
    glycan_composition = rep(
      glyrepr::glycan_composition(c(Hex = 5, HexNAc = 2)),
      2
    ),
    annotation = c("first", "second"),
    row.names = c("V1", "V2")
  )
  col_data <- S4Vectors::DataFrame(
    group = c("control", "case"),
    row.names = c("S1", "S2")
  )
  exp <- GlycomicSE(
    abundance,
    rowData = row_data,
    colData = col_data,
    metadata = list(glycan_type = "N", source = "native-se")
  )
  names(SummarizedExperiment::assays(exp)) <- "intensity"

  result <- standardize_variable(exp)

  expected_variables <- c("Hex(5)HexNAc(2)-1", "Hex(5)HexNAc(2)-2")
  expected_abundance <- abundance
  rownames(expected_abundance) <- expected_variables
  expected_row_data <- row_data
  rownames(expected_row_data) <- expected_variables

  expect_s4_class(result, "GlycomicSE")
  expect_equal(rownames(result), expected_variables)
  expect_equal(names(SummarizedExperiment::assays(result)), "intensity")
  expect_equal(SummarizedExperiment::assay(result), expected_abundance)
  expect_equal(SummarizedExperiment::rowData(result), expected_row_data)
  expect_equal(SummarizedExperiment::colData(result), col_data)
  expect_equal(S4Vectors::metadata(result), S4Vectors::metadata(exp))
})

test_that("standardize_variable supports GlycoproteomicSE without exp_type metadata", {
  abundance <- matrix(
    1:4,
    nrow = 2,
    dimnames = list(c("GP1", "GP2"), c("S1", "S2"))
  )
  row_data <- S4Vectors::DataFrame(
    protein = c("P12345", "P12345"),
    protein_site = c(32L, NA_integer_),
    glycan_composition = rep(
      glyrepr::glycan_composition(c(Hex = 5, HexNAc = 2)),
      2
    ),
    annotation = c("first", "second"),
    row.names = c("GP1", "GP2")
  )
  col_data <- S4Vectors::DataFrame(
    group = c("control", "case"),
    row.names = c("S1", "S2")
  )
  exp <- GlycoproteomicSE(
    abundance,
    rowData = row_data,
    colData = col_data,
    metadata = list(glycan_type = "N", source = "native-se")
  )
  names(SummarizedExperiment::assays(exp)) <- "intensity"

  result <- standardize_variable(exp)

  expected_variables <- c(
    "P12345-32-Hex(5)HexNAc(2)",
    "P12345-X-Hex(5)HexNAc(2)"
  )
  expected_abundance <- abundance
  rownames(expected_abundance) <- expected_variables
  expected_row_data <- row_data
  rownames(expected_row_data) <- expected_variables

  expect_s4_class(result, "GlycoproteomicSE")
  expect_equal(rownames(result), expected_variables)
  expect_equal(names(SummarizedExperiment::assays(result)), "intensity")
  expect_equal(SummarizedExperiment::assay(result), expected_abundance)
  expect_equal(SummarizedExperiment::rowData(result), expected_row_data)
  expect_equal(SummarizedExperiment::colData(result), col_data)
  expect_equal(S4Vectors::metadata(result), S4Vectors::metadata(exp))
})

test_that("standardize_variable uses SE row names over rowData variable columns", {
  abundance <- matrix(
    1:4,
    nrow = 2,
    dimnames = list(c("V1", "V2"), c("S1", "S2"))
  )
  row_data <- S4Vectors::DataFrame(
    variable = c("stale-1", "stale-2"),
    glycan_composition = rep(
      glyrepr::glycan_composition(c(Hex = 5, HexNAc = 2)),
      2
    ),
    row.names = c("V1", "V2")
  )
  exp <- GlycomicSE(
    abundance,
    rowData = row_data,
    metadata = list(glycan_type = "N")
  )

  result <- standardize_variable(exp, "{.variable}-{glycan_composition}")

  expected_variables <- c(
    "V1-Hex(5)HexNAc(2)",
    "V2-Hex(5)HexNAc(2)"
  )
  expected_row_data <- row_data
  rownames(expected_row_data) <- expected_variables

  expect_equal(rownames(result), expected_variables)
  expect_equal(SummarizedExperiment::rowData(result), expected_row_data)
})

test_that("standardize_variable rejects arbitrary SummarizedExperiment objects", {
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(abundance = matrix(1:4, nrow = 2))
  )

  expect_error(standardize_variable(se), "GlycomicSE")
})

# Tests for .get_default_format
test_that(".get_default_format returns correct format for glycomics", {
  var_info <- tibble::tibble(
    glycan_composition = glyrepr::glycan_composition(c(Hex = 5))
  )
  format <- .get_default_format("glycomics", var_info)
  expect_equal(format, "{glycan_composition}")
})

test_that(".get_default_format returns correct format for glycoproteomics with protein_site", {
  var_info <- tibble::tibble(
    protein = c("P12345"),
    protein_site = c(32L),
    glycan_composition = glyrepr::glycan_composition(c(Hex = 5))
  )
  format <- .get_default_format("glycoproteomics", var_info)
  expect_equal(format, "{protein}-{protein_site}-{glycan_composition}")
})

test_that("standardize_variable uses protein_site directly for glycoproteomics", {
  expr_mat <- matrix(1:6, nrow = 2)
  rownames(expr_mat) <- c("GP1", "GP2")
  colnames(expr_mat) <- c("S1", "S2", "S3")
  row_data <- S4Vectors::DataFrame(
    protein = c("P12345", "P12345"),
    protein_site = c(32L, 45L),
    glycan_composition = rep(
      glyrepr::glycan_composition(c(Hex = 5, HexNAc = 2)),
      2
    )
  )
  exp <- GlycoproteomicSE(
    expr_mat,
    rowData = row_data,
    metadata = list(glycan_type = "N")
  )

  # Should use protein_site directly
  res <- standardize_variable(exp)

  expect_equal(
    rownames(res),
    c("P12345-32-Hex(5)HexNAc(2)", "P12345-45-Hex(5)HexNAc(2)")
  )
})

test_that(".ensure_unique handles large duplicate groups with occupied suffixes", {
  n <- 10000L
  vars <- c(rep("a", n), "a-1", "a-10001")
  result <- .ensure_unique(vars, "-{N}")

  expect_identical(result, c(paste0("a-", c(2:n, n + 2L)), "a-1", "a-10001"))
  expect_identical(anyDuplicated(result), 0L)
  expect_identical(
    .ensure_unique(c("id:a", "id:a", "id:a-1"), "-{N}"),
    c("id:a-2", "id:a-3", "id:a-1")
  )
})
