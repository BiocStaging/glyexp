summary_fixture <- function() {
  GlycoproteomicSE(
    create_expr_mat(paste0("S", 1:3), paste0("V", 1:3)),
    rowData = S4Vectors::DataFrame(
      glycan_composition = glyrepr::as_glycan_composition(c(
        "H5N2",
        "H5N2",
        "H6N2"
      )),
      protein = c("P1", "P2", "P3"),
      protein_site = 1:3
    ),
    metadata = list(glycan_type = "N")
  )
}

summary_structures <- function() {
  glyrepr::as_glycan_structure(c(
    "Man(b1-4)GlcNAc(b1-",
    "GlcNAc(b1-4)GlcNAc(b1-"
  ))
}

test_that("summarize_experiment works for compositions", {
  exp <- summary_fixture()

  res <- summarize_experiment(exp)
  expect_equal(res$n[res$item == "total_composition"], 2)

  # Missing column
  expect_error(rowData(exp)$glycan_composition <- NULL, "must contain")
})

test_that("totals and sample means use the same identification keys", {
    x <- summary_fixture()
    rowData(x)$glycan_structure <- summary_structures()[c(1, 2, 1)]
    rowData(x)$peptide <- c("A", "A", "B")
    # Without peptide sites, peptide counts are valid but glycopeptides
    # cannot be distinguished. One sample has no detected features.
    assay(x)[, 3] <- NA_real_
    res <- summarize_experiment(x, count_struct = FALSE)
    items <- c("composition", "peptide", "glycoform", "protein", "glycosite")
    expect_identical(
        res$item,
        c(paste0("total_", items), paste0(items, "_per_sample"))
    )
    totals <- c(2, 2, 3, 3, 3)
    expect_equal(res$n, c(totals, totals * 2 / 3))
})

test_that("summarize_experiment works for structures", {
  exp <- summary_fixture()
  rowData(exp)$glycan_structure <- summary_structures()[c(1, 2, 1)]

  res <- summarize_experiment(exp)
  expect_equal(res$n[res$item == "total_structure"], 2) # Struct1, Struct2

  # Missing column
  rowData(exp)$glycan_structure <- NULL
  res <- summarize_experiment(exp)
  expect_false("total_structure" %in% res$item)
})

test_that("summarize_experiment works for peptides", {
  exp <- summary_fixture()
  rowData(exp)$peptide <- c("PEP1", "PEP2", "PEP1")

  res <- summarize_experiment(exp)
  expect_equal(res$n[res$item == "total_peptide"], 2) # PEP1, PEP2

  # Missing column
  rowData(exp)$peptide <- NULL
  res <- summarize_experiment(exp)
  expect_false("total_peptide" %in% res$item)
})

test_that("summarize_experiment works for glycopeptides with default parameters", {
  exp <- summary_fixture()
  rowData(exp)$peptide <- c("PEP1", "PEP2", "PEP3")
  rowData(exp)$peptide_site <- c("N123", "N456", "N789")

  # Default should count by composition since no glycan_structure column
  res <- summarize_experiment(exp)
  expect_equal(res$n[res$item == "total_glycopeptide"], 3)

  # Add duplicate glycopeptide
  rowData(exp)$peptide_site[3] <- "N456"
  rowData(exp)$peptide[3] <- "PEP2"
  rowData(exp)$glycan_composition[3] <- rowData(exp)$glycan_composition[1]
  res <- summarize_experiment(exp)
  expect_equal(res$n[res$item == "total_glycopeptide"], 2)
})

test_that("summarize_experiment works for glycopeptides with count_struct", {
  exp <- summary_fixture()
  rowData(exp)$peptide <- c("PEP1", "PEP2", "PEP3")
  rowData(exp)$peptide_site <- c("N123", "N456", "N789")
  rowData(exp)$glycan_structure <- summary_structures()[c(1, 2, 1)]

  # Count by structure (default when structure exists)
  res_auto <- summarize_experiment(exp)
  expect_equal(res_auto$n[res_auto$item == "total_glycopeptide"], 3)

  # Explicitly count by structure
  res_true <- summarize_experiment(exp, count_struct = TRUE)
  expect_equal(res_true$n[res_true$item == "total_glycopeptide"], 3)

  # Explicitly count by composition
  res_false <- summarize_experiment(exp, count_struct = FALSE)
  # Even if structure exists, we ignore it and use composition
  # Here compositions are H5N2, H5N2, N3N2.
  # Rows are unique: (H5N2, PEP1, N123), (H5N2, PEP2, N456), (N3N2, PEP3, N789) -> 3 unique
  expect_equal(res_false$n[res_false$item == "total_glycopeptide"], 3)

  # Modify so structure matters
  # Row 1: Struct1, H5N2, PEP1, N123
  # Row 2: Struct2, H5N2, PEP1, N123  <- Same composition/peptide/site different structure
  exp <- exp[1:2, ]
  rowData(exp)$glycan_structure <- summary_structures()
  rowData(exp)$peptide <- c("PEP1", "PEP1")
  rowData(exp)$peptide_site <- c("N123", "N123")

  res_struct <- summarize_experiment(exp, count_struct = TRUE)
  expect_equal(res_struct$n[res_struct$item == "total_glycopeptide"], 2) # Struct1 vs Struct2

  res_comp <- summarize_experiment(exp, count_struct = FALSE)
  expect_equal(res_comp$n[res_comp$item == "total_glycopeptide"], 1) # Same H5N2/PEP1/N123
})

test_that("summarize_experiment works for glycoforms", {
  exp <- summary_fixture()
  rowData(exp)$protein <- c("PRO1", "PRO2", "PRO3")
  rowData(exp)$protein_site <- c(123L, 456L, 789L)

  res <- summarize_experiment(exp)
  expect_equal(res$n[res$item == "total_glycoform"], 3)
})

test_that("summarize_experiment works for proteins", {
  exp <- summary_fixture()
  rowData(exp)$protein <- c("PRO1", "PRO2", "PRO1")

  res <- summarize_experiment(exp)
  expect_equal(res$n[res$item == "total_protein"], 2)
})

test_that("summarize_experiment works for glycosites", {
  exp <- summary_fixture()
  rowData(exp)$protein <- c("PRO1", "PRO2", "PRO1")
  rowData(exp)$protein_site <- c(123L, 456L, 123L)

  res <- summarize_experiment(exp)
  expect_equal(res$n[res$item == "total_glycosite"], 2)
})


test_that("summarize_experiment handles edge cases", {
  # Single row
  exp <- summary_fixture()
  exp <- exp[1, ]
  rowData(exp)$peptide <- "PEP1"
  rowData(exp)$protein <- "PRO1"

  res <- summarize_experiment(exp)
  expect_equal(res$n[res$item == "total_composition"], 1)
  expect_equal(res$n[res$item == "total_peptide"], 1)
  expect_equal(res$n[res$item == "total_protein"], 1)

  # Zero rows
  exp <- summary_fixture()
  exp <- exp[integer(0), ]

  res <- summarize_experiment(exp)
  expect_equal(res$n[res$item == "total_composition"], 0)

  # NA values
  exp <- summary_fixture()
  rowData(exp)$glycan_composition <- glyrepr::as_glycan_composition(c(
    "H5N2",
    NA,
    "H6N2"
  ))
  res <- summarize_experiment(exp)
  expect_equal(res$n[res$item == "total_composition"], 3)
})

test_that("summarize_experiment validates input", {
  expect_error(summarize_experiment("not_an_experiment"))

  exp <- summary_fixture()
  expect_error(summarize_experiment(exp, count_struct = 123))
})

test_that("summarize_experiment calculates per_sample stats correctly", {
  exp <- GlycoproteomicSE(
    matrix(c(10, NA, 20, 30, 40, NA), nrow = 3, ncol = 2),
    rowData = S4Vectors::DataFrame(
      glycan_composition = glyrepr::as_glycan_composition(c(
        "H5N2",
        "H6N2",
        "H5N2"
      )),
      protein = c("P1", "P1", "P2"),
      protein_site = c(1L, 1L, 2L)
    ),
    metadata = list(glycan_type = "N")
  )

  res <- summarize_experiment(exp)

  # Check item names exist
  expect_true("composition_per_sample" %in% res$item)
  expect_true("protein_per_sample" %in% res$item)

  # Calculate expected values:
  # V1: A, P1, 1
  # V2: B, P1, 1
  # V3: A, P2, 2

  # Sample S1: V1 (10), V3 (20) detected (V2 is NA)
  #   - Compositions: A (V1), A (V3) -> 1 unique (A)
  #   - Proteins: P1 (V1), P2 (V3) -> 2 unique (P1, P2)

  # Sample S2: V1 (30), V2 (40) detected (V3 is NA)
  #   - Compositions: A (V1), B (V2) -> 2 unique (A, B)
  #   - Proteins: P1 (V1), P1 (V2) -> 1 unique (P1)

  # Average Composition: (1 + 2) / 2 = 1.5
  expect_equal(res$n[res$item == "composition_per_sample"], 1.5)

  # Average Protein: (2 + 1) / 2 = 1.5
  expect_equal(res$n[res$item == "protein_per_sample"], 1.5)
})

test_that("summarize_experiment works for GlycomicSE", {
  abundance <- matrix(
    c(10, NA, 20, 30, 40, NA),
    nrow = 3,
    ncol = 2,
    dimnames = list(c("G1", "G2", "G3"), c("S1", "S2"))
  )
  row_data <- S4Vectors::DataFrame(
    glycan_composition = glyrepr::as_glycan_composition(c(
      "H5N2",
      "H6N3",
      "H5N2"
    )),
    row.names = rownames(abundance)
  )
  se <- GlycomicSE(
    abundance,
    rowData = row_data,
    metadata = list(glycan_type = "N")
  )

  res <- summarize_experiment(se)

  expect_equal(res$n[res$item == "total_composition"], 2)
  expect_equal(res$n[res$item == "composition_per_sample"], 1.5)
  expect_false("total_protein" %in% res$item)
})

test_that("summarize_experiment uses positions for SE inputs without assay dimnames", {
  abundance <- matrix(c(10, NA, 20, 30, 40, NA), nrow = 3, ncol = 2)
  row_data <- S4Vectors::DataFrame(
    glycan_composition = glyrepr::as_glycan_composition(c(
      "H5N2",
      "H6N3",
      "H5N2"
    ))
  )
  se <- GlycomicSE(
    abundance,
    rowData = row_data,
    metadata = list(glycan_type = "N")
  )

  res <- summarize_experiment(se)

  expect_equal(res$n[res$item == "total_composition"], 2)
  expect_equal(res$n[res$item == "composition_per_sample"], 1.5)
})

test_that("summarize_experiment works for GlycoproteomicSE", {
  abundance <- matrix(
    c(10, NA, 20, 30, 40, NA),
    nrow = 3,
    ncol = 2,
    dimnames = list(c("GP1", "GP2", "GP3"), c("S1", "S2"))
  )
  row_data <- S4Vectors::DataFrame(
    protein = c("P1", "P1", "P2"),
    protein_site = c(1L, 1L, 2L),
    peptide = c("PEP1", "PEP1", "PEP2"),
    peptide_site = c("N1", "N1", "N2"),
    glycan_composition = glyrepr::as_glycan_composition(c(
      "H5N2",
      "H5N2",
      "H6N3"
    )),
    row.names = rownames(abundance)
  )
  se <- GlycoproteomicSE(
    abundance,
    rowData = row_data,
    metadata = list(glycan_type = "N")
  )

  res <- summarize_experiment(se)

  expect_equal(res$n[res$item == "total_composition"], 2)
  expect_equal(res$n[res$item == "total_glycopeptide"], 2)
  expect_equal(res$n[res$item == "total_glycoform"], 2)
  expect_equal(res$n[res$item == "total_protein"], 2)
  expect_equal(res$n[res$item == "total_glycosite"], 2)
  expect_equal(res$n[res$item == "composition_per_sample"], 1.5)
  expect_equal(res$n[res$item == "protein_per_sample"], 1.5)
})
