create_test_gp_se <- function() {
  expr_mat <- matrix(
    c(1, 4, 7, 10, 2, 5, 8, 11, 3, 6, 9, 12),
    nrow = 4,
    ncol = 3,
    dimnames = list(
      c("GP1", "GP2", "GP3", "GP4"),
      c("S1", "S2", "S3")
    )
  )

  col_data <- S4Vectors::DataFrame(
    group = factor(c("A", "A", "B")),
    row.names = c("S1", "S2", "S3")
  )

  row_data <- S4Vectors::DataFrame(
    protein = c("P1", "P1", "P2", "P2"),
    protein_site = c(1L, 2L, 1L, 2L),
    glycan_composition = glyrepr::as_glycan_composition(c(
      "H5N4",
      "H5N4",
      "H6N5",
      "H6N5"
    )),
    row.names = c("GP1", "GP2", "GP3", "GP4")
  )

  GlycoproteomicSE(
    abundance = expr_mat,
    colData = col_data,
    rowData = row_data,
    metadata = list(glycan_type = "N", source = "direct-se")
  )
}

test_that("as_pseudo_glycome aggregates by glycan_composition", {
  gp_exp <- create_test_gp_se()

  result <- as_pseudo_glycome(gp_exp)

  # Should be a valid experiment
  expect_true(methods::validObject(result))

  # Should be glycomics type
  expect_s4_class(result, "GlycomicSE")

  # Should preserve glycan_type
  expect_equal(get_glycan_type(result), "N")

  # Should have 2 variables (H5N4 and H6N5)
  expect_equal(nrow(assay(result)), 2)

  # Check aggregated values: GP1+GP2 = 1+4, 2+5, 3+6 = 5, 7, 9
  #                         GP3+GP4 = 7+10, 8+11, 9+12 = 17, 19, 21
  expect_equal(as.vector(assay(result)[1, ]), c(5, 7, 9))
  expect_equal(as.vector(assay(result)[2, ]), c(17, 19, 21))

  # Should have glycan_composition column
  expect_true("glycan_composition" %in% colnames(rowData(result)))

  # Should not have protein columns
  expect_false("protein" %in% colnames(rowData(result)))
  expect_false("protein_site" %in% colnames(rowData(result)))
})

test_that("as_pseudo_glycome accepts GlycoproteomicSE and returns GlycomicSE", {
  gp_se <- create_test_gp_se()
  expect_null(S4Vectors::metadata(gp_se)$exp_type)

  result <- as_pseudo_glycome(gp_se)

  expect_s4_class(result, "GlycomicSE")
  expect_s4_class(result, "SummarizedExperiment")

  expected_abundance <- matrix(
    c(5, 17, 7, 19, 9, 21),
    nrow = 2,
    dimnames = list(c("1", "2"), c("S1", "S2", "S3"))
  )
  expect_equal(SummarizedExperiment::assay(result), expected_abundance)

  row_data <- SummarizedExperiment::rowData(result)
  expect_equal(rownames(row_data), c("1", "2"))
  expect_true("glycan_composition" %in% colnames(row_data))
  expect_false("protein" %in% colnames(row_data))
  expect_false("protein_site" %in% colnames(row_data))

  col_data <- SummarizedExperiment::colData(result)
  expect_equal(col_data$group, factor(c("A", "A", "B")))

  meta_data <- S4Vectors::metadata(result)
  expect_equal(meta_data$glycan_type, "N")
  expect_equal(meta_data$exp_type, "glycomics")
  expect_equal(meta_data$source, "direct-se")
})

test_that("as_pseudo_glycome handles GlycoproteomicSE without assay dimnames", {
  abundance <- matrix(c(1, 4, 2, 5), nrow = 2, ncol = 2)
  row_data <- S4Vectors::DataFrame(
    protein = c("P1", "P2"),
    protein_site = c(1L, 2L),
    glycan_composition = glyrepr::as_glycan_composition(c("H5N4", "H5N4"))
  )
  gp_se <- GlycoproteomicSE(
    abundance = abundance,
    rowData = row_data,
    metadata = list(glycan_type = "N")
  )

  result <- as_pseudo_glycome(gp_se)

  expect_s4_class(result, "GlycomicSE")
  expect_equal(
    SummarizedExperiment::assay(result),
    matrix(c(5, 7), nrow = 1, ncol = 2, dimnames = list("1", c("S1", "S2")))
  )
})


test_that("as_pseudo_glycome preserves correct matrix dimensions with complex row names", {
  # This test ensures that aggregation works correctly when row names are complex
  # (like real data with protein-site-composition format), preventing the bug
  # where as.data.frame(t()) would use row names as column names, causing
  # dimension mismatch in purrr::map_dfr().
  row_names <- c(
    "ProteinA-N123-Hex(5)HexNAc(4)NeuAc(2)",
    "ProteinB-N456-Hex(5)HexNAc(4)NeuAc(2)",
    "ProteinC-N789-Hex(6)HexNAc(5)dHex(1)",
    "ProteinD-N321-Hex(6)HexNAc(5)dHex(1)"
  )

  expr_mat <- matrix(
    c(1, 4, 7, 10, 2, 5, 8, 11, 3, 6, 9, 12),
    nrow = 4,
    ncol = 3,
    dimnames = list(
      row_names,
      c("S1", "S2", "S3")
    )
  )

  row_data <- S4Vectors::DataFrame(
    protein = c("P1", "P2", "P3", "P4"),
    protein_site = c(123L, 456L, 789L, 321L),
    glycan_composition = glyrepr::as_glycan_composition(c(
      "H5N4S1",
      "H5N4S1",
      "H6N5F1",
      "H6N5F1"
    ))
  )

  gp_exp <- GlycoproteomicSE(
    expr_mat,
    rowData = row_data,
    metadata = list(glycan_type = "N")
  )

  result <- as_pseudo_glycome(gp_exp)

  # Most importantly: dimensions must be correct
  expect_equal(dim(assay(result)), c(2, 3))

  # Column names should be sample names, not glycopeptide IDs
  expect_equal(colnames(assay(result)), c("S1", "S2", "S3"))

  # Values should be correctly aggregated
  expect_equal(as.vector(assay(result)[1, ]), c(5, 7, 9))
  expect_equal(as.vector(assay(result)[2, ]), c(17, 19, 21))
})


# Create a glycoproteomics experiment with glycan_structure
create_test_gp_se_with_structure <- function() {
  expr_mat <- matrix(
    c(1, 4, 7, 10, 2, 5, 8, 11, 3, 6, 9, 12),
    nrow = 4,
    ncol = 3,
    dimnames = list(
      c("GP1", "GP2", "GP3", "GP4"),
      c("S1", "S2", "S3")
    )
  )

  col_data <- S4Vectors::DataFrame(
    group = factor(c("A", "A", "B"))
  )

  # Two composition groups (H5N2, H6N3), each with two structures
  strucs <- glyrepr::as_glycan_structure(c(
    "Man(a1-3)[Man(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc(b1-",
    "Man(a1-3)[Man(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc(b1-",
    "GlcNAc(b1-2)Man(a1-3)[Man(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc(b1-",
    "GlcNAc(b1-2)Man(a1-3)[Man(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc(b1-"
  ))

  row_data <- S4Vectors::DataFrame(
    protein = c("P1", "P1", "P2", "P2"),
    protein_site = c(1L, 2L, 1L, 2L),
    glycan_composition = glyrepr::as_glycan_composition(c(
      "H5N2",
      "H5N2",
      "H6N3",
      "H6N3"
    )),
    glycan_structure = strucs
  )

  GlycoproteomicSE(
    expr_mat,
    rowData = row_data,
    colData = col_data,
    metadata = list(glycan_type = "N")
  )
}

test_that("as_pseudo_glycome aggregates by glycan_structure when available", {
  gp_exp <- create_test_gp_se_with_structure()

  result <- as_pseudo_glycome(gp_exp)

  # Should have 2 variables (two unique structures)
  expect_equal(nrow(assay(result)), 2)

  # Should have both columns
  expect_true("glycan_structure" %in% colnames(rowData(result)))
  expect_true("glycan_composition" %in% colnames(rowData(result)))

  # Check aggregated values match composition-based expectation
  expect_equal(as.vector(assay(result)[1, ]), c(5, 7, 9))
  expect_equal(as.vector(assay(result)[2, ]), c(17, 19, 21))
})

test_that("as_pseudo_glycome validates input type", {
  expect_error(
    as_pseudo_glycome("not an experiment"),
    "GlycoproteomicSE"
  )

  expect_error(
    as_pseudo_glycome(list(not = "an experiment")),
    "GlycoproteomicSE"
  )
})

test_that("as_pseudo_glycome requires glycoproteomics experiment", {
  glycome_exp <- real_experiment2
  expect_error(
    as_pseudo_glycome(glycome_exp),
    "GlycoproteomicSE"
  )
})

test_that("as_pseudo_glycome handles empty experiment", {
  empty_exp <- create_test_gp_se()[0, ]
  result <- as_pseudo_glycome(empty_exp)

  expect_true(methods::validObject(result))
  expect_equal(nrow(assay(result)), 0)
  expect_s4_class(result, "GlycomicSE")
})

test_that("as_pseudo_glycome handles NA values correctly", {
  expr_mat <- matrix(
    c(1, NA, 3, 4, 2, 5, NA, 7, 3, 6, 9, 10),
    nrow = 4,
    ncol = 3,
    dimnames = list(
      c("GP1", "GP2", "GP3", "GP4"),
      c("S1", "S2", "S3")
    )
  )

  row_data <- S4Vectors::DataFrame(
    protein = c("P1", "P1", "P2", "P2"),
    protein_site = c(1L, 2L, 1L, 2L),
    glycan_composition = glyrepr::as_glycan_composition(c(
      "H5N4",
      "H5N4",
      "H6N5",
      "H6N5"
    ))
  )

  gp_exp <- GlycoproteomicSE(
    expr_mat,
    rowData = row_data,
    metadata = list(glycan_type = "N")
  )

  result <- as_pseudo_glycome(gp_exp)

  # GP1 + GP2: (1+NA, 2+5, 3+6) = (1, 7, 9) - NA ignored in sum
  # GP3 + GP4: (3+4, NA+7, 9+10) = (7, 7, 19) - NA ignored in sum
  expect_equal(as.vector(assay(result)[1, ]), c(1, 7, 9))
  expect_equal(as.vector(assay(result)[2, ]), c(7, 7, 19))
})

test_that("as_pseudo_glycome returns NA when all values in group are NA", {
  # Create data where one group has all NA for a sample
  expr_mat <- matrix(
    c(NA, NA, 3, 4, 5, 6, NA, NA, 7, 8, 9, 10),
    nrow = 4,
    ncol = 3,
    dimnames = list(
      c("GP1", "GP2", "GP3", "GP4"),
      c("S1", "S2", "S3")
    )
  )

  row_data <- S4Vectors::DataFrame(
    protein = c("P1", "P1", "P2", "P2"),
    protein_site = c(1L, 2L, 1L, 2L),
    glycan_composition = glyrepr::as_glycan_composition(c(
      "H5N4",
      "H5N4",
      "H6N5",
      "H6N5"
    ))
  )

  gp_exp <- GlycoproteomicSE(
    expr_mat,
    rowData = row_data,
    metadata = list(glycan_type = "N")
  )

  result <- as_pseudo_glycome(gp_exp)

  # GP1 + GP2: S1 has all NA, so result should be NA (not 0)
  #           S2 = 5+6 = 11, S3 = 7+8 = 15
  # GP3 + GP4: S1 = 3+4 = 7, S2 has all NA, S3 = 9+10 = 19
  expect_true(is.na(assay(result)[1, "S1"]))
  expect_equal(as.vector(assay(result)[1, c("S2", "S3")]), c(11, 15))
  expect_equal(assay(result)[2, "S1"], 7)
  expect_true(is.na(assay(result)[2, "S2"]))
  expect_equal(assay(result)[2, "S3"], 19)

  # Same behavior for mean aggregation
  result_mean <- as_pseudo_glycome(gp_exp, aggr_method = "mean")
  expect_true(is.na(assay(result_mean)[1, "S1"]))
  expect_equal(as.vector(assay(result_mean)[1, c("S2", "S3")]), c(5.5, 7.5))
  expect_equal(assay(result_mean)[2, "S1"], 3.5)
  expect_true(is.na(assay(result_mean)[2, "S2"]))
  expect_equal(assay(result_mean)[2, "S3"], 9.5)

  # Same behavior for median aggregation
  result_median <- as_pseudo_glycome(gp_exp, aggr_method = "median")
  expect_true(is.na(assay(result_median)[1, "S1"]))
  expect_equal(as.vector(assay(result_median)[1, c("S2", "S3")]), c(5.5, 7.5))
  expect_equal(assay(result_median)[2, "S1"], 3.5)
  expect_true(is.na(assay(result_median)[2, "S2"]))
  expect_equal(assay(result_median)[2, "S3"], 9.5)
})

test_that("as_pseudo_glycome supports mean aggregation method", {
  gp_exp <- create_test_gp_se()

  result <- as_pseudo_glycome(gp_exp, aggr_method = "mean")

  # Should be glycomics type
  expect_s4_class(result, "GlycomicSE")

  # Should have 2 variables (H5N4 and H6N5)
  expect_equal(nrow(assay(result)), 2)

  # Check mean values: GP1+GP2 = (1+4)/2, (2+5)/2, (3+6)/2 = (2.5, 3.5, 4.5)
  #                     GP3+GP4 = (7+10)/2, (8+11)/2, (9+12)/2 = (8.5, 9.5, 10.5)
  expect_equal(as.vector(assay(result)[1, ]), c(2.5, 3.5, 4.5))
  expect_equal(as.vector(assay(result)[2, ]), c(8.5, 9.5, 10.5))
})

test_that("as_pseudo_glycome supports median aggregation method", {
  expr_mat <- matrix(
    c(1, 2, 10, 11, 3, 4, 12, 13, 5, 6, 14, 15),
    nrow = 4,
    ncol = 3,
    dimnames = list(
      c("GP1", "GP2", "GP3", "GP4"),
      c("S1", "S2", "S3")
    )
  )

  row_data <- S4Vectors::DataFrame(
    protein = c("P1", "P1", "P2", "P2"),
    protein_site = c(1L, 2L, 1L, 2L),
    glycan_composition = glyrepr::as_glycan_composition(c(
      "H5N4",
      "H5N4",
      "H6N5",
      "H6N5"
    ))
  )

  gp_exp <- GlycoproteomicSE(
    expr_mat,
    rowData = row_data,
    metadata = list(glycan_type = "N")
  )

  result <- as_pseudo_glycome(gp_exp, aggr_method = "median")

  # Check median values: GP1+GP2 = median(1,2), median(3,4), median(5,6) = (1.5, 3.5, 5.5)
  #                       GP3+GP4 = median(10,11), median(12,13), median(14,15) = (10.5, 12.5, 14.5)
  expect_equal(as.vector(assay(result)[1, ]), c(1.5, 3.5, 5.5))
  expect_equal(as.vector(assay(result)[2, ]), c(10.5, 12.5, 14.5))
})

test_that("as_pseudo_glycome validates aggr_method argument", {
  gp_exp <- create_test_gp_se()

  expect_error(
    as_pseudo_glycome(gp_exp, aggr_method = "invalid"),
    "must be one of"
  )

  expect_error(
    as_pseudo_glycome(gp_exp, aggr_method = "max"),
    "must be one of"
  )
})

test_that("as_pseudo_glycome filters a GlycoproteomicSE by glycosite", {
  gp_se <- create_test_gp_se()
  row_data <- SummarizedExperiment::rowData(gp_se)
  row_data$protein[2] <- "P1"
  row_data$protein_site[2] <- 1L
  gp_se <- GlycoproteomicSE(
    abundance = SummarizedExperiment::assay(gp_se),
    colData = SummarizedExperiment::colData(gp_se),
    rowData = row_data,
    metadata = S4Vectors::metadata(gp_se)
  )

  result <- as_pseudo_glycome(
    gp_se,
    glycosite = list(protein = "P1", protein_site = 1L)
  )

  expect_s4_class(result, "GlycomicSE")
  expect_equal(
    SummarizedExperiment::assay(result),
    matrix(
      c(5, 7, 9),
      nrow = 1,
      dimnames = list("1", c("S1", "S2", "S3"))
    )
  )
  expect_equal(nrow(SummarizedExperiment::rowData(result)), 1)
  expect_equal(S4Vectors::metadata(result)$exp_type, "glycomics")
  expect_equal(S4Vectors::metadata(result)$source, "direct-se")
})

test_that("as_pseudo_glycomes returns one GlycomicSE per glycosite", {
  results <- as_pseudo_glycomes(create_test_gp_se())

  expect_named(results, c("P1-1", "P1-2", "P2-1", "P2-2"))
  expect_length(results, 4)
  purrr::walk(results, expect_s4_class, class = "GlycomicSE")
  expect_equal(
    as.vector(SummarizedExperiment::assay(results[["P1-1"]])),
    c(1, 2, 3)
  )
  expect_equal(
    as.vector(SummarizedExperiment::assay(results[["P2-1"]])),
    c(7, 8, 9)
  )
})

test_that("site-specific pseudo-glycome helpers validate their inputs", {
  gp_se <- create_test_gp_se()

  expect_snapshot(
    error = TRUE,
    as_pseudo_glycome(
      gp_se,
      glycosite = c(protein = "P1", protein_site = "1")
    )
  )
  expect_snapshot(
    error = TRUE,
    as_pseudo_glycome(
      gp_se,
      glycosite = list(protein = "P1", protein_site = 99L)
    )
  )
  expect_snapshot(
    error = TRUE,
    as_pseudo_glycome(
      real_experiment2,
      glycosite = list(protein = "P1", protein_site = 1L)
    )
  )

  row_data <- SummarizedExperiment::rowData(gp_se)
  row_data$protein_site[1] <- NA_integer_
  incomplete_gp_se <- GlycoproteomicSE(
    abundance = SummarizedExperiment::assay(gp_se),
    colData = SummarizedExperiment::colData(gp_se),
    rowData = row_data,
    metadata = S4Vectors::metadata(gp_se)
  )
  expect_snapshot(error = TRUE, as_pseudo_glycomes(incomplete_gp_se))
  expect_snapshot(error = TRUE, as_pseudo_glycomes(real_experiment2))
})

# Exercise constructors, conversion paths, and custom metadata with the same
# linear reference. An even-sized median must not become a geometric mean.
test_that("pseudo-glycomes aggregate known logarithms on the linear scale", {
  for (scale in c("raw", "log", "log2", "log10")) {
    transform <- switch(
      scale,
      raw = identity,
      log = log,
      log2 = log2,
      log10 = log10
    )
    se <- set_scale(create_test_gp_se(), scale)
    assay(se) <- transform(assay(se))
    metadata(se)$source <- list(label = "preserve", number = 3)
    inputs <- list(
      se,
      as_glycoproteomic_se(se),
      as_glycoproteomic_se(as(se, "SummarizedExperiment"))
    )
    for (method in c("sum", "mean", "median")) {
      reference <- as_pseudo_glycome(create_test_gp_se(), method)
      expected <- transform(SummarizedExperiment::assay(reference))
      for (input in inputs) {
        result <- as_pseudo_glycome(input, method)
        actual <- assay(result)
        meta <- metadata(result)
        expect_true(methods::validObject(result))
        expect_equal(unname(actual), unname(expected))
        expected_meta <- metadata(se)
        expected_meta$exp_type <- "glycomics"
        expect_equal(meta, expected_meta)
      }
    }
  }
})

test_that("scale handling also applies to site-specific and split pseudo-glycomes", {
  se <- create_test_gp_se()
  SummarizedExperiment::rowData(se)$protein_site <- c(1L, 1L, 2L, 2L)
  for (scale in c("log", "log2", "log10")) {
    transform <- get(scale, envir = baseenv())
    logged <- set_scale(se, scale)
    SummarizedExperiment::assay(
      logged
    ) <- transform(SummarizedExperiment::assay(se))
    for (method in c("sum", "mean", "median")) {
      results <- as_pseudo_glycomes(logged, method)
      references <- as_pseudo_glycomes(se, method)
      expect_named(results, names(references))
      for (name in names(results)) {
        expect_equal(
          SummarizedExperiment::assay(results[[name]]),
          transform(SummarizedExperiment::assay(references[[name]]))
        )
        expect_identical(get_scale(results[[name]]), scale)
      }
      single <- as_pseudo_glycome(
        logged,
        method,
        glycosite = list(protein = "P1", protein_site = 1L)
      )
      expect_equal(single, results[["P1-1"]])
    }
  }
})

test_that("absent scale remains compatible but invalid and logx scales fail", {
  old_se <- create_test_gp_se()
  S4Vectors::metadata(old_se)$scale <- NULL
  expect_identical(get_scale(as_pseudo_glycome(old_se)), "raw")

  for (scale in list(
    "logx",
    "unknown",
    NA_character_,
    c("raw", "log"),
    2,
    NULL
  )) {
    se <- create_test_gp_se()
    S4Vectors::metadata(se)["scale"] <- list(scale)
    for (method in c("sum", "mean", "median")) {
      expect_error(as_pseudo_glycome(se, method), "scale")
      expect_error(as_pseudo_glycomes(se, method), "scale")
      expect_error(as_pseudo_glycome(se[0, ], method), "scale")
      expect_error(as_pseudo_glycomes(se[0, ], method), "scale")
      expect_error(as_pseudo_glycome(se[1, ], method), "scale")
    }
  }
})

test_that("log aggregation preserves zero and missing abundance semantics", {
  se <- set_scale(create_test_gp_se(), "log2")
  SummarizedExperiment::assay(se) <- matrix(
    c(-Inf, -Inf, NA, NA, -Inf, 3, NA, 2, -3, 1, NA, NA),
    nrow = 4,
    dimnames = dimnames(se)
  )
  for (method in c("sum", "mean", "median")) {
    result <- SummarizedExperiment::assay(as_pseudo_glycome(se, method))
    expect_identical(result[1, 1], -Inf)
    expect_true(is.na(result[2, 1]))
    expect_equal(result[1, 2], if (method == "sum") 3 else 2)
    expect_equal(result[2, 2], 2)
    expect_equal(result[1, 3], log2(if (method == "sum") 2.125 else 1.0625))
    expect_true(is.na(result[2, 3]))
  }
})

test_that("log aggregation is stable and handles odd medians and infinities", {
  for (scale in c("log", "log2", "log10")) {
    base <- switch(scale, log = exp(1), log2 = 2, log10 = 10)
    for (offset in c(-10000, 10000)) {
      expect_equal(
        .aggregate_pseudo_glycome_logs(rep(offset, 3), "sum", scale),
        offset + log(3, base)
      )
      expect_equal(
        .aggregate_pseudo_glycome_logs(rep(offset, 3), "mean", scale),
        offset
      )
      expect_equal(
        .aggregate_pseudo_glycome_logs(
          c(offset - 1, offset, offset + 1),
          "median",
          scale
        ),
        offset
      )
    }
    for (method in c("sum", "mean", "median")) {
      expect_identical(
        .aggregate_pseudo_glycome_logs(c(NA, NaN), method, scale),
        NA_real_
      )
      expect_identical(
        .aggregate_pseudo_glycome_logs(c(-Inf, -Inf), method, scale),
        -Inf
      )
      expect_identical(
        .aggregate_pseudo_glycome_logs(c(0, Inf), method, scale),
        Inf
      )
      expect_identical(
        .aggregate_pseudo_glycome_logs(c(NA, -2), method, scale),
        -2
      )
    }
    expect_equal(
      .aggregate_pseudo_glycome_logs(c(-Inf, 0, 2, Inf), "median", scale),
      log((1 + base^2) / 2, base)
    )
  }
})

test_that("empty known-log pseudo-glycomes retain scale and dimensions", {
  for (scale in c("log", "log2", "log10")) {
    se <- set_scale(create_test_gp_se(), scale)[0, ]
    expect_length(as_pseudo_glycomes(se), 0L)
    for (method in c("sum", "mean", "median")) {
      result <- as_pseudo_glycome(se, method)
      expect_equal(dim(assay(result)), c(0L, 3L))
      expect_identical(get_scale(result), scale)
    }
  }
})
