# Expression Matrix for testing:
#    S1 S2 S3
# V1  1  4  7
# V2  2  5  8
# V3  3  6  9

test_that("filtering works", {
  exp <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3"))

  exp2 <- filter_col(exp, .sample %in% c("S1", "S3"))
  exp2 <- filter_row(exp2, .variable %in% c("V1", "V2"))

  # check expr_mat
  expected_expr_mat <- matrix(c(1, 2, 7, 8), nrow = 2)
  colnames(expected_expr_mat) <- c("S1", "S3")
  rownames(expected_expr_mat) <- c("V1", "V2")
  expect_equal(assay(exp2), expected_expr_mat)
  # Check sample annotations
  expect_equal(colData(exp2), colData(exp)[c(1, 3), , drop = FALSE])
  # Check feature annotations
  expect_equal(rowData(exp2), rowData(exp)[1:2, , drop = FALSE])
})

test_that("filter verbs support SummarizedExperiment", {
  se <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3"))

  result <- se |>
    filter_col(group == "A") |>
    filter_row(type == "B")

  expect_s4_class(result, "SummarizedExperiment")
  expect_identical(colnames(result), c("S1", "S2", "S3"))
  expect_identical(rownames(result), c("V1", "V2", "V3"))
  expect_identical(S4Vectors::metadata(result)$marker, "preserved")
})

test_that("filter verbs require names for virtual identifiers", {
  se <- create_unnamed_test_se()

  result <- se |>
    filter_col(group == "A") |>
    filter_row(type == "B")
  expect_null(colnames(result))
  expect_null(rownames(result))

  expect_snapshot(filter_col(se, .sample == "S1"), error = TRUE)
  expect_snapshot(filter_row(se, .variable == "V1"), error = TRUE)
})

test_that("filtering SummarizedExperiment uses virtual identifiers", {
  se <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3"))
  SummarizedExperiment::assays(se)$scaled <-
    SummarizedExperiment::assay(se) * 10
  SummarizedExperiment::colData(se)$sample <- c("A", "B", "C")
  SummarizedExperiment::rowData(se)$variable <- c("X", "Y", "Z")

  result <- se |>
    filter_col(.sample != "S2") |>
    filter_row(.variable != "V2")

  expect_identical(
    names(SummarizedExperiment::assays(result)),
    c("abundance", "scaled")
  )
  expect_identical(colnames(result), c("S1", "S3"))
  expect_identical(rownames(result), c("V1", "V3"))
  expect_identical(SummarizedExperiment::colData(result)$sample, c("A", "C"))
  expect_identical(
    SummarizedExperiment::rowData(result)$variable,
    c("X", "Z")
  )
  expect_identical(
    SummarizedExperiment::assay(result, "scaled"),
    SummarizedExperiment::assay(result, "abundance") * 10
  )
})

test_that("filtering SummarizedExperiment preserves duplicated-name positions", {
  abundance <- matrix(
    1:4,
    nrow = 2,
    dimnames = list(c("V1", "V1"), c("S1", "S1"))
  )
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(abundance = abundance),
    colData = S4Vectors::DataFrame(batch = c("A", "B")),
    rowData = S4Vectors::DataFrame(type = c("X", "Y"))
  )

  result <- se |>
    filter_col(batch == "B") |>
    filter_row(type == "Y")

  expect_identical(SummarizedExperiment::assay(result)[[1]], 4L)
  expect_identical(SummarizedExperiment::colData(result)$batch, "B")
  expect_identical(SummarizedExperiment::rowData(result)$type, "Y")
  expect_identical(colnames(result), "S1")
  expect_identical(rownames(result), "V1")
})


test_that("filtering to no samples/variables results in an empty experiment", {
  exp <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3"))

  exp_no_col <- filter_col(exp, .sample == "bad")
  expect_equal(ncol(assay(exp_no_col)), 0)
  expect_equal(nrow(colData(exp_no_col)), 0)

  exp_no_row <- filter_row(exp, .variable == "bad")

  expect_equal(nrow(assay(exp_no_row)), 0)
  expect_equal(nrow(rowData(exp_no_row)), 0)
})


test_that("filtering using non-existing columns raises an error", {
  exp <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3"))

  expect_snapshot(filter_col(exp, bad_column == 1), error = TRUE)
  expect_snapshot(filter_row(exp, bad_column == 1), error = TRUE)
})


test_that("filtering with one sample left", {
  exp <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3"))

  exp2 <- filter_col(exp, .sample == "S1")

  expect_equal(colnames(assay(exp2)), "S1")
})


test_that("filtering with one variable left", {
  exp <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3"))

  exp2 <- filter_row(exp, .variable == "V1")

  expect_equal(rownames(assay(exp2)), "V1")
})


test_that("experiment metadata is preserved", {
  exp <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3"))
  metadata(exp)$something <- "haha"

  exp2 <- filter_row(exp)

  expect_equal(metadata(exp2)$something, "haha")
})


test_that("preserve levels by default", {
  exp <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3"))
  colData(exp) <- S4Vectors::DataFrame(
    row.names = c("S1", "S2", "S3"),
    group = factor(c("A", "B", "C"), levels = c("A", "B", "C")),
    batch = factor(c("X", "Y", "Z"), levels = c("X", "Y", "Z"))
  )

  exp2 <- filter_col(exp, group %in% c("A", "B"))

  expect_equal(levels(colData(exp2)$group), c("A", "B", "C"))
  expect_equal(levels(colData(exp2)$batch), c("X", "Y", "Z"))
})


test_that("setting .drop_levels to TRUE drops levels", {
  exp <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3"))
  colData(exp) <- S4Vectors::DataFrame(
    row.names = c("S1", "S2", "S3"),
    group = factor(c("A", "B", "C"), levels = c("A", "B", "C")),
    batch = factor(c("X", "Y", "Z"), levels = c("X", "Y", "Z"))
  )

  exp2 <- filter_col(exp, group %in% c("A", "B"), .drop_levels = TRUE)

  expect_equal(levels(colData(exp2)$group), c("A", "B"))
  expect_equal(levels(colData(exp2)$batch), c("X", "Y", "Z"))
})


test_that("drop levels for if_any selection in filter_col", {
  exp <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3"))
  colData(exp) <- S4Vectors::DataFrame(
    row.names = c("S1", "S2", "S3"),
    group = factor(c("A", "B", "C"), levels = c("A", "B", "C")),
    batch = factor(c("X", "Y", "Z"), levels = c("X", "Y", "Z"))
  )

  exp2 <- filter_col(
    exp,
    dplyr::if_any(c(group, batch), ~ .x %in% c("A", "X")),
    .drop_levels = TRUE
  )

  expect_equal(levels(colData(exp2)$group), "A")
  expect_equal(levels(colData(exp2)$batch), "X")
})


test_that("drop levels only for referenced columns in filter_row", {
  exp <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3"))
  rowData(exp) <- S4Vectors::DataFrame(
    row.names = c("V1", "V2", "V3"),
    type = factor(c("T1", "T2", "T3"), levels = c("T1", "T2", "T3")),
    class = factor(c("C1", "C2", "C3"), levels = c("C1", "C2", "C3"))
  )

  exp2 <- filter_row(exp, type %in% c("T1", "T2"), .drop_levels = TRUE)

  expect_equal(levels(rowData(exp2)$type), c("T1", "T2"))
  expect_equal(levels(rowData(exp2)$class), c("C1", "C2", "C3"))
})
