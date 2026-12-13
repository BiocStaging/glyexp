# Test joining data to sample or variable information

test_that("left_join_col works correctly", {
  exp <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3"))

  # Create additional sample info
  extra_info <- tibble::tibble(
    .sample = c("S1", "S2", "S3"),
    age = c(25, 30, 35),
    treatment = c("A", "B", "A")
  )

  result <- left_join_col(exp, extra_info, by = ".sample")

  # Check that new columns were added
  expect_true("age" %in% colnames(colData(result)))
  expect_true("treatment" %in% colnames(colData(result)))
  expect_equal(colData(result)$age, c(25, 30, 35))

  # Check that expr_mat is unchanged (all samples match)
  expect_equal(assay(result), assay(exp))
})

test_that("all join verbs support SummarizedExperiment", {
  se <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3"))
  obs_info <- tibble::tibble(.sample = c("S1", "S3"), batch = c(1, 2))
  var_info <- tibble::tibble(.variable = c("V1", "V3"), score = c(1, 2))

  results <- list(
    left_join_col(se, obs_info, by = ".sample"),
    inner_join_col(se, obs_info, by = ".sample"),
    semi_join_col(se, obs_info, by = ".sample"),
    anti_join_col(se, obs_info, by = ".sample"),
    left_join_row(se, var_info, by = ".variable"),
    inner_join_row(se, var_info, by = ".variable"),
    semi_join_row(se, var_info, by = ".variable"),
    anti_join_row(se, var_info, by = ".variable")
  )

  purrr::walk(results, ~ expect_s4_class(.x, "SummarizedExperiment"))
  expect_identical(
    SummarizedExperiment::colData(results[[1]])$batch,
    c(1, NA, 2)
  )
  expect_identical(colnames(results[[2]]), c("S1", "S3"))
  expect_identical(colnames(results[[3]]), c("S1", "S3"))
  expect_identical(colnames(results[[4]]), "S2")
  expect_identical(
    SummarizedExperiment::rowData(results[[5]])$score,
    c(1, NA, 2)
  )
  expect_identical(rownames(results[[6]]), c("V1", "V3"))
  expect_identical(rownames(results[[7]]), c("V1", "V3"))
  expect_identical(rownames(results[[8]]), "V2")
})

test_that("filtering joins allow repeated right keys without repeating data", {
    x <- create_test_se(c("S1", "S2"), c("V1", "V2"))
    keys <- data.frame(.sample = c("S1", "S1"))
    included <- semi_join_col(x, keys, by = ".sample")
    excluded <- anti_join_col(x, keys, by = ".sample")
    expect_identical(assay(included), assay(x)[, 1, drop = FALSE])
    expect_identical(assay(excluded), assay(x)[, 2, drop = FALSE])
    expect_error(inner_join_col(x, keys, by = ".sample"), "at most 1")
})

test_that("join verbs require names for virtual identifiers", {
  se <- create_unnamed_test_se()
  obs_info <- tibble::tibble(group = "A", batch = 1)
  var_info <- tibble::tibble(type = "B", score = 2)

  result <- se |>
    left_join_col(obs_info, by = "group") |>
    left_join_row(var_info, by = "type")
  expect_null(colnames(result))
  expect_null(rownames(result))

  expect_snapshot(
    left_join_col(se, tibble::tibble(.sample = "S1"), by = ".sample"),
    error = TRUE
  )
  expect_snapshot(
    left_join_row(se, tibble::tibble(.variable = "V1"), by = ".variable"),
    error = TRUE
  )
  expect_snapshot(
    left_join_col(
      se,
      tibble::tibble(group = "A", .sample = "S1"),
      by = "group"
    ),
    error = TRUE
  )
})


test_that("left_join_col handles missing values correctly", {
  exp <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3"))

  # Create additional sample info with only partial matches
  extra_info <- tibble::tibble(
    .sample = c("S1", "S3"),
    age = c(25, 35)
  )

  result <- left_join_col(exp, extra_info, by = ".sample")

  # Check that S2 has NA for age
  expect_equal(colData(result)$age, c(25, NA, 35))

  # Check that all samples are still present
  expect_equal(colnames(result), c("S1", "S2", "S3"))

  # Check that expr_mat is unchanged
  expect_equal(assay(result), assay(exp))
})


test_that("inner_join_col removes non-matching samples", {
  exp <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3"))

  # Create additional sample info with only partial matches
  extra_info <- tibble::tibble(
    .sample = c("S1", "S3"),
    age = c(25, 35)
  )

  result <- inner_join_col(exp, extra_info, by = ".sample")

  # Check that only S1 and S3 remain
  expect_equal(colnames(result), c("S1", "S3"))
  expect_equal(colData(result)$age, c(25, 35))

  # Check that expr_mat was updated correctly
  expected_expr_mat <- matrix(c(1, 2, 3, 7, 8, 9), nrow = 3)
  rownames(expected_expr_mat) <- c("V1", "V2", "V3")
  colnames(expected_expr_mat) <- c("S1", "S3")
  expect_equal(assay(result), expected_expr_mat)
})


test_that("semi_join_col keeps only matching samples without adding columns", {
  exp <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3"))

  # Create additional sample info with only partial matches
  extra_info <- tibble::tibble(
    .sample = c("S1", "S3"),
    age = c(25, 35)
  )

  result <- semi_join_col(exp, extra_info, by = ".sample")

  # Check that only S1 and S3 remain
  expect_equal(colnames(result), c("S1", "S3"))

  # Check that age column was NOT added
  expect_false("age" %in% colnames(colData(result)))

  # Check that expr_mat was updated correctly
  expected_expr_mat <- matrix(c(1, 2, 3, 7, 8, 9), nrow = 3)
  rownames(expected_expr_mat) <- c("V1", "V2", "V3")
  colnames(expected_expr_mat) <- c("S1", "S3")
  expect_equal(assay(result), expected_expr_mat)
})


test_that("anti_join_col keeps only non-matching samples", {
  exp <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3"))

  # Create additional sample info with only partial matches
  extra_info <- tibble::tibble(
    .sample = c("S1", "S3"),
    age = c(25, 35)
  )

  result <- anti_join_col(exp, extra_info, by = ".sample")

  # Check that only S2 remains
  expect_equal(colnames(result), "S2")

  # Check that expr_mat was updated correctly (only S2 column)
  expected_expr_mat <- matrix(c(4, 5, 6), nrow = 3)
  rownames(expected_expr_mat) <- c("V1", "V2", "V3")
  colnames(expected_expr_mat) <- "S2"
  expect_equal(assay(result), expected_expr_mat)
})


test_that("left_join_row works correctly", {
  exp <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3"))

  # Create additional variable info
  extra_info <- tibble::tibble(
    .variable = c("V1", "V2", "V3"),
    protein = c("P1", "P2", "P3"),
    pathway = c("A", "B", "A")
  )

  result <- left_join_row(exp, extra_info, by = ".variable")

  # Check that new columns were added
  expect_true("protein" %in% colnames(rowData(result)))
  expect_true("pathway" %in% colnames(rowData(result)))
  expect_equal(rowData(result)$protein, c("P1", "P2", "P3"))

  # Check that expr_mat is unchanged (all variables match)
  expect_equal(assay(result), assay(exp))
})


test_that("inner_join_row removes non-matching variables", {
  exp <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3"))

  # Create additional variable info with only partial matches
  extra_info <- tibble::tibble(
    .variable = c("V1", "V3"),
    protein = c("P1", "P3")
  )

  result <- inner_join_row(exp, extra_info, by = ".variable")

  # Check that only V1 and V3 remain
  expect_equal(rownames(result), c("V1", "V3"))
  expect_equal(rowData(result)$protein, c("P1", "P3"))

  # Check that expr_mat was updated correctly
  expected_expr_mat <- matrix(c(1, 3, 4, 6, 7, 9), nrow = 2)
  rownames(expected_expr_mat) <- c("V1", "V3")
  colnames(expected_expr_mat) <- c("S1", "S2", "S3")
  expect_equal(assay(result), expected_expr_mat)
})


test_that("relationship parameter is locked to many-to-one", {
  exp <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3"))

  extra_info <- tibble::tibble(
    .sample = c("S1", "S2", "S3"),
    age = c(25, 30, 35)
  )

  # Test that explicitly setting relationship throws an error
  expect_snapshot(
    left_join_col(exp, extra_info, by = ".sample", relationship = "one-to-one"),
    error = TRUE
  )

  expect_snapshot(
    inner_join_row(
      exp,
      extra_info,
      by = ".variable",
      relationship = "one-to-many"
    ),
    error = TRUE
  )
})


test_that("join detects many-to-many relationships", {
  exp <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3"))

  # Create data with duplicate keys that would violate many-to-one
  extra_info <- tibble::tibble(
    .sample = c("S1", "S1", "S2", "S3"),
    age = c(25, 26, 30, 35)
  )

  expect_snapshot(
    left_join_col(exp, extra_info, by = ".sample"),
    error = TRUE
  )
})


test_that("join with no matching observations returns empty experiment", {
  exp <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3"))

  # Create data with no matching keys
  extra_info <- tibble::tibble(
    .sample = c("S4", "S5", "S6"),
    age = c(25, 30, 35)
  )

  result_inner <- inner_join_col(exp, extra_info, by = ".sample")
  expect_equal(nrow(colData(result_inner)), 0)
  expect_equal(ncol(assay(result_inner)), 0)
  expect_equal(rownames(assay(result_inner)), rownames(result_inner))

  result_semi <- semi_join_col(exp, extra_info, by = ".sample")
  expect_equal(nrow(colData(result_semi)), 0)
  expect_equal(ncol(assay(result_semi)), 0)
  expect_equal(rownames(assay(result_semi)), rownames(result_semi))
})

test_that("join with no matching variables returns empty experiment", {
  exp <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3"))

  extra_info <- tibble::tibble(
    .variable = c("V4", "V5", "V6"),
    protein = c("P4", "P5", "P6")
  )

  result_inner <- inner_join_row(exp, extra_info, by = ".variable")
  expect_equal(nrow(rowData(result_inner)), 0)
  expect_equal(nrow(assay(result_inner)), 0)
  expect_equal(colnames(assay(result_inner)), colnames(result_inner))

  result_semi <- semi_join_row(exp, extra_info, by = ".variable")
  expect_equal(nrow(rowData(result_semi)), 0)
  expect_equal(nrow(assay(result_semi)), 0)
  expect_equal(colnames(assay(result_semi)), colnames(result_semi))
})


test_that("join with missing columns throws informative error", {
  exp <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3"))

  # Create data without the expected join column
  extra_info <- tibble::tibble(
    bad_column = c("S1", "S2", "S3"),
    age = c(25, 30, 35)
  )

  expect_snapshot(
    left_join_col(exp, extra_info, by = ".sample"),
    error = TRUE
  )
})


test_that("join by different column names works", {
  exp <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3"))

  # Create data with different column name for samples
  extra_info <- tibble::tibble(
    sample_id = c("S1", "S2", "S3"),
    age = c(25, 30, 35)
  )

  result <- left_join_col(exp, extra_info, by = c(".sample" = "sample_id"))

  # Check that new column was added
  expect_true("age" %in% colnames(colData(result)))
  expect_equal(colData(result)$age, c(25, 30, 35))
})


test_that("other metadata is preserved during joins", {
  exp <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3"))
  metadata(exp)$something <- "important"
  metadata(exp)$custom_field <- "preserve_me"

  extra_info <- tibble::tibble(
    .sample = c("S1", "S3"),
    age = c(25, 35)
  )

  result <- inner_join_col(exp, extra_info, by = ".sample")

  # Check that metadata was preserved
  expect_equal(metadata(result)$something, "important")
  expect_equal(metadata(result)$custom_field, "preserve_me")
})


test_that("join works with join_by syntax", {
  exp <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3"))

  extra_info <- tibble::tibble(
    sample_id = c("S1", "S2", "S3"),
    age = c(25, 30, 35)
  )

  result <- left_join_col(
    exp,
    extra_info,
    by = dplyr::join_by(.sample == sample_id)
  )

  # Check that new column was added
  expect_true("age" %in% colnames(colData(result)))
  expect_equal(colData(result)$age, c(25, 30, 35))
})
