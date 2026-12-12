test_that("slice_col works", {
  exp <- create_test_se(c("S1", "S2", "S3", "S4", "S5"), c("V1", "V2", "V3"))

  sliced_exp <- slice_col(exp, 1, 3, 5)

  expect_equal(colnames(sliced_exp), c("S1", "S3", "S5"))
  expect_equal(colnames(assay(sliced_exp)), c("S1", "S3", "S5"))
  expect_equal(nrow(colData(sliced_exp)), 3)
})


test_that("slice_row works", {
  exp <- create_test_se(c("S1", "S2"), c("V1", "V2", "V3", "V4", "V5"))

  sliced_exp <- slice_row(exp, 2, 4)

  expect_equal(rownames(sliced_exp), c("V2", "V4"))
  expect_equal(rownames(assay(sliced_exp)), c("V2", "V4"))
  expect_equal(nrow(rowData(sliced_exp)), 2)
})

test_that("every slice verb supports SummarizedExperiment", {
  se <- create_test_se(
    c("S1", "S2", "S3", "S4", "S5"),
    c("V1", "V2", "V3", "V4", "V5")
  ) |>
    mutate_col(score = 1:5, weight = rep(1, 5)) |>
    mutate_row(score = 1:5, weight = rep(1, 5))

  obs_results <- list(
    slice_col(se, 1, 3),
    slice_head_col(se, n = 2),
    slice_tail_col(se, n = 2),
    slice_sample_col(se, n = 2, weight_by = weight),
    slice_max_col(se, order_by = score, n = 2),
    slice_min_col(se, order_by = score, n = 2)
  )
  var_results <- list(
    slice_row(se, 1, 3),
    slice_head_row(se, n = 2),
    slice_tail_row(se, n = 2),
    slice_sample_row(se, n = 2, weight_by = weight),
    slice_max_row(se, order_by = score, n = 2),
    slice_min_row(se, order_by = score, n = 2)
  )

  purrr::walk(obs_results, ~ expect_s4_class(.x, "SummarizedExperiment"))
  purrr::walk(obs_results, ~ expect_equal(ncol(.x), 2))
  purrr::walk(var_results, ~ expect_s4_class(.x, "SummarizedExperiment"))
  purrr::walk(var_results, ~ expect_equal(nrow(.x), 2))
})

test_that("slice verbs require names for virtual identifiers", {
  se <- create_unnamed_test_se()

  result <- se |>
    slice_col(1, 3) |>
    slice_row(1, 2)
  expect_null(colnames(result))
  expect_null(rownames(result))

  expect_snapshot(
    slice_max_col(se, order_by = .sample, n = 1),
    error = TRUE
  )
  expect_snapshot(
    slice_min_row(se, order_by = .variable, n = 1),
    error = TRUE
  )
})

test_that("named slice expressions do not match internal arguments", {
  se <- create_unnamed_test_se()

  expect_snapshot(slice_row(se, id = .variable), error = TRUE)
})


test_that("slice_head_col works", {
  exp <- create_test_se(c("S1", "S2", "S3", "S4", "S5"), c("V1", "V2"))

  sliced_exp <- slice_head_col(exp, n = 3)

  expect_equal(colnames(sliced_exp), c("S1", "S2", "S3"))
  expect_equal(colnames(assay(sliced_exp)), c("S1", "S2", "S3"))
  expect_equal(nrow(colData(sliced_exp)), 3)
})


test_that("slice_head_row works", {
  exp <- create_test_se(c("S1", "S2"), c("V1", "V2", "V3", "V4"))

  sliced_exp <- slice_head_row(exp, n = 2)

  expect_equal(rownames(sliced_exp), c("V1", "V2"))
  expect_equal(rownames(assay(sliced_exp)), c("V1", "V2"))
  expect_equal(nrow(rowData(sliced_exp)), 2)
})


test_that("slice_tail_col works", {
  exp <- create_test_se(c("S1", "S2", "S3", "S4", "S5"), c("V1", "V2"))

  sliced_exp <- slice_tail_col(exp, n = 2)

  expect_equal(colnames(sliced_exp), c("S4", "S5"))
  expect_equal(colnames(assay(sliced_exp)), c("S4", "S5"))
  expect_equal(nrow(colData(sliced_exp)), 2)
})


test_that("slice_tail_row works", {
  exp <- create_test_se(c("S1", "S2"), c("V1", "V2", "V3", "V4"))

  sliced_exp <- slice_tail_row(exp, n = 2)

  expect_equal(rownames(sliced_exp), c("V3", "V4"))
  expect_equal(rownames(assay(sliced_exp)), c("V3", "V4"))
  expect_equal(nrow(rowData(sliced_exp)), 2)
})


test_that("slice_sample_col works", {
  set.seed(123)
  exp <- create_test_se(c("S1", "S2", "S3", "S4", "S5"), c("V1", "V2"))

  sliced_exp <- slice_sample_col(exp, n = 3)

  expect_equal(nrow(colData(sliced_exp)), 3)
  expect_equal(ncol(assay(sliced_exp)), 3)
  expect_true(all(
    colnames(sliced_exp) %in% c("S1", "S2", "S3", "S4", "S5")
  ))
  expect_equal(colnames(assay(sliced_exp)), colnames(sliced_exp))
})


test_that("slice_sample_row works", {
  set.seed(123)
  exp <- create_test_se(c("S1", "S2"), c("V1", "V2", "V3", "V4", "V5"))

  sliced_exp <- slice_sample_row(exp, n = 3)

  expect_equal(nrow(rowData(sliced_exp)), 3)
  expect_equal(nrow(assay(sliced_exp)), 3)
  expect_true(all(
    rownames(sliced_exp) %in% c("V1", "V2", "V3", "V4", "V5")
  ))
  expect_equal(rownames(assay(sliced_exp)), rownames(sliced_exp))
})


test_that("slice_max_col works", {
  exp <- create_test_se(c("S1", "S2", "S3", "S4", "S5"), c("V1", "V2"))
  colData(exp)$score <- c(10, 30, 20, 50, 40)

  sliced_exp <- slice_max_col(exp, order_by = score, n = 2)

  expect_equal(colnames(sliced_exp), c("S4", "S5"))
  expect_equal(colData(sliced_exp)$score, c(50, 40))
  expect_equal(colnames(assay(sliced_exp)), c("S4", "S5"))
})


test_that("slice_max_row works", {
  exp <- create_test_se(c("S1", "S2"), c("V1", "V2", "V3", "V4", "V5"))
  rowData(exp)$value <- c(5, 15, 10, 25, 20)

  sliced_exp <- slice_max_row(exp, order_by = value, n = 2)

  expect_equal(rownames(sliced_exp), c("V4", "V5"))
  expect_equal(rowData(sliced_exp)$value, c(25, 20))
  expect_equal(rownames(assay(sliced_exp)), c("V4", "V5"))
})


test_that("slice_min_col works", {
  exp <- create_test_se(c("S1", "S2", "S3", "S4", "S5"), c("V1", "V2"))
  colData(exp)$score <- c(10, 30, 20, 50, 40)

  sliced_exp <- slice_min_col(exp, order_by = score, n = 2)

  expect_equal(colnames(sliced_exp), c("S1", "S3"))
  expect_equal(colData(sliced_exp)$score, c(10, 20))
  expect_equal(colnames(assay(sliced_exp)), c("S1", "S3"))
})


test_that("slice_min_row works", {
  exp <- create_test_se(c("S1", "S2"), c("V1", "V2", "V3", "V4", "V5"))
  rowData(exp)$value <- c(5, 15, 10, 25, 20)

  sliced_exp <- slice_min_row(exp, order_by = value, n = 2)

  expect_equal(rownames(sliced_exp), c("V1", "V3"))
  expect_equal(rowData(sliced_exp)$value, c(5, 10))
  expect_equal(rownames(assay(sliced_exp)), c("V1", "V3"))
})


test_that("slice functions preserve expression matrix values correctly", {
  exp <- create_test_se(c("S1", "S2", "S3", "S4"), c("V1", "V2", "V3"))

  # Original matrix values
  original_s2_col <- assay(exp)[, "S2"]
  original_s4_col <- assay(exp)[, "S4"]

  sliced_exp <- slice_col(exp, 2, 4)

  # After slicing, values should be preserved
  expect_equal(assay(sliced_exp)[, "S2"], original_s2_col)
  expect_equal(assay(sliced_exp)[, "S4"], original_s4_col)
})


test_that("slice functions preserve other experiment components", {
  exp <- create_test_se(c("S1", "S2", "S3", "S4"), c("V1", "V2"))
  metadata(exp)$something <- "preserved"

  sliced_exp <- slice_col(exp, 1, 3)

  expect_equal(metadata(sliced_exp)$something, "preserved")
})


test_that("slice with proportion works", {
  exp <- create_test_se(c("S1", "S2", "S3", "S4", "S5"), c("V1", "V2"))

  sliced_exp <- slice_head_col(exp, prop = 0.6)

  expect_equal(nrow(colData(sliced_exp)), 3) # 60% of 5 = 3
  expect_equal(colnames(sliced_exp), c("S1", "S2", "S3"))
})


test_that("slice with weight_by works", {
  set.seed(123)
  exp <- create_test_se(c("S1", "S2", "S3", "S4"), c("V1", "V2"))
  colData(exp)$weight <- c(1, 2, 3, 4)

  sliced_exp <- slice_sample_col(exp, n = 2, weight_by = weight)

  expect_equal(nrow(colData(sliced_exp)), 2)
  expect_true(all(colnames(sliced_exp) %in% c("S1", "S2", "S3", "S4")))
})


test_that("slice with ties works", {
  exp <- create_test_se(c("S1", "S2", "S3", "S4"), c("V1", "V2"))
  colData(exp)$score <- c(10, 20, 20, 30)

  # With ties = TRUE (default), should get both S2 and S3
  sliced_exp <- slice_max_col(exp, order_by = score, n = 2, with_ties = TRUE)
  expect_equal(nrow(colData(sliced_exp)), 3) # S4, S2, S3

  # With ties = FALSE, should get exactly 2
  sliced_exp <- slice_max_col(exp, order_by = score, n = 2, with_ties = FALSE)
  expect_equal(nrow(colData(sliced_exp)), 2)
})


test_that("slice with non-existing columns raises an error", {
  exp <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3"))

  expect_snapshot(slice_max_col(exp, order_by = bad_col, n = 1), error = TRUE)
  expect_snapshot(slice_min_row(exp, order_by = bad_col, n = 1), error = TRUE)
})


test_that("slice with out-of-bounds indices returns empty result", {
  exp <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2"))

  # Out-of-bounds indices should return empty results (consistent with dplyr behavior)
  sliced_exp <- slice_col(exp, 10)
  expect_equal(nrow(colData(sliced_exp)), 0)
  expect_equal(ncol(assay(sliced_exp)), 0)

  sliced_exp <- slice_row(exp, 5)
  expect_equal(nrow(rowData(sliced_exp)), 0)
  expect_equal(nrow(assay(sliced_exp)), 0)
})


test_that("slice_sample with replace works", {
  set.seed(123)
  exp <- create_test_se(c("S1", "S2"), c("V1", "V2"))

  # Sample with replacement should allow more samples than original
  sliced_exp <- slice_sample_col(exp, n = 5, replace = TRUE)

  expect_equal(nrow(colData(sliced_exp)), 5)
  expect_equal(ncol(assay(sliced_exp)), 5)
})


test_that("empty slice operations work", {
  exp <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3"))

  # slice with n = 0 should return empty result
  sliced_exp <- slice_head_col(exp, n = 0)
  expect_equal(nrow(colData(sliced_exp)), 0)
  expect_equal(ncol(assay(sliced_exp)), 0)

  sliced_exp <- slice_tail_row(exp, n = 0)
  expect_equal(nrow(rowData(sliced_exp)), 0)
  expect_equal(nrow(assay(sliced_exp)), 0)
})
