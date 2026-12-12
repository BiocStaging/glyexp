test_that("arranging samples works", {
  exp <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3"))
  colData(exp)$group <- c("B", "A", "C")

  arranged_exp <- arrange_col(exp, group)

  expect_equal(colnames(arranged_exp), c("S2", "S1", "S3"))
  expect_equal(colData(arranged_exp)$group, c("A", "B", "C"))
  expect_equal(colnames(assay(arranged_exp)), c("S2", "S1", "S3"))
})


test_that("arranging variables works", {
  exp <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3"))
  rowData(exp)$type <- c("Y", "X", "Z")

  arranged_exp <- arrange_row(exp, type)

  expect_equal(rownames(arranged_exp), c("V2", "V1", "V3"))
  expect_equal(rowData(arranged_exp)$type, c("X", "Y", "Z"))
  expect_equal(rownames(assay(arranged_exp)), c("V2", "V1", "V3"))
})

test_that("arrange verbs support SummarizedExperiment", {
  se <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3")) |>
    mutate_col(score = c(2, 3, 1)) |>
    mutate_row(score = c(1, 3, 2))

  result <- se |>
    arrange_col(score, .sample) |>
    arrange_row(dplyr::desc(score), .variable)

  expect_identical(colnames(result), c("S3", "S1", "S2"))
  expect_identical(rownames(result), c("V2", "V3", "V1"))
  expect_identical(S4Vectors::metadata(result)$marker, "preserved")
})

test_that("arrange verbs require names for virtual identifiers", {
  se <- create_unnamed_test_se()

  result <- se |>
    arrange_col(group) |>
    arrange_row(type)
  expect_null(colnames(result))
  expect_null(rownames(result))

  expect_snapshot(arrange_col(se, .sample), error = TRUE)
  expect_snapshot(arrange_row(se, .variable), error = TRUE)
  expect_snapshot(arrange_row(se, id = .variable), error = TRUE)
})


test_that("arranging by multiple columns works", {
  exp <- create_test_se(c("S1", "S2", "S3", "S4"), c("V1", "V2"))
  colData(exp)$group <- c("A", "B", "A", "B")
  colData(exp)$score <- c(2, 1, 1, 2)

  arranged_exp <- arrange_col(exp, group, score)

  expected_order <- c("S3", "S1", "S2", "S4")
  expect_equal(colnames(arranged_exp), expected_order)
  expect_equal(colnames(assay(arranged_exp)), expected_order)
})


test_that("arranging with non-existing columns raises an error", {
  exp <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3"))

  expect_snapshot(arrange_col(exp, bad_col), error = TRUE)
  expect_snapshot(arrange_row(exp, bad_col), error = TRUE)
})


test_that("arranging preserves expression matrix values correctly", {
  exp <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3"))
  colData(exp)$group <- c("C", "A", "B")

  # Original matrix values
  original_s1_col <- assay(exp)[, "S1"]
  original_s2_col <- assay(exp)[, "S2"]
  original_s3_col <- assay(exp)[, "S3"]

  arranged_exp <- arrange_col(exp, group)

  # After arranging by group (A, B, C), order should be S2, S3, S1
  expect_equal(assay(arranged_exp)[, "S2"], original_s2_col)
  expect_equal(assay(arranged_exp)[, "S3"], original_s3_col)
  expect_equal(assay(arranged_exp)[, "S1"], original_s1_col)
})


test_that("arranging variables preserves expression matrix values correctly", {
  exp <- create_test_se(c("S1", "S2"), c("V1", "V2", "V3"))
  rowData(exp)$type <- c("Z", "X", "Y")

  # Original matrix values
  original_v1_row <- assay(exp)["V1", ]
  original_v2_row <- assay(exp)["V2", ]
  original_v3_row <- assay(exp)["V3", ]

  arranged_exp <- arrange_row(exp, type)

  # After arranging by type (X, Y, Z), order should be V2, V3, V1
  expect_equal(assay(arranged_exp)["V2", ], original_v2_row)
  expect_equal(assay(arranged_exp)["V3", ], original_v3_row)
  expect_equal(assay(arranged_exp)["V1", ], original_v1_row)
})


test_that("empty arrange works (no change)", {
  exp <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3"))

  # Arrange without any arguments should return the same object
  arranged_exp <- arrange_col(exp)
  expect_equal(colData(arranged_exp), colData(exp))
  expect_equal(assay(arranged_exp), assay(exp))

  arranged_exp <- arrange_row(exp)
  expect_equal(rowData(arranged_exp), rowData(exp))
  expect_equal(assay(arranged_exp), assay(exp))
})


test_that("experiment metadata is preserved", {
  exp <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3"))
  metadata(exp)$something <- "haha"
  colData(exp)$group <- c("B", "A", "C")

  exp2 <- arrange_col(exp, group)

  expect_equal(metadata(exp2)$something, "haha")
})
