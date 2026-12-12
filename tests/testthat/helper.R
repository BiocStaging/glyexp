create_expr_mat <- function(samples, variables) {
  n_row <- length(variables)
  n_col <- length(samples)
  mat <- matrix(1:(n_row * n_col), nrow = n_row)
  rownames(mat) <- variables
  colnames(mat) <- samples
  mat
}

create_test_se <- function(samples, variables) {
  SummarizedExperiment::SummarizedExperiment(
    assays = list(abundance = create_expr_mat(samples, variables)),
    colData = S4Vectors::DataFrame(
      group = factor(rep("A", length(samples))),
      row.names = samples
    ),
    rowData = S4Vectors::DataFrame(
      type = rep("B", length(variables)),
      row.names = variables
    ),
    metadata = list(marker = "preserved")
  )
}

create_unnamed_test_se <- function() {
  se <- create_test_se(c("S1", "S2", "S3"), c("V1", "V2", "V3"))
  colnames(se) <- NULL
  rownames(se) <- NULL
  se
}

create_annotated_se <- function() {
  abundance <- create_expr_mat(c("S1", "S2", "S3"), c("V1", "V2", "V3"))
  annotations <- S4Vectors::DataFrame(
    col1 = c(1, 2, 3),
    col2 = c("A", "B", "C")
  )
  SummarizedExperiment::SummarizedExperiment(
    assays = list(abundance = abundance),
    colData = annotations,
    rowData = annotations
  )
}
