#' Convert a glycomics container to a long-format tibble
#'
#' @description
#' Each row represents one variable and sample pair, including missing abundance
#' values. Variables follow row order, with samples varying fastest.
#' Sample and variable identifiers come from the dimension names; missing names
#' are represented by `NA_character_`. Annotations are matched by position.
#'
#' @param x A [GlycomicSE()] or [GlycoproteomicSE()] object.
#' @param sample_cols,var_cols Tidy-select expressions selecting annotations from
#'   `colData(x)` and `rowData(x)`, respectively. Defaults to all columns.
#'   Use `NULL` to omit annotations.
#' @param ... Ignored.
#' @return A tibble with `.sample`, sample annotations, `.variable`, variable
#'   annotations, and `value` columns. Conflicting annotation names receive unique
#'   suffixes; ordinary `sample` and `variable` annotations are preserved.
#'   `.sample`, `.variable`, and `value` retain their names.
#' @name as_tibble.GlycomicSE
#' @examples
#' tibble::as_tibble(real_experiment2, sample_cols = NULL, var_cols = NULL)
#' @importFrom tibble as_tibble
#' @export
as_tibble.GlycomicSE <- function(
    x,
    sample_cols = tidyselect::everything(),
    var_cols = tidyselect::everything(),
    ...
) {
    .as_tibble_glyco_se(x, {{ sample_cols }}, {{ var_cols }})
}

#' @rdname as_tibble.GlycomicSE
#' @export
as_tibble.GlycoproteomicSE <- function(
    x,
    sample_cols = tidyselect::everything(),
    var_cols = tidyselect::everything(),
    ...
) {
    .as_tibble_glyco_se(x, {{ sample_cols }}, {{ var_cols }})
}

.as_tibble_glyco_se <- function(x, sample_cols, var_cols) {
    samples <- tibble::as_tibble(SummarizedExperiment::colData(x)) |>
        dplyr::select({{ sample_cols }})
    variables <- tibble::as_tibble(SummarizedExperiment::rowData(x)) |>
        dplyr::select({{ var_cols }})
    sample_index <- rep(seq_len(ncol(x)), times = nrow(x))
    variable_index <- rep(seq_len(nrow(x)), each = ncol(x))
    sample_ids <- colnames(x)
    variable_ids <- rownames(x)
    if (is.null(sample_ids)) {
        sample_ids <- rep(NA_character_, ncol(x))
    }
    if (is.null(variable_ids)) {
        variable_ids <- rep(NA_character_, nrow(x))
    }

    annotation_names <- make.unique(c(
        ".sample",
        ".variable",
        "value",
        names(samples),
        names(variables)
    ))[-seq_len(3)]
    names(samples) <- utils::head(annotation_names, ncol(samples))
    names(variables) <- utils::tail(annotation_names, ncol(variables))
    # Assemble evaluated columns outside tibble's data mask so annotations cannot
    # shadow the local identifiers, indices, or experiment used for abundance.
    columns <- c(
        list(.sample = sample_ids[sample_index]),
        as.list(samples[sample_index, , drop = FALSE]),
        list(.variable = variable_ids[variable_index]),
        as.list(variables[variable_index, , drop = FALSE]),
        list(value = as.vector(t(as.matrix(SummarizedExperiment::assay(x)))))
    )
    tibble::as_tibble(columns)
}
