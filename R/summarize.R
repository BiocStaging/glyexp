#' Identification overview
#'
#' This function summarizes the number of
#' glycan compositions, glycan structures, glycopeptides, peptides,
#' glycoforms, glycoproteins, and glycosites in a [GlycomicSE()]
#' or [GlycoproteomicSE()].
#'
#' @details
#' For SE objects, variable-axis IDs are represented internally as `.variable`.
#' Ordinary `variable` and `sample` annotations are not used as identifiers.
#' A `.variable` annotation is reserved and must be renamed before summarizing.
#'
#' Counts use the following fields from `rowData(x)`.
#' - `composition` uses `glycan_composition`.
#' - `structure` uses `glycan_structure` when structure counting is enabled.
#' - `peptide` uses `peptide`.
#' - `glycopeptide` combines the glycan, `peptide` and `peptide_site`.
#' - `glycoform` combines the glycan, `protein` and `protein_site`.
#' - `protein` uses `protein`.
#' - `glycosite` combines `protein` and `protein_site`.
#'
#' Peptide and protein counts apply to [GlycoproteomicSE()] objects only.
#' Counts that require missing annotation columns are omitted.
#'
#' @param x A [GlycomicSE()] or [GlycoproteomicSE()] object.
#' @param count_struct If `TRUE`, count structures and distinguish
#'   glycopeptides and glycoforms by structure. If `FALSE`, distinguish them
#'   by composition and omit structure counts. The default (`NULL`) uses
#'   structures when `glycan_structure` is present in `rowData(x)`.
#'
#' @importFrom tibble tibble
#'
#' @return A tibble with columns `item` and `n`. The `total_` prefix denotes
#'   a count of distinct annotations across all rows. The `_per_sample`
#'   suffix denotes the average count of distinct annotations with
#'   non-missing abundance per sample. For example, `total_composition`
#'   counts all distinct compositions and `composition_per_sample` counts
#'   those detected in each sample and averages the counts.
#'
#' @examples
#' exp <- real_experiment
#' summarize_experiment(exp)
#'
#' @export
summarize_experiment <- function(x, count_struct = NULL) {
    checkmate::assert_flag(count_struct, null.ok = TRUE)

    data <- .summarize_experiment_data(x)
    .summarize_experiment_impl(
        expr_mat = data$expr_mat,
        var_info = data$var_info,
        is_gp = data$is_gp,
        count_struct = count_struct
    )
}

#' Extract summarizer inputs from supported containers
#'
#' @param x An object to summarize.
#' @returns A list with `expr_mat`, `var_info`, and `is_gp`.
#' @noRd
.summarize_experiment_data <- function(x) {
    if (!is_glycomic_se(x) && !is_glycoproteomic_se(x)) {
        cli::cli_abort(
            "{.arg x} must be a {.cls GlycomicSE} or {.cls GlycoproteomicSE}."
        )
    }
    expr_mat <- SummarizedExperiment::assay(x, 1)
    row_data <- SummarizedExperiment::rowData(x)
    col_data <- SummarizedExperiment::colData(x)
    expr_mat <- .summarize_se_assay_with_dimnames(
        expr_mat = expr_mat,
        row_data = row_data,
        col_data = col_data
    )
    var_info <- tibble::as_tibble(row_data)
    check_reserved_tidy_columns(var_info, ".variable", "rowData(x)")
    var_info <- tibble::add_column(
        var_info,
        .variable = rownames(expr_mat),
        .before = 1
    )

    list(
        expr_mat = expr_mat,
        var_info = var_info,
        is_gp = is_glycoproteomic_se(x)
    )
}

#' Normalize SE assay dimnames for summarization
#'
#' @param expr_mat A numeric expression matrix.
#' @param row_data The `rowData`.
#' @param col_data The `colData`.
#' @returns The expression matrix with row and column names.
#' @noRd
.summarize_se_assay_with_dimnames <- function(expr_mat, row_data, col_data) {
    row_names <- rownames(expr_mat)
    if (is.null(row_names) || length(row_names) != nrow(expr_mat)) {
        row_names <- rownames(row_data)
    }
    if (is.null(row_names) || length(row_names) != nrow(expr_mat)) {
        row_names <- as.character(seq_len(nrow(expr_mat)))
    }

    col_names <- colnames(expr_mat)
    if (is.null(col_names) || length(col_names) != ncol(expr_mat)) {
        col_names <- rownames(col_data)
    }
    if (is.null(col_names) || length(col_names) != ncol(expr_mat)) {
        col_names <- as.character(seq_len(ncol(expr_mat)))
    }

    rownames(expr_mat) <- row_names
    colnames(expr_mat) <- col_names
    expr_mat
}

#' Summarize extracted experiment data
#'
#' @param expr_mat A numeric expression matrix.
#' @param var_info Variable metadata.
#' @param is_gp Whether the input is glycoproteomics data.
#' @param count_struct Whether to count structure-level glycoforms.
#' @returns A summary tibble.
#' @noRd
.summarize_experiment_impl <- function(
    expr_mat,
    var_info,
    is_gp,
    count_struct
) {
    has_struct <- "glycan_structure" %in% colnames(var_info)
    if (is.null(count_struct)) {
        count_struct <- has_struct
    } else if (count_struct && !has_struct) {
        cli::cli_abort(c(
            "Column {.field glycan_structure} is not found in `rowData(x)`.",
            "i" = "Please set {.arg count_struct} to {.val FALSE}."
        ))
    }

    keys <- .identification_keys(colnames(var_info), is_gp, count_struct)
    annotations <- purrr::map(keys, \(cols) var_info[, cols, drop = FALSE])
    total <- purrr::map_int(annotations, dplyr::n_distinct)

    # Select rows by position so identifiers cannot change detection counts.
    per_sample <- purrr::map_dbl(annotations, function(info) {
        counts <- purrr::map_int(seq_len(ncol(expr_mat)), function(s) {
            rows <- which(!is.na(expr_mat[, s]))
            if (!length(rows)) {
                return(0L)
            }
            dplyr::n_distinct(info[rows, , drop = FALSE])
        })
        mean(counts)
    })

    tibble::tibble(
        item = c(
            paste0("total_", names(keys)),
            paste0(names(keys), "_per_sample")
        ),
        n = unname(c(total, per_sample))
    )
}

# Assisted-by: OpenAI Codex. Share one set of keys across both summaries.
.identification_keys <- function(fields, is_gp, count_struct) {
    keys <- list(composition = "glycan_composition")
    if (count_struct) {
        keys$structure <- "glycan_structure"
    }
    if (is_gp) {
        glycan <- if (count_struct) "glycan_structure" else "glycan_composition"
        keys$peptide <- "peptide"
        keys$glycopeptide <- c(glycan, "peptide", "peptide_site")
        keys$glycoform <- c(glycan, "protein", "protein_site")
        keys$protein <- "protein"
        keys$glycosite <- c("protein", "protein_site")
    }
    Filter(\(cols) all(cols %in% fields), keys)
}
