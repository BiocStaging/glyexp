#' Arrange sample or variable information
#'
#' @description
#' Arrange the sample or variable information of a `SummarizedExperiment`.
#'
#' The same syntax as `dplyr::arrange()` is used.
#' For example, to arrange samples by the "group" column,
#' use `arrange_col(exp, group)`.
#' This actually calls `dplyr::arrange()` on the sample information tibble
#' with the `group` column,
#' and then updates the expression matrix accordingly to match the new order.
#'
#' @param exp A `SummarizedExperiment` object.
#' @param ... <[`data-masking`][rlang::args_data_masking]> Variables to arrange by,
#'   passed to `dplyr::arrange()` internally.
#'
#' @return An object of the same class as `exp`.
#'
#' @inheritSection mutate_col Identifier columns
#' @examples
#' # Select a small subset in reverse sample order
#' exp <- real_experiment[1:4, c(5, 4, 3, 2)]
#'
#' # Arrange samples by group column
#' arranged_exp <- arrange_col(exp, group)
#' colData(arranged_exp)
#' assay(arranged_exp)
#'
#' # Arrange variables by protein accession
#' arranged_exp <- arrange_row(exp, protein)
#' rowData(arranged_exp)$protein
#' assay(arranged_exp)
#'
#' # Arrange by multiple columns
#' arrange_col(exp, group, .sample)
#'
#' @export
arrange_col <- function(exp, ...) {
    quos <- rlang::enquos(...)
    arrange_info_data(
        exp = exp,
        quos = quos,
        id_column = ".sample"
    )
}

#' @rdname arrange_col
#' @export
arrange_row <- function(exp, ...) {
    quos <- rlang::enquos(...)
    arrange_info_data(
        exp = exp,
        quos = quos,
        id_column = ".variable"
    )
}

# Internal function that handles the common logic for both arrange_col and arrange_row
arrange_info_data <- function(
    exp,
    quos,
    id_column
) {
    info_field <- tidy_data_name(id_column)

    # Get original data and arrange it
    original_data <- tidy_info_data(exp, id_column)
    new_data <- try_arrange(original_data, info_field, id_column, quos)

    update_se_info(exp, new_data, id_column, subset = TRUE)
}

# Wrapper for dplyr::arrange() that provides better error messages
try_arrange <- function(data, data_type, id_column, quos) {
    tryCatch(
        dplyr::arrange(data, !!!quos),
        error = function(e) {
            missing_col <- extract_missing_column(conditionMessage(e))
            if (!is.na(missing_col)) {
                abort_missing_tidy_column(
                    missing_col,
                    data_type,
                    colnames(data),
                    id_column
                )
            }
            cli::cli_abort(conditionMessage(e), call = NULL)
        }
    )
}
