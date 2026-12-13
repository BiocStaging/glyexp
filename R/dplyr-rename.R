#' Rename columns in the sample or variable information tibble
#'
#' @description
#' These two functions provide a way to rename columns in the sample or variable
#' information of a `SummarizedExperiment`.
#'
#' The same syntax as `dplyr::rename()` is used.
#' To rename the sample annotation "group" to "condition",
#' use `rename_col(exp, condition = group)`.
#' Rename ordinary annotations with these verbs. Use `mutate_col()` or
#' `mutate_row()` to change the dimension names.
#'
#' @param exp A `SummarizedExperiment` object.
#' @param ... <[`data-masking`][rlang::args_data_masking]> Name pairs to rename.
#'   Use `new_name = old_name` to rename columns.
#'
#' @returns An object of the same class as `exp`.
#'
#' @inheritSection mutate_col Identifier columns
#' @examples
#' toy_exp <- real_experiment
#' toy_exp
#'
#' # Rename columns in sample information tibble
#' rename_col(toy_exp, condition = group)
#'
#' # Rename columns in variable information tibble
#' rename_row(toy_exp, gene_symbol = gene)
#'
#' @export
rename_col <- function(exp, ...) {
    rename_info_data(
        exp = exp,
        id_column = ".sample",
        ...
    )
}

#' @rdname rename_col
#' @export
rename_row <- function(exp, ...) {
    rename_info_data(
        exp = exp,
        id_column = ".variable",
        ...
    )
}

# Shared implementation of rename_col() and rename_row().
rename_info_data <- function(exp, id_column, ...) {
    info_field <- tidy_data_name(id_column)

    # Get original data and rename it
    original_data <- tidy_info_data(exp, id_column)
    new_data <- rename_data(original_data, info_field, id_column, ...)

    update_se_info(exp, new_data, id_column)
}

rename_data <- function(data, data_name, info_type, ...) {
    reserved_columns <- c(info_type, tidy_position_column())
    protected_columns <- intersect(reserved_columns, colnames(data))

    # Create a prototype (empty data frame with same structure) for validation
    prototype <- data[0, ]

    # Remove protected columns from prototype for validation
    prototype_without_id <- dplyr::select(
        prototype,
        -dplyr::all_of(protected_columns)
    )

    # Try renaming on the prototype first to validate
    validate_rename(
        prototype_without_id,
        data_name,
        info_type,
        id_exists = info_type %in% protected_columns,
        ...
    )

    # If validation passes, perform the actual renaming
    protected_data <- dplyr::select(data, dplyr::all_of(protected_columns))
    new_data <- dplyr::select(data, -dplyr::all_of(protected_columns))
    new_data <- dplyr::rename(new_data, ...)
    check_reserved_tidy_columns(new_data, reserved_columns, data_name)
    new_data <- dplyr::bind_cols(protected_data, new_data)

    new_data
}

validate_rename <- function(prototype, data_name, info_type, id_exists, ...) {
    tryCatch(
        {
            # Try the renaming on the prototype
            dplyr::rename(prototype, ...)
            invisible(TRUE)
        },
        error = function(e) {
            missing_col <- extract_missing_column(conditionMessage(e))
            if (!is.na(missing_col)) {
                if (missing_col == info_type) {
                    if (
                        !id_exists && info_type %in% c(".sample", ".variable")
                    ) {
                        abort_missing_tidy_identifier(info_type)
                    }
                    cli::cli_abort(
                        paste(
                            "You could not rename the {.val {info_type}}",
                            "column in `{data_name}`."
                        ),
                        call = NULL
                    )
                } else {
                    # Restore the ID in the diagnostic prototype.
                    prototype_with_id <- dplyr::mutate(
                        prototype,
                        "{info_type}" := character(0),
                        .before = 1
                    )
                    available_cols <- setdiff(
                        colnames(prototype_with_id),
                        info_type
                    )
                    abort_missing_column(missing_col, data_name, available_cols)
                }
            }
            stop(e)
        }
    )
}
