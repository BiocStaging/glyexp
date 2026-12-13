#' Select columns of the sample or variable information tibble
#'
#' @description
#' Keep selected columns in `colData(exp)` or `rowData(exp)` using
#' `dplyr::select()` syntax. For example, `select_col(exp, group)` keeps only
#' the `group` sample annotation. Dimension names are preserved automatically.
#'
#' @param exp A `SummarizedExperiment` object.
#' @param ... <[`data-masking`][rlang::args_data_masking]> Columns to keep.
#'   If empty, all annotations on the selected axis are discarded.
#'
#' @return An object of the same class as `exp`.
#'
#' @inheritSection mutate_col Identifier columns
#' @examples
#' toy_exp <- real_experiment
#'
#' toy_exp_2 <- toy_exp |>
#'   select_col(group) |>
#'   select_row(protein, protein_site, glycan_composition, peptide)
#'
#' toy_exp_2
#'
#' @export
select_col <- function(exp, ...) {
    select_info_data(
        exp = exp,
        id_column = ".sample",
        ...
    )
}


#' @rdname select_col
#' @export
select_row <- function(exp, ...) {
    select_info_data(
        exp = exp,
        id_column = ".variable",
        ...
    )
}


# Shared implementation of select_col() and select_row().
select_info_data <- function(exp, id_column, ...) {
    info_field <- tidy_data_name(id_column)

    # Get original data and select it
    original_data <- tidy_info_data(exp, id_column)
    new_data <- select_data(original_data, info_field, id_column, ...)

    update_se_info(exp, new_data, id_column)
}

select_data <- function(data, data_name, info_type, ...) {
    reserved_columns <- c(info_type, tidy_position_column())
    protected_columns <- intersect(reserved_columns, colnames(data))

    # Create a prototype (empty data frame with same structure) for validation
    prototype <- data[0, ]

    # Remove protected columns from prototype for validation
    prototype_without_id <- dplyr::select(
        prototype,
        -dplyr::all_of(protected_columns)
    )

    # Try selection on the prototype first to validate
    validate_selection(
        prototype_without_id,
        data_name,
        info_type,
        id_exists = info_type %in% protected_columns,
        ...
    )

    # If validation passes, perform the actual selection
    protected_data <- dplyr::select(data, dplyr::all_of(protected_columns))
    new_data <- dplyr::select(data, -dplyr::all_of(protected_columns))
    new_data <- dplyr::select(new_data, ...)
    check_reserved_tidy_columns(new_data, reserved_columns, data_name)
    new_data <- dplyr::bind_cols(protected_data, new_data)

    new_data
}


validate_selection <- function(
    prototype,
    data_name,
    info_type,
    id_exists,
    ...
) {
    tryCatch(
        {
            # Try the selection on the prototype
            dplyr::select(prototype, ...)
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
                    abort_select_identifier(info_type, data_name)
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

abort_select_identifier <- function(info_type, data_name) {
    cli::cli_abort(
        c(
            paste(
                "You should not explicitly select or deselect",
                "the {.val {info_type}} column in `{data_name}`."
            ),
            "i" = paste(
                "The {.val {info_type}} column will be handled by",
                "`select_col()` or `select_row()` automatically."
            )
        ),
        call = NULL
    )
}
