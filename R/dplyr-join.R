#' Join data to sample or variable information
#'
#' @description
#' These functions allow you to join additional data to the sample information
#' or variable information of a `SummarizedExperiment`.
#' They work similarly to
#' [dplyr::left_join()], [dplyr::inner_join()], [dplyr::semi_join()], and
#' [dplyr::anti_join()], while keeping assay dimensions synchronized with the
#' joined metadata.
#'
#' After joining, the assay dimensions are automatically updated to reflect any
#' changes in the number of samples or variables.
#'
#' **Important Notes:**
#' - Left and inner joins require a many-to-one relationship. Each existing
#'   sample or variable can match at most one row in the additional data.
#' - Semi and anti joins filter by the presence or absence of a match.
#' - `right_join()` and `full_join()` are not supported as they could add
#'   new observations to the experiment.
#'
#' @param exp A `SummarizedExperiment` object.
#' @param y A data frame to join to `colData(exp)` or `rowData(exp)`.
#' @param by A join specification created with [dplyr::join_by()], or a
#'   character vector of keys. See [dplyr::left_join()] for details.
#' @param ... Other arguments passed to the underlying dplyr join function,
#'   except `relationship` which is locked to "many-to-one".
#'
#' @return An object of the same class as `exp`, with updated sample or variable
#'   information.
#' @inheritSection mutate_col Identifier columns
#' @seealso [dplyr::left_join()]
#' @examples
#' x <- real_experiment[1:4, 1:3]
#' batches <- data.frame(.sample = colnames(x)[1:2], batch = c(1, 2))
#' annotated <- left_join_col(x, batches, by = ".sample")
#' colData(annotated)
#' identical(assay(x), assay(annotated))
#' proteins <- data.frame(protein = rowData(x)$protein[1])
#' selected <- semi_join_row(x, proteins, by = "protein")
#' rowData(selected)
#' @export
left_join_col <- function(exp, y, by = NULL, ...) {
    join_info_data(
        exp = exp,
        y = y,
        by = by,
        join_type = "left",
        id_column = ".sample",
        dim_name = "samples",
        ...
    )
}

#' @rdname left_join_col
#' @export
inner_join_col <- function(exp, y, by = NULL, ...) {
    join_info_data(
        exp = exp,
        y = y,
        by = by,
        join_type = "inner",
        id_column = ".sample",
        dim_name = "samples",
        ...
    )
}

#' @rdname left_join_col
#' @export
semi_join_col <- function(exp, y, by = NULL, ...) {
    join_info_data(
        exp = exp,
        y = y,
        by = by,
        join_type = "semi",
        id_column = ".sample",
        dim_name = "samples",
        ...
    )
}

#' @rdname left_join_col
#' @export
anti_join_col <- function(exp, y, by = NULL, ...) {
    join_info_data(
        exp = exp,
        y = y,
        by = by,
        join_type = "anti",
        id_column = ".sample",
        dim_name = "samples",
        ...
    )
}

#' @rdname left_join_col
#' @export
left_join_row <- function(exp, y, by = NULL, ...) {
    join_info_data(
        exp = exp,
        y = y,
        by = by,
        join_type = "left",
        id_column = ".variable",
        dim_name = "variables",
        ...
    )
}

#' @rdname left_join_col
#' @export
inner_join_row <- function(exp, y, by = NULL, ...) {
    join_info_data(
        exp = exp,
        y = y,
        by = by,
        join_type = "inner",
        id_column = ".variable",
        dim_name = "variables",
        ...
    )
}

#' @rdname left_join_col
#' @export
semi_join_row <- function(exp, y, by = NULL, ...) {
    join_info_data(
        exp = exp,
        y = y,
        by = by,
        join_type = "semi",
        id_column = ".variable",
        dim_name = "variables",
        ...
    )
}

#' @rdname left_join_col
#' @export
anti_join_row <- function(exp, y, by = NULL, ...) {
    join_info_data(
        exp = exp,
        y = y,
        by = by,
        join_type = "anti",
        id_column = ".variable",
        dim_name = "variables",
        ...
    )
}

# Internal function that handles the common logic for all join operations
join_info_data <- function(
    exp,
    y,
    by,
    join_type,
    id_column,
    dim_name,
    ...
) {
    info_field <- tidy_data_name(id_column)
    if ("relationship" %in% names(list(...))) {
        abort_join_relationship(dim_name)
    }

    # The internal position key must not participate in a user-supplied join.
    # A collision can rename the key or make a natural join filter on it.
    check_reserved_tidy_columns(y, tidy_position_column(), "y")

    original_data <- tidy_info_data(exp, id_column)

    new_data <- try_join(
        x = original_data,
        y = y,
        by = by,
        join_type = join_type,
        info_field = info_field,
        id_column = id_column,
        dim_name = dim_name,
        ...
    )

    if (
        !id_column %in% colnames(original_data) &&
            id_column %in% colnames(new_data)
    ) {
        abort_reserved_tidy_column(id_column, info_field)
    }
    update_se_info(exp, new_data, id_column, subset = TRUE)
}

abort_join_relationship <- function(dim_name) {
    cli::cli_abort(
        c(
            'The {.arg relationship} parameter is locked to "many-to-one".',
            "i" = paste(
                "This ensures that the number of {dim_name} never increases,",
                "which would violate experiment object assumptions."
            )
        ),
        call = NULL
    )
}

# Wrapper for dplyr join functions that provides better error messages
try_join <- function(
    x,
    y,
    by,
    join_type,
    info_field,
    id_column,
    dim_name,
    ...
) {
    # Select the appropriate dplyr join function
    join_func <- switch(
        join_type,
        "left" = dplyr::left_join,
        "inner" = dplyr::inner_join,
        "semi" = dplyr::semi_join,
        "anti" = dplyr::anti_join,
        stop("Unknown join type: ", join_type)
    )

    tryCatch(
        {
            # Only mutating joins can multiply assay rows or columns.
            if (join_type %in% c("left", "inner")) {
                join_func(x, y, by = by, relationship = "many-to-one", ...)
            } else {
                join_func(x, y, by = by, ...)
            }
        },
        error = function(e) {
            abort_join(e, x, y, info_field, id_column, dim_name)
        }
    )
}

# Assisted-by: OpenAI Codex. Keep diagnostics separate from join dispatch.
abort_join <- function(e, x, y, info_field, id_column, dim_name) {
    error_msg <- conditionMessage(e)
    if (
        !id_column %in% colnames(x) &&
            grepl(paste0("`", id_column, "`"), error_msg, fixed = TRUE)
    ) {
        abort_missing_tidy_identifier(id_column)
    }

    if (grepl("Join columns must be present", error_msg)) {
        available <- setdiff(colnames(x), tidy_position_column())
        cli::cli_abort(
            c(
                "Join columns are missing.",
                "i" = "Check the join keys in `{info_field}` and the new data.",
                "i" = paste(
                    "Available columns in `{info_field}`:",
                    "{.field {available}}"
                ),
                "i" = "Available columns in new data: {.field {colnames(y)}}"
            ),
            call = NULL
        )
    }
    if (grepl("relationship", error_msg)) {
        cli::cli_abort(
            c(
                "Join relationship constraint violated.",
                "i" = "A many-to-one join prevents adding new {dim_name}.",
                "i" = "Check for duplicate keys in the data frame being joined."
            ),
            call = NULL
        )
    }
    cli::cli_abort(error_msg, call = NULL)
}
