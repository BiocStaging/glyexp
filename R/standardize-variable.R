#' Standardize variable IDs in an experiment
#'
#' @description
#' Converts meaningless variable IDs (like "GP1", "V1") into meaningful,
#' human-readable IDs based on the experiment type and available columns.
#'
#' The default format depends on the class of `exp`.
#' - `GlycomicSE` uses `{glycan_composition}`.
#' - `GlycoproteomicSE` uses `{protein}-{protein_site}-{glycan_composition}`.
#'
#' If duplicate IDs are generated (e.g., same composition with multiple PSMs),
#' a unique integer suffix is appended using the `unique_suffix` pattern.
#'
#' @param exp A [GlycomicSE()] or [GlycoproteomicSE()].
#' @param format A format string specifying how to construct variable IDs.
#'   Use `{column_name}` to insert annotation values. For SE objects,
#'   `{.variable}` refers to the variable-axis ID and `{variable}` refers to an
#'   ordinary `rowData` column, if present. A `.variable` annotation is reserved
#'   and must be renamed before this operation.
#'   For example, `"{gene}-{glycan_composition}"` would produce "GENE1-Hex(5)".
#'   If `NULL` (default), the class determines the format.
#' @param unique_suffix A suffix pattern for resolving duplicate IDs.
#'   Include `{N}` for the numeric suffix (1, 2, 3, ...).
#'   Default is `"-{N}"` which produces IDs like "Hex(5)-1", "Hex(5)-2".
#'
#' @return `exp` with standardized variable IDs. The input container class is
#'   preserved.
#'
#' @examples
#' standardize_variable(real_experiment2[1:3, ])
#' standardize_variable(real_experiment[1:3, ])
#' standardize_variable(
#'     real_experiment[1:3, ],
#'     format = "{protein}-{glycan_composition}"
#' )
#'
#' @export
standardize_variable <- function(exp, format = NULL, unique_suffix = "-{N}") {
    is_glycomic <- is_glycomic_se(exp)
    is_glycoproteomic <- is_glycoproteomic_se(exp)

    if (!is_glycomic && !is_glycoproteomic) {
        cli::cli_abort(
            "{.arg exp} must be a {.cls GlycomicSE} or {.cls GlycoproteomicSE}."
        )
    }

    # Validate unique_suffix contains {N}
    if (!stringr::str_detect(unique_suffix, "\\{N\\}")) {
        cli::cli_abort(
            "{.arg unique_suffix} must contain {.val {N}} as a placeholder."
        )
    }

    exp_type <- if (is_glycomic) "glycomics" else "glycoproteomics"
    var_info <- tibble::as_tibble(SummarizedExperiment::rowData(exp))
    check_reserved_tidy_columns(var_info, ".variable", "rowData(exp)")
    var_info <- tibble::add_column(
        var_info,
        .variable = rownames(exp),
        .before = 1
    )

    # Determine format if not provided
    if (is.null(format)) {
        format <- .get_default_format(exp_type, var_info)
    }

    # Map NA protein_site values to "X" to avoid "NA" in IDs
    if ("protein_site" %in% colnames(var_info)) {
        var_info$protein_site <- dplyr::if_else(
            is.na(var_info$protein_site),
            "X",
            as.character(var_info$protein_site)
        )
    }

    # Generate new variable IDs using glue
    new_vars <- .glue_with_composition(var_info, format)

    # Ensure uniqueness by adding suffix if needed
    new_vars <- .ensure_unique(new_vars, unique_suffix)

    rownames(exp) <- new_vars
    exp
}

#' Format variable strings with special handling for glycan_composition
#' @keywords internal
.glue_with_composition <- function(var_info, format) {
    # Check if format contains glycan_composition and it's a list column
    if (stringr::str_detect(format, "\\{glycan_composition\\}")) {
        if (
            "glycan_composition" %in%
                colnames(var_info) &&
                glyrepr::is_glycan_composition(var_info$glycan_composition)
        ) {
            var_info$glycan_composition_char <- as.character(
                var_info$glycan_composition
            )
            format <- stringr::str_replace_all(
                format,
                "\\{glycan_composition\\}",
                "{glycan_composition_char}"
            )
        }
    }
    glue::glue_data(var_info, format)
}

#' Get default format string based on exp_type
#' @keywords internal
.get_default_format <- function(exp_type, var_info) {
    switch(
        exp_type,
        "glycomics" = {
            if (!"glycan_composition" %in% colnames(var_info)) {
                cli::cli_abort(
                    paste(
                        "glycan_composition column is",
                        "required for glycomics experiments."
                    )
                )
            }
            "{glycan_composition}"
        },
        "glycoproteomics" = {
            if (!"glycan_composition" %in% colnames(var_info)) {
                cli::cli_abort(
                    paste(
                        "glycan_composition column is required",
                        "for glycoproteomics experiments."
                    )
                )
            }
            "{protein}-{protein_site}-{glycan_composition}"
        },
        cli::cli_abort("exp_type '{exp_type}' is not supported.")
    )
}

#' Ensure variable IDs are unique by adding numeric suffixes
#' @keywords internal
.ensure_unique <- function(vars, unique_suffix) {
    if (!anyDuplicated(vars)) {
        return(vars)
    }

    # Count occurrences of each value
    var_counts <- table(vars)

    # Track current count for each unique value
    current_counts <- stats::setNames(
        rep(0, length(var_counts)),
        names(var_counts)
    )
    result <- character(length(vars))
    used <- new.env(hash = TRUE, parent = emptyenv())
    for (v in unique(vars)) {
        assign(paste0("id:", v), TRUE, envir = used)
    }

    for (i in seq_along(vars)) {
        v <- vars[[i]]
        if (var_counts[[v]] > 1) {
            repeat {
                current_counts[[v]] <- current_counts[[v]] + 1
                suffix <- stringr::str_replace(
                    unique_suffix,
                    "\\{N\\}",
                    as.character(current_counts[[v]])
                )
                candidate <- paste0(v, suffix)
                if (
                    !exists(
                        paste0("id:", candidate),
                        envir = used,
                        inherits = FALSE
                    )
                ) {
                    break
                }
            }
            result[[i]] <- candidate
            assign(paste0("id:", candidate), TRUE, envir = used)
        } else {
            result[[i]] <- v
        }
    }

    result
}
