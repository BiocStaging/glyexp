#' Convert a glycoproteomics experiment to a pseudo-glycome experiment
#'
#' @description
#' Transforms a glycoproteomics-type experiment into a glycomics-type experiment
#' by aggregating expression values by glycan structure (if available) or
#' glycan composition.
#'
#' This function implements the "pseudo-glycome" method described in
#' \doi{10.1038/s41467-026-68579-x}, which aggregates glycoproteomic data
#' by glycans to simulate glycome data when real glycome is unavailable.
#'
#' @details
#' **Aggregation behavior:**
#' - If `glycan_structure` column exists in `rowData(exp)`, aggregation is done
#'   by glycan structure (more specific)
#' - Otherwise, aggregation is done by `glycan_composition`
#' - Expression values are aggregated within each glycan group using the
#'   specified `aggr_method`
#'
#' **Abundance scale:**
#' - `"raw"` values are aggregated directly. Missing scale metadata is treated
#'   as `"raw"` for compatibility with older objects.
#' - `"log"`, `"log2"`, and `"log10"` values are aggregated on the linear
#'   abundance scale and returned on the original logarithmic scale. This
#'   applies to all methods, including the arithmetic mean of the two middle
#'   abundances for an even-sized median. Calculations avoid exponentiating
#'   large absolute log values. `-Inf` represents zero abundance. These labels
#'   denote exact, unshifted logarithms; transformations such as `log1p()` or
#'   logarithms with an offset must be labeled `"logx"`.
#' - `"logx"` and invalid scale metadata cause an error: original abundances
#'   cannot be recovered from an unspecified transformation. Supply linear
#'   abundances or a known pure logarithmic scale before aggregation; merely
#'   relabeling transformed data does not restore abundances.
#' - Metadata is preserved except that `exp_type` becomes `"glycomics"`.
#'
#' **Limitation:** Glycopeptides can have different ionization efficiencies,
#' so the aggregation operation is not technically rigorous regardless of the
#' method used. Use results with caution.
#'
#' @param exp A [GlycoproteomicSE()].
#' @param aggr_method Aggregation method to use. One of "sum", "mean", or
#'   "median". Default is "sum". Note that glycopeptides can have different
#'   ionization efficiencies, so none of these methods are technically rigorous.
#' @param glycosite A named list specifying one glycosite for a
#'   [GlycoproteomicSE()], with scalar `protein` and `protein_site` values.
#'   Defaults to `NULL`, which includes all glycosites.
#'
#' @return A [GlycomicSE()] with aggregated expression values.
#'
#' The variable metadata will contain only `glycan_composition` and
#' `glycan_structure` (if present in input) columns.
#'
#' @export
#'
#' @examples
#' x <- as_pseudo_glycome(real_experiment[1:20, ])
#' dim(x)
#' head(rowData(x))
#'
as_pseudo_glycome <- function(
    exp,
    aggr_method = c("sum", "mean", "median"),
    glycosite = NULL
) {
    if (!is_glycoproteomic_se(exp)) {
        cli::cli_abort("{.arg exp} must be a {.cls GlycoproteomicSE}.")
    }
    aggr_method <- rlang::arg_match(aggr_method)
    .as_pseudo_glycome_glycoproteomic_se(exp, aggr_method, glycosite)
}

#' Convert a glycoproteomics experiment to pseudo-glycomes
#'
#' @description
#' `r lifecycle::badge("experimental")`
#'
#' Converts a [GlycoproteomicSE()] into one [GlycomicSE()] for each complete
#' `(protein, protein_site)` pair in its row data. Abundance scale handling
#' follows [as_pseudo_glycome()].
#'
#' @param exp A [GlycoproteomicSE()].
#' @param aggr_method Aggregation method to use. One of "sum", "mean", or
#'   "median". Default is "sum".
#'
#' @returns A named list of [GlycomicSE()] objects. List names identify each
#'   glycosite as `{protein}-{protein_site}`.
#' @examples
#' sites <- as_pseudo_glycomes(real_experiment[1:6, ])
#' names(sites)
#' assay(sites[[1]])
#' @export
as_pseudo_glycomes <- function(
    exp,
    aggr_method = c("sum", "mean", "median")
) {
    if (!is_glycoproteomic_se(exp)) {
        cli::cli_abort("{.arg exp} must be a {.cls GlycoproteomicSE}.")
    }

    aggr_method <- rlang::arg_match(aggr_method)
    .pseudo_glycome_scale(S4Vectors::metadata(exp))
    row_data <- SummarizedExperiment::rowData(exp)
    .validate_complete_glycosites(row_data)

    sites <- data.frame(
        protein = as.character(row_data$protein),
        protein_site = as.integer(row_data$protein_site),
        stringsAsFactors = FALSE
    )
    sites <- sites[!duplicated(sites), , drop = FALSE]

    results <- purrr::map2(
        sites$protein,
        sites$protein_site,
        function(protein, protein_site) {
            as_pseudo_glycome(
                exp,
                aggr_method = aggr_method,
                glycosite = list(
                    protein = protein,
                    protein_site = protein_site
                )
            )
        }
    )

    names(results) <- make.unique(
        paste(sites$protein, sites$protein_site, sep = "-")
    )
    results
}

#' Convert a GlycoproteomicSE to pseudo-glycome
#'
#' @param exp A [GlycoproteomicSE()].
#' @param aggr_method Aggregation method to use.
#' @param glycosite A named list specifying one glycosite, or `NULL`.
#' @returns A [GlycomicSE()].
#' @noRd
.as_pseudo_glycome_glycoproteomic_se <- function(
    exp,
    aggr_method,
    glycosite = NULL
) {
    expr_mat <- SummarizedExperiment::assay(exp, 1)
    row_data <- SummarizedExperiment::rowData(exp)
    if (!is.null(glycosite)) {
        rows <- .glycosite_rows(row_data, glycosite)
        expr_mat <- expr_mat[rows, , drop = FALSE]
        row_data <- row_data[rows, , drop = FALSE]
    }

    pseudo_glycome <- .pseudo_glycome_data(
        expr_mat = expr_mat,
        var_info = row_data,
        aggr_method = aggr_method,
        scale = .pseudo_glycome_scale(S4Vectors::metadata(exp))
    )
    meta_data <- S4Vectors::metadata(exp)
    meta_data$exp_type <- "glycomics"

    GlycomicSE(
        abundance = pseudo_glycome$expr_mat,
        colData = SummarizedExperiment::colData(exp),
        rowData = .pseudo_glycome_row_data(pseudo_glycome$var_info),
        metadata = meta_data
    )
}

#' Find rows belonging to one glycosite
#'
#' @param row_data A `DataFrame` containing `protein` and `protein_site`.
#' @param glycosite A named list specifying one glycosite.
#' @returns Integer row indices.
#' @noRd
.glycosite_rows <- function(row_data, glycosite) {
    if (
        !is.list(glycosite) ||
            length(glycosite) != 2L ||
            !identical(sort(names(glycosite)), c("protein", "protein_site"))
    ) {
        cli::cli_abort(
            paste(
                "{.arg glycosite} must be a named list with",
                "{.field protein} and {.field protein_site}."
            )
        )
    }

    protein <- glycosite$protein
    protein_site <- glycosite$protein_site
    if (
        !is.character(protein) ||
            length(protein) != 1L ||
            is.na(protein)
    ) {
        cli::cli_abort(
            "{.field glycosite$protein} must be one non-missing string."
        )
    }
    if (
        !rlang::is_integerish(protein_site) ||
            length(protein_site) != 1L ||
            is.na(protein_site)
    ) {
        cli::cli_abort(
            "{.field glycosite$protein_site} must be one non-missing integer."
        )
    }

    matches <- as.character(row_data$protein) == protein &
        as.integer(row_data$protein_site) == as.integer(protein_site)
    matches[is.na(matches)] <- FALSE
    rows <- which(matches)
    if (length(rows) == 0L) {
        cli::cli_abort(
            paste(
                "No rows found for glycosite",
                "{.val {protein}-{as.integer(protein_site)}}."
            )
        )
    }
    rows
}

#' Validate complete glycosite metadata
#'
#' @param row_data A `DataFrame` containing glycosite columns.
#' @returns `NULL`, invisibly.
#' @noRd
.validate_complete_glycosites <- function(row_data) {
    if (anyNA(row_data$protein) || anyNA(row_data$protein_site)) {
        cli::cli_abort(
            paste(
                "`protein` and `protein_site` must",
                "be complete to split by glycosite."
            )
        )
    }
    invisible(NULL)
}

#' Build pseudo-glycome abundance and variable metadata
#'
#' @param expr_mat A numeric abundance matrix.
#' @param var_info Variable metadata with glycan columns.
#' @param aggr_method Aggregation method to use.
#' @param scale Abundance scale: raw or a known pure logarithmic scale.
#' @returns A list with `expr_mat` and `var_info`.
#' @noRd
.pseudo_glycome_data <- function(
    expr_mat,
    var_info,
    aggr_method,
    scale = "raw"
) {
    # Validate scale even when there are no glycan groups to aggregate.
    force(scale)

    # Determine aggregation column
    if ("glycan_structure" %in% colnames(var_info)) {
        agg_col <- "glycan_structure"
    } else {
        agg_col <- "glycan_composition"
    }

    # Get unique groups (in order of first appearance)
    groups <- var_info[[agg_col]]
    unique_groups <- unique(groups)
    expr_mat_agg <- .aggregate_pseudo_glycome_expr_mat(
        expr_mat = expr_mat,
        groups = groups,
        unique_groups = unique_groups,
        aggr_method = aggr_method,
        scale = scale
    )

    list(
        expr_mat = expr_mat_agg,
        var_info = .pseudo_glycome_var_info(
            unique_groups = unique_groups,
            agg_col = agg_col
        )
    )
}

#' Aggregate an expression matrix by glycan group
#'
#' @param expr_mat A numeric abundance matrix.
#' @param groups Glycan groups, one per matrix row.
#' @param unique_groups Unique glycan groups.
#' @param aggr_method Aggregation method to use.
#' @param scale Abundance scale: raw or a known pure logarithmic scale.
#' @returns An aggregated abundance matrix.
#' @noRd
.aggregate_pseudo_glycome_expr_mat <- function(
    expr_mat,
    groups,
    unique_groups,
    aggr_method,
    scale = "raw"
) {
    # Handle empty experiment case
    if (length(unique_groups) == 0) {
        return(matrix(
            nrow = 0,
            ncol = ncol(expr_mat),
            dimnames = list(NULL, colnames(expr_mat))
        ))
    }

    # Split on character keys to avoid repeated glycan graph comparisons.
    # Factor levels keep the indices in the first-seen order of unique_groups.
    group_keys <- as.character(groups)
    group_fac <- factor(group_keys, levels = unique(group_keys))
    row_groups <- split(seq_along(group_keys), group_fac)
    expr_rows <- purrr::map(row_groups, function(rows) {
        mat_subset <- expr_mat[rows, , drop = FALSE]
        .aggregate_pseudo_glycome_rows(mat_subset, aggr_method, scale)
    })
    expr_mat_agg <- do.call(rbind, expr_rows)
    colnames(expr_mat_agg) <- colnames(expr_mat)
    rownames(expr_mat_agg) <- seq_len(nrow(expr_mat_agg))
    expr_mat_agg
}

#' Aggregate rows for one pseudo-glycome group
#'
#' @param mat_subset A matrix containing one glycan group.
#' @param aggr_method Aggregation method to use.
#' @param scale Abundance scale: raw or a known pure logarithmic scale.
#' @returns A named numeric vector with one value per sample.
#' @noRd
.aggregate_pseudo_glycome_rows <- function(
    mat_subset,
    aggr_method,
    scale = "raw"
) {
    if (scale != "raw") {
        result <- purrr::map_dbl(seq_len(ncol(mat_subset)), function(col) {
            .aggregate_pseudo_glycome_logs(
                mat_subset[, col],
                aggr_method,
                scale
            )
        })
        names(result) <- colnames(mat_subset)
        return(result)
    }

    if (nrow(mat_subset) == 1) {
        return(mat_subset[1, , drop = TRUE])
    }

    # Columns where all values are NA should return NA, not 0 or NaN.
    all_na_cols <- purrr::map_lgl(seq_len(ncol(mat_subset)), function(col) {
        all(is.na(mat_subset[, col]))
    })

    result <- switch(
        aggr_method,
        sum = colSums(mat_subset, na.rm = TRUE),
        mean = colMeans(mat_subset, na.rm = TRUE),
        median = purrr::map_dbl(seq_len(ncol(mat_subset)), function(col) {
            stats::median(mat_subset[, col], na.rm = TRUE)
        })
    )
    names(result) <- colnames(mat_subset)

    # For columns where all values were NA, force result to NA.
    result[all_na_cols] <- NA_real_
    result
}

#' Build pseudo-glycome variable metadata
#'
#' @param unique_groups Unique glycan groups.
#' @param agg_col Aggregation column name.
#' @returns A tibble with pseudo-glycome variable metadata.
#' @noRd
.pseudo_glycome_var_info <- function(unique_groups, agg_col) {
    var_info <- tibble::tibble(
        variable = as.character(seq_len(length(unique_groups)))
    )

    # Add aggregation column
    if (agg_col == "glycan_structure") {
        var_info$glycan_structure <- unique_groups
        var_info$glycan_composition <- glyrepr::as_glycan_composition(
            unique_groups
        )
    } else {
        var_info$glycan_composition <- unique_groups
    }

    var_info
}

#' Convert pseudo-glycome variable metadata to rowData
#'
#' @param var_info Pseudo-glycome variable metadata.
#' @returns An `S4Vectors::DataFrame()`.
#' @noRd
.pseudo_glycome_row_data <- function(var_info) {
    row_names <- var_info$variable
    row_data <- var_info[setdiff(colnames(var_info), "variable")]
    S4Vectors::DataFrame(row_data, row.names = row_names)
}

# Use the declared scale and reject invalid labels.
.pseudo_glycome_scale <- function(meta_data) {
    if (!"scale" %in% names(meta_data)) {
        return("raw")
    }
    scale <- meta_data[["scale"]]
    if (identical(scale, "logx")) {
        cli::cli_abort(c(
            "Cannot aggregate pseudo-glycomes with scale {.val logx}.",
            "i" = paste(
                "Original abundances cannot be",
                "recovered from this scale alone."
            ),
            "i" = paste(
                "Supply linear abundances or a known pure logarithmic",
                "scale; do not just relabel transformed data."
            )
        ))
    }
    if (!checkmate::test_choice(scale, c("raw", "log", "log2", "log10"))) {
        cli::cli_abort(
            paste(
                "Pseudo-glycome metadata {.field scale} must be one of",
                "{.val raw}, {.val log}, {.val log2}, or {.val log10}."
            )
        )
    }
    scale
}

# Aggregate linear abundances while retaining logarithmic coordinates.
.aggregate_pseudo_glycome_logs <- function(values, aggr_method, scale) {
    values <- values[!is.na(values)]
    n <- length(values)
    if (n == 0L) {
        return(NA_real_)
    }
    if (aggr_method == "median") {
        values <- sort(values)
        if (n %% 2L == 1L) {
            return(values[(n + 1L) / 2L])
        }
        values <- values[c(n / 2L, n / 2L + 1L)]
        n <- 2L
    }
    maximum <- max(values)
    # Includes all-zero abundances (-Inf) and infinite abundances (+Inf).
    if (is.infinite(maximum)) {
        return(maximum)
    }
    log_base <- switch(scale, log = 1, log2 = log(2), log10 = log(10))
    total <- sum(exp((values - maximum) * log_base))
    correction <- log(total)
    if (aggr_method != "sum") {
        correction <- correction - log(n)
    }
    maximum + correction / log_base
}
