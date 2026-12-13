#' @export
.GlycomicSE <- setClass("GlycomicSE", contains = "SummarizedExperiment")

#' @export
.GlycoproteomicSE <- setClass(
    "GlycoproteomicSE",
    contains = "SummarizedExperiment"
)

#' Create a GlycomicSE object
#'
#' @description
#' `GlycomicSE()` creates a single-assay
#' [SummarizedExperiment::SummarizedExperiment()] subclass for glycomics data.
#' It is a thin wrapper around `SummarizedExperiment()` with additional
#' Glycoverse validation:
#'
#' 1. Exactly one assay is allowed. Extra assays are rejected to avoid
#'    ambiguous glycomics measurements.
#' 2. The assay must contain only non-negative values when `scale` is `"raw"`.
#'    The `"log"`, `"log2"`, `"log10"` and `"logx"` scales allow negatives.
#' 3. `rowData` must contain a `glycan_composition` column, and that column must
#'    be a `glyrepr::glycan_composition()` vector. A `glycan_structure` field is
#'    optional. If present, it must be a `glyrepr::glycan_structure()` vector.
#' 4. `metadata` must contain a `glycan_type` field.
#'
#' Each row represents a glycan and each column represents a sample.
#' Use [assay()], [rowData()] and [colData()] to access these components.
#'
#' @param abundance A numeric abundance matrix with glycans as rows and samples
#'   as columns.
#' @param ... Passed to [SummarizedExperiment::SummarizedExperiment()].
#'   - `rowData`: A `S4Vectors::DataFrame()` with these columns:
#'     - `glycan_composition`: required `glyrepr::glycan_composition()` vector
#'     - `glycan_structure`: optional, a `glyrepr::glycan_structure()` vector
#'   - `colData`: A `S4Vectors::DataFrame()`.
#'   - `metadata`: A list. It must include a `glycan_type` field with one of
#'     `"N"`, `"O"`, `"O-GalNAc"`, `"O-Man"`, `"O-Fuc"`, `"O-GlcNAc"`,
#'     `"O-Glc"`, `"HMO"`, `"GSL"`, `"GAG"`, `"GPI"`, or `"others"`.
#'     The optional `scale` field is `"raw"` (default, original linear scale)
#'     or `"log"` (natural logarithm), `"log2"`, `"log10"`, or `"logx"`.
#'     `"logx"` denotes a transformed logarithmic or log-like analysis scale
#'     (for example, CLR, ALR, or VSN) whose original abundance cannot be
#'     inferred or restored automatically from `scale` alone. It does not
#'     imply a common mathematical interpretation or log2 fold changes.
#'     This field describes the supplied data; setting it does not transform
#'     the assay or migrate existing objects.
#'
#' @section Row and column names:
#' Rows (variables) and columns (samples) are handled independently. Supplied
#' names must be complete (no `NA` or empty strings) and unique within each
#' axis. When abundance and the corresponding annotation table both have
#' names, the sets must match. The constructor reorders `rowData` or `colData`
#' to match abundance, without reordering the abundance values. When only one
#' component has names, the other inherits them by position. When neither has
#' names, variable names are generated as `V1`, `V2`, ... and sample names as
#' `S1`, `S2`, ... . Annotation tables must have the matching number of rows.
#'
#' We recommend supplying matching names on all three components whenever
#' possible: row and column names on abundance, variable row names on `rowData`,
#' and sample row names on `colData`. This lets the constructor detect missing
#' or mismatched identities early; a different order is aligned automatically.
#' Omitted names remain supported through the inheritance and generation rules.
#' Ordinary `variable` and `sample` annotation columns are not identity keys.
#'
#' Resolved names are stored on the object, annotation tables and underlying
#' assay. Even `assay(x, withDimnames = FALSE)` has the resolved names. The
#' `checkDimnames` argument cannot disable these naming rules. Replacing names
#' with [rownames<-], [colnames<-], or [dimnames<-] requires complete, unique
#' names of the correct length and synchronizes the underlying assay without
#' moving abundance values or annotations. Use the conversion helpers to
#' normalize names on an older object; duplicates or incomplete supplied names
#' must be corrected explicitly before conversion.
#'
#' @param x A `GlycomicSE` object whose names are replaced.
#' @param value Replacement names, or a two-element list for `dimnames<-`.
#' @returns A `GlycomicSE` object.
#' @aliases GlycomicSE-class
#' @section S4 class:
#' `GlycomicSE` is an S4 class that extends
#' [SummarizedExperiment::SummarizedExperiment()].
#' @seealso [GlycoproteomicSE()]
#'
#' @details
#' Older development objects used `"log"` without specifying a base. Update
#' their metadata to `"log2"` or `"log10"` if that was the transformation
#' applied. Constructors never infer the base or transform abundance values.
#' @examples
#' glycans <- S4Vectors::DataFrame(
#'     glycan_composition = glyrepr::as_glycan_composition(c("H5N4", "H6N4"))
#' )
#' x <- GlycomicSE(
#'     matrix(c(25, 15, 30, 20), nrow = 2),
#'     rowData = glycans,
#'     metadata = list(glycan_type = "N")
#' )
#' rowData(x)
#' assay(x)
#' @export
GlycomicSE <- function(abundance, ...) {
    se <- .construct_named_se(abundance, ...)
    .GlycomicSE(.default_scale(se))
}

#' Coerce to GlycomicSE
#'
#' @description
#' `as_glycomic_se()` converts supported objects to a `GlycomicSE` object.
#' Existing `GlycomicSE` objects have their component names synchronized.
#' Other `SummarizedExperiment` objects are
#' reclassified after `GlycomicSE` validity checks pass. Missing `scale`
#' metadata defaults to `"raw"`.
#'
#' `is_glycomic_se()` checks whether an object inherits from `GlycomicSE`.
#'
#' @param x An object to coerce or check.
#'
#' @returns
#' `as_glycomic_se()` returns a `GlycomicSE` object.
#' `is_glycomic_se()` returns a logical value.
#' @examples
#' se <- methods::as(real_experiment2[1:3, 1:2], "SummarizedExperiment")
#' x <- as_glycomic_se(se)
#' is_glycomic_se(x)
#' identical(assay(x), assay(se))
#' @export
as_glycomic_se <- function(x) {
    if (is_glycomic_se(x)) {
        return(.prepare_named_se(.default_scale(x)))
    }

    checkmate::assert_class(x, "SummarizedExperiment")
    .GlycomicSE(.prepare_named_se(.default_scale(x)))
}

#' @rdname as_glycomic_se
#' @export
is_glycomic_se <- function(x) {
    methods::is(x, "GlycomicSE")
}

#' Show a GlycomicSE object
#'
#' @param object A `GlycomicSE` object.
#' @returns Invisibly returns `object`.
#' @keywords internal
#' @examples
#' show(real_experiment2)
#' @export
methods::setMethod("show", "GlycomicSE", function(object) {
    .show_glyco_se(object, "GlycomicSE")
})

#' Create a GlycoproteomicSE object
#'
#' @description
#' `GlycoproteomicSE()` creates a single-assay
#' [SummarizedExperiment::SummarizedExperiment()] subclass for
#' glycoproteomics data. It is a thin wrapper around `SummarizedExperiment()`
#' with additional Glycoverse validation:
#'
#' 1. Exactly one assay is allowed. Extra assays are rejected to avoid
#'    ambiguous glycoproteomics measurements.
#' 2. The assay must contain only non-negative values when `scale` is `"raw"`.
#'    The `"log"`, `"log2"`, `"log10"` and `"logx"` scales allow negatives.
#' 3. `rowData` must contain `protein`, `protein_site`, and
#'    `glycan_composition` columns. The `protein` column must be character,
#'    `protein_site` must be integer-like, and `glycan_composition` must be a
#'    `glyrepr::glycan_composition()` vector. A `glycan_structure` column is
#'    optional. If present, it must be a `glyrepr::glycan_structure()` vector.
#' 4. `metadata` must contain a `glycan_type` field.
#'
#' Each row represents a glycopeptide or glycoform. Use [rowData()] to
#' inspect the protein, glycosylation site and glycan for each measurement.
#'
#' @param abundance A numeric abundance matrix with glycopeptides or glycoforms
#'   as rows and samples as columns.
#' @param ... Passed to [SummarizedExperiment::SummarizedExperiment()].
#'   - `rowData`: A `S4Vectors::DataFrame()` with these columns:
#'     - `protein`: required, a character vector
#'     - `protein_site`: required, an integer-like vector
#'     - `glycan_composition`: required `glyrepr::glycan_composition()` vector
#'     - `glycan_structure`: optional, a `glyrepr::glycan_structure()` vector
#'   - `colData`: A `S4Vectors::DataFrame()`.
#'   - `metadata`: A list. It must include a `glycan_type` field with one of
#'     `"N"`, `"O"`, `"O-GalNAc"`, `"O-Man"`, `"O-Fuc"`, `"O-GlcNAc"`,
#'     `"O-Glc"`, `"HMO"`, `"GSL"`, `"GAG"`, `"GPI"`, or `"others"`.
#'     The optional `scale` field is `"raw"` (default, original linear scale)
#'     or `"log"` (natural logarithm), `"log2"`, `"log10"`, or `"logx"`.
#'     `"logx"` denotes a transformed logarithmic or log-like analysis scale
#'     (for example, CLR, ALR, or VSN) whose original abundance cannot be
#'     inferred or restored automatically from `scale` alone. It does not
#'     imply a common mathematical interpretation or log2 fold changes.
#'     This field describes the supplied data; setting it does not transform
#'     the assay or migrate existing objects.
#' @inheritSection GlycomicSE Row and column names
#'
#' @param x A `GlycoproteomicSE` object whose names are replaced.
#' @param value Replacement names, or a two-element list for `dimnames<-`.
#' @returns A `GlycoproteomicSE` object.
#' @aliases GlycoproteomicSE-class
#' @section S4 class:
#' `GlycoproteomicSE` is an S4 class that extends
#' [SummarizedExperiment::SummarizedExperiment()].
#' @seealso [GlycomicSE()]
#' @details
#' Older development objects used `"log"` without specifying a base. Update
#' their metadata to `"log2"` or `"log10"` if that was the transformation
#' applied. Constructors never infer the base or transform abundance values.
#' @examples
#' sites <- S4Vectors::DataFrame(
#'     protein = c("P04196", "P04196"),
#'     protein_site = c(344L, 344L),
#'     glycan_composition = glyrepr::as_glycan_composition(c("H5N4", "H6N4"))
#' )
#' x <- GlycoproteomicSE(
#'     matrix(c(25, 15, 30, 20), nrow = 2),
#'     rowData = sites,
#'     metadata = list(glycan_type = "N")
#' )
#' rowData(x)
#' assay(x)
#' @export
GlycoproteomicSE <- function(abundance, ...) {
    se <- .construct_named_se(abundance, ...)
    .GlycoproteomicSE(.default_scale(se))
}

#' Coerce to GlycoproteomicSE
#'
#' @description
#' `as_glycoproteomic_se()` converts supported objects to a
#' `GlycoproteomicSE` object. Existing objects have their component names
#' synchronized. Other
#' `SummarizedExperiment` objects are reclassified after `GlycoproteomicSE`
#' validity checks pass. Missing `scale` metadata defaults to `"raw"`.
#'
#' `is_glycoproteomic_se()` checks whether an object inherits from
#' `GlycoproteomicSE`.
#'
#' @param x An object to coerce or check.
#'
#' @returns
#' `as_glycoproteomic_se()` returns a `GlycoproteomicSE` object.
#' `is_glycoproteomic_se()` returns a logical value.
#'
#' @examples
#' se <- methods::as(real_experiment[1:3, 1:2], "SummarizedExperiment")
#' x <- as_glycoproteomic_se(se)
#' is_glycoproteomic_se(x)
#' identical(assay(x), assay(se))
#' @export
as_glycoproteomic_se <- function(x) {
    if (is_glycoproteomic_se(x)) {
        return(.prepare_named_se(.default_scale(x)))
    }

    checkmate::assert_class(x, "SummarizedExperiment")
    .GlycoproteomicSE(.prepare_named_se(.default_scale(x)))
}

#' @rdname as_glycoproteomic_se
#' @export
is_glycoproteomic_se <- function(x) {
    methods::is(x, "GlycoproteomicSE")
}

#' Show a GlycoproteomicSE object
#'
#' @param object A `GlycoproteomicSE` object.
#' @returns Invisibly returns `object`.
#' @keywords internal
#' @examples
#' show(real_experiment)
#' @export
methods::setMethod("show", "GlycoproteomicSE", function(object) {
    .show_glyco_se(object, "GlycoproteomicSE")
})

#' Show a glyco SummarizedExperiment subclass
#'
#' @param object A `GlycomicSE` or `GlycoproteomicSE` object.
#' @param class_name The class name to display.
#' @returns Invisibly returns `object`.
#' @noRd
.show_glyco_se <- function(object, class_name) {
    meta <- S4Vectors::metadata(object)
    row_data_msg <- paste0(
        "Row data fields: ",
        format_fields_with_types(SummarizedExperiment::rowData(object))
    )
    col_data_msg <- paste0(
        "Column data fields: ",
        format_fields_with_types(SummarizedExperiment::colData(object))
    )
    metadata_msg <- paste0(
        "Metadata fields: ",
        .format_metadata_fields_with_types(meta)
    )

    cli::cli_h1(class_name)
    cli::cli_alert_info(
        paste(
            "Abundance assay: {.val {ncol(object)}}",
            "samples, {.val {nrow(object)}} variables"
        )
    )
    cli::cli_alert_info("Glycan type: {meta$glycan_type}")
    cli::cli_alert_info(row_data_msg)
    cli::cli_alert_info(col_data_msg)
    cli::cli_alert_info(metadata_msg)

    invisible(object)
}

# Helper function to get short type abbreviations like tibble
get_col_type <- function(col) {
    vctrs::vec_ptype_abbr(col)
}

# Helper function to format field names with types
format_fields_with_types <- function(df) {
    field_cols <- colnames(df)
    if (length(field_cols) == 0) {
        return("none")
    }

    formatted_fields <- purrr::map_chr(field_cols, function(col_name) {
        col_type <- get_col_type(df[[col_name]])
        paste0("{.field ", col_name, "} {.cls ", col_type, "}")
    })

    paste(formatted_fields, collapse = ", ")
}

#' Format metadata field names with type abbreviations
#'
#' @param meta The object metadata list.
#' @returns A string containing formatted metadata field names and types.
#' @noRd
.format_metadata_fields_with_types <- function(meta) {
    field_cols <- names(meta)
    if (is.null(field_cols)) {
        return("none")
    }

    field_cols <- field_cols[field_cols != ""]
    if (length(field_cols) == 0) {
        return("none")
    }

    formatted_fields <- purrr::map_chr(field_cols, function(col_name) {
        col_type <- get_col_type(meta[[col_name]])
        paste0("{.field ", col_name, "} {.cls ", col_type, "}")
    })

    paste(formatted_fields, collapse = ", ")
}

S4Vectors::setValidity2("GlycomicSE", function(object) {
    msg <- c(
        .validate_se_names(object),
        .validate_assays(
            SummarizedExperiment::assays(object),
            S4Vectors::metadata(object)$scale
        ),
        .validate_metadata(S4Vectors::metadata(object)),
        .validate_glycomic_row_data(SummarizedExperiment::rowData(object))
    )
    if (is.null(msg)) TRUE else msg
})

S4Vectors::setValidity2("GlycoproteomicSE", function(object) {
    msg <- c(
        .validate_se_names(object),
        .validate_assays(
            SummarizedExperiment::assays(object),
            S4Vectors::metadata(object)$scale
        ),
        .validate_metadata(S4Vectors::metadata(object)),
        .validate_glycoproteomic_row_data(SummarizedExperiment::rowData(object))
    )
    if (is.null(msg)) TRUE else msg
})

#' Validate assays
#'
#' @param assays The `assays`.
#' @param scale The abundance scale.
#' @returns `NULL` if no problems, otherwise a string for the reason.
#' @noRd
.validate_assays <- function(assays, scale = "raw") {
    msg <- NULL
    if (length(assays) != 1) {
        msg <- c(msg, "only one assay is allowed")
    }
    if (identical(scale, "raw") && any(assays[[1]] < 0, na.rm = TRUE)) {
        msg <- c(msg, "`abundance` must be non-negative")
    }
    msg
}

#' Validate metadata
#'
#' @param meta The `metadata`.
#' @returns `NULL` if no problems, otherwise a string for the reason.
#' @noRd
.validate_metadata <- function(meta) {
    c(
        .validate_glycan_type(meta$glycan_type),
        if (
            !checkmate::test_choice(
                meta$scale,
                c("raw", "log", "log2", "log10", "logx")
            )
        ) {
            'metadata `scale` must be "raw", "log", "log2", "log10", or "logx"'
        }
    )
}

# Add the default only when the field was omitted.
.default_scale <- function(se) {
    meta <- S4Vectors::metadata(se)
    if (!"scale" %in% names(meta)) {
        meta$scale <- "raw"
        S4Vectors::metadata(se) <- meta
    }
    se
}

#' Valid glycan type values
#'
#' @returns A character vector of valid `glycan_type` values.
#' @noRd
.valid_glycan_types <- function() {
    c(
        "N",
        "O",
        "O-GalNAc",
        "O-Man",
        "O-Fuc",
        "O-GlcNAc",
        "O-Glc",
        "HMO",
        "GSL",
        "GAG",
        "GPI",
        "others"
    )
}

#' Validate `glycan_type` metadata
#'
#' @param glycan_type The `glycan_type` metadata.
#' @returns `NULL` if no problems, otherwise a string for the reason.
#' @noRd
.validate_glycan_type <- function(glycan_type) {
    if (is.null(glycan_type)) {
        return("metadata `glycan_type` must be provided")
    }
    choices <- .valid_glycan_types()
    if (glycan_type %in% choices) {
        NULL
    } else {
        "unknown glycan type"
    }
}

#' Validate rowData of GlycomicSE
#' @param row_data The `rowData`.
#' @returns `NULL` if no problems, otherwise a string for the reason.
#' @noRd
.validate_glycomic_row_data <- function(row_data) {
    c(
        .validate_row_data_required_columns(
            row_data,
            required = "glycan_composition"
        ),
        .validate_glycan_columns(row_data)
    )
}

#' Validate rowData of GlycoproteomicSE
#' @param row_data The `rowData`.
#' @returns `NULL` if no problems, otherwise a string for the reason.
#' @noRd
.validate_glycoproteomic_row_data <- function(row_data) {
    c(
        .validate_row_data_required_columns(
            row_data,
            required = c("protein", "protein_site", "glycan_composition")
        ),
        .validate_glycan_columns(row_data),
        .validate_glycosite_columns(row_data)
    )
}

#' Validate if all required columns exist in rowData
#' @param row_data The `rowData`.
#' @param required The required columns in `rowData`.
#' @returns `NULL` if no problems, otherwise a string for the reason.
#' @noRd
.validate_row_data_required_columns <- function(row_data, required) {
    if (!all(required %in% colnames(row_data))) {
        missing <- required[!required %in% colnames(row_data)]
        col_str <- glue::glue_collapse(
            paste0("'", required, "'"),
            sep = "' ",
            last = ", and "
        )
        glue::glue("`@rowData` must contain these columns: {col_str}")
    } else {
        NULL
    }
}

#' Validate glycosite rowData columns
#'
#' @param row_data The `rowData`.
#' @returns `NULL` if no problems, otherwise a string for the reason.
#' @noRd
.validate_glycosite_columns <- function(row_data) {
    msg <- NULL
    if (!is.character(row_data$protein)) {
        msg <- c(msg, "`@rowData$protein` must be character")
    }
    if (!rlang::is_integerish(row_data$protein_site)) {
        msg <- c(msg, "`@rowData$protein_site` must be integer")
    }
    msg
}

#' Validate glycan rowData columns
#'
#' @param row_data The `rowData`.
#' @returns `NULL` if no problems, otherwise a string for the reason.
#' @noRd
.validate_glycan_columns <- function(row_data) {
    msg <- NULL
    if (
        "glycan_composition" %in%
            colnames(row_data) &&
            !glyrepr::is_glycan_composition(row_data$glycan_composition)
    ) {
        msg <- c(
            msg,
            paste(
                "`@rowData$glycan_composition` must",
                "be `glyrepr::glycan_composition()`"
            )
        )
    }
    if ("glycan_structure" %in% colnames(row_data)) {
        if (!glyrepr::is_glycan_structure(row_data$glycan_structure)) {
            msg <- c(
                msg,
                paste(
                    "`@rowData$glycan_structure` must",
                    "be `glyrepr::glycan_structure()`"
                )
            )
        }
    }
    msg
}
