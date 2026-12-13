#' @details
#' Use [GlycomicSE()] or [GlycoproteomicSE()] to assemble an experiment.
#' Inspect its assay and annotations with [assay()], [rowData()] and
#' [colData()]. Use [filter_col()] to select samples and [filter_row()] to
#' select molecules. [summarize_experiment()] counts identifications.
#' [as_pseudo_glycome()] aggregates glycopeptide abundances by glycan.
#'
#' @examples
#' x <- filter_col(real_experiment, group == "H")
#' dim(assay(x))
#' head(rowData(x)$protein)
#' @keywords internal
"_PACKAGE"

## usethis namespace: start
# Importing one function loads glyrepr and registers its S3 display methods.
#' @import methods
#' @importFrom glyrepr glycan_composition
#' @importFrom rlang :=
#' @importFrom rlang .data
#' @importFrom rlang %||%
#' @importClassesFrom SummarizedExperiment SummarizedExperiment
## usethis namespace: end
NULL

#' @export
#' @importFrom SummarizedExperiment assay
SummarizedExperiment::assay

#' @export
#' @importFrom SummarizedExperiment `assay<-`
SummarizedExperiment::`assay<-`

#' @export
#' @importFrom SummarizedExperiment rowData
SummarizedExperiment::rowData

#' @export
#' @importFrom SummarizedExperiment `rowData<-`
SummarizedExperiment::`rowData<-`

#' @export
#' @importFrom SummarizedExperiment colData
SummarizedExperiment::colData

#' @export
#' @importFrom SummarizedExperiment `colData<-`
SummarizedExperiment::`colData<-`

#' @export
#' @importFrom S4Vectors metadata
S4Vectors::metadata

#' @export
#' @importFrom S4Vectors `metadata<-`
S4Vectors::`metadata<-`

ignore_unused_imports <- function() {
    glyrepr::glycan_composition
}
