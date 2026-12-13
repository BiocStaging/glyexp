#' Set the glycan type of an experiment
#'
#' Update glycan type metadata and validate the resulting object. Glycan
#' structures and compositions are not changed.
#'
#' @param exp A [GlycomicSE()] or [GlycoproteomicSE()] object.
#' @param value A glycan type: `"N"`, `"O"`, `"O-GalNAc"`, `"O-Man"`,
#'   `"O-Fuc"`, `"O-GlcNAc"`, `"O-Glc"`, `"HMO"`, `"GSL"`, `"GAG"`,
#'   `"GPI"`, or `"others"`.
#' @returns The modified object, with the same class as `exp`.
#' @seealso [get_glycan_type()]
#' @examples
#' exp <- set_scale(real_experiment2, "raw")
#' exp <- set_glycan_type(exp, "N")
#' get_glycan_type(exp)
#' @export
set_glycan_type <- function(exp, value) {
    checkmate::assert_multi_class(exp, c("GlycomicSE", "GlycoproteomicSE"))
    checkmate::assert_choice(value, .valid_glycan_types())
    S4Vectors::metadata(exp)[["glycan_type"]] <- value
    methods::validObject(exp)
    exp
}
