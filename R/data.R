#' Real glycoproteomics experiment
#'
#' Serum N-glycoproteome profiles from 12 participants, three in each group.
#' Each column contains the label-free abundances for one sample.
#'
#' @source ProteomeXchange dataset PXD063749. The authors used pGlyco3 to
#' identify and annotate glycopeptides and pGlycoQuant to quantify them.
#' The preparation script imports the results with
#' `glyread::read_pglyco3_pglycoquant()`, normalizes sample labels, replaces
#' the peptide site marker J with N and assigns unique variable names.
#'
#' @references Fu, B. et al. (2026). Large-scale serum N-glycomics tracks
#' N-glycosylation dynamics in hepatocellular carcinoma progression and enables
#' early diagnosis. *Nature Communications*, 17, 1885.
#' \doi{10.1038/s41467-026-68579-x}
#'
#' @format A [GlycoproteomicSE()] object with 4262 variables and 12 samples.
#'
#' ## Variable information:
#' - `peptide`: peptide sequence
#' - `peptide_site`: site position on the peptide
#' - `protein`: protein accession
#' - `protein_site`: site position on the protein
#' - `gene`: gene symbol
#' - `glycan_composition`: glycan composition (glyrepr::glycan_composition())
#' - `glycan_structure`: glycan structure (glyrepr::glycan_structure())
#'
#' ## Sample information:
#' - `group`: healthy (H), hepatitis (M), cirrhosis (Y) or hepatocellular
#'   carcinoma (C).
#' @examples
#' data("real_experiment", package = "glyexp")
#' table(colData(real_experiment)$group)
#' head(rowData(real_experiment)$protein)
"real_experiment"

#' Real glycomics experiment
#'
#' Serum N-glycome profiles from 144 samples. Each row represents a measured
#' composition with a candidate glycan structure.
#'
#' @source GlycoPOST dataset GPST000584. The preparation script imports
#' GlyHunter results, joins sample annotations and excludes quality controls.
#' For each composition, `glyanno::comp_to_struc()` selects a matching human
#' N-glycan topology from `glydb`. Compositions without a match are excluded.
#' These structures are inferred annotations. The assay measures abundances
#' at the composition level and cannot distinguish structural isomers.
#'
#' @references Fu, B. et al. (2026). Large-scale serum N-glycomics tracks
#' N-glycosylation dynamics in hepatocellular carcinoma progression and enables
#' early diagnosis. *Nature Communications*, 17, 1885.
#' \doi{10.1038/s41467-026-68579-x}
#'
#' @format A [GlycomicSE()] object with 66 variables and 144 samples.
#'
#' ## Variable information:
#' - `glycan_composition`: glycan composition (glyrepr::glycan_composition())
#' - `glycan_structure`: candidate topology (`glyrepr::glycan_structure()`)
#'
#' ## Sample information:
#' - `group`: healthy (H), hepatitis (M), cirrhosis (Y) or hepatocellular
#'   carcinoma (C).
#' @examples
#' data("real_experiment2", package = "glyexp")
#' dim(real_experiment2)
#' table(colData(real_experiment2)$group)
#' head(rowData(real_experiment2)$glycan_composition)
"real_experiment2"
