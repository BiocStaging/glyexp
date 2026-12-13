# glyexp 0.99.0

* The vignettes show how to create, validate and subset glycomics experiments using Bioconductor classes.
* The `real_experiment2` documentation describes the 66 retained glycan compositions and explains how candidate structures were assigned.
* `GlycomicSE()`, `GlycoproteomicSE()`, the conversion helpers, metadata joins and site-specific aggregation now have runnable examples.

# glyexp 0.21.0

## Breaking changes

* `experiment()`, its accessors, conversion helpers and S3 methods have been removed. Convert saved objects with glyexp 0.20.0 before upgrading. See [History of glyexp](https://glycoverse.github.io/glyexp/articles/history-of-glyexp.html) for the migration steps. (#56)
* Tidy verbs now require a `SummarizedExperiment`. Use `.sample` and `.variable` for dimension names and `colData()` and `rowData()` for annotations. (#56)
* Use `GlycomicSE` or `GlycoproteomicSE` for glycan type metadata, variable naming and identification summaries. Pseudo-glycome aggregation requires a `GlycoproteomicSE`. (#56)

# glyexp 0.20.0

## Breaking changes

* `GlycomicSE()` and `GlycoproteomicSE()` require complete, unique sample and variable names; fix duplicate or incomplete names before construction or conversion. Subsetting, binding, and replacement methods enforce the same contract; ordinary `SummarizedExperiment` objects are unaffected. (#53)
* `as_tibble()` uses `.sample` and `.variable` for SE axis IDs while preserving ordinary `sample` and `variable` annotations; update code that uses the former undotted ID columns. Legacy experiment output is unchanged. (#54)
* `standardize_variable()` uses `{.variable}` to refer to SE variable IDs in format strings; replace `{variable}` when it was intended to identify the variable axis. (#54)

## Object construction and names

* `GlycomicSE()` and `GlycoproteomicSE()` align annotation rows to abundance names independently on each axis, inherit names supplied on only one component, and generate `V1` or `S1` names when both components are unnamed. (#53)
* `as_glycomic_se()` and `as_glycoproteomic_se()` synchronize missing or stale underlying names when migrating existing objects to the complete, unique identifier contract. (#53)
* `rownames<-`, `colnames<-`, and `dimnames<-` validate complete, unique names and synchronize annotations and underlying assay names without moving abundance values. (#53)
* `standardize_variable()` skips suffixes that would collide with existing or newly generated identifiers, preserving unique variable names.

## Data manipulation and summaries

* SE metadata joins reject a right-hand table containing the reserved internal position column, preventing accidental loss or filtering of assay rows or columns.
* `as_tibble()` exposes SE IDs as `.sample` and `.variable` and preserves axis IDs and abundance values when annotation names match internal names such as `variable_ids`, `variable_index`, or `x`. (#54, #55)
* `merge()` preserves all metadata from the first legacy experiment and rejects incompatible `glycan_type` or abundance `scale` metadata; missing scale is treated as `raw`, and explicitly invalid scales are rejected. (#50)
* `summarize_experiment()` counts detected items by assay position, so repeated sample or feature names cannot change per-sample summaries, and uses `.variable` for SE variable identifiers. (#54)

## Abundance scales

* Pseudo-glycome aggregation converts known logarithmic abundances to the linear scale for aggregation and returns results on the original scale; `logx` and invalid scales now error. Legacy metadata is preserved, and site-specific and split pseudo-glycomes follow the same rules.

# glyexp 0.19.0

* `get_glycan_type()` now retrieves glycan type metadata from `GlycomicSE` and `GlycoproteomicSE` objects. (#37)

* New `get_scale()` retrieves abundance scale metadata from `GlycomicSE` and `GlycoproteomicSE` objects. (#41)

* `GlycomicSE()` and `GlycoproteomicSE()` now store `scale` in metadata, defaulting to `"raw"` (original linear scale) when omitted; `"log"`, `"log2"`, and `"log10"` identify natural, base-2, and base-10 logarithms and allow negative abundance values. `"logx"` identifies transformed logarithmic or log-like coordinates (such as CLR, ALR, or VSN) whose original abundance cannot be restored from scale metadata alone, preserving supplied values including negatives and zero. Conversion helpers also default missing scale metadata to `"raw"`. (#38, #39, #40)

* `set_scale()` and `set_glycan_type()` update metadata in `GlycomicSE` and `GlycoproteomicSE` objects and validate the result without changing abundance values or glycan annotations. (#41)

# glyexp 0.18.0

* `GlycomicSE()` and `GlycoproteomicSE()` now accept `"others"` as a `glycan_type`. (#36)
* `as_tibble()` now converts `GlycomicSE` and `GlycoproteomicSE` objects to long-format tables, with optional selection of sample and variable annotations. (#35)

# glyexp 0.17.0

## New features

* `as_pseudo_glycome()` can now create a site-specific pseudo-glycome from a `GlycoproteomicSE`, and `as_pseudo_glycomes()` creates one `GlycomicSE` per glycosite. (#33, #34)
* `assay()`, `rowData()`, `colData()`, and `metadata()`, together with their replacement forms, are now re-exported for working with glycomics experiment containers without attaching `SummarizedExperiment` or `S4Vectors`.

## Minor improvements and bug fixes

* `GlycomicSE()` and `GlycoproteomicSE()` are now stable.
* `real_experiment2` now uses human N-glycan structures selected from `glydb` for its observed compositions.
* Tidy manipulation verbs now error when `.sample` or `.variable` is used without corresponding dimension names; `mutate_col(.sample = ...)` and `mutate_row(.variable = ...)` can still create missing names. (#31)

# glyexp 0.16.0

## Breaking changes

* `toy_experiment` has been removed.
* `real_experiment` and `real_experiment2` now use `GlycoproteomicSE` and `GlycomicSE` containers, respectively. (#28)

## New features

* Tidy manipulation verbs (`filter_*()`, `mutate_*()`, `select_*()`, `arrange_*()`, `rename_*()`, `slice_*()`, and `*_join_*()`) now accept `SummarizedExperiment` objects, exposing dimension identifiers as virtual `.sample` and `.variable` columns while retaining existing `experiment()` behavior. (#25)

## Minor improvements and bug fixes

* Dplyr-style manipulation helpers now use `_col()` and `_row()` suffixes; the former `_obs()` and `_var()` names remain available with a soft-deprecation warning. (#29)
* The legacy `experiment()` container constructor, conversion helpers, accessors, metadata helpers, dimension helpers, and S3 methods are now deprecated. Use `GlycomicSE()` or `GlycoproteomicSE()` as the default data container. The dplyr-style manipulation functions remain available. (#26)
* `filter_col()` and `filter_row()` now preserve unused factor levels by default; set `.drop_levels = TRUE` to drop them. (#30)
* `standardize_variable()` now supports `GlycomicSE` and `GlycoproteomicSE` inputs. (#24)

# glyexp 0.15.0

## New features

* Add experimental `GlycomicSE` and `GlycoproteomicSE` `SummarizedExperiment` subclasses, plus coercion and predicate helpers for recommended glycomics and glycoproteomics containers. (#18)

## Minor improvements and bug fixes

* `as_pseudo_glycome()` now accepts a `GlycoproteomicSE` object and returns a `GlycomicSE` object. (#19)
* `as_se()` now uses `"abundance"` instead of `"counts"` as the default `SummarizedExperiment` assay name. (#17)
* `glycan_type` validation now accepts `"O"`, `"HMO"`, `"GSL"`, `"GAG"`, and `"GPI"`. (#20)
* `summarize_experiment()` now supports `GlycomicSE` and `GlycoproteomicSE` objects. (#19)

# glyexp 0.14.2

## Minor improvements and bug fixes

* The bundled `real_experiment` and `real_experiment2` datasets now use the current `glyrepr` structure representation. (#13)
* `from_se()` now accepts `traitomics` and `traitproteomics` experiment types from `SummarizedExperiment` metadata. (#11)
* `from_se()` now errors when `exp_type` or non-`others` `glycan_type` is missing from both the function arguments and `SummarizedExperiment` metadata. (#12)
* `from_se()` now preserves all `SummarizedExperiment` metadata fields when converting back to an `experiment()` object. (#10)
* `real_experiment` and `real_experiment2` now print their `glyrepr` columns correctly when loaded from the package. (#9)

# glyexp 0.14.1

## Minor improvements and bug fixes

* `filter_obs()` and `filter_var()` now consistently drop unused factor levels by default, matching the documented behavior.

# glyexp 0.14.0

## New features

* Add `as_pseudo_glycome()` to convert glycoproteomics data into pseudo-glycomics format.

## Minor improvements and bug fixes

* Replace `%>%` with native pipe `|>` throughout the package. The `magrittr` package is no longer a dependency.
* Add validation to `set_meta_data()` for `exp_type` changes.

# glyexp 0.13.0

## Breaking changes

* `standardize_variable()` has been simplified and no longer requires internet access:
  - `fasta` and `taxid` parameters were removed.
  - `<site>` token is no longer supported. Use `protein_site` column directly instead.
  - No longer depends on `UniProt.ws` package.

# glyexp 0.12.4

## Minor improvements and bug fixes

* Update `real_experiment` and `real_experiment2` to use new implementation of `glyrepr_structure` and `glyrepr_composition` in the development version of `glyrepr`.

# glyexp 0.12.3

## Minor improvements and bug fixes

* Fix `standardize_variable()` failing for many proteins due to UniProt API URL length limits. Queries are now batched to stay within limits.

# glyexp 0.12.2

## Minor improvements and bug fixes

* Fix UniProt.ws API usage to use the correct endpoint for mapping UniProt IDs to gene symbols.

# glyexp 0.12.1

## New features

* `standardize_variable()` now uses "X" for site when `protein_site` or `peptide_site` is NA.

# glyexp 0.12.0

## New features

* Add `standardize_variable()` to standardize the variable names of an experiment. This function makes variable names more human-readable and meaningful.

## Minor improvements and bug fixes

* `real_experiment` and `real_experiment2` now have standardized variable names.
* Fix a problem in `real_experiment` that the `peptide` column contains "J" instead of "N" for glycosites.

# glyexp 0.11.2

## Minor improvements and bug fixes

* `filter_obs()` and `filter_var()` now drop unused levels for columns used for filtering. For example, `filter_obs(exp, group %in% c("A", "B"))` will drop all other levels from the `group` column in `sample_info`, keeping only "A" and "B". This behavior makes downstream analysis easier.
* Fix a logic error in experiment type coercion. Previously, type coercion is performed as long as `check_col_types = TRUE`, even if `coerce_col_types = FALSE`. Now, type coercion is performed as long as `coerce_col_types = TRUE`.
* Update message of `experiment()` for type coercion and checking.
* Optimize the performance of `merge()`.
* Join functions now don't throw an error when no samples or variables are left after joining. Instead, they return an empty experiment. This change is to align with the behavior of `dplyr::join()`, which also returns an empty tibble when no rows are left after joining.
* Update documentation of `select_obs()` and `select_var()` to explain that the `sample` or `variable` column will always be kept.

# glyexp 0.11.1

## Breaking changes

* `filter_obs()` and `filter_var()` no longer throw an error when no samples or variables are left after filtering. Instead, they return an empty experiment. This change is to align with the behavior of `dplyr::filter()`, which also returns an empty tibble when no rows are left after filtering.

# glyexp 0.11.0

## Breaking changes

* Remove `count_xxx()` functions, as their functionality is now covered by `summarize_experiment()`.
* `summarize_experiment()` now count both total and per-sample numbers. For example, both the number of compositions identified in total (`total_composition`) and the average number of compositions detected per sample (`composition_per_sample`) are in the returned tibble.

# glyexp 0.10.4

## Minor improvements and bug fixes

* Fix a bug in `summarize_experiment()` that it fails when required columns are missing.

# glyexp 0.10.3

## New features

* Add `summarize_experiment()` to summarize an experiment.

## Minor improvements and bug fixes

* Fix input type checking in some functions.

# glyexp 0.10.2

## Minor improvements and fixes

* `glycan_type` argument of `experiment()` and `set_glycan_type()` now accepts more values, including "N", "O-GalNAc", "O-GlcNAc", "O-Man", "O-Fuc", "O-Glc", and NULL.

# glyexp 0.10.1

## Minor improvements and fixes

* glyexp now depends on the CRAN version of glyrepr.

# glyexp 0.10.0

This version is a big update for `experiment()`. We have made this function more flexible, robust, and user-friendly.
The breaking changes we introduced in this version have a broad impact on many glycoverse packages. So we recommend to update all packages to the latest versions.

## Breaking Changes

* `experiment()` now checks whether certain columns are present in `var_info`. For "glycomics" experiments, `glycan_composition` is required. For "glycoproteomics" experiments, `protein`, `protein_site`, and `glycan_composition` are required. If any required column is missing, an error will be raised.

## New Features

* `experiment()` now intelligently coerce common column types to improve user experience. For example, it will convert `character` to `factor` for the "group" column in `sample_info`. This behavior can be controlled by the `coerce_col_types` argument.
* `experiment()` now checks the column types for some important columns, such as `protein`, `protein_site`, `glycan_composition`, etc. The checking is performed after column coercion (if `coerce_col_types` is `TRUE`), and only a message is printed if some column type conventions are violated. This behavior can be controlled by the `check_col_types` argument.
* Add a new type of experiment: "others". This type is for other omics experiments that are not glycoproteomics or glycomics. In this case, `glycan_type` can be `NULL`. Also, type coercion and checking are skipped for this type.
* Now the minimum required input for `experiment()` is only an expression matrix. If not provided, `sample_info` and `var_info` will be automatically generated based on the column and row names of the expression matrix. `exp_type` will be set to "others" and `glycan_type` will be set to `NULL`. This gives users more flexibility to create `experiment()` objects.
* "traitomics" and "traitproteomics" are valid values for `exp_type` of `experiment()` now.

## Minor Improvements and Bug Fixes

* `real_experiment` now has `exp_type` "others".
* `real_experiment` and `real_experiment2` now have factors for the "group" column in `sample_info`.
* Update the "Creating Experiments" vignette to reflect the new changes.
* `set_meta_data()`, `set_exp_type()`, and `set_glycan_type()` now check the meta data.
* `get_meta_data()` now returns all meta data fields if `x` is `NULL`.

# glyexp 0.9.2

## Minor improvements and bug fixes

* Printing the `experiment()` object now includes the experiment type in the title.
* Add a vignette to explain four experiment types.
* Add a vignette of creating an `experiment()` object from scratch.

# glyexp 0.9.1

## Minor improvements and bug fixes

* Import `:=` from `rlang` to fix "could not find function "%||%"" bug in `as_se()` and `from_se()` in some systems.

# glyexp 0.9.0

## New features

* Add `real_experiment2`, a glycomics example experiment.
* Add `from_se()` and `as_se()` to convert `experiment()` to and from `SummarizedExperiment()` objects.
* Add `split()` to split an experiment into a list of experiments.

## Minor improvements and bug fixes

* Add `merge()` and `split()` to the getting started vignette.
* Add a picture to the getting started vignette to explain index columns.
* Fix a typo in `real_experiment`: "N3N2" should be "H3N2".
* Fix an error in the documentation of `select_var()`.

# glyexp 0.8.0

## Breaking changes

- `real_experiment` is no longer a function, but a data object. Instead of using `real_experiment()` to get the example experiment, use `real_experiment` directly.

## New features

- Add `left_join_obs()`, `left_join_var()`, `inner_join_obs()`, `inner_join_var()`, `semi_join_obs()`, `semi_join_var()`, `anti_join_obs()`, and `anti_join_var()`. These functions are useful for adding new information to `experiment()` from tibbles.
- Add a `real_experiment` data object. This is derived from a real-world N-glycoproteome dataset.

## Minor improvements and bug fixes

- Fix warnings in `merge()`.
- Column types in `sample_info` and `var_info` are now displayed in the console when printing the `experiment()` object.
- `set_exp_type()` and `set_glycan_type()` now validate the input values.

# glyexp 0.7.0

## Major changes

- Add `merge()` function to merge two experiments.

## Minor improvements

- Update the documentation of `experiment()`.

# glyexp 0.6.0

## Major changes

- Add a series of functions to describe the experiment: 
    - `count_compositions()`: The number of glycan compositions.
    - `count_structures()`: The number of glycan structures.
    - `count_peptides()`: The number of peptides.
    - `count_glycopeptides()`: The number of unique combinations of peptides, sites, and glycans.
    - `count_glycoforms()`: The number of unique combinations of proteins, sites, and glycans.
    - `count_proteins()`: The number of proteins.
    - `count_glycosites()`: The number of unique combinations of proteins and sites.
- Remove `add_glycan_descriptions()`, `add_struc_descriptions()`, and `add_comp_descriptions()`.
  These functions are moved to the `glymotif` package.
