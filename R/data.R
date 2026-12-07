#' Example sample metadata from the Mount Sinai COVID-19 Biobank
#'
#' Sample metadata for a subset of the Mount Sinai COVID-19 Biobank (MSC19B),
#' containing samples with array genotyping, RNA sequencing, and whole-genome
#' sequencing data. The sample and subject labels are the original labels and
#' may be incorrect.
#'
#' @format A tibble with 18 rows and 6 columns:
#' \describe{
#'   \item{Sample_ID}{Character. Unique original sample identifier.}
#'   \item{Subject_ID}{Character. Original individual identifier associated with
#'     the sample.}
#'   \item{Sample_Type}{Character. Assay modality: "Geno" (array genotyping),
#'     "RNA" (RNA sequencing), or "WGS" (whole-genome sequencing).}
#'   \item{Ghost}{Logical. Whether the sample lacks reliable genotype
#'     information and should be treated as a ghost sample by FOMO.}
#'   \item{Genotyped_Sex}{Character. Genetically inferred sex of the sample
#'     ("Female", "Male", or NA if unavailable).}
#'   \item{Labeled_Sex}{Character. Reported sex associated with the original
#'     sample label ("Female", "Male", or NA if unavailable).}
#' }
#' @details All individuals with data included were actively enrolled at the
#'   time of data release. Sample and individual identifiers have been converted
#'   to use the same public IDs as previous data releases.
#' @source Mount Sinai COVID-19 Biobank (MSC19B).
#' @seealso [fomo_example_crosscheck_table], [estimate_n_mislabels()],
#'   [MislabelSolver()], [solveEnsemble()]
"fomo_example_sample_table"

#' Example pairwise genotype concordance scores from the Mount Sinai COVID-19 Biobank
#'
#' Pairwise genotype concordance results from Picard CrosscheckFingerprints
#' for the samples in [fomo_example_sample_table]. The table contains one row
#' for each unordered pair of distinct samples.
#'
#' @format A tibble with 153 rows and 3 columns:
#' \describe{
#'   \item{sampleA}{Character. Identifier of the first sample in the pair.}
#'   \item{sampleB}{Character. Identifier of the second sample in the pair.}
#'   \item{LOD_SCORE}{Numeric. Log-odds score measuring the evidence that the
#'     two samples share the same genotype rather than having different
#'     genotypes. Higher values provide greater support for a genotype match.}
#' }
#' @details Both sample identifier columns refer to the `Sample_ID` column of
#'   [fomo_example_sample_table]. In the MSC19B example vignette, pairs with
#'   `LOD_SCORE` strictly greater than 14.6 are classified as genotype matches.
#' @source Picard CrosscheckFingerprints results for a subset of the Mount Sinai
#'   COVID-19 Biobank (MSC19B).
#' @seealso [fomo_example_sample_table], [MislabelSolver()], [solveEnsemble()]
"fomo_example_crosscheck_table"
