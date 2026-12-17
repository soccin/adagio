# FACETS sample and focal-segment rules
# =====================================
# The only definition of the two rules every report applies to FACETS
# results. Sourced by report01.R, qcReport01.R, reportFacets01.R and
# reportAll.R. Do not restate the thresholds in a report script; call the
# functions below. The thresholds are locked, so assigning to them in a
# report script is an error.
#
# A change here changes the content of all four reports. When changing a
# threshold:
#   - run test_facets_rules.R
#   - bump the output versions in reportFacets01.R, reportAll.R and
#     report01.R, and the file names quoted in docs/output.md,
#     docs/output_WGS.md, docs/METHODS_CNV_GENES.md and
#     docs/DESCRIPTION_FOCAL_GENES.md;
#     then rerun docs/MAKE_DOCS.sh
#   - update the numbers quoted in docs/DESCRIPTION_ALL_REPORT.md,
#     docs/DESCRIPTION_FOCAL_GENES.md and docs/METHODS_CNV_GENES.md
#   - these outputs have no version in their names and are overwritten on
#     a rerun: facetsFailedSamples (qcReport01.R) and
#     post/plots/facets/*_facets_{purity,hisens}.seg (reportFacets01.R)

# Remove bindings locked by an earlier source() of this file
rm(list = intersect(c("max_abs_diplogr", "max_focal_seg_length"), ls()))

max_abs_diplogr <- 0.5       # sample gate on |dipLogR| when facets_qc is FALSE
max_focal_seg_length <- 1e6  # a segment this long (bp) or shorter is focal

lockBinding("max_abs_diplogr", environment())
lockBinding("max_focal_seg_length", environment())

#' Does a sample pass the FACETS sample rule?
#'
#' A sample passes if it was refit with a manual dipLogR, or facets_qc is
#' TRUE, or |dipLogR| is below max_abs_diplogr. A manual dipLogR was set
#' by an analyst who reviewed the fit, so it overrides the QC flags. A
#' missing value never passes a sample: a missing dipLogR does not rescue
#' a QC failure, and a missing facets_qc counts as a QC failure.
#'
#' @param facets_qc Logical vector, the facets_qc column of *.facets_qc.txt
#' @param dipLogR Numeric vector, the dipLogR column of the same file
#' @param manual_dipLogR Logical vector, TRUE for a pair refit with a
#'   manual dipLogR (see read_manual_diplogr)
#' @return Logical vector, never NA
facets_sample_pass <- function(facets_qc, dipLogR, manual_dipLogR = FALSE) {
  dplyr::coalesce(manual_dipLogR, FALSE) |
    dplyr::coalesce(facets_qc, FALSE) |
    dplyr::coalesce(abs(dipLogR) < max_abs_diplogr, FALSE)
}

#' Pairs of one of the project's FACETS pair lists
#'
#' The lists are CSV files in out/<PID>/runlog with three columns,
#' TUMOR_ID, NORMAL_ID and one value. read_manual_diplogr() and
#' read_unmatched_normal() name the file; this reads it.
#'
#' @param csv_name File name of the list, e.g. "facets_dipLogR.csv"
#' @param out_dir The Tempo output folder of the project
#' @return Character vector of tumor_sample_id values ("<T>__<N>");
#'   empty if the project has no such list
read_facets_pair_list <- function(csv_name, out_dir = "out") {
  csv_file <- fs::dir_ls(
    out_dir, recurse = 2,
    regexp = stringr::str_glue("/runlog/{stringr::str_escape(csv_name)}$")
  )
  if (length(csv_file) == 0) {
    return(character(0))
  }
  readr::read_csv(csv_file, col_types = "ccc", show_col_types = FALSE) |>
    dplyr::mutate(tumor_sample_id = stringr::str_c(TUMOR_ID, "__", NORMAL_ID)) |>
    dplyr::pull(tumor_sample_id)
}

#' Pairs refit with a manual dipLogR
#'
#' bin/refitFacets.sh keeps every manual dipLogR of the project in
#' out/<PID>/runlog/facets_dipLogR.csv (TUMOR_ID,NORMAL_ID,DIPLOGR) and
#' passes it to Tempo as --facetsDipLogR.
#'
#' @param out_dir The Tempo output folder of the project
#' @return Character vector of tumor_sample_id values ("<T>__<N>");
#'   empty if no pair has a manual dipLogR
read_manual_diplogr <- function(out_dir = "out") {
  read_facets_pair_list("facets_dipLogR.csv", out_dir)
}

#' Pairs listed as having a normal from another person
#'
#' bin/runTempoWESCohort.sh (--facets-unmatched) writes them to
#' out/<PID>/runlog/facets_unmatched.csv (TUMOR_ID,NORMAL_ID,HET_THRESH)
#' and passes the file to Tempo as --facetsUnmatched. For these pairs
#' FACETS called heterozygous SNPs from the tumor. This is a label for
#' the reports; it is not part of the sample rule. It is the analyst's
#' list: a pair that is not listed can still have a normal from another
#' person (scripts/checkFacetsNormals.R compares the list with Conpair).
#'
#' @param out_dir The Tempo output folder of the project
#' @return Character vector of tumor_sample_id values ("<T>__<N>");
#'   empty if no pair is listed
read_unmatched_normal <- function(out_dir = "out") {
  read_facets_pair_list("facets_unmatched.csv", out_dir)
}

#' Is a copy number segment focal?
#'
#' @param seg_length Segment length in bp (seg_end - seg_start), the
#'   seg_length column of cna_genelevel.txt
#' @return Logical vector, never NA; a missing length is not focal
is_focal_seg <- function(seg_length) {
  dplyr::coalesce(seg_length <= max_focal_seg_length, FALSE)
}
