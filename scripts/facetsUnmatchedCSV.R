# facetsUnmatchedCSV.R -- check the list of tumors whose normal is from
# another person and write it in the format Tempo reads with
# --facetsUnmatched. Run by bin/runTempoWESCohort.sh
# (--facets-unmatched=LIST).
#
#   Rscript facetsUnmatchedCSV.R LIST PAIRING.tsv OUT.csv
#
# LIST         "all" for every pair of the pairing file, or a CSV with
#              the header SAMPLE or SAMPLE,HET_THRESH. SAMPLE is the
#              tumor id (TUMOR_ID of the pairing file). HET_THRESH is the
#              FACETS het SNP threshold of that pair; empty or no column
#              gives the default below.
# PAIRING.tsv  Tempo pairing file of the run (NORMAL_ID, TUMOR_ID)
# OUT.csv      TUMOR_ID,NORMAL_ID,HET_THRESH
#
# For a listed pair FACETS calls heterozygous SNPs from the tumor (facets
# unmatched mode): a SNP is het if its tumor allele fraction is between
# HET_THRESH and 1 - HET_THRESH and its tumor depth is at least 50.
#
# Errors go to stderr with exit status 1.

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
})

# facets' own default in unmatched mode is 0.10. 0.05 kept more LOH SNPs
# in pure tumors in the benchmark behind docs/methods.md.
default_het_thresh <- "0.05"

argv <- commandArgs(trailingOnly = TRUE)

if (length(argv) != 3) {
  message("usage: facetsUnmatchedCSV.R LIST|all PAIRING.tsv OUT.csv")
  quit(status = 1)
}

list_arg <- argv[1]
pairing_file <- argv[2]
out_file <- argv[3]

fail <- function(...) {
  message("ERROR: ", str_c(...))
  quit(status = 1)
}

pairing <- read_tsv(pairing_file, col_types = cols(.default = "c"), show_col_types = FALSE)

if (list_arg == "all") {
  unmatched <- pairing |>
    transmute(TUMOR_ID, NORMAL_ID, HET_THRESH = default_het_thresh)
} else {
  if (!file.exists(list_arg)) {
    fail("--facets-unmatched: no file ", list_arg, " (give a CSV or 'all')")
  }

  list_csv <- read_csv(list_arg, col_types = cols(.default = "c"), show_col_types = FALSE)

  if (
    !identical(names(list_csv), "SAMPLE") &&
      !identical(names(list_csv), c("SAMPLE", "HET_THRESH"))
  ) {
    fail(
      list_arg, ": header must be SAMPLE or SAMPLE,HET_THRESH; found ",
      str_c(names(list_csv), collapse = ",")
    )
  }
  if (nrow(list_csv) == 0) {
    fail(list_arg, ": no rows")
  }
  if (!"HET_THRESH" %in% names(list_csv)) {
    list_csv <- list_csv |> mutate(HET_THRESH = NA_character_)
  }

  list_csv <- list_csv |>
    mutate(
      across(everything(), str_trim),
      HET_THRESH = if_else(is.na(HET_THRESH) | HET_THRESH == "", default_het_thresh, HET_THRESH),
      het_thresh = suppressWarnings(as.numeric(HET_THRESH))
    )

  empty_sample <- list_csv |> filter(is.na(SAMPLE) | SAMPLE == "")
  if (nrow(empty_sample) > 0) {
    fail(list_arg, ": ", nrow(empty_sample), " row(s) with an empty SAMPLE")
  }

  bad_thresh <- list_csv |>
    filter(is.na(het_thresh) | het_thresh <= 0 | het_thresh >= 0.5)
  if (nrow(bad_thresh) > 0) {
    fail(
      list_arg, ": HET_THRESH must be a number above 0 and below 0.5; bad for: ",
      str_c(bad_thresh$SAMPLE, collapse = ", ")
    )
  }

  # facets replaces 0.25 by 0.10 in unmatched mode without a message
  replaced_thresh <- list_csv |> filter(het_thresh == 0.25)
  if (nrow(replaced_thresh) > 0) {
    fail(
      list_arg, ": HET_THRESH 0.25 is replaced by 0.10 inside facets; give 0.10 or another value for: ",
      str_c(replaced_thresh$SAMPLE, collapse = ", ")
    )
  }

  duplicated_samples <- list_csv |>
    count(SAMPLE) |>
    filter(n > 1) |>
    pull(SAMPLE)
  if (length(duplicated_samples) > 0) {
    fail(list_arg, ": SAMPLE listed more than once: ", str_c(duplicated_samples, collapse = ", "))
  }

  # A tumor in more than one pair cannot be named by its id alone
  tumor_pairs <- pairing |>
    count(TUMOR_ID, name = "n_pairs")

  list_pairs <- list_csv |>
    left_join(tumor_pairs, by = join_by(SAMPLE == TUMOR_ID))

  not_in_pairing <- list_pairs |>
    filter(is.na(n_pairs)) |>
    pull(SAMPLE)
  if (length(not_in_pairing) > 0) {
    fail("not a TUMOR_ID in ", pairing_file, ": ", str_c(not_in_pairing, collapse = ", "))
  }

  multi_pair <- list_pairs |>
    filter(n_pairs > 1) |>
    pull(SAMPLE)
  if (length(multi_pair) > 0) {
    fail("tumor in more than one pair; not supported: ", str_c(multi_pair, collapse = ", "))
  }

  unmatched <- list_csv |>
    inner_join(pairing, by = join_by(SAMPLE == TUMOR_ID)) |>
    select(TUMOR_ID = SAMPLE, NORMAL_ID, HET_THRESH)
}

unmatched |>
  arrange(TUMOR_ID, NORMAL_ID) |>
  write_csv(out_file)

message(
  "FACETS unmatched normal: ", nrow(unmatched), " of ", nrow(pairing), " pair(s)"
)
