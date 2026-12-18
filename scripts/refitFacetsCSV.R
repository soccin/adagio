# refitFacetsCSV.R -- check a manual dipLogR CSV and merge it into the
# project's list of manual dipLogR values. Run by bin/refitFacets.sh.
#
#   Rscript refitFacetsCSV.R NEW.csv PAIRING.tsv CURRENT.csv OUT.csv [FITS.csv]
#
# NEW.csv      User file, header SAMPLE,DIPLOGR. SAMPLE is the tumor id
#              (TUMOR_ID of the pairing file); DIPLOGR is a number.
# PAIRING.tsv  Tempo pairing file of the run (NORMAL_ID, TUMOR_ID)
# CURRENT.csv  The project's current list (TUMOR_ID,NORMAL_ID,DIPLOGR);
#              need not exist
# OUT.csv      Merged list, TUMOR_ID,NORMAL_ID,DIPLOGR, the format Tempo
#              reads with --facetsDipLogR. A pair in NEW.csv replaces the
#              same pair in CURRENT.csv; every other pair is kept, so a
#              later refit does not put earlier pairs back on their
#              default fits.
# FITS.csv     Every completed refit fit of the same run, in order
#              (TUMOR_ID,NORMAL_ID,DIPLOGR), kept by bin/refitFacets.sh in
#              the run's WORKDIR. A pair may not go back to one of its
#              earlier values other than its last: Nextflow would take
#              that fit from its cache and not publish it again, so out/
#              would keep the last fit (#30).
#
# Prints the pairs of NEW.csv as TUMOR_ID__NORMAL_ID, one per line, on
# stdout (bin/refitFacets.sh archives their current fits). Errors go to
# stderr with exit status 1.

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(fs)
})

argv <- commandArgs(trailingOnly = TRUE)

if (!length(argv) %in% c(4, 5)) {
  message("usage: refitFacetsCSV.R NEW.csv PAIRING.tsv CURRENT.csv OUT.csv [FITS.csv]")
  quit(status = 1)
}

new_file <- argv[1]
pairing_file <- argv[2]
current_file <- argv[3]
out_file <- argv[4]
fits_file <- argv[5]

fail <- function(...) {
  message("ERROR: ", str_c(...))
  quit(status = 1)
}

new_csv <- read_csv(new_file, col_types = cols(.default = "c"), show_col_types = FALSE)

if (!identical(names(new_csv), c("SAMPLE", "DIPLOGR"))) {
  fail(new_file, ": header must be SAMPLE,DIPLOGR; found ", str_c(names(new_csv), collapse = ","))
}
if (nrow(new_csv) == 0) {
  fail(new_file, ": no rows")
}

new_csv <- new_csv |>
  mutate(across(everything(), str_trim))

bad_values <- new_csv |>
  filter(is.na(SAMPLE) | SAMPLE == "" | is.na(suppressWarnings(as.numeric(DIPLOGR))))
if (nrow(bad_values) > 0) {
  fail(
    new_file, ": empty SAMPLE or DIPLOGR that is not a number in rows for: ",
    str_c(coalesce(bad_values$SAMPLE, "<empty>"), collapse = ", ")
  )
}

duplicated_samples <- new_csv |>
  count(SAMPLE) |>
  filter(n > 1) |>
  pull(SAMPLE)
if (length(duplicated_samples) > 0) {
  fail(new_file, ": SAMPLE listed more than once: ", str_c(duplicated_samples, collapse = ", "))
}

pairing <- read_tsv(pairing_file, col_types = cols(.default = "c"), show_col_types = FALSE)

# A tumor in more than one pair cannot be named by its id alone
tumor_pairs <- pairing |>
  count(TUMOR_ID, name = "n_pairs")

new_pairs <- new_csv |>
  left_join(tumor_pairs, by = join_by(SAMPLE == TUMOR_ID))

not_in_pairing <- new_pairs |>
  filter(is.na(n_pairs)) |>
  pull(SAMPLE)
if (length(not_in_pairing) > 0) {
  fail("not a TUMOR_ID in ", pairing_file, ": ", str_c(not_in_pairing, collapse = ", "))
}

multi_pair <- new_pairs |>
  filter(n_pairs > 1) |>
  pull(SAMPLE)
if (length(multi_pair) > 0) {
  fail("tumor in more than one pair; not supported: ", str_c(multi_pair, collapse = ", "))
}

new_pairs <- new_csv |>
  inner_join(pairing, by = join_by(SAMPLE == TUMOR_ID)) |>
  select(TUMOR_ID = SAMPLE, NORMAL_ID, DIPLOGR)

current <- if (file_exists(current_file)) {
  read_csv(current_file, col_types = cols(.default = "c"), show_col_types = FALSE)
} else {
  tibble(TUMOR_ID = character(), NORMAL_ID = character(), DIPLOGR = character())
}

# A pair that goes back to one of its earlier fitted values of this run
# other than its last. Its last fit is the one in out/, so asking for it
# again is a cache hit with nothing to publish, and is allowed. Values
# are compared as numbers, so 0.1 and 0.10 count as the same.
fits <- if (!is.na(fits_file) && file_exists(fits_file)) {
  read_csv(fits_file, col_types = cols(.default = "c"), show_col_types = FALSE)
} else {
  tibble(TUMOR_ID = character(), NORMAL_ID = character(), DIPLOGR = character())
}
fits <- fits |>
  mutate(FITTED = as.numeric(DIPLOGR)) |>
  group_by(TUMOR_ID, NORMAL_ID) |>
  mutate(LAST = last(FITTED)) |>
  ungroup()

reverted <- new_pairs |>
  mutate(VALUE = as.numeric(DIPLOGR)) |>
  semi_join(fits, by = join_by(TUMOR_ID, NORMAL_ID, VALUE == FITTED)) |>
  anti_join(fits, by = join_by(TUMOR_ID, NORMAL_ID, VALUE == LAST))

if (nrow(reverted) > 0) {
  fail(
    "these pairs go back to a dipLogR they were fit with earlier in this run: ",
    str_c(str_glue("{reverted$TUMOR_ID} ({reverted$DIPLOGR})"), collapse = ", "),
    ". Nextflow would reuse that cached fit without publishing it, so out/ would keep",
    " the last fit (#30). Use a slightly different value (for example add 0.001)."
  )
}

merged <- current |>
  anti_join(new_pairs, by = join_by(TUMOR_ID, NORMAL_ID)) |>
  bind_rows(new_pairs) |>
  arrange(TUMOR_ID, NORMAL_ID)

write_csv(merged, out_file)

message(
  "Manual dipLogR: ", nrow(new_pairs), " pair(s) set now, ",
  nrow(merged), " pair(s) in total"
)

cat(str_c(new_pairs$TUMOR_ID, "__", new_pairs$NORMAL_ID), sep = "\n")
