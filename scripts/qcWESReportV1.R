#
# qcWESReportV1.R
#
# WES QC report against the QC background database (scripts/qcdb). Each
# metric is a panel with the background as one box per type (tumors,
# normals, or pairs) and this project's samples as points over the box
# of their type. Exomes only: it reads the Picard HsMetrics. Writes
# two PDFs and an Excel file to post/qc, and the full PDF to
# out/<ID>/post/qc:
#
#   Proj_<no>_qcWESRpt_v1_full.pdf
#       internal R&D report, not delivered (bin/deliver.sh excludes it):
#       the metrics in rsrc/fullMetrics.txt, the concordance and sex
#       page, then any other metric with a FAIL
#   Proj_<no>_qcWESRpt_v1_summary.pdf
#       (A) the metrics in rsrc/keyMetrics.txt, the concordance and sex
#       page, (B) every other metric with a FAIL, then a table of every
#       FAIL and WARN and a glossary (rsrc/qc_glossary.R)
#   Proj_<no>_qcWESRpt_v1_flagged.xlsx
#       the same table, with metric IDs and unformatted numbers
#   Proj_<no>_qcWESRpt_v1_samples.pdf
#       one landscape legal page per tumor/normal pair, modeled on
#       Hartwig's QSee report (rsrc/qc_pair_*.R): a table of QC metrics
#       with the background, target coverage, insert size, GC bias,
#       duplicate frequency, and the tumor's genes most likely to miss a
#       variant. Then a table of every flag of each pair, and a legend
#       and glossary. Its flags are this report's.
#   Proj_<no>_qcWESRpt_v1_design.pdf
#       with -d (design mode), instead of the samples PDF: only the pair
#       pages, each element in a purple box with an ID, for layout work
#   Proj_<no>_qcWESRpt_v1_design_boxes.xlsx
#       with -d: the position and size (in) of every box on every page
#
# Each run first removes the summary, full, samples and flagged files of
# an earlier run (not in design mode), so a report that is not made this
# time is not delivered from an earlier run.
#
# The concordance and sex page holds the Conpair panels (concordance,
# contamination), ChrY against ChrX (Alfred) for the background and the
# project, and a table with one row per pair: the sex called from the
# normal, the sex reported in meta/*_metadata_samples.csv (when there),
# the tumor checked against its normal, and the Conpair concordance
# (rules in rsrc/qc_sex.R).
#
# A type after a name in keyMetrics.txt (e.g. Tumor for 100X, Normal for
# 20X) limits that metric to the type in the summary report: its panel
# shows only that type, and the other type's flags are dropped from the
# scan and the table. The full report shows every type.
#
# A sample is WARN in a metric when it is more than 1.5 IQR past the
# box of the background of its type on the bad side of the metric, and
# FAIL more than 3 IQR past it (Tukey's fences; quartiles on a log-odds
# scale for percentages; rsrc/metricInfo.tsv: low, high or both; both
# when not listed; see rsrc/qc_metric_info.R). The whiskers of the
# background boxes end at the last values inside the WARN fences.
# Flagged samples get a dark yellow (WARN) or dark red (FAIL) ring and a
# label; short vertical lines in the same colors mark the limits on the
# bad side. The Conpair metrics have fixed
# limits instead (FIXED_LIMITS in rsrc/qc_metric_info.R): contamination
# WARN from 2%, FAIL from 5%; tumor/normal concordance FAIL below 95%.
#
# The scan for (B) covers the metrics in rsrc/scanMetrics.txt (Picard,
# ALFRED_DUPLICATEFRACTION, FASTP_AFTER_Q30_RATE and Conpair), minus the
# patterns in rsrc/anomalyExclude.txt, the repeats in
# rsrc/redundantMetrics.txt, the "% Target Bases at NX" metrics that are
# not key metrics, and metrics with no spread in the background. Its
# panels are 30% taller than the others. Pages hold 4 panels (3 on the
# scan pages).
#
# The background is only the samples of the project's sequencer
# technology (NovaSeq 6000 or NovaSeq X, from the instrument ID in the
# fastp file names; qcdb/rsrc/qcdb_seq_tech.R), and only the pairs whose
# tumor and normal both are. Many metrics differ between technologies.
# The project's own samples are left out of the background when the
# database has them, so no sample is compared with itself.
#
# Outcomes. bin/doPost.sh runs this script for exomes and stops on an
# error; bin/deliver.sh will not deliver a project whose doPost.sh
# failed.
#   - One sequencer technology with a background: every output above.
#   - Pairs on NovaSeq X and pairs on NovaSeq 6000: the samples PDF
#     only, each pair against the background of its own technology
#     (named in the page header). No summary, full or flagged file: they
#     compare every sample with one background.
#   - WARNING, no report, exit 0: no QC background for the target; every
#     sample on a sequencer of unknown technology; or no background
#     tumors or normals of the project's technology.
#   - FATAL, exit 1, the project cannot be delivered as it is: a sample
#     with no fastp files (its sequencer cannot be told); a sample
#     with lanes from more than one technology; a pair whose tumor and
#     normal are on different technologies; samples of unknown
#     technology in a project with known ones; or a sample without its
#     Picard outputs in out/<ID>/post/qc (not the post/qc above, where
#     this report goes). The message lists the samples or pairs.
#
# Run from the project folder (the one that holds out/) after
# scripts/picardqc/doPicardQC.sh (uncapped HsMetrics and
# AlignmentSummaryMetrics; the WES run script runs it and waits).
#

usage <- function() {
    cat("
Usage: Rscript qcWESReportV1.R [options]

WES QC report: project samples against the QC background database.

Options:
  --qcdb=FILE     QC database .rds (default: newest for the assay in
                  assets/qcdb/qcdb_index.tsv)
  --version=V     QC database version (yymmdd) from the index
  --cores=N       parallel workers (default: SLURM_CPUS_PER_TASK or 1)
  --pairs=no      skip the per-pair pages
  --genes=DIR     gene resources for the per-pair pages (default:
                  QC_GENES_DIR in rsrc/qc_pair_data.R; see
                  scripts/qcgenes/README.md)
  -d, --design    design mode, for layout work: a purple box and an
                  ID on every element of the per-pair pages; writes
                  only those pages, to Proj_<no>_qcWESRpt_v1_design.pdf,
                  and the size and position of every box (inches) to
                  Proj_<no>_qcWESRpt_v1_design_boxes.xlsx
  -h, --help      show this help
")
}

args <- commandArgs(trailingOnly = TRUE)
if (any(args %in% c("-h", "--help"))) {
    usage()
    quit(status = 0)
}
design <- any(args %in% c("-d", "--design"))
args <- args[!args %in% c("-d", "--design")]

bad <- args[!grepl("^--[A-Za-z-]+=", args)]
if (length(bad) > 0) {
    usage()
    stop("Unknown argument(s): ", paste(bad, collapse = " "), call. = FALSE)
}
opt <- as.list(setNames(sub("^--[A-Za-z-]+=", "", args), sub("^--([A-Za-z-]+)=.*", "\\1", args)))

suppressPackageStartupMessages({
    library(tidyverse)
    library(glue)
})

SDIR <- get_script_dir()
ADAGIO <- normalizePath(file.path(SDIR, ".."))
source(file.path(SDIR, "qcdb", "rsrc", "qcdb_readers.R"))
source(file.path(SDIR, "qcdb", "rsrc", "qcdb_index.R"))
source(file.path(SDIR, "qcdb", "rsrc", "qcdb_project_metrics.R"))
source(file.path(SDIR, "qcdb", "rsrc", "qcdb_seq_tech.R"))
source(file.path(SDIR, "rsrc", "read_pairing.R"))
source(file.path(SDIR, "rsrc", "qc_metric_info.R"))
source(file.path(SDIR, "rsrc", "qc_plots.R"))
source(file.path(SDIR, "rsrc", "xlsx_report.R"))
source(file.path(SDIR, "rsrc", "qc_sex.R"))
source(file.path(SDIR, "rsrc", "qc_glossary.R"))
source(file.path(SDIR, "rsrc", "qc_pair_data.R"))
source(file.path(SDIR, "rsrc", "qc_pair_page.R"))
source(file.path(SDIR, "rsrc", "qc_pair_glossary.R"))

nCores <- as.integer(opt$cores %||% Sys.getenv("SLURM_CPUS_PER_TASK", "1"))

# Tempo TARGET (mapping file) to QC database assay label
TARGET_TO_ASSAY <- c(idt_v2 = "WES_IDT_v2")

#
# Locate the run; exomes only
#
outDir <- fs::dir_ls("out", type = "directory") |>
    str_subset("/metrics$", negate = TRUE)
if (len(outDir) != 1) stop("Cannot pick a project folder under ./out", call. = FALSE)
projectId <- basename(outDir)
projNo <- if (str_detect(projectId, "^Proj_")) projectId else str_c("Proj_", projectId)

rDir <- "post/qc"
xlsxFile <- file.path(rDir, glue("{projNo}_qcWESRpt_v1_flagged.xlsx"))
summaryFile <- file.path(rDir, glue("{projNo}_qcWESRpt_v1_summary.pdf"))
# Internal R&D report: next to the Picard files, outside post/;
# bin/deliver.sh leaves it out of the tempo copy of out/
fullPdf <- file.path(outDir, "post", "qc", glue("{projNo}_qcWESRpt_v1_full.pdf"))
samplesPdf <- file.path(rDir, glue("{projNo}_qcWESRpt_v1_samples.pdf"))

# The outputs of an earlier run go first, so a report that is not made
# this time (no background, or mixed technologies) is not delivered
# from an earlier run. Design mode writes only its own files.
if (!design) {
    stale <- c(summaryFile, fullPdf, samplesPdf, xlsxFile)
    stale <- stale[fs::file_exists(stale)]
    if (len(stale) > 0) {
        message(glue("Removing the outputs of an earlier run: {str_c(basename(stale), collapse = ', ')}"))
        fs::file_delete(stale)
    }
}

# No report for this project, and not an error: the reason as a
# WARNING, then exit 0
skip_report <- function(reason) {
    message(glue("WARNING: {reason}"))
    message(glue("WARNING: no QC report written for {projectId} (qcWESReportV1.R)"))
    # qcReport01.R makes no PDF for exomes, so this is the only QC PDF
    message(glue("WARNING: no QC background for {projectId}: the delivery will have NO QC PDF ",
                 "(no concordance, contamination or coverage report)"))
    quit(save = "no", status = 0)
}

# The project cannot be delivered as it is: stop with the problem
fatal_report <- function(lines) {
    stop(str_c(c("", glue("FATAL: {projectId} cannot be delivered as it is."), lines, ""), collapse = "\n"),
         call. = FALSE)
}

cmdLog <- read_lines(file.path(outDir, "runlog", "cmd.sh.log"))
assayType <- cmdLog |>
    str_subset("^ASSAY_TYPE:") |>
    str_remove("^ASSAY_TYPE:\\s*")
if (!identical(assayType, "exome")) {
    stop(glue("qcWESReportV1.R is for exomes only; ASSAY_TYPE is {str_c(assayType, collapse = ',')}"), call. = FALSE)
}

mappingFile <- cmdLog |>
    str_c(collapse = " ") |>
    str_extract("--mapping[= ]+(\\S+)", group = 1)
mappingCopy <- file.path(outDir, "runlog", basename(mappingFile))
if (fs::file_exists(mappingCopy)) mappingFile <- mappingCopy
targets <- read_tsv(mappingFile, show_col_types = FALSE, progress = FALSE) |>
    distinct(TARGET) |>
    pull(TARGET)
if (len(targets) != 1) stop(glue("More than one TARGET in {mappingFile}: {str_c(targets, collapse = ', ')}"), call. = FALSE)
if (!targets %in% names(TARGET_TO_ASSAY)) {
    skip_report(glue("no QC background database for target {targets} ",
                     "(only {str_c(names(TARGET_TO_ASSAY), collapse = ', ')})"))
}
assay <- unname(TARGET_TO_ASSAY[targets])

qcdbFile <- find_qcdb(ADAGIO, assay, opt$version, opt$qcdb)
message(glue("Project: {projectId}\nQC database: {qcdbFile}"))
qcdb <- readRDS(qcdbFile)
meta <- qcdb$meta

#
# Project metrics, computed as the database computes them
#
pairing <- read_pairing("out") |>
    mutate(PAIR = str_c(TUMOR_ID, "__", NORMAL_ID))
sampleMap <- bind_rows(
    pairing |> transmute(SAMPLE = TUMOR_ID, TYPE = "Tumor", PAIR),
    pairing |> transmute(SAMPLE = NORMAL_ID, TYPE = "Normal", PAIR)
)

# Every sample needs both Picard outputs of scripts/picardqc/doPicardQC.sh;
# a missing file would leave the sample's HsMetrics or ASM metrics empty
missingPicard <- sampleMap |>
    distinct(SAMPLE) |>
    reframe(FILE = file.path(outDir, "post", "qc", str_c(SAMPLE, c(".hs_metrics.txt", ".asm.txt"))), .by = SAMPLE) |>
    filter(!fs::file_exists(FILE))
if (nrow(missingPicard) > 0) {
    fatal_report(c(
        "Samples without their Picard QC outputs:",
        str_c("  ", missingPicard$FILE),
        "Run scripts/picardqc/doPicardQC.sh -w from the project folder, then doPost.sh again."
    ))
}

# A page that is a function is built with the device open (the glossary
# measures its text). Cairo, not pdf(): pdf() maps "-" to a minus sign
# in every encoding, so IDs copied from the PDF would not match.
# after: a function called with the page number once each page is
# drawn; its results are returned as a list.
write_pdf <- function(pages, file, width = 8.5, height = 11, after = NULL) {
    fs::dir_create(dirname(file))
    cairo_pdf(file, width = width, height = height, onefile = TRUE)
    out <- imap(pages, \(p, i) {
        print(if (is.function(p)) p() else p)
        if (!is.null(after)) after(i)
    })
    invisible(dev.off())
    message(glue("Wrote {file} ({len(pages)} pages)"))
    invisible(out)
}

#
# Sequencer technology of each project sample (qcdb/rsrc/qcdb_seq_tech.R).
# FATAL: a sample with no fastp files (a WES run always has them), a
# sample with lanes from more than one technology, a pair whose tumor
# and normal differ, samples of unknown technology among known ones.
# WARNING and no report: every sample of unknown technology.
#
techTable <- sampleMap |>
    distinct(SAMPLE, TYPE) |>
    left_join(
        find_qc_files(file.path(outDir, "bams"), "\\.fastp\\.json$") |>
            fastp_lane_tags() |>
            sample_seq_tech(),
        by = "SAMPLE"
    ) |>
    mutate(
        NO_FASTP = is.na(INSTRUMENT),
        SEQ_TECH = coalesce(SEQ_TECH, "Unknown"),
        INSTRUMENT = coalesce(INSTRUMENT, "no fastp files")
    ) |>
    arrange(SEQ_TECH, TYPE, SAMPLE)
techCounts <- techTable |> count(SEQ_TECH, sort = TRUE)
techSummary <- str_c(glue("{techCounts$SEQ_TECH}: {techCounts$n} samples"), collapse = "; ")
message(glue("Sequencer technology: {techSummary}"))

techOf <- deframe(techTable |> select(SAMPLE, SEQ_TECH))
knownTechs <- setdiff(unique(techTable$SEQ_TECH), c("Unknown", "Mixed"))
noFastp <- techTable |> filter(NO_FASTP)
mixedSamples <- techTable |> filter(SEQ_TECH == "Mixed")
crossPairs <- pairing |>
    mutate(T_TECH = techOf[TUMOR_ID], N_TECH = techOf[NORMAL_ID]) |>
    filter(T_TECH != N_TECH, T_TECH != "Mixed", N_TECH != "Mixed",
           !TUMOR_ID %in% noFastp$SAMPLE, !NORMAL_ID %in% noFastp$SAMPLE)
unknownSamples <- techTable |>
    filter(SEQ_TECH == "Unknown", !NO_FASTP, len(knownTechs) > 0,
           !SAMPLE %in% c(crossPairs$TUMOR_ID, crossPairs$NORMAL_ID))
techProblems <- c(
    if (nrow(noFastp) > 0) {
        c("Samples with no fastp files in out/*/bams (their sequencer cannot be told):",
          as.character(glue_data(noFastp, "  {SAMPLE} ({TYPE})")))
    },
    if (nrow(mixedSamples) > 0) {
        c("Samples with lanes from more than one sequencer technology (their metrics fit no background):",
          as.character(glue_data(mixedSamples, "  {SAMPLE} ({TYPE}): {INSTRUMENT}")))
    },
    if (nrow(crossPairs) > 0) {
        c("Pairs whose tumor and normal are on different sequencer technologies:",
          as.character(glue_data(crossPairs, "  {TUMOR_ID} ({T_TECH}) / {NORMAL_ID} ({N_TECH})")))
    },
    if (nrow(unknownSamples) > 0) {
        c(glue("Samples of unknown sequencer technology in a project with ",
               "{str_c(knownTechs, collapse = ' and ')} samples:"),
          as.character(glue_data(unknownSamples, "  {SAMPLE} ({TYPE}): {INSTRUMENT}")))
    }
)
if (len(techProblems) > 0) {
    fatal_report(c(
        techProblems,
        glue("Technology from the instrument ID in the fastp file names: {seq_tech_rules()}; other IDs: Unknown."),
        "Correct the samples or the pairing and rerun the pipeline."
    ))
}
if (len(knownTechs) == 0) {
    skip_report(glue("no QC background for these samples' sequencer technology (instruments: ",
                     "{str_c(unique(techTable$INSTRUMENT), collapse = ', ')}; known: {seq_tech_rules()})"))
}

# One technology: the full report. Two (each pair on one): the per-pair
# pages only, each pair against its own technology's background.
techs <- sort(knownTechs)
mixed <- len(techs) > 1
if (mixed) {
    message(glue("Pairs on {str_c(techs, collapse = ' and ')}: per-pair pages only, each against its own technology"))
}
# The project samples and pairs of each technology
techIds <- map(set_names(techs), \(t) {
    samples <- techTable |> filter(SEQ_TECH == t) |> pull(SAMPLE)
    c(samples, pairing |> filter(TUMOR_ID %in% samples) |> pull(PAIR))
})

#
# Background of each technology: its samples, less the project's own,
# and the pairs whose tumor and normal both are left
#
bgTech <- sample_seq_tech(qcdb$dist$fastp_lanes)
techBg <- map(set_names(techs), \(t) {
    bgSamples <- qcdb$samples |>
        distinct(SAMPLE, TYPE) |>
        semi_join(bgTech |> filter(SEQ_TECH == t), by = "SAMPLE")
    nSelf <- sum(bgSamples$SAMPLE %in% sampleMap$SAMPLE)
    bgSamples <- bgSamples |> filter(!SAMPLE %in% sampleMap$SAMPLE)
    bgPairs <- qcdb$pairs |>
        filter(TUMOR_ID %in% bgSamples$SAMPLE, NORMAL_ID %in% bgSamples$SAMPLE)
    b <- list(bgSamples = bgSamples, bgPairs = bgPairs, nSelf = nSelf,
              nTumor = sum(bgSamples$TYPE == "Tumor"), nNormal = sum(bgSamples$TYPE == "Normal"))
    selfText <- if (nSelf > 0) glue(", without the {nSelf} of this project") else ""
    message(glue("QC background, {t} only{selfText}: {b$nTumor} tumors, {b$nNormal} normals, ",
                 "{nrow(bgPairs)} pairs (of {n_distinct(qcdb$samples$SAMPLE)} samples, {nrow(qcdb$pairs)} pairs)"))
    b
})
noBg <- names(keep(techBg, \(b) b$nTumor == 0 || b$nNormal == 0))
if (len(noBg) > 0) {
    skip_report(glue("QC background version {meta$version} has no {str_c(noBg, collapse = ' or ')} tumors or normals"))
}

message("Reading project QC")
projSample <- project_sample_metrics(outDir, sampleMap, nCores = nCores)
projPair <- project_pair_metrics(outDir, pairing, nCores = nCores)

# Derived metrics (e.g. strand balance) replace their source metrics in
# both the project and the background (rsrc/qc_metric_info.R)
projLong <- bind_rows(
    projSample |>
        select(SAMPLE, TYPE, where(is.numeric)) |>
        pivot_longer(-c(SAMPLE, TYPE), names_to = "METRIC", values_to = "VALUE") |>
        mutate(LABEL = SAMPLE) |>
        add_derived_metrics(c("SAMPLE", "TYPE", "LABEL")),
    projPair |>
        select(SAMPLE = PAIR, LABEL = TUMOR_ID, where(is.numeric)) |>
        pivot_longer(-c(SAMPLE, LABEL), names_to = "METRIC", values_to = "VALUE") |>
        mutate(TYPE = "Pair")
)

# Metrics not used at all (rsrc/discardMetrics.txt), e.g. bait-based
# HsMetrics
discardRe <- read_metric_list(file.path(SDIR, "rsrc", "discardMetrics.txt")) |>
    str_c(collapse = "|")
projLong <- projLong |> filter(!str_detect(METRIC, regex(discardRe)))
techBg <- map(techBg, \(b) {
    b$bgLong <- bind_rows(
        qcdb$sample_metrics_long |>
            filter(SAMPLE %in% b$bgSamples$SAMPLE) |>
            select(SAMPLE, TYPE, METRIC, VALUE) |>
            add_derived_metrics(c("SAMPLE", "TYPE")) |>
            select(TYPE, METRIC, VALUE),
        qcdb$pair_metrics_long |>
            filter(PAIR %in% b$bgPairs$PAIR) |>
            select(TYPE, METRIC, VALUE)
    ) |>
        filter(is.finite(VALUE), !str_detect(METRIC, regex(discardRe)))
    b
})
# Every technology's background together: the metric list, units and
# display names
bgLong <- map(techBg, "bgLong") |> bind_rows()

#
# Units, display names and bad sides; background WARN and FAIL limits
# by type, per technology; flag level, percentile and ranking z of each
# project value against the background of its technology
#
info <- metric_info(bgLong, projLong, file.path(SDIR, "rsrc", "metricInfo.tsv"))
techBg <- map(techBg, \(b) {
    b$stats <- background_stats(b$bgLong, info)
    b$limLong <- limit_lines(b$stats)
    b
})
projLong <- techIds |>
    imap(\(ids, t) score_project(projLong |> filter(SAMPLE %in% ids), techBg[[t]]$stats)) |>
    bind_rows()

# One technology: its background is the report's background
if (!mixed) {
    seqTech <- techs
    bgSamples <- techBg[[1]]$bgSamples
    bgPairs <- techBg[[1]]$bgPairs
    nSelf <- techBg[[1]]$nSelf
    nBgTumor <- techBg[[1]]$nTumor
    nBgNormal <- techBg[[1]]$nNormal
    stats <- techBg[[1]]$stats
    limLong <- techBg[[1]]$limLong
}

check_metrics <- function(metrics, file) {
    unknown <- setdiff(metrics, bgLong$METRIC)
    if (len(unknown) > 0) {
        message(glue("WARNING: not in the QC database, skipped ({basename(file)}): {str_c(unknown, collapse = ', ')}"))
    }
    intersect(metrics, bgLong$METRIC)
}

fullFile <- file.path(SDIR, "rsrc", "fullMetrics.txt")
keyFile <- file.path(SDIR, "rsrc", "keyMetrics.txt")
fullMetrics <- read_metric_list(fullFile) |> check_metrics(fullFile)
keySpec <- read_typed_metric_list(keyFile)
keyMetrics <- keySpec$METRIC |> check_metrics(keyFile)

# Key metrics limited to one type: the (METRIC, TYPE) rows of the other
# types, left out of the key pages and the scan
keyDrop <- bgLong |>
    distinct(METRIC, TYPE) |>
    inner_join(keySpec |> filter(!is.na(TYPE)) |> rename(ONLY = TYPE), by = "METRIC") |>
    filter(TYPE != ONLY) |>
    select(METRIC, TYPE)
keyInfo <- info |>
    left_join(keySpec |> select(METRIC, ONLY = TYPE), by = "METRIC") |>
    mutate(LABEL = if_else(is.na(ONLY), LABEL, str_c(LABEL, " (", str_to_lower(ONLY), "s only)"))) |>
    select(-ONLY)

# The Conpair metrics are drawn on the concordance and sex page, not with
# the other key or full-report metrics
CONCORD_METRICS <- intersect(c("CONPAIR_CONCORDANCE", "CONPAIR_CONTAMINATION"), bgLong$METRIC)

#
# Scan for flagged samples (WARN or FAIL). Scanned: the metrics in
# rsrc/scanMetrics.txt (Picard, ALFRED_DUPLICATEFRACTION,
# FASTP_AFTER_Q30_RATE, Conpair), minus rsrc/anomalyExclude.txt, the
# repeats in rsrc/redundantMetrics.txt (see the notes there), and the
# "% Target Bases at NX" metrics other than the key ones (20X, 100X):
# the key pages already show coverage. Key metrics are always scanned,
# except for the types they are not limited to (normals at 100X, tumors
# at 20X).
#
matches_any <- function(x, file, extra = character()) {
    patterns <- c(read_metric_list(file), extra)
    if (len(patterns) == 0) return(rep(FALSE, len(x)))
    str_detect(x, regex(str_c(patterns, collapse = "|")))
}
scanned <- tibble(METRIC = unique(projLong$METRIC)) |>
    filter(
        METRIC %in% keyMetrics |
            (matches_any(METRIC, file.path(SDIR, "rsrc", "scanMetrics.txt")) &
                 !matches_any(METRIC, file.path(SDIR, "rsrc", "anomalyExclude.txt"), "^HSM_PCT_TARGET_BASES_\\d+X$") &
                 !matches_any(METRIC, file.path(SDIR, "rsrc", "redundantMetrics.txt")))
    ) |>
    pull(METRIC)
message(glue("Scanned metrics: {len(scanned)}"))
hits <- projLong |>
    filter(TYPE != "Pair" | METRIC == "CONPAIR_CONCORDANCE") |>
    anti_join(keyDrop, by = c("METRIC", "TYPE")) |>
    filter(IS_BAD, METRIC %in% scanned) |>
    arrange(LEVEL != "FAIL", desc(abs(Z)))
# Metrics with a FAIL get pages; a WARN alone is only in the table
failMetrics <- hits |>
    filter(LEVEL == "FAIL") |>
    summarize(MAX_ABS_Z = max(abs(Z)), .by = METRIC) |>
    arrange(desc(MAX_ABS_Z)) |>
    pull(METRIC)
scanMetrics <- setdiff(failMetrics, c(keyMetrics, CONCORD_METRICS))

nFail <- sum(hits$LEVEL == "FAIL")
nWarn <- sum(hits$LEVEL == "WARN")
message(glue("Flagged: {nFail} FAIL and {nWarn} WARN cases in {n_distinct(hits$METRIC)} metrics; ",
             "{len(failMetrics)} metrics with a FAIL"))
if (nrow(hits) > 0) {
    hits |>
        select(SAMPLE, TYPE, LEVEL, METRIC, VALUE, MEDIAN, LIMIT, PCTILE, Z) |>
        print(n = Inf, width = 200)
}

#
# Sex check (rsrc/qc_sex.R): the sex called from each pair's ChrX and
# ChrY (Alfred), the sex reported in meta/, and the concordance; one row
# per pair. Used by the per-pair pages and the summary.
#
projXY <- sex_xy(projSample)
reported <- read_reported_sex("meta")
concord <- projLong |>
    filter(METRIC == "CONPAIR_CONCORDANCE") |>
    select(PAIR = SAMPLE, CONCORDANCE = VALUE, CONCORD_LEVEL = LEVEL, SCALE_BY)
sexTbl <- sex_table(projXY, pairing, reported, concord)
message(glue("Sex: reported sex for {sum(!is.na(sexTbl$REPORTED))} of {nrow(sexTbl)} pairs; ",
             "{sum(sexTbl$STATUS != 'OK')} pairs with a problem"))
print(sexTbl, width = 200)

#
# Per-pair pages (rsrc/qc_pair_*.R): one landscape legal page per pair,
# with this report's flags, then a table of every flag of each pair, then
# a legend and glossary page with all the text the pair pages share.
# Each pair against the background of its technology; with two
# technologies, the pages are made per technology and put back in the
# order of the pairing.
#
if (!identical(opt$pairs, "no")) {
    message("Per-pair pages")
    genesRes <- read_gene_resources(opt$genes %||% QC_GENES_DIR, assay)
    projSamples <- unique(sampleMap$SAMPLE)
    # The project's duplicate histograms, GC-bias curves and
    # missed-variant likelihood, computed as the database computes them
    # (qcdb/rsrc/qcdb_project_metrics.R); the GC curves with the
    # database's GC table
    projDists <- project_sample_dists(outDir, projSamples, qcdb_target_gc(meta, ADAGIO), nCores)
    projMvlh <- project_gene_mvlh(outDir, mvlh_tumors(pairing, projSample, projPair, sexTbl), genesRes, nCores)
    pairDist <- pair_distributions(outDir, projSamples, nCores = nCores)
    sampleMeta <- read_sample_meta("meta")
    # The background's tables of each technology, as empty tables for a
    # database without them (versions before 261127); the missed-variant
    # likelihood of the background pairs' tumors
    bg_dist <- \(name, samples, empty = NULL) (qcdb$dist[[name]] %||% empty) |> filter(SAMPLE %in% samples)
    techDists <- map(techBg, \(b) {
        s <- b$bgSamples$SAMPLE
        list(
            bgCoverage = bg_dist("hsm_coverage", s),
            bgInsertSize = bg_dist("alfred_insert_size", s),
            bgDupHist = bg_dist("fastp_dup_hist", s, tibble(SAMPLE = character(), DUP_LEVEL = integer(),
                                                            N_SETS = numeric())),
            bgGcBias = bg_dist("target_gc_bias", s, tibble(SAMPLE = character(), GC_BIN = numeric(),
                                                           MEDIAN_NORM_COV = numeric())),
            bgMvlh = bg_dist("gene_mvlh", s, tibble(SAMPLE = character(), GENE = character(), MVLH = numeric())) |>
                filter(SAMPLE %in% b$bgPairs$TUMOR_ID)
        )
    })
    # One coverage and insert size axis on every page
    axisMax <- pair_axis_max(pairDist,
                             map(techDists, "bgCoverage") |> bind_rows(),
                             map(techDists, "bgInsertSize") |> bind_rows())
    techReports <- imap(techIds, \(ids, t) {
        d <- techDists[[t]]
        pair_report_pages(list(
            pairing = pairing |> filter(PAIR %in% ids),
            projLong = projLong |> filter(SAMPLE %in% ids),
            bgLong = techBg[[t]]$bgLong,
            bgSamples = techBg[[t]]$bgSamples,
            hits = hits |> filter(SAMPLE %in% ids),
            limLong = techBg[[t]]$limLong,
            info = info,
            scanned = scanned,
            keyDrop = keyDrop,
            pairDist = pairDist,
            dists = projDists,
            mvlh = projMvlh,
            bgCoverage = d$bgCoverage,
            bgInsertSize = d$bgInsertSize,
            bgDupHist = d$bgDupHist,
            bgGcBias = d$bgGcBias,
            bgMvlh = d$bgMvlh,
            qcdbVersion = meta$version,
            genes = genesRes,
            sexTbl = sexTbl,
            sampleMeta = sampleMeta,
            design = design,
            axisMax = axisMax,
            seqTech = if (mixed) t
        ))
    })
    # The pages in the order of the pairing
    pairPages <- imap(techIds, \(ids, t) set_names(techReports[[t]]$pages, pairing$PAIR[pairing$PAIR %in% ids])) |>
        unname() |>
        list_flatten()
    pairPages <- unname(pairPages[pairing$PAIR])
    pairFlagTable <- pair_flag_table(hits, pairing, info)

    mvlhGenes <- genesRes$genes |>
        filter(!is.na(CDS_BASES), CDS_BASES_IN_TARGETS >= MVLH_MIN_IN_TARGETS * CDS_BASES)
    nMvlh <- map_int(techDists, \(d) n_distinct(d$bgMvlh$SAMPLE))
    bgCounts <- imap_chr(techBg, \(b, t) glue("{b$nTumor} tumors, {b$nNormal} normals, {nrow(b$bgPairs)} pairs"))
    glossaryCtx <- list(
        assay = meta$assay, version = meta$version,
        background = if (mixed) {
            # Two lines: the counts of both do not fit after the rest
            str_c("each pair's own sequencer technology (in its header):\n",
                  str_c(glue("{names(bgCounts)} {bgCounts}"), collapse = "; "))
        } else {
            glue("{techs} only: {bgCounts}")
        },
        nSelf = sum(map_int(techBg, "nSelf")),
        nMvlh = if (mixed) str_c(glue("{nMvlh} {names(nMvlh)}"), collapse = " or ") else nMvlh[[1]],
        nOncokb = sum(mvlhGenes$ONCOKB),
        # Two technologies: no summary or flagged file to refer to
        xlsxName = if (!mixed) basename(xlsxFile),
        summaryName = if (!mixed) basename(summaryFile)
    )
    pairTableTitle <- glue("{projNo} pair QC: flagged metrics")
    pairTablePages <- if (nrow(pairFlagTable) == 0) {
        list(text_page(pairTableTitle, "No pair has a FAIL or WARN."))
    } else {
        table_pages(pairFlagTable, pairTableTitle,
                    "Every FAIL and WARN of each pair, by page: FAIL first, then the farthest from the background median.",
                    maxRows = PAIR_TABLE_ROWS)
    }
    pairGlossary <- glossary_page(
        pair_glossary_entries(glossaryCtx),
        pair_glossary_keys(),
        glue("{projNo} pair QC: legend and glossary"),
        pair_glossary_subtitle(glossaryCtx),
        dims = GLOSSARY_LANDSCAPE
    )
    if (design) {
        # The box of every element of every page (design_boxes), in inches
        boxes <- write_pdf(pairPages, file.path(rDir, glue("{projNo}_qcWESRpt_v1_design.pdf")),
                           width = PAIR_PAGE_WIDTH, height = PAIR_PAGE_HEIGHT,
                           after = \(i) design_boxes() |> mutate(PAGE = i, .before = 1)) |>
            bind_rows() |>
            left_join(pairing |> transmute(PAGE = row_number(), PAIR = str_c(TUMOR_ID, " / ", NORMAL_ID)),
                      by = "PAGE") |>
            transmute(Page = PAGE, Pair = PAIR, ID, Left = LEFT, Top = TOP, Right = RIGHT, Bottom = BOTTOM,
                      Width = WIDTH, Height = HEIGHT)
        boxFile <- file.path(rDir, glue("{projNo}_qcWESRpt_v1_design_boxes.xlsx"))
        openxlsx2::wb_workbook() |>
            add_report_sheet("Boxes (in)", boxes) |>
            openxlsx2::wb_add_filter(rows = 1, cols = seq_along(boxes)) |>
            openxlsx2::wb_set_bookview(
                x_window = XLSX_WINDOW$x, y_window = XLSX_WINDOW$y,
                window_width = XLSX_WINDOW$width, window_height = XLSX_WINDOW$height
            ) |>
            openxlsx2::wb_save(boxFile, overwrite = TRUE)
        message(glue("Wrote {boxFile} ({nrow(boxes)} rows)"))
    } else {
        write_pdf(c(pairPages, pairTablePages, list(pairGlossary)), samplesPdf,
                  width = PAIR_PAGE_WIDTH, height = PAIR_PAGE_HEIGHT)
    }
}

# Two technologies: the summary, full and flagged files compare every
# sample with one background, so they are not made
if (mixed) {
    message(glue("WARNING: {projectId} has pairs on {str_c(techs, collapse = ' and ')}: per-pair pages only, ",
                 "no summary, full or flagged file"))
    quit(save = "no", status = 0)
}

#
# Summary and full report pages
#
nProj <- n_distinct(sampleMap$SAMPLE)
selfNote <- case_when(
    nSelf == 0 ~ "",
    nSelf == nProj ~ ", left out of the background",
    .default = as.character(glue(", {nSelf} of them left out of the background"))
)
boxText <- str_c(
    glue("Boxes: QC background {meta$assay} version {meta$version}, {seqTech} samples only: {nBgTumor} tumors, ",
         "{nBgNormal} normals and {nrow(bgPairs)} pairs;"),
    glue("whiskers to the last value within {WARN_IQR} IQR of the box, outliers not shown. ",
         "Circles: the {nProj} samples of {projectId} ({seqTech}){selfNote}."),
    sep = "\n"
)
subtitle <- str_c(
    boxText,
    glue("Rings: dark yellow WARN, more than {WARN_IQR} IQR past the box of the background of the same type ",
         "on the bad side;"),
    glue("dark red FAIL, more than {FAIL_IQR} IQR past it (labeled, up to {N_LABEL} per panel, FAIL first)."),
    sep = "\n"
)
caption <- str_c(
    glue("Short vertical lines: the WARN ({WARN_IQR} IQR past the box, dark yellow) and FAIL ",
         "({FAIL_IQR} IQR, dark red) limits of the background of the same type"),
    glue("(tumor, normal or pair), on the bad side only. Quartiles and IQR on a log-odds scale for percentages."),
    sep = "\n"
)

#
# Sex check page (rsrc/qc_sex.R): ChrX and ChrY of the project (sexTbl,
# above) and of the background
#
bgXY <- qcdb$sample_metrics_long |>
    filter(SAMPLE %in% bgSamples$SAMPLE, METRIC %in% SEX_METRICS) |>
    select(SAMPLE, TYPE, METRIC, VALUE) |>
    pivot_wider(names_from = METRIC, values_from = VALUE) |>
    sex_xy()
sexDisplay <- sexTbl |>
    transmute(
        Tumor = TUMOR_ID,
        Normal = NORMAL_ID,
        Reported = coalesce(REPORTED, "-"),
        Called = CALL,
        `ChrX N` = sprintf("%.2f", XN),
        `ChrY N` = sprintf("%.3f", YN),
        `ChrX T` = sprintf("%.2f", XT),
        `ChrY T` = sprintf("%.3f", YT),
        Concordance = if_else(is.na(CONCORDANCE), "-",
                              str_c(sprintf("%.1f%%", 100 * CONCORDANCE / SCALE_BY), coalesce(str_c(" ", CONCORD_LEVEL), ""))),
        Status = STATUS
    )
sexLabels <- sexTbl |>
    filter(STATUS != "OK") |>
    select(TUMOR_ID, NORMAL_ID) |>
    unlist() |>
    head(2 * N_LABEL)
# The Conpair panels have fixed limits, not background percentiles
concordSubtitle <- str_c(
    boxText,
    "Rings: dark yellow WARN, dark red FAIL (labeled), by fixed limits, not the background:",
    glue("{fixed_limits_text()}."),
    sep = "\n"
)
concordCaption <- str_c(
    "Short vertical lines: the fixed WARN (dark yellow) and FAIL (dark red) limits.",
    "Sex table: N normal, T tumor; ChrX and ChrY reads, observed/expected (Alfred).",
    sep = "\n"
)
concord_section <- function(title) {
    concordance_pages(
        CONCORD_METRICS, info, bgLong, projLong, limLong,
        \(fillTypes) sex_plot(bgXY, projXY, sexLabels, fillTypes),
        sexDisplay, sex_rules_text(),
        title, concordSubtitle, concordCaption
    )
}

# Full report: the fixed list, the concordance and sex page, then the
# scan metrics with a FAIL that the list does not already show
fullPages <- c(
    qc_pages(setdiff(fullMetrics, CONCORD_METRICS), info, bgLong, projLong, limLong, glue("{projNo} QC report"),
             subtitle, caption),
    concord_section(glue("{projNo} QC report: concordance and sex")),
    qc_pages(
        setdiff(scanMetrics, fullMetrics), info, bgLong, projLong, limLong,
        glue("{projNo} QC report: other metrics with a FAIL"),
        subtitle, caption,
        panelHeight = 1.3
    )
)

keyPages <- qc_pages(
    setdiff(keyMetrics, CONCORD_METRICS), keyInfo,
    bgLong |> anti_join(keyDrop, by = c("METRIC", "TYPE")),
    projLong |> anti_join(keyDrop, by = c("METRIC", "TYPE")),
    limLong |> anti_join(keyDrop, by = c("METRIC", "TYPE")),
    glue("{projNo} QC summary: key metrics"),
    subtitle, caption
)
scanPages <- qc_pages(
    scanMetrics, info, bgLong, projLong, limLong,
    glue("{projNo} QC summary: other metrics with a FAIL"),
    subtitle, caption,
    panelHeight = 1.3
)

# format_value: rsrc/qc_metric_info.R
hitTable <- hits |>
    left_join(info |> select(METRIC, KIND, METRIC_LABEL = LABEL), by = "METRIC") |>
    transmute(
        Sample = if_else(TYPE == "Pair", LABEL, SAMPLE),
        Type = TYPE,
        Level = LEVEL,
        Metric = if_else(METRIC %in% keyMetrics, str_c(METRIC_LABEL, " *"), METRIC_LABEL),
        Value = format_value(VALUE, KIND, SCALE_BY),
        Median = format_value(MEDIAN, KIND, SCALE_BY),
        Limit = format_value(LIMIT, KIND, SCALE_BY),
        Percentile = sprintf("%.1f%%", 100 * PCTILE)
    )
#
# The same table as Excel, for review: metric IDs, and numbers in
# display units (percentages as percent; see Unit), not rounded
#
unit_of <- function(kind) {
    case_when(kind %in% PERCENT_KINDS ~ "%", kind == "cov" ~ "x", kind == "bp" ~ "bp", .default = NA_character_)
}
to_display <- function(x, kind, scaleBy) if_else(kind %in% PERCENT_KINDS, 100 * x / scaleBy, x)
hitXlsx <- hits |>
    left_join(info |> select(METRIC, KIND, METRIC_LABEL = LABEL), by = "METRIC") |>
    transmute(
        Sample = if_else(TYPE == "Pair", LABEL, SAMPLE),
        Type = TYPE,
        Level = LEVEL,
        Metric = METRIC_LABEL,
        `Metric ID` = METRIC,
        Key = if_else(METRIC %in% keyMetrics, "yes", NA_character_),
        Value = to_display(VALUE, KIND, SCALE_BY),
        Median = to_display(MEDIAN, KIND, SCALE_BY),
        Limit = to_display(LIMIT, KIND, SCALE_BY),
        Unit = unit_of(KIND),
        Percentile = round(100 * PCTILE, 1),
        `Bad side` = BAD,
        `Robust z` = round(Z, 2)
    )
fs::dir_create(rDir)
wb <-openxlsx2::wb_workbook() |>
    add_report_sheet("Flagged", hitXlsx) |>
    openxlsx2::wb_add_filter(rows = 1, cols = seq_along(hitXlsx))
if (nrow(hitXlsx) > 0) {
    # add_report_sheet gives these columns two decimals; they mix read
    # counts with small percentages, so General shows each value as is
    wb <- wb |> openxlsx2::wb_add_numfmt(
        dims = openxlsx2::wb_dims(rows = 1 + seq_len(nrow(hitXlsx)),
                                  cols = which(names(hitXlsx) %in% c("Value", "Median", "Limit"))),
        numfmt = "General"
    )
}
wb |>
    openxlsx2::wb_set_bookview(
        x_window = XLSX_WINDOW$x, y_window = XLSX_WINDOW$y,
        window_width = XLSX_WINDOW$width, window_height = XLSX_WINDOW$height
    ) |>
    openxlsx2::wb_save(xlsxFile, overwrite = TRUE)
message(glue("Wrote {xlsxFile} ({nrow(hitXlsx)} rows)"))

tableTitle <- glue("{projNo} QC summary: flagged samples")
hitPages <- if (nrow(hits) == 0) {
    list(text_page(
        tableTitle,
        glue("No sample is more than {WARN_IQR} IQR past the box of the {seqTech} background of its type\n",
             "on the bad side of any scanned metric, and none crosses the fixed Conpair limits\n",
             "({fixed_limits_text()}).")
    ))
} else {
    table_pages(
        hitTable,
        tableTitle,
        str_c(
            glue("{nFail} FAIL and {nWarn} WARN cases in {n_distinct(hits$METRIC)} metrics, FAIL first. ",
                 "FAIL: more than {FAIL_IQR} IQR past the box of the background"),
            glue("of the same type on the bad side; WARN: more than {WARN_IQR} IQR. ",
                 "Quartiles and IQR on a log-odds scale for percentages."),
            glue("Fixed limits instead for Conpair: {fixed_limits_text()}."),
            glue("Background: the {seqTech} samples of QC background version {meta$version}. ",
                 "Median: background median. Limit: the limit crossed."),
            "Percentile: percent of the background of the same type at or below the value. *: a key metric.",
            sep = "\n"
        )
    )
}

#
# Glossary, last page of the summary (rsrc/qc_glossary.R)
#
glossaryCtx <- list(
    assay = meta$assay, version = meta$version, seqTech = seqTech,
    nTumor = nBgTumor, nNormal = nBgNormal, nPair = nrow(bgPairs), nSelf = nSelf,
    typeLimited = keySpec |>
        filter(!is.na(TYPE), METRIC %in% keyMetrics) |>
        left_join(info |> select(METRIC, LABEL), by = "METRIC") |>
        glue_data("{LABEL} in {str_to_lower(TYPE)}s"),
    nScanned = len(scanned),
    xlsxName = basename(xlsxFile)
)
glossaryPage <- glossary_page(
    summary_glossary_entries(glossaryCtx), summary_glossary_keys(),
    glue("{projNo} QC summary: glossary"),
    "The terms and marks used in this report, with its limits."
)

write_pdf(fullPages, fullPdf)
concordPages <- concord_section(glue("{projNo} QC summary: concordance and sex"))
write_pdf(c(keyPages, concordPages, scanPages, hitPages, list(glossaryPage)), summaryFile)
