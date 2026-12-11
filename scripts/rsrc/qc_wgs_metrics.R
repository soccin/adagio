#
# qc_wgs_metrics.R
#
# Metrics, limits and readers for the WGS QC report (qcWGSReportV1.R).
#
# There is no QC background for genomes, so every flag comes from a
# fixed limit: WGS_LIMITS below, and the coverage floors given to
# wgs_limits(). The limits of the Picard metrics are wgsTriage's, the QC
# of the Map stage (Map/wgsTriage, R/qcLib.R THRESHOLDS, v0.9.0); the
# Conpair limits are the exome report's (FIXED_LIMITS in
# qc_metric_info.R). Each metric is judged on its own: wgsTriage's rule
# that makes a sample with three WARNs a FAIL is not used.
#
# The Picard files are the Map stage's (SMap or Sarek):
# <MapDir>/out/metrics/<SAMPLE>/<SAMPLE>.{wgs,asm,ism}.txt, where MapDir
# is the part of the sample's BAM path (in the run's BAM mapping file)
# before /sbam/. A normal taken from another project is found in that
# project's Map folder. CollectWgsMetrics runs with COVERAGE_CAP=1000
# and minimum mapping and base quality 20.
#
# Needs qcdb_readers.R, qcdb_project_metrics.R and qc_metric_info.R.
#

#
# The metrics the report shows, in the order of the xlsx Samples and
# Pairs sheets. SCOPE: Sample (one value per sample) or Pair (one per
# tumor/normal pair). KIND: the units, as in qc_metric_info.R (frac 0-1,
# pct100 0-100, cov, bp, count, number) plus ratio and qc (FACETS
# pass/fail). AXIS: the x axis of the metric's panel and table row
# (wgs_axis in qc_wgs_plots.R); NA for metrics only in the xlsx file.
#
WGS_METRICS <- tribble(
    ~METRIC,                          ~SCOPE,   ~LABEL,                     ~KIND,    ~AXIS,
    # Picard CollectWgsMetrics (.wgs.txt)
    "WGS_MEAN_COVERAGE",              "Sample", "Mean coverage",            "cov",    "cov",
    "WGS_MEDIAN_COVERAGE",            "Sample", "Median coverage",          "cov",    NA,
    "WGS_SD_COVERAGE",                "Sample", "Coverage SD",              "cov",    NA,
    "WGS_PCT_10X",                    "Sample", "Genome 10x+",              "frac",   "depth",
    "WGS_PCT_20X",                    "Sample", "Genome 20x+",              "frac",   "depth",
    "WGS_PCT_30X",                    "Sample", "Genome 30x+",              "frac",   "depth",
    "WGS_PCT_60X",                    "Sample", "Genome 60x+",              "frac",   "depth",
    "WGS_PCT_80X",                    "Sample", "Genome 80x+",              "frac",   NA,
    "WGS_PCT_100X",                   "Sample", "Genome 100x+",             "frac",   "depth",
    "WGS_FOLD_80_BASE_PENALTY",       "Sample", "Fold-80 penalty",          "number", "fold",
    "WGS_PCT_EXC_DUPE",               "Sample", "Duplicates",               "frac",   "reads",
    "WGS_PCT_EXC_MAPQ",               "Sample", "Low mapping quality",      "frac",   "reads",
    "WGS_PCT_EXC_BASEQ",              "Sample", "Low base quality",         "frac",   "reads",
    "WGS_PCT_EXC_OVERLAP",            "Sample", "Read overlap",             "frac",   "reads",
    "WGS_PCT_EXC_TOTAL",              "Sample", "Total excluded",           "frac",   "reads",
    # Picard CollectAlignmentSummaryMetrics (.asm.txt, PAIR row)
    "ASM_TOTAL_READS",                "Sample", "Total reads",              "count",  "total",
    "ASM_PCT_PF_READS_ALIGNED",       "Sample", "Reads aligned",            "frac",   "reads",
    "ASM_PCT_READS_ALIGNED_IN_PAIRS", "Sample", "Reads aligned in pairs",   "frac",   NA,
    "ASM_MEAN_READ_LENGTH",           "Sample", "Mean read length",         "number", NA,
    "ASM_STRAND_BALANCE",             "Sample", "Strand balance",           "frac",   NA,
    "ASM_PCT_CHIMERAS",               "Sample", "Chimeric pairs",           "frac",   "reads",
    "ASM_PCT_SOFTCLIP",               "Sample", "Soft-clipped bases",       "frac",   "reads",
    "ASM_PCT_READ_USED",              "Sample", "PCT read aligned",         "frac",   "reads",
    # Picard CollectInsertSizeMetrics (.ism.txt, FR pairs)
    "ISM_MEDIAN_INSERT_SIZE",         "Sample", "Median insert size",       "bp",     "bp",
    "ISM_MEAN_INSERT_SIZE",           "Sample", "Mean insert size",         "bp",     NA,
    # Conpair and Alfred (Tempo)
    "CONPAIR_CONTAMINATION",          "Sample", "Contamination",            "frac",   "contam",
    "ALFRED_CHRX_OBS_EXP",            "Sample", "ChrX obs/exp",             "number", NA,
    "ALFRED_CHRY_OBS_EXP",            "Sample", "ChrY obs/exp",             "number", NA,
    # Pair metrics
    "PAIR_INSERT_RATIO",              "Pair",   "Insert size ratio",        "ratio",  "ratio",
    "CONPAIR_CONCORDANCE",            "Pair",   "Concordance",              "pct100", "concord",
    "FACETS_purity",                  "Pair",   "Purity",                   "frac",   "frac",
    "FACETS_frac_loh",                "Pair",   "LOH",                      "frac",   "frac",
    "FACETS_fga",                     "Pair",   "Genome altered (FGA)",     "frac",   "frac",
    "FACETS_ploidy",                  "Pair",   "Ploidy",                   "number", "ploidy",
    "FACETS_n_segs",                  "Pair",   "Segments",                 "count",  "count",
    "FACETS_N_HOMDEL_GENES",          "Pair",   "Deleted genes",            "count",  "count",
    "FACETS_facets_qc",               "Pair",   "FACETS QC",                "qc",     "count",
    "TEMPO_TMB",                      "Pair",   "TMB (per Mb)",             "number", "rate",
    "MANTA_N_SV_PASS",                "Pair",   "SVs (Manta PASS)",         "count",  "count"
) |>
    mutate(SCALE_BY = if_else(KIND == "pct100", 100, 1))

#
# Fixed limits, in the metric's own units (fractions for Picard's PCT_
# columns and contamination, 0-100 for concordance). SIDE: HIGH, a value
# above the limit is flagged; LOW, below it. A value at a limit is not
# flagged (wgsTriage), except at the Conpair contamination limits
# (AT_LIMIT: 2% is WARN, as in the exome report). NA: no limit.
# Coverage floors are not here: wgs_limits() adds them.
#
WGS_LIMITS <- tribble(
    ~METRIC,                 ~SCOPE,   ~SIDE,  ~WARN,       ~FAIL,        ~AT_LIMIT,
    "ASM_PCT_CHIMERAS",      "Sample", "HIGH", 0.01,        0.05,         FALSE,
    "ASM_PCT_SOFTCLIP",      "Sample", "HIGH", 0.01,        0.05,         FALSE,
    "ASM_PCT_READ_USED",     "Sample", "LOW",  0.98,        0.95,         FALSE,
    "WGS_PCT_EXC_OVERLAP",   "Sample", "HIGH", 0.10,        NA,           FALSE,
    "WGS_PCT_EXC_TOTAL",     "Sample", "HIGH", 0.35,        NA,           FALSE,
    "CONPAIR_CONTAMINATION", "Sample", "HIGH", CONTAM_WARN, CONTAM_FAIL,  TRUE,
    # Tumor and normal insert sizes that differ too much give FACETS copy
    # number that is wrong without an error (wgsTriage INSERT_RATIO_FAIL)
    "PAIR_INSERT_RATIO",     "Pair",   "HIGH", NA,          1.5,          FALSE,
    "CONPAIR_CONCORDANCE",   "Pair",   "LOW",  NA,          CONCORD_FAIL, FALSE
)

# Coverage floors (x): a sample below its type's floor is WARN; coverage
# never FAILs a sample. Rounded to 0.1x before the comparison, the
# precision the report prints, as wgsTriage does
COVERAGE_FLOORS <- c(T = 80, N = 30)
COVERAGE_METRIC <- "WGS_MEAN_COVERAGE"

#
# All limits, one row per metric, type (Tumor, Normal or Pair) and level:
# METRIC, TYPE, SIDE, AT_LIMIT, LEVEL (WARN, FAIL), LIMIT. coverage:
# the floors, c(T = , N = ).
#
wgs_limits <- function(coverage = COVERAGE_FLOORS) {
    floors <- tibble(
        METRIC = COVERAGE_METRIC, SCOPE = "Sample", TYPE = c("Tumor", "Normal"), SIDE = "LOW",
        WARN = unname(coverage[c("T", "N")]), FAIL = NA_real_, AT_LIMIT = FALSE
    )
    WGS_LIMITS |>
        mutate(TYPE = map(SCOPE, \(s) if (s == "Pair") "Pair" else c("Tumor", "Normal"))) |>
        unnest(TYPE) |>
        bind_rows(floors) |>
        pivot_longer(c(WARN, FAIL), names_to = "LEVEL", values_to = "LIMIT") |>
        filter(!is.na(LIMIT)) |>
        select(METRIC, TYPE, SIDE, AT_LIMIT, LEVEL, LIMIT)
}

#
# Each project value against its limits. projLong: SAMPLE, TYPE, METRIC,
# VALUE (and any other columns). Adds LEVEL (FAIL, WARN or NA), LIMIT
# (the limit crossed), IS_BAD, and SEVERITY, how far past the limit the
# value is (value / limit on a high side, limit / value on a low side),
# which orders the flags.
#
wgs_score <- function(projLong, limLong) {
    crossed <- projLong |>
        select(SAMPLE, TYPE, METRIC, VALUE) |>
        inner_join(limLong, by = c("METRIC", "TYPE"), relationship = "many-to-many") |>
        mutate(
            V = if_else(METRIC == COVERAGE_METRIC, round(VALUE, 1), VALUE),
            CROSSED = case_when(
                SIDE == "HIGH" & AT_LIMIT ~ V >= LIMIT,
                SIDE == "HIGH" ~ V > LIMIT,
                .default = V < LIMIT
            )
        ) |>
        filter(coalesce(CROSSED, FALSE)) |>
        arrange(LEVEL != "FAIL") |>
        distinct(SAMPLE, TYPE, METRIC, .keep_all = TRUE) |>
        transmute(SAMPLE, TYPE, METRIC, LEVEL, LIMIT, SEVERITY = if_else(SIDE == "HIGH", V / LIMIT, LIMIT / V))
    projLong |>
        left_join(crossed, by = c("SAMPLE", "TYPE", "METRIC")) |>
        mutate(IS_BAD = !is.na(LEVEL))
}

#
# Text for values and limits
#
# A limit: 1%, 80x, 1.5. kind and scaleBy: one for all values, or one
# per value
limit_value_text <- function(x, kind, scaleBy = 1) {
    kind <- rep_len(kind, len(x))
    scaleBy <- rep_len(scaleBy, len(x))
    case_when(
        kind %in% PERCENT_KINDS ~ str_c(format_num(100 * x / scaleBy, 3), "%"),
        kind == "cov" ~ str_c(format_num(x), "x"),
        .default = format_num(x)
    )
}

# A value in the tables: percentages to 3 significant digits, coverage
# to 0.1x (the precision the coverage floors are judged at), read
# counts as 1.64B. kind and scaleBy: one for all values, or one per value
wgs_value_text <- function(value, kind, scaleBy = 1) {
    kind <- rep_len(kind, len(value))
    scaleBy <- rep_len(scaleBy, len(value))
    case_when(
        is.na(value) ~ "-",
        kind %in% PERCENT_KINDS ~ format_value(value, kind, scaleBy),
        kind == "cov" ~ sprintf("%.1fx", value),
        kind == "bp" ~ sprintf("%.0f bp", value),
        kind == "count" ~ scales::label_number(accuracy = 0.01, scale_cut = scales::cut_short_scale(),
                                               drop0trailing = TRUE)(value),
        kind == "ratio" ~ sprintf("%.2f", value),
        kind == "qc" ~ if_else(value > 0, "pass", "fail"),
        .default = format_num(value)
    )
}

# The limits of one metric as text, e.g. "WARN above 1%, FAIL above 5%"
# or "WARN below 80x (tumors), 30x (normals)"; NA when it has none
wgs_limit_text <- function(metric, limLong) {
    lims <- limLong |> filter(METRIC == metric)
    if (nrow(lims) == 0) return(NA_character_)
    info <- WGS_METRICS |> filter(METRIC == metric)
    word <- if (lims$SIDE[1] == "LOW") "below" else if (lims$AT_LIMIT[1]) "from" else "above"
    c("WARN", "FAIL") |>
        keep(\(lv) lv %in% lims$LEVEL) |>
        map_chr(\(lv) {
            l <- lims |> filter(LEVEL == lv)
            values <- limit_value_text(l$LIMIT, info$KIND, info$SCALE_BY)
            if (n_distinct(values) == 1) {
                glue("{lv} {word} {values[1]}")
            } else {
                byType <- str_c(values, " (", str_to_lower(l$TYPE), "s)")
                glue("{lv} {word} {str_c(byType, collapse = ', ')}")
            }
        }) |>
        str_c(collapse = ", ")
}

#
# Readers
#
# A Picard metrics file: the rows of its METRICS CLASS section and, when
# it has one, its HISTOGRAM section, all as character columns
#
read_picard <- function(file) {
    lines <- read_lines(file, progress = FALSE)
    section <- function(tag) {
        i <- str_which(lines, glue("^## {tag}"))
        if (len(i) == 0) return(NULL)
        rows <- lines[-seq_len(i[1])]
        end <- match(TRUE, !str_detect(rows, "\\S"), nomatch = len(rows) + 1)
        read_tsv_quiet(I(rows[seq_len(end - 1)]), col_types = cols(.default = "c"))
    }
    metrics <- section("METRICS CLASS")
    if (is.null(metrics) || nrow(metrics) == 0) stop("no METRICS CLASS section")
    list(metrics = metrics, hist = section("HISTOGRAM"))
}

# CollectWgsMetrics: the metrics row (WGS_ columns) and the high-quality
# coverage histogram (COVERAGE, HQ_COVERAGE_COUNT)
read_picard_wgs <- function(file) {
    sample <- sample_from_path(file, "\\.wgs\\.txt$")
    p <- read_picard(file)
    if (is.null(p$hist) || !"high_quality_coverage_count" %in% names(p$hist)) stop("no coverage histogram")
    list(
        metrics = p$metrics |>
            slice_head(n = 1) |>
            select(-any_of(c("SAMPLE", "LIBRARY", "READ_GROUP"))) |>
            mutate(across(everything(), as.numeric)) |>
            rename_with(\(x) str_c("WGS_", x)) |>
            mutate(SAMPLE = sample, .before = 1),
        hist = p$hist |>
            transmute(SAMPLE = sample, COVERAGE = as.numeric(coverage),
                      HQ_COVERAGE_COUNT = as.numeric(high_quality_coverage_count))
    )
}

# CollectInsertSizeMetrics: the metrics of the FR read pairs (ISM_
# columns) and their histogram (InsertSize, Count, as Alfred's)
read_picard_ism <- function(file) {
    sample <- sample_from_path(file, "\\.ism\\.txt$")
    p <- read_picard(file)
    # The all-reads row has no SAMPLE, LIBRARY or READ_GROUP
    fr <- p$metrics |> filter(PAIR_ORIENTATION == "FR")
    if ("SAMPLE" %in% names(fr)) fr <- fr |> filter(is.na(SAMPLE) | SAMPLE == "")
    if (nrow(fr) != 1) stop("no FR row for all reads")
    countCol <- "All_Reads.fr_count"
    if (is.null(p$hist) || !countCol %in% names(p$hist)) stop(glue("no {countCol} histogram"))
    list(
        metrics = fr |>
            select(-PAIR_ORIENTATION, -any_of(c("SAMPLE", "LIBRARY", "READ_GROUP"))) |>
            mutate(across(everything(), as.numeric)) |>
            rename_with(\(x) str_c("ISM_", x)) |>
            mutate(SAMPLE = sample, .before = 1),
        hist = p$hist |>
            transmute(SAMPLE = sample, InsertSize = as.numeric(insert_size), Count = as.numeric(.data[[countCol]]))
    )
}

# Alfred's chromosome map: ChrX and ChrY reads, observed/expected
# (ALFRED_CHRX_OBS_EXP, ALFRED_CHRY_OBS_EXP), as the exome report reads
# them (qcdb_project_metrics.R)
read_alfred_sex <- function(file) {
    cm <- read_alfred_sections(file, "CM")$CM
    if (is.null(cm)) stop("no CM section")
    cm |>
        filter(Chrom %in% c("X", "Y", "chrX", "chrY")) |>
        transmute(SAMPLE = sample_from_path(file, "\\.alfred\\.tsv\\.gz$"), CHROM = str_remove(Chrom, "^chr"),
                  VALUE = as.numeric(ObsExpRatio)) |>
        pivot_wider(names_from = CHROM, values_from = VALUE, names_glue = "ALFRED_CHR{CHROM}_OBS_EXP")
}

#
# The Picard files of each sample: SAMPLE, EXT (wgs, asm, ism), MAP_DIR
# and FILE (NA when not found). Looked for first in metricsDirs (as
# <DIR>/<SAMPLE>/<SAMPLE>.<EXT>.txt or <DIR>/<SAMPLE>.<EXT>.txt), then
# in the sample's Map folder. mapping: the run's BAM mapping file (SAMPLE,
# BAM).
#
PICARD_EXTS <- c("wgs", "asm", "ism")

# What each Picard file is and what the report takes from it, for the
# FATAL message when one is missing
PICARD_FILE_INFO <- tribble(
    ~EXT,  ~TOOL,                             ~USE,
    "wgs", "CollectWgsMetrics",               "mean coverage and excluded bases",
    "asm", "CollectAlignmentSummaryMetrics",  "chimeric pairs, soft clips and aligned read length",
    "ism", "CollectInsertSizeMetrics",        "median insert size and the tumor/normal insert size ratio"
)

find_picard_files <- function(samples, mapping, metricsDirs = character()) {
    bams <- if ("BAM" %in% names(mapping)) mapping |> distinct(SAMPLE, .keep_all = TRUE) |> select(SAMPLE, BAM)
    tibble(SAMPLE = samples) |>
        left_join(bams %||% tibble(SAMPLE = character(), BAM = character()), by = "SAMPLE") |>
        mutate(MAP_DIR = str_extract(BAM, "^.*(?=/sbam/)")) |>
        cross_join(tibble(EXT = PICARD_EXTS)) |>
        mutate(FILE = pmap_chr(list(SAMPLE, MAP_DIR, EXT), \(s, d, e) {
            name <- glue("{s}.{e}.txt")
            candidates <- c(
                file.path(metricsDirs, s, name),
                file.path(metricsDirs, name),
                if (!is.na(d)) file.path(d, "out", "metrics", s, name)
            )
            found <- candidates[fs::file_exists(candidates)]
            if (len(found) == 0) NA_character_ else found[1]
        }))
}

#
# One row per sample (SAMPLE, TYPE) with the Picard metrics (WGS_, ASM_,
# ISM_, and ASM_PCT_READ_USED, the mean aligned read length over the
# mean read length), ChrX and ChrY (Alfred) and Conpair contamination;
# and the coverage and insert size histograms. files: find_picard_files()
# with every file found.
#
wgs_sample_metrics <- function(outDir, sampleTypes, files, nCores = 1) {
    file_of <- \(ext) files |> filter(EXT == ext) |> pull(FILE)
    wgs <- file_of("wgs") |> map_qc_files(read_picard_wgs, nCores)
    ism <- file_of("ism") |> map_qc_files(read_picard_ism, nCores)
    asm <- file_of("asm") |>
        map_qc_files(read_asm, nCores) |>
        map("metrics") |>
        bind_rows() |>
        rename_with(\(x) str_c("ASM_", x), -SAMPLE) |>
        mutate(ASM_PCT_READ_USED = ASM_MEAN_ALIGNED_READ_LENGTH / ASM_MEAN_READ_LENGTH)

    alfredFiles <- find_qc_files(file.path(outDir, "bams"), "/alfred/[^/]+\\.alfred\\.tsv\\.gz$")
    alfredFiles <- alfredFiles[sample_from_path(alfredFiles, "\\.alfred\\.tsv\\.gz$") %in% sampleTypes$SAMPLE]
    sex <- alfredFiles |>
        map_qc_files(read_alfred_sex, nCores) |>
        bind_rows()
    if (nrow(sex) == 0) sex <- tibble(SAMPLE = character())

    contamination <- find_qc_files(file.path(outDir, "somatic"), "\\.contamination\\.txt$") |>
        map_qc_files(read_contamination, nCores) |>
        bind_rows()
    contamination <- if (nrow(contamination) == 0) {
        tibble(SAMPLE = character(), CONPAIR_CONTAMINATION = numeric())
    } else {
        contamination |> select(SAMPLE, CONPAIR_CONTAMINATION) |> distinct(SAMPLE, .keep_all = TRUE)
    }

    list(
        wide = sampleTypes |>
            left_join(wgs |> map("metrics") |> bind_rows(), by = "SAMPLE") |>
            left_join(asm, by = "SAMPLE") |>
            left_join(ism |> map("metrics") |> bind_rows(), by = "SAMPLE") |>
            left_join(sex, by = "SAMPLE") |>
            left_join(contamination, by = "SAMPLE"),
        coverage = wgs |> map("hist") |> bind_rows(),
        insertSize = ism |> map("hist") |> bind_rows()
    )
}

#
# One row per pair: project_pair_metrics() (Conpair concordance, Tempo,
# FACETS, Manta) and PAIR_INSERT_RATIO, the larger of the tumor's and
# the normal's median insert size over the smaller
#
wgs_pair_metrics <- function(outDir, pairing, sampleWide, nCores = 1) {
    insert <- sampleWide |> select(SAMPLE, ISM_MEDIAN_INSERT_SIZE)
    project_pair_metrics(outDir, pairing, nCores) |>
        left_join(insert |> rename(TUMOR_ID = SAMPLE, T_INSERT = ISM_MEDIAN_INSERT_SIZE), by = "TUMOR_ID") |>
        left_join(insert |> rename(NORMAL_ID = SAMPLE, N_INSERT = ISM_MEDIAN_INSERT_SIZE), by = "NORMAL_ID") |>
        mutate(PAIR_INSERT_RATIO = pmax(T_INSERT, N_INSERT) / pmin(T_INSERT, N_INSERT)) |>
        select(-T_INSERT, -N_INSERT)
}
