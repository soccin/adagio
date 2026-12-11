#
# qc_wgs_plots.R
#
# Pages of the WGS QC report (qcWGSReportV1.R). They follow the exome
# report's (qc_plots.R, qc_pair_page.R) and the tumor/normal QC plot
# style guide, without its QC background: there is none for genomes, so
# a panel shows only the project's samples and the fixed limits of the
# metric (qc_wgs_metrics.R).
#
#   wgs_pages       summary panels, one per metric, four to a portrait
#                   page: the samples as circles over a row per type,
#                   the limits as vertical lines across each row, the
#                   WARN and FAIL ranges of each row shaded (a sample in
#                   them is flagged; no rings), the limits in the panel
#                   title
#   wgs_panel       one such panel; with qc_panel's arguments, so
#                   concordance_pages (qc_plots.R) can draw the Conpair
#                   panels with it
#   wgs_pair_page   one landscape legal page per tumor/normal pair: the
#                   pair's metrics as a table (values, with the limits
#                   on an axis per block of rows) at the left; Picard's
#                   genome coverage and insert size histograms (tumor
#                   up, normal down) at the right, and under them the
#                   table's copy number and mutation rows. Text, points
#                   and lines WGS_PAIR_SCALE times the exome page's
#
# Needs qc_metric_info.R, qc_plots.R, qc_pair_page.R and
# qc_wgs_metrics.R.
#

#
# x axis of a metric or a block of table rows: tx (applied to values
# before plotting), scale, lim (the zoom). values: the values and limits
# it must show. The exome table's axes (pair_axis) for the rest.
#
wgs_axis <- function(axis, values) {
    v <- values[is.finite(values)]
    if (len(v) == 0) v <- c(0, 1)
    pad <- \(minPad) max(0.08 * diff(range(v)), minPad)
    switch(axis,
        cov = list(tx = identity, scale = scale_x_continuous(labels = scales::label_number(suffix = "x")),
                   lim = c(0, max(v) * 1.08)),
        total = list(tx = identity,
                     scale = scale_x_continuous(labels = scales::label_number(scale_cut = scales::cut_short_scale())),
                     lim = c(0, max(v) * 1.08)),
        bp = list(tx = identity, scale = scale_x_continuous(labels = scales::label_number(suffix = " bp")),
                  lim = range(v) + c(-1, 1) * pad(25)),
        # Ratios and fold penalties are 1 or more
        ratio = ,
        fold = list(tx = identity, scale = scale_x_continuous(), lim = c(1, max(c(v, 1.2)) + pad(0.05))),
        pair_axis(axis, v)
    )
}

#
# Summary panels: one metric each, so a log-odds axis (percentages near
# 0% or 100%, and concordance) gets more labels than in the table, and
# spans at least MIN_ODDS_DECADES of odds
#
SUMMARY_ODDS_BREAKS <- c(1e-4, 2e-4, 5e-4, 1e-3, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.8, 0.9, 0.95,
                         0.98, 0.99, 0.995, 0.998, 0.999, 0.9995, 0.9998, 0.9999)
MIN_ODDS_DECADES <- 1

wgs_panel_axis <- function(axis, values) {
    if (!axis %in% c("reads", "concord")) return(wgs_axis(axis, values))
    # Concordance is 0-100
    scaleBy <- if (axis == "concord") 100 else 1
    v <- values[is.finite(values)] / scaleBy
    if (len(v) == 0) v <- c(0.01, 0.99)
    a <- odds_axis(v, SUMMARY_ODDS_BREAKS)
    r <- log10(a$lim)
    half <- max(diff(r), MIN_ODDS_DECADES) / 2
    list(tx = \(x) a$tx(x / scaleBy), scale = a$scale, lim = 10^(mean(r) + c(-half, half)))
}

#
# Shading of the WARN and FAIL ranges of a summary panel: the level
# colors, with SHADE_ALPHA, which over white give a very light yellow
# (#FCF3E2) and red (#F6E4E2). Transparent, so the row lines show
# through; drawn first, so the points and limit lines are on top.
#
SHADE_COLORS <- c(WARN = "#EBAF3E", FAIL = "#C34B3E")
SHADE_ALPHA <- 0.15

#
# The shaded ranges of a panel's rows. lims: Y (the row), SIDE (HIGH or
# LOW), LEVEL and X (the limit on the panel's axis). FAIL: past the FAIL
# limit to the panel edge. WARN: from the WARN limit to the FAIL limit,
# or to the edge when there is none. xLow: the left edge
# (axis_left_edge, qc_pair_page.R). Returns Y, LEVEL, XMIN, XMAX.
#
shade_ranges <- function(lims, xLow = -Inf) {
    byRow <- lims |>
        group_by(Y, SIDE) |>
        summarize(
            WARN_X = first(X[LEVEL == "WARN"], default = NA_real_),
            FAIL_X = first(X[LEVEL == "FAIL"], default = NA_real_),
            .groups = "drop"
        ) |>
        mutate(HIGH = SIDE == "HIGH")
    bind_rows(
        byRow |>
            filter(!is.na(FAIL_X)) |>
            transmute(Y, LEVEL = "FAIL", XMIN = if_else(HIGH, FAIL_X, xLow), XMAX = if_else(HIGH, Inf, FAIL_X)),
        byRow |>
            filter(!is.na(WARN_X)) |>
            transmute(Y, LEVEL = "WARN",
                      XMIN = if_else(HIGH, WARN_X, coalesce(FAIL_X, xLow)),
                      XMAX = if_else(HIGH, coalesce(FAIL_X, Inf), WARN_X))
    )
}

#
# One summary panel. info: the metric's row of WGS_METRICS with
# LIMIT_TEXT; bg: not used (qc_panel's argument); proj: SAMPLE, LABEL,
# TYPE, VALUE, LEVEL, IS_BAD, SEVERITY; lims: TYPE, SIDE, LEVEL, LIMIT;
# fillTypes: the types in the page legend. A row per type (normals and
# tumors), or one row for a pair metric; each row's WARN and FAIL ranges
# are shaded (its own limits: the coverage floors differ by type), so
# the flagged samples are the ones in the shading: no rings. Up to
# N_LABEL flagged samples (FAIL first, then the farthest past the
# limit) get a label.
#
# The rings of the pair pages are WGS_RING_SCALE as thick as the exome
# report's.
#
WGS_RING_SCALE <- 1 / 3

wgs_panel <- function(info, bg, proj, lims, fillTypes) {
    metric <- info$METRIC
    proj <- proj |> mutate(TYPE = draw_type(metric, TYPE))
    lims <- lims |> mutate(TYPE = draw_type(metric, TYPE))
    types <- unique(c(proj$TYPE, lims$TYPE))
    rows <- if ("Pair" %in% types) "Pair" else intersect(c("Normal", "Tumor"), types)
    if (len(rows) == 0) rows <- c("Normal", "Tumor")
    yLimits <- if (len(rows) == 1) c(0, 2) else c(0.5, len(rows) + 0.5)
    lims <- lims |> filter(TYPE %in% rows)
    ax <- wgs_panel_axis(info$AXIS, c(proj$VALUE, lims$LIMIT))

    lims <- lims |> mutate(X = ax$tx(LIMIT), Y = match(TYPE, rows), LINE = LEVEL_COLORS[LEVEL])
    set.seed(1)
    proj <- proj |>
        filter(TYPE %in% rows, is.finite(VALUE)) |>
        mutate(
            X = ax$tx(VALUE),
            Y = match(TYPE, rows) + runif(n(), -0.12, 0.12),
            TYPE = factor(TYPE, levels = fillTypes)
        )
    labeled <- proj |>
        filter(IS_BAD) |>
        arrange(LEVEL != "FAIL", desc(SEVERITY)) |>
        head(N_LABEL)
    title <- if (is.na(info$LIMIT_TEXT)) info$LABEL else str_c(info$LABEL, ": ", info$LIMIT_TEXT)

    # Each row's band: a row of a two-row panel, or all of a single-row
    # panel (it has the height of two rows). The shading and the limit
    # lines span the whole band, so a limit the two rows share is one
    # line from the top of the panel to the bottom (the exome panels'
    # shorter lines stop inside the band, short of its shading)
    halfBand <- if (len(rows) == 1) 1 else 0.5
    shades <- shade_ranges(lims, axis_left_edge(ax)) |> mutate(YMIN = Y - halfBand, YMAX = Y + halfBand)
    shadeLayers <- map(names(SHADE_COLORS), \(lv) {
        geom_rect(data = shades |> filter(LEVEL == lv), aes(xmin = XMIN, xmax = XMAX, ymin = YMIN, ymax = YMAX),
                  inherit.aes = FALSE, fill = SHADE_COLORS[[lv]], alpha = SHADE_ALPHA, show.legend = FALSE)
    })
    limitLine <- aes(xend = X, y = Y - halfBand, yend = Y + halfBand)
    ggplot(mapping = aes(x = X, y = Y)) +
        shadeLayers +
        geom_segment(data = lims, limitLine, colour = LIMIT_BASE_COLOR, linewidth = LIMIT_WIDTH) +
        geom_segment(data = lims, aes(xend = X, y = Y - halfBand, yend = Y + halfBand, colour = LINE),
                     linetype = "11", linewidth = LIMIT_WIDTH) +
        geom_point(data = proj, aes(fill = TYPE), shape = 21, colour = "black", stroke = 0.5, size = 2.2,
                   show.legend = TRUE) +
        geom_label_repel(
            data = labeled,
            aes(label = LABEL),
            size = 3, fontface = "bold", colour = "black", fill = "white", label.size = 0.3, box.padding = 0.6,
            min.segment.length = 0, segment.colour = "grey30", segment.size = 0.6, max.overlaps = Inf, seed = 1
        ) +
        scale_fill_manual(values = TYPE_COLORS, limits = fillTypes, drop = FALSE, name = "Project samples") +
        scale_colour_identity() +
        scale_y_continuous(breaks = seq_along(rows), labels = rows, limits = yLimits, expand = expansion(0)) +
        ax$scale +
        coord_cartesian(xlim = ax$lim) +
        labs(title = title, x = NULL, y = NULL) +
        qc_theme(11, 10) +
        theme(axis.ticks.y = element_blank(), axis.text.y = element_text(size = 9))
}

#
# The sex plot (qc_sex.R) with no background: its axes cover at least
# the values of male and female samples (ChrX 0.4-1.1, ChrY 0.01-1.2),
# so a few samples are seen against the cuts, not alone on a narrow axis
#
SEX_PLOT_X <- c(0.4, 1.1)
SEX_PLOT_Y <- c(0.01, 1.2)
wgs_sex_plot <- function(projXY, labelSamples, fillTypes) {
    sex_plot(tibble(X = numeric(), Y = numeric()), projXY, labelSamples, fillTypes) +
        expand_limits(x = SEX_PLOT_X, y = SEX_PLOT_Y)
}

#
# Pages of panels, PANELS_PER_PAGE to a page, one column; the rest of
# the last page is blank, so panel heights match across pages. info:
# WGS_METRICS with LIMIT_TEXT.
#
wgs_pages <- function(metrics, info, projLong, limLong, title, subtitle, caption = NULL) {
    if (len(metrics) == 0) return(list())
    chunks <- split(metrics, ceiling(seq_along(metrics) / PANELS_PER_PAGE))
    imap(unname(chunks), function(chunk, i) {
        pageTypes <- projLong |>
            filter(METRIC %in% chunk) |>
            distinct(METRIC, TYPE) |>
            mutate(TYPE = draw_type(METRIC, TYPE)) |>
            pull(TYPE)
        fillTypes <- intersect(c("Tumor", "Normal", "Pair"), pageTypes)
        panels <- map(chunk, \(m) wgs_panel(
            info |> filter(METRIC == m),
            NULL,
            projLong |> filter(METRIC == m),
            limLong |> filter(METRIC == m),
            fillTypes
        ))
        heights <- rep(1, len(panels))
        if (len(panels) < PANELS_PER_PAGE) {
            panels <- c(panels, list(plot_spacer()))
            heights <- c(heights, PANELS_PER_PAGE - len(heights))
        }
        pageCaption <- caption
        if ("Pair" %in% fillTypes) {
            pageCaption <- str_c(
                c(pageCaption, "Pair rows: one point per tumor/normal pair, labeled with the tumor ID."),
                collapse = "\n"
            )
        }
        wrap_plots(panels, ncol = 1, heights = heights, guides = "collect") +
            plot_annotation(
                title = glue("{title}, page {i} of {len(chunks)}"),
                subtitle = subtitle,
                caption = pageCaption,
                theme = page_theme(9)
            ) &
            theme(legend.position = "bottom")
    })
}

#
# Per-pair pages
#
# Rows of the pair table, top to bottom, with their group; the label and
# axis come from WGS_METRICS. Consecutive rows of one group with the same
# axis share an x axis (one block). FACETS QC (TEXT_ROWS, qc_pair_page.R)
# shows a value but no point.
#
WGS_PAIR_ROWS <- tribble(
    ~GROUP,                       ~METRIC,
    "Coverage",                   "WGS_MEAN_COVERAGE",
    "Coverage",                   "WGS_PCT_10X",
    "Coverage",                   "WGS_PCT_20X",
    "Coverage",                   "WGS_PCT_30X",
    "Coverage",                   "WGS_PCT_60X",
    "Coverage",                   "WGS_PCT_100X",
    "Reads",                      "ASM_TOTAL_READS",
    "Reads",                      "ASM_PCT_PF_READS_ALIGNED",
    "Reads",                      "ASM_PCT_READ_USED",
    "Reads",                      "ASM_PCT_CHIMERAS",
    "Reads",                      "ASM_PCT_SOFTCLIP",
    "Reads",                      "WGS_PCT_EXC_DUPE",
    "Reads",                      "WGS_PCT_EXC_MAPQ",
    "Reads",                      "WGS_PCT_EXC_BASEQ",
    "Reads",                      "WGS_PCT_EXC_OVERLAP",
    "Reads",                      "WGS_PCT_EXC_TOTAL",
    "Insert size",                "ISM_MEDIAN_INSERT_SIZE",
    "Insert size",                "PAIR_INSERT_RATIO",
    "Copy number (FACETS)",       "FACETS_purity",
    "Copy number (FACETS)",       "FACETS_frac_loh",
    "Copy number (FACETS)",       "FACETS_fga",
    "Copy number (FACETS)",       "FACETS_ploidy",
    "Copy number (FACETS)",       "FACETS_n_segs",
    "Copy number (FACETS)",       "FACETS_N_HOMDEL_GENES",
    "Copy number (FACETS)",       "FACETS_facets_qc",
    "Contamination and identity", "CONPAIR_CONTAMINATION",
    "Contamination and identity", "CONPAIR_CONCORDANCE",
    "Mutations and SVs",          "TEMPO_TMB",
    "Mutations and SVs",          "MANTA_N_SV_PASS"
) |>
    left_join(WGS_METRICS |> select(METRIC, LABEL, AXIS, KIND, SCALE_BY), by = "METRIC")

# Bin widths of the histograms: coverage (x) and insert size (bp)
WGS_COV_BIN <- 2
WGS_INS_BIN <- 10

#
# Pair page layout. The groups of WGS_PAIR_GROUPS_RIGHT go in a second
# table under the histograms (the left table was too crowded with every
# row, the histograms larger than they need to be). Text, points and
# lines are WGS_PAIR_SCALE times the exome page's (sizeScale of the
# shared functions, qc_pair_page.R). Relative widths: the table's text
# and value columns, then the left and right columns of the page.
# Relative heights of the right column: the coverage and insert size
# plots and the table under them, tuned (with the page rendered) so the
# rows of the two tables are about the same height.
#
WGS_PAIR_SCALE <- 1.3
WGS_PAIR_GROUPS_RIGHT <- c("Copy number (FACETS)", "Mutations and SVs")
WGS_TABLE_WIDTHS <- c(2.6, 4.64)
WGS_PAIR_COLUMNS <- c(7.24, 6.6)
WGS_RIGHT_HEIGHTS <- c(1, 1, 2)

# No background: the boxes and bands of the exome pages are empty
EMPTY_BOXES <- tibble(METRIC = character(), TYPE = character(), LOWER = numeric(), MIDDLE = numeric(),
                      UPPER = numeric(), WMIN = numeric(), WMAX = numeric())
EMPTY_BAND <- tibble(TYPE = character(), BIN = numeric(), LO = numeric(), HI = numeric())

# A table: column heads (heads = TRUE), then the text and the points of
# each block. rows: rows of WGS_PAIR_ROWS; vals: SAMPLE, TYPE, METRIC,
# VALUE, LEVEL, TEXT; lims: METRIC, TYPE, LEVEL, LIMIT.
wgs_pair_table <- function(rows, vals, lims, heads = TRUE) {
    s <- WGS_PAIR_SCALE
    blocks <- rows |>
        mutate(BLOCK = consolidate_blocks(GROUP, AXIS), FIRST_IN_GROUP = !duplicated(GROUP))
    cells <- blocks |>
        group_split(BLOCK) |>
        map(\(rows) list(
            text_block(rows, vals |> filter(METRIC %in% rows$METRIC), if (rows$FIRST_IN_GROUP[1]) rows$GROUP[1],
                       sizeScale = s, stripes = TRUE),
            box_block(rows, EMPTY_BOXES, vals |> filter(METRIC %in% rows$METRIC),
                      lims |> filter(METRIC %in% rows$METRIC), axisFn = \(v) wgs_axis(rows$AXIS[1], v),
                      sizeScale = s, ringScale = WGS_RING_SCALE, stripes = TRUE)
        )) |>
        list_flatten()
    heights <- c(if (heads) PAIR_TABLE_HEAD, blocks |> count(BLOCK) |> pull(n) + 2 * ROW_PAD)
    wrap_plots(c(if (heads) table_header(s), cells), ncol = 2, widths = WGS_TABLE_WIDTHS, heights = heights)
}

#
# The page of one pair. p: the pair's row of the pairing; ctx: what
# every page shares (wgs_pair_pages).
#
wgs_pair_page <- function(p, ctx) {
    ids <- c(p$TUMOR_ID, p$NORMAL_ID, p$PAIR)
    vals <- ctx$vals |> filter(SAMPLE %in% ids)
    hits <- ctx$hits |> filter(SAMPLE %in% ids)
    status <- pair_status(hits)

    sampleType <- tibble(SAMPLE = c(p$TUMOR_ID, p$NORMAL_ID), TYPE = c("Tumor", "Normal"))
    at_median <- \(binned, metric, width) vals |>
        filter(METRIC == metric, TYPE %in% c("Tumor", "Normal")) |>
        transmute(SAMPLE, TYPE, X = VALUE, BIN = floor(VALUE / width) * width + width / 2) |>
        left_join(binned |> select(SAMPLE, BIN, FRAC), by = c("SAMPLE", "BIN")) |>
        filter(is.finite(X), !is.na(FRAC))
    covPlot <- mirror_plot(ctx$covBinned |> inner_join(sampleType, by = "SAMPLE"), EMPTY_BAND,
                           at_median(ctx$covBinned, "WGS_MEDIAN_COVERAGE", WGS_COV_BIN),
                           "Genome coverage", "Coverage (x)", "Genome bases", ctx$covMax, WGS_PAIR_SCALE)
    insPlot <- mirror_plot(ctx$insBinned |> inner_join(sampleType, by = "SAMPLE"), EMPTY_BAND,
                           at_median(ctx$insBinned, "ISM_MEDIAN_INSERT_SIZE", WGS_INS_BIN),
                           "Insert size", "Insert size (bp)", "Read pairs", ctx$insMax, WGS_PAIR_SCALE)

    tMeta <- ctx$sampleMeta |> filter(SAMPLE == p$TUMOR_ID)
    nMeta <- ctx$sampleMeta |> filter(SAMPLE == p$NORMAL_ID)
    header <- pair_header(
        glue("{p$TUMOR_ID} / {p$NORMAL_ID}: {status}"),
        pair_meta_text(tMeta, nMeta, ctx$sexTbl |> filter(PAIR == p$PAIR)),
        worst_flag_line(hits, ctx$labels)
    )
    left <- wgs_pair_table(WGS_PAIR_ROWS |> filter(!GROUP %in% WGS_PAIR_GROUPS_RIGHT), vals, ctx$lims)
    under <- wgs_pair_table(WGS_PAIR_ROWS |> filter(GROUP %in% WGS_PAIR_GROUPS_RIGHT), vals, ctx$lims, heads = FALSE)
    right <- wrap_plots(covPlot, insPlot, under, ncol = 1, heights = WGS_RIGHT_HEIGHTS)
    body <- wrap_plots(left, right, widths = WGS_PAIR_COLUMNS)
    wrap_plots(wrap_elements(full = header$grob), body, ncol = 1,
               heights = grid::unit(c(header$height, 1), c("in", "null")))
}

#
# Cell text of the table: the exome table's (format_cell), with coverage
# to 0.1x, read counts as 1.64B, insert sizes in bp and the insert size
# ratio to 2 decimals
#
wgs_cell_text <- function(metric, axis, kind, value) {
    case_when(
        is.na(value) ~ "-",
        axis %in% c("cov", "total", "bp", "ratio", "fold") ~ wgs_value_text(value, kind),
        .default = format_cell(metric, axis, value)
    )
}

#
# All pair pages. inputs: pairing (with PAIR), projLong (scored:
# LEVEL), hits, limLong, histograms (coverage: SAMPLE, COVERAGE,
# HQ_COVERAGE_COUNT; insertSize: SAMPLE, InsertSize, Count), sexTbl and
# sampleMeta. Returns the pages.
#
wgs_pair_pages <- function(inputs) {
    vals <- inputs$projLong |>
        filter(METRIC %in% c(WGS_PAIR_ROWS$METRIC, "WGS_MEDIAN_COVERAGE")) |>
        select(SAMPLE, TYPE, METRIC, VALUE, LEVEL) |>
        left_join(WGS_PAIR_ROWS |> select(METRIC, AXIS, KIND), by = "METRIC") |>
        mutate(
            TEXT = wgs_cell_text(METRIC, AXIS, KIND, VALUE),
            # Not judged, but a FACETS QC fail is shaded as a FAIL so it
            # shows on the page, as in the exome report
            LEVEL = if_else(METRIC == "FACETS_facets_qc" & coalesce(VALUE == 0, FALSE), "FAIL", LEVEL)
        ) |>
        select(-AXIS, -KIND)
    noBg <- tibble(SAMPLE = character(), COVERAGE = numeric(), HQ_COVERAGE_COUNT = numeric())
    axisMax <- pair_axis_max(
        list(coverage = inputs$coverage, insertSize = inputs$insertSize),
        noBg,
        tibble(SAMPLE = character(), InsertSize = numeric(), Count = numeric())
    )
    ctx <- list(
        vals = vals,
        hits = inputs$hits,
        lims = inputs$limLong |> select(METRIC, TYPE, LEVEL, LIMIT),
        labels = WGS_METRICS |> select(METRIC, LABEL),
        covBinned = bin_fractions(inputs$coverage, "COVERAGE", "HQ_COVERAGE_COUNT", WGS_COV_BIN, axisMax$covMax),
        insBinned = bin_fractions(inputs$insertSize, "InsertSize", "Count", WGS_INS_BIN, axisMax$insMax),
        covMax = axisMax$covMax,
        insMax = axisMax$insMax,
        sexTbl = inputs$sexTbl,
        sampleMeta = inputs$sampleMeta
    )
    inputs$pairing |>
        pmap(\(...) wgs_pair_page(list(...), ctx))
}

#
# Every flag of each pair, in page order, for the table after the pair
# pages: FAIL first, then the farthest past its limit. A normal shared
# by two pairs is listed under both.
#
wgs_pair_flag_table <- function(hits, pairing) {
    pairing |>
        mutate(PAGE = row_number()) |>
        pmap(\(...) {
            p <- list(...)
            hits |>
                filter(SAMPLE %in% c(p$TUMOR_ID, p$NORMAL_ID, p$PAIR)) |>
                mutate(PAGE = p$PAGE)
        }) |>
        bind_rows() |>
        wgs_flag_rows() |>
        rename(Page = PAGE)
}

# Flagged rows as the report's tables show them (and PAGE, when hits
# has it)
wgs_flag_rows <- function(hits) {
    hits |>
        left_join(WGS_METRICS |> select(METRIC, KIND, SCALE_BY, METRIC_LABEL = LABEL), by = "METRIC") |>
        transmute(
            across(any_of("PAGE")),
            Sample = if_else(TYPE == "Pair", LABEL, SAMPLE),
            Type = TYPE,
            Level = LEVEL,
            Metric = METRIC_LABEL,
            Value = wgs_value_text(VALUE, KIND, SCALE_BY),
            Limit = limit_value_text(LIMIT, KIND, SCALE_BY)
        )
}
