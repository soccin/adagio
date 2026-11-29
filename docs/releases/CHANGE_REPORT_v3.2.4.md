# Adagio v3.2.4 Change Report

Changes from v3.2.3 (2026-11-23) to v3.2.4 (2026-11-29).

---

## Overview

v3.2.4 is a patch release on the **Cordelia** line: 54 non-merge commits
since v3.2.3, not counting the release documentation. The tempo submodule
is unchanged at `a7ecd35a` (branch `devs-iris`). IRIS is the only
supported cluster.

Headline items:

1. **Exome QC report.** `scripts/qcWESReportV1.R` compares each sample of
   an exome project with the QC background database for its target and
   sequencer technology, flags values with Tukey's fences, and writes a
   summary PDF, a flag table and one QSee-style page per pair to
   `post/qc`. `doPost.sh` runs it for every exome project.
2. **Picard QC.** `scripts/hsmetrics/` is now `scripts/picardqc/` and also
   runs CollectAlignmentSummaryMetrics. The WES run job waits for the
   Picard array and fails if a file is missing.
3. **QC background database.** One database from several runs, the
   AlignmentSummaryMetrics, and the tables the per-pair pages need.
   Version `261127` (276 pairs, 547 samples) is current.
4. **`doPost.sh` status and delivery checks.** `doPost.sh` writes
   `post_status.txt`; `deliver.sh` refuses a failed run, an unknown
   assay, a project with no request form, or a project with no output
   doc, before it writes anything.
5. **Per-assay delivery docs and emails.** Exomes and genomes each have
   their own output doc and email template. The output doc is delivered
   in `post/docs`, and the email is a short list of folders.

---

## 1. Exome QC report (`scripts/qcWESReportV1.R`)

New in this release. It was developed as `scripts/qcReport02.R` and
renamed before release (`10e1d50`); its outputs are
`Proj_<no>_qcWESRpt_v1_*`.

**Background.** The QC background database for the project's target
(the newest version in `assets/qcdb/qcdb_index.tsv`, or `--qcdb` /
`--version`). Only `idt_v2` (WES IDT v2) has a database so far. Each
sample is compared only with background samples of its own sequencer
technology, read from the instrument ID in its fastp files (`LH` NovaSeq
X, `A` NovaSeq 6000; `scripts/qcdb/rsrc/qcdb_seq_tech.R`), and the
project's own samples are left out of the background (`8ec1c76`,
`d979082`, `af52aea`).

**Flags.** A value is WARN when it is more than 1.5 IQR past the
background box of its type (tumor, normal or pair) on the metric's bad
side, and FAIL when it is more than 3 IQR past it: Tukey's inner and
outer fences. Quartiles of percentages are taken on a log-odds scale, so
the fences stay inside 0-100%. The box whiskers end at the last
background value inside the WARN fences, so a point past a whisker is
flagged. A box of zero width gives no flags. Conpair has fixed limits:
contamination WARN from 2% and FAIL from 5% (Tempo's cutoffs),
concordance FAIL below 95% (`786a1fc`, `fdf9107`). During development
the flags were at 3 robust SD and then at the 95th and 99th
percentiles, where the WARN limit could fall inside a whisker.

**Metrics.** `scripts/rsrc/metricInfo.tsv` gives each metric's bad side
and label. The scan for flags covers the Picard metrics (`HSM_`,
`ASM_`), Alfred's duplicate fraction, fastp's Q30 rate and Conpair
(`scanMetrics.txt`), minus the metrics in `anomalyExclude.txt` and those
that repeat another (`redundantMetrics.txt`: |Spearman rho| >= 0.9 in
tumors and normals of the 400 background samples). The summary's key
metrics (`keyMetrics.txt`) are mean coverage, % target bases at 100X
(tumors) or 20X (normals), targets with zero coverage, fold enrichment,
total reads, duplicate fraction and chimeras. The bait-based HsMetrics
are not used, except fold enrichment (`discardMetrics.txt`) (`9a2a833`,
`4214671`, `7bc7c65`).

**Sex check** (`scripts/rsrc/qc_sex.R`, `8f6fa2b`). Sex is called from
the normal's Alfred ChrX and ChrY observed/expected ratios: male when
ChrY >= 0.05 and ChrX <= 0.6, female when ChrY < 0.05 and ChrX >= 0.7,
else unclear. The tumor is checked against its normal on ChrY only,
since tumor ChrX follows copy number. Reported sex comes from
`meta/*_metadata_samples.csv`. In the 400 WES IDT v2 background samples,
female ChrY is at most 0.023 and male at least 0.07, and all 200 pairs
agree.

**Outputs**, all in `post/qc` except the full report:

- `Proj_<no>_qcWESRpt_v1_summary.pdf`: the key metrics, a page on
  concordance and sex, every other metric with a FAIL, a table of every
  flag, and a glossary page (`scripts/rsrc/qc_glossary.R`).
- `Proj_<no>_qcWESRpt_v1_flagged.xlsx`: the table of flags with metric
  IDs and unrounded values.
- `Proj_<no>_qcWESRpt_v1_samples.pdf`: one landscape legal page per
  pair, modeled on Hartwig's QSee report (`d7b24e4` and later): a header
  with the pair's status and its worst FAIL or WARN; a table of QC
  metrics against the background, including FACETS, Tempo's purity, TMB
  and Manta's SV counts (drawn as tumor values) and concordance; target
  coverage, insert size, GC bias and duplicate frequency plots against
  the background band; up to 5 flagged metrics that are not table rows,
  so every flag behind the status is on the page (`dffb800`); and the
  tumor's genes with a missed-variant likelihood above 1% (OncoKB genes,
  IntOGen drivers marked). Then a table of every flag of each pair, and
  a legend and glossary page.
- `out/<ID>/post/qc/Proj_<no>_qcWESRpt_v1_full.pdf`: every metric, an
  internal R&D report. `deliver.sh` never delivers it.

With `-d` the script writes only the pair pages, with a purple box and
an ID on every element, to `_design.pdf`, and the boxes' positions and
sizes in inches to `_design_boxes.xlsx`, for layout work (`bc7b0bb`,
`b0114ba`). The PDFs are written with `cairo_pdf`, since `pdf()` drew
"-" as a minus sign and IDs copied from the PDF did not match.

**Cases** (`10e1d50`):

- One sequencer technology: every output.
- Pairs on NovaSeq X and pairs on NovaSeq 6000: the samples PDF only,
  each pair against the background of its own technology, named in its
  page header.
- No background for the target, every sample of unknown technology, or
  no background samples of the technology: a WARNING, no report, exit 0.
  The delivery then has no exome QC PDF.
- Fatal, so `doPost.sh` fails and the project cannot be delivered as it
  is: a sample with no fastp files, a sample with lanes on both
  technologies, a pair whose tumor and normal differ in technology,
  unknown-technology samples among known ones, or a sample without its
  Picard files in `out/<ID>/post/qc`. The message lists them.
- The script first removes its own outputs of an earlier run, so a
  report not made this time is not delivered from an earlier one.

The project metrics are computed with the database's own readers
(`scripts/qcdb/rsrc/qcdb_project_metrics.R`), so the project and the
background are computed the same way (`3741acf`, `db5ff46`, `c4b3acd`,
`e27a694`).

Tested on Proj_16083_H (3 pairs, NovaSeq X; 1 min, 2.7 GB) and on copies
with renamed fastp files for the mixed, unknown, cross-pair, mixed-lane,
no-fastp, other-target and missing-Picard cases.

---

## 2. Picard QC (`scripts/picardqc/`)

`scripts/hsmetrics/` is renamed `scripts/picardqc/` (`2cf74cb`):

- `doPicardQC.sh` (was `doHsMetrics.sh`) runs one or both Picard tools
  (GATK 4.1.0.0, as in Tempo) on every sample: `-t hs,asm` (default).
  `hs` is CollectHsMetrics with `COVERAGE_CAP 1000`, as in v3.2.3; `asm`
  is CollectAlignmentSummaryMetrics, which Tempo does not run (chimeras,
  mismatch rate, aligned fraction). One SLURM array task per sample and
  tool; outputs that exist are skipped. Output
  `out/<ID>/post/qc/<SAMPLE>.hs_metrics.txt` and `<SAMPLE>.asm.txt`.
- `runPicardQC.sh` (was `runHsMetrics.sh`) runs one task.
- `-w` (`f814856`) submits the array with `sbatch --wait`, then checks
  that every sample has both files; it exits 1 and lists the missing
  files if not.
- `runTempoWESCohort.sh` runs `doPicardQC.sh -w -p <ID>` when nextflow
  exits 0 (`8c6deeb`, `f814856`). The run job now ends only when the
  Picard files are there, and exits 4 if any is missing; the pair
  check's exit 3 takes precedence. In v3.2.3 the run job submitted the
  array and ended at once, and a failure was only printed.

---

## 3. QC background database (`scripts/qcdb/`, `scripts/qcgenes/`)

- `buildQCDb.R` reads the AlignmentSummaryMetrics (`--asm`, default
  `out/<ID>/post/qc`) into `ASM_` columns, takes a `--version` label,
  and stops at the start if the output `.rds` exists (`6b72e6e`).
- It builds one database from several runs (`49a88ba`): `--out` takes a
  comma-separated list, `--pairing`, `--hsmetrics` and `--asm` one value
  per run, `--lims` any number of files. The build stops if a sample is
  in two runs. Samples get `PROJECT_ID`, `SEQ_TECH` and `INSTRUMENT`.
- New tables for the per-pair pages (`c4b3acd`, `49a88ba`):
  `dist$fastp_dup_hist` (fastp duplication histogram per lane),
  `dist$target_gc_bias` (median normalized coverage per 1% GC bin),
  `dist$gene_mvlh` (missed-variant likelihood per tumor and OncoKB
  gene) and `pair_metrics$FACETS_N_HOMDEL_GENES`.
- `scripts/qcdb/makeTargetGC.R` and `runMakeTargetGC.sh` make the GC
  table of the exome targets, on the intervals of Alfred's TC section;
  `assets/qcdb/IDT_Exome_v2_FP_b37_targets.plus5bp.gc.tsv.gz` holds the
  197,379 IDT v2 targets (`f66da1a`).
- `scripts/qcgenes/buildQCGenes.R` builds the gene lists and
  gene-to-target maps for the missed-variant panel from OncoKB, the
  Hartwig driver gene panel, IntOGen and OncoTree. The outputs are not
  in git (OncoKB terms); they are in
  `/data1/core001/work/bic/socci/Resources/QCGenes/<version>`
  (`26903f1`).
- Versions added to the index: `261123b`, the 400 samples of `261123`
  with `ASM_` (`6b72e6e`), and `261127`, now current: the 200 pairs plus
  76 NovaSeq X DMP pairs, 276 pairs and 547 samples, with the new tables
  (`b561f91`). A test build of both runs left the 400 samples and 200
  pairs of `261123b` unchanged in every shared column.

---

## 4. `doPost.sh` and delivery

- `doPost.sh` (`8c59a2a`, `ac2be9c`) runs with `set -eu -o pipefail`,
  runs each R step through `run_step()`, and writes `post_status.txt`
  in the project folder (not delivered): `RUNNING`, then `OK` with the
  steps' WARNING lines, or `FAILED` with the step, its exit code and the
  last 40 lines of its output. It stops at once unless `ASSAY_TYPE` is
  `exome` or `genome`, and repeats the warnings at the end.
- `qcReport01.R`, `qcWESReportV1.R` and `getWGSStats.R` write every QC
  output, PDF and xlsx, to `post/qc` instead of `post/reports`.
  `qcReport01.R` takes the assay; for exomes it writes only the FACETS
  QC table and no `qcRpt01.pdf` (`37f94e4`).
- `deliver.sh` checks, before it writes anything and also with `-n`:
  `post_status.txt` starts with `OK` (`8c59a2a`); `ASSAY_TYPE` is
  `exome` or `genome` (`aa0fac1`); a request form, `README.txt` or
  `REQUEST.txt`, is in the project folder or its parent (`e117faa`);
  and `post/docs/output_<WES|WGS>.pdf` and `.html` exist (`6ab0504`).
- `deliver.sh` never delivers `*_qcWESRpt_v1_full.pdf` (`31ab4dd`), and
  the `Map/sbam` copy also leaves out `*.cram` and `*.crai`
  (`aa0fac1`).
- `bin/readme2yaml.R` reads the first of `README.txt`, `REQUEST.txt`,
  `../README.txt` and `../REQUEST.txt`, since projects are moving to
  `REQUEST.txt`; it exits 1 (was 0) when the project number is not in
  the path. If it fails, `deliver.sh` stops before the permissions
  database step and prints the commands to rerun (`e117faa`).
- `clean.sh` also removes `post_status.txt`, so a cleaned and rerun
  project needs `doPost.sh` again before delivery (`8c59a2a`).
- `doGermlinePost.sh` is disabled: it prints an error and exits 1. It
  copied the somatic output doc, and it has no status file or assay
  check, so `deliverGermline.sh` cannot refuse a failed run. The TO FIX
  list is in its header (`aefc286`).

---

## 5. Output docs and delivery email

- Output docs per assay (`ac2be9c`, `a25d778`): `docs/output_WES.md`
  (layout, Tempo output, `tempo/<no>/post/qc`, the exome QC reports) and
  `docs/output_WGS.md` (layout, Tempo SV output, HRDetect, SVclone, the
  `mapping` folder, the SV and All reports, `qcRpt01` and WGSStats),
  each followed by the shared `docs/output.md` (SNV, FACETS and FACETS
  QC reports, plots, docs, pipeline info). `docs/MAKE_DOCS.sh` builds
  `docs/output_{WES,WGS}.{pdf,html}`, which are committed.
  `docs/output.html` and `output.pdf` are removed.
- `doPost.sh` copies the assay's PDF and HTML to `post/docs` and removes
  `post/pipeline_info/output.html` left by an older run.
- Email templates per assay, `assets/delivery_email_WES.txt` and
  `delivery_email_WGS.txt`, replace `delivery_email_template.txt`
  (`aa0fac1`). The email is a short list of folders (`post/reports`,
  `post/qc`, `post/docs/output_<WES|WGS>.html`, `tempo`, and for WGS
  `mapping`), with GitHub links to the output PDF and `methods.md` at
  the run's release tag; nothing to attach (`6ab0504`, `cdc1e43`,
  `ff25c5a`). It names no files or report versions, so a version bump
  does not touch it.
- Two tags are left: `{MAPPING}` (WGS), kept when the `mapping` folder
  is delivered, and `{QCHEAD}` (WES, the `post/qc` line), dropped when
  that folder is empty (no exome QC PDF and `-r`). `deliver.sh` prints a
  WARNING when an exome project has no QC report and when tags are left
  in the email.

---

## 6. Tempo submodule

No change: still `a7ecd35a` on `devs-iris`.

---

## 7. Documentation

- `docs/methods.md`: the QC paragraph describes the exome QC report (QC
  background of earlier projects with the same target and sequencer,
  WARN at 1.5 IQR and FAIL at 3 IQR, Tukey 1977, Conpair fixed limits),
  the uncapped CollectHsMetrics and CollectAlignmentSummaryMetrics for
  exomes, and the SMap Picard metrics for genomes (`ddb11d1`).
- `docs/output.md`, `output_WES.md`, `output_WGS.md`: see section 5;
  rebuilt for v3.2.4.
- `README.md`: Picard QC after a WES run, `post_status.txt` and
  `deliver.sh`, the per-assay docs and emails (`b8f64e3`, `2a409ab`,
  `ddb11d1`, `f685306`).
- `CLAUDE.md`: the scripts and reports tables, output folders,
  `post_status.txt`, the delivery checks and email tags, the delivery
  docs, `scripts/qcgenes` and the QC code in `scripts/rsrc`
  (`b8f64e3`, `edc6e9c`, `2a409ab`, `0e68ab2`, `ddb11d1`, `e117faa`,
  `f685306`, `383c7ba`, `aefc286`).
- `scripts/picardqc/README.md` (was `scripts/hsmetrics/README.md`),
  `scripts/qcdb/README.md` (several runs, the GC table and gene
  resources, the new tables) and `scripts/qcgenes/README.md` (new).
- `.mailmap` maps the author identities to one (`aba8725`).

---

## 8. Tested on Proj_16083_H

Proj_16083_H (WES IDT v2, 3 pairs, NovaSeq X) was run on 2026-11-28 at
`a282587` (v3.2.3-49). `runTempoWESCohort.sh` submitted the Picard array
(12 tasks, `hs` and `asm`) and the pair check passed; that commit
predates `-w`, so the run job did not wait for the array. `doPost.sh` at
`34d627c` ended `OK`, and the project was delivered (not a dry run) on
2026-11-29.

---

## 9. Known issues open at release

- **Critical** (`00.FIXME.txt`): ClusterSV crashes on samples with many
  SVs, which then have no SV clustering (#5); `filter_regions_bedpe.py`
  reports an OOM as zero overlaps, so the SV report is delivered
  unfiltered (#7).
- **CohortRunMultiQC fails on BAM-input WGS runs** (#8), and its
  `coverage_split.txt` join drops pairs (#9).
- **A WGS `doPost.sh` stops if `getWGSStats.R` finds no metrics** (#10).
  It now ends with `FAILED` in `post_status.txt`, so `deliver.sh`
  refuses the project.
- **`deliverGermline.sh` uses a `readme2yaml.R` outside the repo** (#14),
  so it does not read `REQUEST.txt`.
- **`doGermlinePost.sh` is disabled** until it is brought in line with
  `doPost.sh`; germline results cannot be post-processed with this
  release.
- **CrossValidateSamples drops pairs silently** and matches IDs by
  substring (#28).
- **`doPicardQC.sh -w` has not run inside a live WES run yet.** It was
  tested by hand (job 15323688). On the first WES run, check that the
  run log shows the wait and the file check.
- **The exome QC report has a background for IDT v2 only.** Other
  targets get a WARNING and no QC PDF.
- **The WGS path of the new `doPost.sh` and `deliver.sh`** (status file,
  `post/docs`, WGS email) was tested only with `deliver.sh -n` on test
  folders. Check the first WGS project.

---

## 10. Upgrade notes

- IRIS only. No submodule change.
- Run `doPost.sh` again on any project post-processed before v3.2.4:
  `deliver.sh` needs `post_status.txt` and `post/docs`.
- WES runs made with v3.2.3 or earlier have no `<SAMPLE>.asm.txt`
  (and runs before v3.2.3 no uncapped HsMetrics), so for an IDT v2
  project the exome QC report stops and `doPost.sh` fails. Run
  `<adagio>/scripts/picardqc/doPicardQC.sh -w -p <PROJECT_ID>` from the
  project folder first; it skips the outputs that exist.
- QC reports are now in `post/qc`, not `post/reports`.
- A manual nextflow resume skips the post-run steps; run the pair check
  and `doPicardQC.sh -w` by hand (see `README.md`).
- The email links to the output PDF and `methods.md` at the run's
  release tag, so they work only once the `v3.2.4` tag is pushed.
- Projects may have `README.txt` or `REQUEST.txt`; `deliver.sh` reads
  either.
