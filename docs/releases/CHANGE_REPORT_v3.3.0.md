# Adagio v3.3.0 Change Report

Changes from v3.2.4 (2026-11-29) to v3.3.0 (2026-12-17).

---

## Overview

v3.3.0 is a minor release and the first of the **Miranda** line.
Cordelia ran from v3.0.0 to v3.2.4; the codename changes because
Tempo's FACETS step changed. 29 non-merge commits since v3.2.4, not
counting the release documentation; 6 of them fix problems with the
refit found in the release review (#30, #31, #32; section 11). The
tempo submodule moves from `a7ecd35a` to `bc157f0a` (branch `devs`, 3
commits), its first change since v3.2.1. IRIS is the only supported
cluster.

Headline items:

1. **FACETS refit with a manual dipLogR** (WES). `bin/refitFacets.sh`
   resumes a finished run with Tempo's new `--facetsDipLogR`, so only
   the listed pairs' FACETS fit and what uses it rerun. The reports mark
   these pairs `manual_dipLogR` and always keep them. A failed refit
   blocks delivery.
2. **FACETS for tumors with a normal from another person** (WES).
   `runTempoWESCohort.sh --facets-unmatched=LIST` fits the listed pairs
   in FACETS unmatched mode, through Tempo's new `--facetsUnmatched`.
   The reports mark them `unmatched_normal`, and `doPost.sh` compares
   the list with the Conpair concordance.
3. **Tempo's own FACETS wrapper.** Every pair is now fit by
   `run-facets-wrapper-tempo.R`, a copy of the facets-suite 2.0.8
   wrapper with the unmatched options added. Matched pairs give the
   same results as before, but the first resume of an older run reruns
   FACETS for every pair.
4. **Genome QC report.** `scripts/qcWGSReportV1.R` judges each genome
   sample against fixed limits and writes a summary PDF, one page per
   pair and an xlsx to `post/qc`. It replaces `getWGSStats.R` and the
   genome `qcRpt01.pdf`.
5. **Image cache.** `scripts/pullImages.sh` pulls every Singularity
   image Tempo can use before a run, so the driver job never pulls one.

---

## 1. FACETS refit with a manual dipLogR (`bin/refitFacets.sh`)

New in this release (`2f27e7c`, `78f5605`, `a053384`; checks added in
the release review: `288d769`, `a80f102`, `f48a58c`). From the project
folder:

```
sbatch <adagio>/bin/refitFacets.sh DIPLOGR.csv
bin/doPost.sh   # after it finishes
```

`DIPLOGR.csv` has the header `SAMPLE,DIPLOGR`, SAMPLE the tumor id.

- `scripts/refitFacetsCSV.R` checks the CSV against the run's pairing
  file and merges it into `out/<PID>/runlog/facets_dipLogR.csv`, which
  keeps every manual dipLogR of the project; a value for the same pair
  replaces the old one. The whole list is passed each time, so a later
  refit of other pairs keeps the earlier ones. The merged list is
  written to `facets_dipLogR.csv.new` and moved into place only when
  the refit succeeds (see below).
- The script reads `cmd.sh.log`, refuses genome runs and runs whose
  `WORKDIR` is gone, and reruns the logged `nextflow run` command in
  the `WORKDIR` with this adagio, `-resume`, this project's `out/`, and
  `--facetsDipLogR` in Tempo's format (`TUMOR_ID,NORMAL_ID,DIPLOGR`).
- Tempo sends the listed pairs to the new `DoFacetsRefit` process (the
  fit half of `DoFacets`, from its snp-pileup, with `--dipLogR`); the
  FACETS QC, MAF annotation, MultiQC and cohort steps that use the fit
  rerun. The snp-pileup, alignment and variant calls stay cached.
  Tested on a copy of Proj_17653_D: only the refit pair's FACETS and its
  dependents reran, and a second run with the same CSV was all cached.
- The previous fits of the refit pairs are copied to
  `facets_refit/<DATE>/` first. The refit is appended to `cmd.sh.log`
  (with its own `GTAG:` line); then `nfTraceReport.R` and
  `checkPairOutputs.R` run.
- `DoFacetsRefit` resources in `conf/tempo-wes-iris.config`: 2 CPUs,
  16 GB per attempt, and the `DoFacets` time tiers (2 h first).
- `doPost.sh` copies `facets_dipLogR.csv` to `post/pipeline_info`.
- **A failed refit blocks delivery** (#32). The refit succeeds only if
  Nextflow exits 0 and each refit pair has a `DoFacetsRefit` task that
  ended `COMPLETED` or `CACHED` in this run's trace (the IRIS
  `errorStrategy` ignores a task that fails every attempt, and Nextflow
  then exits 0). Otherwise the script writes
  `out/<PID>/runlog/refit_FAILED.txt`, keeps the old list, removes
  `facets_dipLogR.csv.new` and exits 1; `doPost.sh` fails while that
  file exists, so `deliver.sh` refuses. A refit that succeeds removes
  it.
- **No refit back to an earlier value** (#30). Nextflow does not publish
  a cached task's outputs again, so a pair refit to 0.1, then 0.2, then
  0.1 would keep the 0.2 fit in `out/`. The script records each
  completed fit in `facets_dipLogR_fits.csv` in the run's `WORKDIR`,
  next to the cache, and stops before anything runs if a pair asks for
  an earlier value of the run other than its last. Use a slightly
  different value (0.101).
- A manual resume of a refit project must add `--facetsDipLogR` with
  that file. Without it Tempo uses the default fits again, but takes
  them from its cache without publishing them, so `out/` is left with a
  mix of refit and default results (`README.md`).
- A new run in the project folder stops while `facets_dipLogR.csv` or
  `refit_FAILED.txt` is in `out/<PID>/runlog` (#31): the new run fits
  every pair with the default dipLogR, but the reports would read the
  old list. Run `clean.sh` first.

---

## 2. FACETS for tumors with a normal from another person

New in this release (`e9f2bcb`, `d79786f`, `a3f9dd8`, `a7d2527`,
`bab0250`, `df93eed`). FACETS takes the patient's heterozygous SNPs from
the normal; when the normal is another person's (another patient's
normal or a pooled normal), name the tumor when starting the run:

```
sbatch <adagio>/bin/runTempoWESCohort.sh --facets-unmatched=UNMATCHED.csv \
    PROJECT_ID MAPPING.tsv PAIRING.tsv
```

- The list is a CSV with the header `SAMPLE` or `SAMPLE,HET_THRESH`, or
  `all`. `scripts/facetsUnmatchedCSV.R` checks it against the pairing
  file before the run starts and writes it in Tempo's format
  (`TUMOR_ID,NORMAL_ID,HET_THRESH`, default threshold 0.05) to
  `out/<PID>/runlog/facets_unmatched.csv`; `cmd.sh.log` gets a
  `FACETS_UNMATCHED:` line. Tempo also checks it: threshold above 0 and
  below 0.5, not 0.25 (which facets replaces by 0.10), and every listed
  pair in the run.
- The script stops if the facets workflow is not run, on an empty value
  (`--facets-unmatched=`), and when a `facets_unmatched.csv` from an
  earlier run of the project folder exists and the option is not given.
- For a listed pair FACETS runs in unmatched mode: a SNP is
  heterozygous if its tumor allele fraction is between `HET_THRESH` and
  1 - `HET_THRESH` at a tumor depth of 50 or more; the normal is used
  for the read depth ratio only. Each pair is fit once, by `DoFacets`.
  The `.out` files of such a pair say
  `# unmatched = TRUE, het.thresh <value>`.
- The list affects FACETS and what uses its fit (MAF annotation, cohort
  files, and the purity and ploidy that `lohhla` takes from it), not
  variant calling. It cannot be added to a finished run.
- `refitFacets.sh` passes the run's list again, so a listed pair is
  refit in unmatched mode, and stops if the run was started with a list
  and the file is gone (`a7d2527`).
- `scripts/checkFacetsNormals.R <ASSAY>`, run by `doPost.sh`, compares
  the list with Conpair concordance: a WARNING for a pair below 95% that
  is not listed (check the sample identity first: a sample swap gives
  the same low concordance; for genomes, unmatched mode is not
  available), for a listed pair at 95% or more, and for a pair that
  could not be checked. It never changes the list; the WARNING lines
  reach `post_status.txt` and do not fail `doPost.sh`.
- `doPost.sh` copies `facets_unmatched.csv` to `post/pipeline_info`.
- Limits of the fit, stated in `README.md` and `docs/output.md`: LOH is
  the most reliable result, except in a very pure tumor (purity above
  about 0.9) and in a tumor with no LOH, where the purity can come out
  much too low; purity and ploidy are less certain than for a matched
  pair; the contamination check of FACETS QC cannot fail.

---

## 3. The FACETS lists in the reports

- `scripts/rsrc/facets_rules.R`: a pair refit with a manual dipLogR
  always passes the FACETS sample rule (`facets_sample_pass()` takes
  `manual_dipLogR`); pairs with no list get the same result as before.
  `read_manual_diplogr()` and `read_unmatched_normal()` share
  `read_facets_pair_list()`. The unmatched list is a label only and does
  not change the rule. `test_facets_rules.R` tests the rule and both
  readers on fixtures in `scripts/rsrc/test_data/facets_rules` (`2f27e7c`,
  `d79786f`, `bab0250`).
- The SNV, FACETS, FACETS QC and All reports gain `manual_dipLogR` and
  `unmatched_normal` columns, and their versions go up:

| Report | Script | New file | Was |
|--------|--------|----------|-----|
| SNV | `report01.R` | `*_SNV_Report01_v5.xlsx` | v4 |
| FACETS | `reportFacets01.R` | `*_facets_v6.xlsx` | v5 |
| FACETS QC | `qcReport01.R` | `*_facetsQCRpt_v2.xlsx` | v1 |
| All (WGS) | `reportAll.R` | `*_All_Report01_v3.xlsx` | v2 |

- `deliver.sh -r` skips the new FACETS report names (comment updated).

---

## 4. Genome QC report (`scripts/qcWGSReportV1.R`)

New in this release (`3b4f0c8`, `6574c5d`, `774eab0`, `3b8383b`,
`f2b6681`, `bfc84eb`, `6b3f2f9`, `49ccf17`, `ee1219d`, `e741e0e`). The
genome counterpart of the exome report, with its look and page
structure. There is no QC background for genomes, so each metric is
judged on its own against a fixed limit (`scripts/rsrc/qc_wgs_metrics.R`):

| Metric | WARN | FAIL | Source of the limit |
|--------|------|------|---------------------|
| Mean coverage | below 80x tumor, 30x normal (`--coverage=T,N`) | none | adagio |
| Chimeric pairs | above 1% | above 5% | wgsTriage |
| Soft-clipped bases | above 1% | above 5% | wgsTriage |
| PCT read aligned (mean aligned read length / mean read length) | below 98% | below 95% | wgsTriage |
| Bases excluded for read overlap | above 10% | none | wgsTriage |
| Bases excluded, total | above 35% | none | wgsTriage |
| Insert size ratio (tumor vs normal median) | none | above 1.5 | adagio |
| Conpair contamination | from 2% | from 5% | exome report |
| Conpair concordance | none | below 95% | exome report |

- **Inputs.** Picard CollectWgsMetrics, CollectAlignmentSummaryMetrics
  and CollectInsertSizeMetrics of the Map stage (SMap or Sarek):
  `<MapDir>/out/metrics/<SAMPLE>/<SAMPLE>.{wgs,asm,ism}.txt`, MapDir
  being the sample's BAM path in the run's BAM mapping file before
  `/sbam/`, so a normal from another project is found in that project's
  Map folder; `--metrics=DIR` names folders to look in first. Conpair,
  Alfred (the sex check of the exome report, `qc_sex.R`), FACETS, Tempo
  and Manta from `out/<ID>`.
- **Outputs** in `post/qc`: `Proj_<no>_qcWGSRpt_v1_summary.pdf` (the
  metrics with limits, with the WARN and FAIL ranges shaded; the
  concordance and sex page; the metrics without limits; a table of every
  flag; pairs with no Conpair output; a glossary),
  `Proj_<no>_qcWGSRpt_v1_samples.pdf` (one landscape legal page per pair:
  a table of the pair's metrics with limit lines, Picard's coverage and
  insert size histograms, and the copy number and mutation rows under
  them; then a table of every flag, and a legend and glossary), and
  `Proj_<no>_qcWGSRpt_v1_metrics.xlsx` (`Samples`, `Pairs`, `Flagged`,
  and `MissingPairs` when a pair has no Conpair output).
- **Cleanup.** Each run first removes its own earlier outputs and the
  `WGSStats_v1` xlsx and PDF of `getWGSStats.R`.
- **Fatal**, so `doPost.sh` fails and the project cannot be delivered as
  it is: a sample not in the BAM mapping file, or without one of its
  three Picard files. The message has one block per kind of missing file
  (the Picard tool, what the report needs it for, each sample and the
  path looked for), and the error line repeats each problem in one line,
  so the cause shows in the 40 lines `post_status.txt` keeps (`f2b6681`).
- **Layout.** The pair page puts the copy number and mutation rows in a
  second table under the plots; text and marks are 1.3 times the exome
  page's; flag rings are one third as thick; multi-row blocks have
  stripes (`49ccf17`). The summary panels have no rings: the shading
  shows the flagged samples, which are still labeled (`e741e0e`).
  `ASM_PCT_READ_USED` is labeled "PCT read aligned", not "Read length
  aligned" (`6b3f2f9`).
- `doPost.sh` runs it for genomes before `reportSV01.R` and no longer
  runs `getWGSStats.R`. `qcReport01.R` writes no QC PDF for either assay
  now (genomes had `qcRpt01.pdf`) and removes one left by an earlier run
  (`774eab0`).

---

## 5. Exome QC report: changes from the shared code

The genome report reuses the exome report's page code. The changes for
it are off by default, and the exome pages were checked pixel for pixel
against an earlier run (`49ccf17`). Two changes do reach the exome
report:

- **Limit lines** on the per-pair pages of both reports are solid lines
  across their row (a tumor's from the middle of the row up, a normal's
  from the middle down, a pair's or a shared limit across the whole
  row), width 0.4, where they were short dotted ticks. The pair
  glossaries call the mark "Limit line" (`ee1219d`).
- **Sex table** of the concordance page: the Status wraps at 38
  characters and the rows fit 6 lines, so long statuses no longer run
  off the page or overlap the legend (`3b4f0c8`).

API changes for code that calls the shared files: `concordance_pages()`
(`qc_plots.R`) drops `maxRows` and takes `panelFn`, and draws
`PAIR_INSERT_RATIO` as a pair metric; `text_block`, `box_block`,
`table_header` and `mirror_plot` (`qc_pair_page.R`) take `sizeScale`,
`ringScale` and `stripes`; `axis_left_edge()` moves to `qc_pair_page.R`;
`sex_rules_text(background = FALSE)` (`qc_sex.R`).

---

## 6. `doPost.sh` and delivery

- Runs `qcWGSReportV1.R` for genomes and `checkFacetsNormals.R <ASSAY>`
  for both assays; no longer runs `getWGSStats.R`.
- Fails at once, with `post_status.txt` `FAILED`, while
  `out/*/runlog/refit_FAILED.txt` exists (a failed `refitFacets.sh`,
  section 1), so the project cannot be delivered.
- Copies `facets_dipLogR.csv` and `facets_unmatched.csv` from
  `out/<PID>/runlog` to `post/pipeline_info`, after removing copies an
  earlier run left there.
- `deliver.sh` is unchanged except for the `-r` comment. The delivery
  email links the output PDF and `methods.md` at the tag in the last
  `GTAG:` line of `cmd.sh.log`, which after a refit is the adagio that
  ran the refit.

---

## 7. Tempo submodule

`a7ecd35a` to `bc157f0a`, branch `devs` (`git describe`:
`cordelia-01-12-gbc157f0a`). Details in `CHANGELOG_TEMPO.md`.

- `c71c1adf`: `--facetsDipLogR` and the `DoFacetsRefit` process; the
  fit `publishDir` of `DoFacets` skips listed pairs, so a cached
  `DoFacets` does not republish the default fit on `-resume`.
- `3929c69b`: `--facetsUnmatched`; `run-facets-wrapper-tempo.R` in
  `containers/facets-suite-preview-htstools`, run inside the unchanged
  image, for every pair of `DoFacets` and `DoFacetsRefit`. The
  `DoFacets` script block changed, so its cache from earlier runs is not
  reused.
- `bc157f0a`: the wrapper stops if the installed facetsSuite is not
  2.0.8 (it has its own copy of `run_facets`), and every difference from
  the image's wrapper has a comment starting `Tempo:`. A matched and an
  unmatched pair gave the same results as before.
- `.gitmodules` tracks `devs`, which replaces `devs-iris` and
  `devs/iris`; both were deleted from `soccin/tempo` on 2026-12-17
  (`119afec`). `git submodule update --remote` fails in adagio v3.2.4 or
  older; a normal clone or `git submodule update --init` still works. A
  tempo clone made before needs `git fetch --prune`.

---

## 8. Image cache (`scripts/pullImages.sh`)

New (`707b45e`). A SLURM job that pulls every image Tempo can use
(docker images in `tempo/conf/containers.config`, https SIF images in
`tempo/modules`) into `NXF_SINGULARITY_CACHEDIR`, named as Nextflow's
`SingularityCache` names them. A pull inside the Nextflow driver job
runs on 4 CPUs with temp space on `/scratch` and can exceed
`singularity.pullTimeout` (20m) for a large image. Cached images are
skipped; each pull writes a hidden `.part` file and renames it; `-n`
lists each image as CACHED or MISSING without pulling; `-c` sets the
cache; temp space is `/localscratch/$USER/adagio_pull/$SLURM_JOB_ID`;
it refuses to pull outside a SLURM job and exits 1 if a pull fails.

---

## 9. Documentation

- `README.md`: the two FACETS sections (unmatched normals, refit) and
  the manual resume of a project with FACETS lists.
- `docs/output.md`: the `manual_dipLogR` and `unmatched_normal` columns,
  an "Unmatched normals" note on the limits of such fits, and the two
  lists in `pipeline_info`. `docs/output_WGS.md`: the genome QC report
  and its limits, replacing `qcRpt01` and WGSStats. Both output docs
  name the new report versions and are rebuilt for v3.3.0.
- `docs/methods.md`: the manual dipLogR refit, FACETS unmatched mode and
  its het SNP rule, genome QC with fixed limits; Tempo commit `bc157f0`.
- `docs/DESCRIPTION_ALL_REPORT.md`, `DESCRIPTION_FOCAL_GENES.md`,
  `METHODS_CNV_GENES.md`: the sample rule passes manual dipLogR fits;
  `facets_v6`.
- `docs/install.md`: the `devs` branch and `pullImages.sh`.
- `CLAUDE.md`: the new scripts and rsrc files, report versions, the
  `doPost.sh` steps, `pullImages.sh`.
- `ISSUE_BugFix_08_TempoTincDroppedDriverCalls.md` (`740e0ec`,
  `ccf5ca6`): on Proj_17495_J the normal holds tumor DNA (Oncoanalyser
  TINC 0.35), Mutect2 marks true somatic calls (TP53 p.R363M, ATM
  p.K2363*) `artifact_in_normal`, and Tempo's merge keeps Mutect2's
  FILTER for calls Strelka2 passes, so they are dropped. Conpair does
  not detect it. Options listed, none chosen.

---

## 10. Tested

- **Genome QC report.** `doPost.sh` ended `OK` on Proj_17495_J (1 pair)
  on 2026-12-11 at `v3.2.4-10-g49ccf17` with local changes, and on
  Proj_17929 (2 cell line tumors sharing a normal whose BAM is in
  Proj_17929_E's Map folder, so its Picard files were found there) on
  2026-12-14 at `b7608ac`, which has every genome QC commit of this
  release. Both ran before the FACETS report versions changed, so their
  `post/qc` has `facetsQCRpt_v1`.
- **FACETS refit.** On a copy of Proj_17653_D (`78f5605`): only the
  refit pair's FACETS and its dependents reran; a second run with the
  same CSV was all cached.
- **Refit checks from the review** (#30, #31, #32), on toy inputs only,
  not on a real refit: the trace check and fit recording on 8 fake
  traces (completed, cached, a retry that completed, all attempts
  failed, one of two pairs failed, a refit only in an older trace, a
  similar pair id, Nextflow failing after one pair completed); the
  earlier-value check on 9 toy lists, including a rerun of the same CSV
  after a failed refit; `doPost.sh` ending `FAILED` on a toy project with
  `refit_FAILED.txt`; `runTempoWESCohort.sh` stopping on each leftover
  file before any job or folder is made.
- **Unmatched mode.** Run on Proj_17653_D (WES). In Tempo, a matched and
  an unmatched pair gave the same fits with the final wrapper
  (`bc157f0a`) as before it.
- `scripts/rsrc/test_facets_rules.R` passes.

---

## 11. Found in the release review, open at release

From the review of `v3.2.4..v3.3.0` on 2026-12-17. Three are fixed in
this release (#30, #31, #32); the others are open.

- **A genome pair page fails on a log axis with no positive value**
  (#29). In
  the pair table, a block on a log axis whose values are all 0 or
  missing stops `qcWGSReportV1.R` (`'from' must be a finite number`,
  or `attempt to set an attribute on NULL`), so `doPost.sh` fails and
  the project cannot be delivered. The genome pages pass no background
  boxes (`EMPTY_BOXES`, `qc_wgs_plots.R`), so only the values set the
  axis range; the exome pages are not affected. Triggers: a pair with 0
  Manta PASS SVs; a run without the `sv` workflow (no Manta column, so
  every pair); a pair with no FACETS output; a pair with no TMB.
  Reproduced on toy input with the report's code and with a minimal
  ggplot2 plot of the same scales. Not seen on Proj_17495_J or
  Proj_17929, whose pairs have SVs, FACETS and TMB.
- **Fixed (#30): a refit to a value used before left the wrong fit in
  `out/`.** Nextflow 25.10.4 does not overwrite published files from
  cached tasks (`overwrite = !task.cached`). Refit pair A with 0.1, then
  0.2, then 0.1 again: the third run took `DoFacetsRefit` and its
  downstream tasks from the cache of the first, so `out/` kept the 0.2
  fit, QC and annotated MAF while the list said 0.1. Found by reading
  the Nextflow source; not run. `refitFacets.sh` now records each
  completed fit in `facets_dipLogR_fits.csv` in the run's `WORKDIR`,
  next to the cache, and stops before anything runs if a pair asks for
  one of its earlier values other than its last (asking for the last
  one again is a cache hit with nothing to publish, and is allowed).
  For the same reason a manual resume without `--facetsDipLogR` does
  not put the default fits back in `out/`; `refitFacets.sh` and
  `README.md` said it did, and now say to always pass the list.
- **Fixed (#31): a new run in a refit project folder kept the old
  dipLogR list.** A new run fits every pair with the default dipLogR,
  yet the reports read the old list: the old pairs were marked
  `manual_dipLogR` and always passed the sample rule, `doPost.sh`
  delivered the old list, and the next refit merged the old values in.
  `runTempoWESCohort.sh` now stops, before anything runs, if
  `out/<PID>/runlog/facets_dipLogR.csv` or `refit_FAILED.txt` is
  there; `clean.sh` removes them.
- **Fixed (#32): a refit that fails on every attempt was reported as
  done.** With IRIS's `errorStrategy` (`ignore` after the last retry)
  Nextflow exits 0; the old default fit stayed in `out/` labeled
  `manual_dipLogR`, and the pair's mutations dropped out of the rerun
  cohort `mut_somatic.maf`. Now `refitFacets.sh` checks this run's trace
  for a `DoFacetsRefit` task of each refit pair that ended `COMPLETED`
  or `CACHED`. If one is missing, or Nextflow exits non-zero, it writes
  `out/<PID>/runlog/refit_FAILED.txt`, keeps the old list, removes
  `facets_dipLogR.csv.new` and exits 1, and `doPost.sh` fails while the
  file exists, so the project cannot be delivered. A refit that
  succeeds removes the file.
- **A genome project whose BAMs were not made by our Map stage cannot
  pass `doPost.sh`** (#10 in a new form). `getWGSStats.R` no longer
  runs, but `qcWGSReportV1.R` stops when a sample has no Map-stage
  Picard files, and `doPost.sh` cannot pass `--metrics`. This covers
  BAMs from `bin/makeTempoBams.sh` (paths `out/<PID>/bams/...`, no
  `/sbam/`) and BAMs from elsewhere. It now stops before `reportSV01.R`,
  `reportFacets01.R`, `checkFacetsNormals.R` and `reportAll.R`. There
  is no workaround without a code change: `qcWGSReportV1.R --metrics`
  works by hand, but `doPost.sh` runs it again without the option.
- **A refit can switch a pair to unmatched mode** (#34). `refitFacets.sh`
  passes `facets_unmatched.csv` whenever it exists, even when the logged
  command had no `--facetsUnmatched`. This happens if a second run
  started with a list was killed before it wrote `cmd.sh.log`, leaving
  the first run's log next to the new list.
- **The refit uses the pairing file named in the logged command**
  (#34), not the copy in `out/<PID>/runlog`. If that file was edited
  after the run, the resume and the pair check use the edited one.
- **`pullImages.sh` likely always exits 1** (#36).
  `tempo/conf/containers.config` names `quay.io/wtsicgp/ascatNgs:4.4.0`;
  docker references must be lowercase, so that pull should fail every
  time. adagio never uses it (`--svcnv ascat` only). Not run on this
  host. `sachet/polysolver:v4` (hlatyping and neoantigen only) is also
  missing from the cache.
- **The `DoFacets` cache key follows the wrapper folder's path and
  mtime** (#37), not the wrapper's content (Tempo is run from a local
  path). A git update that rewrites any file in
  `containers/facets-suite-preview-htstools/`, or a refit from another
  adagio checkout, reruns FACETS for every pair; an in-place edit that
  keeps the folder's mtime is not seen.
- **No range check on DIPLOGR** (#34). `refitFacetsCSV.R` and Tempo's
  reader accept `Infinity`, which reaches FACETS; `Inf` passes R and is
  rejected by Tempo after the archive copy. Tempo's reader also accepts
  a `NaN` HET_THRESH, which adagio's check rejects first. A refit whose
  FACETS fails on such a value is now caught by the #32 check.
- **`--facets-unmatched=all` with a duplicated pairing row** (#35)
  writes the pair twice; Tempo stops with "listed more than once" after
  the job starts.
- `deliver.sh` says the email links the docs at the tag "the run was
  built from"; after a refit it is the refit's tag (section 6) (#39).
- `qcReport01.R` exits 0 when `out/` does not hold exactly one project
  folder, so `doPost.sh` goes on without a FACETS QC table (#38). This
  was in v3.2.4 too; the lines were edited in this release.
- The genome pair table formats its count cells with one `format()`
  call over all values (#40). If every large value had few significant
  digits (round test numbers such as 1.2e9 reads), counts would print
  as `4.0e+01`. Real read counts have 10 significant digits, so R keeps
  fixed notation; the Proj_17929 pages show `915` and `2,262`.
- `ISSUE_BugFix_08_TempoTincDroppedDriverCalls.md` is a note for one
  project at the top of the repo. It refers to an
  `ISSUE_BugFix_00_INDEX.md` that is not in the repo, and the problem it
  describes (Tempo drops true calls when the normal holds tumor DNA) is
  now #41.

---

## 12. Known issues carried over

- **Critical** (`00.FIXME.txt`): ClusterSV crashes on samples with many
  SVs, which then have no SV clustering (#5); `filter_regions_bedpe.py`
  reports an OOM as zero overlaps, so the SV report is delivered
  unfiltered (#7).
- **CohortRunMultiQC fails on BAM-input WGS runs** (#8), and its
  `coverage_split.txt` join drops pairs (#9).
- **`deliverGermline.sh` uses a `readme2yaml.R` outside the repo** (#14).
- **`doGermlinePost.sh` is disabled** until it is brought in line with
  `doPost.sh`.
- **CrossValidateSamples drops pairs silently** and matches IDs by
  substring (#28).
- **The exome QC report has a background for IDT v2 only.**
- **The tempo commit has no tag** (#25 asks for a tag on `a7ecd35a`;
  the commit is now `bc157f0a`).

---

## 13. Upgrade notes

- IRIS only. Update the submodule: `git submodule update --init`. A
  tempo clone made before 2026-12-17 needs `git fetch --prune`, since
  `devs-iris` and `devs/iris` are gone.
- Run `sbatch scripts/pullImages.sh` once to fill the image cache.
- **Older runs.** The first resume of a run started with v3.2.4 or
  older, for example its first `refitFacets.sh`, reruns the snp-pileup
  and FACETS fit of every pair (same results). Only the refit pairs'
  earlier fits are copied to `facets_refit/`.
- **Genomes.** `doPost.sh` needs the Map stage's three Picard files for
  every sample, found from the BAM paths (the part before `/sbam/`); it
  fails without them (section 11). The `WGSStats_v1` and `qcRpt01.pdf`
  files of an earlier run are removed.
- **New runs in a refit folder**: `runTempoWESCohort.sh` stops while
  `runlog/facets_dipLogR.csv` or `refit_FAILED.txt` is there; run
  `clean.sh` first (section 1).
- **Refits.** If `refitFacets.sh` exits 1, `doPost.sh` fails until a
  refit succeeds; read `runlog/refit_FAILED.txt`. A pair cannot go back
  to an earlier value of the run other than its last; use a slightly
  different one (section 1). Runs refit before v3.3.0 have no record of
  their earlier fits, so this check starts empty for them.
- The email links the output PDF and `methods.md` at the run's release
  tag, so they work only once the `v3.3.0` tag is pushed.
