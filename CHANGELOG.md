# Changelog

## v3.3.1 [2026-12-23] - Miranda Patch: Oncogenic Splice Variants in the SNV Report

Patch release. Changes the SNV and All reports, and where `doPost.sh`
looks for the genome QC files. The tempo submodule is unchanged at
`bc157f0a` (branch `devs`).

### Added
- `scripts/rsrc/snv_rules.R`: `is_reported_snv()`, the only definition
  of which variants go in the Mutations sheet of the SNV report and
  count as SNVs in the All report, where `report01.R` and `reportAll.R`
  each had a copy. Tested by `scripts/rsrc/test_snv_rules.R`.
- `HGVSc` column (coding change) in the Mutations sheet, after
  `Alteration`, which is blank for a variant with no protein change.

### Changed
- Report versions go up: `*_SNV_Report01_v6.xlsx` (was v5),
  `*_All_Report01_v4.xlsx` (was v3).
- `NonSyn Mutation Count` (SNV report) and `NumSNV` (All report)
  include the added splice variants. A `Splice_Region` variant is not
  counted in `NumSNV_LoF`, because its effect on splicing is not known.
- `doPost.sh` (genomes) passes `--metrics=Map/out/metrics` to
  `qcWGSReportV1.R` when the project folder has that folder, so its
  Picard files are read first. Files not found there are still looked up
  from the BAM paths of the run's mapping file [`2913555`]
- Docs: the new rule, the `HGVSc` column and what the OncoKB label of a
  splice region variant means (`docs/output.md`, `methods.md`,
  `DESCRIPTION_ALL_REPORT.md`), the report versions, and `CLAUDE.md`.

### Fixed
- The SNV and All reports dropped splice region variants that OncoKB
  labels oncogenic, because they are synonymous or have no
  `HGVSp_Short`. A `Splice_Region` or `Splice_Site` variant whose
  `oncogenic` is `Oncogenic`, `Likely Oncogenic`, `Predicted Oncogenic`
  or `Resistance` is now kept. Everything the reports kept before is
  still kept.

### Known limits
- A splice variant with no protein change and no oncogenic label is
  still left out of the report. It remains in the MAF.
- A labeled TERT `5'UTR` variant is still left out. The annotator
  labels TERT `5'Flank` and `5'UTR` rows as promoter mutations, but the
  report rule keeps only `5'Flank`, as before.
- The OncoKB annotator stores its answers by gene, protein change and
  tumor type, so within one MAF every variant of a gene with no protein
  change gets the answer of the first one. A splice region variant can
  therefore lack its label and be left out. In whole-genome MAFs this
  is expected to be common, since an intronic or flank variant of the
  same gene usually comes first. The fix belongs in the Tempo
  annotation step (#43). The reverse error, an intronic, UTR or flank
  variant with an oncogenic label it should not have, is why the rule is
  limited to the two splice classes.

See `docs/releases/CHANGE_REPORT_v3.3.1.md` for the full release narrative.

## v3.3.0 [2026-12-17] - Miranda: FACETS Refit and Unmatched Normals, Genome QC Report

Minor release and the first of the Miranda line; Cordelia ran from
v3.0.0 to v3.2.4. The codename changes because Tempo's FACETS step
changed: every pair is now fit by Tempo's own copy of the facets-suite
wrapper, which adds FACETS unmatched mode. 29 commits since v3.2.4,
not counting the release documentation; 6 of them fix problems found
in the release review (#30, #31, #32).
Tempo submodule `a7ecd35a` to `bc157f0a` (branch `devs`, 3 commits; see
`CHANGELOG_TEMPO.md`). IRIS only.

### Added
- `scripts/qcWGSReportV1.R`: genome QC report, the counterpart of the
  exome report with its look and page structure. No QC background
  exists for genomes, so each metric is judged on its own against a
  fixed limit (`scripts/rsrc/qc_wgs_metrics.R`): mean coverage WARN
  below 80x tumor and 30x normal (`--coverage=T,N`); wgsTriage's limits
  for chimeric pairs and soft-clipped bases (WARN above 1%, FAIL above
  5%), PCT read aligned (WARN below 98%, FAIL below 95%), read overlap
  (WARN above 10%) and total excluded bases (WARN above 35%); insert
  size ratio of tumor and normal FAIL above 1.5; the exome report's
  Conpair limits. Reads the Map stage's Picard `.wgs`, `.asm` and `.ism`
  files from `<MapDir>/out/metrics/<SAMPLE>/`, MapDir being the BAM
  path before `/sbam/` (`--metrics=DIR` to look elsewhere first).
  Writes `post/qc/Proj_<no>_qcWGSRpt_v1_summary.pdf` (shaded WARN and
  FAIL ranges on the summary panels), `_samples.pdf` (one page per
  pair) and `_metrics.xlsx`; removes its earlier outputs and the old
  `WGSStats_v1` files first. Fatal, with one message block per kind of
  missing file: a sample not in the BAM mapping file or without one of
  its three Picard files [`6574c5d`, `f2b6681`, `bfc84eb`, `6b3f2f9`,
  `49ccf17`, `e741e0e`]
- Its code in `scripts/rsrc/`: `qc_wgs_metrics.R` (metrics, limits,
  Picard readers, `PICARD_FILE_INFO`), `qc_wgs_plots.R` (summary panels
  and pair pages) and `qc_wgs_glossary.R` [`6574c5d`, `f2b6681`]
- `bin/refitFacets.sh DIPLOGR.csv` (WES): refit FACETS for some pairs
  with a manual dipLogR (CSV `SAMPLE,DIPLOGR`, SAMPLE the tumor id) by
  resuming the run in its `WORKDIR` with Tempo's new `--facetsDipLogR`.
  Only the refit pairs' fit and what uses it rerun. Every manual dipLogR
  of the project is kept in `out/<PID>/runlog/facets_dipLogR.csv`
  (`scripts/refitFacetsCSV.R` checks and merges the CSV) and passed each
  time. The previous fits are copied to `facets_refit/<DATE>/`; the
  refit is appended to `cmd.sh.log`. Refuses genome runs and runs whose
  `WORKDIR` is gone [`78f5605`]
- `runTempoWESCohort.sh --facets-unmatched=LIST` (WES): tumors whose
  normal is from another person. LIST is a CSV with the header `SAMPLE`
  or `SAMPLE,HET_THRESH` (SAMPLE the tumor id), or `all`. For a listed
  pair FACETS runs in unmatched mode (het SNPs from the tumor allele
  fraction, default threshold 0.05) through Tempo's new
  `--facetsUnmatched`; other pairs are fit as before.
  `scripts/facetsUnmatchedCSV.R` checks the list against the pairing
  file before the run starts and writes
  `out/<PID>/runlog/facets_unmatched.csv`. `cmd.sh.log` has a new
  `FACETS_UNMATCHED:` line. An empty value (`--facets-unmatched=`)
  stops the script, and so does a `facets_unmatched.csv` left by an
  earlier run when the option is not given [`e9f2bcb`, `a7d2527`]
- `refitFacets.sh` passes the run's `facets_unmatched.csv` again, so a
  listed pair is refit with a manual dipLogR in unmatched mode. It
  stops if the run was started with a list and that file is gone
  [`e9f2bcb`, `a7d2527`]
- `scripts/checkFacetsNormals.R <ASSAY>`, run by `doPost.sh`: a WARNING
  for a pair with Conpair concordance below 95% that is not in the list
  (it says to check the sample identity first, and for genomes that
  unmatched mode is not available), for a listed pair at 95% or more,
  and for a pair that could not be checked (no concordance value, or a
  listed pair with no Conpair file). The WARNING lines do not fail
  `doPost.sh`; an R error in the script does [`d79786f`, `bab0250`]
- `manual_dipLogR` and `unmatched_normal` columns in the SNV, FACETS,
  FACETS QC and All reports. `read_manual_diplogr()` and
  `read_unmatched_normal()` in `scripts/rsrc/facets_rules.R` share one
  reader, `read_facets_pair_list()`; `test_facets_rules.R` tests both
  on the fixtures in `scripts/rsrc/test_data/facets_rules` [`2f27e7c`,
  `d79786f`, `bab0250`]
- `doPost.sh` copies `facets_dipLogR.csv` and `facets_unmatched.csv` to
  `post/pipeline_info`. It first removes copies left there by an
  earlier run of the project folder, so a run with no list does not
  deliver an old one [`78f5605`, `d79786f`, `bab0250`]
- `DoFacetsRefit` resources in `conf/tempo-wes-iris.config`: 2 CPUs,
  16 GB per attempt, the `DoFacets` time tiers [`78f5605`]
- `scripts/pullImages.sh`: a SLURM job that pulls every Singularity
  image Tempo can use (docker images in `tempo/conf/containers.config`,
  https SIF images in `tempo/modules`) into the run scripts' image
  cache, named as Nextflow names them, so Nextflow never pulls an image
  in the driver job, where a large image can exceed
  `singularity.pullTimeout` (20m). Skips cached images; writes to a
  `.part` file and renames it; `-n` lists each image as CACHED or
  MISSING without pulling; `-c` sets the cache; temp space in
  `/localscratch/$USER/adagio_pull/$SLURM_JOB_ID`; exits 1 if a pull
  fails [`707b45e`]
- `ISSUE_BugFix_08_TempoTincDroppedDriverCalls.md`: Proj_17495_J, where
  the normal holds tumor DNA (Oncoanalyser TINC 0.35), Mutect2 marks
  true somatic calls (TP53 p.R363M, ATM p.K2363*) `artifact_in_normal`,
  and Tempo's merge drops them although Strelka2 passes them. Options
  listed, none chosen [`740e0ec`, `ccf5ca6`]

### Changed
- FACETS sample rule (`scripts/rsrc/facets_rules.R`): a pair refit with
  a manual dipLogR always passes. `facets_sample_pass()` takes a third
  argument, `manual_dipLogR`. Pairs with no list get the same result as
  before. Report versions go up: `*_SNV_Report01_v5.xlsx` (was v4),
  `*_facets_v6.xlsx` (was v5), `*_facetsQCRpt_v2.xlsx` (was v1),
  `*_All_Report01_v3.xlsx` (was v2) [`2f27e7c`]
- FACETS is now run through Tempo's copy of the facets-suite wrapper
  (`run-facets-wrapper-tempo.R`) for every pair. The output files of a
  matched pair are the same as before. For a listed pair the `.out`
  files say `# unmatched = TRUE, het.thresh <value>`. A project started
  before this change reruns the snp-pileup and the FACETS fit of all
  its pairs once when it is next resumed (for example by
  `refitFacets.sh`), with the same results; `refitFacets.sh` copies
  only the refit pairs' earlier fits to `facets_refit/` [`e9f2bcb`,
  `a7d2527`]
- Tempo submodule `a7ecd35a` to `bc157f0a`: `feat/facets-diplogr-01`,
  then `feat/facets-unmatched-01` (see `CHANGELOG_TEMPO.md`) [`78f5605`,
  `e9f2bcb`, `a7d2527`]
- Tempo tracking branch in `.gitmodules` is now `devs`, which replaces
  `devs-iris` and `devs/iris` [`119afec`]
- `doPost.sh` runs `qcWGSReportV1.R` for genomes, before
  `reportSV01.R`, and no longer runs `getWGSStats.R` [`774eab0`]
- `qcReport01.R` writes no QC PDF for either assay (genomes got
  `qcRpt01.pdf` in v3.2.4); it keeps the FACETS QC table and
  `facetsFailedSamples`, and removes a `qcRpt01.pdf` left by an earlier
  run [`774eab0`]
- Per-pair QC pages of both reports: each limit is a solid line across
  its row (a tumor's from the middle of the row up, a normal's from the
  middle down, a pair's or a shared limit across the whole row), width
  0.4, where they were short dotted ticks; the pair glossaries call it
  "Limit line" [`ee1219d`]
- Shared QC page code for the genome report, off by default so the
  exome pages are unchanged: `text_block`, `box_block`, `table_header`
  and `mirror_plot` (`qc_pair_page.R`) take size, ring and stripe
  options, and `axis_left_edge()` moves there; `concordance_pages()`
  (`qc_plots.R`) drops `maxRows` and takes `panelFn`, and draws
  `PAIR_INSERT_RATIO` as a pair metric; `sex_rules_text(background =
  FALSE)` (`qc_sex.R`) [`3b4f0c8`, `49ccf17`]
- Docs: the genome QC report (`docs/output_WGS.md`, `methods.md`),
  the refit and unmatched mode (`README.md`, `docs/output.md`,
  `methods.md`, `DESCRIPTION_ALL_REPORT.md`,
  `DESCRIPTION_FOCAL_GENES.md`, `METHODS_CNV_GENES.md`), the manual
  resume of a project with FACETS lists (`README.md`), the branch name
  (`docs/install.md`), and `CLAUDE.md` [`3b8383b`, `a053384`,
  `a3f9dd8`, `df93eed`, `119afec`]

### Fixed
- `refitFacets.sh` reported a refit as done when `DoFacetsRefit` failed
  every attempt (Nextflow exits 0 under the IRIS `errorStrategy`),
  leaving `out/` without that pair in the cohort files. It now checks
  this run's trace for a completed `DoFacetsRefit` of each refit pair;
  if one is missing, or Nextflow fails, it writes
  `out/<PID>/runlog/refit_FAILED.txt`, keeps the old dipLogR list,
  removes `facets_dipLogR.csv.new` and exits 1, and `doPost.sh` fails
  while that file exists (#32) [`288d769`]
- A new WES run in a refit project folder kept the old
  `facets_dipLogR.csv`: the reports marked those pairs
  `manual_dipLogR` and always kept them, though the new run fit them
  with the default dipLogR. `runTempoWESCohort.sh` now stops if
  `runlog/facets_dipLogR.csv` or `refit_FAILED.txt` is there (#31)
  [`a80f102`]
- A refit that sent a pair back to an earlier value (0.1, 0.2, then 0.1)
  left the 0.2 fit in `out/`: Nextflow took the 0.1 fit from its cache
  and did not publish it again. `refitFacets.sh` now records each
  completed fit in `facets_dipLogR_fits.csv` in the run's `WORKDIR` and
  stops on an earlier value other than the pair's last. The docs no
  longer say that a resume without `--facetsDipLogR` puts the default
  fits back (#30) [`f48a58c`]
- The sex table of the concordance page (both QC reports): the Status
  wraps at 38 characters and the rows fit 6 lines, so a long status no
  longer runs off the page and rows no longer overlap the legend
  [`3b4f0c8`]

### Removed
- Genomes no longer get the `WGSStats_v1` xlsx and PDF
  (`getWGSStats.R`, still in `scripts/`) or `qcRpt01.pdf`; the genome
  QC report replaces them. Files left by an earlier run are removed:
  `WGSStats_v1` by `qcWGSReportV1.R`, `qcRpt01.pdf` by `qcReport01.R`
  [`774eab0`, `6574c5d`]

See `docs/releases/CHANGE_REPORT_v3.3.0.md` for the full release narrative.

## v3.2.4 [2026-11-29] - Cordelia Patch: Exome QC Report, Delivery Checks, Per-Assay Docs

Patch release on the Cordelia line. 54 commits since v3.2.3. Tempo
submodule unchanged (`a7ecd35a`). IRIS only.

### Added
- `scripts/qcWESReportV1.R` (developed as `qcReport02.R`): exome QC
  report against the QC background database of the project's target
  (`idt_v2` only so far) and sequencer technology (NovaSeq X or NovaSeq
  6000, from the instrument IDs in the fastp files), with the project's
  own samples left out. A value is WARN at 1.5 IQR and FAIL at 3 IQR
  past the background box of its type on the metric's bad side
  (quartiles of percentages on a log-odds scale); Conpair has fixed
  limits (contamination WARN from 2%, FAIL from 5%; concordance FAIL
  below 95%). Outputs in `post/qc`:
  `Proj_<no>_qcWESRpt_v1_summary.pdf` (key metrics, a concordance and
  sex page, other metrics with a FAIL, the table of flags, a glossary),
  `_flagged.xlsx`, and `_samples.pdf` (one page per pair, modeled on
  Hartwig's QSee: metrics table, coverage, insert size, GC bias and
  duplicate plots, flagged metrics, genes most likely to miss a
  variant); the internal R&D report `_full.pdf` goes to
  `out/<ID>/post/qc`. Pairs on both technologies: the samples PDF only,
  each pair against its own technology. No background: a WARNING and
  no report. Fatal: a sample with no fastp files or no Picard files,
  lanes or a pair on two technologies, unknown samples among known
  ones. `-d` writes the pair pages with layout boxes
  (`_design.pdf`, `_design_boxes.xlsx`) [`e79e2ba`, `d979082`,
  `fdf9107`, `e799e59`, `d7b24e4`, `bc7b0bb`, `af52aea`, `e27a694`,
  `dffb800`, `786a1fc`, `b0114ba`, `baed5da`, `7ec19c0`, `69c247f`,
  `884dbc3`, `10e1d50`, `37f94e4`]
- The report's shared code in `scripts/rsrc/`: `qc_metric_info.R`
  (units, labels, flag rules), `qc_plots.R`, `qc_sex.R` (sex from the
  Alfred ChrX and ChrY ratios, called from the normal), `qc_glossary.R`,
  `qc_pair_page.R`, `qc_pair_data.R`, `qc_pair_glossary.R`, and the
  metric lists `metricInfo.tsv`, `keyMetrics.txt`, `fullMetrics.txt`,
  `scanMetrics.txt`, `anomalyExclude.txt`, `redundantMetrics.txt`,
  `discardMetrics.txt` [`9a2a833`, `4ef2d0f`, `4214671`, `8f6fa2b`,
  `7bc7c65`, `7b6e097`, `b039c56`]
- `scripts/qcdb/rsrc/qcdb_project_metrics.R`: a project's QC metrics
  computed with the readers and definitions of `buildQCDb.R`
  [`3741acf`, `db5ff46`, `c4b3acd`]
- `scripts/qcdb/rsrc/qcdb_seq_tech.R`: sequencer technology from the
  instrument ID (`LH` NovaSeq X, `A` NovaSeq 6000) [`8ec1c76`]
- `scripts/qcdb/makeTargetGC.R` and `runMakeTargetGC.sh`: GC of each
  exome target; `assets/qcdb/IDT_Exome_v2_FP_b37_targets.plus5bp.gc.tsv.gz`
  (197,379 IDT v2 targets) [`f66da1a`]
- `scripts/qcgenes/buildQCGenes.R`: gene lists and gene-to-target maps
  for the missed-variant panel (OncoKB, Hartwig, IntOGen, OncoTree);
  outputs stay outside git in `Resources/QCGenes/<version>` [`26903f1`]
- `buildQCDb.R`: `ASM_` columns from CollectAlignmentSummaryMetrics,
  `--version`, and a stop if the output `.rds` exists [`6b72e6e`];
  one database from several runs (`--out=DIR1,DIR2`), `PROJECT_ID`,
  `SEQ_TECH` and `INSTRUMENT` per sample, and the tables
  `dist$fastp_dup_hist`, `dist$target_gc_bias`, `dist$gene_mvlh` and
  `FACETS_N_HOMDEL_GENES` [`c4b3acd`, `49a88ba`]
- QC database versions `261123b` (the 400 samples with `ASM_`) and
  `261127`, now current: 276 pairs, 547 samples, the 200 pairs plus 76
  NovaSeq X DMP pairs [`6b72e6e`, `b561f91`]
- `doPicardQC.sh -t` (default `hs,asm`) adds Picard
  CollectAlignmentSummaryMetrics (`<SAMPLE>.asm.txt`), which Tempo does
  not run [`2cf74cb`]; `-w` waits for the array, then checks that every
  sample has both files [`f814856`]
- `post_status.txt` in the project folder (not delivered), written by
  `doPost.sh`: `RUNNING`, then `OK` with the steps' WARNING lines, or
  `FAILED` with the step, its exit code and the end of its output
  [`8c59a2a`]
- Output docs per assay: `docs/output_WES.md` and `output_WGS.md` hold
  the assay parts and `docs/output.md` the shared part;
  `docs/MAKE_DOCS.sh` builds `docs/output_{WES,WGS}.{pdf,html}`, and
  `doPost.sh` copies the assay's pair to `post/docs` [`ac2be9c`,
  `a25d778`]
- Delivery email templates per assay: `assets/delivery_email_WES.txt`
  and `delivery_email_WGS.txt` [`aa0fac1`]
- `.mailmap` to show one author in `git log` [`aba8725`]

### Changed
- `scripts/hsmetrics/` is now `scripts/picardqc/` (`doHsMetrics.sh` to
  `doPicardQC.sh`, `runHsMetrics.sh` to `runPicardQC.sh`) [`2cf74cb`]
- `runTempoWESCohort.sh` runs `doPicardQC.sh -w`: the run job ends only
  when the Picard files are there, and exits 4 if any is missing (the
  pair check's exit 3 takes precedence) [`8c6deeb`, `f814856`]
- `doPost.sh` runs with `set -eu -o pipefail`, runs each R step through
  `run_step()`, runs `qcWESReportV1.R` for exomes, stops at once unless
  `ASSAY_TYPE` is `exome` or `genome`, and repeats the warnings at the
  end [`8c59a2a`, `ac2be9c`]
- Every QC output, PDF and xlsx, of `qcReport01.R`, `qcWESReportV1.R`
  and `getWGSStats.R` goes to `post/qc` instead of `post/reports`
  [`37f94e4`]
- `qcReport01.R` takes the assay; for exomes it writes only the FACETS
  QC table, no `qcRpt01.pdf` [`37f94e4`]
- `deliver.sh` stops before writing anything, also with `-n`, unless
  `post_status.txt` starts with `OK`, `ASSAY_TYPE` is `exome` or
  `genome`, a request form (`README.txt` or `REQUEST.txt`) is in the
  project folder or its parent, and `post/docs` has the output doc
  [`8c59a2a`, `aa0fac1`, `e117faa`, `6ab0504`]
- `deliver.sh` never delivers `*_qcWESRpt_v1_full.pdf`, and the
  `Map/sbam` copy also leaves out `*.cram` and `*.crai` [`31ab4dd`,
  `aa0fac1`]
- The delivery email is a short list of folders that points to
  `post/docs/output_<WES|WGS>.html`, with GitHub links to the output
  PDF and `methods.md` at the release tag; nothing to attach. Two tags
  are left: `{MAPPING}` (WGS, kept when the `mapping` folder is
  delivered) and `{QCHEAD}` (WES, the `post/qc` line, dropped when that
  folder is empty). A WARNING when an exome project has no QC report
  or tags are left in the email [`aa0fac1`, `6ab0504`, `cdc1e43`,
  `ff25c5a`]
- `bin/readme2yaml.R` reads the first of `README.txt`, `REQUEST.txt`,
  `../README.txt`, `../REQUEST.txt` [`e117faa`]
- `clean.sh` also removes `post_status.txt`, so a cleaned project needs
  `doPost.sh` again before delivery [`8c59a2a`]
- `doGermlinePost.sh` is disabled: it prints an error and exits 1 until
  it is brought in line with `doPost.sh` (TO FIX list in its header)
  [`aefc286`]
- Docs: `docs/methods.md` QC paragraph (the exome QC report and its
  rule, Tukey 1977, CollectAlignmentSummaryMetrics, the SMap Picard
  metrics for genomes); `README.md`, `CLAUDE.md` and the
  `scripts/picardqc`, `scripts/qcdb` and `scripts/qcgenes` READMEs
  [`b8f64e3`, `edc6e9c`, `2a409ab`, `0e68ab2`, `ddb11d1`, `f685306`,
  `383c7ba`]

### Fixed
- A failed `doPost.sh` step went unnoticed and the project could still
  be delivered; now `post_status.txt` says `FAILED` and `deliver.sh`
  refuses [`8c59a2a`]
- The WES run job ended while the Picard array still ran, and a Picard
  failure was only printed in the run log [`f814856`]
- A project with only `REQUEST.txt` got no `project.yaml`, and the
  permissions step ran without it; `readme2yaml.R` exited 0 when the
  project number was not in the path [`e117faa`]

### Removed
- `assets/delivery_email_template.txt`, `docs/output.html` and
  `docs/output.pdf`, replaced by the per-assay files [`ac2be9c`,
  `aa0fac1`]
- `post/pipeline_info/output.html` from the delivery; `doPost.sh`
  removes one left by an older run [`a25d778`]
- The `Attach:` line of `deliver.sh` [`6ab0504`]

See `docs/releases/CHANGE_REPORT_v3.2.4.md` for the full release narrative.

## v3.2.3 [2026-11-23] - Cordelia Patch: Pair Checks, Delivery, QC Database, Uncapped HsMetrics

Patch release on the Cordelia line. 45 commits since v3.2.2. Tempo
submodule unchanged (`a7ecd35a`). IRIS only; the JUNO code is now
removed.

### Added
- `scripts/hsmetrics/doHsMetrics.sh` and `runHsMetrics.sh`: rerun
  Picard CollectHsMetrics (GATK 4.1.0.0, Tempo's options) with
  `COVERAGE_CAP 1000` instead of Picard's default 200, which caps
  median target coverage, fold-80 and the HS penalties; one SLURM array
  task per sample, output in `out/<ID>/post/qc/` [`5fdad87`]
- `scripts/qcdb/`: QC background database builder (`buildQCDb.R`,
  SLURM wrapper `runBuildQCDb.sh`, readers in `rsrc/qcdb_readers.R`),
  which collects every QC output of a finished run into one `.rds`
  [`bc0ed9f`, `b493aa9`]
- `assets/qcdb/qcdb_index.tsv` and `scripts/qcdb/rsrc/qcdb_index.R`
  (`find_qcdb`, `load_qcdb`): the `.rds` files stay out of git and the
  index lists where each is stored; first database WES IDT v2 (200
  pairs), version `261123` built from the uncapped HsMetrics
  [`7938777`, `fa39938`, `b493aa9`]
- `bin/deliver.sh -n` (dry run): prints the `dzdo` and permissions
  commands instead of running them; the email and `project.yaml` are
  still written [`4f0ab84`]
- `bin/deliver.sh -r`: skips the FACETS files (`*facets*`, Tempo's
  cohort `cna_*`); files that only carry FACETS columns are still
  delivered [`c3b6edd`]
- `scripts/checkPairOutputs.R` and `scripts/rsrc/check_pairs.R`: check
  that every pair in the pairing file has the output of each workflow,
  write `out/<ID>/runlog/pair_check.txt`; the run scripts call it last
  and exit 3 if a pair is missing output (#6) [`17218a4`]
- WES reports list pairs missing output: `MissingPairs` sheet in the
  SNV, FACETS and FACETS QC reports and a last page in the QC PDF, only
  when a pair is missing (#6) [`8fcc66e`]
- `scripts/nfTraceReport.R` checks its R packages before loading them
  and names any that are missing (#22) [`5fafdac`]

### Changed
- `runTempoWESCohort.sh` submits `doHsMetrics.sh -p <ID>` when
  nextflow exits 0, and takes nextflow's exit status from `PIPESTATUS`
  (the pipe into `tee` hid it); the run job ends before the HsMetrics
  jobs, so wait for them before `deliver.sh` [`37b010c`]
- `qcReport01.R` reads only Tempo's HsMetrics files under `bams/`, since
  the uncapped files in `post/qc` have the same names [`5fdad87`]
- Docs: `README.md`, `CLAUDE.md`, `docs/methods.md` and `docs/output.md`
  describe the HsMetrics rerun, `post/qc` and the QC database
  [`80baecf`, `8e7ba37`, `b096bee`]
- Delivery email rewritten: one line per main report, `{FACETS}` lines
  dropped with `-r`, `{WGS}` lines kept only for genome runs, one line
  per paragraph [`725900f`, `92047d2`]
- Delivery email file is `deliveryEmail_<no>_<r_NNN>_<yymmdd>.txt` and
  uses the project number without `Proj_` [`4f0ab84`, `6f33dcc`]
- `scripts/bic2tempo.R` and `scripts/fastq2tempo.R` stop and name the
  sample on bad input: a pair with a sample not in the mapping
  (including an `na` normal), a sample with no R1 files, R1 and R2
  files that do not pair up, a sample missing from the target
  manifest, an R1 name without `_R1_NNN.fastq` (#6) [`0fb6e93`]
- The WES reports now need exactly one `out/*/runlog/cmd.sh.log`, as
  the WGS reports already did [`8fcc66e`]
- `runTempoWESCohort.sh` usage no longer lists `sv` or `germsv` (WGS
  only); `runTempoWGSBam.sh` writes `<ID>_runTempoWGSBam.log` (was
  `_runTempoWGSBams.log`) (#15) [`d31c928`]
- Bugs and planned work are GitHub issues; `00.FIXME.txt` lists only
  critical open bugs; `notes/` moved into `devs/` [`de45267`,
  `fce1549`, `a1c1a85`]
- IRIS config comments: no version stamp, correct headers, the SvABA
  comment describes the actual settings, `cmobic_cpu` is 14 x 56-core
  and 5 x 96-core nodes (#18) [`c48d9ba`]

### Fixed
- WES median target coverage capped at 200x: 102 of 200 tumors in the
  IDT v2 background sat at exactly 200; with the rerun, 1 does and the
  tumor medians run 99-337 [`5fdad87`, `37b010c`]
- `runTempoWESCohort.sh` could not tell whether nextflow failed; the
  pipe into `tee` returned `tee`'s status [`37b010c`]
- Silent loss of a sample or pair: the converters, the post-run check
  and the WES reports above (#6) [`0fb6e93`, `17218a4`, `8fcc66e`]
- Delivered files get group `grp_hpc_core001` and delivered folders are
  group-writable with setgid; macOS `._*` files are not delivered
  [`ecf75a8`, `337d16d`]
- `reportFacets01.R` wrote `Proj_Proj_` file names for a `Proj_` ID
  (#13) [`ae85113`]; the TERT, germline, germline SV and multi-SV
  reports now also name files `Proj_<ID>_...` [`9ca8cd8`]
- The `Script:` line in `cmd.sh.log` now logs the options;
  `reportGerm01.R` reads the normals with `read_pairing()` instead of
  the 5th field of that line (#15) [`bd67147`]
- `runTempoWGSBam.sh` usage text named `runTempoWGSBams.sh` (#15)
  [`d31c928`]
- A failed trace report now prints a WARNING; the WGS trace report ran
  in the scratch WORKDIR and always failed (#22, #12) [`5fafdac`]
- `report01.R` read the portal gene-frequency file through
  `/home/soccin`, which other users cannot enter [`9f1a367`]
- `qcReport01.R` showed an extra "R" facet in the HS metrics plot
  [`c992789`]
- `CLAUDE.md` said `sbatch` needs `SLM/` to exist; SLURM creates it
  (#20) [`b2c0586`]

### Removed
- JUNO code: `conf/*juno*.config`, the JUNO branches in the run
  scripts, the subnet test in `getClusterName.sh`, JUNO in
  `get_cluster_name.R` and `report01.R`, `scripts/resume00.sh`;
  `docs/JUNO_LSF.md` kept as a record (#16) [`45b6e8a`]
- `TODO.md`, `bugs/` and finished dev files (content moved to GitHub
  issues) [`de45267`]

See `docs/releases/CHANGE_REPORT_v3.2.3.md` for the full release narrative.

## v3.2.2 [2026-10-03] - Cordelia Patch: Combined Report, FACETS Rules, WES Sizing

Patch release on the Cordelia line. 24 commits since v3.2.1. Tempo
submodule unchanged (`a7ecd35a`); its tracking branch is renamed
`devs/iris` to `devs-iris`. IRIS only; the JUNO code paths are still
dead and untouched.

### Added
- `scripts/reportAll.R`: combined SV/SNV/CNV workbook
  (`Proj_<no>_All_Report01_v2.xlsx`, sheets SampleSummary, GeneRanking,
  SVFreq_HV, ColDescriptions), run by `bin/doPost.sh` for WGS, with
  `docs/DESCRIPTION_ALL_REPORT.md` copied into `post/reports`
  [`93e317e`, `9c1afe5`]
- In-frame fusion flag and count (`InFrame`) in SVFreq_HV; single-tumor
  pairs kept only with an in-frame call [`b119c44`]
- `scripts/rsrc/facets_rules.R`: the only definition of the FACETS
  sample rule (`facets_qc` or `|dipLogR| < 0.5`) and the focal rule
  (segment <= 1 Mb), with locked thresholds and
  `scripts/rsrc/test_facets_rules.R` [`5da458c`, `5403f36`]
- `scripts/rsrc/xlsx_report.R`, `xlsx_legacy.R`, `xlsx_defaults.R`:
  shared Excel writers; every workbook opens at 150% zoom with an
  explicit window size [`bbac46b`]
- `scripts/rsrc/cytoBand_hg19.txt.gz` for chromosome bands [`93e317e`]
- `devs/wes-iris-work-plan.md` [`c0cfd2b`]

### Changed
- IRIS WES resources right-sized from traces of 9 WES runs: QcQualimap
  3 cpus x `4.GB * attempt` with explicit `--mem` (Tempo's JVM heap is
  cpus x memory); DoFacets 2 cpus, `16.GB * attempt`; MultiQC label,
  SomaticAnnotateMaf, SomaticFacetsAnnotation, Manta, Strelka2,
  CombineChannel, MetaDataParser and CohortRunMultiQC sized down from
  16 cpus and 34-246 GB (`conf/tempo-wes-iris.config`) [`250ae33`,
  `23bd930`, `6f7fdbe`]
- SNV report and FACETS QC report use the shared FACETS sample rule:
  ploidy and FGA are blanked, and `facetsFailedSamples` is written, only
  for samples that fail QC and have `|dipLogR| >= 0.5`. Output
  `*_SNV_Report01_v4.xlsx` [`f47b97d`]
- FACETS report reads both rules from `facets_rules.R`; a missing
  `facets_qc` now counts as a QC failure. Output `*_facets_v5.xlsx`
  [`5da458c`, `2c26e73`]
- `bin/deliver.sh` and `bin/deliverGermline.sh` write to the delivery
  area as `svc_core001_bot01` via `dzdo` [`2ab1ebd`]
- Delivery email: subject line, the real `r_NNN` folder, and a docs link
  at the release tag parsed from `GTAG` [`3981355`]
- Tempo tracking branch renamed to `devs-iris` in `.gitmodules`
  [`e05c0b5`]
- Docs: `docs/output.md` (and its html/pdf) and `docs/methods.md`
  rewritten for v3.2.2; FACETS doc fixes; dead Tempo docs link replaced
  [`ca4a15f`, `4eb0599`, `584498d`, `06b17de`, `7654bd7`, `293ab40`,
  `bdc2e9d`]. Release review: README and `CLAUDE.md` resume and cleanup
  steps rewritten for IRIS, Nextflow pin in `docs/install.md`, IRIS node
  counts re-checked, `TODO.md` status for v3.2.2

### Fixed
- WES QcQualimap OOM: 80 of 241 tasks were killed (exit 137) because
  Tempo sets the JVM heap to cpus x memory, more than the SLURM memory
  request on IRIS (`mem_per_core = false`) [`250ae33`]
- A sample could be kept in the FACETS report and still have blank
  ploidy and FGA in the SNV report [`f47b97d`]
- Delivery email linked a fixed `r_001` folder and the v3.0.0 docs
  [`3981355`]

See `docs/releases/CHANGE_REPORT_v3.2.2.md` for the full release narrative.

## v3.2.1 [2026-10-02] - Cordelia Minor: WGS IRIS Parity and SV Sizing

Minor bump on the Cordelia line. Collects four months of work from `master`
and `devs/iris`. Tempo submodule advanced from `8e6312e0` to `a7ecd35a`
(branch `devs/iris`). Skips 3.2.0: the `v3.2.0-beta` tag (2026-09-07,
`devs/iris`) was never released and is superseded by this version.

First release after JUNO was shut down (2026-10-01). IRIS is the only
supported cluster. The JUNO configs and driver branches are still in the
repo but are dead code, unmaintained and untested.

### Added
- IRIS WGS tiered queue/time picker: short-queue-first default,
  `shortMediumLongLadder`, `tierFor`/`queueFor`/`timeFor`
  (`conf/tempo-wgs-iris.config`) [`448660c`]
- Two-rung, two-attempt Delly and SvABA ladders on IRIS WGS with `rungFor`,
  sized from 811 and 162 completed tasks: Delly 32GB/11h then 320GB/7d at
  2 cpus, SvABA 48GB/6h then 320GB/7d at 42 cpus [`3d2dc01`, `6951659`,
  `3328bb0`, `1e207f2`, `9a86294`, `7d4d466`]
- `qosFor` per-task QoS picker in both IRIS configs; drivers `unset
  SBATCH_QOS` on IRIS and submit to `cmobic_cpu` with `--qos=priority`
  [`0a3e020`]
- `.*AnnotateSVBedpe` memory rule on IRIS WGS, `32.GB * attempt`
  [`8b7056b`, `c000f27`]
- `#SBATCH --mail-type=END,FAIL` on every SBATCH script [`3a7a77e`,
  `f0bf595`]
- `bin/makeTempoBams.sh`: alignment-only runner producing BQSR BAMs and a
  `bamMapping.tsv` [`2260b32`]
- `bin/clean.sh` [`dd3b237`]
- `bin/readme2yaml.R`: README.txt to project.yaml for delivery [`c4230d1`]
- `scripts/pair_samples.R` and `bin/make_pairing_draft.py` pairing builders
  [`f40bb46`, `24c7eb8`]
- `scripts/bamFilters/filter_sv_bam.{py,sh}` SV BAM filters [`f6b9afa`,
  `b07141c`]
- ENCODE b37 blacklists under `rsrc/genomic/hg19/` for SvABA and Delly
  [`65537b0`, `03f8371`]
- TERT promoter rescue in `report01.R` [`095c40a`, `be57ad1`, `d12d3e0`]
- FACETS dipLogR column in `report01.R` [`251907a`]
- `geneLevelFocal` sheet in the FACETS report, with
  `docs/DESCRIPTION_FOCAL_GENES.md` and `docs/METHODS_CNV_GENES.md`
  [`357f377`, `fb91f2b`]
- `--keep-failed` and `--help` in `reportFacets01.R` [`ba7f7d9`, `e1aa3e9`]
- `SVFreq` recurrent gene-pair sheet in the SV report [`555f6fb`]
- `scripts/rsrc/read_pairing.R`: pairing resolved from run logs [`a70b55b`]
- `docs/IRIS_SLURM.md` and `docs/JUNO_LSF.md` cluster references; HPC
  rules section in `CLAUDE.md` [`87069a5`, `2e7ade3`]
- `devs/wes-iris-parity-report.md`: WES work plan from WGS changes
  [`0cb8afb`]
- Bug reports under `bugs/`: ClusterSV, SvABA, CohortRunMultiQC
  [`b83ebdb`, `4efba99`, `6be5ac6`]
- `TODO.md` post-v3.1.0 list [`ba6fbc2`]

### Changed
- Tempo submodule `8e6312e0` to `a7ecd35a`, tracking `devs/iris`: SvABA
  `-B` ENCODE blacklist, Delly exclude from adagio `rsrc/`, `svaba -p`
  matched to `task.cpus`, `params.skipQualimap` (default false), bamqc
  `-nt` halved. Tempo now needs the adagio checkout on every run
  [`b7ed402`, `e7e8ac3`, `11fdaf2`]
- IRIS WGS `QcQualimap`: `attempt <= 2 ? 4 : 8` cpus, flat 20GB, explicit
  `--mem`; `DoFacets`: 2/4 cpus, 64/128GB [`bff362a`]
- IRIS WES `GermlineRunHaplotypecaller`: `2 * attempt` cpus,
  `8.GB * attempt`, on `shortMediumLongLadder` [`b827cd5`]
- Driver partition `cmobic_cpu` only (was `cmobic_cpu,bic_devs`) [`0a3e020`]
- `bin/deliver.sh` delivers locally on IRIS with automatic `r_NNN` and
  mapping data; BIC toolchain steps skipped on IRIS [`9036246`, `d11584d`,
  `8ab4ecc`, `bd2016f`]
- FACETS report keeps samples that passed QC or have `|dipLogR| < 0.5`;
  output `*_facets_v4.xlsx` [`c96af41`, `357f377`]
- SV report workbooks styled through openxlsx2; report version v6 to v8,
  output `*_SV_Report01_v8.xlsx` [`555f6fb`, `b5fb3ca`]
- `nfTraceReport.R` logs progress to stderr [`8a118d4`]
- `00.SETUP.sh` prints a wgsTriage reminder [`ddef784`]
- `fastq2tempo.R` usage documents each input file [`4c7c25a`]
- JUNO frozen ahead of its 2026-10-01 shutdown; no further JUNO changes
  [`4b3dd47`]. JUNO is now shut down; `CLAUDE.md` marks its code paths
  as dead

### Fixed
- Short-queue submissions rejected with "Invalid qos specification" when
  `SBATCH_QOS=priority` was inherited; `cpushort` was never used [`0a3e020`]
- `AnnotateSVBedpe` OOM at 8GB silently delivering unfiltered foldback
  artifacts [`8b7056b`, `c000f27`]
- `getWGSStats.R` multi-counted normals shared by several tumors in plots
  [`1fbe681`]; fixture files under `tests/fixtures` read as samples
  [`0cf00e8`]
- `reportTERT.R` and `report01.R` TERT rescue failing on mixed per-file
  column types or zero rescued rows [`1736723`, `be57ad1`]
- `bin/deliver.sh` early `exit` made project.yaml and permissions
  unreachable [`8ab4ecc`]

### Removed
- `SETENVRC` [`dd3b237`]
- `meta.size`-based `maxWallTime`/`minWallTime` on the GATK4SPARK and
  merge-BAM processes in the WGS IRIS config [`448660c`]
- `skipQualimap = true` and the `cmobic_cpu` 30h pin for WGS `QcQualimap`
  from `devs/iris` [`44e88f7`], reverted at release after Proj_18645_C
  completed bamqc with the `master` settings

See `docs/releases/CHANGE_REPORT_v3.2.1.md` for the full release narrative.

## v3.1.0 [2026-05-26] - Cordelia Minor: SLURM/IRIS Optimization

Minor bump on the Cordelia line. Tempo submodule unchanged (`8e6312e0`,
`cordelia-01`). Focus is IRIS/SLURM resource optimization for WES; also
includes SV scoring, single-sample report fix, an opt-in `--anonymize` flag
for WES, and infrastructure housekeeping. WGS-iris tier-ladder parity is
deferred to a future release.

### Added
- IRIS WES tiered queue/time picker with reusable `queueFor`/`timeFor`
  helpers and a `shortMediumLongLadder` for AlignReads
  (`conf/tempo-wes-iris.config`) [`913a5ea`, `9e7526a`]
- `--anonymize` opt-in flag for `runTempoWESCohort.sh` (passes
  `--anonymizeFQ` to Tempo only when set; previously was always on)
  [`6bcad83`, `ac1284e`]
- Resource config for `GermlineRunHaplotypecaller` on IRIS WES [`9eb147b`]
- SV evidence scores (`SCORE`, `SCORE_SPAN`, `SCORE_SPLIT`) in SV report;
  new helper `scripts/rsrc/add_sv_scores.R` [`bbd21c3`, `0098d3a`]
- `CLAUDE.md` codebase guide for AI assistants at repo root [`2065799`]
- `bin/.gitignore` for shell-script swap/backup files [`ecbc6a0`]
- `errorStrategy = retry` with `maxRetries = 2` set globally in
  `conf/iris.config`

### Changed
- IRIS WES jobs now submit to short queues first
  (`cpushort,cmobic_short` with 2h cap); escalate to `cmobic_cpu` only
  when the prior attempt hit the walltime cap. Non-walltime failures
  (OOM, transient) retry in the short queue. [`b45de4d`, `c522288`]
- AlignReads CPU scaling reduced from `8 + 8*attempt` to `4 + 4*attempt`
  [`b946826`, `6bcad83`]
- WES driver partition widened to `bic_devs,cmobic_cpu`; defunct
  `cmobic_pipeline` partition removed across all configs and scripts
  [`8106c2b`, `445e1e3`, `3914503`, `d1b4c70`]
- SvABA tumor/normal VAF capped at 1 using `pmin` to prevent
  greater-than-1 values from coverage edge cases [`6d30e1d`]
- `svColTypeDescriptions.csv` rewritten to describe actual report columns
  rather than raw VCF INFO fields [`ac5e15f`]
- Pin Nextflow version to `25.10.4` in `00.SETUP.sh` [`ae330e7`]

### Fixed
- Skip "Gene Stats" sheet when running on a single sample (the sheet is
  meaningless with n=1) in `scripts/report01.R` [`5819c87`]

See `docs/releases/CHANGE_REPORT_v3.1.md` for the full release narrative.

## v3.0.0 [2026-03-14] - Official v3 Release

### Added
- docs/releases/ directory with CHANGE_REPORT_v3.md release narrative

### Fixed
- fix(reports): TERT promoter mutations now retained in somatic and
  germline reports (Gene=="TERT" & Type=="5'Flank" exception added)
- fix(bin): nfTraceReport.R now runs after nextflow completes
  (pushd/popd fix); output saved to dated RUN_REPORT_YYMMDD_.md
- fix(nf-reports): replace deprecated spread() with pivot_wider()
- fix(conf): QcQualimap memory formula changed to additive base
  (128GB + 128GB*attempt) ensuring 256GB minimum on first attempt
- fix(doPost): getWGSStats.R guarded with genome assay check

### Changed
- bin/deliver.sh, bin/deliverGermline.sh: BIC_DELIVERY path
  switched to $HOME-relative; module loads added; deliverGermline
  now includes permissions step

See sections v3-rc3, v3-rc2, v3-rc1, v3-pre3, v3-pre2, v3-pre
below for full pre-release change history.

## v3-rc3 [2025-10-23] - Nextflow Trace Reporting and SLURM Integration

### Added
- **Nextflow Trace Report Generation**: New comprehensive trace file analysis [`becc945`, `cb6d303`]
  - Added `scripts/nfTraceReport.R` for analyzing and reporting on Nextflow trace files
  - Generates Excel report with two sheets:
    - Summary: Status counts for processes with failures (marked WARN if some completed, ERROR if none)
    - FAILED: Detailed records of all failed process instances
  - Output saved to `nfTraceReport_v1.xlsx` for pipeline failure analysis
  - Includes examples of trace analysis workflows: status summaries, failure reports, and SLURM status integration

- **SLURM Job Configuration**: Enhanced SLURM support for cluster execution [`43356f5`]
  - Added SLURM batch directives to `bin/runTempoWESCohort.sh` and `bin/runTempoWGSBam.sh`
  - Configured job name, output log paths, and CPU allocation (4 cores)
  - Set 7-day runtime limit
  - Partition settings (cmobic_cpu, cmobic_pipeline)
  - Scripts can now be submitted directly via sbatch

### Changed
- **Trace Parser Improvements**: Enhanced trace data handling [`becc945`, `cb6d303`]
  - Updated `scripts/rsrc/nf-reports/trace_parser.R` to handle status as ordered factor (COMPLETED, CACHED, FAILED, ABORTED) for proper sorting
  - Improved percentage column conversion with safe handling and warning suppression
  - Enhanced timestamp parsing with lubridate for complete timestamp handling
  - Sort trace files before processing in `process_multiple_traces()` for consistent ordering

- **Trace Report Refinement**: Streamlined analysis workflow [`f6ac869`]
  - Simplified `scripts/nfTraceReport.R` to focus on failure analysis
  - Removed debug halt and example code for cleaner production use
  - Improved report generation with focused failure tracking

### Fixed
- **SLURM Script Directory Handling**: Resolved path issues with sbatch [`b2e0f7f`]
  - Added logic to preserve script directory location when running under SLURM's sbatch
  - When sbatch runs a script, it copies to temporary folder, breaking relative paths
  - Fix checks for `SBATCH_SCRIPT_DIR` environment variable set by custom sbatch wrapper
  - Falls back to standard directory resolution method
  - Affected scripts: `bin/runTempoWESCohort.sh`, `bin/runTempoWGSBam.sh`

### Removed
- **Script Archival**: Cleanup of obsolete reporting scripts [`750852c`]
  - Moved `scripts/runReport.R` to `scripts/attic/` as no longer used in current pipeline workflow

### Technical Details
- **Branch Integration**: Merged multiple feature branches [`e92fe04`, `83cc477`, `619928a`]
  - Merged feat/nf-reports branch
  - Merged devs/iris branch
- **Files Modified**: 7 files with 89 insertions and 4 deletions
  - bin/runTempoWESCohort.sh (20 insertions, 1 deletion)
  - bin/runTempoWGSBam.sh (20 insertions, 1 deletion)
  - scripts/nfTraceReport.R (44 insertions, new file)
  - scripts/rsrc/nf-reports/trace_parser.R (7 insertions, 1 deletion)
  - scripts/rsrc/nf-reports/nextflow_analysis.R (2 insertions, 1 deletion)
  - scripts/runReport.R (renamed to scripts/attic/runReport.R)
- **Report Improvements**: New Nextflow trace reporting, SLURM integration, script cleanup
- **Infrastructure**: Enhanced cluster job submission capabilities

### Commit Summary
- **Total Commits**: 11 commits since v3-rc2 (5 non-merge commits)
- **Major Features**: Nextflow trace reporting, SLURM job configuration, path handling fixes
- **Script Updates**: Trace analysis, SLURM headers, directory resolution
- **Code Cleanup**: Archived obsolete scripts, streamlined reporting workflow

---

## v3-rc2 [2025-10-19] - Report Enhancements and WGS Support

### Added
- **TERT Mutation Reporting**: New dedicated TERT gene mutation report [`2015936`]
  - Added `scripts/reportTERT.R` for extracting TERT gene mutations from somatic MAF files
  - TERT mutations are important cancer biomarkers for telomerase reactivation
  - Filters for TERT gene mutations and selects relevant annotation columns
  - Outputs to Excel file: `Proj_<projNo>_TERT_Muts_v1.xlsx`

- **Non-Synonymous Mutation Counts**: Enhanced sample QC metrics [`9041c57`]
  - Added non-synonymous mutation count column to sample data output in `scripts/report01.R`
  - Provides important QC metric showing total non-synonymous mutations per sample
  - Integrated with existing sample data reporting

- **Verbose Post-Processing Logging**: Improved pipeline visibility [`0cee940`]
  - Added echo statements to `bin/doPost.sh` displaying which R scripts are executing
  - Improves visibility into pipeline execution flow
  - Easier debugging by clearly showing each processing step

### Changed
- **WGS QC Report Support**: Enhanced QC reporting for WGS data [`b3f8d6d`]
  - Updated `scripts/qcReport01.R` to handle WGS data without hs_metrics files
  - Added conditional check for hs_metrics files before processing hybrid selection metrics
  - Refactored getSDIR() to use get_script_dir() helper from .Rprofile
  - Sets phsm to NULL when no hs_metrics files found

- **Project Name Handling**: Improved filename consistency [`f739e7f`]
  - Added logic in `scripts/report01.R` to prepend "Proj_" to project numbers lacking prefix
  - Ensures consistent naming in output report filenames
  - Handles both Proj_XXXXX and XXXXX directory name formats

- **SV Report Refactoring**: Major code clarity improvements [`7994397`]
  - Refactored `scripts/reportSV01.R` with clarity-first approach
  - Descriptive variable names: sv_files, sv_data, sv_events (vs fof, dd, df)
  - Added clear section comments explaining each processing step
  - Switched to native pipe operator |> for R consistency
  - Grouped VAF calculations by caller (Delly, Svaba, Manta) with inline comments
  - Multi-line formatting for complex operations
  - Added sample count summary with renamed NumSVs column
  - Added SampleData sheet to Excel output
  - Functionality preserved while significantly improving readability

### Fixed
- **FACETS Purity Handling**: Preserved purity values for analysis [`9041c57`]
  - Commented out purity NA assignment for failed FACETS samples
  - Preserves original purity values for downstream analysis

### Technical Details
- **Branch Integration**: Merged multiple feature branches [`3ea2205`, `50e395a`]
  - Merged fix/post-wgs branch
  - Merged fix/filenames-report00 branch
- **Files Modified**: 5 files with 189 insertions and 52 deletions
  - bin/doPost.sh (13 insertions)
  - scripts/qcReport01.R (26 insertions, 26 deletions)
  - scripts/report01.R (7 insertions, 1 deletion)
  - scripts/reportSV01.R (73 insertions, 24 deletions)
  - scripts/reportTERT.R (44 insertions, new file)
- **Report Improvements**: Enhanced mutation reporting, WGS support, code clarity
- **Code Quality**: Tidyverse-style refactoring with improved documentation

### Commit Summary
- **Total Commits**: 8 commits since v3-rc1 (6 non-merge commits)
- **Major Features**: TERT mutation reporting, WGS QC support, code refactoring
- **Report Updates**: Non-synonymous mutation counts, SV report clarity, project naming
- **Bug Fixes**: FACETS purity handling, WGS hs_metrics compatibility

---

## v3-rc1 [2025-10-07] - Bug Fixes and Configuration Enhancements

### Added
- **Process-Specific Resource Configurations**: Added detailed resource allocation configs for IRIS cluster [`18a6468`, `61b5926`]
  - Added comprehensive CPU and memory configurations for WES pipeline processes in `conf/tempo-wes-iris.config`
  - Added detailed resource allocations for WGS pipeline processes in `conf/tempo-wgs-iris.config`
  - Includes configurations for alignment, GATK4SPARK processes (MarkDuplicates, SetNmMdAndUqTags, BaseRecalibrator, ApplyBQSR), BQSR operations, and BAM merging/indexing
  - Resources sized with dynamic scaling using task.attempt for retry scenarios
  - Time allocations use maxWallTime/minWallTime based on data size (>100GB threshold)

### Changed
- **Germline Variant Deduplication**: Enhanced germline report to handle shared normals [`98080f1`]
  - Added distinct() call to remove duplicate variant entries when same normal sample is used across multiple tumor samples
  - Deduplication based on variant position, alleles, and sample barcode while preserving all variant metadata
  - Updated report version from v2 to v3
  - Cleaned up trailing whitespace in `scripts/reportGerm01.R`

- **Germline Post-Processing**: Improved pipeline info collection and assay handling [`c2bca0d`]
  - Updated to copy all pipeline info files (html, txt, pdf) from `out/*/pipeline_info/` directories
  - Added ASSAY_TYPE detection from cmd.sh.log
  - Made SV report generation conditional - only runs reportGermSV01.R for genome assays
  - Removed premature exit statement to ensure version.txt logging completes

- **Delivery Workflow**: Simplified germline delivery structure [`907e456`]
  - Removed unnecessary mkdir commands for delivery directories
  - Switched from cp to rsync for post-processing reports
  - Consolidated output into tempo-germline/post directory
  - Simplified delivery workflow by removing nested germline subdirectory

### Performance Optimizations
- **Alignment Resource Tuning**: Reduced AlignReads CPU allocation from 16 to 8 base CPUs in WES IRIS config [`156c4c8`]
  - Maintains scaling on retry via task.attempt
  - Optimizes resource usage based on actual process requirements

### Technical Details
- **Branch Integration**: Merged multiple development branches [`24800d6`, `6047f3d`, `c6dcb1d`]
  - Merged fix/germline-report-dups branch
  - Merged fix/wgs-iris-config branch
  - Merged fix/iris-markDups branch
- **Files Modified**: 5 files with 208 insertions and 123 deletions
- **Configuration Strategy**: Process-specific resource configs for IRIS cluster optimization
- **Report Improvements**: Enhanced germline variant reporting with deduplication logic

### Commit Summary
- **Total Commits**: 9 commits since v3-pre3 (6 non-merge commits)
- **Major Features**: Process-specific IRIS configurations, germline deduplication, workflow simplification
- **Configuration Updates**: WES and WGS IRIS resource allocations, alignment CPU tuning
- **Bug Fixes**: Germline variant duplicates, pipeline info collection, delivery structure

---

## v3-pre3 [2025-10-06] - IRIS Cluster Support and WGS Optimizations

### Added
- **IRIS Cluster Support**: Complete IRIS cluster configuration and pipeline enablement
  - Added `conf/tempo-wes-iris.config` with optimized WES configuration for IRIS cluster [`6c0079a`]
  - Added `conf/tempo-wgs-iris.config` with comprehensive WGS configuration for IRIS cluster [`b54d8c2`]
  - Added `publish_dir_mode` parameter to IRIS config for nf-core compatibility [`d7cf368`]
  - Added IRIS profile configuration to tempo submodule [`c9faee7`]

### Changed
- **Cluster Configuration Management**: Enhanced cluster-specific configuration handling
  - Fixed TEMPO_PROFILE assignment to correctly use 'iris' for IRIS and 'juno' for JUNO clusters [`20f4c98`]
  - Renamed config files from `.conf` to `.config` extension for Nextflow compliance [`b54d8c2`]
  - Removed placeholder `tempo-wes-iris.conf.NEEDTOFIX` and activated final configuration [`6c0079a`]

- **Pipeline Enablement**: Enabled WES and WGS pipelines on IRIS cluster
  - Removed blocking error message preventing WES cohort processing on IRIS [`38f9af7`]
  - Removed blocking error message preventing WGS BAM processing on IRIS [`a358be6`]
  - Memory configuration issues have been resolved for IRIS cluster operation

- **Workflow Configuration**: Streamlined default workflows
  - Removed structural variant (sv) and mutsig workflows from default WES configuration [`a0d0026`]
  - Removed msisensor from default WGS workflows to align with WES configuration [`a358be6`]
  - Default workflows now focus on snv, qc, and facets analyses

- **Script Improvements**: Enhanced post-processing and file handling
  - Simplified pipeline info file collection using direct glob patterns instead of find commands [`384c0b8`]
  - Improved code maintainability with cleaner wildcard-based file copying

### Performance Optimizations
- **WGS Resource Allocation**: Optimized resource allocation for variant callers on JUNO cluster [`6c9e0be`]
  - **SomaticDellyCall**: Increased memory from 10GB to 80GB
  - **RunSvABA**: Increased CPUs to 32+ (observed 1561% parallelization), reduced memory from 4GB to 3GB
  - **SomaticRunManta**: Adjusted CPUs to 4+12*attempt, increased memory from 2GB to 16GB
  - **GermlineDellyCall**: Aligned with somatic settings (80GB memory)
  - **GermlineRunManta**: Aligned with somatic settings (16GB memory)

### Technical Details
- **Branch Integration**: Merged multiple development branches into feat/wes [`4ec875c`]
- **Files Modified**: 9 files with 221 insertions and 110 deletions
- **Configuration Strategy**: Established cluster-specific configuration files for both WES and WGS on IRIS
- **Naming Conventions**: Standardized Nextflow config file extensions to `.config`

### Commit Summary
- **Total Commits**: 11 commits since v3-pre2
- **Major Features**: IRIS cluster support, WGS performance optimization, workflow streamlining
- **Configuration Updates**: Cluster-specific configs, resource allocation improvements
- **Bug Fixes**: TEMPO_PROFILE assignment, IRIS pipeline enablement

---

## v3-pre2 [2025-09-26] - Resource Optimizations for Cordelia

### Added
- **Documentation**: Added GATK Spark MarkDuplicates memory fix notes [`ed05071`]
  - Documents solution for increased memory consumption in MarkDuplicatesSpark (issue #8307)
  - Includes working command example with spark driver and executor memory configuration
  - Resolves out-of-memory errors in GATK Spark workflows

- **Configuration Files**: New cluster-specific configuration structure
  - Created `conf/tempo-wgs-juno.conf` with comprehensive WGS-specific settings for Juno cluster
  - Added structured sections for read alignment, somatic pipeline, germline pipeline, QC, and cohort aggregation
  - Implemented 50+ process-specific configurations with optimized resource allocation

### Changed
- **Configuration Standardization**: Standardized cluster configuration naming [`9ad02e4`]
  - Renamed `conf/neo.config` to `conf/juno.config` to match cluster naming conventions
  - Updated `bin/runTempoWESCohort.sh` and `bin/runTempoWGSBam.sh` to use dynamic PIPELINE_CONFIG variable
  - Reorganized tempo config files with cluster-specific naming:
    - `tempo-wes.config` → `tempo-wes-iris.conf.NEEDTOFIX`
    - `tempo-wgs.config` → `tempo-wgs-iris.conf`

- **Resource Allocation Optimization**: Comprehensive resource allocation improvements
  - **WES Configuration** [`dd0959b`, `6a19b44`]:
    - Increased SomaticCombineChannel memory allocation (4GB base, 8GB on retry)
    - Implemented exponential CPU scaling for RunMutect2: `2 * task.attempt * task.attempt`
    - Fixed SomaticAnnotateMaf CPU allocation to match VEP forks setting (8+4*attempt CPUs)
    - Adjusted memory allocations to fixed values for better resource predictability

  - **WGS Configuration** [`2ab641a`, `5b1fd20`, `69a028f`, `3233b66`]:
    - Reset WGS configuration with TEMPO defaults optimized for Juno cluster
    - Increased minimum CPU allocation from 1 to 2 cores for 30+ processes
    - Synchronized optimizations between WES and WGS configurations
    - Implemented CPU scaling strategy: scales CPUs instead of memory on retries
    - Applied new allocation strategy to 20+ processes across somatic and germline pipelines

- **Resource Strategy Philosophy**: New approach to resource allocation [`3233b66`]
  - **Old Strategy**: Fixed CPUs + scaling memory (`nc`, `nm.GB * task.attempt`)
  - **New Strategy**: Scaling CPUs + fixed memory (`nc * task.attempt`, `nm.GB`)
  - Provides "CPU cushion" for retries while maintaining consistent memory usage
  - Leverages Juno's per-core memory allocation model effectively

### Fixed
- **Memory Management**: Resolved resource contention issues
  - Fixed RunMutect2 memory allocation to provide cushion for GATK's hardcoded `-Xmx8g` setting
  - Addressed performance issues when running multiple concurrent Mutect2 jobs
  - Optimized resource allocation for high-concurrency pipeline execution

- **Configuration Consistency**: Ensured consistent resource allocation
  - Synchronized resource settings between WES and WGS pipelines
  - Applied systematic optimizations across both exome and genome analysis workflows
  - Maintained consistency in CPU scaling and memory management strategies

### Technical Details
- **Branch Integration**: Successfully merged `optimize/post-mapping` into Cordelia branch [`19b4652`]
- **Files Modified**: 8 files with 402 insertions and 13 deletions
- **Configuration Strategy**: Implemented systematic approach to resource optimization
- **Performance Impact**: Improved pipeline throughput and reduced job startup overhead
- **Resource Efficiency**: Better utilization of Juno cluster capabilities while preventing resource contention

### Commit Summary
- **Total Commits**: 10 commits since v3.0.0
- **Major Features**: Resource optimization, configuration standardization, documentation enhancements
- **Configuration Updates**: Comprehensive resource allocation improvements for both WES and WGS
- **Performance Improvements**: Exponential CPU scaling, memory optimization, systematic resource management

---

## v3-pre [2025-09-26] - Cordelia Pre-Release 1

### Added
- **Tempo Submodule Update**: Updated tempo submodule to cordelia-01 tag [`17609d6`]
  - Advances from commit `00eb724` to `957a2949`
  - Includes 17 commits with memory optimization features, workflow enhancements, and documentation updates
  - Branch: ccs/update-250925
  - Date: 2025-09-25

### Changed
- **Documentation**: Consolidated changelog and updated version information [`1cfbc07`]
  - Enhanced changelog organization and formatting
  - Updated version tracking across project files
  - Improved documentation structure for better maintenance

### Version Update
- **Major Release**: Cordelia v3.0.0 marking significant tempo submodule advancement
- **Tempo Submodule**: Now at cordelia-01 tag with comprehensive improvements
- **Documentation**: Unified changelog documentation with tempo submodule tracking

---

## v2.3.7 [2025-09-13] - Documentation Update

### Changed
- **Documentation**: Updated output documentation to reflect current pipeline structure and file organization

---

## v2.3.6 [2025-09-12] - Bug Fixes and Script Improvements

### Fixed
- **Configuration**: Disabled scratch temp directory usage in IRIS configuration [`d01cbfe`]
- **Project Extraction**: Simplified project number extraction logic in reportSV01.R [`dd1b771`]

### Changed
- **Cluster Detection**: Enhanced cluster detection capabilities across multiple scripts
  - Added cluster detection utility function in `scripts/get_cluster_name.R` [`28ded56`]
  - Modernized cluster detection in report01.R with improved logic [`09d58d9`]
- **Script Refactoring**: Continued improvements to getClusterName.sh functionality
  - Comprehensive improvements with better error handling and debug output [`455f530`]
  - Extracted complex pipeline logic into dedicated get_zone function [`004ebcf`]
  - Improved sourcing validation and network detection [`0274596`]

### Technical Details
- **Version**: v2.3.6 release
- **Date Range**: From v2.3.5 to current HEAD (commit 1555b3b)
- **Files Modified**: 6 files across bin/, conf/, and scripts/ directories
- **Major Features**: Enhanced cluster detection, configuration fixes, script improvements

### Commit Summary
- **Total Commits**: 11 commits since v2.3.5
- **Major Features**: Cluster detection utilities, configuration improvements
- **Bug Fixes**: Scratch directory usage, project extraction logic
- **Script Updates**: getClusterName.sh enhancements, report generation improvements

---

## fix/getClustName [2025-09-07] - getClusterName.sh Improvements

### Changed
- **Check run-mode**: Check that script is being sourced and not executed directly [`0274596`]
- **Script Refactoring**: Modernized `bin/getClusterName.sh` with `ip` command fallback, consistent `[[ ]]` syntax, and extracted helper functions [`004ebcf`, `455f530`]
- **Debug Mode**: Added debug mode via `DEBUG_CLUSTER` for troubleshooting [`455f530`]


---

## feat/report-facets [2025-08-26] - Enhanced FACETS Report Generation

### Overview
Enhanced the FACETS report generation script (`scripts/reportFacets01.R`) with significant improvements to code quality, functionality, and maintainability.

### New Features

#### Multi-Sheet Excel Export
- **Added comprehensive Excel workbook generation** with three sheets:
  - `runInfo`: Sample-level metrics and purity estimates
  - `armLevel`: Chromosomal arm gains/losses across samples
  - `geneLevel`: Gene-specific copy number changes
- **Output file**: `Proj_{project_no}_CNV_Facets_v2.xlsx`

#### Enhanced Quality Control Processing
- **Replaced single facetsRpt.xlsx approach** with individual QC file processing
- **Reads multiple `.facets_qc.txt` files** from sample directories
- **Comprehensive failed sample filtering** applied across all output datasets
- **Informative logging** showing number of failed samples and their IDs

#### Library Migration
- **Switched from writexl to openxlsx** library for Excel file generation
- Maintained same functionality with improved performance

### Code Quality Improvements

#### Tidyverse Style Compliance
- **Converted to snake_case naming** throughout the script
- **Proper spacing and formatting** around operators and function calls
- **Explicit library loading** with `library()` instead of `require()`
- **Consistent string handling** using `str_*` functions

#### Code Organization
- **Added comprehensive documentation** with section headers and inline comments
- **Created helper function** `dir_ls()` to reduce code duplication
- **Eliminated duplicate segmentation processing** with `process_segmentation_file()` function
- **Clear separation of concerns** with logical code grouping

#### Enhanced Documentation
- **Header comments** explaining script purpose and outputs
- **Section-specific documentation** for each major processing step
- **Domain knowledge comments** explaining FACETS-specific concepts
- **Future maintenance context** to help understand code months later

### Technical Changes

#### File Processing Improvements
- **Robust file pattern matching** with proper regex patterns
- **Error handling** for missing files with informative warnings
- **Progress reporting** during file processing operations
- **Type conversion safety** with explicit column type handling

#### Output Filename Consistency
- **Standardized filename format** with underscore separators
- **Consistent project number inclusion** in all output files
- **Clear file naming convention** for easy identification

### Files Modified
- `scripts/reportFacets01.R`: Complete refactoring and enhancement
- `.gitignore`: Added CLAUDE.local.md exclusion

### Commit History
1. **feat: add multi-sheet Excel export to Facets report** (0af04d9)
   - Initial addition of Excel export functionality

2. **refactor: improve FACETS report script structure** (f646cce)
   - Complete refactoring for tidyverse compliance and documentation

3. **chore: add CLAUDE.local.md to gitignore** (b1a7cb9)
   - Housekeeping for development environment

4. **feat: enhance QC processing and add failed sample filtering** (6fef1a4)
   - Enhanced QC workflow and comprehensive failed sample filtering

### Benefits
- **Improved maintainability** through better code organization and documentation
- **Enhanced reliability** with robust error handling and QC processing
- **Better user experience** with informative progress messages
- **Consistent output formatting** with standardized file naming
- **Comprehensive analysis results** in consolidated Excel format

### Migration Notes
- Script now requires `openxlsx` instead of `writexl` library
- QC processing now reads from individual sample directories instead of single report file
- Output filenames include underscores for better readability
- All failed samples are consistently excluded from all output datasets

---

## v2.3.3 [2025-01-XX] - v2.3.2 [2025-01-XX]

### Added
- **Structural Variant Reporting**: New comprehensive SV reporting capabilities
  - Added `scripts/reportSV01.R` for structured SV analysis reports with BEDPE file processing [`e8571e8`]
  - Added `scripts/rsrc/read_tempo_sv.R` utility for reading tempo SV data [`e8571e8`]
  - Added `scripts/rsrc/reportCols01` configuration for SV report columns [`e8571e8`]
  - Added `scripts/rsrc/svColTypeDescriptions.csv` for SV column type descriptions [`e8571e8`]
  - Enhanced `bin/doPost.sh` with conditional SV report generation based on assay type [`abc7bb2`]

### Changed
- **Report Generation**: Improved report handling and organization
  - Updated `scripts/report01.R` to rename output file from "Report01" to "SNV_Report01" for better clarity [`5d4986d`]
  - Enhanced `bin/doPost.sh` to use `find` for dynamic report file location and improved timeline handling [`fac54b5`]
  - Modified `scripts/report01.R` to accept assay argument and conditionally exclude TMB column for non-WES assays [`90f1878`]
  - Refactored `bin/runTempoWGSBamsMin.sh` to use variable-based workflow configuration for better maintainability [`c1cefc9`]

### Technical Details
- **Version**: Development version (HEAD) based on v2.3.2
- **Date Range**: From v2.3.2 (commit 0f75608) to current HEAD (commit abc7bb2)
- **Files Modified**: 8 files across bin/, scripts/, and scripts/rsrc/ directories
- **Major Features**: SV reporting system, enhanced report organization, improved workflow configuration

### Commit Summary
- **Total Commits**: 6 commits since v2.3.2
- **Major Features**: Structural variant reporting, enhanced report handling
- **Script Updates**: Improved report generation, workflow configuration
- **Configuration Updates**: SV column descriptions, report column configurations

---

## v2.3.1 [2025-07-11] - v2.2.2 [2025-07-11]

### Added
- **Neoantigen Resource Allocation**: Enhanced resource management for neoantigen analysis
  - Added RunNeoantigen process configuration to `conf/tempo-wes.config` with CPU, memory, and time allocation [`3f970ca`]
  - Added RunNeoantigen process configuration to `conf/tempo-wgs.config` with optimized resource settings for WGS analysis [`3f970ca`]
  - Implemented task attempt-based resource scaling for improved pipeline efficiency [`3f970ca`]

### Changed
- **Tempo Submodule**: Updated tempo submodule to latest commit for improved pipeline functionality [`8060f9b`]
- **Documentation**: Enhanced patches README with additional SV Caller and Neoantigen information [`e1fb499`]

### Technical Details
- **Version**: Development version (HEAD) based on v2.2.2
- **Date Range**: From v2.2.2 (2025-07-11) to current HEAD (commit 3f970ca)
- **Files Modified**: 4 files across conf/, tempo/, and devs/ directories
- **Major Features**: Neoantigen resource allocation, tempo submodule updates

### Commit Summary
- **Total Commits**: 4 commits since v2.2.2
- **Major Features**: Neoantigen analysis resource optimization
- **Configuration Updates**: Resource allocation for RunNeoantigen process
- **Submodule Updates**: Latest tempo pipeline improvements

---

## v2.2.2 [2025-07-11] - v2.2.1 [2025-07-10]

### Added
- **Feature Patches System**: Comprehensive patch management for tempo pipeline updates
  - `devs/patches/README.md` with detailed documentation on patch system and workflow [`518fa0a`, `e1fb499`]
  - GATK4SPARK_APPLYBQSR module update patch for improved variant calling [`98444cb`]
  - Delly and htslib upgrade patch for enhanced structural variant detection [`32f330c`]
  - SVABA container and configuration update patches for improved SV calling [`e1913c5`]

- **Documentation Enhancements**: New documentation and roadmap
  - `devs/ndsDevsTempoBranches` documentation for branch management [`7f083cc`]
  - `devs/roadmap-tempo-ccs.md` comprehensive roadmap for tempo pipeline development [`7f083cc`]
  - Enhanced README with SV Caller and Neoantigen information [`e1fb499`]

### Changed
- **Version Management**: Updated version information across project
  - Bumped version to v2.2.2 in README.md and VERSION.md [`72afc50`]
  - Updated tempo submodule to latest commit for improved pipeline functionality [`2fe581d`, `5cdcb7c`]

- **Configuration Improvements**: Enhanced configuration management
  - Clarified commit message generation rules in .cursorrules [`b03ea88`]
  - Removed redundant sections from .cursorrules for cleaner configuration [`5d18f8a`]
  - Updated cursor AI rules for better clarity and consistency [`bc6d340`, `e123466`]

- **Resource Allocation**: Optimized WGS configuration
  - Streamlined tempo-wgs.config with improved resource allocation settings [`c455c56`]
  - Enhanced IRIS cluster configuration with increased queue size [`e7fe01d`]

- **Script Enhancements**: Improved WGS BAM processing
  - Enhanced `bin/runTempoWGSBamsMin.sh` with cluster detection capabilities [`c774dd8`]
  - Fixed BAM mapping variable in WGS script for improved reliability [`e8e71c4`]
  - Added cluster-specific file path support for WES gene frequency reporting [`b88c183`]

### Fixed
- **Bug Fixes**: Various improvements and corrections
  - Fixed BAM mapping variable in WGS script for proper file handling [`e8e71c4`]
  - Corrected resource allocation parameters in WGS configuration [`c455c56`]

### Technical Details
- **Version**: Released v2.2.2 as stable release [`72afc50`]
- **Date Range**: From v2.2.1 (2025-07-10) to current HEAD (commit e1fb499)
- **Files Modified**: 15+ files across devs/, conf/, bin/, scripts/, and root directories
- **Major Features**: Feature patches system, enhanced documentation, improved configuration management

### Commit Summary
- **Total Commits**: 20 commits since v2.2.1
- **Major Features**: Patch management system, comprehensive documentation, configuration improvements
- **Configuration Updates**: Resource optimization, commit message rules, cursor AI integration
- **Bug Fixes**: Script reliability, resource allocation, configuration cleanup

---

## v2.2.1 [2025-07-10] - v1.5.0 [2024-XX-XX]

### Added
- **Cluster Configuration**: New cluster-specific configuration files and scripts
  - `conf/iris.config` for IRIS cluster configuration with SLURM executor [`df6b105`]
  - `conf/juno.config` for cluster-specific configuration options [`18bd8c0`]
  - `bin/getClusterName.sh` script to determine cluster name based on zone configuration [`cad7e47`]
  - `00.SETUP.sh` script for Nextflow installation [`cbfcfed`]

- **FASTQ Processing**: Enhanced FASTQ file processing capabilities
  - `scripts/attic/fastqDir2Tempo.R` for directory-based FASTQ file processing with R1-R2 consistency checks [`2eb3115`]
  - Improved `scripts/fastq2tempo.R` with better input handling and mapping generation [`2eb3115`]

- **Cursor AI Integration**: Added comprehensive cursor AI rules and configuration
  - Enhanced `.cursorrules` with commit message generation guidelines [`e046a9e`, `e123466`, `bc6d340`, `5d18f8a`]
  - Added cluster-specific file path for WES gene frequency [`b88c183`]

### Changed
- **Major Version Updates**: Significant version progression
  - Bumped to version v2.1.x for EOS Branch development [`622b1b8`]
  - Released v2.2.0 as Iris-specific release [`c9f72c0`]
  - Released v2.2.1 as frozen release [`c1c9d56`]

- **Configuration Management**: Comprehensive configuration refactoring
  - Refactored `conf/tempo-wes.config` and `conf/tempo-wgs.config` to streamline configuration options [`a741508`]
  - Enhanced tempo-wes.config with new process configurations for improved resource allocation [`7b84e46`]
  - Updated tempo-wgs.config with new parameters and process configurations [`bb65192`]
  - Added resource allocation settings for additional processes in tempo-wes.config [`fcc6cf9`]

- **Script Enhancements**: Major improvements to run scripts
  - Enhanced `bin/runTempoWESCohort.sh` with improved cluster configuration handling [`6cf77ac`]
  - Added reference_base variable to runTempoWESCohort.sh for improved configuration management [`67be868`]
  - Enhanced `bin/runTempoWGSBamsMin.sh` with cluster detection capabilities [`c774dd8`]

- **Resource Allocation**: Optimized resource allocation across configurations
  - Updated resource allocation for RunMutect2 in tempo-wgs.config [`08f11ee`]
  - Enhanced tempo-wes.config and tempo-wgs.config with new parameters [`bb65192`]
  - Updated WGS config for resource allocation [`c455c56`]
  - Increased queue size and updated cluster options [`e7fe01d`]

- **Submodule Management**: Updated tempo submodule tracking
  - Updated tempo submodule to track develop branch [`f5ad132`, `28cdd42`, `fb4a0f8`, `596224e`]
  - Updated tempo submodule to eos-devs branch [`271e38e`, `a0e65c3`, `32eef59`, `bf5c030`]
  - Updated tempo submodule to latest commit [`5cdcb7c`]

### Fixed
- **Bug Fixes**: Various bug fixes and improvements
  - Fixed bug with new PROJECT_ID variable [`92ffede`]
  - Fixed regex in fastq2tempo.R for R2 file naming and updated pairing column name [`238691f`]
  - Fixed maxWallTime on IRIS [`2181d7b`]
  - Corrected BAM mapping variable in WGS script [`e8e71c4`]

- **Configuration Issues**: Resolved configuration problems
  - Removed non-functional reference_base parameter from tempo-wes.config [`d391b34`]
  - Removed parameters from tempo-wgs.config that are not functional [`a7bdaf9`]
  - Removed redundant sections from .cursorrules [`5d18f8a`]

### Removed
- **Deprecated Scripts**: Cleanup and reorganization
  - Moved old scripts to attic directory (`bin/attic/v1.0.4/`) for archival
  - Moved various scripts to stash directory for potential future use
  - Removed custom configs for WES runs in favor of pure juno.config [`01f053d`]

### Technical Details
- **Version**: Multiple major version releases (v2.0.1, v2.2.0, v2.2.1)
- **Date Range**: From v1.5.0 to current HEAD (commit 5cdcb7c)
- **Files Modified**: 25+ files across bin/, conf/, scripts/, and root directories
- **Major Features**: Cluster-specific configurations, enhanced FASTQ processing, cursor AI integration

### Commit Summary
- **Total Commits**: 50+ commits since v1.5.0
- **Major Features**: IRIS cluster support, enhanced configuration management, improved script handling
- **Configuration Updates**: Resource optimization, cluster-specific configs, process improvements
- **Bug Fixes**: Various script and configuration fixes

---

## v1.5.0 [2025-06-22] - v1.0.4 [2024-10-30:ffa846e]

### Added
- **Germline Analysis Pipeline**: Complete implementation of germline variant analysis pipeline
  - New script `bin/runTempoWESBAMsGermline.sh` for WES germline analysis starting from BAMs [`1ef8647`]
  - New script `bin/runTempoWGSBamsGermline.sh` for WGS germline analysis starting from BAMs [`b29828f`]
  - New script `bin/runTempoWESCohortGermline.sh` for WES cohort germline analysis
  - New script `bin/deliverGermline.sh` for germline delivery workflow [`7728bbf`]
  - Enhanced germline post-processing script `bin/doGermlinePost.sh` (version 2) [`e96a17c`]
  - New germline report generation script `scripts/reportGerm01.R` with QC data integration [`6887028`]

- **BAM-based Analysis**: New workflows for analysis starting from BAM files
  - `bin/runTempoWESBams.sh` for WES analysis from BAMs [`8b1136e`]
  - `bin/runTempoWGSBamsFULL.sh` for full WGS analysis from BAMs
  - `bin/runTempoWGSBamsNoSVs.sh` for WGS analysis without structural variants [`0f39b7b`]

- **Downsampling Tools**: New BAM downsampling functionality
  - `scripts/downSampleBam.sh` for BAM downsampling [`759f72e`]
  - `scripts/downSampleArgs.R` for downsampling argument processing

- **Reporting Enhancements**: New and improved reporting capabilities
  - `scripts/reportFacets01.R` for Facets copy number analysis reports [`9eeee20`]
  - Enhanced `scripts/multiSVReport01.R` for structural variant reporting
  - `scripts/qcReport01.R` for quality control reporting
  - Facets QC columns resource file `scripts/rsrc/facetsQCCols` [`4710fc9`]

- **WGS BAM Processing**: New R script `scripts/wgsBAM2Tempo.R` for WGS BAM to Tempo conversion

- **Common Genes/Fusions**: Added Common Genes/Fusions functionality [`633d3fb`]

- **Facets Integration**: Added facets information and reporting [`4710fc9`, `9eeee20`]

- **Samtools Integration**: Added samtools indexing requirement [`1301127`]

### Changed
- **LSF Resource Management**: Comprehensive updates to LSF resource allocation
  - Enhanced `conf/tempo-wgs.config` with improved resource allocation for various processes [`37a0340`]
  - Massive updates to LSF parameters for better performance and resource utilization [`589e268`]
  - Adjusted CPU and time resources for optimal processing [`d8501e1`]

- **Script Unification**: Cleanup and unification of WES and WGS run scripts [`8ab5777`]
  - Standardized parameter names and usage instructions [`09fe7b5`]
  - Improved script compatibility for both foreground and background execution [`8c3fdb7`]

- **Germline Processing**: Major improvements to germline variant processing
  - Enhanced MAF file processing for germline variants [`968a7c7`]
  - Fixed normal (germline) MAF output generation [`5d2aace`]
  - Added pairing file requirement for germline analysis [`61b073e`]
  - Improved logging for interactive runs [`b97a000`]

- **Coverage Parameters**: Added customizable coverage parameters to scripts [`c6615aa`]

- **Version Information**: Updated version info [`75349fe`]

### Fixed
- **Bug Fixes**: Various bug fixes and improvements
  - Fixed bug in `scripts/downSampleBam.sh` downsampling functionality [`83dccd5`]
  - Bugfix in time computation for processing workflows [`9dce571`]
  - Fixed script compatibility for both foreground and background execution [`8c3fdb7`]
  - Fixed logging issues for interactive runs [`b97a000`]

### Removed
- **Deprecated Scripts**: Cleanup of outdated functionality
  - Archived old WGS script (`bin/attic/runTempoWGSCohort.sh`) [`e617c6f`]
  - Removed old germline post-processing script (`bin/attic/doGermlinePost.sh`) [`f0d1b58`]

### Technical Details
- **Version**: 32 commits ahead of v1.0.4 (commit e96a17c)
- **Date Range**: From v1.0.4 (2024-12-19) to current HEAD
- **Files Modified**: 19 files across bin/, conf/, and scripts/ directories

### Commit Summary
- **Total Commits**: 32
- **Major Features**: Germline analysis pipeline, BAM-based workflows, downsampling tools
- **Configuration Updates**: LSF resource optimization, script unification
- **Bug Fixes**: Downsampling, time computation, logging improvements

---

## [v1.0.4] - Previous Release
- Update tempo to deal with oncokb issue [`ffa8f6e`]
- Submodule update to tempo commit b85adb4

---

*This changelog documents all changes from v1.0.4 (commit ffa8f6e) to the current HEAD (commit e96a17c).* 