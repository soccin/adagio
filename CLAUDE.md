# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

**Adagio** is a somatic/germline variant calling pipeline wrapper around [Tempo](https://github.com/mskcc/tempo), a Nextflow DSL2 pipeline for tumor-normal WGS/WES analysis. It wraps Tempo with cluster-aware run scripts, custom R post-processing reports, and delivery tooling for MSK BIC.

- Current version: **v3.3.1** (Miranda). Cordelia was v3.0.0 to v3.2.4;
  the new codename marks the change to Tempo's FACETS step
- Tempo submodule at `tempo/` (branch `devs`, commit `bc157f0a`)
- Runs on **IRIS** (SLURM) only — see [HPC clusters](#hpc-clusters) for the
  scheduling rules
- **JUNO (LSF) was shut down for good on 2026-10-01.** Its code was removed
  (#16); `docs/JUNO_LSF.md` is kept as a historical record.

## Architecture

```
adagio/
├── tempo/           # Nextflow pipeline submodule (dsl2.nf is the entry point)
├── bin/             # Run scripts and helpers
├── assets/          # Delivery email templates; qcdb/: QC database index and target GC table
├── conf/            # Nextflow config overrides per cluster/assay
├── scripts/         # R post-processing reports
│   └── rsrc/        # Shared R source files and reference data (see below)
├── docs/            # Pipeline documentation
└── devs/            # Dev notes and bug reproducers referenced by issues
```

Bugs and planned work are GitHub issues (`soccin/adagio`). `00.FIXME.txt`
lists only the critical open bugs, with their issue numbers.

### Pipeline entry points

| Script | Purpose |
|--------|---------|
| `bin/runTempoWGSBam.sh` | Run WGS from BAMs (SLURM-submittable) |
| `bin/runTempoWESCohort.sh` | Run WES from FASTQs (SLURM-submittable). `--facets-unmatched=LIST` names the tumors whose normal is from another person (CSV `SAMPLE` or `SAMPLE,HET_THRESH`, or `all`): `scripts/facetsUnmatchedCSV.R` checks it against the pairing file and writes `out/<PID>/runlog/facets_unmatched.csv`, which goes to Tempo as `--facetsUnmatched`; `DoFacets` then fits those pairs in FACETS unmatched mode (default threshold 0.05, set in `facetsUnmatchedCSV.R`). Only at the start of a new run; an empty value (`--facets-unmatched=`) stops the script. Also stops if `out/<PID>/runlog/facets_dipLogR.csv` or `refit_FAILED.txt` from an earlier refit is there: a new run does not apply them, but the reports and `doPost.sh` would read them (`clean.sh` removes them) |
| `bin/refitFacets.sh DIPLOGR.csv` | WES only. Refit FACETS for some pairs with a manual dipLogR (CSV `SAMPLE,DIPLOGR`, SAMPLE the tumor id) by resuming the run in its `WORKDIR` with Tempo's `--facetsDipLogR` (`DoFacetsRefit`). Merges the CSV into `out/<PID>/runlog/facets_dipLogR.csv` (`scripts/refitFacetsCSV.R`) and always passes the whole list; copies the old fits to `facets_refit/<DATE>/`; appends to `cmd.sh.log`; then rerun `doPost.sh` (SLURM-submittable). Passes the run's `facets_unmatched.csv` again, so a listed pair is refit in unmatched mode; stops if the run was started with a list and that file is gone. A run started before the `--facets-unmatched` change (v3.2.4 or older) reruns the snp-pileup and fit of every pair on its first refit, with the same results for the other pairs. If nextflow fails, or a refit pair has no `DoFacetsRefit` task that ended `COMPLETED` or `CACHED` in this run's trace (the IRIS errorStrategy ignores a task that fails every attempt, and nextflow exits 0), it writes `runlog/refit_FAILED.txt`, keeps the old list and exits 1; a refit that succeeds removes the file. Records each completed fit in `facets_dipLogR_fits.csv` in the run's `WORKDIR` and stops if a pair asks for an earlier value of the run other than its last: Nextflow would take that fit from its cache and not publish it, so `out/` would keep the last fit (#30). A manual resume must pass `--facetsDipLogR` with the list: without it Tempo uses the default fits again but does not publish them |
| `bin/makeTempoBams.sh` | Tempo alignment only: FASTQs to BQSR BAMs plus a `bamMapping.tsv` (SLURM-submittable) |
| `bin/doPost.sh` | Run the somatic post-processing R reports after the pipeline completes. Fails at once if `out/*/runlog/refit_FAILED.txt` exists (a failed `refitFacets.sh`), and unless `ASSAY_TYPE` in `cmd.sh.log` is `exome` or `genome`; copies the assay's output doc, PDF and HTML (`docs/output_WES.*` or `output_WGS.*`), to `post/docs` and removes a `post/pipeline_info/output.html` left by an older run. Copies the run's FACETS pair lists (`runlog/facets_dipLogR.csv`, `facets_unmatched.csv`) to `post/pipeline_info`, after removing copies left there by an earlier run. Writes `post_status.txt` in the project folder (not delivered): `RUNNING`, then `OK` with the WARNING lines of its steps, or `FAILED` with the failing step and the end of its output |
| `bin/doGermlinePost.sh` | Run the germline reports. Disabled: exits 1 at once until it is brought in line with `doPost.sh` (TO FIX list in its header) |
| `bin/deliver.sh` | Refuses to deliver (also with `-n`) unless `post_status.txt` starts with `OK`. Delivers results to the next `r_NNN` folder (`-d` for the default path); writes as `svc_core001_bot01` via `dzdo`, with group `grp_hpc_core001` on every file (`rsync --chown`), every folder group-writable with setgid (`--chmod=Dg+ws`), and no macOS `._*` files, and never the internal `*_qcWESRpt_v1_full.pdf` (`--exclude` on both the `out/` and `post` copies) or the BAMs and CRAMs of `Map/sbam` (the `mapping` folder). Stops before writing anything (also with `-n`) unless `ASSAY_TYPE` in `cmd.sh.log` is `exome` or `genome`, and unless a request form, `README.txt` (older projects) or `REQUEST.txt` (newer), is in the project folder or its parent; `bin/readme2yaml.R` reads the first found (same order) into `project.yaml`, and if it fails `deliver.sh` stops before the permissions database step. Also stops before writing anything unless `post/docs/output_<WES|WGS>.pdf` and `.html` exist (rerun `doPost.sh`). Fills the delivery email (`deliveryEmail_<no>_<r_NNN>_<yymmdd>.txt`) from the assay's template, `assets/delivery_email_WES.txt` or `delivery_email_WGS.txt`; the email points to `post/docs` and links the PDF on GitHub (nothing to attach). The email is a short list of folders. Tagged lines: `{MAPPING}` (WGS) kept only when the `mapping` folder is delivered; `{QCHEAD}` (WES, the `post/qc` line) dropped when that folder is empty (no `post/qc/Proj_<no>_qcWESRpt_v1_summary.pdf` or `_samples.pdf`, and `-r`), with a WARNING whenever neither PDF exists. `-n` prints the `dzdo` and permissions-database commands instead of running them; the email and `project.yaml` are still written. `-r` skips the FACETS files (`--exclude` of `*facets*` and Tempo's cohort `cna_*`); the MAFs, `sample_data.txt`, MultiQC and the SNV and All reports keep their FACETS columns |
| `bin/deliverGermline.sh` | Deliver germline results, also as `svc_core001_bot01` with group `grp_hpc_core001` and no `._*` files |
| `bin/clean.sh` | Remove run outputs from the project folder |

### Config layering

Each run uses tempo's `iris` profile (`-profile iris`), then loads two
Nextflow config files:
1. `conf/iris.config` — cluster executor settings
2. `conf/tempo-{wgs|wes}-iris.config` — per-process resource overrides

### Post-processing reports (`scripts/`)

All scripts run from the project directory (where `out/` lives). `doPost.sh`
runs the first seven (`qcWESReportV1.R` for exomes only and
`qcWGSReportV1.R` for genomes only, after `qcReport01.R`);
`doGermlinePost.sh` runs the germline reports (disabled for now; see its
header).

Output folders: mutation, copy number and SV reports go to
`post/reports`; every QC output, PDF and xlsx, to `post/qc`; FACETS
plots and segment files to `post/plots/facets`. The project-level
`post/qc` is not `out/<PROJECT_ID>/post/qc`, where `doPicardQC.sh`
writes the Picard files.

| Script | Output |
|--------|--------|
| `report01.R <ASSAY>` | Main somatic mutation Excel report |
| `qcReport01.R <ASSAY>` | FACETS QC report (`post/qc/Proj_<no>_facetsQCRpt_v2.xlsx`) and `facetsFailedSamples`. No QC PDF for either assay (the argument is not used): it removes a `Proj_<no>_qcRpt01.pdf` left by an earlier run |
| `qcWESReportV1.R` | Exomes only: QC against the QC background database (`qcdb/`), `Proj_<no>_qcWESRpt_v1_{summary,samples}.pdf` and `_flagged.xlsx` in `post/qc`, and the internal R&D report `_full.pdf` in `out/<PROJECT_ID>/post/qc` (not delivered: `deliver.sh` excludes it); needs the Picard files in `out/<PROJECT_ID>/post/qc`. One sequencer technology: every file. NovaSeq X and NovaSeq 6000 pairs: the samples PDF only, each pair against its own technology. No background (target other than `idt_v2`, unknown sequencer): a WARNING, no report, exit 0; the delivery then has no QC PDF. Fatal, so `doPost.sh` fails and the project cannot be delivered: a sample with no fastp files, a sample with lanes on two technologies, a pair whose tumor and normal differ in technology, unknown-technology samples among known ones, or a missing Picard file. Removes its own earlier outputs first. See its header |
| `qcWGSReportV1.R` | Genomes only: QC against fixed limits (no QC background for genomes), `Proj_<no>_qcWGSRpt_v1_{summary,samples}.pdf` and `_metrics.xlsx` in `post/qc`. Limits in `rsrc/qc_wgs_metrics.R`: wgsTriage's for the Picard metrics, the exome report's for Conpair, coverage floors 80x tumor and 30x normal (`--coverage=T,N`); each metric judged on its own. Reads the Map stage's Picard files, `<MapDir>/out/metrics/<SAMPLE>/<SAMPLE>.{wgs,asm,ism}.txt`, MapDir being the BAM path (run's BAM mapping file) before `/sbam/`, so a normal from another project is found there; `--metrics=DIR` names folders to look in first, and `doPost.sh` passes `Map/out/metrics` when the project folder has it. Fatal, so `doPost.sh` fails: a sample not in the BAM mapping file or missing one of the three Picard files. Removes its own earlier outputs and the old `WGSStats_v1` files first. See its header |
| `reportFacets01.R` | Copy number / Facets report |
| `reportSV01.R` | Somatic SV report (WGS only) |
| `reportAll.R` | Combined SV/SNV/CNV report (WGS only) |
| `getWGSStats.R` | Old WGS coverage stats (xlsx and PDF in `post/qc`); replaced by `qcWGSReportV1.R`, no longer run by `doPost.sh` |
| `reportGerm01.R` | Germline SNV report |
| `reportGermSV01.R` | Germline SV report (WGS only) |
| `reportTERT.R` | TERT mutations from the unfiltered MAFs (run by hand) |
| `nfTraceReport.R` | Nextflow trace analysis (runs automatically post-pipeline) |
| `checkFacetsNormals.R <ASSAY>` | Run by `doPost.sh`. Compares `runlog/facets_unmatched.csv` with the Conpair concordance of each pair. A WARNING for a pair below `CONCORD_FAIL` (95%) that is not listed (it says to check the sample identity first; for genomes, that unmatched mode is not available), for a listed pair at or above it, and for a pair that could not be checked (no concordance value, or a listed pair with no Conpair file). Never changes the list. The WARNING lines leave the exit status at 0; an R error is not caught, so `doPost.sh` fails |
| `checkPairOutputs.R` | Checks that every pair in the pairing file has the output of each workflow and writes `runlog/pair_check.txt`; the run scripts call it last and exit 3 if a pair is missing output |
| `picardqc/doPicardQC.sh` | WES only; `runTempoWESCohort.sh` runs it with `-w` when nextflow exits 0, which waits for the array and checks that every sample has both outputs; if not, the run job exits 4 (the pair check's 3 takes precedence). By hand: `-p PROJECT_ID`, `-w` to wait. A SLURM array, one task per sample and tool, of Picard CollectHsMetrics with `COVERAGE_CAP 1000` (Tempo uses 200, which caps the median coverage, fold-80 and HS penalties) and CollectAlignmentSummaryMetrics (Tempo does not run it); writes `out/<PROJECT_ID>/post/qc/<SAMPLE>.hs_metrics.txt` and `<SAMPLE>.asm.txt`. See `scripts/picardqc/README.md` |
| `qcdb/buildQCDb.R` | Builds the QC background database (`.rds`) from one or more finished runs (`--out=DIR1,DIR2`); reads HsMetrics and AlignmentSummaryMetrics from `out/<PROJECT_ID>/post/qc`, and the per-target GC table in `assets/qcdb/` (made by `qcdb/makeTargetGC.R`). The `.rds` files are not in git; `assets/qcdb/qcdb_index.tsv` lists them. See `scripts/qcdb/README.md` |
| `qcgenes/buildQCGenes.R` | Builds the gene lists and gene-to-target maps for the missed-variant panel of the per-pair QC pages, from OncoKB, Hartwig, IntOGen and OncoTree. The outputs are not in git (OncoKB terms): they are in `/data1/core001/work/bic/socci/Resources/QCGenes/<version>`, and `QC_GENES_DIR` in `rsrc/qc_pair_data.R` names the version in use. See `scripts/qcgenes/README.md` |
| `pullImages.sh` | SLURM job (`sbatch scripts/pullImages.sh`) that pulls every Singularity image Tempo can use (docker images in `tempo/conf/containers.config`, https SIF images in `tempo/modules`) into the run scripts' `NXF_SINGULARITY_CACHEDIR`, named as Nextflow names them, so Nextflow never pulls an image inside the driver job. Skips cached images; `-n` lists each image as CACHED or MISSING without pulling (no sbatch needed); `-c DIR` sets the cache. Temp space in `/localscratch/$USER/adagio_pull/$SLURM_JOB_ID`. Run it after a Tempo submodule update |

`<SAMPLE>.hs_metrics.txt` exists twice in a run that has the rerun:
Tempo's under `out/*/bams/` (cap 200) and the rerun under
`out/*/post/qc/` (cap 1000). Code that searches `out/` for these files
must name the folder; `qcReport01.R` reads only `bams/`.

Delivery docs are per assay. The output doc is built by
`docs/MAKE_DOCS.sh` from the assay part (`docs/output_WES.md` or
`output_WGS.md`) followed by the shared part (`docs/output.md`: SNV,
FACETS and FACETS QC reports, plots, pipeline info) into
`docs/output_{WES,WGS}.{pdf,html}`, which are committed (the emails
link the PDF on GitHub at the run's release tag; `doPost.sh` copies
both into `post/docs`); rerun it after editing any of the three `.md`
files. Text that holds for both assays
goes in `output.md`. The docs name the reports with their version
numbers (SNV v6, FACETS v6, SV v8, All v4, `qcWESRpt_v1`, `qcWGSRpt_v1`,
`facetsQCRpt_v2`), so update them when one of those versions changes.
The email templates (`assets/delivery_email_WES.txt`,
`delivery_email_WGS.txt`) are kept brief: they list folders, not files,
and point to the output doc. `docs/methods.md` is one file for both
assays.

Shared R utilities in `scripts/rsrc/`:
- `read_tempo_sv.R` — parses Tempo `.final.bedpe` SV files
- `add_sv_scores.R` — adds SV evidence scores
- `read_pairing.R` — reads the pairing file from the run logs
- `check_pairs.R` — the per-pair output file of each workflow and the
  check for pairs missing it, used by `checkPairOutputs.R` and by the
  `MissingPairs` sheets of the WES reports
- `qc_metric_info.R` (flag rules), `qc_plots.R`, `qc_sex.R`,
  `qc_glossary.R`, `qc_pair_page.R`, `qc_pair_data.R`,
  `qc_pair_glossary.R` — the exome QC report (`qcWESReportV1.R`): the
  WARN and FAIL rules, background box plots, sex check, glossary pages
  and per-pair pages. Its metric lists are in `metricInfo.tsv`,
  `keyMetrics.txt`, `fullMetrics.txt`, `scanMetrics.txt`,
  `anomalyExclude.txt`, `redundantMetrics.txt` and `discardMetrics.txt`
- `qc_wgs_metrics.R` (metrics, fixed limits, Picard readers),
  `qc_wgs_plots.R`, `qc_wgs_glossary.R` — the genome QC report
  (`qcWGSReportV1.R`); it also uses the exome files' sex check, page
  helpers and glossary layout
- `facets_rules.R` — the only definition of the FACETS sample rule
  (manual dipLogR, `facets_qc` or `|dipLogR| < 0.5`), the focal rule
  (segment <= 1 Mb), `read_manual_diplogr()` and
  `read_unmatched_normal()` (pairs of `runlog/facets_unmatched.csv`, the
  `unmatched_normal` report column; not part of the sample rule), both
  through `read_facets_pair_list()`; run `test_facets_rules.R` after
  changing it (its list fixtures are in `rsrc/test_data/facets_rules`)
- `snv_rules.R` — the only definition of which variants go in the
  Mutations sheet of `report01.R` and count as SNVs in `reportAll.R`
  (`is_reported_snv()`: a non-synonymous protein change, a TERT
  promoter mutation, or a splice region or splice site variant with an
  OncoKB oncogenic label); run `test_snv_rules.R` after changing it.
  `reportGerm01.R` does not use it and has its own filter
- `xlsx_report.R` (openxlsx2), `xlsx_legacy.R` (openxlsx),
  `xlsx_defaults.R` — Excel writers and display defaults (zoom, window size)
- `nf-reports/` — trace parsing for `nfTraceReport.R`
- `cytoBand_hg19.txt.gz`, `centromeres_hg19.tsv` — reference tables

## HPC clusters

The cluster is detected from `CDC_JOINED_ZONE` by `bin/getClusterName.sh`
(`$CLUSTER`) and `scripts/get_cluster_name.R`. The run scripts set the config,
Singularity cache and `REFERENCE_BASE` for IRIS and stop with "Unknown cluster"
on any other.

### JUNO was shut down on 2026-10-01

JUNO (LSF) is gone for good, and its code was removed from adagio (#16): the
`conf/*juno*.config` files, the JUNO branches in the run scripts and cluster
detection, and `scripts/resume00.sh`. `docs/JUNO_LSF.md` is kept as a
historical record of its settings. The `workflow.profile == "juno"` blocks in
`tempo/` are Tempo code and are left alone.

**Not JUNO code despite the name:** tempo's `iris` profile loads
`tempo/conf/juno.config`, `tempo/conf/resources_juno.config` and
`tempo/conf/resources_juno_genome.config`. IRIS runs depend on these files. Do
not delete them.

**IRIS is the only supported cluster.**

**IRIS is SLURM. JUNO was LSF. Do not copy JUNO settings (`docs/JUNO_LSF.md`).**
**Read `docs/IRIS_SLURM.md` before changing any resource setting:**

| Cluster | Reference | Status |
|---|---|---|
| IRIS | **`docs/IRIS_SLURM.md`** | verified 2026-07-18 against the live scheduler; sizes re-checked 2026-10-03 |
| JUNO | **`docs/JUNO_LSF.md`** | historical; cluster shut down 2026-10-01 |

IRIS facts are a snapshot and go stale without notice — re-verify via
`docs/IRIS_SLURM.md` section 8 rather than trusting remembered numbers.

Key rules, in full detail in those files:

- **IRIS has a 2-hour door.** `core001` is denied on the 7-day `cpu` partition,
  so the whole general pool is reachable only under a 2 h limit. Capacity cliffs:
  <= 2 h reaches **269** nodes, 2-3 h reaches **37**, > 3 h reaches **19**.
  Creeping past 2 h costs 86% of available hardware; past 3 h, 93%.
- **Never promote a process to a longer IRIS tier on suspicion** — only on a real
  walltime kill at the current tier. "This tool is usually slow" is not evidence.
  Optimise for parallelism, not per-job comfort: a run takes days, and throughput
  binds.
- **On IRIS, escalate on evidence.** Exit 137 = OOM (raise memory, leave the
  partition alone); exit 1 with `caught USR2/TERM signal` = walltime. Fast
  failures are overloaded nodes — retry unchanged, conclude nothing.
- **JUNO was flat and generous:** LSF, no queue tiering, `time = { 500.h }`
  throughout, `-R 'cmorsc1'`, `maxRetries = 3`.
- **Never copy JUNO settings.** JUNO's 500 h strands a job on
  IRIS's 19-node partition; `mem_per_core` flips `true` (JUNO) to `false` (IRIS),
  so a per-core memory figure silently under-requests by a factor of `cpus`; and
  IRIS caps retries at 2 (3 attempts), truncating JUNO's 4-attempt ramp
  (`maxRetries = 3`).

## Running the pipeline

### Environment setup

No setup step is required. The run scripts resolve `$CLUSTER` themselves,
export `NXF_OPTS`, `NXF_SINGULARITY_CACHEDIR`, `TMPDIR`, `WORKDIR`, and `PATH`
for the detected cluster, and pass `REFERENCE_BASE` to Tempo as
`--reference_base`. The IRIS paths are hardcoded under
`/scratch/core001/bic/socci`.

Each run gets a new `UUID` and runs Nextflow in
`WORKDIR=/scratch/core001/bic/socci/Adagio/$UUID/run`, not in the project
folder. Outputs go to `out/<PROJECT_ID>` in the project folder.

Optionally set `NXF_HOME` in your shell profile to keep Nextflow's framework
jars, plugins, and assets out of `$HOME`:

```bash
export NXF_HOME=/scratch/core001/bic/socci/opt/nextflow
```

### WGS from BAMs

```bash
bin/runTempoWGSBam.sh PROJECT_ID BAM_MAPPING.tsv PAIRING.tsv [AGGREGATE.tsv]
# or via SLURM:
sbatch bin/runTempoWGSBam.sh PROJECT_ID BAM_MAPPING.tsv PAIRING.tsv
```

For `sbatch`, the script must find its own location: plain `sbatch` runs a
spooled copy, so use the `~/bin/sbatch` wrapper or pass
`--export=SBATCH_SCRIPT_DIR=<adagio>/bin`. SLURM output goes to `SLM/`;
SLURM creates that folder if it is missing.

Default WGS workflows: `snv,sv,qc,facets,mutsig`

### WES from FASTQs

```bash
bin/runTempoWESCohort.sh PROJECT_ID MAPPING.tsv PAIRING.tsv [AGGREGATE.tsv]
```

Default WES workflows: `snv,qc,facets`

Both scripts support `--workflows=W1,W2,...` to replace defaults and `--add-workflows=W3,...` to extend them. Available workflows: `snv, sv, mutsig, lohhla, facets, msisensor, germsnv, germsv, qc`; `sv` and `germsv` are WGS only.

### Post-processing

```bash
bin/doPost.sh          # somatic reports for the ASSAY_TYPE in the run log
bin/doGermlinePost.sh  # germline reports (disabled for now; see its header)
scripts/picardqc/doPicardQC.sh -w  # WES: uncapped HsMetrics and AlignmentSummaryMetrics; the WES run script runs it and waits, so only needed by hand
```

### Resuming a failed run

Re-running a run script does not resume: it makes a new `UUID` and a new
`WORKDIR`, so Nextflow finds no cache. To resume, `cd` to the old `WORKDIR`
(the `WORKDIR:` line of `out/<PROJECT_ID>/runlog/cmd.sh.log`), export the same
environment the script sets, and rerun the `nextflow run ... -resume` command
logged in `cmd.sh.log`. See `README.md` for the steps. Trace, report and
timeline files are dated under `out/<PROJECT_ID>/pipeline_info/`, so no log
rotation is needed.

### Cleanup

```bash
bin/clean.sh   # removes out* work/ .nextflow.log* trace* report.html timeline.html fileTracking.tsv bamMapping.tsv post_status.txt
```

`clean.sh` works on the project folder only; it does not remove the scratch
`WORKDIR`.

## Commit message conventions

Follow Conventional Commits with scopes: `tempo`, `pipeline`, `docs`, `scripts`, `conf`.

Examples:
```
fix(conf): update QcQualimap memory formula
feat(scripts): add SV evidence scores to report
```

## Installation

Clone with submodules:
```bash
git clone --recurse-submodules <repo>
cd adagio
bash 00.SETUP.sh   # installs Nextflow 25.10.4 (NXF_VER) into bin/
```

Keep Nextflow on 25.x: the IRIS retry logic uses `task.previousTrace.realtime`.
