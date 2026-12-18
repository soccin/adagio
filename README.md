# ADAGIO

A derivation of [_Tempo_](https://github.com/mskcc/tempo).

Some nice [adagios](https://open.spotify.com/playlist/3o1pG5q6H3FadR6zmeNBTo?si=48d2b7228a754dc0).

## Version: v3.3.0

Miranda: current tempo submodule at `bc157f0a` (branch `devs`).

## Docs

Online docs at DEVELOP: (https://github.com/mskcc/tempo/blob/develop/README.md) or
MASTER: (https://cmotempo.netlify.app/).

## Install

- Make sure to clone with `--recurse-submodules`.

- See `docs/install.md` for more info. Specifically need to install nextflow in `bin`.

## Resume

The run scripts do not resume an earlier run. Each run gets a new UUID and
runs Nextflow in its own scratch folder,
`/scratch/core001/bic/socci/Adagio/<UUID>/run`, so running the script again
starts a new run in a new folder.

To resume a run on IRIS:

1. Find the run folder. It is the `WORKDIR:` line of
   `out/<PROJECT_ID>/runlog/cmd.sh.log`, which is written when Nextflow
   exits. If the driver job was killed first, look for the newest folder
   under `/scratch/core001/bic/socci/Adagio/` whose
   `<PROJECT_ID>_runTempo*.log` names this project.
2. Set the environment the run script sets:

   ```
   export NXF_OPTS='-Xms1g -Xmx4g'
   export NXF_SINGULARITY_CACHEDIR=/scratch/core001/bic/socci/opt/singularity/cachedir
   export TMPDIR=/scratch/core001/bic/socci/Adagio/<UUID>
   export PATH=<adagio>/bin:$PATH
   unset SBATCH_QOS
   ```

3. `cd` to the run folder and run the `nextflow run ... -resume` command
   from `cmd.sh.log` (or from `.nextflow.log` in the run folder). If the
   project has FACETS refits (`out/<PROJECT_ID>/runlog/facets_dipLogR.csv`
   exists), add `--facetsDipLogR` with that file. Without it Tempo uses
   the refit pairs' default fits again, but takes them from its cache
   without publishing them, so `out/` is left with a mix of refit and
   default results.

A manual resume skips the steps the run script does after Nextflow: it
does not copy the mapping and pairing files to `out/<PROJECT_ID>/runlog`,
run `nfTraceReport.R`, rewrite `cmd.sh.log`, run the pair check
(`scripts/checkPairOutputs.R PAIRING.tsv out/<PROJECT_ID> WORKFLOWS`,
which writes `runlog/pair_check.txt`), or, for WES, submit the Picard
QC jobs (`scripts/picardqc/doPicardQC.sh -w -p <PROJECT_ID>`, run from
the project folder; `-w` waits for them).

## WES: tumors with a normal from another person

FACETS takes the patient's heterozygous SNPs from the normal. If the
normal of a pair is from another person (another patient's normal or a
pooled normal), name the tumor when starting the run:

```
sbatch <adagio>/bin/runTempoWESCohort.sh --facets-unmatched=UNMATCHED.csv \
    PROJECT_ID MAPPING.tsv PAIRING.tsv
```

`UNMATCHED.csv` has the header `SAMPLE` (the tumor id), or
`SAMPLE,HET_THRESH` to set the threshold of a pair; `--facets-unmatched=all`
lists every pair. For a listed pair FACETS runs in unmatched mode: a SNP
is heterozygous if its tumor allele fraction is between `HET_THRESH`
(default 0.05) and 1 - `HET_THRESH` at a tumor depth of 50 or more; the
normal is used for the read depth ratio only. Other pairs are fit as
before. Each pair is fit once, by `DoFacets`.

- The list is checked against the pairing file before the run starts
  and written to `out/<PROJECT_ID>/runlog/facets_unmatched.csv`
  (`scripts/facetsUnmatchedCSV.R`). The reports mark these pairs
  `unmatched_normal`.
- `doPost.sh` compares the list with Conpair
  (`scripts/checkFacetsNormals.R`) and prints a WARNING for a pair with
  concordance below 95% that is not listed, or a listed pair at 95% or
  more. For a pair that is not listed, check the sample identity before
  adding it to a list: a sample swap gives the same low concordance. A
  pair that could not be checked (no concordance value, or a listed
  pair with no Conpair file) also gets a WARNING. The script never
  changes the list.
- The option cannot be added to a finished run: start a new run. The
  list affects FACETS and what uses its fit (MAF annotation, cohort
  files, and the purity and ploidy that `lohhla` takes from it), not
  variant calling.
- An empty value (`--facets-unmatched=`) stops the script.
- Check the fit of every listed pair. Which regions have LOH is the
  most reliable result, except in a very pure tumor (purity above about
  0.9), which loses part of its LOH SNPs, and in a tumor with no LOH,
  where the purity can come out much too low. Purity and ploidy are
  less certain than for a matched pair, and FACETS can choose between
  two solutions differently for small changes in the input. To set the
  dipLogR of a listed pair, use `refitFacets.sh` (next section); the
  pair stays in unmatched mode.
- A manual resume of such a run must keep the `--facetsUnmatched` of the
  logged command.

Exomes only for now.

## WES: refit FACETS with a manual dipLogR

To rerun FACETS for some pairs with a dipLogR set by hand, write a CSV
with the header `SAMPLE,DIPLOGR` (SAMPLE is the tumor id) and, from the
project folder:

```
sbatch <adagio>/bin/refitFacets.sh DIPLOGR.csv
bin/doPost.sh   # after it finishes
```

It resumes the run in its scratch folder (the `WORKDIR:` of
`cmd.sh.log`, which must still exist) with Tempo's `--facetsDipLogR`.
Only the refit pairs' FACETS fit and what uses it rerun: FACETS QC, the
MAF annotation, MultiQC and the cohort files. The snp-pileup, alignment
and variant calls stay cached. Every manual dipLogR of the project is
kept in `out/<PROJECT_ID>/runlog/facets_dipLogR.csv` and passed each
time, so a later refit of other pairs keeps the earlier ones; a value
for the same pair replaces the old one. The previous fits of the refit
pairs are copied to `facets_refit/<DATE>/` first. The reports mark these
pairs `manual_dipLogR` and always keep them (`scripts/rsrc/facets_rules.R`).
If the run has a list of pairs with a normal from another person
(`runlog/facets_unmatched.csv`), it is passed again, so such a pair is
refit in unmatched mode. If the run was started with a list and that
file is gone, the script stops, because the listed pairs would be refit
in matched mode.

If the refit fails for a pair (FACETS fails on every attempt; Nextflow
still exits 0), the script exits 1 and writes
`out/<PROJECT_ID>/runlog/refit_FAILED.txt`, because the cohort files may
now lack that pair. `doPost.sh` fails while that file exists, so the
project cannot be delivered. Fix or drop the pair in the CSV and rerun
`refitFacets.sh`; a refit that succeeds removes the file.

A pair cannot go back to a value it was fit with earlier in the same
run, other than its last one (0.1, then 0.2, then 0.1 again): Nextflow
would take the 0.1 fit from its cache and not publish it again, so
`out/` would keep the 0.2 fit. The script stops on such a value before
anything runs; use a slightly different one (0.101). The fits of the
run are recorded in `facets_dipLogR_fits.csv` in its `WORKDIR`, next to
the cache.

A run started before the `--facets-unmatched` change (adagio v3.2.4 or
older) is the exception to "only the refit pairs rerun": the `DoFacets`
command changed, so its first refit reruns the snp-pileup and the fit of
every pair. The pairs that are not refit get the same fit again; their
fits are not copied to `facets_refit/`.

Exomes only for now. A new run of the project from scratch does not
apply the list, so `runTempoWESCohort.sh` stops if
`runlog/facets_dipLogR.csv` or `refit_FAILED.txt` is still in `out/`:
run `bin/clean.sh` or remove them first.

## WES: Picard QC after the run

Tempo runs Picard CollectHsMetrics with a coverage cap of 200, so the
median target coverage, fold-80 and HS penalties stop at 200x for deeper
samples, and it does not run CollectAlignmentSummaryMetrics (chimeras,
mismatch rate). At the end of a WES run, `runTempoWESCohort.sh` runs
`scripts/picardqc/doPicardQC.sh -w`, which runs CollectHsMetrics with a
cap of 1000 and CollectAlignmentSummaryMetrics as a SLURM array, writes
`out/<PROJECT_ID>/post/qc/`, waits for the array, and checks that every
sample has both files. If not, the run job exits 4. The exome QC report
of `bin/doPost.sh` (`scripts/qcWESReportV1.R`) needs these files. See
`scripts/picardqc/README.md`.

## After the run: doPost.sh and deliver.sh

`bin/doPost.sh` writes `post_status.txt` in the project folder: `OK`
with any warnings, or `FAILED` with the failing step. `bin/deliver.sh`
delivers only when it says `OK`. A failure means the project cannot be
delivered as it is; for example, the exome QC report fails when a pair's
tumor and normal were sequenced on different technologies. Resolve it
and rerun `doPost.sh`.

Exomes and genomes have separate delivery docs. `doPost.sh` copies the
assay's output doc (`docs/output_WES.pdf` and `.html`, or `output_WGS`)
to `post/docs`, and `deliver.sh` writes the delivery email from the
assay's template (`assets/delivery_email_WES.txt` or
`delivery_email_WGS.txt`), which points to it; there is nothing to
attach. `docs/MAKE_DOCS.sh` builds those docs from `docs/output_WES.md`
or `output_WGS.md` plus the shared `docs/output.md`.

The trace, report and timeline files are named by date under
`out/<PROJECT_ID>/pipeline_info/`, so earlier ones do not need to be moved.
