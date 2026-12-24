# Adagio v3.3.1 Change Report

Changes from v3.3.0 (2026-12-17) to v3.3.1 (2026-12-23).

---

## Overview

v3.3.1 is a patch release on the **Miranda** line. The SNV report and
the All report now keep splice region and splice site variants that
OncoKB labels oncogenic. For genomes, `doPost.sh` now looks for the QC
files in the project's own Map folder first. The tempo submodule is
unchanged at `bc157f0a` (branch `devs`).

---

## 1. Oncogenic splice variants (`2545173`)

The two reports kept a variant only if it had a non-synonymous protein
change (`HGVSp_Short`) or was a TERT promoter variant. A splice region
variant that is synonymous, or has no protein change, was dropped even
when OncoKB labels it oncogenic.

- **New rule.** A `Splice_Region` or `Splice_Site` variant is also kept
  when `oncogenic` is `Oncogenic`, `Likely Oncogenic`,
  `Predicted Oncogenic` or `Resistance`.
- **One definition.** `is_reported_snv()` in `scripts/rsrc/snv_rules.R`
  replaces a copy of the rule in `report01.R` and another in
  `reportAll.R`. `reportGerm01.R` does not use it and has its own filter.
- **`HGVSc` column** (coding change) in the Mutations sheet, after
  `Alteration`, which is blank for a variant with no protein change.
- **TERT.** The TERT promoter rule and the rescue from the unfiltered
  MAFs keep the same variants as before.
- **Counts.** `NonSyn Mutation Count` (SNV report) and `NumSNV` (All
  report) include the added variants. `NumSNV_LoF` counts `Splice_Site`
  variants, as before, and does not count `Splice_Region` variants.

| Report | Script | New file | Was |
|--------|--------|----------|-----|
| SNV | `report01.R` | `*_SNV_Report01_v6.xlsx` | v5 |
| All (WGS) | `reportAll.R` | `*_All_Report01_v4.xlsx` | v3 |

---

## 2. Genome QC files from the project's Map folder (`2913555`)

When the project folder has `Map/out/metrics`, `doPost.sh` passes
`--metrics=Map/out/metrics` to `qcWGSReportV1.R`, which then reads the
Picard files there first. Files not found there are still looked up from
the BAM paths of the run's mapping file. Without the folder the report
runs as before.

---

## 3. Tempo submodule

No change: still `bc157f0a` on `devs`.

---

## 4. Documentation (`97c7503`, `2f81d22`, `d04f854`)

- `docs/output.md`, `docs/methods.md`, `docs/DESCRIPTION_ALL_REPORT.md`:
  the new rule. `docs/output.md` also describes the `HGVSc` column and
  the OncoKB label of a splice region variant.
- `docs/output_WES.md`, `docs/output_WGS.md`: the new report file names.
- `CLAUDE.md`: `snv_rules.R`, its test and the report versions.

---

## 5. Tested

- `scripts/rsrc/test_snv_rules.R` passes.
- The six unfiltered MAFs of one exome project have the `HGVSc` and
  `oncogenic` columns that the reports now read from them.
- **Exome.** `doPost.sh` ended `OK` on one exome pair on 2026-12-23 at
  `v3.3.0-4-gd04f854`, which has the report code of this release. The
  Mutations sheet has 788 rows, one of them kept only by the new rule: a
  `Splice_Region` variant with no protein change, labeled
  `Likely Oncogenic`.
- **Genome.** Not run for this release: neither the new `reportAll.R`
  nor the `Map/out/metrics` lookup of `doPost.sh` has a recorded test on
  real data.

---

## 6. Known issues

New in the notes of this release:

- **The OncoKB annotator can give a variant the label of another variant
  of the same gene** (#43). It stores its answers by gene, protein change
  and tumor type, so in one MAF all variants of a gene with no protein
  change get the answer for the first one. A splice region variant can
  lose its label this way and be left out of the reports. This is
  expected to be more common in genomes. The error was there before this
  release; the fix belongs in the Tempo annotation step.
- A splice variant with no protein change and no oncogenic label is left
  out of the reports. It remains in the MAF.
- A labeled TERT `5'UTR` variant is left out, as before. The rule keeps
  only `5'Flank`.
- **`InFrame` in the `SVFreq_HV` sheet is unreliable** (#42, critical):
  iAnnotateSV labels every intron-to-intron fusion in frame. Reported
  after v3.3.0; not changed here.

The issues listed in `CHANGE_REPORT_v3.3.0.md` as open are not changed
by this release, with one exception. A genome project whose BAMs were not
made by our Map stage could not pass `doPost.sh` (#10). It can now give
the Picard files in `Map/out/metrics/<SAMPLE>/` of the project folder.

---

## 7. Upgrade notes

- No submodule change and no pipeline rerun is needed. To get the new
  reports for a finished run, rerun `doPost.sh`.
- `doPost.sh` does not remove the v5 and v3 report files of an earlier
  run. Remove them from `post/reports` before `deliver.sh` if they should
  not be delivered with the new ones (#33).
- Code that reads the Mutations sheet by column number needs a change:
  every column after `Alteration` moves by one.
- Mutation counts can be higher than in an earlier delivery of the same
  project.
