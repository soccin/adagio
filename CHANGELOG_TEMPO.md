# CHANGELOG - Tempo Submodule

This changelog documents all changes to the tempo submodule from commit `00eb724` to `bc157f0a` (29 commits total).

## adagio v3.3.1 (2026-12-23)

No tempo change; still `bc157f0a` on `devs`.

## adagio v3.3.0 (2026-12-17)

Tempo moves from `a7ecd35a` to `bc157f0a` (3 commits: `c71c1adf`,
`3929c69b`, `bc157f0a`); `git describe` gives `cordelia-01-12-gbc157f0a`.
This change to FACETS is why adagio starts a new codename, Miranda. No
tempo tag is made for it yet.

The development branch is now `devs`. It has every commit of `devs-iris`
and `devs/iris`, which were deleted from `soccin/tempo` on 2026-12-17,
and the two feature branches below. `git submodule update --remote` in
adagio v3.2.4 or older fails, because its `.gitmodules` names a deleted
branch; a normal clone or `git submodule update --init` still works.
A tempo clone made before this needs `git fetch --prune`.

Branch `feat/facets-diplogr-01` from `a7ecd35a`: refit FACETS with a
manual dipLogR.

- New param `facetsDipLogR` (default `false`): a CSV
  `TUMOR_ID,NORMAL_ID,DIPLOGR` of pairs to refit.
- New process `DoFacetsRefit` (`modules/process/Facets/DoFacetsRefit.nf`):
  the fit half of `DoFacets` from its snp-pileup, with
  `run-facets-wrapper.R --dipLogR`. Same outputs and publish paths.
- `facets_wf.nf`: listed pairs go to `DoFacetsRefit`; each emitted
  channel has the `DoFacets` fit for other pairs and the refit for
  listed ones. The run stops if a listed pair is not in the run.
- `DoFacets.nf`: a `saveAs` on the fit `publishDir` lines skips listed
  pairs, so a cached `DoFacets` does not republish the default fit on
  `-resume`. The script block is unchanged, so `DoFacets` stays cached.
- `modules/function/facets_diplogr.nf`: reads and checks the CSV.
- `conf/containers.config`: `DoFacetsRefit` container.

Branch `feat/facets-unmatched-01` from `feat/facets-diplogr-01`: FACETS
unmatched mode for pairs whose normal is from another person.

- New param `facetsUnmatched` (default `false`): a CSV
  `TUMOR_ID,NORMAL_ID,HET_THRESH` of such pairs.
- New script `containers/facets-suite-preview-htstools/run-facets-wrapper-tempo.R`:
  the image's `run-facets-wrapper.R` (facetsSuite 2.0.8) with two added
  options, `--unmatched` and `--het-thresh`, which it passes to
  `facets::preProcSample`. In unmatched mode it rewrites the
  `# unmatched =` line of the legacy `.out` files as
  `# unmatched = TRUE, het.thresh <value>`; it adds no line, because
  `create_metadata_file.py` (`MetaDataParser`) reads purity and ploidy
  from the `.out` file by line number. The image is not
  changed or rebuilt; the script is run inside it from the
  `custom_scripts` folder. Every difference from the image's wrapper
  has a comment that starts with `Tempo:`. The script has its own copy
  of `facetsSuite::run_facets` (2.0.8) and stops if the installed
  facetsSuite is another version.
- `DoFacets.nf`, `DoFacetsRefit.nf`: the input tuple gains
  `val(hetThresh)` (`""` for a matched pair); both run
  `run-facets-wrapper-tempo.R`, with `--unmatched --het-thresh` when a
  threshold is given. One fit per pair; no new process. The script
  block of `DoFacets` changed, so its cache from earlier runs is not
  reused.
- `facets_wf.nf`: adds each pair's threshold to the inputs of `DoFacets`
  and `DoFacetsRefit`. The run stops if a listed pair is not in the run.
- `modules/function/facets_diplogr.nf`: `facetsUnmatchedMap()` reads and
  checks the CSV (threshold above 0 and below 0.5, not 0.25, which
  facets replaces by 0.10); `facetsHetThresh()`. Its comments give the
  CSV format, the het SNP rule (tumor depth of at least 50 included) and
  how the threshold relates to tumor purity.

## adagio v3.2.4 (2026-11-29)

No tempo change; still `a7ecd35a` on `devs-iris`. The CollectHsMetrics
and CollectAlignmentSummaryMetrics runs (`scripts/picardqc/`) and the
exome QC report are in adagio, not in tempo.

## adagio v3.2.3 (2026-11-23)

No tempo change; still `a7ecd35a` on `devs-iris`. The uncapped
CollectHsMetrics rerun is done in adagio (`scripts/hsmetrics/`), not in
tempo.

## adagio v3.2.2 (2026-10-03)

No tempo change; still `a7ecd35a`. The tracking branch in `.gitmodules` is
renamed from `devs/iris` to `devs-iris`; the commit is on both branches.

---

## Changes: ed83b1b0..a7ecd35a (2026-09-05)

Branch moved from `ccs/update-250925` to `devs/iris`.

### QC
- **a7ecd35a**: Merge branch 'fix/qcqualmap' into devs/iris (Nicholas D. Socci, 2026-09-05)
- **d83b4150**: feat(qc): add skipQualimap option to bypass bamqc (Nicholas D. Socci, 2026-09-05)
  - New `params.skipQualimap` (default `false`) in `nextflow.config`. When set,
    `QcQualimap` emits its declared outputs without running `qualimap bamqc`.
    The rawdata stub is a valid empty tar (`--files-from /dev/null`) because
    all three MultiQC processes untar it; a zero-byte file would kill them.
  - `qualimap bamqc -nt` changed from `task.cpus * 2` to `task.cpus`. This is
    shared code and also applies to JUNO, where the worker pool is idle ~97%
    of the run; it is a thread-count reduction, not a behaviour change.
  - adagio set `skipQualimap = true` in `conf/tempo-wgs-iris.config`
    (`44e88f7`) and reverted that for v3.2.1: Proj_18645_C (2026-09-29)
    completed bamqc under the 4/8-cpu, 20GB settings on master. No adagio
    config sets the parameter now, so bamqc runs on every path. The option
    stays in tempo for a future opt-in.
  - Trade-off when set: `SampleRunMultiQC`/`SomaticRunMultiQC` lose the Coverage,
    % Aligned, Error rate and Ins. size columns and the qualimap plots. The
    % Aligned criterion drops out of QC_Status silently rather than failing.
    Conpair, alfred and facets QC are unaffected.

---

## Changes: 8e6312e0..ed83b1b0 (2026-08-16)

### SV Callers
- **ed83b1b0**: Merge branch 'feat/ffpe-sv' into ccs/update-250925 (Nicholas D. Socci, 2026-08-16)
- **2ff7e96a**: docs(adagio): document SvABA ENCODE blacklist (Nicholas D. Socci, 2026-08-16)
- **356fa8db**: fix(sv): use adagio ENCODE exclude for Delly (Nicholas D. Socci, 2026-08-16)
- **e591a3e8**: feat(svaba): add ENCODE blacklist via -B (Nicholas D. Socci, 2026-08-16)
- **49773e01**: fix(svaba): match -p threads to task.cpus (Nicholas D. Socci, 2026-08-16)

Both SV region files resolve through `${projectDir}/../rsrc/` and
`defineReferenceMap` validates them at startup with `checkIfExists`, so tempo
now depends on its parent adagio checkout for every run, not only for SV
workflows.

---

## Changes: 957a2949..8e6312e0 (2025-10-06)

### IRIS Profile Support
- **8e6312e0**: docs(adagio): update README with iris profile and date (Nicholas D. Socci, 2025-10-06)
- **c7a3a026**: feat(iris): add iris profile configuration (Nicholas D. Socci, 2025-10-06)

## Changes: 00eb724..957a2949 (2025-09-25)

### Documentation Updates
- **957a2949**: docs(adagio): update README with patch merge info (Nicholas D. Socci, 2025-09-25)
- **8a57ec36**: docs(adagio): update version tracking with recent merges (Nicholas D. Socci, 2025-09-25)
- **38e5e5ae**: docs: add Adagio version tracking documentation (Nicholas D. Socci, 2025-09-25)

### Memory Optimization Features
- **f3239627**: feat(adagio): add memory optimization patches for markDups (Nicholas D. Socci, 2025-09-25)
- **18de6d21**: Update MergeBamsAndMarkDuplicates process to use params value `max_records_in_ram` to set argument for MarkDups (Nicholas D. Socci, 2025-07-06)
- **6510d859**: Add default max_records_in_ram parameter to juno.config (Nicholas D. Socci, 2025-07-06)

### Workflow Enhancements
- **b43dca30**: separating_hlatyping_and_lohhla_wf (Yixiao, 2025-08-28)
- **8ec3c85d**: enable MetaDataParser optional input (Yixiao, 2025-08-28)
- **67a23782**: mv RunNeoantigen.nf to separate process subdir (Yixiao, 2025-08-27)
- **5b6c4e4e**: separate RunNeoantigen from SNV (Yixiao, 2025-08-27)

### Upstream Merges
- **4b94163a**: Merge remote-tracking branch 'upstream/enhancement/neoantigen_parallel' into merges-250925 (Nicholas D. Socci, 2025-09-25)
- **2b80a1af**: Merge remote-tracking branch 'upstream/update/svaba' into merges-250925 (Nicholas D. Socci, 2025-09-25)
- **e90caa7a**: Merge remote-tracking branch 'upstream/feature/upgrade_delly_v126' into merges-250925 (Nicholas D. Socci, 2025-09-25)

### Branch Merges
- **d88e5d30**: Merge branch 'patch/01-maxRecsInRam' into ccs/update-250925 (Nicholas D. Socci, 2025-09-25)
- **a5286229**: Merge branch 'merges-250925' into ccs/update-250925 (Nicholas D. Socci, 2025-09-25)
- **9bb43035**: Merge branch 'enhancement/separating_hlatyping_and_lohhla_wf' into ccs/update-250925 (Nicholas D. Socci, 2025-09-25)
- **34d35803**: Merge branch 'enhancement/separating_neoantigen' of https://github.com/mskcc/tempo into enhancement/separating_hla_and_lohhla_wf (Yixiao, 2025-08-28)

---
