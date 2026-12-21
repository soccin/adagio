#!/bin/bash

set -eu -o pipefail
SDIR="$( cd "$( dirname "$0" )" && pwd )"
RDIR=$(realpath $SDIR/..)

#
# Status file, in the project folder (not delivered): RUNNING while this
# script runs, then OK (with any WARNING lines of the steps) or FAILED
# (with the step and the end of its output). bin/deliver.sh delivers
# only when it says OK.
#
STATUS=$PWD/post_status.txt
STEP="start"
STEP_LOG=$(mktemp "$PWD/.post_step.XXXXXX")
WARNINGS=()

echo "RUNNING $(date '+%Y-%m-%d %H:%M:%S')" > "$STATUS"

on_exit() {
    local rc=$1
    if [ "$rc" != "0" ]; then
        {
            echo "FAILED $(date '+%Y-%m-%d %H:%M:%S')"
            echo "Step: $STEP"
            echo "Exit: $rc"
            echo "Last lines of its output:"
            tail -n 40 "$STEP_LOG"
        } > "$STATUS"
        echo -e "\nERROR: doPost.sh failed at: $STEP (exit $rc); see $STATUS"
        echo -e "This project cannot be delivered until this is resolved and doPost.sh rerun.\n"
    fi
    rm -f "$STEP_LOG"
}
trap 'on_exit $?' EXIT

# Run one step: print it, keep its output for the status file, and keep
# its WARNING lines for the end
run_step() {
    STEP="$*"
    echo "=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-="
    echo "$@"
    echo
    "$@" 2>&1 | tee "$STEP_LOG"
    local w
    while IFS= read -r w; do
        WARNINGS+=("$w")
    done < <(grep "^WARNING" "$STEP_LOG" || true)
}

# A failed FACETS refit (bin/refitFacets.sh) can leave out/ broken; it
# writes runlog/refit_FAILED.txt, which a later refit that succeeds removes
STEP="check for a failed FACETS refit"
for REFIT_FAILED in out/*/runlog/refit_FAILED.txt; do
    if [ -e "$REFIT_FAILED" ]; then
        cat "$REFIT_FAILED" | tee "$STEP_LOG"
        exit 1
    fi
done

STEP="copy pipeline_info"
mkdir -p post/pipeline_info

cp out/*/pipeline_info/*html post/pipeline_info
cp out/*/pipeline_info/*txt post/pipeline_info
cp out/*/pipeline_info/*pdf post/pipeline_info 2>/dev/null || true

STEP="read ASSAY_TYPE from the run log"
ASSAY=$(cat out/*/runlog/cmd.sh.log | fgrep ASSAY_TYPE | awk '{print $2}')

# Each assay has its own output doc (docs/MAKE_DOCS.sh), copied to
# post/docs at the end, and its own delivery email (bin/deliver.sh), so
# any other ASSAY_TYPE stops here
case "$ASSAY" in
    exome)  DOC_TAG=WES ;;
    genome) DOC_TAG=WGS ;;
    *)
        echo "ERROR: ASSAY_TYPE '$ASSAY' in out/*/runlog/cmd.sh.log: must be exome or genome" | tee "$STEP_LOG"
        exit 1
        ;;
esac

run_step Rscript $RDIR/scripts/report01.R $ASSAY

# FACETS QC table (no QC PDF: the QC reports below make them)
run_step Rscript $RDIR/scripts/qcReport01.R $ASSAY

# Exome QC against the QC background (scripts/qcWESReportV1.R). It reads
# the Picard files of scripts/picardqc/doPicardQC.sh, which the WES run
# script runs and waits for. No background (target or sequencer): a
# WARNING and no report, so the delivery has no QC PDF. An error stops
# this script: the project cannot be delivered as it is.
if [ "$ASSAY" == "exome" ]; then
    run_step Rscript $RDIR/scripts/qcWESReportV1.R
fi

# Genome QC against fixed limits (scripts/qcWGSReportV1.R). It reads the
# Picard files of the Map stage: first from Map/out/metrics of the project
# folder, if there is one (bin/deliver.sh delivers the same folder), then
# from the folders found from the BAM paths of the run's mapping file. A
# missing file stops this script: the project cannot be delivered as it is.
if [ "$ASSAY" == "genome" ]; then
    METRICS_OPT=()
    if [ -d "Map/out/metrics" ]; then
        METRICS_OPT=(--metrics=Map/out/metrics)
    fi
    run_step Rscript $RDIR/scripts/qcWGSReportV1.R "${METRICS_OPT[@]+"${METRICS_OPT[@]}"}"
    run_step Rscript $RDIR/scripts/reportSV01.R
fi

STEP="copy the FACETS plots"
mkdir -p post/plots/facets
cp $(find out -name '*purity.CNCF.png') post/plots/facets

run_step Rscript $RDIR/scripts/reportFacets01.R

# The FACETS unmatched list against Conpair concordance: a WARNING for a
# pair that is discordant and not listed, or listed and concordant, or
# that could not be checked. The list is an exome option, so the advice
# for a discordant pair depends on the assay
run_step Rscript $RDIR/scripts/checkFacetsNormals.R $ASSAY

if [ "$ASSAY" == "genome" ]; then
    # Combined SV/SNV/CNV report, needs the SV calls so WGS only
    run_step Rscript $RDIR/scripts/reportAll.R
    cp $RDIR/docs/DESCRIPTION_ALL_REPORT.md post/reports
fi

# The output doc of the assay, PDF and HTML, in post/docs; the delivery
# email points to it. The copy that older runs put in pipeline_info is
# removed so only one is delivered
STEP="copy the output doc"
mkdir -p post/docs
cp "$RDIR/docs/output_$DOC_TAG.pdf" "$RDIR/docs/output_$DOC_TAG.html" post/docs
rm -f post/pipeline_info/output.html

STEP="write version.txt"
CMD_LOG=post/pipeline_info/version.txt

GTAG=$(git --git-dir=$RDIR/.git --work-tree=$RDIR describe --long --tags --dirty="-UNCOMMITED" --always)
GURL=$(git --git-dir=$RDIR/.git --work-tree=$RDIR config --get remote.origin.url)

cp out/*/runlog/cmd.sh.log post/pipeline_info

# The project's FACETS pair lists, if any: pairs refit with a manual
# dipLogR (bin/refitFacets.sh) and pairs whose normal is from another
# person (--facets-unmatched). A copy left in post/ by an earlier run of
# this project folder is removed first, so that a run with no list does
# not deliver an old one
STEP="copy the FACETS pair lists"
for PAIR_LIST in facets_dipLogR.csv facets_unmatched.csv; do
    rm -f post/pipeline_info/$PAIR_LIST
    for LIST_FILE in out/*/runlog/$PAIR_LIST; do
        if [ -e "$LIST_FILE" ]; then
            cp "$LIST_FILE" post/pipeline_info
        fi
    done
done

STEP="write version.txt"
cat <<-END_VERSION > $CMD_LOG
DATE: $(date)
SDIR: $RDIR
GURL: $GURL
GTAG: $GTAG
ASSAY: $ASSAY
END_VERSION

#
# Done: OK, with the steps' warnings repeated here so they are not
# missed in the output above
#
{
    echo "OK $(date '+%Y-%m-%d %H:%M:%S')"
    for w in "${WARNINGS[@]+"${WARNINGS[@]}"}"; do
        echo "$w"
    done
} > "$STATUS"

echo "=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-="
if [ ${#WARNINGS[@]} -gt 0 ]; then
    echo "doPost.sh finished with ${#WARNINGS[@]} warning(s):"
    printf '  %s\n' "${WARNINGS[@]}"
else
    echo "doPost.sh finished"
fi
