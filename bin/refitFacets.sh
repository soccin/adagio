#!/bin/bash
#SBATCH -J Adagio-FacetsRefit
#SBATCH -o SLM/adagioFacetsRefit.%j.out
#SBATCH -c 4
#SBATCH -t 2-00:00:00
#SBATCH --partition cmobic_cpu
#SBATCH --qos=priority

#
# Refit FACETS for some pairs of a finished WES run with a manual
# dipLogR, by resuming the run's Nextflow session in its WORKDIR with
# Tempo's --facetsDipLogR. Only the refit pairs' FACETS fit and what
# depends on it rerun (FACETS QC, MAF annotation, MultiQC, cohort
# files); alignment, variant calling and the snp-pileup stay cached.
#
# Run from the project folder (the one containing out/), then rerun
# bin/doPost.sh:
#
#   sbatch $ADIR/bin/refitFacets.sh DIPLOGR.csv
#
# DIPLOGR.csv has the header SAMPLE,DIPLOGR; SAMPLE is the tumor id.
#
# Every manual dipLogR of the project is kept in
# out/<PROJECT_ID>/runlog/facets_dipLogR.csv and the whole list is
# passed to Tempo each time, so a later refit of other pairs keeps the
# earlier ones. A manual resume of the run must pass that file too
# (--facetsDipLogR). Without it Tempo uses the refit pairs' default fits
# again, but takes them from its cache without publishing them, so out/
# is left with a mix of refit and default results.
#
# For the same reason a pair may not go back to an earlier value of this
# run other than its last one: the cached fit would not be published and
# out/ would keep the last fit. The script stops on such a value (#30);
# use a slightly different one. Each completed fit is recorded in
# facets_dipLogR_fits.csv in the run's WORKDIR, with the cache.
#
# If the run was started with --facets-unmatched, its list
# (out/<PROJECT_ID>/runlog/facets_unmatched.csv) is passed again, so a
# refit pair whose normal is from another person stays in FACETS
# unmatched mode and the other pairs keep their cached fits. If the run
# had a list and that file is gone, the script stops: without it the
# listed pairs would be refit in matched mode.
#
# The refit pairs' current FACETS folders (without the snp-pileup) are
# copied to facets_refit/<DATE>/ in the project folder first.
#
# If nextflow fails, or a refit pair has no DoFacetsRefit task that
# completed in this run's trace, the script writes
# out/<PROJECT_ID>/runlog/refit_FAILED.txt, keeps the old dipLogR list
# and exits 1; bin/doPost.sh then fails, so the project cannot be
# delivered until a refit succeeds.
#
# Exception: a run started before the --facets-unmatched change (adagio
# v3.2.4 or older) has no cached FACETS task that this adagio can reuse,
# because the DoFacets command changed. Its first refit reruns the
# snp-pileup and the fit of every pair. The pairs that are not refit get
# the same fit again; their fits are not copied to facets_refit/.
#

OPWD=$PWD

# See runTempoWESCohort.sh: an sbatch wrapper passes the script folder
if [ -n "$SBATCH_SCRIPT_DIR" ]; then
    SDIR="$SBATCH_SCRIPT_DIR"
else
    SDIR="$( cd "$( dirname "$0" )" && pwd )"
fi

ADIR=$(realpath $SDIR/..)
export PATH=$ADIR/bin:$PATH

set -ue

if [ "$#" -ne 1 ]; then
    echo
    echo "usage: refitFacets.sh DIPLOGR.csv"
    echo
    echo "  DIPLOGR.csv  header SAMPLE,DIPLOGR; SAMPLE is the tumor id"
    echo
    echo "  Run from the project folder; then rerun bin/doPost.sh"
    echo
    exit 1
fi

NEW_CSV=$(realpath $1)

if [ ! -e "$NEW_CSV" ]; then
    echo -e "\nERROR: no file $1\n"
    exit 1
fi

#
# The run log of the project
#
CMD_LOGS=(out/*/runlog/cmd.sh.log)
if [ "${#CMD_LOGS[@]}" -ne 1 ] || [ ! -e "${CMD_LOGS[0]}" ]; then
    echo -e "\nERROR: need exactly one out/*/runlog/cmd.sh.log; run from the project folder\n"
    exit 1
fi
CMD_LOG=$(realpath ${CMD_LOGS[0]})

getLogField() {
    grep -m1 "^$1: " $CMD_LOG | sed "s/^$1: //"
}

ASSAY_TYPE=$(getLogField ASSAY_TYPE)
WORKDIR=$(getLogField WORKDIR)
UUID=$(getLogField UUID)
PROJECT_ID=$(getLogField PROJECT_ID)
LOG_ADIR=$(getLogField ADIR)
WORKFLOWS=$(getLogField WORKFLOWS)

if [ "$ASSAY_TYPE" != "exome" ]; then
    echo -e "\nERROR: ASSAY_TYPE is '$ASSAY_TYPE'; refitFacets.sh supports exome runs only\n"
    exit 1
fi

if [ ! -d "$WORKDIR/.nextflow" ]; then
    echo -e "\nERROR: the run's WORKDIR is gone: $WORKDIR"
    echo -e "A refit needs it to resume the run. Rerun the project from scratch.\n"
    exit 1
fi

# Outputs go to this project folder; this lets a copy of the project
# folder be refit without touching the original
ODIR=$(pwd -P)/out/${PROJECT_ID}

#
# The run's nextflow command (the first one in the log), split into
# words. The logged command has no quoted arguments.
#
NF_LINE=$(grep -m1 "^nextflow run " $CMD_LOG)
read -r -a NF_WORDS <<< "$NF_LINE"

# Use this adagio (it has the refit code) and this project's out/; drop
# an earlier --facetsDipLogR, and the --facetsUnmatched of the run, which
# is added again below from this project's out/
NF_ARGS=()
PAIRING=""
LOG_UNMATCHED=""
i=0
while [ $i -lt ${#NF_WORDS[@]} ]; do
    w=${NF_WORDS[$i]}
    case $w in
        --outDir)
            i=$((i+1))
            ;;
        --facetsDipLogR)
            i=$((i+1))
            ;;
        --facetsUnmatched)
            i=$((i+1))
            LOG_UNMATCHED=${NF_WORDS[$i]}
            ;;
        --pairing)
            i=$((i+1))
            PAIRING=${NF_WORDS[$i]}
            NF_ARGS+=(--pairing "$PAIRING")
            ;;
        *)
            NF_ARGS+=("${w/#$LOG_ADIR/$ADIR}")
            ;;
    esac
    i=$((i+1))
done

if [ -z "$PAIRING" ] || [ ! -e "$PAIRING" ]; then
    echo -e "\nERROR: cannot find the pairing file of the run: '$PAIRING'\n"
    exit 1
fi

#
# The run's list of pairs whose normal is from another person, if any.
# A run that was started with a list must still have it: without the
# file the listed pairs would be refit in matched mode.
#
UNMATCHED_CSV=$ODIR/runlog/facets_unmatched.csv
UNMATCHED_ARGS=()
if [ -e "$UNMATCHED_CSV" ]; then
    UNMATCHED_ARGS=(--facetsUnmatched $UNMATCHED_CSV)
elif [ -n "$LOG_UNMATCHED" ]; then
    echo -e "\nERROR: the run was started with --facetsUnmatched $LOG_UNMATCHED"
    echo -e "but $UNMATCHED_CSV does not exist."
    echo -e "Without it the listed pairs would be refit in matched mode. Put the file back, then rerun.\n"
    exit 1
fi

#
# Check DIPLOGR.csv and merge it into the project's list. The new list
# is written next to the current one and only replaces it once nextflow
# succeeds.
#
DIPLOGR_CSV=$ODIR/runlog/facets_dipLogR.csv
DIPLOGR_NEW=$ODIR/runlog/facets_dipLogR.csv.new

#
# Every completed refit fit of this run, in order, kept in its WORKDIR
# with the Nextflow cache (a new run has a new WORKDIR and no fits).
# refitFacetsCSV.R stops a pair from going back to an earlier value
# other than its last: Nextflow would take that fit from its cache and
# not publish it again, so out/ would keep the last fit (#30).
#
REFIT_FITS=$WORKDIR/facets_dipLogR_fits.csv
FITS_ARGS=()
if [ -e "$REFIT_FITS" ]; then
    FITS_ARGS=("$REFIT_FITS")
fi

REFIT_PAIRS=$(Rscript $ADIR/scripts/refitFacetsCSV.R $NEW_CSV $PAIRING $DIPLOGR_CSV $DIPLOGR_NEW ${FITS_ARGS[@]+"${FITS_ARGS[@]}"})

#
# Keep the current fits of the refit pairs
#
DS=$(date +%Y%m%d_%H%M%S)
ARCHIVE=$OPWD/facets_refit/$DS
mkdir -p $ARCHIVE
cp $NEW_CSV $ARCHIVE/
if [ -e "$DIPLOGR_CSV" ]; then
    cp $DIPLOGR_CSV $ARCHIVE/facets_dipLogR.before.csv
fi
for PAIR in $REFIT_PAIRS; do
    FDIR=$ODIR/somatic/$PAIR/facets/$PAIR
    if [ -d "$FDIR" ]; then
        rsync -a --exclude="*.snp_pileup.gz" $FDIR/ $ARCHIVE/$PAIR/
    fi
done
echo "Current fits of the refit pairs copied to $ARCHIVE"

#
# Resume the run in its WORKDIR, with the run script's environment
#
export NXF_SINGULARITY_CACHEDIR=/scratch/core001/bic/socci/opt/singularity/cachedir
export TMPDIR=/scratch/core001/bic/socci/Adagio/$UUID
export NXF_OPTS="-Xms1g -Xmx4g -Djava.io.tmpdir=$TMPDIR"
unset SBATCH_QOS

mkdir -p $TMPDIR
pushd $WORKDIR

LOG=${PROJECT_ID}_refitFacets_${DS}.log

echo "${NF_ARGS[@]}" --outDir $ODIR --facetsDipLogR $DIPLOGR_NEW ${UNMATCHED_ARGS[@]+"${UNMATCHED_ARGS[@]}"} > $LOG

# Tempo names its trace execution_trace_<launch time>.txt in the same
# format, so the traces of this run are those named at or after this
NF_START=$(date +%Y-%m-%d_%H-%M-%S)

# No pipefail: the pipeline's status is tee's, so set -e does not stop
# here and PIPESTATUS has nextflow's
"${NF_ARGS[@]}" \
    --outDir $ODIR \
    --facetsDipLogR $DIPLOGR_NEW \
    ${UNMATCHED_ARGS[@]+"${UNMATCHED_ARGS[@]}"} \
    2> ${LOG/.log/.err} \
    | tee -a $LOG
NF_EXIT=${PIPESTATUS[0]}

popd

#
# A failed refit can leave out/ broken: with the IRIS errorStrategy a
# DoFacetsRefit task that fails every attempt is ignored and nextflow
# exits 0, but the pair's fit was already taken out of the run, so the
# cohort files are rebuilt without it. Write REFIT_FAILED, which stops
# bin/doPost.sh (and so bin/deliver.sh), keep the old dipLogR list, and
# exit 1. A later refit that succeeds removes the file.
#
REFIT_FAILED=$ODIR/runlog/refit_FAILED.txt

refit_failed() {
    rm -f $DIPLOGR_NEW
    {
        echo "ERROR: FACETS refit $DS failed: $1"
        echo "Nextflow log: $WORKDIR/$LOG"
        echo "out/ may be incomplete and must not be delivered. Fix or drop"
        echo "these pairs in the CSV and rerun bin/refitFacets.sh; this file"
        echo "is removed when a refit succeeds. The dipLogR list is unchanged."
    } | tee $REFIT_FAILED
    exit 1
}

# The pairs with a DoFacetsRefit task that ended COMPLETED (or CACHED)
# in this run's trace
TRACES=()
for TRACE in $ODIR/pipeline_info/execution_trace_*.txt; do
    [ -e "$TRACE" ] || continue
    TRACE_TIME=$(basename $TRACE .txt)
    TRACE_TIME=${TRACE_TIME#execution_trace_}
    if [ "${TRACE_TIME//[^0-9]/}" -ge "${NF_START//[^0-9]/}" ]; then
        TRACES+=("$TRACE")
    fi
done

FIT_PAIRS=""
if [ "${#TRACES[@]}" -gt 0 ]; then
    FIT_PAIRS=$(awk -F'\t' '
        FNR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
        $col["process"] ~ /DoFacetsRefit$/ && ($col["status"] == "COMPLETED" || $col["status"] == "CACHED") {
            print $col["tag"]
        }' "${TRACES[@]}" | sort -u)
fi

# Record their values in REFIT_FITS before any failure check: a fit
# that completed is in the cache and in out/ even if the refit failed
if [ -n "$FIT_PAIRS" ]; then
    if [ ! -e "$REFIT_FITS" ]; then
        echo "TUMOR_ID,NORMAL_ID,DIPLOGR" > $REFIT_FITS
    fi
    awk -F, -v fits="$FIT_PAIRS" '
        BEGIN { n = split(fits, f, "\n"); for (i = 1; i <= n; i++) done[f[i]] = 1 }
        FNR > 1 && (($1 "__" $2) in done)' $DIPLOGR_NEW >> $REFIT_FITS
fi

if [ "$NF_EXIT" != "0" ]; then
    refit_failed "nextflow exited $NF_EXIT"
fi

# Each refit pair needs a fit of this run
if [ "${#TRACES[@]}" -eq 0 ]; then
    refit_failed "no trace file of this run in $ODIR/pipeline_info"
fi

FAILED_PAIRS=""
for PAIR in $REFIT_PAIRS; do
    if ! grep -qxF "$PAIR" <<< "$FIT_PAIRS"; then
        FAILED_PAIRS="$FAILED_PAIRS $PAIR"
    fi
done
if [ -n "$FAILED_PAIRS" ]; then
    refit_failed "no new fit for$FAILED_PAIRS"
fi

rm -f $REFIT_FAILED
mv $DIPLOGR_NEW $DIPLOGR_CSV
cp $DIPLOGR_CSV $ARCHIVE/facets_dipLogR.after.csv

GTAG=$(git --git-dir=$ADIR/.git --work-tree=$ADIR describe --long --tags --dirty="-UNCOMMITED" --always)

cat <<-END_REFIT >> $CMD_LOG

FACETS refit: $DS
  GTAG: $GTAG
  Script: $0 $*
  dipLogR list: $DIPLOGR_CSV
  Refit pairs: $(echo $REFIT_PAIRS)
  Previous fits: $ARCHIVE
  Command: ${NF_ARGS[@]} --outDir $ODIR --facetsDipLogR $DIPLOGR_CSV ${UNMATCHED_ARGS[@]+"${UNMATCHED_ARGS[@]}"}
END_REFIT

RUN_REPORT=RUN_REPORT_$(date +%y%m%d)_refitFacets.md
Rscript $ADIR/scripts/nfTraceReport.R | tee $RUN_REPORT
TRACE_EXIT=${PIPESTATUS[0]}
if [ "$TRACE_EXIT" != "0" ]; then
    echo -e "\nWARNING: nfTraceReport.R failed (exit $TRACE_EXIT); $RUN_REPORT is incomplete\n"
fi

PAIR_CHECK=0
Rscript $ADIR/scripts/checkPairOutputs.R $PAIRING $ODIR $WORKFLOWS || PAIR_CHECK=$?
if [ "$PAIR_CHECK" != "0" ]; then
    exit $PAIR_CHECK
fi

echo -e "\nFACETS refit done. Rerun bin/doPost.sh to update the reports.\n"
exit 0
