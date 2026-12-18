#!/bin/bash
#SBATCH -J Adagio-WES
#SBATCH -o SLM/adagioWES.%j.out
#SBATCH -c 4
#SBATCH -t 7-00:00:00
#SBATCH --partition cmobic_cpu
#SBATCH --qos=priority
#SBATCH --mail-user=soccin@mskcc.org
#SBATCH --mail-type=END,FAIL

OPWD=$PWD

# Vanilla sbatch runs scripts from a temp folder copy, breaking
# relative paths. I have an sbatch wrapper (~/bin/sbatch) that
# preserves the original directory via:
#   sbatch --export=SBATCH_SCRIPT_DIR="$SCRIPT_DIR"
# allowing jobs to access their original location through
# $SBATCH_SCRIPT_DIR for proper path resolution.
#
if [ -n "$SBATCH_SCRIPT_DIR" ]; then
    SDIR="$SBATCH_SCRIPT_DIR"
else
    SDIR="$( cd "$( dirname "$0" )" && pwd )"
fi

ADIR=$(realpath $SDIR/..)
export PATH=$ADIR/bin:$PATH

haveNextflow=$(which nextflow 2>/dev/null)

if [ "$haveNextflow" == "" ]; then
    echo -e "\n\n   Need to install nextflow; see adagio/docs\n\n"
    exit 1
fi

DS=$(date +%Y%m%d_%H%M%S)
UUID=${DS}_${RANDOM}

. $ADIR/bin/getClusterName.sh
echo \$CLUSTER=$CLUSTER
if [ "$CLUSTER" == "IRIS" ]; then

    CONFIG=iris
    TEMPO_PROFILE=iris

    export NXF_OPTS='-Xms1g -Xmx4g'
    export NXF_SINGULARITY_CACHEDIR=/scratch/core001/bic/socci/opt/singularity/cachedir
    export TMPDIR=/scratch/core001/bic/socci/Adagio/$UUID
    export WORKDIR=/scratch/core001/bic/socci/Adagio/$UUID/run

    # QoS is set per task in conf/tempo-wes-iris.config (qosFor). An
    # inherited SBATCH_QOS would override it and get every cpushort
    # submission rejected, so drop it here. The driver job keeps
    # whatever QoS it was submitted with.
    unset SBATCH_QOS

    REFERENCE_BASE="/data1/core001/rsrc/genomic"

else

    echo -e "\nUnknown cluster: $CLUSTER\n"
    exit 1

fi


#
# Use default CMO/MSKCC juno.config
# Put any over-rides in config files in adagio/conf
#

PIPELINE_CONFIG=tempo-wes-${CONFIG}
ASSAY_TYPE=exome

TARGETS_BASE="${REFERENCE_BASE}/mskcc-igenomes/grch37/tempo_targets"


set -ue

#
# Default workflows
#
DEFAULT_WORKFLOWS=snv,qc,facets
WORKFLOWS=$DEFAULT_WORKFLOWS
WORKFLOW_MODE="default"
ANONYMIZE=false
FACETS_UNMATCHED=""

# Save the full command line for the run log; the loop below shifts
# the options off
ARGS="$*"

#
# Parse optional workflow arguments
#
while [[ $# -gt 0 ]]; do
    case $1 in
        --workflows=*)
            WORKFLOWS="${1#*=}"
            WORKFLOW_MODE="replace"
            shift
            ;;
        --add-workflows=*)
            ADD_WORKFLOWS="${1#*=}"
            WORKFLOWS="${DEFAULT_WORKFLOWS},${ADD_WORKFLOWS}"
            WORKFLOW_MODE="add"
            shift
            ;;
        --facets-unmatched=*)
            # Tumors whose normal is from another person: a CSV
            # (SAMPLE or SAMPLE,HET_THRESH) or "all". For these pairs
            # FACETS calls het SNPs from the tumor.
            FACETS_UNMATCHED="${1#*=}"
            # An empty value (for example an unset shell variable) must
            # not start a run with every pair in matched mode
            if [ -z "$FACETS_UNMATCHED" ]; then
                echo -e "\nERROR: --facets-unmatched needs a value: a CSV file or 'all'\n"
                exit 1
            fi
            shift
            ;;
        --anonymize)
            # WES-only: anonymizes FASTQ read IDs before alignment.
            # WGS pipeline starts from BAMs, so this flag has no meaning there.
            ANONYMIZE=true
            shift
            ;;
        *)
            break
            ;;
    esac
done

if [ "$#" -lt "3" ]; then
    echo
    echo usage: runTempoWESCohort.sh [--workflows=W1,W2,...] [--add-workflows=W3,W4,...] [--anonymize] [--facets-unmatched=LIST] PROJECT_ID MAPPING.tsv PAIRING.tsv [AGGREGATE.tsv]
    echo
    echo "  --workflows=W1,W2,...      Replace default workflows (default: snv,qc,facets)"
    echo "  --add-workflows=W3,W4,...  Add to default workflows"
    echo "  --anonymize                Pass --anonymizeFQ to Tempo"
    echo "  --facets-unmatched=LIST    Tumors whose normal is from another person; FACETS"
    echo "                             calls het SNPs from the tumor for them. LIST is a CSV"
    echo "                             with the header SAMPLE or SAMPLE,HET_THRESH (SAMPLE is"
    echo "                             the tumor id), or 'all' for every pair"
    echo
    echo "  Available workflows:"
    echo "    Somatic: snv, mutsig, lohhla, facets, msisensor"
    echo "    Germline: germsnv"
    echo "    QC: qc"
    echo
    exit
fi

PROJECT_ID=$1
MAPPING=$(realpath $2)
PAIRING=$(realpath $3)
if [ "$#" == "4" ]; then
    AGGREGATE=$(realpath $4)
else
    AGGREGATE=true
fi

ODIR=$(pwd -P)/out/${PROJECT_ID}

echo \$ODIR=$ODIR

#
# Files left by bin/refitFacets.sh in an earlier run of this project
# folder. A new run does not apply them (every pair starts from the
# default dipLogR), but the reports and doPost.sh would read them: the
# old pairs would be marked manual_dipLogR and always kept, and an old
# refit_FAILED.txt would stop doPost.sh.
#
for REFIT_FILE in facets_dipLogR.csv refit_FAILED.txt; do
    if [ -e "$ODIR/runlog/$REFIT_FILE" ]; then
        echo -e "\nERROR: $ODIR/runlog/$REFIT_FILE is from an earlier refit of this project."
        echo -e "A new run does not apply it, but the reports would read it."
        echo -e "Run bin/clean.sh, or remove the file, then start the run again.\n"
        exit 1
    fi
done

#
# Pairs whose normal is from another person (--facets-unmatched). The
# list is checked against the pairing file before anything runs and
# written in Tempo's format to the run log folder, where the reports
# (scripts/rsrc/facets_rules.R), doPost.sh and refitFacets.sh read it.
# A list left there by an earlier run of this project folder is
# replaced; without the option it stops the run, because the reports
# would label its pairs as unmatched.
#
FACETS_UNMATCHED_CSV=$ODIR/runlog/facets_unmatched.csv
if [ -n "$FACETS_UNMATCHED" ]; then
    if [[ ",$WORKFLOWS," != *",facets,"* ]]; then
        echo -e "\nERROR: --facets-unmatched needs the facets workflow; workflows are $WORKFLOWS\n"
        exit 1
    fi
    if [ "$FACETS_UNMATCHED" != "all" ]; then
        FACETS_UNMATCHED=$(realpath $FACETS_UNMATCHED)
    fi
    mkdir -p $ODIR/runlog
    Rscript $ADIR/scripts/facetsUnmatchedCSV.R $FACETS_UNMATCHED $PAIRING $FACETS_UNMATCHED_CSV
elif [ -e "$FACETS_UNMATCHED_CSV" ]; then
    echo -e "\nERROR: $FACETS_UNMATCHED_CSV exists but --facets-unmatched was not given."
    echo -e "The reports would label its pairs as unmatched. Remove the file or give the option.\n"
    exit 1
fi

mkdir -p $WORKDIR
pushd $WORKDIR

LOG=${PROJECT_ID}_runTempoWESCohort.log

echo \$WORKDIR=$(realpath .) >$LOG
echo \$ODIR=$ODIR >>$LOG

#
# Check if in backgroup or forground
#
# https://unix.stackexchange.com/questions/118462/how-can-a-bash-script-detect-if-it-is-running-in-the-background
#

case $(ps -o stat= -p $$) in
  *+*) ANSI_LOG="true" ;;
  *) ANSI_LOG="false" ;;
esac

#
# Full workflow options
#   Somatic: --workflows="snv,qc,facets,msisensor,mutsig,lohhla"
#   Germline: --workflows="germsnv,qc"
#   SV calling (sv, germsv) is WGS only
#
# WORKFLOWS is now set earlier based on command-line arguments

if [ "$ANONYMIZE" == "true" ]; then
    NF_PARAMS="--anonymizeFQ"
else
    NF_PARAMS=""
fi

if [ -n "$FACETS_UNMATCHED" ]; then
    NF_PARAMS="$NF_PARAMS --facetsUnmatched $FACETS_UNMATCHED_CSV"
fi

nextflow run $ADIR/tempo/dsl2.nf -ansi-log $ANSI_LOG \
    -resume \
    -profile $TEMPO_PROFILE \
    -c $ADIR/conf/${CONFIG}.config \
    -c $ADIR/conf/${PIPELINE_CONFIG}.config \
    --reference_base=$REFERENCE_BASE \
    --targets_base=$TARGETS_BASE \
    --assayType $ASSAY_TYPE \
    --somatic \
    --workflows=$WORKFLOWS \
    --aggregate $AGGREGATE \
    --mapping $MAPPING \
    --pairing $PAIRING \
    --outDir $ODIR \
    $NF_PARAMS \
    2> ${LOG/.log/.err} \
    | tee -a $LOG
NF_EXIT=${PIPESTATUS[0]}

mkdir -p $ODIR/runlog

cp $MAPPING $PAIRING $ODIR/runlog
if [ "$AGGREGATE" != "true" ]; then
    cp $AGGREGATE $ODIR/runlog
fi

GTAG=$(git --git-dir=$ADIR/.git --work-tree=$ADIR describe --long --tags --dirty="-UNCOMMITED" --always)
GURL=$(git --git-dir=$ADIR/.git --work-tree=$ADIR config --get remote.origin.url)

cat <<-END_VERSION > $ODIR/runlog/cmd.sh.log
ADIR: $ADIR
CLUSTER: $CLUSTER
GURL: $GURL
GTAG: $GTAG
PWD: $OPWD
ODIR: $ODIR
WORKDIR: $WORKDIR
UUID: $UUID
PROJECT_ID: $PROJECT_ID
TEMPO_PROFILE: $TEMPO_PROFILE
ASSAY_TYPE: $ASSAY_TYPE
REFERENCE_BASE: $REFERENCE_BASE
TARGETS_BASE: $TARGETS_BASE
DEFAULT_WORKFLOWS: $DEFAULT_WORKFLOWS
WORKFLOWS: $WORKFLOWS
WORKFLOW_MODE: $WORKFLOW_MODE
FACETS_UNMATCHED: ${FACETS_UNMATCHED:-none}

Script: $0 $ARGS

nextflow run $ADIR/tempo/dsl2.nf -ansi-log $ANSI_LOG \
    -resume \
    -profile $TEMPO_PROFILE \
    -c $ADIR/conf/${CONFIG}.config \
    -c $ADIR/conf/${PIPELINE_CONFIG}.config \
    --reference_base=$REFERENCE_BASE \
    --targets_base=$TARGETS_BASE \
    --assayType $ASSAY_TYPE \
    --somatic \
    --workflows=$WORKFLOWS \
    --aggregate $AGGREGATE \
    --mapping $MAPPING \
    --pairing $PAIRING \
    --outDir $ODIR \
    $NF_PARAMS
END_VERSION

popd
RUN_REPORT=RUN_REPORT_$(date +%y%m%d)_.md
Rscript $ADIR/scripts/nfTraceReport.R | tee $RUN_REPORT
TRACE_EXIT=${PIPESTATUS[0]}
if [ "$TRACE_EXIT" != "0" ]; then
    echo -e "\nWARNING: nfTraceReport.R failed (exit $TRACE_EXIT); $RUN_REPORT is incomplete\n"
fi

#
# Picard QC that Tempo does not run as we want (scripts/picardqc/README.md):
# CollectHsMetrics without Tempo's 200x coverage cap, and
# CollectAlignmentSummaryMetrics. Only if nextflow succeeded. It submits
# a SLURM array writing to $ODIR/post/qc, waits for it (-w) and checks
# that every sample has both outputs. The QC report of doPost.sh needs
# them, so a failure here fails the run (exit 4, below).
#
PICARD_EXIT=0
if [ "$NF_EXIT" == "0" ]; then
    $ADIR/scripts/picardqc/doPicardQC.sh -w -p $PROJECT_ID || PICARD_EXIT=$?
    if [ "$PICARD_EXIT" != "0" ]; then
        echo -e "\nERROR: doPicardQC.sh failed (exit $PICARD_EXIT); rerun it from $OPWD with -w -p $PROJECT_ID\n"
    fi
else
    echo -e "\nnextflow exited $NF_EXIT; doPicardQC.sh not run\n"
fi

#
# Tempo can drop a pair and still finish: a task that fails on every
# attempt is ignored. Check that every pair has the output of each
# workflow (written to $ODIR/runlog/pair_check.txt); exit 3 if not, so
# SLURM reports the job as failed. Exit 4 if only Picard QC failed.
#
PAIR_CHECK=0
Rscript $ADIR/scripts/checkPairOutputs.R $PAIRING $ODIR $WORKFLOWS || PAIR_CHECK=$?
if [ "$PAIR_CHECK" != "0" ]; then
    exit $PAIR_CHECK
fi
if [ "$PICARD_EXIT" != "0" ]; then
    exit 4
fi
exit 0
