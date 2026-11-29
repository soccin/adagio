#!/bin/bash

SDIR="$( cd "$( dirname "$0" )" && pwd )"
RDIR=$(realpath $SDIR/..)

# All writes to the delivery area run as the service account;
# with -n they are printed instead
BOT_USER=svc_core001_bot01

# Every delivered file and folder gets this group (rsync --chown).
# rsync -a copies the source group, but the service account cannot set
# a group it is not in, such as a user's own group (the files in
# post/reports are made in a folder without setgid), so those files
# got svc_core001_bot01 as their group.
DGROUP=grp_hpc_core001

# Options of every rsync to the delivery area: the group above; every
# folder group-writable with setgid (rsync -a copies the source mode,
# and post/reports is made without them, so the group could not
# delete the files in it); and no macOS metadata files ("._<name>",
# written next to a file opened from a Mac)
RSYNC=(rsync -aP --chown=:"$DGROUP" --chmod=Dg+ws --exclude="._*")

asbot() {
    if [[ "$DRYRUN" -eq 1 ]]; then
        echo "DRYRUN: dzdo -u $BOT_USER ${*@Q}"
    else
        dzdo -u "$BOT_USER" "$@"
    fi
}

# Default delivery path from .../Users/Aa/BBB/Proj_nnnnn/...
# -> aaa/bbb/Proj_nnnnn (first two folders lowercased; project as-is)
CWD=$(pwd)
if [[ "$CWD" != *"/Users/"* ]]; then
    DPATH=""
else
    rest="${CWD#*/Users/}"
    IFS=/ read -r u1 u2 proj _ <<< "$rest"
    if [[ -n "$u1" && -n "$u2" && -n "$proj" ]]; then
        DPATH="$(printf '%s' "$u1" | tr '[:upper:]' '[:lower:]')/$(printf '%s' "$u2" | tr '[:upper:]' '[:lower:]')/$proj"
    else
        DPATH=""
    fi
fi

usage() {
    echo -e "\n   usage: deliver.sh [-n] [-r] /path/to/delivery/folder/r_00x"
    echo -e "          deliver.sh [-n] [-r] -d|--default"
    echo -e "\n   -n, --dry-run         print the delivery and database commands, do"
    echo -e "                         not run them; the email and project.yaml are"
    echo -e "                         still written here"
    echo -e "   -r, --redact-facets   do not deliver the FACETS files; the MAFs,"
    echo -e "                         sample_data.txt, MultiQC and reports keep"
    echo -e "                         their FACETS columns"
    echo -e "\n   default: ${DPATH:-"(none)"}\n"
}

ODIR=""
USE_DEFAULT=0
DRYRUN=0
REDACT_FACETS=0
while [[ $# -gt 0 ]]; do
    case "$1" in
        -d|--default)
            USE_DEFAULT=1
            shift
            ;;
        -n|--dry-run)
            DRYRUN=1
            shift
            ;;
        -r|--redact-facets)
            REDACT_FACETS=1
            shift
            ;;
        -*)
            echo "Unknown option: $1"
            usage
            exit 1
            ;;
        *)
            ODIR="$1"
            shift
            ;;
    esac
done

DROOT=/data1/core002/res/bic/results

if [[ "$USE_DEFAULT" -eq 1 && -z "$ODIR" ]]; then
    if [[ -z "$DPATH" ]]; then
        echo "Error: no default delivery path for current directory"
        usage
        exit 1
    fi
    ODIR="$DROOT/$DPATH"
fi

if [[ -z "$ODIR" ]]; then
    usage
    exit
fi

# Deliver only a project whose doPost.sh finished OK: its status file
# (post_status.txt, written by doPost.sh) says OK on the first line.
# Also with -n.
STATUS=post_status.txt
if [[ ! -e "$STATUS" ]]; then
    echo -e "\nERROR: no $STATUS in $(pwd): run bin/doPost.sh first. Nothing delivered.\n"
    exit 1
fi
read -r POST_STATE _ < "$STATUS"
if [[ "$POST_STATE" != "OK" ]]; then
    echo -e "\nERROR: doPost.sh did not finish OK ($STATUS):\n"
    sed 's/^/    /' "$STATUS"
    echo -e "\nResolve the problem and rerun bin/doPost.sh. Nothing delivered.\n"
    exit 1
fi
# The request form, which bin/readme2yaml.R reads for project.yaml (the
# permissions database): README.txt (older projects) or REQUEST.txt
# (newer), here or in the parent folder; the same list and order as
# readme2yaml.R. Checked before anything is delivered. Also with -n.
REQUEST_FORM=""
for f in README.txt REQUEST.txt ../README.txt ../REQUEST.txt; do
    if [[ -e "$f" ]]; then
        REQUEST_FORM=$f
        break
    fi
done
if [[ -z "$REQUEST_FORM" ]]; then
    echo -e "\nERROR: no README.txt or REQUEST.txt in $(pwd) or its parent: needed for project.yaml. Nothing delivered.\n"
    exit 1
fi
echo "REQUEST_FORM=$REQUEST_FORM"

if [[ $(wc -l < "$STATUS") -gt 1 ]]; then
    echo "doPost.sh finished with warnings ($STATUS):"
    tail -n +2 "$STATUS" | sed 's/^/    /'
fi

# CURRDIR: trailing /r_NNN on ARG1 as-is; else next after latest in ODIR; else r_001
CURRDIR=r_001
if [[ "$ODIR" =~ /r_[0-9]+$ ]]; then
    CURRDIR="${ODIR##*/}"
    ODIR="${ODIR%/*}"
elif [[ -d "$ODIR" ]]; then
    last=$(ls -1 "$ODIR" | grep -E '^r_[0-9]+$' | sort | tail -1)
    if [[ "$last" =~ ^r_([0-9]+)$ ]]; then
        CURRDIR=$(printf 'r_%03d' $((10#${BASH_REMATCH[1]} + 1)))
    fi
fi

echo "ODIR=$ODIR"
echo "CURRDIR=$CURRDIR"
echo "REDACT_FACETS=$REDACT_FACETS"

eval $(cat out/*/runlog/cmd.sh.log  | fgrep PROJECT_ID | sed 's/: /=/')
eval $(cat out/*/runlog/cmd.sh.log  | fgrep GTAG: | sed 's/: /=/')
eval $(cat out/*/runlog/cmd.sh.log  | fgrep ASSAY_TYPE: | sed 's/: /=/')

# Each assay has its own email template (assets/delivery_email_WES.txt,
# _WGS.txt) and output doc, so any other ASSAY_TYPE stops here, before
# anything is delivered. Also with -n.
case "$ASSAY_TYPE" in
    exome)  ASSAY_TAG=WES ;;
    genome) ASSAY_TAG=WGS ;;
    *)
        echo -e "\nERROR: ASSAY_TYPE='$ASSAY_TYPE' in out/*/runlog/cmd.sh.log; must be exome or genome. Nothing delivered.\n"
        exit 1
        ;;
esac
EMAIL_TEMPLATE=$RDIR/assets/delivery_email_${ASSAY_TAG}.txt
echo "ASSAY_TYPE=$ASSAY_TYPE ($ASSAY_TAG)"

# The email points to the output doc in post/docs (bin/doPost.sh copies
# it there); a post folder made before that has none
OUTPUT_DOC=post/docs/output_${ASSAY_TAG}.pdf
if [[ ! -e "$OUTPUT_DOC" || ! -e "${OUTPUT_DOC%.pdf}.html" ]]; then
    echo -e "\nERROR: no $OUTPUT_DOC or .html: rerun bin/doPost.sh. Nothing delivered.\n"
    exit 1
fi

# -r: skip the FACETS files: the per-pair facets/ folders, Tempo's
# cohort cna_* files (SomaticAggregateFacets), post/plots/facets and
# the *_facets_v5 and *_facetsQCRpt_v1 reports. Files that only carry
# FACETS columns (MAFs, sample_data.txt, MultiQC, SNV and All reports)
# are still delivered.
FACETS_EXCLUDES=()
if [[ "$REDACT_FACETS" -eq 1 ]]; then
    FACETS_EXCLUDES=(--exclude="*facets*" --exclude="cna_*")
fi

asbot mkdir -p "$ODIR/$CURRDIR/tempo"

# The full exome QC PDF is an internal R&D report, never delivered.
# scripts/qcWESReportV1.R writes it to out/<ID>/post/qc; the post copy
# excludes it too in case an older run left one there
INTERNAL_EXCLUDES=(--exclude="*_qcWESRpt_v1_full.pdf")

asbot "${RSYNC[@]}" --exclude="*.ba[mi]" --exclude="*.snp_pileup.gz" --exclude="*germline*" "${INTERNAL_EXCLUDES[@]}" "${FACETS_EXCLUDES[@]}" out/ "$ODIR/$CURRDIR/tempo"
asbot "${RSYNC[@]}" "${INTERNAL_EXCLUDES[@]}" "${FACETS_EXCLUDES[@]}" post "$ODIR/$CURRDIR"

# Bare project number for the email: the template adds "Proj_" itself
PROJNO=${PROJECT_ID#Proj_}

# Doc link points at the release tag the run was built from
if [[ "$GTAG" =~ ^(.+)-[0-9]+-g[0-9a-f]+(-UNCOMMITED)?$ ]]; then
    VERSION="${BASH_REMATCH[1]}"
else
    VERSION="UNKNOWN"
    echo "WARNING: cannot get version from GTAG=$GTAG; fix doc link in email"
fi

# The SMap alignment output (WGS), when the reads were aligned here.
# No alignment files: BAMs and SMap's (Sarek's) CRAMs
MAPPING=0
if [ -e "Map/sbam" ]; then
  asbot mkdir -p "$ODIR/$CURRDIR/mapping"
  asbot "${RSYNC[@]}" --exclude="*.ba[mi]" --exclude="*.cram" --exclude="*.crai" Map/sbam/ "$ODIR/$CURRDIR/mapping"
  MAPPING=1
fi

if [ -e "Map/out/metrics" ]; then
  asbot mkdir -p "$ODIR/$CURRDIR/mapping"
  asbot "${RSYNC[@]}" Map/out/metrics "$ODIR/$CURRDIR/mapping"
  MAPPING=1
fi

# Tagged email lines, so the email lists only what was delivered. The
# tag is removed from the lines that are kept. Both templates:
# {FACETS} lines are dropped with -r. WGS template: the {MAPPING} line
# is kept only when the mapping folder was delivered
if [[ "$REDACT_FACETS" -eq 1 ]]; then
    FACETS_SED='/^{FACETS}/d'
else
    FACETS_SED='s/^{FACETS}//'
fi
if [[ "$MAPPING" -eq 1 ]]; then
    MAPPING_SED='s/^{MAPPING}//'
else
    MAPPING_SED='/^{MAPPING}/d'
fi

# WES template: the {QCWES_SUMMARY} and {QCWES_SAMPLES} lines (exome QC
# report, scripts/qcWESReportV1.R) are kept only when that file was
# made: a project with no QC background has neither, one with two
# sequencer technologies has only the samples PDF. The QC reports are
# in post/qc
QCWES_PREFIX=post/qc/Proj_${PROJNO}_qcWESRpt_v1
if [[ -e "${QCWES_PREFIX}_summary.pdf" ]]; then
    QCWES_SUMMARY_SED='s/^{QCWES_SUMMARY}//'
else
    QCWES_SUMMARY_SED='/^{QCWES_SUMMARY}/d'
fi
if [[ -e "${QCWES_PREFIX}_samples.pdf" ]]; then
    QCWES_SAMPLES_SED='s/^{QCWES_SAMPLES}//'
else
    QCWES_SAMPLES_SED='/^{QCWES_SAMPLES}/d'
fi

# WES template: the {QCHEAD} line (the QC list header) and the blank
# line after it are dropped when no QC line is left: no exome QC report
# and, with -r, no FACETS QC report. cat -s then squeezes the blank
# lines left around the empty list
QCHEAD_SED='s/^{QCHEAD}//'
if [[ "$ASSAY_TAG" == "WES" && ! -e "${QCWES_PREFIX}_summary.pdf" && ! -e "${QCWES_PREFIX}_samples.pdf" && "$REDACT_FACETS" -eq 1 ]]; then
    QCHEAD_SED='/^{QCHEAD}/{N;d}'
fi

EMAIL=deliveryEmail_${PROJNO}_${CURRDIR}_$(date +%y%m%d).txt

echo
echo "========================================================================="
echo
sed -e "$FACETS_SED" \
  -e "$MAPPING_SED" \
  -e "$QCWES_SUMMARY_SED" \
  -e "$QCWES_SAMPLES_SED" \
  -e "$QCHEAD_SED" \
  -e "s/{PROJNO}/$PROJNO/g" \
  -e "s/{RUNDIR}/$CURRDIR/g" \
  -e "s/{VERSION}/$VERSION/g" \
  "$EMAIL_TEMPLATE" \
  | cat -s \
  | tee "$EMAIL"
echo "========================================================================="
echo
echo "Email: $EMAIL"
if [[ "$ASSAY_TAG" == "WES" && ! -e "${QCWES_PREFIX}_summary.pdf" && ! -e "${QCWES_PREFIX}_samples.pdf" ]]; then
    echo "WARNING: no exome QC report (no QC background), so the email lists none"
fi
if grep -q '{[A-Z_]*}' "$EMAIL"; then
    echo "WARNING: tags left in $EMAIL; fix them before sending:"
    grep -n '{[A-Z_]*}' "$EMAIL" | sed 's/^/    /'
fi
echo

BIC_DELIVERY=$HOME/Code/BIC/Delivery/Version2j
if ! Rscript $SDIR/readme2yaml.R adagio $CURRDIR; then
    echo -e "\nERROR: readme2yaml.R failed, so no project.yaml: the permissions database was not updated."
    if [[ "$DRYRUN" -eq 1 ]]; then
        echo -e "DRY RUN: nothing was delivered. Fix the problem and rerun deliver.sh."
    fi
    echo -e "Without -n the files are already in $ODIR/$CURRDIR; fix the problem, then rerun from this folder:"
    echo -e "    Rscript $SDIR/readme2yaml.R adagio $CURRDIR"
    echo -e "    python3.8 $BIC_DELIVERY/authorization_db/init_impact_project_permissions.py -p project.yaml\n"
    exit 1
fi

PERMS=$BIC_DELIVERY/authorization_db/init_impact_project_permissions.py
if [[ "$DRYRUN" -eq 1 ]]; then
    echo "DRYRUN: module load python/3.8.0 py-python-ldap/3.4.2"
    echo "DRYRUN: python3.8 $PERMS -p project.yaml"
    echo
    echo "DRY RUN: would deliver to $ODIR/$CURRDIR; nothing was written there or to the database"
    echo
else
    module purge
    module load python/3.8.0
    PYTHON38=$(which python3.8)
    module load py-python-ldap/3.4.2
    $PYTHON38 "$PERMS" -p project.yaml
fi
