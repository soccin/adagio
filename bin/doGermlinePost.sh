#!/bin/bash

echo -e "\nERROR: doGermlinePost.sh needs to be fixed before it is used; see the comment at the top of $0\n"
exit 1

#
# TO FIX: bring this in line with doPost.sh and the somatic delivery
#   - Docs: it copies the somatic output doc (output_WES/WGS.html) to
#     germline/pipeline_info/output.html. It needs a germline output
#     doc, copied to germline/docs like doPost.sh does for post/docs.
#   - Checks: no set -e, no status file, no ASSAY_TYPE check; a failed
#     step (e.g. the cp of *pdf when there is none) is not caught.
#     Follow doPost.sh (post_status.txt, run_step, stop on an unknown
#     assay) so bin/deliverGermline.sh can refuse a failed run.
#

#
#  Version 2
#

SDIR=$(dirname "$(readlink -f "$0")")
RDIR=$(realpath $SDIR/..)

mkdir -p germline/pipeline_info

cp out/*/pipeline_info/*html germline/pipeline_info
cp out/*/pipeline_info/*txt germline/pipeline_info
cp out/*/pipeline_info/*pdf germline/pipeline_info

Rscript $SDIR/../scripts/reportGerm01.R

ASSAY=$(cat out/*/runlog/cmd.sh.log | fgrep ASSAY_TYPE | awk '{print $2}')
if [ "$ASSAY" == "genome" ]; then
  Rscript $SDIR/../scripts/reportGermSV01.R
fi

CMD_LOG=germline/pipeline_info/version.txt

GTAG=$(git --git-dir=$RDIR/.git --work-tree=$RDIR describe --long --tags --dirty="-UNCOMMITED" --always)
GURL=$(git --git-dir=$RDIR/.git --work-tree=$RDIR config --get remote.origin.url)

cp out/*/runlog/cmd.sh.log germline/pipeline_info

# The output doc of the assay (docs/MAKE_DOCS.sh), as output.html
case "$ASSAY" in
  exome)  cp $RDIR/docs/output_WES.html germline/pipeline_info/output.html ;;
  genome) cp $RDIR/docs/output_WGS.html germline/pipeline_info/output.html ;;
  *)      echo "WARNING: ASSAY_TYPE '$ASSAY': no output doc copied to germline/pipeline_info" ;;
esac

cat <<-END_VERSION > $CMD_LOG
DATE: $(date)
SDIR: $RDIR
GURL: $GURL
GTAG: $GTAG
END_VERSION
