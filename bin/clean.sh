#!/bin/bash
#
# Remove pipeline outputs and Nextflow state from the current project folder.
# Run from the project directory (where out/ lives). post_status.txt goes
# too, so deliver.sh refuses until doPost.sh has run on the new outputs.
#

rm -vrf out* work/ .nextflow.log* trace* report.html timeline.html \
    fileTracking.tsv bamMapping.tsv post_status.txt
