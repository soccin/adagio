#!/bin/bash

#
# Build the output doc of each assay: its own part (output_WES.md or
# output_WGS.md), then the part every project shares (output.md), as
# output_<ASSAY>.pdf and output_<ASSAY>.html. Rerun after editing any of
# the three .md files and commit the results. bin/doPost.sh copies the
# HTML to post/pipeline_info/output.html; the PDF is attached to the
# delivery email (bin/deliver.sh prints which one).
#

cd "$(dirname "$0")" || exit 1

for ASSAY in WES WGS; do

    case $ASSAY in
        WES) LABEL="Exome" ;;
        WGS) LABEL="Whole-Genome" ;;
    esac

    pandoc output_$ASSAY.md output.md -o output_$ASSAY.pdf --pdf-engine=xelatex -V sansfont="DejaVu Sans" -V monofont="DejaVu Sans Mono" -V geometry:margin=.75in -V fontsize=12pt -V header-includes="\\usepackage{fancyhdr} \\pagestyle{fancy} \\fancyhead[L]{$LABEL Variant Output} \\fancyhead[R]{\\today}" --number-sections --highlight-style=kate

    pandoc output_$ASSAY.md output.md -o output_$ASSAY.html --standalone --css=https://sindresorhus.com/github-markdown-css/github-markdown.css --metadata title="$LABEL Variant Output"

done
