#!/bin/bash
#SBATCH -J Adagio-Pull
#SBATCH -o SLM/pullImages.%j.out
#SBATCH -c 8
#SBATCH --mem=32G
#SBATCH -t 12:00:00
#SBATCH --partition cmobic_cpu

#
# Fill the Singularity image cache with every image Tempo can use, so
# Nextflow finds them all and never pulls an image itself. A pull inside
# the Nextflow driver job runs on 4 CPUs with its temp space on /scratch
# and can exceed singularity.pullTimeout (20m) for large images.
#

usage() {
    cat <<EOF

Usage: sbatch pullImages.sh [-c CACHEDIR]
       pullImages.sh -n [-c CACHEDIR]

Pull the Singularity images that Tempo uses into the Nextflow image
cache. Images already in the cache are skipped, so it is safe to rerun.

Images are read from:
  tempo/conf/containers.config   docker images (container = "...")
  tempo/modules                  https SIF images of the nf-core modules

Files are named as Nextflow names them, e.g.
  broadinstitute/gatk:4.1.0.0 -> broadinstitute-gatk-4.1.0.0.img

Options:
  -c CACHEDIR  Image cache (default: the NXF_SINGULARITY_CACHEDIR of
               the run scripts in bin/)
               $DEFAULT_CACHEDIR
  -n           List each image and whether it is in the cache; pull
               nothing. Does not need sbatch.
  -h           This help

Temp space is /localscratch/\$USER/adagio_pull/\$SLURM_JOB_ID, never the
node's /tmp.

EOF
}

DEFAULT_CACHEDIR=/scratch/core001/bic/socci/opt/singularity/cachedir

# Vanilla sbatch runs a copy of the script from a spool folder; the
# sbatch wrapper (~/bin/sbatch) passes the real folder. See
# bin/runTempoWESCohort.sh
if [ -n "${SBATCH_SCRIPT_DIR:-}" ]; then
    SDIR="$SBATCH_SCRIPT_DIR"
else
    SDIR="$( cd "$( dirname "$0" )" && pwd )"
fi
ADIR=$(realpath "$SDIR/..")

CACHEDIR=$DEFAULT_CACHEDIR
LIST_ONLY=false

while getopts "c:nh" opt; do
    case $opt in
        c) CACHEDIR=$OPTARG ;;
        n) LIST_ONLY=true ;;
        h) usage; exit 0 ;;
        *) usage; exit 1 ;;
    esac
done

set -eu -o pipefail

die() {
    echo -e "\nERROR: $*\n" >&2
    exit 1
}

CONTAINERS_CONFIG=$ADIR/tempo/conf/containers.config
MODULES_DIR=$ADIR/tempo/modules

[ -s "$CONTAINERS_CONFIG" ] || die "not found: $CONTAINERS_CONFIG"
[ -d "$MODULES_DIR" ] || die "not found: $MODULES_DIR"

#
# One image per line, sorted and unique
#
list_images() {
    grep -ohE 'container *= *"[^"]+"' "$CONTAINERS_CONFIG" \
        | sed -E 's/.*"(.+)"/\1/'
    grep -rhoE "'https://[^']+'" "$MODULES_DIR" \
        | tr -d "'"
}

#
# Cache file name as Nextflow's SingularityCache.simpleName makes it:
# drop the scheme, replace : and / with -, add .img
#
image_file() {
    local name=${1#*://}
    name=${name//:/-}
    name=${name//\//-}
    echo "$name.img"
}

mapfile -t IMAGES < <(list_images | sort -u)
[ "${#IMAGES[@]}" -gt 0 ] || die "no images found in $CONTAINERS_CONFIG or $MODULES_DIR"

if [ "$LIST_ONLY" == "true" ]; then
    for image in "${IMAGES[@]}"; do
        file=$(image_file "$image")
        if [ -s "$CACHEDIR/$file" ]; then
            status=CACHED
        else
            status=MISSING
        fi
        printf "%s\t%s\t%s\n" "$status" "$image" "$file"
    done
    exit 0
fi

# Image builds are heavy: never on the login/interactive node
[ -n "${SLURM_JOB_ID:-}" ] || die "submit with sbatch (or use -n to list only)"

mkdir -p "$CACHEDIR"

# Node-local temp space for the image build, never the node's /tmp
JOBTMP=/localscratch/$USER/adagio_pull/$SLURM_JOB_ID
mkdir -p "$JOBTMP"
export TMPDIR="$JOBTMP"
export SINGULARITY_TMPDIR="$JOBTMP"
export APPTAINER_TMPDIR="$JOBTMP"
trap 'rm -rf "$JOBTMP"' EXIT

echo "ADIR: $ADIR"
echo "CACHEDIR: $CACHEDIR"
echo "JOBTMP: $JOBTMP"
echo "HOST: $(hostname)"
echo "JOB: $SLURM_JOB_ID"
echo "IMAGES: ${#IMAGES[@]}"
echo "START: $(date)"

N_CACHED=0
N_PULLED=0
FAILED=()

for image in "${IMAGES[@]}"; do

    file=$(image_file "$image")

    if [ -s "$CACHEDIR/$file" ]; then
        echo "[$(date +%H:%M:%S)] CACHED $image"
        N_CACHED=$((N_CACHED + 1))
        continue
    fi

    echo "[$(date +%H:%M:%S)] PULL $image -> $file"
    tmpimg=$JOBTMP/$file
    rm -f "$tmpimg"

    if [[ "$image" == https://* ]]; then
        pull_ok=true
        curl -fsSL --retry 3 -o "$tmpimg" "$image" || pull_ok=false
    else
        pull_ok=true
        singularity pull "$tmpimg" "docker://$image" || pull_ok=false
    fi

    if [ "$pull_ok" != "true" ] || [ ! -s "$tmpimg" ]; then
        echo "[$(date +%H:%M:%S)] FAILED $image"
        FAILED+=("$image")
        rm -f "$tmpimg"
        continue
    fi

    # Copy then rename, so the cache never holds a partial image
    cp "$tmpimg" "$CACHEDIR/.$file.part"
    mv "$CACHEDIR/.$file.part" "$CACHEDIR/$file"
    rm -f "$tmpimg"

    echo "[$(date +%H:%M:%S)] DONE $image"
    N_PULLED=$((N_PULLED + 1))

done

echo
echo "CACHED: $N_CACHED"
echo "PULLED: $N_PULLED"
echo "FAILED: ${#FAILED[@]}"
for image in "${FAILED[@]}"; do
    echo "  $image"
done
echo "END: $(date)"

if [ "${#FAILED[@]}" -gt 0 ]; then
    exit 1
fi
exit 0
