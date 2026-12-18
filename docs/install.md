# Installation

## Nextflow

Nextflow is pinned to 25.10.4. The IRIS retry logic uses
`task.previousTrace.realtime`, so do not move past 25.x without testing it.
From the adagio folder:

```
bash 00.SETUP.sh
```

or by hand:

```
cd adagio/bin
export NXF_VER=25.10.4
curl -s https://get.nextflow.io | bash
```

## Tempo

Currently using a fork of [Tempo](http://github.com/mskcc/tempo), branch
`devs`. You can find that here:

```
git clone https://github.com/soccin/tempo
```

But if you cloned with `--recurse-submodules` then you do not need to clone it separately.

## Singularity images

`scripts/pullImages.sh` pulls every image Tempo can use into the image
cache of the run scripts (`NXF_SINGULARITY_CACHEDIR`), so Nextflow does
not pull an image inside the driver job, where a large image can take
longer than `singularity.pullTimeout`. From the adagio folder:

```
scripts/pullImages.sh -n        # list each image as CACHED or MISSING
sbatch scripts/pullImages.sh    # pull the missing ones
```

As with the run scripts, `sbatch` must be the `~/bin/sbatch` wrapper, or
plain `sbatch --export=ALL,SBATCH_SCRIPT_DIR=<adagio>/scripts`, so the
job finds the Tempo folder. Images already in the cache are skipped, so
it can be rerun at any time, for example after the Tempo submodule
changes. `-c DIR` uses another cache folder.
