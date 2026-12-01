#!/bin/bash
#   a_job.sh <site> <bg|inj> <free|circular|distance> <bin> <injection|->  H1.gwf L1.gwf V1.gwf [coinc]
# Runs in the job's scratch directory with raven_kn, the request of the bin, the injection file
# (inj) and the three frames of the site. bg: 100 off-source trials, no injection;
# inj: the injection alone, no off-source trial (compared with the background by a_inject.py collect).
set -e
source /cvmfs/software.igwn.org/conda/etc/profile.d/conda.sh
conda activate igwn
export HDF5_USE_FILE_LOCKING=FALSE OMP_NUM_THREADS=4 PYTHONPATH=$PWD
export HOME=${_CONDOR_SCRATCH_DIR:-$PWD} NUMBA_CACHE_DIR=${_CONDOR_SCRATCH_DIR:-$PWD}/numba_cache
mkdir -p $NUMBA_CACHE_DIR
SITE=$1; KIND=$2; CFG=$3; BIN=$4; INJ=$5
FILES="H1=$6:H1:GWOSC-4KHZ_R1_STRAIN,L1=$7:L1:GWOSC-4KHZ_R1_STRAIN,V1=$8:V1:GWOSC-4KHZ_R1_STRAIN"
case $CFG in
    free)     OPT="--polarisation free" ;;
    circular) OPT="--polarisation circular" ;;
    distance) OPT="--polarisation circular --distance-prior" ;;
esac
if [ "$KIND" = bg ]; then
    EXTRA="--n-offsource 100 --label bg_${CFG}_b${BIN}"
else
    EXTRA="--n-offsource 0 --injection $INJ.json --label inj_${INJ}_${CFG}"
fi
# a ninth argument sets the two-detector requirement (--coinc-threshold; 0: off) and is added to the label
if [ -n "$9" ]; then
    OPT="$OPT --coinc-threshold $9"; EXTRA="${EXTRA}_coinc$9"
fi
# the chirp-mass range is also given here: a version of the command line before 2026-11-30 ignored
# that of the request and searched 1.0-1.5
python -m raven_kn.cli targeted --request req_b$BIN.json --statistic coherent --n-slides 0 \
    --mchirp-min 1.205 --mchirp-max 1.235 \
    --files $FILES $OPT $EXTRA --out .
