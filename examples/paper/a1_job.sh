#!/bin/bash
#   a1_job.sh <site> <bg|inj> <free|distance> <bin> <injection|-> <detector> <frame of that detector>
# Block A with one detector alone (--single-detector), as when a GRB or a neutrino gives a window of
# seconds and one detector is observing. The candidates inside a gate are kept (--no-gate-veto): in a
# window of seconds a glitch gated on the merger must not hide it. With one detector the polarisation
# changes nothing (free and circular are the same statistic), so two configurations: no prior, and the
# distance and inclination prior. bg: 100 off-source trials with that detector alone; inj: the injection.
set -e
source /cvmfs/software.igwn.org/conda/etc/profile.d/conda.sh
conda activate igwn
export HDF5_USE_FILE_LOCKING=FALSE OMP_NUM_THREADS=4 PYTHONPATH=$PWD
export HOME=${_CONDOR_SCRATCH_DIR:-$PWD} NUMBA_CACHE_DIR=${_CONDOR_SCRATCH_DIR:-$PWD}/numba_cache
mkdir -p $NUMBA_CACHE_DIR
SITE=$1; KIND=$2; CFG=$3; BIN=$4; INJ=$5; DET=$6
case $CFG in
    free)     OPT="--polarisation free" ;;
    distance) OPT="--polarisation circular --distance-prior" ;;
esac
if [ "$KIND" = bg ]; then
    EXTRA="--n-offsource 100 --label bg_${CFG}_b${BIN}_${DET}"
else
    EXTRA="--n-offsource 0 --injection $INJ.json --label inj_${INJ}_${CFG}_${DET}"
fi
python -m raven_kn.cli targeted --request req_b$BIN.json --statistic coherent --n-slides 0 \
    --mchirp-min 1.205 --mchirp-max 1.235 --ifos $DET --single-detector --no-gate-veto \
    --files $DET=$7:$DET:GWOSC-4KHZ_R1_STRAIN $OPT $EXTRA --out .
