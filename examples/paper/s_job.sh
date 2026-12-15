#!/bin/bash
#   s_job.sh <bg|inj|sl> <detectors, e.g. H1 or H1+V1> <injection|-> <label> <ra> <dec> <gps start> <gps end> H1.gwf L1.gwf V1.gwf [free|circular [sky radius in degrees]]
# Limit of detectability in a window of seconds (s_limit.py): the detectors given, every binary of two
# neutron stars (chirp mass 0.95 to 2.05), no EM prior, no two-detector requirement, one detector
# allowed, candidates inside a gate kept. bg: 100 off-source trials; inj: the injection alone.
# Last argument circular: the inclination prior of a GRB (binary seen near its axis), free by default.
#   s_job.sh <bg|inj> <detectors> <injection|-> <label> request <request.json> H1.gwf L1.gwf V1.gwf
# With a request: its distance interval and inclination prior (circular polarisation, --distance-prior).
set -e
source /cvmfs/software.igwn.org/conda/etc/profile.d/conda.sh
conda activate igwn
export HDF5_USE_FILE_LOCKING=FALSE OMP_NUM_THREADS=1 PYTHONPATH=$PWD
export HOME=${_CONDOR_SCRATCH_DIR:-$PWD} NUMBA_CACHE_DIR=${_CONDOR_SCRATCH_DIR:-$PWD}/numba_cache
mkdir -p $NUMBA_CACHE_DIR
KIND=$1; DETS=${2//+/,}; INJ=$3; LABEL=$4
C=GWOSC-4KHZ_R1_STRAIN
SEARCH="--n-slides 0 --no-gate-veto"
if [ "$KIND" = bg ]; then EXTRA="--n-offsource 100"; else EXTRA="--n-offsource 0 --injection $INJ.json"; fi
# sl: the injection in a window given as for the hours case (s_limit.py slides): time slides, gate veto
if [ "$KIND" = sl ]; then SEARCH="--n-slides 200"; fi
if [ "$5" = request ]; then      # s_dist_jobs.sub: <request> in place of <ra> <dec> <gps start> <gps end>
    WHERE="--request $6 --polarisation circular --distance-prior"; H=$7; L=$8; V=$9
else
    WHERE="--ra $5 --dec $6 --gps-start $7 --gps-end $8 --polarisation ${12:-free}"; H=$9; L=${10}; V=${11}
    if [ -n "${13}" ] && [ "${13}" != 0 ]; then WHERE="$WHERE --sky-radius ${13}"; fi    # position known to degrees
fi
python -m raven_kn.cli targeted $WHERE --ifos $DETS \
    --statistic coherent $SEARCH --mchirp-min 0.95 --mchirp-max 2.05 \
    --coinc-threshold 0 --single-detector --workers 4 \
    --files H1=$H:H1:$C,L1=$L:L1:$C,V1=$V:V1:$C $EXTRA --label $LABEL --out .
