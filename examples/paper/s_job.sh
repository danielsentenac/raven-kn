#!/bin/bash
#   s_job.sh <bg|inj> <detectors, e.g. H1 or H1+V1> <injection|-> <label> <ra> <dec> <gps start> <gps end> H1.gwf L1.gwf V1.gwf [free|circular]
# Limit of detectability in a window of seconds (s_limit.py): the detectors given, every binary of two
# neutron stars (chirp mass 0.95 to 2.05), no EM prior, no two-detector requirement, one detector
# allowed, candidates inside a gate kept. bg: 100 off-source trials; inj: the injection alone.
# Last argument circular: the inclination prior of a GRB (binary seen near its axis), free by default.
set -e
source /cvmfs/software.igwn.org/conda/etc/profile.d/conda.sh
conda activate igwn
export HDF5_USE_FILE_LOCKING=FALSE OMP_NUM_THREADS=1 PYTHONPATH=$PWD
export HOME=${_CONDOR_SCRATCH_DIR:-$PWD} NUMBA_CACHE_DIR=${_CONDOR_SCRATCH_DIR:-$PWD}/numba_cache
mkdir -p $NUMBA_CACHE_DIR
KIND=$1; DETS=${2//+/,}; INJ=$3; LABEL=$4
C=GWOSC-4KHZ_R1_STRAIN
if [ "$KIND" = bg ]; then EXTRA="--n-offsource 100"; else EXTRA="--n-offsource 0 --injection $INJ.json"; fi
python -m raven_kn.cli targeted --ra $5 --dec $6 --gps-start $7 --gps-end $8 --ifos $DETS \
    --statistic coherent --polarisation ${12:-free} --n-slides 0 --mchirp-min 0.95 --mchirp-max 2.05 \
    --coinc-threshold 0 --single-detector --no-gate-veto --workers 4 \
    --files H1=$9:H1:$C,L1=${10}:L1:$C,V1=${11}:V1:$C $EXTRA --label $LABEL --out .
