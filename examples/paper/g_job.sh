#!/bin/bash
#   g_job.sh <window> <tag> <gps start> <gps end> <ra> <dec> [coinc]
# Runs in the job's scratch directory with raven_kn, the manifest of the window, the injection <tag>.json
# and the frames of the sub-segment: the search of block B on that sub-segment alone, the signal added.
# coinc: as in b_job.sh (--coinc-threshold; default 4, 0: no two-detector requirement).
set -e
source /cvmfs/software.igwn.org/conda/etc/profile.d/conda.sh
conda activate igwn
export HDF5_USE_FILE_LOCKING=FALSE OMP_NUM_THREADS=1 PYTHONPATH=$PWD
export HOME=${_CONDOR_SCRATCH_DIR:-$PWD} NUMBA_CACHE_DIR=${_CONDOR_SCRATCH_DIR:-$PWD}/numba_cache
mkdir -p $NUMBA_CACHE_DIR
SECONDS=0
python -m raven_kn.cli targeted --ra $5 --dec $6 --gps-start $3 --gps-end $4 --manifest $1.json --frame-dir . \
    --statistic coherent --workers 4 --coinc-threshold ${7:-4} --injection $2.json --label $2 --out .
echo "wall time $SECONDS s"
