#!/bin/bash
#   b_job.sh <window> <tag> <gps start> <gps end> <ra> <dec>
# Runs in the job's scratch directory with raven_kn, the manifest of the window and the frames the
# chunk needs. The search of an optical transient without EM priors: coherent statistic, chirp mass
# 1.0 to 1.5, 200 time slides per sub-segment of 1024 s.
set -e
source /cvmfs/software.igwn.org/conda/etc/profile.d/conda.sh
conda activate igwn
export HDF5_USE_FILE_LOCKING=FALSE OMP_NUM_THREADS=1 PYTHONPATH=$PWD
export HOME=${_CONDOR_SCRATCH_DIR:-$PWD} NUMBA_CACHE_DIR=${_CONDOR_SCRATCH_DIR:-$PWD}/numba_cache
mkdir -p $NUMBA_CACHE_DIR
SECONDS=0
python -m raven_kn.cli targeted --ra $5 --dec $6 --gps-start $3 --gps-end $4 --manifest $1.json --frame-dir . \
    --statistic coherent --workers 4 --label $2 --out .
echo "wall time $SECONDS s"
