#!/bin/bash
#   abis_check.sh <tag> H1.gwf L1.gwf V1.gwf      (in the scratch directory: raven_kn, abis_check.py, <tag>/, the frames)
set -e
source /cvmfs/software.igwn.org/conda/etc/profile.d/conda.sh
conda activate igwn
export HDF5_USE_FILE_LOCKING=FALSE OMP_NUM_THREADS=1 PYTHONPATH=$PWD
export HOME=${_CONDOR_SCRATCH_DIR:-$PWD} NUMBA_CACHE_DIR=${_CONDOR_SCRATCH_DIR:-$PWD}/numba_cache
mkdir -p $NUMBA_CACHE_DIR
hostname; grep -m1 "model name" /proc/cpuinfo
python abis_check.py $1 . $2 $3 $4
