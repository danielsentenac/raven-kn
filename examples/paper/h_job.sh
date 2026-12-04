#!/bin/bash
#   h_job.sh <label> <detectors, e.g. H1,V1>
# GW170817 in the GRB window of the request (6 s), searched with the detectors given and no requirement of
# two detectors above threshold: with Virgo (SNR 3) as the second one, in effect one LIGO detector alone.
set -e
source /cvmfs/software.igwn.org/conda/etc/profile.d/conda.sh
conda activate igwn
export HDF5_USE_FILE_LOCKING=FALSE OMP_NUM_THREADS=1 PYTHONPATH=$PWD
export HOME=${_CONDOR_SCRATCH_DIR:-$PWD} NUMBA_CACHE_DIR=${_CONDOR_SCRATCH_DIR:-$PWD}/numba_cache
mkdir -p $NUMBA_CACHE_DIR
G=GWOSC_4KHZ_R1-1187006835-4096.gwf
python -m raven_kn.cli targeted --request SSS17a_targeted_search_request.json --statistic coherent \
    --mchirp-min 1.19 --mchirp-max 1.205 --ifos $2 --coinc-threshold 0 --polarisation free \
    --files H1=H-H1_$G:H1:GWOSC-4KHZ_R1_STRAIN,L1=L-L1_$G:L1:GWOSC-4KHZ_R1_STRAIN,V1=V-V1_$G:V1:GWOSC-4KHZ_R1_STRAIN \
    --n-slides 0 --n-offsource 100 --workers 4 --label $1 --out .
