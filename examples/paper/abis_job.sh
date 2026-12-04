#!/bin/bash
#   abis_job.sh <tag> <gw|em|em_samples> H1.gwf L1.gwf V1.gwf [mc=<half-width of the chirp-mass prior>] [like=<likelihood>]
# Runs in the job's scratch directory with raven_kn, req.json, inj.json, cand.json (the circular search
# of block A), samples/ and the three frames of the site. Parameter estimation of the candidate, the
# injection added to the data; em_samples reads the request of samples/, next to the samples.
set -e
source /cvmfs/software.igwn.org/conda/etc/profile.d/conda.sh
conda activate igwn
export HDF5_USE_FILE_LOCKING=FALSE OMP_NUM_THREADS=1 PYTHONPATH=$PWD
export HOME=${_CONDOR_SCRATCH_DIR:-$PWD} NUMBA_CACHE_DIR=${_CONDOR_SCRATCH_DIR:-$PWD}/numba_cache
mkdir -p $NUMBA_CACHE_DIR
TAG=$1; MODE=$2
FILES="H1=$3:H1:GWOSC-4KHZ_R1_STRAIN,L1=$4:L1:GWOSC-4KHZ_R1_STRAIN,V1=$5:V1:GWOSC-4KHZ_R1_STRAIN"
R=req.json; LABEL=$TAG; PE=$MODE
if [ "$MODE" = em_samples ]; then R=samples/req.json; LABEL=${TAG}_samples; PE=em; fi
# options after the frames, each added to the label: mc=0.003 narrows the chirp-mass prior
# (--pe-mchirp-frac; a bare number means the same), like=multiband takes another likelihood (--pe-likelihood)
OPT=""
for A in "${@:6}"; do
    case $A in
        like=*) OPT="$OPT --pe-likelihood ${A#like=}"; LABEL=${LABEL}_${A#like=} ;;
        *)      OPT="$OPT --pe-mchirp-frac ${A#mc=}"; LABEL=${LABEL}_mc${A#mc=} ;;
    esac
done
python -m raven_kn.cli targeted --request $R --statistic coherent --files $FILES --injection inj.json \
    --pe $PE --pe-result cand.json --pe-npool 8 $OPT --label $LABEL --out .
