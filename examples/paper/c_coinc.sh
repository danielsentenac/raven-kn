#!/bin/bash
# Block C on CIT (local universe: the maps are fetched from Zenodo; one core, about 2 h per scenario).
#   condor_submit paper/c_coinc.sub          from ~/raven_kn_paper
set -e
source /cvmfs/software.igwn.org/conda/etc/profile.d/conda.sh
conda activate igwn
cd ~/raven_kn_paper
export PYTHONPATH=$PWD OMP_NUM_THREADS=1
SIMS="injections/runs_inj injections/runs_inj_rubin injections/runs_inj_mixed"
python paper/c_coinc.py windows --out runs_coinc --sims $SIMS
for S in "$@"; do
    python paper/c_coinc.py fetch  --scenario $S --data observing_scenarios
    nice python paper/c_coinc.py pairs  --scenario $S --data observing_scenarios --out runs_coinc
    python paper/c_coinc.py report --scenario $S --out runs_coinc
done
