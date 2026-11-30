#!/bin/bash
# Block D on CIT (local universe: it needs the network). Run directory: ~/raven_kn_paper
#   condor_submit paper/d_gate.sub        resumable: submit again after an interruption
set -e
source /cvmfs/software.igwn.org/conda/etc/profile.d/conda.sh
conda activate igwn
cd ~/raven_kn_paper
export PYTHONPATH=$PWD OMP_NUM_THREADS=1
[ -s runs_gate/objects.json ] || python paper/d_gate.py list --out runs_gate
python paper/d_gate.py run --out runs_gate
python paper/d_gate.py sims --out runs_gate --runs injections/runs_inj injections/runs_inj_rubin injections/runs_inj_mixed
python paper/d_gate.py report --out runs_gate
