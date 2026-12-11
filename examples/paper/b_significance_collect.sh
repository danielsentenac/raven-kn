#!/bin/bash
# Lightweight collector on CIT: wait for the four validation jobs, then audit.
# Called by b_significance_collect.sub with the run directory and pilot cluster.
set -euo pipefail
cd "${1:?run directory required}"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1
condor_wait -wait 21600 logs/significance_g_jobs.log "${2:?pilot cluster required}"
/cvmfs/software.igwn.org/conda/envs/igwn/bin/python \
    runs_significance_20261204/code/examples/paper/b_significance.py \
    --b runs_b_c0 --g runs_g_c0 --reruns runs_significance_20261204/g \
    --out runs_significance_20261204/audit_after_pilot --expect-reruns 4
