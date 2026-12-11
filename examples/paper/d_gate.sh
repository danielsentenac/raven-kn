#!/bin/bash
# Block D on CIT (local universe: it needs the network). Run directory: ~/raven_kn_paper
#   condor_submit paper/d_gate.sub        resumable: submit again after an interruption
# D_CODE: the script (default paper/d_gate.py); D_OUT: the output directory (default runs_gate);
# D_HOSTS: the directory of an earlier run, for the hosts it found (default none);
# D_STAGES: what to run (default "archive tns sn_candidate unknown"); D_WORKERS: objects at a time (4).
# The archive of Fink's kilonova candidates and the simulated kilonovae, then three control samples through
# the same test: supernovae classified in TNS, Fink's supernova candidates, alerts without a class. In the
# controls the host is looked up only where the evolution is fast or the score passes (--lazy-host): a lookup
# takes from seconds to minutes, and the other objects cannot pass.
set -e
source /cvmfs/software.igwn.org/conda/etc/profile.d/conda.sh
conda activate igwn
cd ~/raven_kn_paper
export PYTHONPATH=$PWD OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
D=${D_CODE:-paper/d_gate.py}; O=${D_OUT:-runs_gate}; W=${D_WORKERS:-4}

for stage in ${D_STAGES:-archive tns sn_candidate unknown}; do case $stage in
archive)
    [ -s $O/objects.json ] || python $D list --out $O
    python $D run --out $O --workers $W ${D_HOSTS:+--hosts-from $D_HOSTS}
    python $D sims --out $O --runs injections/runs_inj injections/runs_inj_rubin injections/runs_inj_mixed
    python $D report --out $O ;;
tns)        # objects first seen in the year of their classification, 150 per type at most, 2022 to today
    C=$O/control_tns
    [ -s $C/objects.json ] || python $D list --out $C --first-year 2022 --new-only --max-per-class 150 --classes \
        "(TNS) SN Ia" "(TNS) SN Ia-91bg-like" "(TNS) SN Iax[02cx-like]" "(TNS) SN II" "(TNS) SN IIP" "(TNS) SN IIn" \
        "(TNS) SN IIb" "(TNS) SN Ib" "(TNS) SN Ib-Ca-rich" "(TNS) SN Ibn" "(TNS) SN Ic" "(TNS) SN Ic-BL" "(TNS) SN Icn"
    python $D run --out $C --workers $W --lazy-host
    python $D report --out $C --no-rate --title "Kilonova test on supernovae classified in TNS (control of block D)" ;;
sn_candidate)   # every new object of one month
    C=$O/control_sn_candidate
    [ -s $C/objects.json ] || python $D list --out $C --new-only --classes "SN candidate" \
        --start 2025-03-01 --stop 2025-03-31
    python $D run --out $C --workers $W --lazy-host
    python $D report --out $C --days 31 --title "Kilonova test on Fink's supernova candidates of March 2025 (control of block D)" ;;
unknown)        # the new objects among the last 20000 alerts without a class before 2025-03-12
    C=$O/control_unknown
    [ -s $C/objects.json ] || python $D list --out $C --new-only --classes "Unknown" \
        --start 2025-03-10 --stop 2025-03-11
    python $D run --out $C --workers $W --lazy-host
    python $D report --out $C --days 0.1 --title "Kilonova test on alerts without a class (control of block D)" ;;
esac; done
