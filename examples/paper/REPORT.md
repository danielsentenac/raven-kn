# Runs for a publication: state on 2026-12-01

Blocks A, C and D of the plan (`TODO.md`, "Runs for a publication") have run on CIT. Nothing is in the
HTCondor queue any more: 821 jobs ended with return value 0, none failed, none was held. The reports as
written by the scripts are in `results/`. Blocks A bis, F and B are not started.

## To check first

**Block A, distance column.** The number of injections found with the circular polarisation and the
distance prior is the same as with the circular polarisation alone in every SNR bin (113 of 200 in
total), although the background of the distance runs is much lower (loudest off-source trial: median
5.33 against 6.24). Either the distance prior brings nothing with this definition of "found", or `collect`
in `a_inject.py` compares the distance runs with the wrong background or the wrong statistic. Not looked
at yet; the table of block A should not be used before this is understood. Where to look:
`~/raven_kn_paper/runs_a/results.json` on CIT (one record per injection and mode) and the `collect`
function.

## Block A: weak signals and the EM priors

20 sites in GWOSC O2 data (three detectors, away from events), 12 injections per site: 10 inside the
priors (viewing angle below 30 degrees, distance in one of 5 bins) and 2 controls at 60 to 90 degrees.
Each is searched with the polarisation free, circular, and circular with the distance prior. Found: the
loudest candidate is within 0.1 s of the merger and above every off-source trial of its site (100
trials). 240 injections with results, none missing.

Inside the priors:

| Optimal network SNR | free | circular | circular + distance |
|---|---|---|---|
| 0 to 6 | 8/59 | 12/59 | 12/59 |
| 6 to 7 | 12/29 | 13/29 | 13/29 |
| 7 to 8 | 19/35 | 20/35 | 20/35 |
| 8 to 9 | 21/25 | 21/25 | 21/25 |
| 9 to 10 | 26/30 | 26/30 | 26/30 |
| 10 to 12 | 21/22 | 21/22 | 21/22 |
| all | 107/200 | 113/200 | 113/200 |

Controls outside the inclination prior: 37 of 40 found with the polarisation free, 37 of 40 circular
(SNR 8 and above).

- The inclination prior recovers 6 more injections of 200, nearly all below SNR 7. The gain is small.
- The circular search does not lose the edge-on controls, at least above SNR 8.
- Loudest off-source trial: free, median 6.62 (6.20 to 7.84); circular, 6.24 (5.53 to 7.48); distance,
  5.33 (2.05 to 6.95).

## Block C: simulated coincidences

BNS sky maps of the LVK observing scenarios (Zenodo 10.5281/zenodo.18709319) paired with the 172
kilonova windows of the injection study: true pairs (the kilonova placed at the position of the BNS,
distance within 25 %) and chance pairs (unrelated event and transient). GW FAR set to one per month for
every event; rate of optical candidates 1.14e-05 Hz.

| | O4-HLV | O5a-HLV |
|---|---|---|
| True pairs | 643 | 873 |
| Chance pairs | 4405 | 5650 |
| True, joint FAR (time x sky x distance) below 1/month | 0.879 | 0.867 |
| True, below 1/year | 0.451 | 0.597 |
| True, below 1/10 years | 0.168 | 0.300 |
| Chance, below 1/month | 0.014 | 0.008 |
| Chance, below 1/year | 0.001 | 0.001 |
| Calibration ratio at 1/month, time x sky | 0.16 | 0.11 |
| Calibration ratio at 1/month, time x sky x distance | 0.04 | 0.02 |

- Time alone separates nothing (median window 83 h): under 1 % of the true pairs are below 1/month.
  The sky overlap does the work (0.876 of the true pairs below 1/month in O4 with time x sky).
- The distance term rejects chance pairs (0.052 to 0.014 below 1/month in O4) but gains no true pair,
  and loses some at 1/year (0.488 to 0.451 in O4, 0.677 to 0.597 in O5a).
- The joint FAR is conservative: chance coincidences below a value happen 6 to 50 times less often
  than the FAR says (ratio 1 would be calibrated). Safe, but the significance is understated; to
  understand before a paper (normalisation of the overlap integrals is the first suspect, not checked).

## Block D: kilonova test on the Fink ZTF archive

876 objects classified "Kilonova candidate" by Fink, 2020 to 2026; 852 read, 24 not read (cause not
looked at). The test is replayed at each alert epoch.

- 133 pass: 129 by the classifier score, 4 by the light curve.
- 21 pass and lie within 500 Mpc: 3.0 per year. 17 are not classified in TNS, 4 are supernovae.
- Age at the pass: median 0.07 d from the first detection (at the first alert).
- A host redshift was found for 224 objects only, which limits the "within reach" count.
- Simulated kilonovae through the same test, light curve only: 64 of 86 pass (ZTF 23/29, mixed 24/30,
  Rubin 17/27); median age at the pass 1.0, 1.3 and 3.0 d.

Since nearly every pass comes from Fink's own score on an object Fink already called a kilonova
candidate, this measures the rate of the stream more than the selectivity of the light-curve test.

## Where things are

On CIT (`ssh cit`, HTCondor, `conda activate igwn`), in `~/raven_kn_paper`:

| Path | Content |
|---|---|
| `raven_kn/` | copy of the package from **before** commit `2b04535` (chirp-mass default); `a_job.sh` gives the range itself. Update with `rsync -a --exclude __pycache__ raven_kn cit:raven_kn_paper/` before new runs |
| `paper/` | copy of `examples/paper/` |
| `runs_a/` (6.9 GB) | `frames/`, `plan.json`, one directory per site (`s00`...), `results.json`, `report.md` |
| `runs_coinc/` | `windows.json`, `<scenario>/pairs.jsonl`, `<scenario>/report.md` |
| `runs_gate/` | `objects/` (876 files), `objects.json`, `passers.json`, `sims.json`, `report.md` |
| `observing_scenarios/runs.zip` | the whole Zenodo archive, 25 GB |
| `injections/` | the kilonova injection study (windows of block C, simulated light curves of block D) |
| `logs/` | HTCondor logs |

To redo a report without rerunning: `python paper/a_inject.py collect --out runs_a`,
`python paper/c_coinc.py report ...`, `python paper/d_gate.py report ...` (see the `.sh` of each block).

Service on olserver134: listener, Fink ZTF, serve and launcher run the code of `2b04535`.

## Next

1. Understand the identical circular and distance columns of block A (above).
2. Block C: why the joint FAR is 6 to 50 times too conservative.
3. Block D: the 24 objects not read; a version of the test without Fink's score.
4. Blocks not started: A bis (parameter estimation on about 20 injections), F (redshift prior),
   B (long windows on O4b, two detectors or more; data to download).
