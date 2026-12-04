# Runs for a publication: state on 2026-12-01

Blocks A, C and D of the plan (`TODO.md`, "Runs for a publication") ran on CIT on 2026-11-30, blocks A bis
and B on 2026-12-01. The reports as written by the scripts are in `results/`. Blocks F and G are not
started. On 2026-12-02 block B was run again with a corrected search; the runs of A bis without EM prior are
not valid, after three attempts (see their sections).

## Checked on 2026-12-01

**Block A, distance column.** It is right: `collect` compares each distance run with the background of
its own distance bin and with the same statistic. Injection by injection (`runs_a/results.json`, 200
inside the priors): 113 found in both configurations, 87 missed in both, none found in one only; where
both runs have a candidate they keep the same one in 131 of 134 cases (same time, same coherent SNR; the
other three 0.5 to 3 ms apart). The statistic of the injection drops with that of its background (s00 i06:
6.18 against 6.62 circular, 5.64 against 6.14 with the distance prior). With a narrow distance bin and a
viewing angle below 30 degrees the marginalised likelihood is nearly a monotone function of the circular
coherent SNR: it rescales the values and does not reorder the candidates, so a comparison of ranks with
the off-source trials of the same site cannot change. The lower background is this rescaling, not a gain.
The distance prior, as tested here, brings nothing beyond the inclination prior.

**Loud injections missed.** 9 injections inside the priors with an optimal network SNR of 8 or more are
not found (s02 i00 and i03, s03 i00, s06 i02 and i03, s07 i02 and i03, s12 i02 and i03). In all of them
the SNR is nearly all in L1 (7 to 9.7), with H1 at 2.8 to 5.3 and Virgo below 2; in 6 of the 9 no
candidate is left in the window. The search keeps a candidate only where two detectors exceed 4
(`coinc_threshold`), which would explain them; not verified run by run. If so, the misses above SNR 8
come from this requirement and not from the priors, and the optimal network SNR is not the right axis
for such signals.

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

## Block A bis: parameter estimation with and without the EM priors

20 injections of block A that the circular search found, 4 per distance bin (the two nearest the edges of
the distance interval, the two nearest its middle); three Bilby runs each on the candidate of the circular
search: no EM prior, the EM intervals of the bin, EM samples in place of the intervals. An injection has
no kilonova fit: the samples are simulated (Gaussian of 5 % around the true distance and of 6 degrees
around the true viewing angle, each moved by one draw of its error, cut to the intervals).

| | EM intervals | EM samples |
|---|---|---|
| Distance, median offset from the truth | -2 % | -1 % |
| Distance, width of the 90 % interval | 15 % | 12 % |
| Truth inside the distance interval | 16 of 20 | 18 of 20 |
| Viewing angle, width of the 90 % interval | 23 deg | 17 deg |
| Truth inside the viewing-angle interval | 16 of 20 | 19 of 20 |

- At these SNR (5 to 10) the posterior is mostly the prior: with the intervals, the distance interval is
  about as wide as the bin. The samples are narrower than the bin, hence a narrower result.
- Edge of the distance prior: of the 4 injections at the edge of their bin, 3 have the truth at or beyond
  the bound of the 90 % interval with the EM intervals (156 Mpc true, 137 (132 to 151) measured): the
  posterior is pulled to the middle of the bin. With the samples they are covered.
- **The runs without EM prior are not valid.** In 12 of the 18 that ended the distance is at 1 Mpc, the
  lower bound of its prior, the system edge-on, and the log Bayes factor (96 to 800) is above the maximum
  of the exact likelihood (21 to 57), which cannot be. The relative-binning likelihood fails far from its
  reference point and a weak signal does not keep the sampler away from it: the failure of the first run
  on GW170817 (`TODO.md`). The 6 others (distance 0.5 to 0.9 of the truth) are not to be trusted before
  this is fixed. The last 2 runs, restarted after 11 hours when their node was lost, were removed.
  Without this column the block does not say what the EM priors add.
- Checked on one of them (s14_i00, `abis_check.py`): the relative-binning likelihood equals the exact one
  at its reference point and along the distance (to 0.2 in ln L down to 1 Mpc); away from it in chirp
  mass it is wrong by an amount that grows as 1/d^2: at the point of the failed posterior, 0.6 at 300 Mpc,
  3.8 at 100 Mpc, 37 at 30 Mpc, 32000 at 1 Mpc (-18930 for -50948). The distance prior without EM prior
  now starts at a twentieth of its upper bound (27 to 100 Mpc here, 1e-4 of the prior volume below) and
  no longer at 1 Mpc (`raven_kn/targeted/pe.py`); the invalid runs are kept in `runs_abis/invalid_gw/`.
- **Run again with that bound, they are still not valid** (17 of 20 ended, the last 3 removed after 11
  hours): 9 have the distance on the new lower bound (39 Mpc (39 to 41) for a true 142), 3 have the true
  distance inside the 90 % interval, the median of the distance is 0.29 of the truth. The failure moved
  with the bound.
- **A narrower chirp-mass prior does not cure it either** (+/- 0.3 % around the candidate in place of
  +/- 2 %, `--pe-mchirp-frac`, 4 of the failed cases): one is right (s14_i00, SNR 10.3: 145 Mpc (88 to 191)
  for a true 142, in 1.1 h), three end on the lower bound of the distance with the chirp mass at the upper
  edge of its prior, a loud one among them (s06_i01, SNR 10.0: 42 (41 to 45) for 163; s02_i07, SNR 5.8;
  s15_i09, SNR 5.6), although their reference chirp mass is within 0.02 % of the true one. Each change of
  the priors moved the failure to the edge of what was allowed: without an EM prior the relative-binning
  likelihood cannot be used as it is. Left: the exact likelihood (cost not measured), or no column without
  EM prior. The block then compares the EM intervals with the EM samples only, which is its question.

## Block B: long windows

30 windows of 35 h, 83 h and 130 h in public O4b data (10 of each, at random times and sky positions, not
chosen by their coverage), searched as an optical transient without EM priors is: coherent statistic,
chirp mass 1.0 to 1.5 (2148 templates), 200 time slides per sub-segment of 1024 s. 2 windows have a single
detector and are not searched. 1473 jobs of 4096 s; 717 other chunks have fewer than two detectors.

The block was run twice. The first run (2026-12-01) showed four loud candidates that were leftovers of
gated glitches; the search was corrected and the block run again (2026-12-02). The figures are those of
the second run, with those of the first where they differ. `results/b_report.md` is the second report,
`results/b_report_first_run.md` the first.

| Window | windows searched | data searched (median) | sub-segments (median) | core-hours (median) |
|---|---|---|---|---|
| 35 h | 10 | 24 h | 84 | 69 |
| 83 h | 10 | 53 h | 186 | 151 |
| 130 h | 8 | 89 h | 314 | 278 |

- Cost: 4509 core-hours for 1390 hours searched (527 with three detectors), about 3 core-hours per hour of
  data, on 4 cores a job (7906 core-hours on 8 cores in the first run; why 8 cores cost more was not
  looked at). The median window is searched over 64 % of its length. A job takes 32 minutes at the
  median, more than 90 minutes for one in ten, on a loaded node. Memory: 7.3 GB at most on 4 cores (9.8 GB
  at the median on 8, and 2 jobs above 16 GB in the first run).
- The p-value of a sub-segment is calibrated: of 4901, 0.0051 are at the floor of 1/201 (25 for 24
  expected; 34 in the first run), 0.0100 at or below 0.01, 0.051 below 0.05, 0.106 below 0.1, 0.493 below
  0.5; two and three detectors alike.
- **With a trials factor the p-value of a window cannot be small.** The floor of a sub-segment is 1/201,
  and the trials factor over the sub-segments of the window raises it: the smallest p-value a window can
  have is 0.34 at 35 h, 0.60 at 83 h and 0.79 at 130 h (medians). None of the 28 windows is below 0.1 (2.8
  expected). The extrapolated p-value does not solve it: in the first run 6 sub-segments had one below
  1e-4 for 0.5 expected, 3 below 1e-6, all noise.
- **A p-value of the window from its slides solves it** (`b_long.py collect`, no new run). Slide k applied
  to every sub-segment is one realisation of the whole window without a signal, so no trials factor is
  needed. Statistic of a sub-segment: its loudest candidate over the loudest of its own slides (above 1 for
  a signal, about 1 for a glitch, whose slides are as loud); of the window: the largest over its
  sub-segments. Its floor is 1/201 whatever the length. It is calibrated: of the 28 windows, 2 are below
  0.1 (2.8 expected), 14 below 0.5 (14 expected), median 0.50. In the first run it was skewed to small
  values (5 below 0.1, median 0.27): the leftovers of gated glitches, not the method.
- **What a long window costs in SNR**: to reach p <= 0.01 a candidate needs a statistic of 8.4 in a window
  of 35 h and 8.5 at 83 h and 130 h (medians; 1.07 to 1.08 times the loudest slide of its sub-segment).
  The length hardly matters. In the noisiest tenth of the sub-segments it needs 8.8 (13.1 in the first
  run).
- The statistic alone still says little in a long window: the loudest of a window is 11.7 at the median,
  above 10 in 16 of 28 and 26.9 at most (64.7, 27 of 28 and 423 in the first run).

### The four loud candidates of the first run, and the correction of the search

- In the first run 4 sub-segments had a loudest candidate, loud in H1 and L1, that the search removed
  from its own slides (hierarchical removal), which puts it above them by construction. Statistics 22.0,
  16.5, 9.5 and 13.9, chirp masses 1.14 to 1.45, on 2024-06-16, 2024-06-19 and 2024-07-07 (twice), listed
  in `results/b_report_first_run.md`. Not within a day of a catalogued event, not in a flagged hardware
  injection, nothing uploaded by an online pipeline at those times.
- They were leftovers of gated glitches, in two detectors at the same time by chance (`b_look.py`: the
  SNR of each detector as the search computes it, with and without gating; time-frequency maps in
  `runs_b/qscans/` on CIT). Two mechanisms:
  - a giant glitch is not removed by a gate of +/- 0.25 s: what is left (still 19 to 65 times the rms of
    the strain) keeps the SNR of that detector at 9 to 44 for the length of the template, 40 to 66 s after
    the glitch (2024-06-16: L1, glitch 46 s before, SNR 20 at the candidate, 393 without gating;
    2024-06-19: H1, glitch 54 s before; 2024-07-07 16:54: L1, glitch 49 s before);
  - the gate itself leaves an SNR of 7 to 10 within a second of it (2024-07-07 04:35: H1 at 7.4 with the
    gate 0.25 s away, 0.2 without gating; 16:54: H1 at 10.5 with the gate, 1.1 without).
  The chi-square does not reject them: it is computed with the template gated like the data, and stays
  at 1.
- The correction (`raven_kn/targeted/search.py`): glitches are looked for again in the gated data, up to
  4 times (`gate_passes`), and a candidate is left out when its time falls inside a gate, zeroed or
  tapered, of one of its detectors, on-source and in the slides (`gate_veto`). The removal from the slides
  is unchanged: for GW170817, whose L1 glitch is gated 1.1 s before the merger, it is what keeps the
  signal out of its own background. Tests of the targeted search pass (51, with the two on the gating of
  GW170817).
- In the second run no sub-segment has a candidate removed from its slides. One thing is left open: on
  2024-07-07 16:54 something 66 times the rms of the strain stays in L1 after the gating and is not found
  again; its candidate is gone only because it falls inside a gate of H1.
- The 52 catalogued events inside the windows (black-hole binaries, source chirp mass 7.8 to 45) leave
  nothing: in the 50 that lie in a searched sub-segment the loudest candidate is never within a second of
  the event, and one p-value in 50 is below 0.05. They do not disturb a kilonova search; they do not test
  its sensitivity either.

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
| `raven_kn/` | copy of the package, as at commit `da652ed` (with `--coinc-threshold`). Update with `rsync -a --exclude __pycache__ raven_kn cit:raven_kn_paper/` |
| `paper/` | copy of `examples/paper/` |
| `runs_a/` (6.9 GB) | `frames/`, `plan.json`, one directory per site (`s00`...), `results.json`, `report.md` |
| `runs_abis/` | one directory per injection (`s17_i01`...): request, injection, candidate, `samples/`, the summaries and thinned samples of each run; `chosen.json`, `results.json`, `report.md` |
| `runs_b/` (374 GB) | `frames/` (4586 files of O4b), `windows.json`, `manifests/`, `queue.txt`, `results/` (one file per chunk), `results.json`, `report.md` |
| `runs_coinc/` | `windows.json`, `<scenario>/pairs.jsonl`, `<scenario>/report.md` |
| `runs_gate/` | `objects/` (876 files), `objects.json`, `passers.json`, `sims.json`, `report.md` |
| `observing_scenarios/runs.zip` | the whole Zenodo archive, 25 GB |
| `injections/` | the kilonova injection study (windows of block C, simulated light curves of block D) |
| `logs/` | HTCondor logs |

To redo a report without rerunning: `python paper/a_inject.py collect --out runs_a`,
`python paper/c_coinc.py report ...`, `python paper/d_gate.py report ...` (see the `.sh` of each block).

Service on olserver134: listener, Fink ZTF, serve and launcher run the code of `2b04535`.

## Next

1. Block A: confirm that the 9 loud injections missed are lost to the two-detector requirement (rerun
   one with `coinc_threshold` at 0); a test in which the distance prior could matter (a wide inclination
   prior, or a comparison across sites or templates of different sensitivity).
2. Block C: why the joint FAR is 6 to 50 times too conservative.
3. Block D: the 24 objects not read; a version of the test without Fink's score.
4. Block B: what is left of a giant glitch after the gating (2024-07-07, L1). Block A bis: without
   EM prior, the exact likelihood or no such column, to decide. Not started: F (redshift prior).
5. Block G (added 2026-12-01, `TODO.md`): signals added in the long windows of B, to give the distance a
   targeted search reaches beyond an all-sky one; no script yet.
