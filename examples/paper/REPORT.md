# Runs for a publication: state on 2026-12-04

Blocks A, C and D of the plan (`TODO.md`, "Runs for a publication") ran on CIT on 2026-11-30, blocks A bis
and B on 2026-12-01. The reports as written by the scripts are in `results/`. On 2026-12-02 block B was
run again with a corrected search; the runs of A bis without EM prior are not valid, after three attempts
(see their sections). On 2026-12-03 a pilot of block G ran (8 of its 1675 injections; the rest is not
submitted) and GW170817 was searched with pairs of detectors (block H, not in the plan of `TODO.md`);
their result files are in `results/runs_g/` and `results/runs_h/`. Block F is not started. On 2026-12-04:
the joint FAR of block C explained and a calibrated one added, the yearly number of mergers in the gap
computed, the misses of blocks A and G searched again without the two-detector requirement, a likelihood
that is valid without EM prior found for block A bis. Running on CIT that day: 7 windows of block B
without the requirement (cluster 79863253), 5 backgrounds of block A (79863251), 5 parameter
estimations with the multibanded likelihood (79863264).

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

**Verified on 2026-12-04: it is the two-detector requirement.** The 9 were searched again with the
polarisation free and `--coinc-threshold 0` (`runs_a/<site>/inj_*_free_coinc0_*`). 8 have their loudest
candidate at the merger, with a statistic of 7.7 to 11.3, above the loudest off-source trial of their
site (6.4 to 7.8; these trials are still those with the requirement, the ones without it are running).
With the requirement 4 of them left no candidate and the others one of 4.6 to 6.6. s12 i02 stays missed
(6.5, 4.4 s from the merger). A test of 2026-12-01 on s03 i00, circular, had shown it already: 8.9 at the
merger without the requirement, loudest off-source trial 6.2 without it and 5.8 with it. Seen in passing
and not looked at: in 6 of the 8, H1 is recovered more than 1 below its optimal SNR (2.1 for 5.3 in
s03 i00, 2.6 for 4.8 in s12 i03); at its optimal value several would have passed the threshold of 4.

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
- **The cause is the number of bins of the relative binning, and the runs with the EM priors are not safe
  either** (`abis_check.py`, s06_i01 and s14_i00, 2026-12-04). With Bilby's default bins (61) the relative
  binning departs from the exact likelihood as soon as the chirp mass leaves the reference: by 9 in ln L at
  +0.3 % at the distance of the signal, by 600 at the medians of the failed posteriors (-89.9 for -705.8),
  and by 29 inside the EM distance interval of s06_i01, at the median of its posterior with the EM intervals
  (+15.0 for -14.4; that posterior has a chirp mass of 1.2074 (1.2033 to 1.2368) for a true 1.2236). On
  s14_i00 the posteriors with the EM priors lie where the two agree.
- The exact likelihood at full resolution is too slow: 20 to 44 ms an evaluation on a node against 0.6 to 1.3
  for the relative binning; with the 4.4e7 calls of a run without EM prior, 1.3 to 2.8 days on 8 cores at the
  least and about 9 days scaled from the present runs; 5,000 to 11,000 core-hours at the least for the 20.
- The multibanded likelihood of Bilby, which has no reference waveform, equals the exact one within 0.1 in
  ln L at every point tried (about 30 per injection, the failed posteriors among them) for 1.7 to 3.1 ms. It
  is an option of the parameter estimation (`--pe-likelihood multiband`, distance and phase marginalised;
  `raven_kn/targeted/pe.py`), the relative binning staying the default. The relative binning with 1525 bins
  also agrees (within 2) at 0.8 of that cost, but keeps its reference point.
- Being tested with the multibanded likelihood (cluster 79863264, `runs_abis_exact/`): the 4 cases of the
  +/- 0.3 % test without EM prior, and s06_i01 with the EM intervals. If they are right, the 60 runs of the
  block are to be made again with it, the two EM columns included; if s06_i01 still ends on the bound of the
  distance, the column without EM prior is dropped. To read them:
  `ssh cit 'cd ~/raven_kn_paper && python3 runs_abis_exact/look.py'`.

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
every event; rate of optical candidates 1.14e-05 Hz. Two sky terms: RAVEN's (temporal FAR / sky overlap)
and, added on 2026-12-04, the searched area (temporal FAR x fraction of the sky at least as probable as
the transient position; `spatiotemporal_area_coinc_far`). Same pairs for both, no new run
(`c_coinc.py area`); `results/c_report_*_first.md` are the reports of 2026-11-30.

| | O4-HLV | O5a-HLV |
|---|---|---|
| True pairs | 643 | 873 |
| Chance pairs | 4405 | 5650 |
| True, time x sky overlap, below 1/month | 0.876 | 0.910 |
| True, below 1/year | 0.488 | 0.677 |
| True, below 1/10 years | 0.118 | 0.293 |
| True, time x searched area, below 1/month | 0.956 | 0.971 |
| True, below 1/year | 0.768 | 0.860 |
| True, below 1/10 years | 0.393 | 0.548 |
| True, time x sky overlap x distance, below 1/month | 0.879 | 0.867 |
| True, below 1/year | 0.451 | 0.597 |
| True, below 1/10 years | 0.168 | 0.300 |
| Chance, time x sky overlap, below 1/month | 0.052 | 0.041 |
| Chance, time x searched area, below 1/month | 0.369 | 0.376 |
| Chance, time x sky overlap x distance, below 1/month | 0.014 | 0.008 |
| Calibration ratio at 1/month, time x sky overlap | 0.16 | 0.11 |
| Calibration ratio at 1/month, time x searched area | 0.98 | 0.99 |
| Calibration ratio at 1/month, time x sky overlap x distance | 0.04 | 0.02 |
| Calibration ratio at 1/month, time x searched area x distance | 0.32 | 0.23 |

- Time alone separates nothing (median window 83 h): under 1 % of the true pairs are below 1/month.
  The sky does the work.
- **Why RAVEN's joint FAR is conservative: it is an upper bound, not the rate.** The overlap of an
  unrelated position has mean 1 (0.97 +- 0.10 on the chance pairs of O4, 0.81 +- 0.14 in O5a: its
  normalisation is right, the first suspect is cleared) and exceeds c with a probability of at most 1 / c;
  for a real sky map, of much less. Computed over all sky positions for the same events and windows, the
  bound gives ratios of 0.14, 0.15 and 0.04 at one per month, year and 10 years in O4 (0.12, 0.15, 0.07 in
  O5a), which is what was measured (0.16, 0.16, 0.01; 0.11, 0.13, 0.11): nothing else is needed.
- **The FAR with the searched area is calibrated**: ratios of 0.98 +- 0.02, 1.08 +- 0.11 and 1.16 +- 0.37
  in O4, 0.99 +- 0.02, 0.96 +- 0.08 and 0.58 +- 0.18 (15 pairs) in O5a; 0.99, 1.00 and 1.00 over all sky
  positions. It is never above RAVEN's (overlap x fraction is at most 1; for the true pairs 0.23 at the
  median, 0.06 to 0.34). It keeps 0.77 of the true pairs below 1/year in place of 0.49 in O4 (0.86 for
  0.68 in O5a), 0.39 for 0.12 below 1/10 years (0.55 for 0.29). With it, 0.37 of the chance pairs are
  below 1/month: they are coincidences in time by construction, 3.4 a month at the median window, of
  which a calibrated FAR keeps one a month.
- The distance term is conservative by a further factor of 4 to 5, for another reason: its overlap has
  no reason to have mean 1 for an unrelated pair (its reference is a source uniform in volume out to the
  BNS horizon, 362 Mpc, which neither the alerts nor the transients are). Mean of sky x distance overlap
  over the chance pairs: 0.23 +- 0.07 in O4 (0.65 with a BNS alert, 0.03 with another), 0.13 +- 0.03 in
  O5a. That factor belongs to this mix of alerts (0.32 and 0.47 of BNS) and is not guaranteed below 1.
- The distance term, as it is, gains no true pair once the sky term is calibrated (0.955, 0.740, 0.392 in
  O4 with it, 0.956, 0.768, 0.393 without) and makes the FAR conservative again (ratio 0.32 and 0.23 at
  1/month). A calibrated distance term needs the distance distribution of the chance transients, or a
  searched volume; not done.
- In the package (`raven_kn.skymap.skymap_searched_fraction`, `coinc_far`) both forms are returned;
  RAVEN's keys are unchanged. The journal and the web service still show RAVEN's form
  (`listener._best_far`, `serve._far`), and `docs/coincidence.md` describes it alone: to decide.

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

## Block G: reach beyond the all-sky searches (pilot only)

Simulated binary neutron stars are added to the windows of block B and searched as block B searches them
(`g_reach.py`): at the position searched, at a random time of a searched sub-segment, masses 1.2 to 1.6,
isotropic orientation, distance uniform in its logarithm from 40 to 600 Mpc. One injection costs one
sub-segment of 1024 s, searched alone with the signal added; the rest of its window is taken from block B
and the window is judged by its p-value from the slides. Found: that p-value is at most 0.01 (or 0.05)
and its candidate lies within 0.1 s of the merger. The all-sky searches are not run: an injection counts
as found by them from its optimal network SNR (above 8, or with the probability that an event of that SNR
is a significant alert in the public O4 catalogue).

The plan has 1675 injections in the 28 windows (60 per window; 595 at 35 h, 600 at 83 h, 480 at 130 h),
in sub-segments with L1 and V1 (685), three detectors (541), H1 and L1 (277), H1 and V1 (172). Only a
pilot ran, on 2026-12-03: the 8 nearest injections, all at 40 Mpc (`results/g_report.md`,
`results/runs_g/`).

| Injection | Window | Detectors | Optimal SNR (network) | Statistic | Found |
|---|---|---|---|---|---|
| w27_g058 | 35 h | H1 44.2, L1 21.4 | 49.1 | 45.4 | yes |
| w22_g016 | 83 h | H1 32.9, L1 13.1, V1 8.8 | 36.5 | 34.8 | yes |
| w19_g031 | 83 h | H1 20.1, V1 7.8 | 21.5 | 20.4 | yes |
| w01_g043 | 83 h | L1 19.3, H1 7.7 | 20.8 | 19.7 | yes |
| w13_g019 | 83 h | L1 53.1, V1 4.5 | 53.2 | 7.0 | no |
| w13_g044 | 83 h | L1 34.6, V1 0.8 | 34.7 | 7.6 | no |
| w13_g034 | 83 h | L1 7.4, V1 2.0 | 7.7 | 7.0 | no |
| w17_g035 | 130 h | V1 7.0, L1 1.3 | 7.2 | 7.3 | no |

- The 4 found have two detectors above 7. Their statistic is 0.92 to 0.95 of the optimal network SNR, the
  candidate is at the merger, and the p-value of the sub-segment and that of the window are at their
  floor, 1/201. The search removes each of them from its own slides (hierarchical removal). In block B
  such sub-segments are kept apart from the p-value of the window; for an injection they are kept in it
  (`window_slides(..., leave_out_removed=False)` in `b_long.py`).
- **Two loud signals are missed, both seen by L1 alone** (53 and 35 in L1, Virgo at 4.5 and 0.8). The
  loudest candidate of their sub-segment is noise, 207 s and 546 s from the merger, with L1 at 4.3 and
  6.4; the p-value of the window is 0.40. No gate in L1 in either sub-segment. The search keeps a
  candidate only where two detectors exceed 4 (`coinc_threshold`), which would explain them, as for the 9
  loud misses of block A; not verified. By the convention of the block (optimal network SNR above 8) an
  all-sky search finds both.
- The two other misses are weak (7.7 and 7.2) and also in one detector.
- All 4 misses are in sub-segments with L1 and V1, the pair of 685 of the 1675 injections planned: the
  two-detector requirement has to be decided (`TODO.md`, strategy of the targeted search) before the full
  run, or the reach will mostly measure it.
- The reach given by `results/g_report.md` (0.87 of that of an all-sky search) is not a result: 8
  injections, all at 40 Mpc.
- Cost: 7 to 37 minutes of search per injection on 4 cores (12 at the median), 5.7 GB at most; about
  1800 core-hours for the 1675. Five of the 8 jobs stayed 7.4 h on their node, the time spent before the
  search starts (cause not looked at; the same night another job was evicted twice, "Failed to create LV
  for scratch dir", and jobs waited 6 hours for a node).

### The pilot without the two-detector requirement (2026-12-04)

The same 8 injections with `--coinc-threshold 0` (`runs_g_c0/` on CIT; `condor_submit COINC=0 ...`, see
`g_jobs.sub`). Sub-segment alone; the p-value of the window waits for block B without the requirement.

| Injection | Optimal SNR | With: statistic, p of the sub-segment, loudest slide | Without: statistic, p, loudest slide |
|---|---|---|---|
| w13_g019 | L1 53.1, V1 4.5 | 7.0 elsewhere, 0.48, 38.3 | 48.8 at the merger, 0.015, 48.8 |
| w13_g044 | L1 34.6, V1 0.8 | 7.6 elsewhere, 0.05, 27.9 | 31.7 at the merger, 0.92, 32.0 |
| w13_g034 | L1 7.4, V1 2.0 | 7.0 elsewhere, 0.58, 8.0 | 7.5 at the merger, 0.18, 8.0 |
| w17_g035 | V1 7.0, L1 1.3 | 7.3 elsewhere, 0.15, 7.7 | 7.3 elsewhere, 0.65, 7.9 |
| the 4 found | two detectors above 7 | 19.7 to 45.4, 1/201, 7.6 to 8.2 | the same candidates, 1/201, 7.6 to 8.0 |

- The requirement is what hid the two loud signals: without it each is the loudest candidate of its
  sub-segment, at the merger, at 0.92 of its optimal SNR.
- **They are still not significant, and cannot be with time slides.** A slide moves one detector
  against the other: a signal in one detector alone is as loud in every slide (loudest slide 48.8 for a
  candidate of 48.8, 32.0 for 31.7). The search takes a candidate out of its own slides only when a
  second detector sees it (hierarchical removal). With the requirement the slides of these two
  sub-segments are loud as well (38.3 and 27.9: the signal of L1 with noise of Virgo above 4).
- So the choice is not only to keep or to drop the requirement. A signal seen by one detector needs a
  background taken at other times (the other sub-segments of its window, as the off-source trials of
  blocks A and H, where it is found), not the slides of its own sub-segment; and a glitch of one
  detector is then the background to beat. Not built.
- The 4 found are unchanged; their loudest slide is not louder without the requirement.
- Search time: 5 to 30 minutes on 4 cores, 16 at the median (12 with the requirement).

## Block H: GW170817 with pairs of detectors

GW170817 in the 6 s GRB window of its request, chirp mass 1.19 to 1.205 (69 templates), polarisation
free, 100 off-source trials, and no requirement of two detectors above threshold (`--coinc-threshold 0`):
with Virgo at 3.4, a pair with Virgo is in effect one LIGO detector alone (`h_job.sh`,
`results/runs_h/`). Run on 2026-12-03, about 50 minutes a job.

| Detectors | Statistic | SNR per detector | Loudest off-source trial | p-value |
|---|---|---|---|---|
| H1, V1 | 18.7 | H1 18.4, V1 3.4 | 6.2 | 1/101 |
| L1, V1 | 23.7 | L1 23.9, V1 3.4 | 6.8 | 1/101 |
| H1, L1, V1 | 30.1 | H1 18.4, L1 23.9, V1 3.4 | 6.6 | 1/101 |

- Without the requirement, the signal is found with either LIGO detector and Virgo, at the same time and
  chirp mass as with the three, and above every off-source trial. The glitch of L1, gated 1.1 s before
  the merger, does not prevent it.
- The loudest off-source trial is no louder with a pair (6.2 and 6.8) than with the three (6.6): in these
  100 trials of 6 s, dropping the requirement does not raise the background. Not shown for a long window,
  where the loud candidates of block B were leftovers of glitches.
- Not run: the same pairs with the requirement (threshold 4), which would say whether it loses GW170817
  when one LIGO detector is missing.

## Mergers in the gap: kilonova seen, merger not found by the all-sky searches

The link missing from the chain (`c_rate.py`, `results/c_rate_report.md`, 2026-12-04). The
observing-scenario simulation holds its whole population, not only the events detected
(`injections.xml`, 10^6 mergers, with the rate they stand for): 6388 binary neutron stars inside 800 Mpc
in O4-HLV, 4382 in O5a-HLV, one of them worth 0.018 and 0.027 merger a year at 96 Gpc^-3 yr^-1. Each is
given its optimal SNR in each detector (equal to the SNR recorded by the simulation for its loud events,
ratio 1.00 above 16) and every combination of detectors on or off (0.7 each). Each kilonova of the
injection study is moved to a grid of distances and asked whether its survey sees it (3 detections) and
whether it passes the kilonova test. All-sky searches: (a) optimal network SNR of 8 or more, (b) a
significant alert, as in block G. Targeted search: network SNR above a threshold, two detectors on or
more.

Kilonova seen and passing, for a field the survey observes: ZTF-like 0.61 at 100 Mpc, 0.10 at 200;
Rubin-like 0.34 and 0.17; both together 0.75 and 0.44, 0.10 at 400 Mpc.

Mergers a year, survey over the whole sky (ZTF-like / Rubin-like / both):

| | O4-HLV | O5a-HLV |
|---|---|---|
| Found by the all-sky searches, (a) / (b) | 3.9 / 2.9 | 10.7 / 8.0 |
| Kilonova seen and passing | 1.05 / 4.45 / 8.56 | 1.16 / 4.49 / 8.65 |
| of which found by (a) | 0.52 / 0.60 / 1.37 | 0.83 / 1.22 / 2.62 |
| Gap (a), targeted threshold 7 | 0.05 / 0.14 / 0.29 | 0.05 / 0.24 / 0.47 |
| Gap (a), threshold 6 | 0.11 / 0.35 / 0.70 | 0.09 / 0.51 / 0.96 |
| Gap (b), threshold 8 | 0.07 / 0.13 / 0.27 | 0.08 / 0.22 / 0.44 |
| Gap (b), threshold 6 | 0.17 / 0.46 / 0.95 | 0.17 / 0.71 / 1.36 |
| Gap (a), threshold 6, two detectors above 4 | 0.05 / 0.17 / 0.33 | 0.04 / 0.23 / 0.43 |

- **The gap is below one merger a year even with a survey of the whole sky.** A targeted search at a
  threshold of 6 would find 4.5 mergers a year in O4 that the all-sky searches miss (11.6 in O5a), but
  they lie at 425 Mpc on average (589 in O5a), where a kilonova is seen and passes in 0.06 to 0.10 of
  the cases with Rubin and never with ZTF.
- Most kilonovae seen have no merger found by any search: of 8.6 a year with both surveys, the all-sky
  searches find 1.4 and a targeted search at 6 adds 0.7.
- With (b), a gap exists at equal threshold: 0.3 to 0.4 a year with both surveys, mergers above SNR 8
  that are not significant alerts.
- The requirement of two detectors above 4 halves the gap at a threshold of 6.5 and below, and the gap
  stops growing below 6.
- Not computed: the fraction of the sky and of the year a survey observes at the cadence of the study,
  and the fraction of kilonovae with a host redshift; both are 1 here and multiply the kilonova rows.
- The rate of binary neutron stars (37 to 214 Gpc^-3 yr^-1) moves every number by 0.39 to 2.23. With
  detectors on 0.6 of the time (two or more on 65 % of the time, as measured in block B) the gap is
  20 % smaller.
- Not verified: with noise on the SNR the simulation's own count is given back to 10 % only (251 for
  281, 485 for 530). The kilonovae are those of the study, not a population (Bu2019lm passes 2 to 5
  times more often than Ka2017 at 150 to 200 Mpc), and their brightness is independent of the
  inclination of the binary.

To redo: `python c_rate.py kn --out runs_rate --study ../injections` (10 minutes, needs raven_kn),
`python c_rate.py gw --out . --data scen --scenario O4-HLV` (in `runs_rate`, igwn environment),
`python c_rate.py report --out .`.

## Where things are

On CIT (`ssh cit`, HTCondor, `conda activate igwn`), in `~/raven_kn_paper`:

| Path | Content |
|---|---|
| `raven_kn/` | copy of the package, as at commit `9ed562e` (checked identical on 2026-12-04). Update with `rsync -a --exclude __pycache__ raven_kn cit:raven_kn_paper/` |
| `paper/` | copy of `examples/paper/` (the job scripts of blocks A, B and G as of 2026-12-04, the former ones in `paper_before_c0/`); the two scripts of block H are in `runs_h/` |
| `runs_a/` (6.9 GB) | `frames/`, `plan.json`, one directory per site (`s00`...), `results.json`, `report.md` |
| `runs_abis/` | one directory per injection (`s17_i01`...): request, injection, candidate, `samples/`, the summaries and thinned samples of each run; `chosen.json`, `results.json`, `report.md` |
| `runs_b/` (374 GB) | `frames/` (4586 files of O4b), `windows.json`, `manifests/`, `queue.txt`, `results/` (one file per chunk), `results.json`, `report.md` |
| `runs_g/` | `plan.json`, `inj/` (1675 injections), `queue.txt`, `queue_pilot.txt`, `results/` (8 files), `results.json` and `report.md` (written from 2 of the 8 results: `results/g_report.md` here has the 8) |
| `runs_h/` | `h_job.sh`, `h_jobs.sub`, the 3 results |
| `runs_coinc/` | `windows.json`, `<scenario>/pairs.jsonl`, `<scenario>/report.md` |
| `runs_b_c0/`, `runs_g_c0/` | 7 windows of block B (w01, w13, w17, w19, w21, w22, w27; 301 chunks) and the pilot of G, without the two-detector requirement; logs in `logs/b_c0/`, `logs/g_c0/` |
| `runs_abis_exact/` | benchmark of the likelihoods, the runs with the multibanded one, `look.py`; a private copy of the package with `--pe-likelihood` |
| `runs_coinc_v2/` | `<scenario>/pairs.jsonl` (the pairs of `runs_coinc` with the searched fraction and, for a chance pair, the probability over the sky positions of passing each threshold), `<scenario>/report.md`; private copies of the script and the package |
| `runs_rate/` | `scen/` (`injections.xml`, `psds.xml`, `events.sqlite` of the two scenarios), `kn_eff.json`, `<scenario>/bns.npz`, `report.md`, `report_duty06.md` |
| `runs_gate/` | `objects/` (876 files), `objects.json`, `passers.json`, `sims.json`, `report.md` |
| `observing_scenarios/runs.zip` | the whole Zenodo archive, 25 GB |
| `injections/` | the kilonova injection study (windows of block C, simulated light curves of block D) |
| `logs/` | HTCondor logs |

To redo a report without rerunning: `python paper/a_inject.py collect --out runs_a`,
`python paper/c_coinc.py report ...`, `python paper/d_gate.py report ...` (see the `.sh` of each block),
`python paper/g_reach.py collect --b runs_b --out runs_g`.

Service on olserver134: listener, Fink ZTF, serve and launcher run the code of `2b04535`.

## Next

1. The two-detector requirement (verified as the cause of the loud misses of blocks A and G): collect the
   7 windows of block B searched without it (`python paper/b_long.py compare --out runs_b --other
   runs_b_c0`) for what it costs in loud candidates and in the statistic needed for p <= 0.01, and the
   pilot of G in those windows (`python paper/g_reach.py collect --b runs_b_c0 --out runs_g_c0`). Then
   decide between three searches: with the requirement (signals of one detector lost), without it (found
   but never significant with slides), or without it and with a background from other times for the
   candidates of one detector (to build).
2. Block G: the full run (1675 injections, about 1800 core-hours), once that is decided. An injection
   takes the rest of its window from block B: if the search changes, the other 21 windows of block B have
   to be run again first (4509 core-hours for the 28 with the requirement).
3. The gap (computed 2026-12-04, below one merger a year): the fraction of the sky and of the year a
   survey covers at the cadence of the study and the fraction of kilonovae with a host redshift, both
   set to 1; the kilonova set as a population; what the paper claims with a gap of that size.
4. Block C: a calibrated distance term (the present one gains no true pair); which joint FAR the journal
   and the web service show, RAVEN's bound or the calibrated one.
5. Block A bis: read the 5 runs with the multibanded likelihood (cluster 79863264); if they are right, the
   60 runs of the block again with it; if not, no column without EM prior.
6. Block D: a version of the test without Fink's score; the 24 objects not read.
7. Block A: a test in which the distance prior could matter (a wide inclination prior, or a comparison
   across sites or templates of different sensitivity). Block F (redshift prior): not started.
8. Block B: what is left of a giant glitch after the gating (2024-07-07, L1).
9. A survey of the literature on optical-triggered GW searches (`TODO.md`, not done).
