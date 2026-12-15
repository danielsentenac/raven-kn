# Runs for a publication: state on 2026-12-04

Blocks A, C and D of the plan (`TODO.md`, "Runs for a publication") ran on CIT on 2026-11-30, blocks A bis
and B on 2026-12-01. The reports as written by the scripts are in `results/`. On 2026-12-02 block B was
run again with a corrected search; the runs of A bis without EM prior are not valid, after three attempts
(see their sections). On 2026-12-03 a pilot of block G ran (8 of its 1675 injections; the rest is not
submitted) and GW170817 was searched with pairs of detectors (block H, not in the plan of `TODO.md`);
their result files are in `results/runs_g/` and `results/runs_h/`. Block F is not started. On 2026-12-04:
the joint FAR of block C explained and a calibrated one added, the yearly number of mergers in the gap
computed, the misses of blocks A and G searched again without the two-detector requirement, a likelihood
that is valid without EM prior found for block A bis, 7 windows of block B searched without the
requirement, block D replayed with the light curve alone and three control samples. Still running on CIT
at the earlier handoff: one parameter estimation (s06_i01 with the EM intervals, cluster 79863264),
and the rest of blocks B and G without the requirement (clusters 79863405 and 79863406; see "Next").
The final PE validation has since finished: five of five complete. The B/G campaigns continue on CIT;
the significance audit below adds four isolated pilot reruns (79863443, done: two of the four
recovered pilot injections stay at p <= 0.01 with unmodified slides). Blocks B and G without the requirement
finished the same day: 440 of 1675 injections found at p <= 0.01 with the removal, 407 without it;
reach 0.84 of an all-sky search at SNR 8.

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
polarisation free and `--coinc-threshold 0` (`runs_a/<site>/inj_*_free_coinc0_*`), with the 100 off-source
trials of their 5 sites searched the same way. 8 have their loudest candidate at the merger, with a
statistic of 7.7 to 11.3, above every off-source trial of their site: found. The loudest trial of a site
is 6.5 to 7.8 without the requirement and 6.4 to 7.8 with it; the median trial is 5.5 to 5.8 without it
(with it half of the trials or more have no candidate at all). With the requirement 4 of the 9 left no
candidate and the others one of 4.6 to 6.6. s12 i02 stays missed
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
- Injection by injection (2026-12-04, `runs_a/results.json`): the circular search finds 7 that the free
  one misses and misses 1 that it finds; 106 are found by both, 86 by neither. The 107 and 113 are the same
  injections and are not two independent fractions: on the 8 that differ, an exact sign test (McNemar)
  gives p = 0.07. The gain of 6 is not established at 5 %.
- Loudest off-source trial: free, median 6.62 (6.20 to 7.84); circular, 6.24 (5.53 to 7.48); distance,
  5.33 (2.05 to 6.95).

### One detector alone (2026-12-07): the window of seconds with a single detector observing

The same 240 injections, sites and windows of 6 s, searched with H1 alone and with L1 alone
(`--single-detector --no-gate-veto`, `a1_job.sh`, `a1_jobs.sub`, `a_single.py`; cluster 79878315, 1120
jobs, 154 core-hours; `results/a_single_report.md`, `runs_single_20261207/a/` on CIT). Each detector has
its own 100 off-source trials per site, searched with that detector alone. With one detector the
polarisation changes nothing (free and circular are the same statistic): two configurations, no prior, and
the distance and inclination prior. No gate fell in any of the data read, so keeping the candidates inside
a gate is not tested here.

| Optimal SNR in the detector searched | H1, no prior | H1, distance | L1, no prior | L1, distance |
|---|---|---|---|---|
| 0 to 5 | 5/149 | 4/149 | 1/88 | 1/88 |
| 5 to 6 | 9/27 | 9/27 | 9/34 | 9/34 |
| 6 to 7 | 10/17 | 10/17 | 22/31 | 22/31 |
| 7 to 8 | 5/5 | 5/5 | 20/26 | 21/26 |
| 8 and above | 2/2 | 2/2 | 20/21 | 20/21 |
| all | 31/200 | 30/200 | 72/200 | 73/200 |

| Optimal network SNR | three detectors, no prior | H1 alone | L1 alone | H1 or L1 alone |
|---|---|---|---|---|
| 0 to 6 | 8/59 | 1/59 | 2/59 | 3/59 |
| 6 to 7 | 12/29 | 1/29 | 5/29 | 6/29 |
| 7 to 8 | 19/35 | 3/35 | 11/35 | 12/35 |
| 8 to 9 | 21/25 | 6/25 | 15/25 | 17/25 |
| 9 to 10 | 26/30 | 9/30 | 21/30 | 25/30 |
| 10 to 12 | 21/22 | 11/22 | 18/22 | 20/22 |
| all | 107/200 | 31/200 | 72/200 | 83/200 |

- **One detector alone finds a signal from an SNR of about 6 to 7 in that detector**: more than half at 6
  to 7 (32 of 48), 47 of 54 above 7. Its loudest off-source trial is 6.1 (H1) and 6.3 (L1) at the median of the
  sites (5.8 to 6.8), no louder than that of the three detectors together (6.6): in a window of 6 s
  the background of one detector is that of Gaussian noise.
- With the signal shared between three detectors, one alone finds fewer: L1, the most sensitive, 72 of
  200 for 107 with the three; H1 31. That is the loss of SNR, not of method.
- **19 injections are found by one detector alone and not by the three together** (all by L1, with H1 at
  2.3 to 5.3): the two-detector requirement of the network search, the 9 loud misses of block A among
  them. Found by the network or by one detector alone: 126 of 200 for 107 (132 for 114 counting every
  prior configuration of the network). Each search has its own p-value (at most 1/101): three searches
  are three tries, not corrected here.
- **The distance prior brings nothing with one detector either**: 30 and 73 for 31 and 72. It lowers the
  background (5.3 and 5.7 for 6.1 and 6.3) and the candidates with it, as in the network search. In
  synthetic noise it had separated a near source from noise (11.4 against 1.2 at 120 Mpc); for these
  injections, weak by construction, the prior allows the SNR that noise gives.
- Controls outside the inclination prior: H1 18 of 40, L1 32 of 40.
- Not tested: a loud glitch in the window (none here), a longer window, Virgo alone.

## Limit of detectability in a window of seconds (2026-12-07)

The case of a GRB or a neutrino: the merger time is known to seconds. Where does each detector alone,
each pair and the three together stop finding a binary neutron star? (`s_limit.py`, `s_job.sh`,
`s_jobs.sub`; cluster 79878367, 1820 jobs, about 1500 core-hours, a background job 2 h at the median on
4 cores; `results/s_limit_report.md`, `runs_limit/` on CIT.)

- Data: public O4b, 20 sites (a time with H1, L1 and V1 analysable, a random sky position), window of
  [-5, +1] s.
- 7 configurations: H1, L1, V1, H1L1, H1V1, L1V1, H1L1V1. 12 injections per site and configuration, 1680
  in all, each with an optimal SNR *in the detectors searched* uniform in 4 to 10; component masses 1.1
  to 2.3, half within 30° of the axis, half isotropic.
- Search: no EM prior, chirp mass 0.95 to 2.05 (3440 templates), coherent, free polarisation, no
  two-detector requirement, candidates inside a gate kept; 100 off-source trials per site and
  configuration, searched the same way.
- Found: the loudest candidate within 0.1 s of the merger and above every off-source trial (false-alarm
  probability below 1/101), or with one louder trial allowed (at most 2/101).

| Detectors | found, none louder | found, at most one louder | SNR at which half are found: none louder (90 % interval) | at most one louder | distance found by half, 1.4 + 1.4 face-on: none louder (Mpc) | at most one louder (Mpc) | distance of an optimal SNR of 8 (Mpc) |
|---|---|---|---|---|---|---|---|
| H1 | 95/240 | 126/240 | 7.6 (7.3 to 7.9) | 6.8 | 224 | 249 | 213 |
| L1 | 105/240 | 119/240 | 7.2 (6.9 to 7.4) | 6.8 | 204 | 216 | 183 |
| V1 | 114/240 | 128/240 | 7.1 (6.9 to 7.3) | 6.8 | 85 | 89 | 75 |
| H1L1 | 79/240 | 103/240 | 8.1 (7.8 to 8.3) | 7.3 | 272 | 298 | 274 |
| H1V1 | 88/240 | 108/240 | 7.8 (7.6 to 8.1) | 7.3 | 229 | 247 | 225 |
| L1V1 | 103/240 | 112/240 | 7.6 (7.4 to 7.8) | 7.4 | 222 | 228 | 211 |
| H1L1V1 | 86/240 | 113/240 | 7.8 (7.6 to 8.0) | 7.1 | 293 | 323 | 287 |

The distances are medians over the 20 sites; from one site to another they vary by a factor of 3 to 4
(H1L1V1: 189 to 491 Mpc).

- **The limit is an optimal SNR of 7 to 8 in the detectors searched, whatever their number**: 7.1 to 7.6
  with one detector, 7.6 to 8.1 with two, 7.8 with three. As a distance it is that of an optimal SNR of 8,
  within 12 % (ratio 0.99 to 1.12).
- **A second or third detector raises the SNR needed and still reaches farther.** The loudest off-source
  trial is 6.8 to 7.0 with one detector, 7.4 to 7.5 with two, 7.6 with three (medians): the coherent
  combination has more noise to pick from. The distance grows all the same: 293 Mpc with the three for
  224 with H1, the best alone; 272 with H1L1.
- **The background is higher than in block A** (6.1 to 6.3 with one detector there, 6.8 to 7.0 here): the
  window is the same, the bank is not (chirp mass 1.205 to 1.235 there, 0.95 to 2.05 and 3440 templates
  here). That difference, about 0.7 in SNR, is what a chirp-mass prior could give back: to measure
  with the same injections.
- **One glitch among the 100 trials hides every signal of its site.** 5 of the 20 sites have one trial
  far above the others in H1 or L1 (H1: 11.1, 17.2 and 26.9; L1: 13.9; H1L1 at another site: 8.6), none
  in Virgo (largest 7.9); the other 99 trials of these sites are as elsewhere (7.1 at most). That is 4
  loud trials in 4000 of H1 and L1, one per hundred minutes of data. With the criterion "none louder"
  such a site finds nothing below the glitch (H1: 95 of 204 at the 17 other sites, and 0 of 36 at
  these three). With one louder trial allowed, 809 of 1680 are found for 670, and the limit goes down
  to 6.8 (one detector), 7.3 to 7.4 (two), 7.1 (three), partly because the threshold becomes the second
  loudest trial at every site. The on-source windows had no such glitch. To decide: the criterion (a
  false-alarm probability of 2/101, or more trials), or trials with a glitch set aside when the
  on-source window has none (the candidates inside a gate are kept, so nothing removes them now).
- Above an optimal SNR of 8: 518 of 557 found with one louder trial allowed. The 39 missed have a
  statistic of 6.0 to 7.8, that is 1 to 2.7 below their optimal SNR: 28 are at the merger time and
  below the background, 11 have a louder noise candidate elsewhere in the window. No sign of a fault
  of the search.
- Unequal masses are found a little less often (the bank has one mass ratio): above an optimal SNR of 7
  and outside the sites with a glitch, 370 of 442 (84 %) below a mass ratio of 1.3, 212 of 278 (76 %)
  above. To confirm.
- Viewing angle and total mass change nothing at a given optimal SNR (on the axis 328 of 840, others 342
  of 840), as expected without an inclination prior.
- Gates: three sites have a gate of Virgo in the data read (144 injections); they are found as often as
  the others (58 of 72 above an optimal SNR of 7, for 531 of 761 without a gate).

### With the inclination prior of a GRB (2026-12-11)

The run above takes from the GRB its time and a position, not what it says of the inclination: a GRB
is seen near the axis of the binary. The same sites and injections searched with circular polarisation
instead of free (`s_limit.py grb`, `s_job.sh ... circular`; clusters 79901544 and 79901546, 1040 jobs,
about 1300 core-hours; `results/s_limit_grb_report.md`, `runs_limit_grb/` on CIT). The four
configurations of two detectors or more (960 injections): with one detector the polarisation changes
nothing. Each configuration has its own 100 off-source trials per site, searched with circular
polarisation. The comparison is injection by injection, by the viewing angle from the nearer pole
(the half drawn isotropic has injections in every class).

| Viewing angle | n | free, none louder | circular | gained | lost | p (sign test) | free, at most one louder | circular | gained | lost | p |
|---|---|---|---|---|---|---|---|---|---|---|---|
| below 30° | 547 | 201 | 236 | 35 | 0 | 6e-11 | 251 | 278 | 28 | 1 | 1e-07 |
| 30° to 60° | 185 | 67 | 77 | 10 | 0 | 0.002 | 81 | 92 | 11 | 0 | 0.001 |
| above 60° | 228 | 88 | 89 | 8 | 7 | 1 | 104 | 111 | 12 | 5 | 0.14 |
| all | 960 | 356 | 402 | 53 | 7 | | 436 | 481 | 51 | 6 | |

| Detectors | found below 30°, free | circular | SNR at which half are found, free | circular | distance found by half, free (Mpc) | circular (Mpc) | loudest off-source trial, free (median) | circular |
|---|---|---|---|---|---|---|---|---|
| H1L1 | 45/138 | 55/138 | 8.1 | 7.8 | 272 | 282 | 7.50 | 7.05 |
| H1V1 | 47/133 | 51/133 | 7.8 | 7.7 | 229 | 233 | 7.45 | 7.17 |
| L1V1 | 56/136 | 71/136 | 7.6 | 7.1 | 222 | 237 | 7.36 | 6.87 |
| H1L1V1 | 53/140 | 59/140 | 7.8 | 7.6 | 293 | 304 | 7.59 | 7.06 |

(Criterion of the second table: no off-source trial louder.)

- **The inclination prior of a GRB finds more signals: 236 of 547 for 201 below 30°, 35 gained and none
  lost.** Up to 60° it gains as well (10 gained, none lost): the circular statistic keeps the SNR up to
  there. Above 60° it neither gains nor loses (8 and 7).
- **The gain is a lower background, not a louder signal.** The loudest off-source trial goes from 7.4
  to 7.6 down to 6.9 to 7.2 (medians over the sites), that of one detector alone (6.8 to 7.0); the
  statistic of a signal found at the merger time in both runs is 0.99 of what it was (median, below 60°;
  0.98 above).
- The SNR at which half are found goes down by 0.1 to 0.5 (L1V1 the most, H1V1 the least), the distance
  up by 2 to 7 %.
- More than in block A (113 of 200 for 107, p = 0.07), where the bank was narrow (chirp mass 1.205 to
  1.235) and the background already low.
- The glitches among the off-source trials are the same (sites s06, s11, s12, s14; up to 27.2): the
  polarisation does not remove a glitch of one detector.

### With a distance as well: a GRB with a host redshift (2026-12-11)

The 945 injections within 30° of the axis, in the seven configurations (the distance prior acts on one
detector too), searched with circular polarisation and the candidates ranked by the likelihood
marginalised over the EM priors (`--distance-prior`): viewing angle below 30°, and a distance interval
of ±10 % that holds the true distance, the bin of a logarithmic grid of factor 1.2 (`s_limit.py dist`,
`s_dist_jobs.sub`; clusters 79902563 and 79902573, 1522 jobs, about 7000 core-hours;
`results/s_limit_dist_report.md`, `runs_limit_dist/` on CIT). The statistic depends on the interval:
each site, configuration and bin in use has its own 100 off-source trials (577 backgrounds). Reference,
injection by injection: the run with circular polarisation for two detectors or more, the run without
prior for one detector (the polarisation changes nothing there).

| Detectors | n | reference, none louder | with distance | gained | lost | reference, at most one louder | with distance | gained | lost |
|---|---|---|---|---|---|---|---|---|---|
| H1 | 133 | 47 | 50 | 3 | 0 | 65 | 68 | 3 | 0 |
| L1 | 133 | 62 | 62 | 1 | 1 | 67 | 67 | 1 | 1 |
| V1 | 132 | 58 | 60 | 2 | 0 | 67 | 70 | 3 | 0 |
| H1L1 | 138 | 55 | 55 | 0 | 0 | 67 | 69 | 2 | 0 |
| H1V1 | 133 | 51 | 54 | 3 | 0 | 65 | 73 | 8 | 0 |
| L1V1 | 136 | 71 | 68 | 0 | 3 | 75 | 77 | 2 | 0 |
| H1L1V1 | 140 | 59 | 59 | 2 | 2 | 71 | 76 | 5 | 0 |
| all | 945 | 403 | 408 | 11 | 6 | 477 | 500 | 24 | 1 |

- **The distance brings little, and whether it brings anything depends on the criterion.** With no
  off-source trial louder: 408 of 945 for 403, 11 gained and 6 lost (sign test p = 0.33), nothing. With
  one louder trial allowed: 500 for 477, 24 gained and 1 lost (p = 1.5e-06), a gain of 5 %.
- **Background and signal go down together.** The loudest off-source trial goes from 6.95 to 6.28
  (median; 0.90), the statistic of a signal found at the merger time in both runs to 0.94 of what it was
  (median of 611): the net is some 3 % in SNR. The injections are at the limit by construction, where the
  prior allows the amplitude that noise gives, as in block A (113 of 200 with and without the distance).
- The SNR at which half are found does not move beyond its uncertainty (H1L1V1 7.5 for 7.6, H1L1 7.6 for
  7.8, L1 7.0 for 7.2, V1 7.3 for 7.1; the reference values are over all its injections, not only those
  below 30°).
- With "no trial louder" the threshold of a site is the largest of 100 trials, a new draw for each
  distance bin: 11 gained and 6 lost is what that scatter gives. The second largest is steadier, and
  shows the small gain.
- The glitches among the off-source trials stay (up to 22.1): a distance does not remove a glitch.
- Cost: five times that of the run with the polarisation alone, for the backgrounds by distance bin.

**The three runs together** (injections below 30°, two detectors or more, 547; no trial louder / at most
one louder): without prior 201 / 251; with the inclination of the GRB 236 / 278; with its distance as
well 236 / 295. One detector alone (398): without prior 167 / 199; with the distance 172 / 205.

### With a position known to degrees: a Fermi-GBM GRB (2026-12-14)

The three runs above search at the true position. A GRB seen by Fermi GBM alone has a position known to
degrees. Here the search is centred on a position displaced from the true one (one draw per site, 68 %
within 7°: from 2.2° to 15.2°) and covers a radius of 15° around it (`--sky-radius 15`): every position
in the radius whose arrival-time differences between the detectors differ by one sample (2048 Hz), each
with its own antenna patterns, the loudest kept, for the off-source trials as for the window. Circular
polarisation as in the GRB run, the same 960 injections and 20 sites, the four configurations of two
detectors or more (`runs_limit_gbm/` on CIT, `results/s_limit_gbm_report.md`).

| | no prior, true position | GRB inclination, true position | GRB inclination, GBM position |
|---|---|---|---|
| found, no trial louder (of 960) | 356 | 402 | 373 |
| found, at most one louder | 436 | 481 | 446 |
| below 30°, no trial louder (of 547) | 201 | 236 | 216 |
| below 30°, at most one louder | 251 | 278 | 262 |
| loudest off-source trial (median) | 7.45 | 6.99 | 7.35 |

- **The position error costs most of what the inclination gave.** Below 30°, against the run at the true
  position: 216 for 236, 1 gained and 21 lost (sign test p = 1.1e-05); with one louder trial allowed 262
  for 278, 2 gained and 18 lost (p = 0.0004). Some 40 % of the gain of the inclination prior is left.
- **By the background, not by the signal.** The loudest off-source trial goes from 6.99 to 7.35 (median),
  the largest of more positions; the statistic of a signal at the merger time in both runs is 1.012 of
  what it was (median of 585): the signal is recovered in full, away from the centre of the search.
- **More with three detectors.** Positions searched (median over the sites, smallest and largest): H1L1 11
  (8 to 11), L1V1 25 (11 to 29), H1V1 28 (6 to 30), H1L1V1 192 (37 to 253). Loudest trial: H1L1V1 7.05 to
  7.47, H1L1 7.05 to 7.37, L1V1 6.87 to 7.15, H1V1 7.17 to 7.31. The SNR at which half are found: H1L1 7.9,
  H1V1 7.7, L1V1 7.4, H1L1V1 7.8.
- **The size of the displacement does not show.** Found (no trial louder), true position then GBM
  position, by displacement of the centre: below 5° (5 sites) 127 and 115; 5° to 8° (7 sites) 105 and 99;
  8° to 10° (7 sites) 147 and 141; the site at 15.2°, outside the radius by 0.2°, 23 and 18 of 48. What
  costs is the number of positions searched, the same wherever the source is in the radius.
- The position of the loudest candidate, for the injections found: at 3.6° from the true position with
  three detectors (median), 4.8° with H1L1, 6.4° and 7.1° with L1V1 and H1V1; nearer than the centre of
  the search for 305 of 446. Two detectors give a ring, not a point.
- Cost: 1414 core-hours for 1275 at the true position; the three-detector backgrounds take up to 7 hours.
- Not run: the same position error without the inclination prior, and a larger error (a radius of 15°
  holds more than 99 % of an error of 7° at 68 %; many GBM positions are worse).

### Without the merger time: the same injections with time slides (2026-12-15)

What does the time to seconds buy? The same 960 injections (two detectors or more, no prior) searched as
in the case of hours: a sub-segment of 1024 s around the merger, 200 time slides, no off-source trial,
candidates inside a gate rejected; the rest as in the window of seconds (same templates, free
polarisation, no two-detector requirement). Found: the loudest candidate of the sub-segment within 0.1 s
of the merger and a p-value from the slides of at most 0.01, that is at most one slide of 200 as loud
(`s_limit.py slides`, `runs_limit_slides/` on CIT, 1533 core-hours, `results/s_limit_slides_report.md`).

| Detectors | seconds, no trial louder | seconds, at most one louder | 1024 s, its own slides | 1024 s, slides of the noise alone | half found: seconds | its own slides | noise alone |
|---|---|---|---|---|---|---|---|
| H1L1 | 79 | 103 | 69 | 79 | 8.1 | 8.3 | 8.0 |
| H1V1 | 88 | 108 | 48 | 89 | 7.8 | 9.3 | 7.8 |
| L1V1 | 103 | 112 | 54 | 92 | 7.6 | 9.1 | 7.9 |
| H1L1V1 | 86 | 113 | 75 | 75 | 7.8 | 8.1 | 8.1 |
| all (960) | 356 | 436 | 246 | 335 | 7.8 | 8.7 | 7.9 |

- **As the search is, a third fewer: 246 for 356** (141 found in seconds and not here, 31 the reverse),
  and half as many with a pair that has Virgo (H1V1 48 for 88, L1V1 54 for 103).
- **Most of that loss is the signal in its own slides, not the length.** Without the two-detector
  requirement a signal loud in one detector is as loud in every slide: the second loudest slide of an
  injection at its merger time is 8.66 for H1V1 (median) where the noise gives 7.77. The search removes a
  candidate from its slides only when a second detector sees it: 3 of 109 for H1V1, 2 of 115 for L1V1, 26
  of 102 for H1L1, and the count does not change (246). This is what block G showed for one-detector
  glitches, here for signals.
- **Against the slides of the noise alone the length costs little in number: 335.** Slides of the noise:
  those of the weakest injection of the same site and configuration (SNR 4.0 to 6.4). 335 is below the 356
  of "no trial louder" and well below the 436 of "at most one louder", the criterion nearest in kind (one
  louder allowed, here of 200). Of the 356, 296 are found by both, 60 in seconds alone, 39 here alone:
  the sites where one glitch among 100 off-source trials hides every signal are found with the slides.
- **The threshold goes up by 0.4**: 7.45 in 6 s (loudest of 100 trials, median), 7.88 in 1024 s (second
  loudest of 200 slides; 7.82 for the noise alone), some 5 % in distance. Smaller than the 170 times more
  time would suggest: the tail of the background is steep.
- **The loudest candidate is no longer the signal**: at the merger time for 435 of 960, for 593 in 6 s. The
  others have a noise candidate elsewhere in the 1024 s, of 7.2 to 7.4 (median by configuration). The statistic of a
  signal is the same (0.995, 434).
- 1024 s is one sub-segment. A window of hours has many: block B gives 8.4 to 8.5 for p <= 0.01
  whatever the length, against 7.9 here.
- To settle for the case of hours: the two-detector requirement in the slides only, or the slides of a
  sub-segment taken from its neighbours, so that a signal seen by one detector can be significant.

Not done: a source nearer than the limit, where a distance prior separates it
from noise; BH-NS.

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
- **The 4 runs without EM prior are right with the multibanded likelihood**: none ends on a bound of the
  distance, and each log Bayes factor is below the maximum of the exact likelihood.

  | Injection | SNR | True distance (Mpc) | Multibanded | Relative binning, +/- 0.3 % | Sampling time |
  |---|---|---|---|---|---|
  | s06_i01 | 10.0 | 163 | 186 (106 to 268) | 42 (41 to 45) | 1.8 h |
  | s14_i00 | 10.3 | 142 | 145 (87 to 193) | 145 (88 to 191) | 1.2 h |
  | s02_i07 | 5.8 | 206 | 241 (125 to 969) | 59 (57 to 69) | 3.0 h |
  | s15_i09 | 5.6 | 347 | 212 (128 to 301) | 102 (100 to 108) | 1.6 h |

  The chirp mass is right in the four (1.22358 (1.22310 to 1.22402) for a true 1.22361 in s06_i01). The
  truth is inside the 90 % interval of the distance in 3 of 4; in s15_i09, the weakest, it is above it.
  1.8e6 to 5.8e6 likelihood calls a run, about a tenth of those of the relative-binning runs. The run of
  s06_i01 with the EM intervals subsequently finished: distance 159 (148–164) Mpc, no distance-bound
  flag, log Bayes factor 13.8 below the exact maximum 32.5; chirp mass 1.22355 (1.22315–1.22407),
  2208 samples, 4.0e6 likelihood calls and 4:29:15 sampling time. Its viewing angle is 26 (14–30) degrees,
  which does not include the true 10 degrees; the prior/coverage interpretation remains to be checked.

## Block B: long windows

### Significance audit, 2026-12-04

The statements below that the window p-value is "calibrated" should be read as consistency checks,
not validation of the 1 % tail. The audit is reproducible with `paper/b_significance.py` on CIT;
its reports are [the original search](results/b_significance_original.md) and
[the search without the coincidence requirement](results/b_significance_c0.md).

- The initial audit found no hierarchically removed candidate in the 4892 eligible sub-segments of
  the 28 original noise windows, or the seven completed windows without the coincidence requirement.
  Consequently, excluding versus including these candidates did not change those noise results.
  However, all four recovered G pilot injections had their candidates removed from their slides.
  Older results do not save the pre-removal background, so they cannot settle this comparison.
- The existing leave-one-out normalization excludes zero lag from every slide's denominator.
  At equal precision this makes its p-value conservative relative to a fully symmetric statistic.
  `window_significance.py` includes all 201 realizations and treats each identically; zero lag is
  rounded to three decimals, like the stored slides, to avoid asymmetric handling of ties.
  This repairs the algebra; exchangeability of actual time slides remains to be demonstrated.
- On 10000 independent synthetic windows (seed 20261204), the symmetric statistic gave 89 with
  p <= 0.01 (95 % interval 0.0072–0.0109) and 500 with p <= 0.05. The legacy statistic gave a larger
  p-value in 1150 cases and a smaller one in none. This is a calculation check, not additional
  independent detector data.
- On the 28 original noise windows, both statistics give one window at p <= 0.01. The exact
  binomial 95 % interval on that fraction is 0.0009–0.1835, assuming independent windows: far too
  wide to validate a 1 % false-positive rate. Shared pools make the pooled/combined window counts
  dependent, so the audit does not give binomial intervals for those methods.
- `g_reach.py collect` now waits for all planned B result files before judging an injection in that
  window. The existing coverage rule is retained: only sub-segments with 200 slides enter the window
  statistic. Explicit missing-detector intervals and short segments are coverage exclusions; missing
  job outputs are not. Legacy reports are marked provisional.
- Coherent search outputs now retain `background_unremoved` when hierarchical removal occurs,
  without changing candidate selection or the existing masked background. Deployed on CIT after
  nine targeted checks passed there. Jobs already running have their older transferred copy.
  Four pilot reruns, cluster **79863443**, use an isolated copy and write to
  `runs_significance_20261204/g/`; the ongoing B/G campaigns continue. No campaign is cancelled.
- **Result of the four reruns** (collector 79863446, finished 2026-12-04 15:07 UTC,
  [report](results/b_significance_after_pilot.md), `runs_significance_20261204/audit_after_pilot/`).
  All four reproduce the candidate time, the statistic and the masked slides of the pilot. With the
  slides as they are before the removal, the injection is in its own background: the loudest slide
  goes from 7.6-8.0 to 18.9-41.8, and the p-value of the window leaves its floor for three of the
  four.

  | Injection | Detectors (optimal SNR) | Loudest slide, masked / unmodified | p, candidate removed | p, unmodified slides |
  |---|---|---|---|---|
  | w22_g016 | H1 32.9, L1 13.1, V1 8.8 | 8.0 / 31.9 | 0.00498 | 0.00498 |
  | w27_g058 | H1 44.2, L1 21.4 | 7.7 / 41.8 | 0.00498 | 0.00995 |
  | w19_g031 | H1 20.1, V1 7.8 | 7.6 / 19.1 | 0.00498 | 0.01493 |
  | w01_g043 | L1 19.3, H1 7.7 | 7.7 / 18.9 | 0.00498 | 0.05473 |

  At p <= 0.01 the pilot counts 4 found with the removal and 2 without it (3 at 0.05). The "found"
  of block G therefore depends on the removal for a loud signal in two detectors, and the two worst
  cases are those with the weakest second detector (7.7 and 7.8). The removal is the usual practice
  for a real signal, but the noise windows cannot test it: none of their 4892 sub-segments had a
  removed candidate, so the calibration of the p-value says nothing about windows where it acts.
  The full campaign (79863406) kept the unmodified slides in 1666 of its 1675 outputs (the 8 of
  the pilot and w00_g000 ran with the older copy): both p-values can be given for it.
- **The full campaign** (2026-12-04 22:55 UTC: blocks B and G without the requirement are finished,
  28 windows, 1675 injections; [audit](results/b_significance_final.md),
  `runs_significance_20261204/audit_final/`; reports of the blocks in
  [b_report_c0.md](results/b_report_c0.md) and [g_report_c0.md](results/g_report_c0.md)).
  w00_g000, removed and without its unmodified slides, was run again (79863651) and reproduces its
  result. 391 of the 1675 had their candidate removed from their slides.

  | | p <= 0.01 | p <= 0.05 |
  |---|---|---|
  | Found, candidate removed from its slides | 440 | 464 |
  | Found, unmodified slides | 407 | 446 |
  | Lost without the removal | 33 | 18 |

  None is gained. The 33 lost at 0.01 are loud (statistic 14.8 to 42.8): their loudest unmodified
  slide is 0.94 to 1.00 of the candidate, one detector carrying nearly all the signal; 27 keep the
  candidate at the merger with a p-value of 0.015 or more, in 6 the window is won elsewhere. Of the
  391 removed, 358 stay found: where the loudest slide is below 0.94 of the candidate the removal
  does not matter. 49 are found without any removal. The 28 noise windows: none at p <= 0.01
  (95 % interval 0 to 0.12), 3 at 0.05, 4 at 0.1, 15 at 0.5, the same with both statistics (no
  removed candidate in noise).
- **Reach, with the removal** (`g_report_c0.md`; `g_reach.py collect` does not use the unmodified
  slides yet): 0.84 (0.78 to 0.89) of that of an all-sky search at SNR 8 for p <= 0.01, 0.94 (0.88 to
  1.01) of that of a significant alert; 0.86 and 0.98 at 0.05; with the two p-values 0.82 and 0.93.
  Without EM priors and in windows of days the targeted search does not reach farther than the
  all-sky convention. By the second detector: 0.79 found at 0.05 where it is at 4 or more (578
  injections), 0.01 where it is below (1097, of which an all-sky search at SNR 8 counts 0.18). The
  reach with unmodified slides is not computed; it can only be lower (33 found fewer of 440).

Audit commands on CIT, from `~/raven_kn_paper`:

```sh
python paper/b_significance.py --b runs_b_c0 --g runs_g_c0 --reruns runs_significance_20261204/g --out runs_significance_20261204/audit_c0
python paper/b_significance.py --b runs_b --out runs_significance_20261204/audit_original --trials 0
```

References for the remaining assumptions: [Hemerik & Goeman](https://arxiv.org/abs/1411.7565)
on exact randomization tests and [Was et al.](https://arxiv.org/abs/0906.2120) on saturation of
time-slide background accuracy when the same detector data are reused.

### Campaign description and earlier results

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

### With and without the two-detector requirement (2026-12-04)

7 windows searched again with `--coinc-threshold 0` (w01, w13, w17, w19, w21, w22, w27: two of 35 h, four
of 83 h, one of 130 h; `runs_b_c0/`, `python paper/b_long.py compare --out runs_b --other runs_b_c0`):
982 sub-segments searched in both runs, 791 with two detectors and 191 with three; one chunk of 301 not
ended when this was written.

| | With the requirement | Without |
|---|---|---|
| Loudest candidate of a sub-segment, median (90th percentile, largest) | 7.04 (7.42, 14.68) | 7.18 (7.51, 16.41) |
| Loudest of its 200 slides | 7.84 (8.16, 16.32) | 7.87 (8.18, 16.60) |
| Statistic needed for p <= 0.01, median of a window | 8.3 to 8.6 | 8.3 to 8.5 |
| Sub-segments with a candidate at 8 or more, at 10 or more | 15, 5 | 21, 6 |
| p-value of a sub-segment at most 0.005, 0.05, 0.5 | 0.0041, 0.055, 0.514 | 0.0020, 0.058, 0.502 |
| p-value of the 7 windows from their slides | 0.39 to 0.72 | 0.38 to 0.78 |

- **The requirement costs nothing to drop in noise**: the loudest candidates rise by 0.1, the slides by
  0.03, the statistic a signal needs is the same, the p-value of a sub-segment stays calibrated, no window
  becomes significant. The loudest candidate of a sub-segment is the same in the two runs in 0.41 of them.
- Cost: 960 core-hours without for 847 with, over the 7 windows; window by window it goes either way
  (195 for 283, 167 for 101), the load of the nodes more than the search.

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

876 objects classified "Kilonova candidate" by Fink, 2020 to 2026; 874 read. The test is replayed at each
alert epoch. Run twice: 2026-11-30 (`results/d_report_first.md`, 852 read) and 2026-12-04
(`results/d_report.md`), the second with the light curve judged alone and three control samples.

- The 24 objects not read in the first run: Fink's `/api/v1/objects` answers HTTP 500 for 23 of them, at
  each try and whatever is asked, and answered 502 once for the last. A failed request is now tried again,
  then the alerts are read from ALeRCE (the same ZTF alerts) with the scores of the alerts Fink lists under
  the class: 22 recovered, 2 have no usable detection in ALeRCE. Only the totals change (231 with a
  distance for 224, 176 within 500 Mpc for 172); the 852 read twice give the same result.
- 133 pass: 129 by the classifier score, 4 by the light curve.
- 21 pass and lie within 500 Mpc: 3.0 per year. 13 are supernovae in TNS today (5 SN II, 3 SN Ia, one each
  of IIb, Ib-Ca-rich, Ia-91bg-like, Ia-91T-like, "SN, SN II"), 8 are not classified. The first report said
  17 not classified: the type Fink writes on an alert is the one known when the alert came; the types are
  now also read from Fink's TNS resolver.
- Age at the pass: median 0.07 d from the first detection (at the first alert).
- A host redshift was found for 231 objects only, which limits the "within reach" count.

**The light curve alone** (the test without the classifier score), its conditions one by one, on the
archive, on three control samples through the same code and on the simulated kilonovae:

| | Fink kilonova candidates | Supernovae classified in TNS | Fink supernova candidates, March 2025 | Alerts without a class, 2.4 h | Simulated kilonovae |
|---|---|---|---|---|---|
| Objects | 874 | 945 | 3109 | 687 | 86 |
| Two epochs | 715 | 930 | 1486 | 156 | 83 |
| Fast evolution (0.3 mag/d, 3 sigma, first 4 days) | 124 | 2 | 3 | 0 | 68 |
| Fast, with a distance | 14 | 2 | 0 | 0 | 68 |
| Pass: light curve | 4 | 1 | 0 | 0 | 64 |
| Pass: score | 129 | 3 | 4 | 0 | - |

- On the archive the light curve passes 4 objects in 7 years, 0.6 per year, all within reach (10 to 90
  Mpc), at 1.0 to 4.0 d (median 2.1). Two are supernovae: SN 2022nwx (Ib-Ca-rich, 79 Mpc, M = -15.3, fading
  0.40 mag/d) and SN 2023zzk (SN II, 90 Mpc, M = -15.6, fading 0.78 mag/d). Two have no TNS entry
  (ZTF20acowast at 26 Mpc, ZTF21aagnbev at 10 Mpc): not known what they are.
- The distance does most of the rejection: 124 objects evolve fast, 14 of them have a host redshift, and of
  these 8 are too bright, 2 too faint, 4 pass. An object without a catalogued host cannot pass.
- Fink's kilonova candidates are where the fast faders are: 14 % of them, against 0.2 % of the classified
  supernovae (2 of 945, 13 types, objects first seen in the year of their classification) and 0.1 % of the
  supernova candidates (3 of 3109, every new object of March 2025). The archive is close to the worst case
  for the light-curve test, not a random sample.
- Of 945 classified supernovae one passes, SN 2022nwx again, one of the 3 Ca-rich; a SN IIb fades fast but
  is too bright (M = -19.1). None of 149 SN Ia or 208 SN II and IIP passes.
- Of the 3109 supernova candidates none passes by the light curve (fewer than 3 per month at 95 %); 4 pass
  by the score, 3 of them already in the archive. The 687 new objects without a class (2.4 hours of
  alerts) have no fast evolution.
- Simulated kilonovae: 64 of 86 pass (ZTF 23/29, mixed 24/30, Rubin 17/27; median age at the pass 1.0, 1.3
  and 3.0 d). Of the 22 others, 3 have one epoch, 15 no significant fast evolution, 4 are brighter than
  -17.5. All have a distance, by construction.

What this does not give: the rate of the light-curve test on the whole stream. One month of supernova
candidates bounds it below 36 per year; a year of them is about 37000 objects (5 hours of requests), and
the alerts without a class are about a million new objects a year, out of reach of Fink's API. Nor the
efficiency on real kilonovae: 64 of 86 times the fraction of them with a catalogued host redshift, not
measured. Seen in passing: about half of the TNS supernovae in Fink carry an older ZTF name with
detections years earlier, and the test counts its 4 days from the first detection ever, so for those the
supernova itself is never tested (the controls leave them out, `--new-only`).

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
- In their windows searched without the requirement (`runs_g_c0/results.json`): the 4 found keep a
  p-value of the window of 1/201; the 4 others are not found, the two loud ones included (p of the window
  0.37 and 0.38, given by another sub-segment).
- Ranked among the loudest candidates of the other sub-segments of its own window, 48.8 and 31.7 are
  above all 154 of w13 (loudest 12.5). **That is not a p-value of the window**: it uses the knowledge of
  where the signal was put. In a search the loudest sub-segment of a window is always the first of its
  own window; the background has to come from outside it.
- **The second p-value, as built** (`b_long.window_pool`, in `collect` of `b_long.py` and `g_reach.py`):
  the loudest candidate of the window against the loudest candidates of the sub-segments of the other
  windows of the block, searched the same way (for an event: data before its window). With k of the M as
  loud, a window of N sub-segments has p = 1 - (1 - (k + 1) / (M + 1))^N, at best about N / M: the length
  searched over the length of the background. Then the smaller of the two p-values, doubled.
- On the 7 windows (982 sub-segments, so 700 to 900 as background of each): the p-value from the other
  windows is 0.24 to 0.99 on noise (median 0.53, none below 0.1), its smallest possible value 0.06 to
  0.34. The two loud signals reach that smallest value, 0.17 for w13, and no more. With the 28 windows
  (about 4900 sub-segments) it will be about 0.02 at 35 h, 0.04 at 83 h and 0.06 at 130 h, twice that
  after the doubling: a signal of one detector, however loud, can pass 0.05 in a window of 35 h only, and
  0.01 in none. All of O4b with two detectors (114 days) would bring 0.02 at 83 h. The limit is the
  length of the window over the data that exist, not the rule.
- The doubling costs the signals of two detectors nothing at 0.01 as long as they are above all their
  slides (2 / 201): the 4 found stay found, at p = 0.010.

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

### One detector alone (2026-12-07)

The same search with a single detector (`--single-detector`, new: a sub-segment with one detector was
not searched before; `h1_job.sh`, `h1_jobs.sub`, cluster 79878267, `results/runs_h/gw170817_{H1,L1,V1}_*`).
No slide exists with one detector; the p-value is that of 100 off-source trials of 6 s searched with the
same detector alone.

| Detector | Statistic | Loudest off-source trial (median) | p-value |
|---|---|---|---|
| H1 | 18.4 | 6.1 (5.1) | 1/101 |
| L1 | 23.0 | 6.1 (5.2) | 1/101 |
| V1 | 5.0, 1.1 s after the merger | 5.7 (4.9) | 0.43 |

- Either LIGO detector alone finds GW170817 at the same time and chirp mass (1.1977) as the network,
  three times above its loudest trial. L1 with its glitch gated 1.1 s before the merger: 23.0 for an SNR
  of 23.9.
- Virgo alone does not (its SNR is 3.4); its loudest candidate is noise.
- In a window of 6 s the background of one detector is no louder than that of the network (6.1 for 6.6
  with the three): 100 trials, 10 minutes of data. Not shown: the same over hours.
- A glitch gated on the merger itself: the search rejected candidates inside a gate (`gate_veto`); without
  it (`--no-gate-veto`, new) one detector keeps 0.81 to 0.86 of the statistic in synthetic noise
  (`TODO.md`, scope of the paper). Not tested on real data.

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
| `runs_b_c0/`, `runs_g_c0/` | blocks B and G without the two-detector requirement: first 7 windows (w01, w13, w17, w19, w21, w22, w27; 301 chunks) and the pilot, then the rest (`queue_rest.txt` in each); `compare.md` (the 7 windows with and without); logs in `logs/b_c0/`, `logs/g_c0/` |
| `runs_abis_exact/` | benchmark of the likelihoods, the runs with the multibanded one, `look.py`; a private copy of the package with `--pe-likelihood` |
| `runs_coinc_v2/` | `<scenario>/pairs.jsonl` (the pairs of `runs_coinc` with the searched fraction and, for a chance pair, the probability over the sky positions of passing each threshold), `<scenario>/report.md`; private copies of the script and the package |
| `runs_gate_v2/` (18 MB) | `archive/` (`objects.json`, `rows/`, `hosts/`, `tns/`, `objects/`, `sims.json`, `report.md`, `passers.json`, `passers_light_curve.json`) with `control_tns/`, `control_sn_candidate/`, `control_unknown/` under it; `code/` (the script as run, `gate_v2.sub`). The report again without the network: `python paper/d_gate.py run --out runs_gate_v2/archive --offline`, then `report` |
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

1. The search of blocks B and G, decided on 2026-12-04: without the two-detector requirement, with the
   two p-values (slides; other windows). Both finished on 2026-12-04 and are collected (significance
   audit above). To decide: whether "found" is defined with the candidate removed from its slides or
   with unmodified slides (440 or 407 of 1675 at 0.01), and `g_reach.py collect` to give the reach
   both ways.
2. What the second p-value can reach is set by the length of the background (above): to say in the
   paper that a signal of one detector is found as a candidate and cannot be made significant in a window
   of days, or to look for a model of the loud tail of one detector (an extrapolation: the first run of
   block B showed it cannot be trusted as it is).
3. The gap (computed 2026-12-04, below one merger a year): the fraction of the sky and of the year a
   survey covers at the cadence of the study and the fraction of kilonovae with a host redshift, both
   set to 1; the kilonova set as a population; what the paper claims with a gap of that size.
4. Block C: a calibrated distance term (the present one gains no true pair); which joint FAR the journal
   and the web service show, RAVEN's bound or the calibrated one.
5. Block A bis: all five multibanded validation runs have finished; the last EM run has no distance-bound
   pathology and a plausible Bayes factor, but its viewing-angle interval misses the truth (above).
   Check its EM prior/coverage, then the 60 runs of the block again with `--pe-likelihood multiband`
   (roughly 1 to 4.5 hours each on 8 cores; the package on CIT is to update first).
6. Block D: the rate of the light-curve test on the whole stream (a year of supernova candidates, 5 hours
   of requests; the alerts without a class need Fink's data transfer or a count in the listener); the
   fraction of kilonovae with a catalogued host redshift, without which none passes; what the two
   unclassified passers are (ZTF20acowast, ZTF21aagnbev).
7. Block A: a test in which the distance prior could matter (a wide inclination prior, or a comparison
   across sites or templates of different sensitivity). Block F (redshift prior): not started.
8. Block B: what is left of a giant glitch after the gating (2024-07-07, L1).
9. A survey of the literature on optical-triggered GW searches (`TODO.md`, not done).
