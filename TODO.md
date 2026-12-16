# Ongoing work (state on 2026-11-18)

Goal: use what the electromagnetic alerts give (inclination, distance, redshift) as priors that restrict
the targeted GW search and the parameter estimation of its candidate.

## Done and pushed

| Prior | What it does | Validated on GW170817 |
|---|---|---|
| Inclination | coherent statistic restricted to a circular polarisation (`--polarisation`, selected by the request when the viewing angle is below 60°) | yes, `docs/examples/gw170817-search.md` |
| Distance | candidates ranked by the likelihood marginalised over the EM distance and inclination (`--distance-prior`, opt-in) | yes, same page: statistic 29.79 against 30.07, no off-source candidate in 100 trials |
| Redshift | chirp-mass range of the request in the detector frame, source range times (1 + z) | unit tests only |
| Parameter estimation | Bilby on the loudest candidate, sky fixed, with or without the EM priors (`--pe em\|gw\|both`) | yes, same page: 39.6 (26.7–46.6) Mpc without the EM priors, 40.6 (32.1–46.9) Mpc with the intervals, 42.0 (39.7–44.2) Mpc with the samples |
| Joint samples | distance-inclination samples of the kilonova posterior instead of the intervals, in the distance-prior statistic and in the parameter estimation (file next to the request) | yes, same page: statistic 29.76, viewing angle 25° (15–33°) against 30° (8–49°) |

## Parameter estimation: what was wrong and how it was fixed

- First run (kept on CIT in `~/raven_kn_em_priors/first_run`): both distance posteriors on the lower prior
  bound and log Bayes factors (664, 13942) above what the SNR allows. Bilby's optimiser of the
  relative-binning reference point diverged.
- Fix in `raven_kn/targeted/pe.py`: `maximise()` finds the reference point with the exact likelihood
  (analytic over distance and phase, FFT over time) and Bilby's optimiser is off.
- Second run (2026-11-18, 3.6 h and 4.7 h): maximum-likelihood SNR 33.5, log Bayes factors 537.7 and
  532.5 below SNR²/2 = 562.6, `distance_at_prior_edge` null in both. Full test suite passes (132 tests).

## Next steps

1. Open points of the parameter estimation:
   - the reference point of `maximise()` is at 25 Mpc, viewing angle 59° and mass ratio 1.0, the inclined
     end of the degeneracy and the mass-ratio bound: not studied further;
   - the parameter estimation takes the two marginals of the samples, not their joint distribution:
     enough for GW170817 (distance from the host, inclination from the GRB), not checked for a kilonova
     fit where the two are correlated.
2. Open points of the distance prior:
   - the face-on distance estimate of GW170817 is 54 Mpc, at the upper edge of the 30–54 Mpc prior; check
     whether the estimate is biased high;
   - the sensitivity gain is not measured (empty background, p-value at its floor 1/101): needs
     injections of weak signals at the prior distance;
   - samples and intervals give the same result on GW170817 (29.76 and 29.79, empty background): the
     injections above are also what would tell them apart;
   - block A (2026-12-01): with a narrow distance bin and a viewing angle below 30°, the statistic ranks
     the candidates as the circular one does, and finds the same 113 of 200 injections; a gain, if any,
     needs a wide inclination prior or a comparison across sensitivities;
   - decide whether the distance prior becomes automatic when the distance comes from a spectroscopic
     redshift.
3. Sub-solar-mass O4c events: the polarisation runs are finished on CIT (`~/raven_kn_ssm_o4c`). Their
   results and the pipeline template values are not public and stay out of this repository.

## Runs for a publication (plan of 2026-11-30)

**Scope of the paper (decided 2026-12-07).** Only the GW search triggered by an EM counterpart (EM to
GW). That the package also does RAVEN's job (GW to EM, joint FAR) is compatibility, not the subject.
Two cases, by what the EM pipeline gives, since it sets the window:

| | GRB or neutrino present | Optical only |
|---|---|---|
| Window | seconds | many hours to days |
| Detectors | each one searched separately, glitches in the window gated; one alone is enough | two or more |
| Significance | off-source trials | time slides, p-value of the window |
| EM priors in the search | distance, inclination, chirp mass | distance, inclination, chirp mass |
| Runs so far | A (6 s, three detectors, priors), H (GW170817, pairs; one detector alone 2026-12-07) | B, G (no EM prior, chirp mass 1.0 to 1.5) |
| Missing | done 2026-12-07 to 2026-12-15 (first campaign below) | B and G with the EM priors |

Gating in a window of seconds (2026-12-07): over the whole window, the merger included. The search
rejected a candidate whose time falls inside a gate (`gate_veto`, made for the long windows of block B);
with it a glitch within 0.5 s of the merger hides the signal. Without it (`--no-gate-veto`) one detector
keeps 0.81 to 0.86 of the statistic with the glitch gated at -0.4 to 0 s from the merger, 0.95 at +0.2 s
(synthetic noise, 23.9 without glitch; `runs_single_20261207/code/gate_exp.py` on CIT). In that noise a
gate alone leaves nothing (5.5); in real data it left 7 to 10: to measure with the off-source trials,
searched the same way.

Run 1 done (2026-12-07, `examples/paper/REPORT.md`, block A, one detector alone): one detector finds a
signal from an SNR of 6 to 7 in that detector, with a background no louder than the network's in 6 s;
19 of 200 are found by one detector and not by the three (two-detector requirement); the distance prior
brings nothing. Next: the network search without the requirement on the same injections, the slides
analysis on the same windows, then the hours case with the priors.

**Injections (decided 2026-12-07).** Only sources with an EM counterpart, BNS first, BH-NS when the
template bank varies the mass ratio and the spin (it has one mass ratio and no spin); no BH-BH. Put at
the limit of detectability of each detector alone and of each combination, not where a GW alert is
raised already. O4b data for both cases. Masses, from the literature (checked 2026-12-07):

- Neutron star, largest: about 2.2 to 2.3 (PSR J0740+6620 2.08 +- 0.07; PSR J0952-0607 2.35 +- 0.11,
  arXiv:2207.05124, 2512.05099; combined constraints 2.2 to 2.3, arXiv:2605.00437; GW170817 2.0 to 2.2).
  The 3 of the LVK alerts (HasNS) is a convention. Smallest: 1.17 measured (companion of PSR J0453+1559,
  arXiv:1509.08805; its nature is disputed, arXiv:1909.12318), about 1.1 to 1.2 from supernova theory.
  Injections: 1.1 to 2.3.
- Kilonova from a BNS: above a total mass of about 1.41 +- 0.06 times the largest mass (1.3 to 1.7 in
  arXiv:1307.5191; 0.1 to 0.3 lower for unequal masses) the remnant collapses at once and leaves little
  ejecta, unequal masses excepted (arXiv:2003.06015). With 2.2 to 2.3: 3.1 to 3.2. Injections flagged
  at a total mass of 3.2.
- BH-NS: an EM counterpart needs the star disrupted outside the black hole, set by the mass ratio, the
  aligned spin of the black hole and the compactness of the star (Foucart et al., arXiv:1807.00011):
  mass ratio below about 3 without spin, more with a large aligned spin. Lightest black hole seen with
  a neutron star: GW230529, 3.6 (2.5 to 4.5) with 1.4 (arXiv:2404.04248). To take: black hole of 2.5 or 3
  to about 10, the EM-bright fraction given with the formula of Foucart.

First campaign, window of seconds (`paper/s_limit.py`, `runs_limit/` on CIT): 20 sites of O4b with the
three detectors, 7 configurations (each detector alone, each pair, the three), 12 injections per site
and configuration with an optimal SNR of 4 to 10 in that configuration, masses 1.1 to 2.3, no EM prior,
chirp mass 0.95 to 2.05 (3440 templates). Then the same with the EM priors.

Done (run on 2026-12-07, written up on 2026-12-11, `examples/paper/REPORT.md`,
`results/s_limit_report.md`): half are found at an optimal SNR of 7.1 to 7.6 with one detector, 7.6 to
8.1 with two, 7.8 with three; as a distance, that of an optimal SNR of 8 within 12 % (H1L1V1 293 Mpc,
H1 224, L1 204, V1 85, medians over the sites). 5 of 20 sites have one glitch among their 100
off-source trials (H1 or L1) and find nothing with "no trial louder": with one louder trial allowed 809
of 1680 are found for 670. To decide: that criterion, and the widths of the EM priors of the second
campaign (the background is 0.7 higher than with the narrow bank of block A: what the chirp-mass prior
could give back).

With the inclination prior of a GRB (2026-12-11, circular polarisation, the four configurations of two
detectors or more, `runs_limit_grb/` on CIT): below a viewing angle of 30°, 236 of 547 found for 201, 35
gained and none lost; 30° to 60°, 77 of 185 for 67; above 60° no change. The background goes down
(loudest trial 7.45 to 6.99), the signal keeps 0.99 of its statistic. A chirp mass is not given by any
EM observation in the package (the request has the BNS range times 1 + z).

With a distance as well (2026-12-11, a GRB with a host redshift: interval of +-10 % around the true
distance, 945 injections below 30°, seven configurations, 7000 core-hours, `runs_limit_dist/` on CIT):
little. No trial louder: 408 of 945 for 403 (11 gained, 6 lost, p = 0.33); at most one louder: 500 for
477 (24 gained, 1 lost). Background and signal go down together (0.90 and 0.94).

With a Fermi-GBM position (2026-12-14, `--sky-radius 15` around a centre displaced by 2° to 15°, 68 %
within 7°, circular polarisation, same 960 injections, `runs_limit_gbm/` on CIT): 373 of 960 found for
402 at the true position and 356 without prior (446, 481 and 436 with one louder trial allowed); below
30°, 216 of 547 for 236 (1 gained, 21 lost). The signal is recovered in full (1.012), the background
goes up with the number of positions (loudest trial 6.99 to 7.35; 11 positions for H1L1, 192 for
H1L1V1). No trend with the displacement. 1414 core-hours.

Without the merger time (2026-12-15, the same 960 injections in a sub-segment of 1024 s with 200 slides,
`runs_limit_slides/` on CIT, 1533 core-hours): 246 found at p <= 0.01 for 356 in the window of seconds,
half as many for the pairs with Virgo. Most of the loss is the signal in its own slides (no two-detector
requirement: a signal loud in one detector is in every slide); against the slides of the noise alone,
335, with a threshold 0.4 higher (7.88 for 7.45). To settle for the hours case: how a signal seen by one
detector gets a background (requirement in the slides only, or slides of the neighbouring sub-segments).

Left for the seconds case: the "found" criterion (the two give
different answers for the distance), the GBM position without the inclination prior.

**Use case, another section of the paper (asked 2026-12-07):** the pipeline applied to the past O4 run
(O4a to O4c): were there optical candidates worth triggering a GW search? Block D already replayed the
kilonova test on the Fink ZTF archive of 2020 to 2026 (133 pass, 4 by the light curve alone): to cut to
the dates of O4, add what the detectors were doing at each candidate, and search. Strain data: O4a and
O4b public; O4c to check.

To find: the best approach as a function of the EM result. Blocks C and D become secondary (how
often the search is triggered, and by what).

**Significance audit (2026-12-04):** the B/G campaigns are still on CIT (79863405/79863406).
The noise results do not validate the 1 % tail: 1/28 original windows, with a 95 % binomial interval
of 0.0009–0.1835. The normalization asymmetry is conservative, but four recovered G pilot injections
used candidate-removed backgrounds whose unmodified values were not saved. New coherent outputs save
them; four isolated reruns are submitted as 79863443. `paper/b_significance.py` compares the legacy
statistic with symmetric normalization using unmodified slides and only complete windows. The pooled
component still needs stationarity/exchangeability checks. See the audit section in
`examples/paper/REPORT.md`; the earlier "calibrated" descriptions below are provisional.
The four reruns are done (collector 79863446): they reproduce the pilot, and with unmodified slides
the window p-values are 0.005, 0.010, 0.015 and 0.055 instead of four times 0.005: 2 of 4 found at
0.01, not 4. To decide: which background block G quotes (removed, unmodified, or both).
Blocks B and G without the requirement finished on 2026-12-04 (28 windows, 1675 injections): 440
found at 0.01 with the removal, 407 with unmodified slides; reach 0.84 (0.78 to 0.89) of an all-sky
search at SNR 8 (with the removal; `g_reach.py` to extend to the unmodified slides). Block A, paired: circular finds 7 the free search misses and loses 1, p = 0.07. All five multibanded PE
validation runs are now complete; the last EM run has no distance-bound flag, but its viewing-angle
interval misses the injected value (details in the report).

**What the paper shows** (stated 2026-12-01): how a targeted search for the gravitational waves of a
kilonova, triggered by an EM pipeline like RAVEN-KN, improves the detectability of binary neutron stars.

| Step of the argument | What has to be shown | Block |
|---|---|---|
| 1. The EM pipeline gives usable triggers | kilonova candidates at a manageable rate, with a position and a time window | D |
| 2. A long window is affordable and its p-value honest | cost and calibration of a search over hours to days | B |
| 3. The targeted search finds signals the all-sky searches would not alert on | efficiency against distance, compared with the alert thresholds | G: the headline |
| 3 bis. A result on a real signal, even small | GW170817 found with one detector, in the window of its GRB and in that of its kilonova | H |
| 4. The kilonova and the GW candidate found together are significant | joint FAR of the two | C |

Not on that chain, a section on what the EM priors add: A (the case with a GRB: 6 s window), A bis
(measurement of a signal once found), F (redshift prior).

Missing from the chain: the kilonova has to be seen for the trigger to exist. The gain counts only where
a survey still detects the kilonova and the all-sky searches no longer detect the merger; the number of
such mergers per year is computed by no block yet (the simulated mergers and kilonovae of C can give it).

What the LVK low-latency paper (arXiv:2308.04545) and RAVEN do for GRBs and neutrinos, RAVEN-KN does for
optical transients with windows of hours to days, and in the reverse direction. All runs on public data,
on CIT (`~/raven_kn_paper`, scripts in `examples/paper/`).

| Block | Question | Data (checked public) | State |
|---|---|---|---|
| C. Simulated coincidences | do true kilonova + GW pairs pass the joint FAR, how many chance pairs do, is the FAR calibrated | LVK observing scenarios, Zenodo 10.5281/zenodo.18709319 (BAYESTAR multi-order maps, true parameters; 281 BNS in O4-HLV, 530 in O5a-HLV) and the 172 windows of `examples/injections` | done 2026-12-01, see `examples/paper/REPORT.md`: 0.88 of true pairs below one per month, 0.014 of chance pairs; joint FAR 6 to 50 times too conservative |
| D. Contamination of the kilonova test | how many non-kilonovae pass it per month, and how many simulated kilonovae do | Fink ZTF archive, class "Kilonova candidate": 876 objects, 2020-2026, with Fink's TNS types | done, run twice (2026-11-30, 2026-12-04): 133 of 874 pass (129 by Fink's score), 21 within reach, 3 per year, 13 of them supernovae in TNS today; by the light curve alone 4 pass in 7 years (2 supernovae, 2 unclassified), 1 of 945 classified supernovae, 0 of 3109 supernova candidates; simulated kilonovae: 64 of 86 pass. An object without a host redshift cannot pass (110 of the 124 fast ones have none) |
| A. Weak signals | do the EM priors recover signals a search without them misses | GWOSC O2, August 2017: 366 h with three detectors (1225 sub-segments of 1024 s); to download on CIT (185 GB) | done on 20 sites, 240 injections (`a_inject.py`): 107 of 200 found free, 113 circular, 113 with the distance prior. The distance column is right (checked 2026-12-01, `examples/paper/REPORT.md`): the statistic only rescales the circular one, same candidates, no gain. 9 injections above SNR 8 missed, nearly all their SNR in L1: the two-detector requirement, to confirm |
| A bis. Parameter estimation | samples against intervals; bias at the edge of the distance prior | same, about 20 of the injections of A | done 2026-12-01 for the EM priors (20 injections): distance within 2 % at the median, intervals and samples alike, samples cover the truth better (18 of 20 against 16); at the edge of the bin the intervals pull the distance to the middle. The runs without EM prior were not valid (distance at 1 Mpc, Bayes factor above the maximum likelihood: the relative binning fails far from its reference point at small distance, checked against the exact likelihood); a distance prior starting at a twentieth of its upper bound does not cure it (9 of 17 on the new bound); nor does a chirp-mass prior of +/- 0.3 % (3 of 4 test cases still on the bound, 2026-12-02): without EM prior the relative binning cannot be used as it is; the exact likelihood, or no such column, to decide |
| F. Redshift prior | detector-frame chirp-mass range, in practice | same, about 20 injections at z = 0.05-0.1 | with A |
| B. Long windows | what a window of days costs, and whether the p-value stays calibrated | GWOSC O4b (O2 has only 25 days with Virgo): 91.6 days with three detectors, 114 with H1 and L1; windows with two detectors or more | done, run twice (2026-12-01, and 2026-12-02 with the search corrected around its gates): 28 windows searched, 4509 core-hours, about 3 per hour of data; the p-value of a sub-segment is calibrated; with a trials factor the p-value of a window cannot be small (floor 0.34 at 35 h, 0.79 at 130 h), computed from the slides over the whole window it can (floor 1/201) and is calibrated; a candidate needs a statistic of 8.4 to 8.5 for p <= 0.01, whatever the length |
| G. Reach beyond the horizon | how much farther than an all-sky search the targeted search of a kilonova finds a signal, in a window of hours to days | the 28 windows of B searched (public O4b, on CIT) and their second run as background; 1675 simulated binary neutron stars, 60 per window | designed 2026-12-03 (`examples/paper/g_reach.py`), pilot of the 8 nearest run (2026-12-03, `examples/paper/REPORT.md`): 4 found, 2 loud ones seen by L1 alone missed (the two-detector requirement), full run not submitted. A signal changes only the sub-segment of its merger: one injection is one job of one sub-segment, the rest of its window comes from B, and the window is judged as a whole by its p-value from the slides (found: p at most 0.01, or 0.05, with the candidate at the merger). Signals at the position searched, masses 1.2 to 1.6, isotropic orientation, 40 to 600 Mpc uniform in the logarithm. The all-sky searches are not run: an injection counts as found by them from its optimal network SNR, above 8, or with the probability of a significant alert at that SNR in the public O4 catalogue. Result: the ratio of the sensitive volumes, as a ratio of distances. Later stages, each needing B again as its background: without the two-detector requirement; with the EM priors |
| H. One detector | when a kilonova is asserted, and all the more with a GRB, does the search give a GW candidate with a single detector, and how significant | GW170817 (public O2) with one LIGO detector in effect; the single-detector time of the windows of B (717 chunks left out, two windows entirely); the windows of G | added 2026-12-03. Today a sub-segment with one detector is not searched, and a candidate needs two detectors above SNR 4: a signal of SNR 35 in L1 with Virgo blind is missed (pilot of G). Plan: 1. GW170817 with H1 and Virgo, then L1 and Virgo, without the two-detector requirement, in the GRB window with 100 off-source trials: a first result on a real signal (running); 2. the search made to run on one detector: statistic the reweighted SNR of that detector, no candidate inside a gate, background from the same detector outside the window (off-source trials for a window of seconds; rate of its triggers, extrapolated, for a window of days); 3. what SNR a single detector needs, with a GRB (6 s) and without (hours to days); 4. G with that search as its main configuration |

Strategy of the targeted search: one, chosen for a kilonova, in every block that is compared with another
(B and G; A is the exception, with its 6 s window and narrow chirp-mass range, and tests the priors alone).
The all-sky searches are compared with as they are, by SNR and FAR, not imitated. Decided 2026-12-03: the
search must give a candidate with a single detector too, when a kilonova is asserted and all the more with a
GRB (block H); the requirement of two detectors above SNR 4 goes.

**One detector observing (asked 2026-12-07).** A kilonova may come while one detector alone is running:
such data were not searched (in the 30 windows of block B, 576 h of 2489: H1 alone 61 h, L1 alone 195 h,
Virgo alone 319 h; two or more 1604 h, none 309 h; median window 13 % with one detector, up to 63 %).
`single_detector` in `TargetedSearchConfig` (`--single-detector`, off by default) searches them: the
statistic is that detector's SNR reweighted by the chi-square, no slide exists, the p-value comes from
off-source trials with the same detector alone or, in a campaign, from the other sub-segments of that
detector. Tests on CIT (`runs_single_20261207/code`). Not run on data yet. To do: the background of each
detector alone on the block B data (how loud its glitches are after the chi-square), the p-value of a
window that has both kinds of data, injections in one-detector data.

Known limits: a window of days is never fully observed (median three-detector coverage 31 % in O4b,
longest stretch 12.9 h); one real event (GW170817); the simulated BNS are farther (median 281 Mpc in O4)
than the simulated kilonovae (40-300 Mpc), so a BNS is paired with a kilonova window of comparable distance.
Not done: a survey of the literature on optical-triggered GW searches.

## Alert streams to add

| Stream | State (2026-11-30) | Left to do |
|---|---|---|
| BOOM / Babamul, `gcn.notices.boom.alert` | in the listener (`raven_kn.boom`): each target becomes an optical transient | check the parser on a live notice (written from the schema example); see how BOOM names Rubin objects, so that they merge with the Fink ones (`LSST<diaObjectId>`) |
| KM3NeT, `gcn.notices.km3net.alert` | in the listener, with the IceCube alerts; left out until the broker has the topic | KM3NeT is still onboarding at GCN: confirm the topic name when its page is published, check a live notice |
| Fink Rubin kilonova topic | none yet (`finkctl topic list -survey lsst`); `fink_fast_transient_gvom_lsst` is the closest | watch; add it to `run_fink.sh` when it exists |
| AMPEL multi-messenger channel | not looked at | watch: find how it is distributed and what an alert contains |

## How to run on CIT

- Search and PE jobs run on CIT with HTCondor, not on the workstation.
- `ssh cit` goes through `ssh.igwn.org`; the connection drops after some hours, reopen it with
  `ssh -fN cit` (`ssh-add ~/.ssh/id_rsa` first if the agent refuses the key).
- Example to follow: `examples/em_priors_gw170817/` (`prepare.sh`, then `condor_submit jobs.sub`, then
  `condor_submit pe.sub`). Job logs appear only when a job ends.
- To update the code there: `rsync -a --exclude __pycache__ raven_kn cit:raven_kn_em_priors/`.
