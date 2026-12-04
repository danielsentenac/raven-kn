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

**What the paper shows** (stated 2026-12-01): how a targeted search for the gravitational waves of a
kilonova, triggered by an EM pipeline like RAVEN-KN, improves the detectability of binary neutron stars.

| Step of the argument | What has to be shown | Block |
|---|---|---|
| 1. The EM pipeline gives usable triggers | kilonova candidates at a manageable rate, with a position and a time window | D |
| 2. A long window is affordable and its p-value honest | cost and calibration of a search over hours to days | B |
| 3. The targeted search finds signals the all-sky searches would not alert on | efficiency against distance, compared with the alert thresholds | G: the headline |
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
| D. Contamination of the kilonova test | how many non-kilonovae pass it per month, and how many simulated kilonovae do | Fink ZTF archive, class "Kilonova candidate": 876 objects, 2020-2026, with Fink's TNS types | done: 133 of 852 pass (129 by Fink's score), 21 within reach, 3 per year; simulated kilonovae: 64 of 86 pass (light curve alone) |
| A. Weak signals | do the EM priors recover signals a search without them misses | GWOSC O2, August 2017: 366 h with three detectors (1225 sub-segments of 1024 s); to download on CIT (185 GB) | done on 20 sites, 240 injections (`a_inject.py`): 107 of 200 found free, 113 circular, 113 with the distance prior. The distance column is right (checked 2026-12-01, `examples/paper/REPORT.md`): the statistic only rescales the circular one, same candidates, no gain. 9 injections above SNR 8 missed, nearly all their SNR in L1: the two-detector requirement, to confirm |
| A bis. Parameter estimation | samples against intervals; bias at the edge of the distance prior | same, about 20 of the injections of A | done 2026-12-01 for the EM priors (20 injections): distance within 2 % at the median, intervals and samples alike, samples cover the truth better (18 of 20 against 16); at the edge of the bin the intervals pull the distance to the middle. The runs without EM prior were not valid (distance at 1 Mpc, Bayes factor above the maximum likelihood: the relative binning fails far from its reference point at small distance, checked against the exact likelihood); a distance prior starting at a twentieth of its upper bound does not cure it (9 of 17 on the new bound); a narrower chirp-mass prior does not either (3 of 4 cases on the bound, 2026-12-02): the exact likelihood, or no column without EM prior |
| F. Redshift prior | detector-frame chirp-mass range, in practice | same, about 20 injections at z = 0.05-0.1 | with A |
| B. Long windows | what a window of days costs, and whether the p-value stays calibrated | GWOSC O4b (O2 has only 25 days with Virgo): 91.6 days with three detectors, 114 with H1 and L1; windows with two detectors or more | done, run twice (2026-12-01, and 2026-12-02 with the search corrected around its gates): 28 windows searched, 4509 core-hours, about 3 per hour of data; the p-value of a sub-segment is calibrated; with a trials factor the p-value of a window cannot be small (floor 0.34 at 35 h, 0.79 at 130 h), computed from the slides over the whole window it can (floor 1/201) and is calibrated; a candidate needs a statistic of 8.4 to 8.5 for p <= 0.01, whatever the length |
| G. Reach beyond the horizon | how much farther than an all-sky search the targeted search of a kilonova finds a signal, in a window of hours to days | the O4b windows of B (downloaded): signals added at a range of distances in windows of 35 h, 83 h and 130 h, found or not by the p-value of the whole window | script and pilot (2026-12-03, `examples/paper/REPORT.md`): 1675 injections planned, the 8 nearest run; 4 found, 2 loud ones seen by L1 alone missed (the two-detector requirement, to confirm), full run not submitted. Added 2026-12-01. One search strategy, that of a kilonova, the same as in B: coherent statistic, chirp mass 1.0 to 1.5, window of hours to days. Each signal is given the SNR and the FAR of the targeted search, and these are compared with what the all-sky searches (coincident, not specific to kilonovae) need for an alert: FAR below two per day, or one per seven months for a significant one (Public Alerts User Guide); in the public O4 catalogue half of the events reach the second at a network SNR of 9.5 to 10. A measures the gain of the EM priors in a 6 s window and a narrow chirp-mass range only; B measures the cost of a long window on noise only |

Strategy of the targeted search: one, chosen for a kilonova, in every block that is compared with another
(B and G; A is the exception, with its 6 s window and narrow chirp-mass range, and tests the priors alone).
The all-sky searches are compared with as they are, by SNR and FAR, not imitated. Still to decide for that
strategy: whether a candidate needs two detectors above SNR 4 (it loses signals seen mostly in one detector).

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
