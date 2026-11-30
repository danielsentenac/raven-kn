# Targeted GW search

Without a GW alert, the window, sky position and distance define a targeted search of the archived strain
data. Knowing the sky position and a narrow time window lowers the detection threshold well below that of
an all-sky search. RAVEN-KN provides two routes.

## Light search (`raven-kn targeted`)

A PyCBC-based search that runs on a laptop or a single cluster node:

- **Template bank**: equal-mass, non-spinning TaylorF2 templates over a chirp-mass range set by the
  distance, spaced for a minimal match of 0.97 (181 templates for 1.18–1.22 M☉, about 2150 for 1.0–1.5,
  about 10 000 for sub-solar 0.4–0.9).
- **Data**: public GWOSC data or LVK frames ([below](#data-public-or-lvk-raven_kntargeteddatasource)), or
  local HDF5 or frame files, in sub-segments of 1024 s by default. Loud glitches are gated
  (zeroed ±0.25 s with a 0.25 s taper, as PyGRB).
- **Statistic**: either
    - *network*: each detector's SNR, shifted by its time delay for the known position, combined as
      √Σρ², counted only when two detectors exceed 4; or
    - *coherent* (`--statistic coherent`, as PyGRB): complex SNRs projected onto the network's response to
      the two polarisations at the known position; the remainder (null stream) is cut as in PyGRB.
    - *Inclination prior* (`--polarisation circular|face_on|face_away`, coherent statistic): when the
      electromagnetic data say the system is seen close to its axis (a GRB, an afterglow or VLBI
      measurement), the signal is circularly polarised and the complex SNRs are projected onto that single
      response instead of the two-polarisation plane, as PyGRB's left/right modes. The coherent SNR then
      carries 2 noise degrees of freedom instead of 4, and two detectors are enough for a null stream.
      `circular` takes the better of face-on and face-away; a request whose viewing angle is below 60°
      selects it automatically (or a single handedness if the inclination prior excludes one hemisphere).
      The result notes give the fraction of the SNR kept at the largest allowed viewing angle.
    - *Distance prior* (`--distance-prior`, coherent statistic): candidates are ranked by √(2 ln L), L
      being the likelihood ratio of the detectors' complex SNRs for a signal from the source against
      noise, marginalised over the request's distance and inclination (the joint samples when present,
      else the intervals), the polarisation angle and the phase. For a signal at the expected distance
      this is close to the coherent SNR; noise that is too weak for a source at that distance gets no
      weight and leaves the background. It is evaluated for candidates above a reweighted coherent SNR
      of 5 and keeps the chi-square reweighting and the null cut. Not enabled by default: a wrong EM
      distance (a kilonova-only estimate, for instance) would remove a real signal. The result also
      gives the distance the loudest candidate would have if seen face-on, to compare with the prior.
- **Signal consistency**: a power chi-square where a detector's SNR exceeds 5.
    - *network*: 16 bins; each detector's SNR is replaced by its newSNR.
    - *coherent*: as PyGRB, one chi-square summed over the detectors reweights the coherent SNR, with
      PyGRB's number of bins (about 125 for a binary neutron star). `coherent_chisq="per_ifo"` reweights
      each detector before the projection instead.
    - *Gate-aware*: where a gate falls inside the template, the chi-square uses the template gated like
      the data, so a real signal partly removed by a gate is not taken for a glitch.
    - The chi-square is computed at the 500 loudest samples per template and detector; other samples over
      the threshold take the value of the nearest computed sample within 1 s, so the wings of a loud
      glitch are down-weighted too.
- **Background**: time slides with independent shifts per detector; the loudest on-source candidate is
  removed from the background only if loud in two detectors. Optionally, off-source trials
  (`--n-offsource N`) sample the data around the window, as PyGRB does.
- **Significance**: a p-value per sub-segment, combined over sub-segments with a trials factor.
- **Chirp-mass range**: with `--request`, the range the decision wrote in the request (detector frame:
  the source range times 1 + z over the redshifts of the distance prior). `--mchirp-min` and `--mchirp-max`
  replace its bounds when given; without a request the range is 1.0 to 1.5.
- **Simulated signals** (`--injection FILE`): a JSON file with one or several signals (`mass1`, `mass2` in
  the detector frame, `distance_mpc`, `gps` of the merger at the geocentre; optional `inclination`,
  `polarization`, `coa_phase`, spins, `approximant` (IMRPhenomD by default, not the TaylorF2 of the
  templates), `ra_deg`, `dec_deg` (default: the position searched)). Each is added to every stretch of data
  it overlaps, with each detector's antenna response and arrival time, so the search, its off-source trials
  and the parameter estimation run unchanged. Its optimal SNR in the noise of the data is printed, and the
  injections are written in the result (`config.injections`): a result with injections is a test.
- **Cost**: about 11 minutes for a sub-segment of 1024 s with three detectors and 2148 templates, on
  8 cores (`--workers 6`; coherent statistic, measured on replayed O4 data). What makes it so:
  the data length is trimmed, by at most about a second of the lead, to a length the transforms are fast
  at; each template is generated once for the detectors; the gate-aware chi-square is computed on the
  stretch of data the template spans (the template's duration plus 11 s), not over the whole
  sub-segment (`gate_chisq_stretch`; the same quantity, values within about 1 %, 5 % at most on a
  synthetic gated signal); and `--workers N` shares the templates of a sub-segment between N processes
  of one thread each, with the same result whatever N.
- **Masses**: the request gives the chirp-mass range in the detector frame, the source-frame range
  (1.0–1.5 M☉ by default) times 1 + z over the redshifts of the distance prior.
- **Parameter estimation** (`--pe em|gw|both`, `raven_kn/targeted/pe.py`): Bilby on the loudest
  candidate with the sky position fixed at the EM position and narrow priors on the time and chirp mass
  from the search. `em` takes the EM distance and inclination as priors, `gw` a distance uniform in
  volume and an isotropic orientation; comparing the two shows what the EM measurement adds (the
  distance–inclination degeneracy of the GW amplitude is broken). Aligned-spin IMRPhenomD without
  tides, relative-binning likelihood, dynesty: a follow-up of a candidate, not a replacement of the LVK
  parameter-estimation pipelines.

```bash
raven-kn targeted --request out/<name>_targeted_search_request.json --out targeted_out
```

!!! note "Signals next to a gate"
    GW170817's L1 glitch is gated 1.1 s before the merger, with part of the chirp. The plain per-detector
    chi-square then lowered L1 from 24 to 16 (coherent 24.4). With the gate-aware network chi-square the
    reweighted coherent SNR is 29.8, as PyGRB's (see [the comparison](examples/gw170817-search.md#comparison-with-pygrb)).

## Data: public or LVK (`raven_kn.targeted.datasource`)

The strain can come from two places. Both give the search the same two things, the analysable time of each
detector and its strain, so the search does not depend on which one is used.

| | Public (GWOSC) | LVK |
|---|---|---|
| Credentials | none | IGWN SciToken (`htgettoken -a vault.ligo.org -i igwn`) |
| Available | catalogue events; whole runs after the proprietary period | at once |
| Segments | GWOSC timelines (`H1_CBC_CAT1`, `H1_CBC_CAT2`); no DQSegDB | DQSegDB: science flag, veto definer |
| Frames | `datafind.gwosc.org` (`gw_data_find -r datafind.gwosc.org --show-types`): CVMFS where mounted, else OSDF, else gwosc.org's archive | IGWN datafind; on a cluster, files read in place |
| Conditioning | already analysis-ready | calibrated h(t) frames: science segments, CAT1 removed, gating |

- **Analysable time** is science data passing CAT1. A detector that is not analysable over a sub-segment is
  left out of it. CAT2 time is kept, and the result says if the loudest candidate falls in it.
- **Routing** (`--source auto`, the default): public data if they cover the window in at least two
  detectors; else LVK data if configured and a SciToken is present; else the search stops and says that the
  data are not public yet. `--source public` or `--source lvk` forces one.
- **One token** is enough for the LVK back-end: `htgettoken -a vault.ligo.org -i igwn` gives the scopes
  for DQSegDB (`dqsegdb.read`), datafind (`gwdatafind.read`) and the frames (`read:/ligo`, `read:/virgo`,
  `read:/kagra`). A token for datafind alone:
  `htgettoken -a vault.ligo.org --audience https://datafind.igwn.org --scopes gwdatafind.read`.
- **Where the LVK frames are read**: a cluster's own datafind server returns files read in place. Elsewhere,
  `--datafind-host datafind.igwn.org` returns OSDF addresses and the frames are downloaded with the token
  (checked on CIT for H1 and V1 O2 frames).
- **LVK frames**: the calibrated h(t) frames, never raw data. Frame types, channels and science flags are
  given per detector, or by a preset checked on real data (`--lvk-preset O2`: cleaned C02 for H1 and L1,
  `V1O2Repro2A`).
- **Public frame types** are found per run and detector on `datafind.gwosc.org`:
  `<IFO>_GWOSC_<run>_4KHZ_R1` by default, `_16KHZ_R1` with `--public-rate 16`. O4a
  (`H1/L1_GWOSC_O4a_16KHZ_R1`, no Virgo) and O4b (`H1/L1/V1_GWOSC_O4b_16KHZ_R1`) are served this way, so
  they need no credentials.
- **Cluster jobs** have neither token nor datafind. `--write-manifest FILE` resolves segments and frame
  files on the login node; the job runs with `--manifest FILE` on the frames shipped to it
  (`examples/light_gw170817_lvk/`).
- **RAW frames and site archives.** RAW frames are not on OSDF; they are read at the site that archives
  them, and the strain around the window is cut out into a small frame carried to where the search runs
  (`--extract-frames`, `extract_strain`, `add_to_manifest`).

    | | Where | Strain |
    |---|---|---|
    | LIGO H1, L1 (all runs) | CIT, datafind types `H1_R`, `L1_R` (`/archive/jbod*/<run>/raw/`), 2 GB per 64 s | no h(t) in the file: front-end `CAL-DELTAL_EXTERNAL_DQ` (metres, whitened by 6 zeros at 0.3 Hz and 6 poles at 30 Hz), de-whitened and divided by the arm length (`--lvk-preset O2-raw`, `O4-raw`) |
    | Virgo O2 | CC-IN2P3 tape, `Run/O2/proc/V2/V-V1O2Repro2A-*.gwf` | reconstructed h(t); the O2 raw files hold only the inputs of Hrec |
    | Virgo O4b | CC-IN2P3 tape, `Run/O4b/raw/<gps>/V-raw-<gps>-100.gwf`, 4.8 GB per 100 s | `V1:Hrec_hoft_16384Hz` inside the raw file |

    LIGO's front-end channel against the official h(t), 20–1000 Hz, after a common delay of 0.15–0.2 ms:
    L1 within 2.5 % and 1.5° (O2, GW170817) and within 3.6 % and 2.5° (O4b); H1 within 12 % and 15° (O2,
    where the official h(t) is also noise-subtracted). Enough for a search, not for parameter estimation.
    On GW170817 the RAW-derived strain gives a reweighted coherent SNR of 27.8 against 29.4 on the
    calibrated h(t) ([comparison](examples/gw170817-search.md#light-search-on-raw-frames)).
- **Provenance**: each result file records the source, frame types, channels, frame files and segments
  used (`data`). The same event gives different numbers on different frames.

```bash
# public data, no credentials
raven-kn targeted --request REQ.json --source public
# LVK data on a cluster with a local datafind server
raven-kn targeted --request REQ.json --source lvk --lvk-preset O2 --veto-definer VDF.xml
```

Checked live on GW170817: the public back-end from a laptop (gwosc.org archive, the OSDF caches being
unreachable there) and on CIT (OSDF), the LVK back-end on CIT (DQSegDB, frames from `/ceph`). For production
on LVK data the engine is PyGRB, whose workflow does the same conditioning
([GW170817 on LVK frames](examples/gw170817-search.md#pygrb-on-lvk-frames)).

## Production: PyGRB (`raven-kn pygrb`)

PyGRB, LVK's coherent targeted search for GRBs, is built for on-source windows of seconds to minutes. RAVEN-KN
splits a kilonova window into sub-segments and writes, for each, an event file and a
`pycbc_make_offline_grb_workflow` command, sharing one template bank. Base configurations (e.g. LVK's O2
GRB170817A test configuration) are reused; event options are replaced and durations passed as overrides.

PyGRB aborts if its on-source window contains vetoed time, so sub-segments are placed in veto-free stretches.
The vetoes can be given as a file or queried from DQSegDB:

```bash
raven-kn pygrb --request out/<name>_targeted_search_request.json --out pygrb_configs \
    --base-config analysis.ini executables_common.ini executables_condorpool.ini injections.ini \
                  postprocessing.ini cats.ini o2-data.ini \
    --event-template GRB170817A.ini --bank-path /path/on/cluster/<name>_bank.hdf \
    --veto-definer VDF.xml --veto-categories 1 2 --science-flag H1=H1:DMT-ANALYSIS_READY:1 ...
```

DQSegDB is at `https://segments.igwn.org` and needs an IGWN SciToken
(`htgettoken -a vault.ligo.org -i igwn`).

On LIGO's CIT cluster, HTCondor jobs submitted from the login nodes need `+flock_local = True` and
`MY.POOLS = "IGWN,CIT"` to run on local nodes. Jobs start without `HOME`, so set `HOME` and `NUMBA_CACHE_DIR`
to the scratch directory.

See [the GW170817 example](examples/gw170817-search.md) for both routes on real data.
