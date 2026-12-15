"""Light targeted search for a compact-binary signal at a known sky position.

Per sub-segment of the on-source window (default 1024 s):

1. strain from GWOSC, local files, or any callable; resampled, high-passed;
   optional gating of loud glitches (``pycbc.strain.detect_loud_glitches``);
2. PSD by median Welch over the sub-segment's data;
3. matched filter of each template (non-spinning equal-mass TaylorF2 over a
   chirp-mass range) in each detector;
4. each detector's |SNR| shifted by its time delay from the geocentre for the
   known (RA, Dec) at that time, max-pooled in short bins (absorbs the
   rounding of the delays), and combined as rho_net = sqrt(sum_d rho_d^2)
   where at least two detectors exceed ``coinc_threshold`` (else 0);
5. the loudest rho_net over templates and the sub-segment's on-source time;
6. background: cyclic time slides of the other detectors (steps larger than
   the light travel time) give the loudest rho_net of noise-only trials of
   the same length, after removing the loudest on-source candidate
   (hierarchical removal); p-value = (n_louder + 1)/(n_slides + 1), plus an
   exponential-tail extrapolation below that floor.

Sub-segment p-values are combined with a trials factor
(:func:`raven_kn.treatment.far.combine_subsegments`).

Signal consistency: where a detector's SNR exceeds ``chisq_threshold``, the
power chi-square (``chisq_bins`` bins) is computed and the SNR replaced by
PyCBC's reweighted SNR (newSNR, q = 6, n = 2), on-source and in the slides.

Coherent statistic (``statistic="coherent"``, as PyGRB): each detector's
template is shifted by its exact (fractional-sample) delay, so the complex
SNRs z_d line up at the geocentre sample by sample. At samples where at least
two detectors exceed ``coinc_threshold``, z is projected onto the plane of
the network's response to the two polarisations, w_+ = sigma_d F+_d and
w_x = sigma_d Fx_d (sigma_d the template's sensitivity in detector d, F the
antenna patterns at the known sky position; the plane does not depend on
the polarisation angle): rho_coh^2 = z^H P z, rho_null^2 = |z|^2 -
rho_coh^2. With two detectors P = 1 (rho_coh = rho_net, no null stream);
with three, rho_null (2 degrees of freedom in noise) rejects candidates
whose phases and amplitudes no astrophysical signal from that direction can
produce. With an EM constraint on the inclination (``polarisation``), z is
projected instead onto the response to a circularly polarised signal,
sigma_d (F+_d -/+ i Fx_d) for a face-on/face-away system: 2 instead of 4
noise degrees of freedom in rho_coh, and a null stream even with two
detectors. With an EM distance as well (``distance_prior``), candidates are
ranked by sqrt(2 ln L), L the likelihood ratio of z for a signal from the
source against noise, marginalised over the distance and inclination prior,
the polarisation angle and the phase: noise too weak for a source at that
distance drops out of the background. Candidates are cut, as in PyGRB, if rho_null > ``null_min`` (or
``null_min + null_grad (rho_coh - null_step)`` above ``null_step``). Per
detector newSNR reweighting scales z_d before projection. Time slides shift
whole samples; the loudest on-source candidate is removed from them by 1 s
blocks.

Simulated signals (``injections``, :class:`InjectedFetcher`) can be added to
the data to measure what the search recovers; they are written in the result.

Limitations: zero-spin equal-mass templates. Use PyGRB for production; this
is for fast assessment and validation.
"""

from __future__ import annotations

import json
import math
import os
from dataclasses import asdict, dataclass, field, replace
from pathlib import Path
from typing import Callable, Optional, Sequence

import numpy as np

_trapz = getattr(np, "trapezoid", None) or np.trapz      # numpy 2 name, else the numpy 1 one

from ..treatment.far import combine_subsegments, targeted_pvalue

DEFAULT_IFOS = ("H1", "L1", "V1")


# --------------------------------------------------------------------------
# Configuration
# --------------------------------------------------------------------------

@dataclass
class TargetedSearchConfig:
    ra_deg: float
    dec_deg: float
    gps_start: float
    gps_end: float
    ifos: Sequence[str] = DEFAULT_IFOS
    mchirp_min: float = 1.0
    mchirp_max: float = 1.5
    mass_ratio: float = 1.0                  # m1 / m2 >= 1 of every template (the bank is 1-D in
    spin1z: float = 0.0                      # chirp mass); aligned spins of every template. E.g.
    spin2z: float = 0.0                      # the template of a pipeline event to be re-examined
    f_low: float = 30.0
    sample_rate: int = 2048
    subsegment_s: float = 1024.0
    pad_s: float = 8.0
    min_match: float = 0.97
    n_slides: int = 200
    slide_step_s: float = 3.0
    pool_s: float = 1.0 / 128
    gate_threshold: Optional[float] = 50.0
    gate_width_s: float = 0.25               # half-width of the zeroed region (PyGRB --autogating-width)
    gate_taper_s: float = 0.25               # Tukey taper on each side (PyGRB --autogating-taper)
    gate_passes: int = 4                     # glitches are looked for again in the gated data, up to this
                                             # number of times: one gate does not remove a giant glitch,
                                             # and what is left keeps the SNR high for a template length
    gate_veto: bool = True                   # no candidate whose time falls inside a gate (zeroed or
                                             # tapered data) of one of its detectors: the gate itself
                                             # leaves an SNR of 7 to 10 there
    gate_aware_chisq: bool = True            # chi-square with the template gated like the data
    gate_chisq_stretch: bool = True          # gated chi-square computed on the stretch of data the
                                             # template spans (False: over the whole sub-segment,
                                             # the same quantity, far slower on long sub-segments)
    chisq_bins: Optional[int] = 16          # None: no chi-square reweighting
    chisq_threshold: float = 5.0             # compute chi-square where SNR exceeds this
    max_chisq_points: int = 500              # per template and detector (loudest kept)
    chisq_inherit_s: float = 1.0             # samples over the threshold beyond that number take the
                                             # chi-square of the nearest computed sample within this time
    hierarchical_removal: bool = True        # mask the loudest on-source candidate in the slides
    coinc_threshold: float = 4.0             # a candidate needs >= 2 detectors above this (0: off)
    single_detector: bool = False            # search a sub-segment where one detector alone has
                                             # data. No time slide exists for it and nothing asks a
                                             # second detector to agree: the statistic is that
                                             # detector's SNR reweighted by the chi-square, and its
                                             # only background is the same detector at other times
                                             # (off-source trials here, other windows in a campaign)
    removal_window_s: float = 1.0
    removal_min_second_snr: float = 6.0      # remove only if the 2nd-loudest detector is this loud
    max_templates: int = 20000
    n_offsource: int = 0                     # off-source trials per sub-segment (0: slides only)
    min_slides: int = 20                     # fewer slides fit (short window): off-source p-value only
    offsource_gap_s: float = 64.0            # gap between the on-source window and off-source trials
    statistic: str = "network"               # "network" (incoherent) or "coherent" (known sky position)
    coherent_chisq: str = "network"          # coherent: one chi-square summed over detectors
                                             # reweights the coherent SNR (PyGRB); "per_ifo": each
                                             # detector's SNR reweighted before the projection
    coherent_chisq_bins: str = "pygrb"       # coherent: "pygrb" = int(0.72 f^0.7), f the template's
                                             # ISCO frequency (~125 bins for a BNS); "fixed" = chisq_bins
    polarisation: str = "free"               # coherent: "free" (any inclination, two polarisations);
                                             # "circular" (close to face-on or face-away, the better
                                             # of the two), "face_on" (inclination near 0), "face_away"
                                             # (near 180 deg): one circular polarisation, so less
                                             # noise in the statistic (PyGRB's left/right modes)
    viewing_angle_max_deg: Optional[float] = None   # EM upper bound, reported with the SNR kept
    distance_prior: bool = False             # coherent: rank candidates by the likelihood of the data
                                             # marginalised over the EM distance and inclination
                                             # (below), sqrt(2 ln L): a candidate too weak for a
                                             # source at that distance is not a candidate
    distance_range_mpc: Optional[Sequence[float]] = None        # EM priors (search request)
    inclination_ranges_rad: Optional[Sequence[Sequence[float]]] = None
    prior_samples: Optional[str] = None      # npz with joint luminosity_distance, cos_iota samples
    sky_radius_deg: float = 0.0              # coherent: the position is known to this radius only (a
                                             # GRB seen by Fermi GBM): every position within it that
                                             # changes the arrival-time differences between detectors
                                             # by sky_step_samples is tried, the loudest kept. The
                                             # off-source trials and the slides are searched the same
                                             # way: more positions, a louder background
    sky_step_samples: int = 1
    distance_prior_floor: float = 5.0        # evaluated where the reweighted coherent SNR exceeds this
    distance_prior_n: int = 1024             # prior draws
    null_min: float = 5.25                   # coherent: null-SNR cut (PyGRB's --null-min/-grad/-step)
    null_grad: float = 0.2
    null_step: float = 20.0
    workers: int = 1                         # coherent: processes sharing the templates of a
                                             # sub-segment (1: none; same result whatever the number)
    injections: Optional[list] = None        # simulated signals added to the data (read_injections):
                                             # a test of the search, written in its result
    label: str = "targeted"

    @classmethod
    def from_request(cls, path: str | Path, **overrides) -> "TargetedSearchConfig":
        """From ``<name>_targeted_search_request.json`` written by ``raven_kn.search.assess``."""
        r = json.loads(Path(path).read_text())
        kw = dict(ra_deg=r["ra_deg"], dec_deg=r["dec_deg"], gps_start=r["gps_start"],
                  gps_end=r["gps_end"],
                  # "candidate": the key of requests written before the rename of the optical transient
                  label=r.get("optical") or r.get("candidate", "targeted"))
        if "mchirp_range" in r:
            kw["mchirp_min"], kw["mchirp_max"] = r["mchirp_range"]
        pr = r.get("priors") or {}
        kw.update(polarisation_from_priors(pr))
        if pr.get("luminosity_distance_mpc"):
            kw["distance_range_mpc"] = tuple(pr["luminosity_distance_mpc"])
        if pr.get("inclination_ranges_rad"):
            kw["inclination_ranges_rad"] = [tuple(x) for x in pr["inclination_ranges_rad"]]
        if r.get("samples") and (Path(path).parent / r["samples"]).exists():
            kw["prior_samples"] = str(Path(path).parent / r["samples"])
        kw.update(overrides)
        return cls(**kw)


CIRCULAR_MAX_VIEWING_DEG = 60.0      # the circular statistic keeps > 99 % of the SNR up to there
                                     # for a network equally sensitive to both polarisations


def polarisation_from_priors(priors: dict) -> dict:
    """Polarisation restriction of the coherent statistic implied by the EM
    inclination prior of a search request: circular when the viewing angle
    (from the nearer pole) is below ``CIRCULAR_MAX_VIEWING_DEG``; a single
    handedness when the inclination ranges exclude one hemisphere."""
    va = priors.get("viewing_angle_deg")
    if not va or va[1] > CIRCULAR_MAX_VIEWING_DEG:
        return {}
    ranges = priors.get("inclination_ranges_rad") or []
    on = any(a < math.pi / 2 for a, b in ranges)
    away = any(b > math.pi / 2 for a, b in ranges)
    mode = "face_on" if on and not away else "face_away" if away and not on else "circular"
    return {"polarisation": mode, "viewing_angle_max_deg": float(va[1])}


# --------------------------------------------------------------------------
# Template bank
# --------------------------------------------------------------------------

def _mass_equal(mchirp: float) -> float:
    return mchirp * 2 ** (1 / 5)          # m1 = m2 for chirp mass mchirp


def _masses(mchirp: float, mass_ratio: float = 1.0) -> tuple[float, float]:
    """(m1, m2) with m1 / m2 = ``mass_ratio`` >= 1 and chirp mass ``mchirp``."""
    q = max(mass_ratio, 1.0 / mass_ratio)
    m2 = mchirp * (1 + q) ** 0.2 / q ** 0.6
    return q * m2, m2


def template_duration(mchirp: float, f_low: float) -> float:
    """Leading-order inspiral time from f_low (s)."""
    G_c3 = 4.925490947e-6                  # G Msun / c^3 in s
    return 5 / 256 * (G_c3 * mchirp) ** (-5 / 3) * (math.pi * f_low) ** (-8 / 3)


def _chirp_metric(mchirp: float, f_low: float, f_high: float, psd_func) -> float:
    """Fisher metric g on ln(Mc) for the leading-order TaylorF2 phase,
    psi(f) = 3/128 (pi G Mc f / c^3)^(-5/3), after maximising over the
    coalescence time and phase (projecting out 1 and f). Mismatch for a
    step d ln Mc is ~ g d^2 / 2."""
    G_c3 = 4.925490947e-6
    f = np.linspace(f_low, f_high, 20000)
    w = f ** (-7 / 3) / psd_func(f)
    w /= _trapz(w, f)
    dpsi = -5 / 3 * 3 / 128 * (np.pi * G_c3 * mchirp * f) ** (-5 / 3)
    basis = np.vstack([np.ones_like(f), 2 * np.pi * f])          # d psi / d phi_c, d psi / d t_c
    gram = np.array([[_trapz(w * a * b, f) for b in basis] for a in basis])
    proj = np.array([_trapz(w * dpsi * a, f) for a in basis])
    return float(_trapz(w * dpsi ** 2, f) - proj @ np.linalg.solve(gram, proj))


def _aligo_psd():
    import pycbc.psd
    df = 0.125
    flen = int(4096 / df)
    psd = pycbc.psd.aLIGOZeroDetHighPower(flen, df, 9.0).numpy()
    fr = np.arange(flen) * df

    def f(x):
        return np.interp(x, fr, psd)
    return f


def _direct_match(mc_a: float, mc_b: float, f_low: float, sample_rate: int) -> float:
    import pycbc.psd
    from pycbc.filter import match
    from pycbc.waveform import get_fd_waveform
    dur = template_duration(min(mc_a, mc_b), f_low)
    df = 1.0 / 2 ** int(math.ceil(math.log2(dur + 16)))
    flen = int(sample_rate / 2 / df) + 1
    psd = pycbc.psd.aLIGOZeroDetHighPower(flen, df, f_low)

    def wf(mc):
        m = _mass_equal(mc)
        hp, _ = get_fd_waveform(approximant="TaylorF2", mass1=m, mass2=m, delta_f=df, f_lower=f_low)
        hp.resize(flen)
        return hp
    return float(match(wf(mc_a), wf(mc_b), psd=psd, low_frequency_cutoff=f_low)[0])


def build_bank(mchirp_min: float, mchirp_max: float, f_low: float = 30.0,
               min_match: float = 0.97, sample_rate: int = 2048,
               max_templates: int = 20000, calibrate: bool = True,
               mass_ratio: float = 1.0) -> list[float]:
    """Chirp masses of TaylorF2 templates (equal-mass unless ``mass_ratio``) spaced with
    the analytic chirp-mass metric (aLIGO design PSD) so that a signal
    half-way between two neighbours keeps a match ``min_match`` (minimal
    match). The leading-order metric underestimates the mismatch at these
    step sizes; the step factor is calibrated once, at ``mchirp_min``, by
    bisection on direct TaylorF2 matches (it is nearly independent of Mc).
    Upper frequency: ISCO of the system, capped at Nyquist. The spacing comes
    from the leading-order phase, which depends on the chirp mass only."""
    if mchirp_min >= mchirp_max:
        return [mchirp_min]
    psd = _aligo_psd()

    def step(mc, c):
        f_isco = 4400.0 / sum(_masses(mc, mass_ratio))
        g = _chirp_metric(mc, f_low, min(f_isco, sample_rate / 2), psd)
        return c * 2 * math.sqrt(2 * (1 - min_match) / g)

    c = 1.0
    if calibrate:
        lo, hi = 0.3, 1.5
        for _ in range(10):
            mid = 0.5 * (lo + hi)
            d = step(mchirp_min, mid)
            if _direct_match(mchirp_min, mchirp_min * math.exp(d / 2), f_low, sample_rate) >= min_match:
                lo = mid
            else:
                hi = mid
        c = lo
    bank = [mchirp_min]
    while bank[-1] < mchirp_max and len(bank) < max_templates:
        bank.append(bank[-1] * math.exp(step(bank[-1], c)))
    if len(bank) > 1 and bank[-1] > mchirp_max:
        bank[-1] = mchirp_max
    return bank


# --------------------------------------------------------------------------
# Data access
# --------------------------------------------------------------------------

StrainFetcher = Callable[[str, float, float], "object"]   # (ifo, start, end) -> pycbc TimeSeries


def gwosc_fetcher(sample_rate: int = 2048, ca_bundle: Optional[str] = None) -> StrainFetcher:
    """Open data from GWOSC via gwpy. ``ca_bundle``: CA file for systems
    where Python's certificate store fails against gwosc.org."""
    if ca_bundle:
        os.environ.setdefault("REQUESTS_CA_BUNDLE", ca_bundle)
        os.environ.setdefault("SSL_CERT_FILE", ca_bundle)

    def fetch(ifo, start, end):
        from gwpy.timeseries import TimeSeries
        ts = TimeSeries.fetch_open_data(ifo, start, end, cache=True)
        return ts.resample(sample_rate).to_pycbc()
    return fetch


def file_fetcher(files: dict[str, str | Path], sample_rate: int = 2048,
                 fallback: Optional[StrainFetcher] = None) -> StrainFetcher:
    """Local strain files per detector: GWOSC hdf5, or frame files given as
    ``path:channel`` (e.g. ``L-L1_LOSC_CLN_4_V1-1187007040-2048.gwf:L1:LOSC-STRAIN``).
    Detectors without a file use ``fallback`` (e.g. :func:`gwosc_fetcher`)."""
    def fetch(ifo, start, end):
        if ifo not in files:
            if fallback is None:
                raise KeyError(f"no file for {ifo}")
            return fallback(ifo, start, end)
        spec = str(files[ifo])
        if spec.endswith((".hdf5", ".h5")):
            from gwpy.timeseries import TimeSeries
            ts = TimeSeries.read(spec, format="hdf5.gwosc").crop(start, end).to_pycbc()
        else:
            from pycbc.frame import read_frame
            path, channel = spec.split(":", 1)
            ts = read_frame(path, channel, start_time=start, end_time=end)
        from pycbc.filter import resample_to_delta_t
        return resample_to_delta_t(ts, 1.0 / sample_rate)
    return fetch


# --------------------------------------------------------------------------
# Simulated signals added to the data
# --------------------------------------------------------------------------

INJECTION_DEFAULTS = {"spin1z": 0.0, "spin2z": 0.0, "inclination": 0.0, "polarization": 0.0,
                      "coa_phase": 0.0, "approximant": "IMRPhenomD", "f_lower": 20.0}
INJECTION_REQUIRED = ("mass1", "mass2", "distance_mpc", "gps")


def read_injections(spec, ra_deg: Optional[float] = None, dec_deg: Optional[float] = None) -> list[dict]:
    """Injections from a JSON file (one object or a list) or from dicts. Each
    needs ``mass1``, ``mass2`` (detector frame, solar masses), ``distance_mpc``
    and ``gps`` (merger time at the geocentre); optional ``inclination``,
    ``polarization``, ``coa_phase`` (rad), ``spin1z``, ``spin2z``,
    ``approximant`` (IMRPhenomD: not the TaylorF2 of the templates),
    ``f_lower`` (20 Hz) and ``ra_deg``, ``dec_deg`` (default: the position
    searched)."""
    if isinstance(spec, (str, Path)):
        spec = json.loads(Path(spec).read_text())
    out = []
    for i in ([spec] if isinstance(spec, dict) else list(spec)):
        missing = [k for k in INJECTION_REQUIRED if k not in i]
        if missing:
            raise ValueError(f"injection without {', '.join(missing)}")
        inj = {**INJECTION_DEFAULTS, **i}
        if inj.get("ra_deg") is None:
            inj["ra_deg"] = ra_deg
        if inj.get("dec_deg") is None:
            inj["dec_deg"] = dec_deg
        if inj["ra_deg"] is None or inj["dec_deg"] is None:
            raise ValueError("injection without a sky position")
        out.append(inj)
    return out


def _injection_polarisations(inj: dict, delta_t: float):
    """h+ and hx of an injection at the geocentre (the merger at ``gps``)."""
    from pycbc.waveform import get_td_waveform
    hp, hc = get_td_waveform(approximant=inj["approximant"], mass1=inj["mass1"], mass2=inj["mass2"],
                             spin1z=inj["spin1z"], spin2z=inj["spin2z"], distance=inj["distance_mpc"],
                             inclination=inj["inclination"], coa_phase=inj["coa_phase"],
                             delta_t=delta_t, f_lower=inj["f_lower"])
    hp.start_time += inj["gps"]
    hc.start_time += inj["gps"]
    return hp, hc


def _injection_strain(inj: dict, ifo: str, delta_t: float, cache: Optional[dict] = None):
    """The injection as detector ``ifo`` sees it (antenna response and
    arrival time for its sky position)."""
    from pycbc.detector import Detector
    key = (id(inj), delta_t)
    if cache is None or key not in cache:
        pol = _injection_polarisations(inj, delta_t)
        if cache is not None:
            cache[key] = pol
    hp, hc = pol if cache is None else cache[key]
    return Detector(ifo).project_wave(hp, hc, math.radians(inj["ra_deg"]), math.radians(inj["dec_deg"]),
                                      inj["polarization"])


class InjectedFetcher:
    """A strain fetcher whose data carry simulated signals. The search, its
    off-source trials and the parameter estimation then run unchanged: an
    injection is added to every stretch of data it overlaps, sample by
    sample on the grid of the data (the waveform is generated at their
    sampling rate and placed to the nearest sample: at 2048 Hz, 0.24 ms).
    Everything else of the wrapped source (``name``, ``provenance``...) is
    passed through."""

    def __init__(self, fetch: StrainFetcher, injections: Sequence[dict]):
        self.fetch, self.injections, self._cache = fetch, list(injections), {}

    def __getattr__(self, name):               # name, provenance, segments... of the wrapped data source
        if name in ("fetch", "injections", "_cache"):
            raise AttributeError(name)
        return getattr(self.fetch, name)

    def __call__(self, ifo, start, end):
        ts, copied = self.fetch(ifo, start, end), False
        for inj in self.injections:
            if inj["gps"] < float(ts.start_time) - 4 or inj["gps"] - 2000 > float(ts.end_time):
                continue                       # a BNS from 20 Hz lasts minutes: nothing of it in this stretch
            sig = _injection_strain(inj, ifo, float(ts.delta_t), self._cache)
            i0 = int(round((float(sig.start_time) - float(ts.start_time)) / float(ts.delta_t)))
            h = sig.numpy()
            lo, hi = max(i0, 0), min(i0 + len(h), len(ts))
            if hi > lo:
                if not copied:                 # the source may keep what it returned: never changed in place
                    ts, copied = ts.copy(), True
                ts.numpy()[lo:hi] += h[lo - i0:hi - i0]
        return ts


def with_injections(cfg: "TargetedSearchConfig", fetch: StrainFetcher) -> StrainFetcher:
    """``fetch`` with the injections of the configuration, if it has any."""
    if not cfg.injections or isinstance(fetch, InjectedFetcher):
        return fetch
    return InjectedFetcher(fetch, read_injections(cfg.injections, cfg.ra_deg, cfg.dec_deg))


def injection_optimal_snr(inj: dict, fetch: StrainFetcher, ifos: Sequence[str], f_low: float = 30.0,
                          psd_s: float = 256.0) -> dict:
    """Optimal SNR of an injection in each detector, with the noise spectrum
    of the data before it (median Welch over ``psd_s`` s ending 16 s before
    the merger; ``fetch`` must not carry the injection), and the network
    value. Detectors without data are left out."""
    import pycbc.psd
    from pycbc.filter import sigma
    out = {}
    for ifo in ifos:
        try:
            ts = fetch(ifo, inj["gps"] - 16 - psd_s, inj["gps"] - 16)
        except Exception:
            continue
        if not np.all(np.isfinite(ts.numpy())):
            continue
        fs = 1.0 / float(ts.delta_t)
        psd = pycbc.psd.welch(ts, seg_len=int(16 * fs), seg_stride=int(8 * fs), avg_method="median")
        sig = _injection_strain(inj, ifo, float(ts.delta_t))
        htilde = sig[len(sig) % 2:].to_frequencyseries()
        psd = pycbc.psd.interpolate(psd, htilde.delta_f)
        psd.resize(len(htilde))
        out[ifo] = float(sigma(htilde, psd=psd, low_frequency_cutoff=f_low, high_frequency_cutoff=0.45 * fs))
    out["network"] = float(np.sqrt(sum(v ** 2 for v in out.values())))
    return out


# --------------------------------------------------------------------------
# Search
# --------------------------------------------------------------------------

@dataclass
class SubsegmentResult:
    gps_start: float
    gps_end: float
    ifos: list[str]
    loudest_rho_net: float
    loudest_gps: float
    loudest_mchirp: float
    loudest_rho_ifo: dict[str, float]
    background: list[float] = field(default_factory=list)
    p_value: float = 1.0
    gates: dict[str, list[float]] = field(default_factory=dict)
    notes: str = ""
    p_value_extrapolated: Optional[float] = None
    extrapolation_reach: Optional[float] = None
    offsource: list[float] = field(default_factory=list)
    p_value_offsource: Optional[float] = None
    statistic: str = "network"               # what loudest_rho_net ranks by
    loudest_rho_coh: Optional[float] = None  # coherent statistic only
    loudest_rho_null: Optional[float] = None
    loudest_rho_network: Optional[float] = None
    loudest_chisq_r: Optional[float] = None  # coherent, network chi-square: reduced value
    loudest_prior_lnl: Optional[float] = None            # coherent with distance_prior: ln likelihood ratio
    loudest_ra_dec_deg: Optional[list] = None            # coherent with sky_radius_deg: where it is loudest
    n_sky: Optional[int] = None                          # and the number of positions tried
    loudest_distance_circular_mpc: Optional[float] = None   # coherent: distance of the loudest candidate
                                                            # if seen face-on or face-away (upper bound
                                                            # on the distance for other inclinations)
    background_unremoved: list[float] = field(default_factory=list)
    # Coherent searches: retain the slide maxima before hierarchical removal.
    # Empty when no removal occurred (background is already unmodified), or in
    # older/network results. A removed result without these needs a rerun for
    # a window-level calibration that treats zero lag and slides symmetrically.


@dataclass
class TargetedSearchResult:
    config: dict
    bank_size: int
    subsegments: list[SubsegmentResult]
    p_value: float
    loudest: dict
    data: Optional[dict] = None              # data source, frames, segments (datasource.py)

    def to_json(self, path: str | Path) -> None:
        d = asdict(self)
        for s in d["subsegments"]:
            s["background"] = [round(x, 3) for x in s["background"]]
            s["background_unremoved"] = [round(x, 3) for x in s["background_unremoved"]]
        Path(path).write_text(json.dumps(d, indent=2))


def _fast_even_len(n: int) -> int:
    """The largest even length <= n whose transforms are fast (small prime
    factors only). An arbitrary length can cost ten times more per transform."""
    from scipy.fft import next_fast_len
    m = n // 2
    while m > 1 and next_fast_len(m) != m:
        m -= 1
    return 2 * m


def _matched_filter(h: np.ndarray, st, psd, f_low: float):
    """Matched filter of the frequency-domain template ``h`` (numpy, as long as
    ``st``) against the data ``st``: what ``pycbc.filter.matched_filter_core``
    returns (complex SNR not normalised as a numpy array, the correlation in
    the frequency domain, the normalisation), with one transform and no set-up
    of it at every call."""
    import scipy.fft as sfft
    from pycbc.filter.matchedfilter import get_cutoff_indices
    from pycbc.types import FrequencySeries
    N = 2 * (len(st) - 1)
    df = float(st.delta_f)
    kmin, kmax = get_cutoff_indices(f_low, None, df, N)
    hb = h[kmin:kmax]
    ip = 1.0 / psd.numpy()[kmin:kmax]
    q = np.zeros(N, dtype=np.result_type(st.numpy().dtype, np.complex64))
    q[kmin:kmax] = np.conj(hb) * st.numpy()[kmin:kmax] * ip
    sig2 = 4.0 * df * float(np.sum((hb.real ** 2 + hb.imag ** 2) * ip))
    return sfft.ifft(q) * N, FrequencySeries(q, delta_f=df, copy=False), 4.0 * df / math.sqrt(sig2)


def _delays(ifos, ra_deg, dec_deg, gps):
    import lal
    ra, dec = math.radians(ra_deg), math.radians(dec_deg)
    t = lal.LIGOTimeGPS(float(gps))
    return {i: lal.TimeDelayFromEarthCenter(lal.cached_detector_by_prefix[i].location, ra, dec, t)
            for i in ifos}


def sky_offsets(ifos, ra_deg: float, dec_deg: float, gps: float, radius_deg: float, fs: float,
                step: int = 1, spacing_deg: float = 0.5) -> list[tuple[float, float, tuple[int, ...]]]:
    """Sky positions within ``radius_deg`` of (ra, dec) that differ in what a
    coherent search can see: the arrival-time differences between detectors,
    to ``step`` samples. Returns (ra, dec, offsets): the shift in samples of
    each detector's SNR series against the first detector's, relative to the
    central position, which comes first with offsets of zero. Of the
    positions that share their offsets the nearest to the centre is kept
    (rings of ``spacing_deg`` outwards)."""
    ra0, dec0 = math.radians(ra_deg), math.radians(dec_deg)
    pts = [(ra_deg, dec_deg)]
    for k in range(1, int(radius_deg / spacing_deg + 1e-9) + 1):
        r = math.radians(k * spacing_deg)
        for th in np.arange(max(int(round(2 * math.pi * k)), 6)) * 2 * math.pi / max(int(round(2 * math.pi * k)), 6):
            dec = math.asin(math.sin(dec0) * math.cos(r) + math.cos(dec0) * math.sin(r) * math.cos(th))
            ra = ra0 + math.atan2(math.sin(th) * math.sin(r) * math.cos(dec0),
                                  math.cos(r) - math.sin(dec0) * math.sin(dec))
            pts.append((math.degrees(ra) % 360.0, math.degrees(dec)))
    ref = _delays(ifos, ra_deg, dec_deg, gps)
    seen: dict = {}
    for ra, dec in pts:
        d = _delays(ifos, ra, dec, gps)
        rel = [(d[i] - ref[i]) - (d[ifos[0]] - ref[ifos[0]]) for i in ifos]
        key = tuple(int(round(x * fs / step)) for x in rel)
        # sample n of a detector is the time start + delay + n / fs: a later arrival is a larger n
        seen.setdefault(key, (ra, dec, tuple(-k * step for k in key)))
    return list(seen.values())


def _condition(ts, f_low, gate_threshold, gate_width=0.25, gate_taper=0.25, passes=1):
    """High-pass, then gating of loud glitches. With ``passes`` > 1 the gated data
    are searched again for what a gate left of a giant glitch, until nothing
    is found; the gates of all passes are returned."""
    from pycbc.filter import highpass
    from pycbc.strain import detect_loud_glitches, gate_data
    ts = highpass(ts, max(f_low - 10, 10.0))
    gates = []
    for _ in range(max(int(passes), 1) if gate_threshold else 0):
        try:
            new = [float(g) for g in detect_loud_glitches(ts, threshold=gate_threshold,
                                                          low_freq_cutoff=f_low)]
        except Exception:
            new = []
        if not new:
            break
        ts = gate_data(ts, [(g, gate_width, gate_taper) for g in new])
        gates += new
    return ts, sorted(gates)


def gate_mask(gates, t_first: float, n: int, fs: float, half_width: float) -> Optional[np.ndarray]:
    """True at the samples (the first at detector time ``t_first``) that fall
    inside a gate, zeroed or tapered; None without a gate there."""
    m = None
    for g in gates:
        a, b = int(math.floor((g - half_width - t_first) * fs)), int(math.ceil((g + half_width - t_first) * fs)) + 1
        if b <= 0 or a >= n:
            continue
        if m is None:
            m = np.zeros(n, dtype=bool)
        m[max(a, 0):min(b, n)] = True
    return m


def _taper_ends(ts, taper_s: float):
    """Cosine taper over ``taper_s`` at both ends of the data stretch, inside
    the margins the search discards. It removes the start-up transient of the
    high-pass filter, which is applied to the stretch itself and leaves its
    first samples corrupted (PyCBC's pipeline reads ``--pad-data`` seconds
    more on each side and drops them after filtering). The transient scales
    with the power below the cutoff: negligible on calibrated h(t), 40 times
    the rms on strain derived from RAW frames (L1, GW170817), where it leaked
    into the chi-square bins of the whole stretch (reduced chi-square 4.6
    instead of 1.2; 1.2 as well when the corrupted edges are cropped
    instead)."""
    n = min(int(round(taper_s / ts.delta_t)), len(ts) // 4)
    if n < 2:
        return ts
    ramp = 0.5 * (1 - np.cos(np.pi * np.arange(n) / n))
    out = ts.copy()
    out.data[:n] *= ramp
    out.data[len(out) - n:] *= ramp[::-1]
    return out


def _pool(x, n):
    m = len(x) // n
    return x[: m * n].reshape(m, n).max(axis=1)


def extrapolated_pvalue(loudest: float, background: Sequence[float], tail_frac: float = 0.1) -> float:
    """p-value of ``loudest`` from an exponential fit to the top ``tail_frac``
    of the background loudest values: P(X > x) = q exp(-(x - x_q)/lambda)
    for x > x_q, x_q the (1 - q) quantile, lambda the mean excess (maximum
    likelihood). Gives a p-value below the 1/(N+1) floor of the slides,
    as an extrapolation (Jamsin et al. extrapolate their background
    similarly). Returns the empirical value when ``loudest`` is inside the
    sampled range."""
    b = np.sort(np.asarray(background, float))
    n = len(b)
    k = max(int(round(tail_frac * n)), 5)
    xq = b[-k - 1] if n > k else b[0]
    lam = float(np.mean(b[-k:] - xq))
    if loudest <= b[-1] or lam <= 0:
        return targeted_pvalue(loudest, b)
    return float(k / n * np.exp(-(loudest - xq) / lam))


def extrapolation_reach(loudest: float, background: Sequence[float]) -> float:
    """How far beyond the sampled background the extrapolation goes, in units
    of the background's spread above its median: values >> 3 mean the
    extrapolated p-value is a formal number only."""
    b = np.asarray(background, float)
    if len(b) == 0:
        return float("inf")
    spread = max(float(np.max(b) - np.median(b)), 1e-6)
    return float((loudest - np.max(b)) / spread)


def slide_shifts(n_ifos: int, n_steps: int, n_slides: int) -> list[tuple[int, ...]]:
    """Distinct time-slide offsets (in steps) for each detector, first fixed.

    Two detectors: (0, k), k = 1 .. n_steps - 1. Three or more: the other
    detectors take independent offsets with all relative offsets non-zero,
    so many more slides fit in one sub-segment (n_steps^2 instead of n_steps).
    """
    out = []
    if n_ifos < 2 or n_steps < 2:
        return out
    if n_ifos == 2:
        return [(0, k) for k in range(1, min(n_steps, n_slides + 1))]
    rng = np.random.default_rng(12345)
    seen = set()
    tries = 0
    while len(out) < n_slides and tries < 50 * n_slides:
        tries += 1
        sh = (0,) + tuple(int(x) for x in rng.integers(1, n_steps, n_ifos - 1))
        rel = [(a - b) % n_steps for i, a in enumerate(sh) for b in sh[i + 1:]]
        if 0 in rel or sh in seen:
            continue
        seen.add(sh)
        out.append(sh)
    return out


def pygrb_chisq_bins(mchirp: float, mass_ratio: float = 1.0) -> int:
    """Number of power chi-square bins as in LVK's PyGRB configuration,
    int(0.72 f^0.7), with f the ISCO frequency of the template in place of
    IMRPhenomD's peak frequency (TaylorF2 templates end at ISCO)."""
    m_tot = sum(_masses(mchirp, mass_ratio))
    f_isco = 1.0 / (6 ** 1.5 * np.pi * m_tot * 4.925490947e-6)
    return max(int(0.72 * f_isco ** 0.7), 2)


def _gate_multiplier(t: np.ndarray, gate: float, width: float, taper: float) -> np.ndarray:
    """The factor :func:`pycbc.strain.gate_data` applies at times ``t``:
    0 within ``width`` of the gate, a Tukey taper over ``taper``, 1 outside."""
    d = np.abs(t - gate)
    m = np.ones_like(d)
    m[d <= width] = 0.0
    tap = (d > width) & (d < width + taper)
    m[tap] = 0.5 * (1 + np.cos(np.pi * (width + taper - d[tap]) / taper))
    return m


def chisq_points(snr: np.ndarray, threshold: float, max_points: int
                 ) -> tuple[np.ndarray, np.ndarray]:
    """Samples where the chi-square is computed (above ``threshold``, the
    ``max_points`` loudest) and the remaining samples above the threshold."""
    idx = np.flatnonzero(snr > threshold)
    if len(idx) <= max_points:
        return idx, idx[:0]
    order = np.argsort(snr[idx])
    return idx[order[-max_points:]], np.sort(idx[order[:-max_points]])


def inherit_chisq(idx: np.ndarray, chisq: np.ndarray, rest: np.ndarray, max_dist: int
                  ) -> tuple[np.ndarray, np.ndarray]:
    """Chi-square for the samples ``rest`` that were over the threshold but not
    among the loudest: that of the nearest computed sample (``idx``, ``chisq``)
    no more than ``max_dist`` samples away. A loud glitch has more samples over
    the threshold than are computed; without this its wings, at lower but still
    high SNR, would pass unweighted. Returns the selected ``rest`` and their
    chi-square values."""
    if not (len(idx) and len(rest)):
        return rest[:0], np.zeros(0)
    o = np.argsort(idx)
    si, sc = idx[o].astype(np.int64), np.asarray(chisq, dtype=float)[o]
    j = np.searchsorted(si, rest)
    jl, jr = np.clip(j - 1, 0, len(si) - 1), np.clip(j, 0, len(si) - 1)
    pick = np.where(np.abs(rest - si[jl]) <= np.abs(si[jr] - rest), jl, jr)
    ok = np.abs(si[pick] - rest) <= max_dist
    return rest[ok], sc[pick[ok]]


def chisq_at_points(hp, corr, su, norm, psd, f_low: float, nbins: int, gidx: np.ndarray,
                    t0: float, fs: float, gates: Sequence[float] = (), gate_width: float = 0.25,
                    gate_taper: float = 0.25, tmax: float = 0.0, gate_aware: bool = True,
                    stilde=None, group_hz: float = 64.0, template_at=None,
                    cache: Optional[dict] = None) -> np.ndarray:
    """Power chi-square (not reduced) at the sample indices ``gidx`` of the
    filter output (``su``, ``corr``, ``norm`` from ``matched_filter_core``).

    Gate-aware: where a gate of the data falls inside the template's span for
    a point (merger at ``t0 + gidx / fs``), the chi-square is computed with the
    template gated the same way as the data (same window, at the same place
    relative to that merger time): bins, normalisation and per-bin filter
    outputs all use the gated template. Otherwise the zeroed stretch of the
    chirp shows up as a power deficit in its frequency bins, and a real
    signal that overlaps a gate (GW170817's L1 glitch, 1.1 s before the
    merger) is penalised as if it were a glitch. Points away from gates get
    the standard chi-square. Points whose merger times fall in the same
    1/``group_hz`` s share one gated template (64 Hz: the gate is placed
    within 8 ms of its exact position relative to the chirp).

    ``template_at(delta_f)`` (the template in the frequency domain at another
    resolution, as a numpy array) switches the gated chi-square to the stretch
    of data the template spans (:func:`_gated_chisq_stretch`): its cost no
    longer grows with the length of the sub-segment. ``cache`` (a dict kept
    by the caller for one sub-segment) holds the data prepared for it."""
    from pycbc.types import FrequencySeries, TimeSeries
    from pycbc.vetoes import power_chisq_at_points_from_precomputed, power_chisq_bins
    from pycbc.filter import sigmasq
    from pycbc.filter.matchedfilter import get_cutoff_indices
    bins = power_chisq_bins(hp, nbins, psd, f_low)
    chisq = np.asarray(power_chisq_at_points_from_precomputed(corr, su[gidx], norm, bins, gidx),
                       dtype=float)
    gates = [float(g) for g in (gates or []) if isinstance(g, (int, float, np.floating))]
    if not (gate_aware and gates and len(gidx)):
        return chisq
    t_pt = t0 + gidx.astype(float) / fs
    reach = gate_width + gate_taper
    hit = np.zeros(len(gidx), bool)
    for g in gates:      # template span ~ [merger - tmax, merger + 0.1 s]
        hit |= (g - t_pt > -(tmax + reach + 1.0)) & (g - t_pt < reach + 0.1)
    if not hit.any():
        return chisq
    N = len(corr)
    kmin, kmax = get_cutoff_indices(f_low, None, hp.delta_f, N)
    if template_at is not None and stilde is not None:
        _gated_chisq_stretch(chisq, template_at, stilde, psd, kmin, kmax, nbins, gidx, t0, fs, gates,
                             gate_width, gate_taper, tmax, np.flatnonzero(hit), t_pt, group_hz,
                             cache if cache is not None else {})
        return chisq
    h_td = hp.to_timeseries()
    dt = float(h_td.delta_t)
    n = np.arange(N)
    tau = np.where(n < N // 2, n, n - N) * dt              # time relative to the template merger
    if stilde is not None:                                 # data / psd in the band
        st_band = stilde.numpy()[kmin:kmax] / psd.numpy()[kmin:kmax]
    else:                                                  # recovered from corr = conj(h) s / psd
        hb = np.conj(hp.numpy()[kmin:kmax])
        ok = np.abs(hb) > 1e-6 * np.abs(hb).max()
        st_band = np.zeros(kmax - kmin, dtype=complex)
        st_band[ok] = corr.numpy()[kmin:kmax][ok] / hb[ok]
    # points whose merger times lie within the same 1/group_hz s share one gated
    # template (the gate moves by <= half a group relative to the chirp)
    hit_i = np.flatnonzero(hit)
    groups: dict[int, list[int]] = {}
    for i in hit_i:
        groups.setdefault(int(np.floor(t_pt[i] * group_hz)), []).append(int(i))
    h = h_td.numpy()
    for key, members in groups.items():
        tj = (key + 0.5) / group_hz
        mult = np.ones(N)
        for g in gates:
            sel = np.abs(tau + tj - g) < reach
            if sel.any():
                mult[sel] *= _gate_multiplier(tau[sel] + tj, g, gate_width, gate_taper)
        if mult.min() == 1.0:
            continue
        hg = TimeSeries(h * mult, delta_t=dt).to_frequencyseries()
        hg = FrequencySeries(hg.numpy()[:len(hp)], delta_f=hp.delta_f)
        sig2 = float(sigmasq(hg, psd, f_low))
        if sig2 <= 0:
            continue
        cg = np.zeros(N, dtype=np.complex128)
        cg[kmin:kmax] = np.conj(hg.numpy()[kmin:kmax]) * st_band
        q_all = np.fft.ifft(cg) * N                      # pycbc's unnormalised inverse FFT
        idx = gidx[members].astype(np.uint32)
        bins_g = power_chisq_bins(hg, nbins, psd, f_low)
        corr_g = FrequencySeries(cg.astype(corr.dtype), delta_f=corr.delta_f)
        chisq[members] = np.asarray(power_chisq_at_points_from_precomputed(
            corr_g, q_all[idx].astype(corr.dtype), 4.0 * corr.delta_f / np.sqrt(sig2), bins_g, idx),
            dtype=float)
    return chisq


def search_subsegment(cfg: TargetedSearchConfig, bank: Sequence[float], fetch: StrainFetcher,
                      start: float, end: float) -> SubsegmentResult:
    import pycbc.psd
    from pycbc.events.ranking import newsnr
    from pycbc.waveform import get_fd_waveform

    tmax = template_duration(min(bank), cfg.f_low)
    lead = tmax + 4 * cfg.pad_s                      # corrupted start of the matched filter
    d_start, d_end = start - lead, end + 4 * cfg.pad_s
    data, gates, ifos = {}, {}, []
    for ifo in cfg.ifos:
        try:
            ts = fetch(ifo, d_start, d_end)
        except Exception as e:                       # no data for this detector
            gates[ifo] = [f"no data: {type(e).__name__}"]
            continue
        if not np.all(np.isfinite(ts.numpy())):
            gates[ifo] = ["non-finite data"]
            continue
        ts = ts[len(ts) - _fast_even_len(len(ts)):]  # even, and a length the transforms are fast at:
                                                     # at most a second less of the lead, which has margin
        ts, g = _condition(ts, cfg.f_low, cfg.gate_threshold, cfg.gate_width_s, cfg.gate_taper_s,
                           cfg.gate_passes)
        data[ifo], gates[ifo] = _taper_ends(ts, cfg.pad_s), g
        ifos.append(ifo)
    if len(ifos) < (1 if cfg.single_detector else 2):
        return SubsegmentResult(start, end, ifos, 0.0, start, 0.0, {}, [], 1.0, gates,
                                "no detector with data" if cfg.single_detector
                                else "fewer than two detectors with data")

    fs = cfg.sample_rate
    n_pool = max(int(round(cfg.pool_s * fs)), 1)
    delays = _delays(ifos, cfg.ra_deg, cfg.dec_deg, 0.5 * (start + end))
    stilde, psds = {}, {}
    for ifo in ifos:
        ts = data[ifo]
        psd = pycbc.psd.welch(ts, seg_len=int(16 * fs), seg_stride=int(8 * fs),
                              avg_method="median")
        stilde[ifo] = ts.to_frequencyseries()
        psd = pycbc.psd.interpolate(psd, stilde[ifo].delta_f)
        if len(psd) != len(stilde[ifo]):
            psd.resize(len(stilde[ifo]))
        psds[ifo] = pycbc.psd.inverse_spectrum_truncation(psd, int(4 * fs),
                                                          low_frequency_cutoff=cfg.f_low)
    if cfg.statistic == "coherent":
        return _coherent_subsegment(cfg, bank, ifos, stilde, psds, delays, gates, start, end)
    if cfg.statistic != "network":
        raise ValueError(f"unknown statistic {cfg.statistic!r}")

    n_on = None
    stretch: dict = {}                               # data prepared for the gated chi-square
    n_chisq = {ifo: 0 for ifo in ifos}
    pooled = {ifo: [] for ifo in ifos}               # per template, pooled |snr| aligned to geocentre
    for mc in bank:
        m1, m2 = _masses(mc, cfg.mass_ratio)
        for ifo in ifos:
            st = stilde[ifo]
            hp, _ = get_fd_waveform(approximant="TaylorF2", mass1=m1, mass2=m2,
                                    spin1z=cfg.spin1z, spin2z=cfg.spin2z,
                                    delta_f=st.delta_f, f_lower=cfg.f_low)
            hp.resize(len(st))
            su, corr, norm = _matched_filter(hp.numpy(), st, psds[ifo], cfg.f_low)
            at = (lambda d, m1=m1, m2=m2: get_fd_waveform(
                approximant="TaylorF2", mass1=m1, mass2=m2, spin1z=cfg.spin1z, spin2z=cfg.spin2z,
                delta_f=d, f_lower=cfg.f_low)[0].numpy()) if cfg.gate_chisq_stretch else None
            t0 = float(st.start_time)
            # geocentre time tg corresponds to detector time tg + delay
            i0 = int(round((start + delays[ifo] - t0) * fs))
            i1 = int(round((end + delays[ifo] - t0) * fs))
            x = (np.abs(su[i0:i1]) * norm).astype(np.float32)
            if cfg.gate_veto:
                gm = gate_mask(gates.get(ifo, []), start + delays[ifo], len(x), fs,
                               cfg.gate_width_s + cfg.gate_taper_s)
                if gm is not None:
                    x[gm] = 0.0
            if cfg.chisq_bins:
                idx, rest = chisq_points(x, cfg.chisq_threshold, cfg.max_chisq_points)
                if len(idx):
                    gidx = (idx + i0).astype(np.uint32)
                    chisq = chisq_at_points(hp, corr, su, norm, psds[ifo], cfg.f_low,
                                            cfg.chisq_bins, gidx, t0, fs, gates.get(ifo, []),
                                            cfg.gate_width_s, cfg.gate_taper_s,
                                            template_duration(mc, cfg.f_low), cfg.gate_aware_chisq,
                                            stilde=st, template_at=at, cache=stretch)
                    rest, chisq_rest = inherit_chisq(idx, chisq, rest, int(cfg.chisq_inherit_s * fs))
                    idx = np.concatenate([idx, rest])
                    red = np.concatenate([np.asarray(chisq), chisq_rest]) / (2 * cfg.chisq_bins - 2)
                    x[idx] = newsnr(x[idx], red).astype(np.float32)
                    n_chisq[ifo] += len(gidx)
            p = _pool(x, n_pool)
            n_on = len(p) if n_on is None else min(n_on, len(p))
            pooled[ifo].append(p)
    P = {ifo: np.stack([p[:n_on] for p in pooled[ifo]]) for ifo in ifos}   # (n_templates, n_bins)

    def network(shifts):
        tot, n_above = None, None
        for k, ifo in enumerate(ifos):
            a = P[ifo] if shifts[k] == 0 else np.roll(P[ifo], shifts[k], axis=1)
            tot = a.astype(np.float64) ** 2 if tot is None else tot + a ** 2
            if cfg.coinc_threshold > 0 and len(ifos) > 1:
                above = (a >= cfg.coinc_threshold).astype(np.int8)
                n_above = above if n_above is None else n_above + above
        net = np.sqrt(tot)
        if n_above is not None:
            net[n_above < 2] = 0.0           # coincidence: at least two detectors
        return net

    net = network([0] * len(ifos))
    it, ib = np.unravel_index(int(np.argmax(net)), net.shape)
    loud = float(net[it, ib])
    loud_gps = start + (ib + 0.5) * n_pool / fs
    rho_ifo = {ifo: float(P[ifo][it, ib]) for ifo in ifos}

    second = sorted(rho_ifo.values())[-2] if len(rho_ifo) > 1 else 0.0
    removed = cfg.hierarchical_removal and second >= cfg.removal_min_second_snr
    if removed:
        # a loud coincident candidate would otherwise enter every slide through
        # its single-detector SNRs (PyCBC "hierarchical removal"). Only for
        # candidates loud in >= 2 detectors: a single-detector glitch must stay
        # in the background, where its slid copies show it is not significant.
        w = max(int(round(cfg.removal_window_s * fs / n_pool)), 1)
        for ifo in ifos:
            P[ifo][:, max(ib - w, 0):ib + w + 1] = 0.0
    step = max(int(round(cfg.slide_step_s / (n_pool / fs))), 1)
    shifts = slide_shifts(len(ifos), n_on // step, cfg.n_slides)
    n_slides = len(shifts)
    bkg = [float(network([s * step for s in sh]).max()) for sh in shifts]
    p = targeted_pvalue(loud, bkg) if bkg else 1.0
    p_ext = extrapolated_pvalue(loud, bkg) if len(bkg) >= 50 else None
    reach = extrapolation_reach(loud, bkg) if bkg else None
    res = SubsegmentResult(start, end, ifos, loud, loud_gps, float(bank[it]), rho_ifo, bkg, p,
                            gates, f"{len(bank)} templates, {n_slides} slides, "
                            + ("no chi-square" if not cfg.chisq_bins else
                               f"newSNR ({cfg.chisq_bins}-bin chi-square at "
                               + ", ".join(f"{i}:{n_chisq[i]}" for i in ifos) + " points)")
                            + ", delays " + ", ".join(f"{i}:{delays[i] * 1e3:+.1f} ms" for i in ifos)
                            + (", one detector: no slides, no significance without off-source trials"
                               if len(ifos) == 1 else "")
                            + (", loudest removed from background" if removed else ""))
    res.p_value_extrapolated = p_ext
    res.extrapolation_reach = reach
    if reach is not None and reach > 3:
        res.notes += (f"; loudest is {reach:.0f} background spreads beyond the loudest slide: "
                      "extrapolated p-value only formal, quote p < 1/(n_slides+1)")
    return res


def _antenna(ifos, ra_deg, dec_deg, gps):
    import lal
    gmst = lal.GreenwichMeanSiderealTime(lal.LIGOTimeGPS(float(gps)))
    ra, dec = math.radians(ra_deg), math.radians(dec_deg)
    return {i: lal.ComputeDetAMResponse(lal.cached_detector_by_prefix[i].response, ra, dec, 0.0, gmst)
            for i in ifos}


def coherent_projector(sigmas: Sequence[float], fplus: Sequence[float],
                       fcross: Sequence[float]) -> np.ndarray:
    """Real projector onto span{sigma F+, sigma Fx} (detector space)."""
    w = np.stack([np.asarray(sigmas) * np.asarray(fplus), np.asarray(sigmas) * np.asarray(fcross)], 1)
    return w @ np.linalg.pinv(w.T @ w) @ w.T


def circular_projectors(sigmas: Sequence[float], fplus: Sequence[float], fcross: Sequence[float],
                        polarisation: str = "circular") -> list[np.ndarray]:
    """Projectors onto the network response to a circularly polarised signal.
    In LAL's convention the cross polarisation of a face-on system
    (inclination 0) is -i times the plus one, so its complex SNRs lie along
    sigma (F+ - i Fx); face-away (inclination pi): sigma (F+ + i Fx)."""
    out = []
    for name, sign in (("face_on", -1j), ("face_away", 1j)):
        if polarisation in ("circular", name):
            w = np.asarray(sigmas) * (np.asarray(fplus) + sign * np.asarray(fcross))
            out.append(np.outer(w, w.conj()) / np.vdot(w, w).real)
    if not out:
        raise ValueError(f"unknown polarisation {polarisation!r}")
    return out


def circular_snr_fraction(sigmas: Sequence[float], fplus: Sequence[float], fcross: Sequence[float],
                          inclination_rad: float, polarisation: str = "circular") -> float:
    """Fraction of the coherent SNR of a signal of that inclination kept by
    the circular statistic (the worst case over the polarisation angle)."""
    wp = np.asarray(sigmas) * np.asarray(fplus)
    wx = np.asarray(sigmas) * np.asarray(fcross)
    c = math.cos(inclination_rad)
    proj = circular_projectors(sigmas, fplus, fcross, polarisation)
    worst = 1.0
    for psi in np.linspace(0, math.pi / 2, 91):
        c2, s2 = math.cos(2 * psi), math.sin(2 * psi)
        s = 0.5 * (1 + c * c) * (c2 * wp + s2 * wx) - 1j * c * (-s2 * wp + c2 * wx)
        tot = np.vdot(s, s).real
        if tot > 0:
            worst = min(worst, max(np.vdot(s, P @ s).real for P in proj) / tot)
    return math.sqrt(max(worst, 0.0))


def prior_draws(cfg: "TargetedSearchConfig", seed: int = 0) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Draws (a_plus, a_cross, psi) from the EM prior: the joint distance and
    inclination samples of the request if present, else distance uniform in
    volume within ``distance_range_mpc`` and isotropic orientation within
    ``inclination_ranges_rad`` (all orientations if not given); polarisation
    angle uniform. Amplitudes in units of the template at 1 Mpc:
    a_plus = (1 + cos^2 i) / (2 D), a_cross = cos i / D."""
    rng = np.random.default_rng(seed)
    n = cfg.distance_prior_n
    if cfg.prior_samples:
        f = np.load(cfg.prior_samples)
        k = rng.integers(0, len(f["luminosity_distance"]), n)
        d, c = np.asarray(f["luminosity_distance"])[k], np.asarray(f["cos_iota"])[k]
    else:
        if not cfg.distance_range_mpc:
            raise ValueError("distance_prior needs distance_range_mpc or prior_samples")
        lo, hi = cfg.distance_range_mpc
        d = (lo ** 3 + rng.random(n) * (hi ** 3 - lo ** 3)) ** (1 / 3)
        ranges = cfg.inclination_ranges_rad or [(0.0, math.pi)]
        cr = np.array([[math.cos(b), math.cos(a)] for a, b in ranges])      # cos decreasing in i
        k = rng.choice(len(cr), n, p=(cr[:, 1] - cr[:, 0]) / (cr[:, 1] - cr[:, 0]).sum())
        c = cr[k, 0] + rng.random(n) * (cr[k, 1] - cr[k, 0])
    return 0.5 * (1 + c * c) / d, c / d, rng.random(n) * math.pi


def prior_lnl(Z: np.ndarray, sigmas: Sequence[float], fplus: Sequence[float], fcross: Sequence[float],
              draws: tuple[np.ndarray, np.ndarray, np.ndarray], chunk: int = 1024) -> np.ndarray:
    """ln of the likelihood ratio (signal from the EM source against Gaussian
    noise) of the complex SNRs ``Z`` (n_ifo, n_cand), marginalised over the
    prior draws and, analytically, the coalescence phase:
    ln mean_k I0(|s_k^H z|) exp(-|s_k|^2 / 2), with s_k the expected complex
    SNRs sigma_d (F+_d a_plus - i Fx_d a_cross) for draw k (F rotated by its
    polarisation angle)."""
    from scipy.special import ive, logsumexp
    ap, ax, psi = draws
    wp, wx = np.asarray(sigmas) * np.asarray(fplus), np.asarray(sigmas) * np.asarray(fcross)
    c2, s2 = np.cos(2 * psi), np.sin(2 * psi)
    up = ap[:, None] * (c2[:, None] * wp + s2[:, None] * wx)            # (n_draw, n_ifo), real
    ux = ax[:, None] * (-s2[:, None] * wp + c2[:, None] * wx)
    S = up - 1j * ux
    half = 0.5 * np.sum(np.abs(S) ** 2, axis=1)
    out = np.empty(Z.shape[1])
    for a in range(0, Z.shape[1], chunk):
        x = np.abs(S.conj() @ Z[:, a:a + chunk])                        # (n_draw, n_cand)
        out[a:a + chunk] = logsumexp(np.log(ive(0, x)) + x - half[:, None], axis=0) - math.log(len(ap))
    return out


def null_cut(rho_coh: np.ndarray, rho_null: np.ndarray, null_min: float = 5.25,
             null_grad: float = 0.2, null_step: float = 20.0) -> np.ndarray:
    """True where the candidate fails PyGRB's null-SNR cut."""
    thr = np.where(rho_coh < null_step, null_min, null_min + null_grad * (rho_coh - null_step))
    return rho_null > thr


STRETCH_BEFORE_S = 8.0          # stretch of the gated chi-square: before the template's start
STRETCH_AFTER_S = 2.0           # and after its merger


def _gated_chisq_stretch(chisq: np.ndarray, template_at, stilde, psd, kmin: int, kmax: int, nbins: int,
                         gidx: np.ndarray, t0: float, fs: float, gates: Sequence[float],
                         gate_width: float, gate_taper: float, tmax: float, hit_i: np.ndarray,
                         t_pt: np.ndarray, group_hz: float, cache: dict) -> None:
    """Gate-aware chi-square of the points ``hit_i`` (written into ``chisq``),
    computed on the stretch of data their template spans instead of the whole
    sub-segment.

    The filter output of a template h at sample n is dt * sum_m h[m] a[n + m],
    with a the data divided by the PSD, in the band, back in the time domain
    (computed once per detector and sub-segment, kept in ``cache``). The
    template is zero outside [-tmax, 0] around its merger, so only that
    stretch of a enters: the gated template, its normalisation, its
    equal-power bins and the per-bin outputs are computed with transforms of
    the length of the stretch (template duration + 11 s), whatever the length
    of the sub-segment. It is the same chi-square as over the whole
    sub-segment; the values differ slightly because the band-limited pieces
    of the template, which are not strictly limited in time, wrap around the
    stretch instead of around the sub-segment."""
    import scipy.fft as sfft
    N = 2 * (len(stilde) - 1)
    dt, df = 1.0 / fs, float(stilde.delta_f)
    reach = gate_width + gate_taper
    need = int(math.ceil((tmax + reach + 1.0 + STRETCH_BEFORE_S + STRETCH_AFTER_S) * fs))
    M = sfft.next_fast_len(need + need % 2, real=True)
    M += M % 2
    if M >= N:                                           # short sub-segment: the stretch is all of it
        M = N
    held = cache.get(id(stilde))
    if held is None:
        spec = np.zeros(N, dtype=np.complex128)
        spec[kmin:kmax] = stilde.numpy()[kmin:kmax] / psd.numpy()[kmin:kmax]
        held = cache[id(stilde)] = (stilde, sfft.ifft(spec) * N)      # stilde kept: its id stays unique
    a = held[1]
    dfc = fs / M
    kc0, kc1 = int(math.ceil(kmin * df / dfc)), M // 2
    hc = np.zeros(M // 2 + 1, dtype=np.complex128)
    got = np.asarray(template_at(dfc))[:M // 2 + 1]
    hc[:len(got)] = got
    h = sfft.irfft(hc, n=M) * M * dfc                    # the template around its merger, wrapped
    post = int(STRETCH_AFTER_S * fs)
    off = np.arange(M)
    off[post:] -= M                                      # sample offset from the merger
    tau = off * dt
    fc = np.arange(kc0, kc1) * dfc
    inv_psd = np.interp(fc, np.arange(kmin, kmax) * df, 1.0 / psd.numpy()[kmin:kmax])
    kk = np.arange(kc0, kc1)
    groups: dict[int, list[int]] = {}
    for i in hit_i:
        groups.setdefault(int(np.floor(t_pt[i] * group_hz)), []).append(int(i))
    for key, members in groups.items():
        tj = (key + 0.5) / group_hz
        mult = np.ones(M)
        for g in gates:
            sel = np.abs(tau + tj - g) < reach
            if sel.any():
                mult[sel] *= _gate_multiplier(tau[sel] + tj, g, gate_width, gate_taper)
        if mult.min() == 1.0:
            continue
        hg = sfft.rfft(h * mult)[kc0:kc1] * dt
        cum = np.cumsum(4.0 * dfc * np.abs(hg) ** 2 * inv_psd)
        sig2 = float(cum[-1])
        if sig2 <= 0:
            continue
        edges = np.append(np.searchsorted(cum, np.arange(nbins) * sig2 / nbins, side="right"), len(cum))
        nj = int(round((tj - t0) * fs))
        corr = np.conj(hg) * sfft.fft(a[(nj + off) % N])[kc0:kc1] / M
        p = gidx[members].astype(np.int64) - nj
        run = np.cumsum(corr[None, :] * np.exp(2j * np.pi * ((p[:, None] * kk[None, :]) % M) / M), axis=1)
        run = np.concatenate([np.zeros((len(p), 1), dtype=run.dtype), run], axis=1)
        qb = run[:, edges[1:]] - run[:, edges[:-1]]                       # filter output per bin
        q = run[:, -1]
        chisq[members] = (nbins * np.sum(np.abs(qb) ** 2, axis=1) - np.abs(q) ** 2) * (4.0 * df) ** 2 / sig2


def _pack(series: dict) -> dict:
    return {i: (x.numpy(), float(x.delta_f), float(x.epoch)) for i, x in series.items()}


def _coherent_part(args):
    """One process of a parallel coherent sub-segment: the templates ``its``."""
    from pycbc.types import FrequencySeries
    cfg, bank, ifos, stilde, psds, delays, gates, start, end, its = args
    unpack = lambda d: {i: FrequencySeries(a, delta_f=df, epoch=ep) for i, (a, df, ep) in d.items()}
    return _coherent_subsegment(replace(cfg, workers=1), bank, ifos, unpack(stilde), unpack(psds),
                                delays, gates, start, end, its=its)


def _coherent_parallel(cfg, bank, ifos, stilde, psds, delays, gates, start, end) -> list:
    """The templates of a coherent sub-segment shared between ``cfg.workers``
    processes (every n-th template each, so that the cost is balanced), each
    with one thread: the numerical libraries otherwise keep several cores
    busy for the work of one. Returns the partial results, to be merged."""
    import multiprocessing
    from concurrent.futures import ProcessPoolExecutor
    n = min(cfg.workers, len(bank))
    names = ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS")
    saved = {k: os.environ.get(k) for k in names}
    os.environ.update({k: "1" for k in names})            # read by the new processes at their start
    try:
        common = (cfg, list(bank), ifos, _pack(stilde), _pack(psds), delays, gates, start, end)
        with ProcessPoolExecutor(n, mp_context=multiprocessing.get_context("spawn")) as ex:
            return list(ex.map(_coherent_part, [common + (list(range(i, len(bank), n)),)
                                                for i in range(n)]))
    finally:
        for k, v in saved.items():
            os.environ.pop(k, None) if v is None else os.environ.__setitem__(k, v)


def _coherent_subsegment(cfg, bank, ifos, stilde, psds, delays, gates, start, end, its=None):
    from pycbc.events.ranking import newsnr
    from pycbc.types import FrequencySeries
    from pycbc.waveform import get_fd_waveform

    fs = cfg.sample_rate
    L = int(round((end - start) * fs))
    ant = _antenna(ifos, cfg.ra_deg, cfg.dec_deg, 0.5 * (start + end))
    fp = np.array([ant[i][0] for i in ifos])
    fx = np.array([ant[i][1] for i in ifos])
    step = max(int(round(cfg.slide_step_s * fs)), 1)
    shifts = [(0,) * len(ifos)] + slide_shifts(len(ifos), L // step, cfg.n_slides)
    sh = np.array(shifts, dtype=np.int64) * step                       # (n_slides+1, n_ifos) samples
    blk = max(int(round(cfg.removal_window_s * fs)), 1)
    n_blk = -(-L // blk)
    blockmax = np.zeros((len(shifts), n_blk))
    best = {"stat": 0.0}
    single = len(ifos) == 1                          # cfg.single_detector: nothing to coincide with
    min_coinc = 2 if cfg.coinc_threshold > 0 and not single else 1
    thr = cfg.coinc_threshold if cfg.coinc_threshold > 0 and not single else cfg.chisq_threshold
    n_chisq = {i: 0 for i in ifos}
    n_null_cut = 0
    t0 = None
    net_chisq = bool(cfg.chisq_bins) and cfg.coherent_chisq == "network"
    has_null = len(ifos) >= 3 or cfg.polarisation != "free"    # circular: one null even with 2
    draws = prior_draws(cfg) if cfg.distance_prior else None
    # positions tried: the central one, and with sky_radius_deg those around it (shifts of the SNR series)
    sky = (sky_offsets(ifos, cfg.ra_deg, cfg.dec_deg, 0.5 * (start + end), cfg.sky_radius_deg, fs,
                       cfg.sky_step_samples)
           if cfg.sky_radius_deg > 0 and len(ifos) > 1 else [(cfg.ra_deg, cfg.dec_deg, (0,) * len(ifos))])
    sky_off = np.array([o for _, _, o in sky], dtype=np.int64)        # (n_sky, n_ifos) samples
    sky_ant = [(fp, fx)]
    for ra_p, dec_p, _ in sky[1:]:
        a = _antenna(ifos, ra_p, dec_p, 0.5 * (start + end))
        sky_ant.append((np.array([a[i][0] for i in ifos]), np.array([a[i][1] for i in ifos])))
    stretch: dict = {}                               # data prepared for the gated chi-square
    # sample n of a detector's SNR is the detector time start + delay + n / fs
    gmask = [gate_mask(gates.get(i, []), start + delays[i], L, fs, cfg.gate_width_s + cfg.gate_taper_s)
             if cfg.gate_veto else None for i in ifos]
    pol_note = ""
    if cfg.polarisation != "free":
        pol_note = f", {cfg.polarisation.replace('_', '-')} polarisation"
        if cfg.viewing_angle_max_deg is not None:
            v = cfg.viewing_angle_max_deg
            fr = [circular_snr_fraction(np.ones(len(ifos)), fp, fx, math.radians(x), cfg.polarisation)
                  for x in {"face_on": (v,), "face_away": (180 - v,)}.get(cfg.polarisation, (v, 180 - v))]
            pol_note += (f" (keeps >= {100 * min(fr):.1f} % of the SNR up to a viewing angle of "
                         f"{cfg.viewing_angle_max_deg:.0f} deg, equal detector sensitivities)")
    todo = range(len(bank)) if its is None else its
    if its is None and cfg.workers > 1 and len(bank) > 1:
        for bm, b, nc, nn in _coherent_parallel(cfg, bank, ifos, stilde, psds, delays, gates, start, end):
            np.maximum(blockmax, bm, out=blockmax)
            if b["stat"] > best["stat"] or (b["stat"] == best["stat"] and b["stat"] > 0
                                             and b["it"] < best["it"]):
                best = b                             # as in one process: the first template wins a tie
            n_null_cut += nn
            for i in ifos:
                n_chisq[i] += nc[i]
        todo = ()
    for it in todo:
        mc = bank[it]
        m1, m2 = _masses(mc, cfg.mass_ratio)
        nb = (pygrb_chisq_bins(mc, cfg.mass_ratio) if cfg.coherent_chisq_bins == "pygrb"
              else (cfg.chisq_bins or 0))
        dof = 2 * nb - 2
        z, sig, chi = [], [], []
        base = None
        for ifo in ifos:
            st = stilde[ifo]
            if base is None or len(base) != len(st):         # one waveform for the detectors
                base, _ = get_fd_waveform(approximant="TaylorF2", mass1=m1, mass2=m2,
                                          spin1z=cfg.spin1z, spin2z=cfg.spin2z,
                                          delta_f=st.delta_f, f_lower=cfg.f_low)
                base.resize(len(st))
                freqs = np.arange(len(st)) * float(st.delta_f)
            t0 = float(st.start_time)
            x = (start + delays[ifo] - t0) * fs
            i0 = int(round(x))
            tau = (x - i0) / fs                     # fractional delay: shift the template
            hp = FrequencySeries(base.numpy() * np.exp(-2j * np.pi * freqs * tau),
                                 delta_f=st.delta_f, copy=False)
            at = (lambda d, m1=m1, m2=m2, tau=tau: (lambda w: w.numpy() * np.exp(
                -2j * np.pi * w.sample_frequencies.numpy() * tau))(get_fd_waveform(
                    approximant="TaylorF2", mass1=m1, mass2=m2, spin1z=cfg.spin1z, spin2z=cfg.spin2z,
                    delta_f=d, f_lower=cfg.f_low)[0])) if cfg.gate_chisq_stretch else None
            su, corr, norm = _matched_filter(hp.numpy(), st, psds[ifo], cfg.f_low)
            zi = (su[i0:i0 + L] * norm).astype(np.complex64)
            # chi-square array: the expected value (reduced 1) where not computed
            ci = np.full(L, float(dof), dtype=np.float32) if net_chisq else None
            if cfg.chisq_bins:
                a = np.abs(zi)
                idx, rest = chisq_points(a, cfg.chisq_threshold, cfg.max_chisq_points)
                if len(idx):
                    gidx = (idx + i0).astype(np.uint32)
                    chisq = chisq_at_points(hp, corr, su, norm, psds[ifo], cfg.f_low,
                                            nb, gidx, t0, fs, gates.get(ifo, []),
                                            cfg.gate_width_s, cfg.gate_taper_s,
                                            template_duration(mc, cfg.f_low), cfg.gate_aware_chisq,
                                            stilde=st, template_at=at, cache=stretch)
                    n_chisq[ifo] += len(idx)
                    rest, chisq_rest = inherit_chisq(idx, chisq, rest, int(cfg.chisq_inherit_s * fs))
                    idx = np.concatenate([idx, rest])
                    chisq = np.concatenate([np.asarray(chisq, dtype=float), chisq_rest])
                    if net_chisq:
                        ci[idx] = np.maximum(chisq, 0.0).astype(np.float32)
                    else:
                        zi[idx] *= (newsnr(a[idx], chisq / dof) / a[idx]).astype(np.float32)
            z.append(zi)
            chi.append(ci)
            sig.append(4 * st.delta_f / norm)       # sqrt(sigmasq): matched_filter_core's norm
        projs = [[coherent_projector(sig, a, b)] if cfg.polarisation == "free"
                 else circular_projectors(sig, a, b, cfg.polarisation) for a, b in sky_ant]
        above = [np.flatnonzero(np.abs(zi) >= thr) for zi in z]
        for k, ip in ((k, ip) for k in range(len(shifts)) for ip in range(len(sky))):
            sk = sh[k] + sky_off[ip]                 # the slide and the sky position: one shift per detector
            proj, (fp, fx) = projs[ip], sky_ant[ip]
            pos = np.concatenate([(a + sk[d]) % L for d, a in enumerate(above)])
            if not len(pos):
                continue
            u, c = np.unique(pos, return_counts=True)
            cand = u[c >= min_coinc]
            for d, gm in enumerate(gmask):           # no candidate inside a gate of one of its detectors
                if gm is not None and len(cand):
                    cand = cand[~gm[(cand - sk[d]) % L]]
            if not len(cand):
                continue
            Z = np.stack([z[d][(cand - sk[d]) % L] for d in range(len(ifos))])   # (n_ifo, n_cand)
            net2 = np.sum(np.abs(Z) ** 2, axis=0)
            coh2 = np.max([np.real(np.einsum("ic,ij,jc->c", Z.conj(), P, Z)) for P in proj], axis=0)
            coh = np.sqrt(np.clip(coh2, 0, None))
            null = np.sqrt(np.clip(net2 - coh2, 0, None))
            stat = coh.copy()
            chir = None
            if net_chisq:            # PyGRB: one chi-square over the network reweights the coherent SNR
                C = np.stack([chi[d][(cand - sk[d]) % L] for d in range(len(ifos))])
                chir = C.sum(axis=0) / (dof * len(ifos))
                stat = np.asarray(newsnr(coh, chir), dtype=float)
            if has_null:
                cut = null_cut(coh, null, cfg.null_min, cfg.null_grad, cfg.null_step)
                stat[cut] = 0.0
                if k == 0:
                    n_null_cut += int(cut.sum())
            lnl = None
            if draws is not None:    # EM distance and inclination: marginal likelihood as the statistic
                sel = np.flatnonzero(stat >= cfg.distance_prior_floor)
                lnl = np.zeros(len(stat))
                if len(sel):
                    lnl[sel] = prior_lnl(Z[:, sel], sig, fp, fx, draws)
                    scale = stat[sel] / np.maximum(coh[sel], 1e-9)       # chi-square reweighting kept
                    new = np.sqrt(2 * np.clip(lnl[sel], 0, None)) * scale
                stat = np.zeros(len(stat))
                if len(sel):
                    stat[sel] = new
            np.maximum.at(blockmax[k], cand // blk, stat)
            if k == 0:
                j = int(np.argmax(stat))
                if stat[j] > best["stat"]:
                    wc = np.asarray(sig) * (fp - 1j * fx)
                    wa = np.asarray(sig) * (fp + 1j * fx)
                    d_eff = min(np.vdot(w, w).real / max(abs(np.vdot(w, Z[:, j])), 1e-12)
                                for w in (wc, wa))
                    best = {"stat": float(stat[j]), "it": it, "ib": int(cand[j]), "sky": ip,
                            "lnl": float(lnl[j]) if lnl is not None else None, "d_eff": float(d_eff),
                            "coh": float(coh[j]), "null": float(null[j]),
                            "chir": float(chir[j]) if chir is not None else None,
                            "net": float(np.sqrt(net2[j])),
                            "rho_ifo": {i: float(abs(Z[d, j])) for d, i in enumerate(ifos)}}
    if its is not None:                              # one process of a parallel sub-segment
        return blockmax, best, n_chisq, n_null_cut
    loud = best["stat"]
    if loud > 0:
        ib, rho_ifo = best["ib"], best["rho_ifo"]
        loud_gps, loud_mc = start + ib / fs, float(bank[best["it"]])
    else:
        ib, rho_ifo, loud_gps, loud_mc = 0, {}, start, 0.0
    second = sorted(rho_ifo.values())[-2] if len(rho_ifo) > 1 else 0.0
    removed = loud > 0 and cfg.hierarchical_removal and second >= cfg.removal_min_second_snr
    unremoved = [float(b.max()) for b in blockmax[1:]] if removed else []
    bkg = []
    for k in range(1, len(shifts)):
        b = blockmax[k].copy()
        if removed:
            for d in range(len(ifos)):
                c = ((ib + sh[k, d]) % L) // blk
                b[max(c - 1, 0):c + 2] = 0.0
        bkg.append(float(b.max()))
    p = targeted_pvalue(loud, bkg) if bkg else 1.0
    p_ext = extrapolated_pvalue(loud, bkg) if len(bkg) >= 50 else None
    reach = extrapolation_reach(loud, bkg) if bkg else None
    res = SubsegmentResult(start, end, ifos, loud, loud_gps, loud_mc, rho_ifo, bkg, p, gates,
                           f"coherent, {len(bank)} templates, {len(bkg)} slides, "
                           + ("no chi-square" if not cfg.chisq_bins else
                              ("coherent SNR reweighted by the network chi-square"
                               if net_chisq else "per-detector newSNR")
                              + f" ({'PyGRB-rule' if cfg.coherent_chisq_bins == 'pygrb' else cfg.chisq_bins}"
                              f"-bin{', gate-aware' if cfg.gate_aware_chisq else ''} chi-square at "
                              + ", ".join(f"{i}:{n_chisq[i]}" for i in ifos) + " points)")
                           + pol_note
                           + ((", ranked by the likelihood marginalised over the EM distance and "
                               "inclination prior ("
                               + ("joint samples" if cfg.prior_samples else
                                  f"{cfg.distance_range_mpc[0]:.0f}-{cfg.distance_range_mpc[1]:.0f} Mpc")
                               + f", candidates above {cfg.distance_prior_floor:g})")
                              if cfg.distance_prior else "")
                           + (f", {n_null_cut} zero-lag samples failed the null cut"
                              if has_null else
                              ", one detector: no null stream, no slides, no significance without "
                              "off-source trials" if single else ", 2 detectors: no null stream")
                           + ", delays " + ", ".join(f"{i}:{delays[i] * 1e3:+.1f} ms" for i in ifos)
                           + (", loudest removed from background" if removed else "")
                           + (f", {len(sky)} sky positions within {cfg.sky_radius_deg:g} deg"
                              if cfg.sky_radius_deg > 0 else ""),
                           statistic="coherent")
    if cfg.sky_radius_deg > 0:
        res.n_sky = len(sky)
        if loud > 0:
            res.loudest_ra_dec_deg = [float(x) for x in sky[best.get("sky", 0)][:2]]
    res.background_unremoved = unremoved
    if loud > 0:
        res.loudest_rho_coh, res.loudest_rho_null = best["coh"], best["null"]
        res.loudest_rho_network = best["net"]
        res.loudest_chisq_r = best.get("chir")
        res.loudest_prior_lnl = best.get("lnl")
        res.loudest_distance_circular_mpc = best.get("d_eff")
    res.p_value_extrapolated = p_ext
    res.extrapolation_reach = reach
    if reach is not None and reach > 3:
        res.notes += (f"; loudest is {reach:.0f} background spreads beyond the loudest slide: "
                      "extrapolated p-value only formal, quote p < 1/(n_slides+1)")
    return res


def offsource_windows(cfg: TargetedSearchConfig, length: float, n: int) -> list[tuple[float, float]]:
    """``n`` windows of ``length`` s outside the whole on-source window,
    alternately before and after it, ``offsource_gap_s`` away from it and
    from each other's neighbours (PyGRB-style off-source trials)."""
    out, k_before, k_after = [], 0, 0
    for i in range(n):
        if i % 2 == 0:
            b = cfg.gps_start - cfg.offsource_gap_s - k_before * length
            out.append((b - length, b))
            k_before += 1
        else:
            a = cfg.gps_end + cfg.offsource_gap_s + k_after * length
            out.append((a, a + length))
            k_after += 1
    return out


def offsource_background(cfg: TargetedSearchConfig, bank: Sequence[float], fetch: StrainFetcher,
                         length: float, n: int, ifos: Optional[Sequence[str]] = None) -> list[float]:
    """Loudest zero-lag network statistic in each off-source trial of the
    same length and sky position as an on-source sub-segment. Unlike time
    slides, this samples the real non-stationarity of the data around the
    window (at the cost of a full matched filter per trial). Trials with
    fewer than two detectors are skipped. ``ifos``: the single detector of the
    on-source sub-segment; the trials are then searched with that detector
    alone, also where others have data, so that they measure the same thing."""
    c = replace(cfg, n_slides=0) if ifos is None else replace(cfg, n_slides=0, ifos=tuple(ifos))
    out = []
    for a, b in offsource_windows(cfg, length, n):
        r = search_subsegment(c, bank, fetch, a, b)
        if len(r.ifos) >= (2 if ifos is None else 1):
            out.append(r.loudest_rho_net)
    return out


def subsegment_pvalue(r: "SubsegmentResult", min_slides: int = 20) -> float:
    """p-value of one sub-segment. With off-source trials, the more
    conservative of the slide and off-source p-values; when the window is too
    short for ``min_slides`` time slides (a GRB window of a few seconds), the
    off-source trials alone, as in PyGRB."""
    if r.p_value_offsource is None:
        return r.p_value
    if len(r.background) < min_slides:
        return r.p_value_offsource
    return max(r.p_value, r.p_value_offsource)


def run(cfg: TargetedSearchConfig, fetch: StrainFetcher, out_dir: Optional[str | Path] = None,
        bank: Optional[Sequence[float]] = None, progress: bool = True,
        on_progress=None) -> TargetedSearchResult:
    bank = list(bank) if bank is not None else build_bank(
        cfg.mchirp_min, cfg.mchirp_max, cfg.f_low, cfg.min_match, cfg.sample_rate, cfg.max_templates,
        mass_ratio=cfg.mass_ratio)
    fetch = with_injections(cfg, fetch)
    edges = np.arange(cfg.gps_start, cfg.gps_end, cfg.subsegment_s).tolist() + [cfg.gps_end]
    subs = []
    short = cfg.gps_end - cfg.gps_start < 16       # e.g. a GRB window [-5, +1] s: search it whole
    n_sub = sum(1 for a, b in zip(edges[:-1], edges[1:]) if b - a >= 16 or short)
    for a, b in zip(edges[:-1], edges[1:]):
        if b - a < 16 and not short:               # leftover piece of a long window
            continue
        r = search_subsegment(cfg, bank, fetch, a, b)
        if cfg.n_offsource > 0 and (len(r.ifos) >= 2 or (cfg.single_detector and len(r.ifos) == 1)):
            r.offsource = offsource_background(cfg, bank, fetch, b - a, cfg.n_offsource,
                                               ifos=r.ifos if len(r.ifos) == 1 else None)
            if r.offsource:
                r.p_value_offsource = targeted_pvalue(r.loudest_rho_net, r.offsource)
                r.notes += f"; {len(r.offsource)} off-source trials"
        subs.append(r)
        if on_progress is not None:                # logbook (raven_kn.journal.RunLog)
            on_progress(len(subs), n_sub, r)
        if progress:
            print(f"[{a:.0f}, {b:.0f}] rho_net={r.loudest_rho_net:.2f} at {r.loudest_gps:.2f} "
                  f"Mc={r.loudest_mchirp:.4f} p={r.p_value:.4f}"
                  + (f" p_off={r.p_value_offsource:.3f}" if r.p_value_offsource is not None else "")
                  + f" {r.notes}", flush=True)
    valid = [s for s in subs if s.background or s.offsource]
    p_all = combine_subsegments([subsegment_pvalue(s, cfg.min_slides) for s in valid]) \
        if valid else 1.0
    best = max(subs, key=lambda s: s.loudest_rho_net) if subs else None
    loudest = asdict(best) if best else {}
    loudest.pop("background", None)
    loudest.pop("offsource", None)
    res = TargetedSearchResult(asdict(cfg), len(bank), subs, p_all, loudest)
    if hasattr(fetch, "provenance"):               # a datasource.DataSource: record what was used
        from .datasource import segment_summary
        seg = segment_summary(fetch, cfg.ifos, cfg.gps_start, cfg.gps_end)
        t = loudest.get("loudest_gps")
        res.data = {**fetch.provenance(), "window": seg,
                    "loudest_in_cat2": [i for i, s in seg.items() if t is not None and
                                        any(a <= t < b for a, b in s.get("cat2", []))]}
    if out_dir is not None:
        out = Path(out_dir)
        out.mkdir(parents=True, exist_ok=True)
        res.to_json(out / f"{cfg.label}_targeted_result.json")
    return res


def merge_results(paths: Sequence[str | Path], label: str, out_dir: str | Path, gps_start: float,
                  gps_end: float, skipped: Sequence[dict] = (), min_slides: int = 20) -> TargetedSearchResult:
    """One result from those of the pieces of a window searched separately
    (:mod:`raven_kn.launch`): their sub-segments in order of time, the p-value
    combined over them with the trials factor, the loudest of all, exactly as
    :func:`run` does for the sub-segments of one process. ``skipped``: the
    pieces not searched and why, kept in the result. Written as
    ``<label>_targeted_result.json`` in ``out_dir``."""
    parts = [json.loads(Path(p).read_text()) for p in paths]
    names = set(SubsegmentResult.__dataclass_fields__)
    subs = sorted((SubsegmentResult(**{k: v for k, v in d.items() if k in names})
                   for part in parts for d in part["subsegments"]), key=lambda x: x.gps_start)
    valid = [x for x in subs if x.background or x.offsource]
    p_all = combine_subsegments([subsegment_pvalue(x, min_slides) for x in valid]) if valid else 1.0
    best = max(subs, key=lambda x: x.loudest_rho_net) if subs else None
    loudest = asdict(best) if best else {}
    loudest.pop("background", None)
    loudest.pop("offsource", None)
    cfg = {**(parts[0]["config"] if parts else {}), "gps_start": gps_start, "gps_end": gps_end,
           "label": label}
    data = {k: v for k, v in ((parts[0].get("data") or {}) if parts else {}).items()
            if k not in ("window", "loudest_in_cat2")}
    data.update(pieces=len(parts), skipped=list(skipped),
                loudest_in_cat2=sorted({i for part in parts if part.get("loudest", {}).get("loudest_gps")
                                        == loudest.get("loudest_gps")
                                        for i in (part.get("data") or {}).get("loudest_in_cat2", [])}))
    res = TargetedSearchResult(cfg, max((part["bank_size"] for part in parts), default=0), subs, p_all,
                               loudest, data)
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    res.to_json(out / f"{label}_targeted_result.json")
    return res
