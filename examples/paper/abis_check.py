"""Block A bis, check of the likelihoods: the relative binning and the multibanded likelihood against the exact one.

For one injection: value and cost of the exact likelihood, of the relative binning (Bilby's default
bins and finer ones) and of the multibanded likelihood, at the reference point of the relative binning,
at the medians of the posteriors already obtained for the injection (where the runs without EM prior
ended), at the point of away.json if there is one, and at draws of the prior without EM prior.

    python abis_check.py <directory of the injection in runs_abis> <directory of the frames> H1.gwf L1.gwf V1.gwf

On a node: abis_check.sub. On two nodes of CIT (2026-12-04) the exact likelihood takes 20 and 44 ms, the
multibanded one 1.7 and 3.1 ms, the relative binning 0.6 and 1.3 ms with Bilby's 61 bins and twice that
with 1525. Only the relative binning with the default bins departs from the exact one: by hundreds in ln L
at a quarter of the distance of the signal, by 30 inside the EM distance interval of s06_i01.
"""
import json
import sys
import time
from pathlib import Path

import bilby
import numpy as np

from raven_kn.targeted.pe import _interferometers, _plain_generator, em_priors, maximise
from raven_kn.targeted.search import TargetedSearchConfig, file_fetcher, read_injections, with_injections

bilby.core.utils.logger.setLevel("WARNING")
d, frames = Path(sys.argv[1]).resolve(), Path(sys.argv[2])
tag = d.name
files = {i: f"{frames / f}:{i}:GWOSC-4KHZ_R1_STRAIN" for i, f in zip(("H1", "L1", "V1"), sys.argv[3:6])}
cfg = TargetedSearchConfig.from_request(str(d / "req.json"), statistic="coherent")
cfg.injections = read_injections(str(d / "inj.json"), cfg.ra_deg, cfg.dec_deg)
fetch = with_injections(cfg, file_fetcher(files, cfg.sample_rate))
cand = json.load(open(d / "cand.json"))["loudest"]
ifos, duration, approximant = list(cand["loudest_rho_ifo"]), 64.0, "IMRPhenomD"
ifo_list = _interferometers(cfg, fetch, ifos, cand["loudest_gps"], duration, 0.875 * cfg.sample_rate / 2, 1024.0)
t0 = time.time()
ml = maximise(cfg, ifo_list, cand["loudest_mchirp"], cand["loudest_gps"], duration, approximant)
print("maximise: %.0f s; ln L = %.1f, SNR %.1f, at" % (time.time() - t0, ml["log_likelihood_ratio"], ml["snr"]),
      {k: round(v, 5) for k, v in ml["parameters"].items()}, flush=True)
fid = dict(ml["parameters"])
priors = em_priors(cfg, fid["chirp_mass"], fid["geocent_time"], em=False)
wa = dict(waveform_approximant=approximant, reference_frequency=cfg.f_low, minimum_frequency=cfg.f_low)


def gen(model):
    return bilby.gw.WaveformGenerator(
        duration=duration, sampling_frequency=cfg.sample_rate, frequency_domain_source_model=model,
        parameter_conversion=bilby.gw.conversion.convert_to_lal_binary_black_hole_parameters,
        waveform_arguments=dict(wa))


def rb(chi, eps):
    return bilby.gw.likelihood.RelativeBinningGravitationalWaveTransient(
        interferometers=ifo_list, waveform_generator=gen(bilby.gw.source.lal_binary_black_hole_relative_binning),
        priors=priors.copy(), fiducial_parameters=dict(fid), update_fiducial_parameters=False, chi=chi, epsilon=eps)


def mb(**kw):
    return bilby.gw.likelihood.MBGravitationalWaveTransient(
        interferometers=ifo_list, waveform_generator=gen(bilby.gw.source.binary_black_hole_frequency_sequence),
        priors=priors.copy(), **kw)


likes = {"exact": bilby.gw.likelihood.GravitationalWaveTransient(ifo_list, _plain_generator(cfg, duration, approximant))}
for name, make in (("rb chi=1 eps=0.5", lambda: rb(1, 0.5)), ("rb chi=5 eps=0.1", lambda: rb(5, 0.1)),
                   ("rb chi=30 eps=0.05", lambda: rb(30, 0.05)), ("mb acc=5", lambda: mb()),
                   ("mb acc=10", lambda: mb(accuracy_factor=10))):
    try:
        t0 = time.time()
        likes[name] = make()
        n = getattr(likes[name], "number_of_bins", None) or len(getattr(likes[name], "banded_frequency_points", []))
        print(f"{name}: set up in {time.time() - t0:.1f} s, {n} frequency points or bins", flush=True)
    except Exception as e:                                             # noqa: BLE001
        print(f"{name}: FAILED {type(e).__name__}: {e}", flush=True)
print("exact:", int(sum(i.frequency_mask.sum() for i in ifo_list) / len(ifo_list)), "frequency points per detector")


def val(like, p):
    like.parameters.update(p)
    return float(like.log_likelihood_ratio())


# points: the reference, and where the posteriors of the relative binning ended
points = [("reference point", fid)]
for dd in (100.0, 30.0):
    points.append((f"reference point, at {dd:g} Mpc", {**fid, "luminosity_distance": dd}))
for frac in (1e-3, 3e-3, 1e-2):
    points.append((f"reference point, chirp mass +{100 * frac:g} %", {**fid, "chirp_mass": fid["chirp_mass"] * (1 + frac)}))
for f in sorted(d.glob(f"{tag}*_pe_summary.json")):
    s = json.loads(f.read_text())["posterior"]
    away = {k: s[k]["median"] for k in ("chirp_mass", "mass_ratio", "chi_1", "chi_2", "theta_jn", "luminosity_distance")}
    name = f.name.replace(tag + "_", "").replace("_pe_summary.json", "")
    p = {**fid, **away}
    points.append((f"median of {name} ({away['luminosity_distance']:.0f} Mpc)", p))
    # the phase, polarisation and time the relative binning prefers there (the summary does not keep them)
    like, best = likes["rb chi=1 eps=0.5"], (-np.inf, None)
    for psi in np.linspace(0, np.pi, 6, endpoint=False):
        for ph in np.linspace(0, np.pi, 12, endpoint=False):
            for dt in np.linspace(-4e-3, 4e-3, 17):
                q = {**p, "psi": float(psi), "phase": float(ph), "geocent_time": fid["geocent_time"] + float(dt)}
                v = val(like, q)
                if v > best[0]:
                    best = (v, q)
    points.append((f"same, phase, polarisation and time as the relative binning prefers", best[1]))
    for dd in (300.0,):
        points.append((f"same, at {dd:g} Mpc", {**best[1], "luminosity_distance": dd}))
if (d / "away.json").exists():
    away = json.loads((d / "away.json").read_text())
    for dd in (100.0, 30.0):
        points.append((f"away.json, at {dd:g} Mpc", {**fid, **away, "luminosity_distance": dd}))
rng = np.random.default_rng(1)
for k in range(6):                                                     # draws of the prior
    s = priors.sample()
    points.append((f"prior draw {k} ({s['luminosity_distance']:.0f} Mpc)", {**fid, **{x: s[x] for x in (
        "chirp_mass", "mass_ratio", "chi_1", "chi_2", "theta_jn", "psi", "phase", "luminosity_distance", "geocent_time")}}))
names = list(likes)
print("\n| point | " + " | ".join(names) + " |\n|" + "---|" * (len(names) + 1))
for name, p in points:
    print(f"| {name} | " + " | ".join(f"{val(likes[n], p):.1f}" for n in names) + " |", flush=True)

# cost of one evaluation (a new waveform each time)
print("\n| likelihood | ms per evaluation |\n|---|---|")
for n in names:
    ts = []
    for k in range(12):
        p = {**fid, "chirp_mass": fid["chirp_mass"] * (1 + 1e-5 * (k + 1)), "mass_ratio": 0.8 + 0.01 * k}
        t0 = time.perf_counter()
        val(likes[n], p)
        ts.append(time.perf_counter() - t0)
    print(f"| {n} | {1e3 * np.median(ts[2:]):.1f} |", flush=True)
