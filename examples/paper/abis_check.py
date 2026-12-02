"""Block A bis, check of the runs without EM prior: the relative-binning likelihood against the exact one.

For one injection, the two likelihoods are computed at the reference point of the relative binning and
at points away from it: the median of a posterior that went to the lower bound of the distance, and the
same point at larger distances. Run in a job directory holding req.json, inj.json, cand.json and the
frames (as abis_job.sh):

    python abis_check.py H1.gwf L1.gwf V1.gwf '<json of chirp_mass, mass_ratio, chi_1, chi_2, theta_jn>'
"""
import json
import sys

import bilby

from raven_kn.targeted.pe import _interferometers, _plain_generator, em_priors, maximise
from raven_kn.targeted.search import TargetedSearchConfig, file_fetcher, read_injections, with_injections

files = {i: f"{f}:{i}:GWOSC-4KHZ_R1_STRAIN" for i, f in zip(("H1", "L1", "V1"), sys.argv[1:4])}
away = json.loads(sys.argv[4])
cfg = TargetedSearchConfig.from_request("req.json", statistic="coherent")
cfg.injections = read_injections("inj.json", cfg.ra_deg, cfg.dec_deg)
fetch = with_injections(cfg, file_fetcher(files, cfg.sample_rate))
cand = json.load(open("cand.json"))["loudest"]
ifos, duration, approximant = list(cand["loudest_rho_ifo"]), 64.0, "IMRPhenomD"
ifo_list = _interferometers(cfg, fetch, ifos, cand["loudest_gps"], duration, 0.875 * cfg.sample_rate / 2, 1024.0)
ml = maximise(cfg, ifo_list, cand["loudest_mchirp"], cand["loudest_gps"], duration, approximant)
fid = dict(ml["parameters"])
priors = em_priors(cfg, fid["chirp_mass"], fid["geocent_time"], em=False)
wg = bilby.gw.WaveformGenerator(
    duration=duration, sampling_frequency=cfg.sample_rate,
    frequency_domain_source_model=bilby.gw.source.lal_binary_black_hole_relative_binning,
    parameter_conversion=bilby.gw.conversion.convert_to_lal_binary_black_hole_parameters,
    waveform_arguments=dict(waveform_approximant=approximant, reference_frequency=cfg.f_low,
                            minimum_frequency=cfg.f_low))
fast = bilby.gw.likelihood.RelativeBinningGravitationalWaveTransient(
    interferometers=ifo_list, waveform_generator=wg, priors=priors, fiducial_parameters=fid,
    update_fiducial_parameters=False)
exact = bilby.gw.likelihood.GravitationalWaveTransient(ifo_list, _plain_generator(cfg, duration, approximant))


def both(p):
    out = []
    for like in (fast, exact):
        like.parameters.update(p)
        out.append(float(like.log_likelihood_ratio()))
    return out


print("maximum of the exact likelihood: ln L = %.1f, SNR %.1f, at" % (ml["log_likelihood_ratio"], ml["snr"]),
      {k: round(v, 4) for k, v in fid.items()}, flush=True)
rows = [("reference point", fid)]
for d in (300.0, 100.0, 30.0, 10.0, 3.0, 1.0):
    rows.append((f"reference point, at {d:g} Mpc", {**fid, "luminosity_distance": d}))
for frac in (1e-4, 1e-3, 5e-3):
    rows.append((f"reference point, chirp mass +{100 * frac:g} %", {**fid, "chirp_mass": fid["chirp_mass"] * (1 + frac)}))
for d in (300.0, 100.0, 30.0, 10.0, 3.0, 1.0):
    rows.append((f"point of the failed posterior, at {d:g} Mpc", {**fid, **away, "luminosity_distance": d}))
print("| point | ln L, relative binning | ln L, exact |\n|---|---|---|")
for name, p in rows:
    a, b = both(p)
    print(f"| {name} | {a:.1f} | {b:.1f} |", flush=True)
