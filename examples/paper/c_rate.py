"""How many binary neutron stars a year fall in the gap: the kilonova is seen and passes the kilonova
test of the pipeline, and the all-sky searches do not find the merger.

The link missing from the chain of the paper (`TODO.md`, "Missing from the chain"). Three inputs, all
existing:

* the LVK observing-scenario simulation (Zenodo 10.5281/zenodo.18709319): `injections.xml` of a scenario
  holds the whole simulated population (10^6 mergers, each mass pair out to the distance where one
  detector can reach an SNR of 1), not only the events detected; its header gives the rate density the
  10^6 mergers stand for in one year;
* the kilonova injection study (`examples/injections`): for each simulated kilonova its true light curve at
  the epochs of its survey (`truth_in.json`, `truth_out.json`), kept or not by the study;
* the kilonova test of the pipeline (`raven_kn.treatment.kilonova_evidence`), replayed epoch by epoch as in
  block D.

    python c_rate.py kn     --out runs_rate --study ../injections          (needs raven_kn; minutes)
    python c_rate.py gw     --out runs_rate --data runs_rate/scen --scenario O4-HLV   (needs lal; on CIT)
    python c_rate.py report --out runs_rate --scenarios O4-HLV O5a-HLV

`kn`: every simulated kilonova is moved to a grid of distances (its magnitudes shifted by the distance
modulus, same epochs, bands and depths, new photometric noise), and asked: is it kept by the study (3
detections in the first days), does it pass the test. This gives the probability that a kilonova at a
distance is seen and passes, for a field that the survey observes.

`gw`: optimal SNR of each simulated binary neutron star in each detector (inspiral amplitude, the PSD of
the scenario from 25 Hz to the last stable orbit), checked against the SNR the simulation recorded for
the events it detected.

`report`: the mergers of a year, with every combination of detectors on or off (duty cycle of the
simulation). All-sky searches find a merger in two ways, as in `g_reach.py`: optimal network SNR of 8 or
more, or with the probability that an event of that SNR is a significant alert in the public O4
catalogue. The targeted search finds it above a threshold on the same SNR, a parameter here since block
G has not measured it, with two detectors on or more.
"""
import argparse
import json
import math
import re
from pathlib import Path

import numpy as np

CATALOGUE = ((7, 0.0), (8, 0.09), (9, 0.31), (10, 0.65), (11, 0.90), (12, 0.94), (1e9, 0.97))   # as g_reach.py
NS_MAX = 3.0                       # Msun, source frame, as in the simulation's own classification
THRESHOLDS = (8.0, 7.5, 7.0, 6.5, 6.0, 5.5)
D_GRID = np.geomspace(20.0, 1000.0, 35)
MTSUN, C_SI, MPC = 4.925490947e-6, 299792458.0, 3.0856775814913674e22
RATE_BNS = (96.0, 37.0, 214.0)     # Gpc^-3 yr^-1: median and 90 % interval of the simulation (its summary: 96 +118 -59)


# ---------------------------------------------------------------- kilonova side

FILTERS = {"ps1::g": "g", "ps1::r": "r", "ps1::i": "i"}
ZTF = {"name": "ZTF", "depth": 21.5, "cadence_d": 1.0, "lost": 0.3, "bands_per_epoch": 3}
RUBIN = {"name": "Rubin", "depth": 24.5, "cadence_d": 3.0, "lost": 0.2, "bands_per_epoch": 2}
# set: label, surveys on the field, largest distance drawn, days of the first detections that count,
# version of `calibrate_margin.py` that drew it (the sequence of random numbers changed with the presets)
SETS = {"runs_inj": ("ZTF-like", [ZTF], 150.0, 3.0, 1),
        "runs_inj_rubin": ("Rubin-like", [RUBIN], 300.0, 6.5, 1),
        "runs_inj_mixed": ("ZTF + Rubin", [ZTF, RUBIN], 300.0, 6.5, 2)}


def _epochs(rng, pre, c, first):
    cad = c["cadence_d"]
    phase = rng.uniform(0, cad)
    k0 = first(cad) if pre else first(None)
    epochs = [k * cad + phase for k in range(k0, int(6 / cad) + 2) if k * cad + phase <= 6.0]
    epochs = [t for t in epochs if rng.uniform() > c["lost"]]
    times, bands = [], []
    for t in epochs:
        fs = list(FILTERS)
        if c["bands_per_epoch"] < len(fs):
            fs = sorted(rng.choice(fs, c["bands_per_epoch"], replace=False), key=list(FILTERS).index)
        for j, f in enumerate(fs):
            times.append(t + 0.03 * j)
            bands.append(f)
    return times, bands


def _draws(comps: list, d_hi: float, version: int, truth_in: list):
    """The draws of `calibrate_margin.make`, replayed with its random generator: the bands and depths of
    the kilonovae the study did not keep are not stored. The seed is the one that gives back the stored
    parameters and epochs."""
    for seed in range(0, 50):
        rng = np.random.default_rng(seed)
        meta = []
        while len(meta) < len(truth_in):
            model = "Bu2019lm" if len(meta) % 2 == 0 else "Ka2017"
            d = (40.0 ** 3 + rng.uniform() * (d_hi ** 3 - 40.0 ** 3)) ** (1 / 3)
            if model == "Bu2019lm":
                par = {"log10_mej_dyn": rng.uniform(-2.8, -1.8), "log10_mej_wind": rng.uniform(-1.9, -1.0),
                       "KNphi": rng.uniform(15, 75),
                       "inclination_EM": float(np.arccos(rng.uniform(np.cos(np.radians(70)), 1)))}
            else:
                par = {"log10_mej": rng.uniform(-2.5, -1.3), "log10_vej": rng.uniform(-1.3, -0.7),
                       "log10_Xlan": rng.uniform(-6, -2)}
            par["luminosity_distance"] = d
            if par != truth_in[len(meta)]["params"]:
                break
            pre = bool(rng.uniform() < 0.5)
            if version == 1:                            # one survey; the first epoch of a late discovery drawn after the phase
                t, b = _epochs(rng, pre, comps[0], lambda cad: -3 if cad else int(rng.integers(0, 2)))
                dep = [comps[0]["depth"]] * len(t)
            else:                                       # several surveys on the field, a shared start for a late discovery
                first_k = int(rng.integers(0, 2))
                t, b, dep = [], [], []
                for c in comps:
                    ti, bi = _epochs(rng, pre, c, lambda cad: -int(np.ceil(3 / cad)) if cad else first_k)
                    t, b, dep = t + ti, b + bi, dep + [c["depth"]] * len(ti)
                order = np.argsort(t, kind="stable")
                t, b, dep = [t[i] for i in order], [b[i] for i in order], [dep[i] for i in order]
            if not (len(t) == len(truth_in[len(meta)]["t_days"]) and np.allclose(t, truth_in[len(meta)]["t_days"])):
                break
            meta.append({"model": model, "params": par, "pre": pre, "t": np.asarray(t), "bands": b, "depths": dep})
        if len(meta) == len(truth_in):
            return meta, seed
    raise RuntimeError("no seed gives back truth_in.json")


def cmd_kn(out: Path, study: Path, reps: int, seed: int):
    from astropy.cosmology import Planck18
    from raven_kn.connection import OpticalTransient, PhotometryPoint, Redshift, gps_to_mjd
    from raven_kn.treatment.distance_inclination import posterior_for
    from raven_kn.treatment.kilonova_evidence import kilonova_evidence

    def passes(kn, d_mpc):
        """The test at each detection epoch with what was known then, as block D replays it (no score)."""
        for q in kn.detections:
            part = OpticalTransient(kn.name, kn.ra, kn.dec, photometry=[x for x in kn.photometry if x.mjd <= q.mjd + 1e-6],
                                    redshift=kn.redshift, distance=kn.distance)
            if kilonova_evidence(part, d_mpc).confirmed:
                return True
        return False

    zz = np.linspace(0.0, 0.3, 3001)
    dz = Planck18.luminosity_distance(zz).value
    rng = np.random.default_rng(seed)
    res = {"d_grid": D_GRID.tolist(), "sets": {}}
    for run, (label, comps, d_hi, fit_days, version) in SETS.items():
        tin = json.loads((study / run / "truth_in.json").read_text())
        tout = json.loads((study / run / "truth_out.json").read_text())
        kept_names = {i["name"] for i in json.loads((study / run / "injections.json").read_text())}
        meta, used = _draws(comps, d_hi, version, tin)
        seen = np.zeros((len(meta), len(D_GRID)))
        passed = np.zeros_like(seen)
        own = []                                        # at its own distance: is the study's selection given back?
        for i, (m, lc) in enumerate(zip(meta, tout)):
            d0 = m["params"]["luminosity_distance"]

            def one(d, r):
                shift = 5 * math.log10(d / d0)
                phot = []
                for k, (t, f, depth) in enumerate(zip(m["t"], m["bands"], m["depths"])):
                    mag = lc[f][k] + shift if t > 0 else np.inf
                    mjd = gps_to_mjd(1.4e9 + t * 86400)
                    if np.isfinite(mag) and mag < depth:
                        sig = float(np.hypot(0.03, 0.2 * 10 ** (0.4 * (mag - depth))))
                        phot.append(PhotometryPoint(mjd, FILTERS[f], float(mag + r.normal(0, sig)), sig, survey="PS1"))
                    else:
                        phot.append(PhotometryPoint(mjd, FILTERS[f], depth, upper_limit=True, survey="PS1"))
                first = min((p.mjd for p in phot if not p.upper_limit), default=None)
                n_early = sum(1 for p in phot if not p.upper_limit and first is not None and p.mjd < first + fit_days)
                if n_early < 3:
                    return False, False
                kn = OpticalTransient("sim", 150.0, 10.0, photometry=phot,
                                      redshift=Redshift(float(np.interp(d, dz, zz)), 1e-4, source="host"))
                post = posterior_for(kn)
                dd = float(np.median(post.d_mpc)) if post.distance_informed else None
                return True, passes(kn, dd)

            s0, p0 = one(d0, rng)
            own.append({"name": f"inj{i:03d}_{m['model']}", "d_mpc": d0, "seen": s0, "passes": p0,
                        "kept_by_study": f"inj{i:03d}_{m['model']}" in kept_names})
            for j, d in enumerate(D_GRID):
                for _ in range(reps):
                    s, p = one(float(d), rng)
                    seen[i, j] += s / reps
                    passed[i, j] += p / reps
            print(run, i + 1, "/", len(meta), flush=True)
        bu = np.array([m["model"] == "Bu2019lm" for m in meta])
        ang = np.array([math.degrees(m["params"].get("inclination_EM", np.nan)) for m in meta])
        res["sets"][run] = {
            "label": label, "seed": used, "draws": len(meta), "kept_by_study": len(kept_names),
            "own": own, "seen": seen.mean(0).tolist(), "passes": passed.mean(0).tolist(),
            "passes_sem": (passed.std(0) / math.sqrt(len(meta))).tolist(),
            "passes_Bu2019lm": passed[bu].mean(0).tolist(), "passes_Ka2017": passed[~bu].mean(0).tolist(),
            "passes_pre_merger": passed[[m["pre"] for m in meta]].mean(0).tolist(),
            "passes_late": passed[[not m["pre"] for m in meta]].mean(0).tolist(),
            "passes_Bu_below_45deg": passed[bu & (ang < 45)].mean(0).tolist(), "n_Bu_below_45deg": int((bu & (ang < 45)).sum()),
            "passes_Bu_above_45deg": passed[bu & (ang >= 45)].mean(0).tolist(), "n_Bu_above_45deg": int((bu & (ang >= 45)).sum()),
        }
    out.mkdir(parents=True, exist_ok=True)
    (out / "kn_eff.json").write_text(json.dumps(res, indent=1))
    for run, s in res["sets"].items():
        o = s["own"]
        print(f"{s['label']}: seed {s['seed']}, {s['draws']} draws, seen at its own distance {sum(x['seen'] for x in o)}"
              f" (study kept {s['kept_by_study']}, same ones: {all(x['seen'] == x['kept_by_study'] for x in o)}),"
              f" pass {sum(x['passes'] for x in o)}")


# ---------------------------------------------------------------- GW side

def _read_population(xml: Path):
    """The sim_inspiral table of `injections.xml` (a comma-separated stream) and the rate of its header."""
    cols, rows, rate, state = [], [], None, 0
    use = ("distance", "end_time_gmst", "inclination", "latitude", "longitude", "mass1", "mass2", "polarization",
           "simulation_id")
    with open(xml) as f:
        for line in f:
            if state == 0:
                m = re.search(r'"([0-9.eE+-]+) 1 / \(yr Mpc3\)"', line)
                if m:
                    rate = float(m.group(1)) * 1e9                       # Gpc^-3 yr^-1
                if 'Table Name="sim_inspiral:table"' in line:
                    state = 1
            elif state == 1:
                if "<Column" in line:
                    cols.append(re.search(r'Name="([^"]+)"', line).group(1))
                elif "<Stream" in line:
                    idx = [cols.index(c) for c in use]
                    state = 2
            elif state == 2:
                if "</Stream>" in line:
                    break
                p = line.strip().split(",")
                rows.append([p[i] for i in idx])
    a = np.array(rows, dtype=float)
    return {c: a[:, k] for k, c in enumerate(use)}, rate


def cmd_gw(data: Path, out: Path, scenario: str, d_max: float):
    import lal
    import lal.series
    from astropy.cosmology import Planck15
    from astropy.table import Table
    from ligo.lw import utils as lw_utils

    src = data / scenario
    pop, rate = _read_population(src / "injections.xml")
    n_all = len(pop["distance"])
    zz = np.linspace(0.0, 5.0, 50001)
    z = np.interp(pop["distance"], Planck15.luminosity_distance(zz).value, zz)
    bns = (pop["mass1"] / (1 + z) < NS_MAX) & (pop["mass2"] / (1 + z) < NS_MAX)
    sel = bns & (pop["distance"] < d_max)
    p = {k: v[sel] for k, v in pop.items()}
    zb = z[sel]
    psds = lal.series.read_psd_xmldoc(lw_utils.load_filename(str(src / "psds.xml"), contenthandler=lal.series.PSDContentHandler))
    ifos = [i for i in ("H1", "L1", "V1", "K1") if i in psds and i[0] in scenario.split("-")[1]]
    mc = (p["mass1"] * p["mass2"]) ** 0.6 / (p["mass1"] + p["mass2"]) ** 0.2       # detector frame
    f_isco = 1.0 / (6 ** 1.5 * math.pi * (p["mass1"] + p["mass2"]) * MTSUN)
    amp = math.sqrt(5 / 24) * math.pi ** (-2 / 3) * (mc * MTSUN) ** (5 / 6) / (p["distance"] * MPC / C_SI)
    snr = {}
    for ifo in ifos:
        s = psds[ifo]
        f = s.f0 + s.deltaF * np.arange(s.data.length)
        v = np.asarray(s.data.data)
        ok = (f >= 25.0) & (v > 0) & np.isfinite(v)
        cum = np.concatenate([[0.0], np.cumsum((f[ok] ** (-7 / 3) / v[ok]) * s.deltaF)])
        integral = np.interp(np.minimum(f_isco, f[ok][-1]), np.concatenate([[25.0], f[ok] + s.deltaF]), cum)
        resp = lal.cached_detector_by_prefix[ifo].response
        fp, fc = np.array([lal.ComputeDetAMResponse(resp, lo, la, ps, g) for lo, la, ps, g in
                           zip(p["longitude"], p["latitude"], p["polarization"], p["end_time_gmst"])]).T
        ci = np.cos(p["inclination"])
        snr[ifo] = amp * np.sqrt(4 * integral) * np.sqrt((fp * (1 + ci ** 2) / 2) ** 2 + (fc * ci) ** 2)
    # the events the simulation detected, to check the SNR
    inj = Table.read(src / "injections.dat", format="ascii.fast_tab")
    sky = Table.read(src / "allsky.dat", format="ascii.fast_tab")
    co = Table.read(src / "coincs.dat", format="ascii.fast_tab")
    by_sim = {int(r["simulation_id"]): r for r in inj}
    rec = {int(r["coinc_event_id"]): (str(r["ifos"]).split(","), float(r["snr"])) for r in co}
    key = {(round(float(lo), 4), round(float(d), 1)): k for k, (lo, d) in enumerate(zip(p["longitude"], p["distance"]))}
    ratio, det_bns, matched = [], 0, np.zeros(len(mc), bool)
    for r in sky:
        i = by_sim[int(r["simulation_id"])]
        if not (i["mass1"] < NS_MAX and i["mass2"] < NS_MAX):
            continue
        det_bns += 1
        k = key.get((round(float(i["longitude"]), 4), round(float(i["distance"]), 1)))
        if k is None:
            continue
        on, s_rec = rec[int(r["coinc_event_id"])]
        ratio.append(s_rec / math.sqrt(sum(snr[x][k] ** 2 for x in on if x in snr)))
        matched[k] = True
    dest = out / scenario
    dest.mkdir(parents=True, exist_ok=True)
    np.savez(dest / "bns.npz", distance=p["distance"], z=zb, inclination=p["inclination"], mass1=p["mass1"],
             mass2=p["mass2"], detected_by_simulation=matched, **{f"snr_{i}": snr[i] for i in ifos})
    info = {"scenario": scenario, "ifos": ifos, "n_population": n_all, "rate_simulated_gpc3_yr": rate,
            "n_bns": int(bns.sum()), "n_bns_kept": int(sel.sum()), "d_max": d_max,
            "bns_detected_by_simulation": det_bns, "matched": len(ratio),
            "snr_recorded_over_optimal": [float(x) for x in np.percentile(ratio, [5, 50, 95])] if ratio else None}
    (dest / "info.json").write_text(json.dumps(info, indent=1))
    print(json.dumps(info, indent=1))


def _cat(snr):
    return np.select([snr < lim for lim, _ in CATALOGUE], [p for _, p in CATALOGUE])


def _year(out: Path, scenario: str, duty: float, noise_seed=None):
    """The binary neutron stars of the simulation, each with the 8 states of three detectors (on or off).
    Returns distance and, per state: its probability, the network SNR, the number of detectors on, the
    SNR of the second loudest. Weights are mergers per year for a rate of 1 Gpc^-3 yr^-1 of binary
    neutron stars."""
    info = json.loads((out / scenario / "info.json").read_text())
    b = np.load(out / scenario / "bns.npz")
    ifos = info["ifos"]
    s = np.array([b[f"snr_{i}"] for i in ifos])                                   # (detectors, mergers)
    d = b["distance"]
    states = [[(k >> j) & 1 for j in range(len(ifos))] for k in range(2 ** len(ifos))]
    prob = np.array([np.prod([duty if x else 1 - duty for x in st]) for st in states])
    on = np.array(states, dtype=float)                                            # (states, detectors)
    net = np.sqrt(on @ s ** 2)                                                    # (states, mergers)
    second = np.sort(on[:, :, None] * s[None], axis=1)[:, -2, :]
    return info, d, b["z"], prob, net, on.sum(1), second


def cmd_report(out: Path, scenarios: list, duty: float, sky: float, report: str):
    from astropy.cosmology import Planck15
    kn = json.loads((out / "kn_eff.json").read_text())
    dg = np.array(kn["d_grid"])
    t = ["# Binary neutron stars in the gap: kilonova seen, merger not found by the all-sky searches", ""]
    t += ["Mergers per year for a rate of %g Gpc^-3 yr^-1 of binary neutron stars (the median of the simulation; its 90 %% "
          "interval, %g to %g, moves every number by a factor %.2f to %.2f). Detectors on %g of the time each, "
          "independently, as in the simulation. All-sky searches: (a) optimal network SNR of 8 or more; (b) the "
          "probability that an event of that SNR is a significant alert in the public O4 catalogue. Targeted search: "
          "network SNR above its threshold, two detectors on or more." % (RATE_BNS[0], RATE_BNS[1], RATE_BNS[2],
                                                                         RATE_BNS[1] / RATE_BNS[0], RATE_BNS[2] / RATE_BNS[0], duty), ""]
    t += ["## Kilonova seen and passing the test, for a field the survey observes", "",
          "| Distance (Mpc) | " + " | ".join(s["label"] for s in kn["sets"].values()) + " |",
          "|---|" + "---|" * len(kn["sets"])]
    for d in (40, 60, 100, 150, 200, 300, 400, 600):
        t.append(f"| {d} | " + " | ".join(f"{np.interp(math.log(d), np.log(dg), s['passes']):.2f} (seen {np.interp(math.log(d), np.log(dg), s['seen']):.2f})"
                                          for s in kn["sets"].values()) + " |")
    t += ["", "At its own distance: " + "; ".join(
        f"{s['label']}, {sum(x['seen'] for x in s['own'])} of {s['draws']} seen (the study kept {s['kept_by_study']}), "
        f"{sum(x['passes'] for x in s['own'])} pass" for s in kn["sets"].values()) + ".", ""]
    summary = {}
    for sc in scenarios:
        info, d, z, prob, net, n_on, second = _year(out, sc, duty)
        # the rate density of binary neutron stars in the simulation is measured on the simulation itself, from
        # their number inside 800 Mpc (all of them are simulated out to there); it gives what one simulated
        # merger weighs in mergers a year
        near = d < 800.0
        zc = float(np.interp(800.0, Planck15.luminosity_distance(np.linspace(0, 0.3, 3001)).value, np.linspace(0, 0.3, 3001)))
        v_eff = float(np.mean(1 / (1 + z[near]))) * Planck15.comoving_volume(zc).to_value("Gpc3")
        rate_bns_sim = near.sum() / v_eff                                       # Gpc^-3 yr^-1 of BNS in the simulation
        w = RATE_BNS[0] / rate_bns_sim                                          # years^-1 per simulated merger
        P = prob[:, None]
        a8 = net >= 8.0
        cat = _cat(net)
        two = (n_on >= 2)[:, None]
        t += [f"## {sc}", "",
              f"Population: {info['n_population']} mergers for {info['rate_simulated_gpc3_yr']:.0f} Gpc^-3 yr^-1 of all classes; "
              f"{info['n_bns']} binary neutron stars, {int(near.sum())} inside 800 Mpc, which makes {rate_bns_sim:.0f} Gpc^-3 yr^-1 of "
              f"binary neutron stars simulated: one simulated merger is {w:.4f} a year. SNR recorded by the simulation over the "
              f"optimal one computed here, for its {info['matched']} detected binary neutron stars: "
              + ("median %.2f (%.2f to %.2f)." % (info["snr_recorded_over_optimal"][1], info["snr_recorded_over_optimal"][0],
                                                   info["snr_recorded_over_optimal"][2]) if info["snr_recorded_over_optimal"] else "not matched."),
              "",
              f"Found by the all-sky searches, per year: (a) {w * (P * a8).sum():.1f}, (b) {w * (P * cat).sum():.1f} "
              f"(the simulation: {info['bns_detected_by_simulation']} detected, {w * info['bns_detected_by_simulation']:.1f} a year "
              "with its noise on the SNR).", ""]
        pks = {name: np.where(d <= dg[-1], np.interp(np.log(np.clip(d, dg[0], dg[-1])), np.log(dg), s["passes"]), 0.0)
               for name, s in kn["sets"].items()}
        t += ["| Mergers a year whose kilonova is seen and passes | " + " | ".join(s["label"] for s in kn["sets"].values()) + " |",
              "|---|" + "---|" * len(kn["sets"]),
              "| all | " + " | ".join(f"{w * sky * pk.sum():.2f}" for pk in pks.values()) + " |",
              "| found by the all-sky searches (a) | " + " | ".join(f"{w * sky * ((P * a8).sum(0) * pk).sum():.2f}" for pk in pks.values()) + " |",
              "| significant alert (b) | " + " | ".join(f"{w * sky * ((P * cat).sum(0) * pk).sum():.2f}" for pk in pks.values()) + " |",
              "| two detectors on or more | " + " | ".join(f"{w * sky * ((P * two).sum(0) * pk).sum():.2f}" for pk in pks.values()) + " |", ""]
        for label, need in (("two detectors on", None), ("two detectors on and above 4", 4.0)):
            t += [f"Targeted search with {label}:", "",
                  "| Threshold (reach over SNR 8) | found by the targeted search | not found by (a) | not a significant alert (b) | "
                  + " | ".join(f"gap (a), {s['label']}" for s in kn["sets"].values()) + " | "
                  + " | ".join(f"gap (b), {s['label']}" for s in kn["sets"].values()) + " |",
                  "|---|---|---|---|" + "---|" * (2 * len(kn["sets"]))]
            for th in THRESHOLDS:
                tg = two & (net >= th)
                if need:
                    tg = tg & (second >= need)
                ga = (P * (tg & ~a8)).sum(0)
                gb = (P * tg * (1 - cat)).sum(0)
                cells = []
                for g in (ga, gb):
                    for name in kn["sets"]:
                        v = w * sky * (g * pks[name]).sum()
                        cells.append(f"{v:.2f}")
                        summary[f"{sc}|{label}|{th}|{'a' if g is ga else 'b'}|{name}"] = v
                t.append(f"| {th:g} ({8 / th:.2f}) | {w * (P * tg).sum():.1f} | {w * ga.sum():.1f} | {w * gb.sum():.1f} | " + " | ".join(cells) + " |")
            t.append("")
        dm = lambda g: np.sum(g * d) / max(np.sum(g), 1e-12)                       # noqa: E731
        tg = two & (net >= 6.0)
        t += [f"Mean distance of the mergers of the gap (a) at a threshold of 6: {dm((P * (tg & ~a8)).sum(0)):.0f} Mpc; "
              f"of the mergers found by (a): {dm((P * a8).sum(0)):.0f} Mpc.", ""]
    t += ["## What is assumed", "",
          f"- Every kilonova figure is multiplied by the fraction of the sky the survey observes at the cadence of the study: {sky:g} here. "
          "The study places every kilonova in an observed field (ZTF-like: g, r and i every night to 21.5, 30 % of the nights lost; "
          "Rubin-like: two bands every third night to 24.5, 20 % lost; half of the fields observed in the 3 days before the merger). "
          "The fraction of the sky and of the year that a survey covers so is not computed here.",
          "- A host redshift is known for every kilonova: the test needs a distance.",
          "- The kilonovae are those of the study: Bu2019lm and Ka2017 in equal numbers, parameters uniform over the ranges of the "
          "models (Bu2019lm seen within 70 degrees of the axis), not a population. Their brightness does not depend on the "
          "inclination given to the binary on the GW side. Beyond the distances of the study (150 Mpc for the ZTF-like set, 300 Mpc "
          "for the two others) the same light curves are moved farther, without K-correction.",
          f"- Rate of binary neutron stars: {RATE_BNS[0]:g} Gpc^-3 yr^-1, 90 % interval {RATE_BNS[1]:g} to {RATE_BNS[2]:g}. "
          "Sensitivities: the PSD of each scenario of the simulation.",
          f"- Each detector on {duty:g} of the time, independently of the others: two or more are on {3 * duty ** 2 * (1 - duty) + duty ** 3:.2f} "
          "of the time.",
          "- The SNR is the optimal one, without noise. The threshold of the targeted search is a parameter: block G has to give it.", ""]
    (out / f"{report}.md").write_text("\n".join(t) + "\n")
    (out / f"{report}.json").write_text(json.dumps(summary, indent=1))
    print("\n".join(t))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["kn", "gw", "report"])
    ap.add_argument("--out", type=Path, default=Path("runs_rate"))
    ap.add_argument("--study", type=Path, default=Path(__file__).resolve().parent.parent / "injections")
    ap.add_argument("--data", type=Path, default=Path("runs_rate/scen"))
    ap.add_argument("--scenario", default="O4-HLV")
    ap.add_argument("--scenarios", nargs="+", default=["O4-HLV", "O5a-HLV"])
    ap.add_argument("--reps", type=int, default=3, help="noise realisations per kilonova and distance")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--d-max", type=float, default=3000.0, help="Mpc, binary neutron stars kept")
    ap.add_argument("--duty", type=float, default=0.7, help="fraction of the time each detector is on")
    ap.add_argument("--sky", type=float, default=1.0, help="fraction of the sky the survey observes")
    ap.add_argument("--name", default="report", help="name of the report written in --out")
    a = ap.parse_args()
    if a.cmd == "kn":
        cmd_kn(a.out, a.study, a.reps, a.seed)
    elif a.cmd == "gw":
        cmd_gw(a.data, a.out, a.scenario, a.d_max)
    else:
        cmd_report(a.out, a.scenarios, a.duty, a.sky, a.name)


if __name__ == "__main__":
    main()
