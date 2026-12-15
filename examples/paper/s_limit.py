"""Limit of detectability in a window of seconds, for each detector and each combination of detectors.

The case of a GRB or a neutrino: the merger time is known to seconds. The question is not where a
GW alert is raised (the all-sky searches do that) but how far the targeted search finds a binary
neutron star, with one detector alone, with two, with three. So the injections are put where each
configuration stops finding them: for every site and every configuration, binary neutron stars whose
optimal SNR *in that configuration* is uniform between 4 and 10, the distance following from it.

* data: public O4b, the frames of block B (``runs_b``); a **site** is a time with H1, L1 and V1 all
  analysable for 700 s on each side, inside one 4096 s file, and a random sky position;
* sources: component masses uniform in 1.1 to 2.3 solar masses (detector frame), no spin; half of
  them within 30 degrees of face-on or face-away (a GRB), half isotropic. ``kilonova``: total mass at
  most 3.2, below the threshold of prompt collapse (about 1.4 times the maximum mass);
* search: window [-5, +1] s, chirp mass 0.95 to 2.05 (every such binary; no EM prior), coherent, free
  polarisation, no two-detector requirement, candidates inside a gate kept, one detector allowed;
* background: 100 off-source trials per site and configuration, searched the same way.

    python s_limit.py sites   --b runs_b --out runs_limit [--n 20]
    python s_limit.py plan    --b runs_b --out runs_limit
    condor_submit paper/s_jobs.sub                       (from ~/raven_kn_paper)
    python s_limit.py collect --out runs_limit

The same with the inclination prior of a GRB (the binary is seen near its axis: circular polarisation).
Same sites and injections, the configurations of two detectors or more (with one detector the
polarisation changes nothing), their own off-source trials:

    python s_limit.py grb     --ref runs_limit --out runs_limit_grb
    condor_submit POL=circular OUT=runs_limit_grb LOGS=limit_grb QUEUE=runs_limit_grb/queue.txt paper/s_jobs.sub
    python s_limit.py collect --out runs_limit_grb --ref runs_limit

The same with a distance as well (a GRB with a host redshift): the injections within 30 degrees of the
axis, every configuration, candidates ranked by the likelihood marginalised over the distance interval
and the inclination prior. The interval is the bin of a logarithmic grid (factor 1.2, that is +-10 %)
that holds the true distance; each site, configuration and bin in use has its own off-source trials:

    python s_limit.py dist    --ref runs_limit --out runs_limit_dist
    condor_submit paper/s_dist_jobs.sub                  (from ~/raven_kn_paper)
    python s_limit.py collect --out runs_limit_dist --ref runs_limit runs_limit_grb

The same as the GRB run with a position known to degrees only (a GRB seen by Fermi GBM): the search is
centred on a position displaced from the true one by a GBM-like error (one draw per site, 68 % within
GBM_R68_DEG) and tries the positions within GBM_RADIUS_DEG of it (--sky-radius), in the off-source
trials as well. Circular polarisation, the configurations of two detectors or more:

    python s_limit.py gbm     --ref runs_limit --out runs_limit_gbm
    condor_submit CODE=runs_gbm_20261214 POL=circular SKY=15 OUT=runs_limit_gbm LOGS=limit_gbm \
        QUEUE=runs_limit_gbm/queue.txt paper/s_jobs.sub
    python s_limit.py collect --out runs_limit_gbm --ref runs_limit_grb

Found: the loudest candidate within 0.1 s of the merger and above every off-source trial of its site
and configuration (false-alarm probability below 1/101).
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np

IFOS = ("H1", "L1", "V1")
CONFIGS = ("H1", "L1", "V1", "H1L1", "H1V1", "L1V1", "H1L1V1")
CHANNEL = "{ifo}:GWOSC-4KHZ_R1_STRAIN"
MCHIRP_RANGE = (0.95, 2.05)                     # templates: every binary of two neutron stars
M_RANGE = (1.1, 2.3)                            # component masses, detector frame
MTOT_KILONOVA = 3.2
SNR_RANGE = (4.0, 10.0)                         # optimal SNR in the configuration searched
PER_CONFIG = 12                                 # injections per site and configuration
MARGIN = 700.0                                  # analysable data needed on each side of a site
VIEW_MAX_DEG = 30.0


def _ifos(cfg: str):
    return tuple(cfg[i:i + 2] for i in range(0, len(cfg), 2))


def cmd_sites(b: Path, out: Path, n: int, seed: int):
    """Times with the three detectors analysable for MARGIN on each side, inside one frame file."""
    cand = {}
    for w in json.loads((b / "windows.json").read_text()):
        man = json.loads((b / "manifests" / f"{w['id']}.json").read_text())
        if any(i not in man["ifos"] for i in IFOS):
            continue
        files = {i: {int(f.rsplit("-", 2)[1]): f for f in man["ifos"][i]["frames"]} for i in IFOS}
        for g in sorted(set(files["H1"]) & set(files["L1"]) & set(files["V1"])):
            t = g + 2048.0

            def ok(i):
                return any(a <= t - MARGIN and t + MARGIN <= e for a, e in man["ifos"][i]["analysable"]) \
                    and not any(a < t + MARGIN and e > t - MARGIN for a, e in man["ifos"][i].get("cat2", []))
            if all(ok(i) for i in IFOS) and all((b / "frames" / files[i][g]).exists() for i in IFOS):
                cand[g] = {i: files[i][g] for i in IFOS}
    full = sorted(cand)
    print(len(full), "files of block B with the three detectors analysable around their middle")
    rng = np.random.default_rng(seed)
    pick = [full[int(k)] for k in np.linspace(0, len(full) - 1, min(n, len(full))).round()]
    sites = [{"id": f"s{k:02d}", "file_gps": g, "gps": float(g + 2048),
              "ra_deg": float(rng.uniform(0, 360)), "dec_deg": float(np.degrees(np.arcsin(rng.uniform(-1, 1)))),
              "frames": cand[g]} for k, g in enumerate(pick)]
    out.mkdir(parents=True, exist_ok=True)
    (out / "sites.json").write_text(json.dumps(sites, indent=1))
    for s in sites:
        print(s["id"], s["file_gps"], f"{s['ra_deg']:.1f} {s['dec_deg']:.1f}")


def _site_psds(b: Path, site: dict, psd_s: float = 256.0) -> dict:
    import pycbc.psd
    from raven_kn.targeted.search import file_fetcher
    fetch = file_fetcher({i: f"{b / 'frames' / site['frames'][i]}:{CHANNEL.format(ifo=i)}" for i in IFOS})
    psds = {}
    for ifo in IFOS:
        ts = fetch(ifo, site["gps"] - 16 - psd_s, site["gps"] - 16)
        fs = 1.0 / float(ts.delta_t)
        psds[ifo] = (pycbc.psd.welch(ts, seg_len=int(16 * fs), seg_stride=int(8 * fs), avg_method="median"),
                     float(ts.delta_t))
    return psds


def _snr(inj: dict, psds: dict, f_low: float = 30.0) -> dict:
    """Optimal SNR of an injection in each detector."""
    import pycbc.psd
    from pycbc.filter import sigma
    from raven_kn.targeted.search import _injection_strain, read_injections
    inj, cache, snr = read_injections(inj)[0], {}, {}
    for ifo, (psd, dt) in psds.items():
        sig = _injection_strain(inj, ifo, dt, cache)
        h = sig[len(sig) % 2:].to_frequencyseries()
        p = pycbc.psd.interpolate(psd, h.delta_f)
        p.resize(len(h))
        snr[ifo] = float(sigma(h, psd=p, low_frequency_cutoff=f_low, high_frequency_cutoff=0.45 / dt))
    return snr


def _net(snr: dict, cfg: str) -> float:
    return float(math.sqrt(sum(snr[i] ** 2 for i in _ifos(cfg))))


def plan_site(args):
    b, out, site, k, seed = args
    rng = np.random.default_rng([seed, k])
    d = out / site["id"]
    d.mkdir(parents=True, exist_ok=True)
    psds = _site_psds(b, site)
    base = {"gps": site["gps"], "ra_deg": site["ra_deg"], "dec_deg": site["dec_deg"]}
    ref = _snr({**base, "mass1": 1.4, "mass2": 1.4, "distance_mpc": 100.0}, psds)       # face-on, 100 Mpc
    site_ref = {c: _net(ref, c) for c in CONFIGS}
    cv = math.cos(math.radians(VIEW_MAX_DEG))
    plan = []
    for c in CONFIGS:
        for n in range(PER_CONFIG):
            m1, m2 = sorted(rng.uniform(*M_RANGE, 2), reverse=True)
            on_axis = n % 2 == 0
            cosi = (rng.uniform(cv, 1.0) if on_axis else rng.uniform(0.0, 1.0)) * rng.choice([-1, 1])
            inj = {**base, "mass1": float(m1), "mass2": float(m2), "distance_mpc": 100.0,
                   "inclination": float(math.acos(cosi)), "polarization": float(rng.uniform(0, math.pi)),
                   "coa_phase": float(rng.uniform(0, 2 * math.pi))}
            target = float(rng.uniform(*SNR_RANGE))
            inj["distance_mpc"] = float(100.0 * _net(_snr(inj, psds), c) / target)
            snr = _snr(inj, psds)
            inj["optimal_snr"] = {**snr, "config": _net(snr, c), "network": _net(snr, "H1L1V1")}
            name = f"{c}_i{n:02d}"
            (d / f"{name}.json").write_text(json.dumps(inj, indent=1))
            plan.append({"site": site["id"], "config": c, "injection": name, "on_axis": on_axis,
                         "kilonova": bool(m1 + m2 <= MTOT_KILONOVA), **inj})
    return plan, site_ref, (f"{site['id']} face-on 1.4+1.4 at 100 Mpc: "
                            + ", ".join(f"{c} {v:.1f}" for c, v in site_ref.items()))


def cmd_plan(b: Path, out: Path, seed: int, workers: int):
    from concurrent.futures import ProcessPoolExecutor
    sites = json.loads((out / "sites.json").read_text())
    tasks = [(b, out, s, k, seed) for k, s in enumerate(sites)]
    plan, refs = [], {}
    with ProcessPoolExecutor(workers) as ex:
        for (p, r, msg), s in zip(ex.map(plan_site, tasks) if workers > 1 else map(plan_site, tasks), sites):
            plan += p
            refs[s["id"]] = r
            print(msg, flush=True)
    (out / "plan.json").write_text(json.dumps(plan, indent=1))
    (out / "site_ref.json").write_text(json.dumps(refs, indent=1))
    by = {s["id"]: s for s in sites}
    with open(out / "queue.txt", "w") as fh:        # s_jobs.sub: backgrounds first, the long jobs
        rows = [(s["id"], "bg", c, "-") for s in sites for c in CONFIGS]
        rows += [(p["site"], "inj", p["config"], p["injection"]) for p in plan]
        for site, kind, c, inj in rows:
            s = by[site]
            label = f"bg_{c}" if kind == "bg" else f"inj_{inj}"
            injfile = f"{out}/{site}/{inj}.json" if kind == "inj" else f"{out}/sites.json"
            fh.write(", ".join([site, kind, "+".join(_ifos(c)), inj, label, injfile, f"{s['ra_deg']:.6f}",
                                f"{s['dec_deg']:.6f}", f"{s['gps'] - 5:.1f}", f"{s['gps'] + 1:.1f}"]
                               + [s["frames"][i] for i in IFOS]) + "\n")
    print(len(plan), "injections,", len(rows), "jobs,", len(sites) * len(CONFIGS), "of them backgrounds")


def cmd_grb(ref: Path, out: Path):
    """Plan and queue of the run with circular polarisation, from those of the run without prior."""
    out.mkdir(parents=True, exist_ok=True)
    multi = [c for c in CONFIGS if len(_ifos(c)) > 1]
    plan = [p for p in json.loads((ref / "plan.json").read_text()) if p["config"] in multi]
    (out / "plan.json").write_text(json.dumps(plan, indent=1))
    for f in ("site_ref.json", "sites.json"):
        (out / f).write_text((ref / f).read_text())
    dets = {"+".join(_ifos(c)) for c in multi}
    rows = [ln for ln in (ref / "queue.txt").read_text().splitlines() if ln.split(", ")[2] in dets]
    (out / "queue.txt").write_text("\n".join(rows) + "\n")            # the injection files stay in ref
    print(len(plan), "injections,", len(rows), "jobs,", sum(", bg, " in r for r in rows), "of them backgrounds")


GBM_R68_DEG, GBM_RADIUS_DEG = 7.0, 15.0         # error of the position (68 % within), radius searched


def cmd_gbm(ref: Path, out: Path, seed: int):
    """Plan and queue of the run with a position known to degrees: one displaced centre per site."""
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng([seed, 77])
    sigma = GBM_R68_DEG / math.sqrt(-2 * math.log(1 - 0.68))        # per axis: 68 % within GBM_R68_DEG
    sites = json.loads((ref / "sites.json").read_text())
    for s in sites:
        r = math.radians(float(np.hypot(*rng.normal(0, sigma, 2))))
        th, ra0, dec0 = float(rng.uniform(0, 2 * math.pi)), math.radians(s["ra_deg"]), math.radians(s["dec_deg"])
        dec = math.asin(math.sin(dec0) * math.cos(r) + math.cos(dec0) * math.sin(r) * math.cos(th))
        ra = ra0 + math.atan2(math.sin(th) * math.sin(r) * math.cos(dec0), math.cos(r) - math.sin(dec0) * math.sin(dec))
        s.update(centre_ra_deg=math.degrees(ra) % 360.0, centre_dec_deg=math.degrees(dec), offset_deg=math.degrees(r))
    (out / "sites.json").write_text(json.dumps(sites, indent=1))
    (out / "site_ref.json").write_text((ref / "site_ref.json").read_text())
    by = {s["id"]: s for s in sites}
    multi = [c for c in CONFIGS if len(_ifos(c)) > 1]
    plan = [{**p, "offset_deg": by[p["site"]]["offset_deg"]}
            for p in json.loads((ref / "plan.json").read_text()) if p["config"] in multi]
    (out / "plan.json").write_text(json.dumps(plan, indent=1))
    dets = {"+".join(_ifos(c)) for c in multi}
    rows = []
    for ln in (ref / "queue.txt").read_text().splitlines():         # the injection files stay in ref
        f = ln.split(", ")
        if f[2] in dets:
            f[6], f[7] = f"{by[f[0]]['centre_ra_deg']:.6f}", f"{by[f[0]]['centre_dec_deg']:.6f}"
            rows.append(", ".join(f))
            (out / f[0]).mkdir(exist_ok=True)
    (out / "queue.txt").write_text("\n".join(rows) + "\n")
    print(len(plan), "injections,", len(rows), "jobs,", sum(", bg, " in r for r in rows), "of them backgrounds; "
          "offsets (deg):", " ".join(f"{s['offset_deg']:.1f}" for s in sites))


DIST_STEP = 1.2                                 # distance bins: a logarithmic grid of this factor


def cmd_dist(ref: Path, out: Path):
    """Plan, requests and queue of the run with the distance and inclination priors."""
    out.mkdir(parents=True, exist_ok=True)
    sites = {s["id"]: s for s in json.loads((ref / "sites.json").read_text())}
    v = math.radians(VIEW_MAX_DEG)
    plan, bgs = [], {}
    for p in json.loads((ref / "plan.json").read_text()):
        if _view(p) >= VIEW_MAX_DEG:
            continue
        k = math.floor(math.log(p["distance_mpc"]) / math.log(DIST_STEP))
        site = sites[p["site"]]
        d = out / p["site"]
        d.mkdir(parents=True, exist_ok=True)
        (d / f"req_b{k}.json").write_text(json.dumps({
            "optical": f"{p['site']}_b{k}", "ra_deg": site["ra_deg"], "dec_deg": site["dec_deg"],
            "gps_start": site["gps"] - 5.0, "gps_end": site["gps"] + 1.0, "mchirp_range": MCHIRP_RANGE,
            "priors": {"luminosity_distance_mpc": [DIST_STEP ** k, DIST_STEP ** (k + 1)],
                       "viewing_angle_deg": [0.0, VIEW_MAX_DEG],
                       "inclination_ranges_rad": [[0.0, v], [math.pi - v, math.pi]]}}, indent=1))
        plan.append({**p, "bin": k, "bg": f"bg_{p['config']}_b{k}"})
        bgs[(p["site"], p["config"], k)] = None
    (out / "plan.json").write_text(json.dumps(plan, indent=1))
    for f in ("site_ref.json", "sites.json"):
        (out / f).write_text((ref / f).read_text())
    rows = [(s, "bg", c, "-", f"bg_{c}_b{k}", f"{ref}/sites.json", k) for s, c, k in bgs]
    rows += [(p["site"], "inj", p["config"], p["injection"], f"inj_{p['injection']}",
              f"{ref}/{p['site']}/{p['injection']}.json", p["bin"]) for p in plan]
    with open(out / "queue.txt", "w") as fh:        # s_dist_jobs.sub
        for site, kind, c, inj, label, injfile, k in rows:
            fh.write(", ".join([site, kind, "+".join(_ifos(c)), inj, label, injfile, f"req_b{k}.json"]
                               + [sites[site]["frames"][i] for i in IFOS]) + "\n")
    print(len(plan), "injections,", len(rows), "jobs,", len(bgs), "of them backgrounds")


def _load(p: Path):
    try:
        return json.loads(p.read_text())
    except (OSError, ValueError):
        return None


def _half(x, y):
    """SNR at which half are found: logistic fit by maximum likelihood (None if it does not converge)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    if len(x) < 8 or y.min() == y.max():
        return None
    a, s = float(np.median(x)), 1.0
    for _ in range(200):                        # Newton steps on (centre, width)
        z = (x - a) / s
        p = 1 / (1 + np.exp(-z))
        g = np.array([np.sum((y - p) * (-1 / s)), np.sum((y - p) * (-z / s))])
        w = p * (1 - p)
        j = np.array([[np.sum(w) / s ** 2, np.sum(w * z) / s ** 2], [np.sum(w * z) / s ** 2, np.sum(w * z * z) / s ** 2]])
        try:
            step = np.linalg.solve(j + 1e-9 * np.eye(2), g)
        except np.linalg.LinAlgError:
            return None
        a, s = a + step[0], max(s + step[1], 0.05)
        if abs(step[0]) < 1e-6 and abs(step[1]) < 1e-6:
            break
    return float(a) if SNR_RANGE[0] - 1 < a < SNR_RANGE[1] + 2 else None


def cmd_collect(out: Path, seed: int, ref: list | None = None):
    plan = json.loads((out / "plan.json").read_text())
    refs = json.loads((out / "site_ref.json").read_text())
    rows, missing = [], 0
    for p in plan:
        d = out / p["site"]
        bg, res = _load(d / f"{p.get('bg') or 'bg_' + p['config']}_targeted_result.json"), _load(d / f"inj_{p['injection']}_targeted_result.json")
        if not bg or not res:
            missing += 1
            continue
        off = bg["subsegments"][0].get("offsource") or []
        s = res["subsegments"][0]
        at_time = abs(s["loudest_gps"] - p["gps"]) < 0.1
        rows.append({**{k: p[k] for k in ("site", "config", "injection", "on_axis", "kilonova", "mass1", "mass2",
                                          "distance_mpc", "inclination")},
                     "snr": p["optimal_snr"]["config"], "snr_ifo": {i: p["optimal_snr"][i] for i in IFOS},
                     "statistic": s["loudest_rho_net"], "at_time": at_time, "n_offsource": len(off),
                     "loudest_offsource": max(off) if off else None,
                     "second_offsource": sorted(off)[-2] if len(off) > 1 else None,
                     "found_2": bool(at_time and len(off) > 1 and s["loudest_rho_net"] > sorted(off)[-2]),
                     "gates": sum(len(v) for v in s.get("gates", {}).values() if v and not isinstance(v[0], str)),
                     "found": bool(at_time and off and s["loudest_rho_net"] > max(off))})
    (out / "results.json").write_text(json.dumps(rows, indent=1))
    rng = np.random.default_rng(seed)
    bins = ((4, 5), (5, 6), (6, 7), (7, 8), (8, 9), (9, 10))
    t = ["# Limit of detectability in a window of seconds (binary neutron stars, O4b)", "",
         f"{len(rows)} injections with results, {missing} missing. Found: the loudest candidate within 0.1 s "
         "of the merger and above the 100 off-source trials of its site and configuration. The SNR is the "
         "optimal SNR in the detectors searched.", "",
         "| Detectors | " + " | ".join(f"{a} to {b}" for a, b in bins) + " | all | SNR at which half are found "
         "(90 % interval) | loudest off-source trial, median (range) |", "|---|" + "---|" * (len(bins) + 3)]
    half = {}
    for c in CONFIGS:
        rs = [r for r in rows if r["config"] == c]
        if not rs:
            continue
        x, y = [r["snr"] for r in rs], [r["found"] for r in rs]
        h = _half(x, y)
        boot = [_half(np.array(x)[i], np.array(y)[i]) for i in rng.integers(0, len(x), (200, len(x)))]
        boot = [v for v in boot if v is not None]
        half[c] = h
        off = sorted({r["site"]: r["loudest_offsource"] for r in rs if r["loudest_offsource"]}.values())
        cells = [f"{sum(r['found'] for r in rs if a <= r['snr'] < b)}/{sum(a <= r['snr'] < b for r in rs)}"
                 for a, b in bins]
        t.append(f"| {c} | " + " | ".join(cells) + f" | {sum(y)}/{len(y)} | "
                 + (f"{h:.1f}" if h else "-")
                 + (f" ({np.percentile(boot, 5):.1f} to {np.percentile(boot, 95):.1f})" if len(boot) > 20 else "")
                 + " | " + (f"{off[len(off) // 2]:.2f} ({off[0]:.2f} to {off[-1]:.2f})" if off else "-") + " |")
    t += ["", "## With one louder off-source trial allowed", "",
          "Found: at most one of the 100 off-source trials is louder (false-alarm probability at most 2/101). "
          "A single glitch among the trials of a site then no longer hides every signal of that site.", "",
          "| Detectors | found, none louder | found, at most one louder | same, SNR of 8 and above | SNR at which "
          "half are found | distance found by half (Mpc) | second loudest off-source trial, median (range) | "
          "sites with a trial above 8.5 |", "|---|---|---|---|---|---|---|---|"]
    for c in CONFIGS:
        rs = [r for r in rows if r["config"] == c]
        if not rs:
            continue
        h = _half([r["snr"] for r in rs], [r["found_2"] for r in rs])
        sec = sorted({r["site"]: r["second_offsource"] for r in rs if r["second_offsource"]}.values())
        loud = sorted({r["site"] for r in rs if (r["loudest_offsource"] or 0) > 8.5})
        hi = [r for r in rs if r["snr"] >= 8]
        d = sorted(100.0 * refs[s][c] / h for s in refs) if h else []
        t.append(f"| {c} | {sum(r['found'] for r in rs)}/{len(rs)} | {sum(r['found_2'] for r in rs)}/{len(rs)} | "
                 f"{sum(r['found_2'] for r in hi)}/{len(hi)} | " + (f"{h:.1f}" if h else "-") + " | "
                 + (f"{d[len(d) // 2]:.0f} ({d[0]:.0f} to {d[-1]:.0f})" if d else "-") + " | "
                 + (f"{sec[len(sec) // 2]:.2f} ({sec[0]:.2f} to {sec[-1]:.2f})" if sec else "-") + " | "
                 + (", ".join(loud) or "none") + " |")
    t += ["", "## As a distance", "",
          "Distance at which half are found for two stars of 1.4 solar masses seen face-on, at the position "
          "and time of each site (median over the sites, smallest and largest), and the distance at which the "
          "same source has an optimal SNR of 8 in the same detectors.", "",
          "| Detectors | found by half (Mpc) | optimal SNR of 8 (Mpc) | ratio |", "|---|---|---|---|"]
    for c in CONFIGS:
        if half.get(c):
            d = sorted(100.0 * refs[s][c] / half[c] for s in refs)
            d8 = sorted(100.0 * refs[s][c] / 8.0 for s in refs)
            t.append(f"| {c} | {d[len(d) // 2]:.0f} ({d[0]:.0f} to {d[-1]:.0f}) | {d8[len(d8) // 2]:.0f} | {8.0 / half[c]:.2f} |")
    t += ["", "## By kind of source", "",
          "| Detectors | within 30 degrees of the axis | others | total mass at most 3.2 | above | mass ratio below 1.3 | "
          "above | statistic over optimal SNR, found (median) |", "|---|---|---|---|---|---|---|---|"]

    def fr(rs):
        return f"{sum(r['found'] for r in rs)}/{len(rs)}" if rs else "-"
    for c in CONFIGS:
        rs = [r for r in rows if r["config"] == c]
        if rs:
            q = [r["statistic"] / r["snr"] for r in rs if r["found"]]
            t.append(f"| {c} | {fr([r for r in rs if r['on_axis']])} | {fr([r for r in rs if not r['on_axis']])} | "
                     f"{fr([r for r in rs if r['kilonova']])} | {fr([r for r in rs if not r['kilonova']])} | "
                     f"{fr([r for r in rs if r['mass1'] / r['mass2'] < 1.3])} | "
                     f"{fr([r for r in rs if r['mass1'] / r['mass2'] >= 1.3])} | "
                     + (f"{np.median(q):.2f}" if q else "-") + " |")
    if ref:
        t += _compare(rows, [r for d in ref for r in json.loads((d / "results.json").read_text())],
                      " and ".join(str(d) for d in ref))
    (out / "report.md").write_text("\n".join(t) + "\n")
    print("\n".join(t))


def _view(r: dict) -> float:
    """Viewing angle in degrees, from the nearer pole."""
    d = math.degrees(r["inclination"])
    return min(d, 180.0 - d)


def _compare(rows: list, ref_rows: list, name: str) -> list:
    """This run against a reference run (the last one given that has the injection), injection by injection."""
    old = {(r["site"], r["injection"]): r for r in ref_rows}
    pairs = [(old[(r["site"], r["injection"])], r) for r in rows if (r["site"], r["injection"]) in old]
    t = ["", f"## Against the reference ({name}), injection by injection", "",
         "The same injections and sites in the reference run and in this run, each with its own off-source "
         "trials, by the viewing angle from the nearer pole. Gained: found here and not in the reference; lost: "
         "the reverse. p: two-sided sign test on gained and lost.", ""]
    for title, key in (("no off-source trial louder", "found"), ("at most one off-source trial louder", "found_2")):
        t += [f"### Found: {title}", "",
              "| Detectors | Viewing angle (degrees) | n | reference | this run | gained | lost | p | loudest trial, "
              "reference (median) | this run |", "|---|---|---|---|---|---|---|---|---|---|"]
        for c in [c for c in CONFIGS if any(n["config"] == c for _, n in pairs)] + ["all"]:
            for lab, lo_v, hi_v in (("below 30", 0, 30), ("30 to 60", 30, 60), ("above 60", 60, 91)):
                ps = [(o, n) for o, n in pairs if (c == "all" or n["config"] == c) and lo_v <= _view(n) < hi_v]
                if not ps:
                    continue
                g = sum(n[key] and not o[key] for o, n in ps)
                lo = sum(o[key] and not n[key] for o, n in ps)
                pv = min(1.0, 2 * sum(math.comb(g + lo, k) for k in range(min(g, lo) + 1)) / 2 ** (g + lo))
                med = [float(np.median([x["loudest_offsource"] for x in (o if i == 0 else n for o, n in ps)]))
                       for i in (0, 1)]
                t.append(f"| {c} | {lab} | {len(ps)} | {sum(o[key] for o, _ in ps)} | {sum(n[key] for _, n in ps)} | "
                         f"{g} | {lo} | {pv:.2g} | {med[0]:.2f} | {med[1]:.2f} |")
        t.append("")
    t += ["Statistic of the injections whose candidate is at the merger time in both runs, this run over the reference "
          "(median): " + "; ".join(
              f"viewing angle {lab}, {np.median([n['statistic'] / o['statistic'] for o, n in ins]):.3f} ({len(ins)})"
              for lab, ins in ((lab, [(o, n) for o, n in pairs if a <= _view(n) < b and o["at_time"] and n["at_time"]])
                               for lab, a, b in (("below 30", 0, 30), ("30 to 60", 30, 60), ("above 60", 60, 91)))
              if ins) + ".", ""]
    return t


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["sites", "plan", "collect", "grb", "dist", "gbm"])
    ap.add_argument("--b", type=Path, default=Path("runs_b"), help="the directory of block B (frames, manifests)")
    ap.add_argument("--out", type=Path, default=Path("runs_limit"))
    ap.add_argument("--ref", type=Path, nargs="+", default=None,
                    help="grb, dist, gbm: the run without prior; collect: the runs to compare with, injection by "
                         "injection (of two that have an injection, the last given)")
    ap.add_argument("--n", type=int, default=20)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--workers", type=int, default=1)
    args = ap.parse_args()
    if args.cmd == "sites":
        cmd_sites(args.b, args.out, args.n, args.seed)
    elif args.cmd == "plan":
        cmd_plan(args.b, args.out, args.seed, args.workers)
    elif args.cmd == "grb":
        cmd_grb(args.ref[0], args.out)
    elif args.cmd == "gbm":
        cmd_gbm(args.ref[0], args.out, args.seed)
    elif args.cmd == "dist":
        cmd_dist(args.ref[0], args.out)
    else:
        cmd_collect(args.out, args.seed, args.ref)


if __name__ == "__main__":
    main()
