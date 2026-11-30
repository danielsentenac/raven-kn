"""Block A: do the EM priors recover weak signals that a search without them misses?

Simulated binary neutron stars are added to public O2 data (August 2017,
three detectors) and searched with the targeted search in three
configurations: no prior (``free``), the inclination prior (``circular``
polarisation) and the inclination and distance priors (``distance``).

To keep the cost down the background is shared. A **site** is one time and
one sky position (the middle of a 4096 s GWOSC file with all three detectors
observing, away from the catalogued events). At each site:

* the background of each configuration is measured once, by 100 off-source
  trials around the window, without any injection. The distance prior
  changes the statistic, so that configuration has one background per
  distance bin (5 bins);
* 10 injections inside the EM priors (viewing angle below 30 degrees, two per
  distance bin, face-on optimal SNR of 5 to 12 across the bins) and 2 controls
  outside them (viewing angle 60 to 90 degrees, closer, searched without and
  with the inclination prior only) are each searched alone, without
  off-source trials, and compared with the background of their site.

    python a_inject.py sites   --out runs_a [--n 20]      choose the sites, download their frames (GWOSC)
    python a_inject.py plan    --out runs_a               injections, requests and the list of jobs
    condor_submit paper/a_jobs.sub                        (from ~/raven_kn_paper)
    python a_inject.py collect --out runs_a               efficiency per configuration

An injection is found when the loudest candidate of its window lies within
0.1 s of its merger and is louder than every off-source trial of its site
and configuration (false-alarm probability below 1/101).
"""
import argparse
import json
import math
import subprocess
from pathlib import Path

import numpy as np

T0, T1 = 1185580818, 1187733618                 # 2017-08-01 (Virgo joins O2) to the end of O2
EVENTS = (1186302519, 1186741861, 1187008882, 1187058327, 1187529256)   # GW170809, 0814, 0817, 0818, 0823
IFOS = ("H1", "L1", "V1")
CHANNEL = "{ifo}:GWOSC-4KHZ_R1_STRAIN"
MCHIRP_RANGE = (1.205, 1.235)                    # searched (detector frame); injections in 1.21-1.23
VIEW_MAX_DEG = 30.0
SNR_RANGE = (5.0, 12.0)                          # face-on optimal network SNR across the distance bins
N_BINS, PER_BIN, N_CONTROL, N_OFFSOURCE = 5, 2, 2, 100
CONFIGS = {"free": "--polarisation free", "circular": "--polarisation circular",
           "distance": "--polarisation circular --distance-prior"}


def _links(ifo):
    import urllib.request
    u = f"https://gwosc.org/archive/links/O2_4KHZ_R1/{ifo}/{T0}/{T1}/json/"
    with urllib.request.urlopen(u, timeout=120) as r:
        return [s for s in json.loads(r.read())["strain"] if s["format"] == "gwf"]


def cmd_sites(out: Path, n: int, seed: int):
    files = {ifo: {s["GPSstart"]: s for s in _links(ifo)} for ifo in IFOS}
    full = sorted(g for g in files["H1"]
                  if all(g in files[i] and files[i][g]["duty_cycle"] >= 100 and files[i][g]["duration"] == 4096
                         for i in IFOS)
                  and not any(g - 600 <= e <= g + 4096 + 600 for e in EVENTS))
    print(len(full), "files of 4096 s with the three detectors observing throughout, away from the events")
    rng = np.random.default_rng(seed)
    pick = [full[int(k)] for k in np.linspace(0, len(full) - 1, n).round()]
    (out / "frames").mkdir(parents=True, exist_ok=True)
    sites = []
    for k, g in enumerate(pick):
        site = {"id": f"s{k:02d}", "file_gps": g, "gps": float(g + 2048),
                "ra_deg": float(rng.uniform(0, 360)), "dec_deg": float(np.degrees(np.arcsin(rng.uniform(-1, 1)))),
                "frames": {}}
        for ifo in IFOS:
            url = files[ifo][g]["url"]
            f = out / "frames" / url.rsplit("/", 1)[1]
            if not f.exists() or f.stat().st_size < 1e6:
                subprocess.run(["curl", "-sSL", "--retry", "5", "-o", str(f), url], check=True)
            site["frames"][ifo] = f.name
        sites.append(site)
        print(site["id"], g, {i: site["frames"][i] for i in IFOS}, flush=True)
    (out / "sites.json").write_text(json.dumps(sites, indent=1))


def _fetcher(out: Path, site: dict):
    from raven_kn.targeted.search import file_fetcher
    return file_fetcher({i: f"{out / 'frames' / site['frames'][i]}:{CHANNEL.format(ifo=i)}" for i in IFOS})


def _masses(rng):
    mc, q = rng.uniform(1.21, 1.23), rng.uniform(1.0, 1.25)
    m2 = mc * (1 + q) ** 0.2 / q ** 0.6
    return float(q * m2), float(m2)


def _site_psds(fetch, gps: float, psd_s: float = 256.0) -> dict:
    """Noise spectrum of each detector before the injection time (as
    :func:`raven_kn.targeted.search.injection_optimal_snr`), read once per site."""
    import pycbc.psd
    out = {}
    for ifo in IFOS:
        ts = fetch(ifo, gps - 16 - psd_s, gps - 16)
        fs = 1.0 / float(ts.delta_t)
        out[ifo] = (pycbc.psd.welch(ts, seg_len=int(16 * fs), seg_stride=int(8 * fs), avg_method="median"),
                    float(ts.delta_t))
    return out


def _snr(inj: dict, psds: dict, f_low: float = 30.0) -> dict:
    """Optimal SNR of an injection in each detector and in the network."""
    import pycbc.psd
    from pycbc.filter import sigma
    from raven_kn.targeted.search import _injection_strain, read_injections
    inj, cache, out = read_injections(inj)[0], {}, {}
    for ifo, (psd, dt) in psds.items():
        sig = _injection_strain(inj, ifo, dt, cache)
        h = sig[len(sig) % 2:].to_frequencyseries()
        p = pycbc.psd.interpolate(psd, h.delta_f)
        p.resize(len(h))
        out[ifo] = float(sigma(h, psd=p, low_frequency_cutoff=f_low, high_frequency_cutoff=0.45 / dt))
    out["network"] = float(np.sqrt(sum(v ** 2 for v in out.values())))
    return out


def plan_site(args):
    """Requests, injections and jobs of one site (its own random stream, so
    the sites can be planned in any order and in parallel)."""
    out, site, k, seed = args
    rng = np.random.default_rng([seed, k])
    v = math.radians(VIEW_MAX_DEG)
    jobs, plan = [], []
    d = out / site["id"]
    d.mkdir(exist_ok=True)
    psds = _site_psds(_fetcher(out, site), site["gps"])
    base = {"gps": site["gps"], "ra_deg": site["ra_deg"], "dec_deg": site["dec_deg"]}
    snr100 = _snr({**base, "mass1": 1.4, "mass2": 1.4, "distance_mpc": 100.0}, psds)     # face-on, 100 Mpc
    edges = np.geomspace(100 * snr100["network"] / SNR_RANGE[1], 100 * snr100["network"] / SNR_RANGE[0],
                         N_BINS + 1)
    for b in range(N_BINS):                                             # the request of the bin: its EM priors
        (d / f"req_b{b}.json").write_text(json.dumps({
            "optical": f"{site['id']}_b{b}", "ra_deg": site["ra_deg"], "dec_deg": site["dec_deg"],
            "gps_start": site["gps"] - 5.0, "gps_end": site["gps"] + 1.0, "mchirp_range": MCHIRP_RANGE,
            "priors": {"luminosity_distance_mpc": [float(edges[b]), float(edges[b + 1])],
                       "viewing_angle_deg": [0.0, VIEW_MAX_DEG],
                       "inclination_ranges_rad": [[0.0, v], [math.pi - v, math.pi]]}}, indent=1))
        jobs.append((site["id"], "bg", "distance", b, "-"))
    jobs += [(site["id"], "bg", "free", 0, "-"), (site["id"], "bg", "circular", 0, "-")]
    injs = []
    for b in range(N_BINS):
        for _ in range(PER_BIN):
            c = rng.uniform(math.cos(v), 1.0) * rng.choice([-1, 1])
            injs.append((b, False, float(np.exp(rng.uniform(np.log(edges[b]), np.log(edges[b + 1])))),
                         float(math.acos(c))))
    for _ in range(N_CONTROL):                                          # outside the prior: nearly edge-on
        injs.append((int(rng.integers(0, N_BINS)), True, None,
                     float(math.acos(rng.uniform(0.0, 0.5) * rng.choice([-1, 1])))))
    for n, (b, control, dist, incl) in enumerate(injs):
        m1, m2 = _masses(rng)
        inj = {**base, "mass1": m1, "mass2": m2, "distance_mpc": dist or 100.0, "inclination": incl,
               "polarization": float(rng.uniform(0, math.pi)), "coa_phase": float(rng.uniform(0, 2 * math.pi))}
        if control:                                                      # close enough to be seen: SNR 8 to 14
            inj["distance_mpc"] = float(100.0 * _snr(inj, psds)["network"] / rng.uniform(8.0, 14.0))
        inj["optimal_snr"] = _snr(inj, psds)
        name = f"i{n:02d}"
        (d / f"{name}.json").write_text(json.dumps(inj, indent=1))
        plan.append({"site": site["id"], "injection": name, "bin": b, "control": control, **inj})
        for cfg in ("free", "circular") + (() if control else ("distance",)):
            jobs.append((site["id"], "inj", cfg, b, name))
    return jobs, plan, (f"{site['id']} face-on SNR at 100 Mpc {snr100['network']:.1f}; distance bins "
                        f"{np.round(edges).astype(int).tolist()}")


def cmd_plan(out: Path, seed: int, workers: int = 1):
    from concurrent.futures import ProcessPoolExecutor
    sites = json.loads((out / "sites.json").read_text())
    jobs, plan = [], []
    tasks = [(out, s, k, seed) for k, s in enumerate(sites)]
    with ProcessPoolExecutor(workers) as ex:
        for j, p, msg in (ex.map(plan_site, tasks) if workers > 1 else map(plan_site, tasks)):
            jobs += j
            plan += p
            print(msg, flush=True)
    (out / "plan.json").write_text(json.dumps(plan, indent=1))
    (out / "jobs.txt").write_text("".join(" ".join(map(str, j)) + "\n" for j in jobs))
    # the same list as HTCondor reads it (a_jobs.sub): label, injection file and the frames of the site
    fr = {s["id"]: s["frames"] for s in sites}
    with open(out / "queue.txt", "w") as fh:
        for site, kind, cfg, b, inj in jobs:
            tag = f"{cfg}_b{b}" if kind == "bg" else f"{inj}_{cfg}"
            injfile = f"{out}/{site}/{inj}.json" if kind == "inj" else f"{out}/{site}/req_b0.json"
            fh.write(f"{site}, {kind}, {cfg}, {b}, {inj}, {tag}, {injfile}, "
                     + ", ".join(fr[site][i] for i in IFOS) + "\n")
    print(len(plan), "injections,", len(jobs), "jobs,", sum(j[1] == "bg" for j in jobs), "of them backgrounds")


def _load(p: Path):
    try:
        return json.loads(p.read_text())
    except (OSError, ValueError):
        return None


def cmd_collect(out: Path):
    plan = json.loads((out / "plan.json").read_text())
    rows, missing = [], 0
    for p in plan:
        d = out / p["site"]
        for cfg in ("free", "circular") + (() if p["control"] else ("distance",)):
            bg = _load(d / f"bg_{cfg}_b{p['bin'] if cfg == 'distance' else 0}_targeted_result.json")
            res = _load(d / f"inj_{p['injection']}_{cfg}_targeted_result.json")
            if not bg or not res:
                missing += 1
                continue
            off = bg["subsegments"][0].get("offsource") or []
            s = res["subsegments"][0]
            at_time = abs(s["loudest_gps"] - p["gps"]) < 0.1
            rows.append({**{k: p[k] for k in ("site", "injection", "bin", "control", "distance_mpc", "inclination")},
                         "optimal_snr": p["optimal_snr"]["network"], "config": cfg, "statistic": s["loudest_rho_net"],
                         "at_time": at_time, "n_offsource": len(off), "loudest_offsource": max(off) if off else None,
                         "found": bool(at_time and off and s["loudest_rho_net"] > max(off)),
                         "p_value": float((sum(x >= s["loudest_rho_net"] for x in off) + 1) / (len(off) + 1))
                         if off and at_time else 1.0})
    (out / "results.json").write_text(json.dumps(rows, indent=1))
    t = ["# Weak signals and the EM priors (block A)", "",
         f"{len({(r['site'], r['injection']) for r in rows})} injections with results, {missing} runs missing. "
         f"Found: loudest candidate within 0.1 s of the merger and above every off-source trial of its site.", ""]
    edges = [0, 6, 7, 8, 9, 10, 12, 99]
    for label, sel in (("Inside the priors (viewing angle below 30 degrees)", False),
                       ("Controls outside the inclination prior (60 to 90 degrees)", True)):
        rs = [r for r in rows if r["control"] == sel]
        cfgs = [c for c in CONFIGS if any(r["config"] == c for r in rs)]
        t += [f"## {label}", "", "| Optimal network SNR | " + " | ".join(cfgs) + " |", "|---|" + "---|" * len(cfgs)]
        for lo, hi in zip(edges[:-1], edges[1:]):
            cells = []
            for c in cfgs:
                x = [r["found"] for r in rs if r["config"] == c and lo <= r["optimal_snr"] < hi]
                cells.append(f"{sum(x)}/{len(x)}" if x else "-")
            if any(c != "-" for c in cells):
                t.append(f"| {lo} to {hi} | " + " | ".join(cells) + " |")
        cells = [f"{sum(r['found'] for r in rs if r['config'] == c)}/{sum(r['config'] == c for r in rs)}" for c in cfgs]
        t += ["| all | " + " | ".join(cells) + " |", ""]
    by = {}
    for r in rows:
        by.setdefault((r["site"], r["config"], r["bin"] if r["config"] == "distance" else 0), r["loudest_offsource"])
    for c in CONFIGS:
        v = [x for (s, cfg, b), x in by.items() if cfg == c and x is not None]
        if v:
            t.append(f"- Loudest off-source trial, {c}: median {np.median(v):.2f} (range {min(v):.2f} to {max(v):.2f}) "
                     f"over {len(v)} backgrounds.")
    (out / "report.md").write_text("\n".join(t) + "\n")
    print("\n".join(t))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["sites", "plan", "collect"])
    ap.add_argument("--out", type=Path, default=Path("runs_a"))
    ap.add_argument("--n", type=int, default=20)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--workers", type=int, default=1, help="plan: sites planned at the same time")
    a = ap.parse_args()
    if a.cmd == "sites":
        cmd_sites(a.out, a.n, a.seed)
    elif a.cmd == "plan":
        cmd_plan(a.out, a.seed, a.workers)
    else:
        cmd_collect(a.out)


if __name__ == "__main__":
    main()
