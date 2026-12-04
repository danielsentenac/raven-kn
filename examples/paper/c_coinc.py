"""Block C: joint FAR of simulated kilonovae with simulated GW alerts, true pairs and chance pairs.

The GW side is the LVK observing-scenario simulation (Zenodo
10.5281/zenodo.18709319, CC-BY 4.0): for each detected event its true
position, distance and masses (``injections.dat``), its SNR and sky areas
(``allsky.dat``) and its BAYESTAR multi-order sky map (``allsky/<id>.fits``,
whose header gives the event time). The kilonova side is the injection study
of this repository (``examples/injections``): for each simulated kilonova
and each fitted model, the merger-time window of the pipeline, kept as its
two edges relative to the true merger.

* **True pair**: a binary neutron star of the simulation and an optical
  transient at its true position, with a host redshift at its true distance
  (the redshift error of the simulated kilonova), and the window of a
  simulated kilonova of comparable distance placed on its merger time.
* **Chance pair**: any event of the simulation (binary black holes too) and
  an unrelated transient whose window happens to contain it: random
  position, the distance and window of a simulated kilonova.

    python c_coinc.py fetch   --scenario O4-HLV --data observing_scenarios      (range requests on the zip,
                                                                                or files of an unpacked copy)
    python c_coinc.py windows --out runs_coinc --sims injections/runs_inj injections/runs_inj_rubin ...
    python c_coinc.py pairs   --out runs_coinc --scenario O4-HLV --data observing_scenarios
    python c_coinc.py area    --src runs_coinc --out runs_coinc_v2 --scenario O4-HLV --data observing_scenarios
    python c_coinc.py report  --out runs_coinc_v2 --scenario O4-HLV

The GW FAR of a simulated event is not a real one (the simulation applies an
SNR threshold). Every joint FAR is therefore computed for a reference GW FAR
(``FAR_REF``, the LVK threshold of a significant alert); it scales linearly
with it, and the overlaps are stored.

Two sky terms are compared. RAVEN's joint FAR, temporal FAR / sky overlap, is
an upper bound of the rate of chance coincidences (the overlap of an unrelated
position has mean 1, so it exceeds c with a probability of at most 1 / c, and
of much less for a real map). The rate itself is the temporal FAR times the
fraction of the sky at least as probable as the transient position (the
searched area over 4 pi), uniform between 0 and 1 for an unrelated position.
``area`` adds that fraction to the pairs of an earlier run, from the stored
overlap and the multi-order map (the overlap is the probability density of
the pixel times 4 pi), and for each chance pair the probability, over all sky
positions, that each FAR is below each threshold: the calibration is then
known without the noise of the positions drawn.
"""
import argparse
import io
import json
import zipfile
from pathlib import Path

import numpy as np
from astropy.cosmology import Planck18, z_at_value
from astropy.io import fits
from astropy.table import Table
from astropy.time import Time
import astropy.units as u

URL = "https://zenodo.org/api/records/18709319/files/runs.zip/content"
SIZE = 25174621302
FAR_REF = 3.9e-7            # Hz, one per month: LVK threshold of a significant CBC alert
THRESHOLDS = {"one per month": 3.9e-7, "one per year": 3.2e-8, "one per 10 years": 3.2e-9}
NS_MAX = 3.0                # Msun, as in the simulation's own classification
D_MATCH = 0.25              # a kilonova window is used for a BNS within +-25 % of its distance


class RemoteZip(io.RawIOBase):
    """The Zenodo archive read by HTTP range requests (members are fetched
    one by one, without downloading 25 GB)."""

    def __init__(self):
        self.pos = 0

    def seekable(self):
        return True

    def readable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, off, whence=0):
        self.pos = off if whence == 0 else (self.pos + off if whence == 1 else SIZE + off)
        return self.pos

    def readinto(self, b):
        import urllib.request
        n = min(len(b), SIZE - self.pos)
        if n <= 0:
            return 0
        for k in range(5):
            try:
                req = urllib.request.Request(URL, headers={"Range": f"bytes={self.pos}-{self.pos + n - 1}"})
                with urllib.request.urlopen(req, timeout=180) as r:
                    data = r.read()
                break
            except Exception:
                if k == 4:
                    raise
                import time
                time.sleep(15 * (k + 1))
        b[:len(data)] = data
        self.pos += len(data)
        return len(data)


def is_bns(t):
    return (np.asarray(t["mass1"]) < NS_MAX) & (np.asarray(t["mass2"]) < NS_MAX)


def cmd_fetch(data: Path, scenario: str, n_other: int, seed: int, max_bns: int | None = None):
    """Tables of the scenario, the maps of all its BNS and of ``n_other``
    other events (for the chance pairs)."""
    base = f"runs/{scenario}/fullpop4/"
    dest = data / base
    (dest / "allsky").mkdir(parents=True, exist_ok=True)
    local = data / "runs.zip"
    complete = local.exists() and local.stat().st_size == SIZE      # the whole archive was downloaded
    z = zipfile.ZipFile(local) if complete else zipfile.ZipFile(io.BufferedReader(RemoteZip(), buffer_size=1 << 20))
    for n in ("injections.dat", "allsky.dat", "coincs.dat"):
        if not (dest / n).exists():
            (dest / n).write_bytes(z.read(base + n))
    inj = Table.read(dest / "injections.dat", format="ascii.fast_tab")
    sky = Table.read(dest / "allsky.dat", format="ascii.fast_tab")
    bns = set(np.asarray(inj["simulation_id"])[is_bns(inj)].tolist()[:max_bns])      # max_bns: a quick trial
    rng = np.random.default_rng(seed)
    others = [int(s) for s, b in zip(np.asarray(inj["simulation_id"]), is_bns(inj)) if not b]
    chosen = set(rng.choice(others, size=min(n_other, len(others)), replace=False).tolist())
    sel = {"bns": [], "other": []}
    rows = [(int(r["coinc_event_id"]), int(r["simulation_id"])) for r in sky]
    todo = [(c, s) for c, s in rows if s in bns or s in chosen]
    for k, (c, s) in enumerate(todo):
        sel["bns" if s in bns else "other"].append({"coinc_event_id": c, "simulation_id": s})
        f = dest / "allsky" / f"{c}.fits"
        if not f.exists():
            f.write_bytes(z.read(f"{base}allsky/{c}.fits"))
        if k % 50 == 0:
            print(f"{k}/{len(todo)} maps", flush=True)
    (dest / "selection.json").write_text(json.dumps(sel))
    print(scenario, len(sel["bns"]), "BNS maps,", len(sel["other"]), "other maps")


def cmd_windows(out: Path, sims: list[Path]):
    from raven_kn.connection import load_optical
    from raven_kn.treatment import lightcurve_fit as lcf
    from raven_kn.treatment.t0 import estimate_window
    rows = []
    for run in sims:
        for i in json.loads((run / "injections.json").read_text()):
            for model in ("Bu2019lm", "Ka2017"):
                kn = load_optical(run / f"{i['name']}.json")
                try:
                    lcf.import_result(kn, run / "fits" / f"{i['name']}__{model}")
                except Exception as e:
                    print("skipped", run.name, i["name"], model, type(e).__name__, flush=True)
                    continue
                w = estimate_window(kn)                      # as the pipeline: fit + margin 0.75, cut by the bracket
                t = i["t0_gps"]
                rows.append({"set": run.name, "name": i["name"], "fit_model": model,
                             "same_model": i["truth_model"] == model, "d_mpc": i["params"]["luminosity_distance"],
                             "rel_start_s": w.gps_start - t, "rel_end_s": w.gps_end - t, "method": w.method,
                             "covered": bool(w.gps_start <= t <= w.gps_end),
                             "z_err": kn.redshift.z_err if kn.redshift else 1e-3,
                             "z_kind": kn.redshift.kind if kn.redshift else "spectroscopic"})
    out.mkdir(parents=True, exist_ok=True)
    (out / "windows.json").write_text(json.dumps(rows, indent=1))
    w = np.array([r["rel_end_s"] - r["rel_start_s"] for r in rows]) / 3600
    print(len(rows), "windows; covered", sum(r["covered"] for r in rows), "; width h (median, 10-90 %):",
          np.round(np.percentile(w, [50, 10, 90]), 1))


def _z(d_mpc: float) -> float:
    return float(z_at_value(Planck18.luminosity_distance, d_mpc * u.Mpc, zmax=5.0))


def cmd_pairs(out: Path, data: Path, scenario: str, per_bns: int, per_event: int, seed: int):
    from raven_kn.connection import OpticalTransient, Redshift
    from raven_kn.search import coinc_far
    from raven_kn.skymap import read_gw_skymap
    from raven_kn.treatment.distance_inclination import posterior_for
    from raven_kn.treatment.t0 import MergerTimeWindow
    base = data / "runs" / scenario / "fullpop4"
    inj = {int(r["simulation_id"]): r for r in Table.read(base / "injections.dat", format="ascii.fast_tab")}
    sky = {int(r["coinc_event_id"]): r for r in Table.read(base / "allsky.dat", format="ascii.fast_tab")}
    sel = json.loads((base / "selection.json").read_text())
    wins = json.loads((out / "windows.json").read_text())
    d_win = np.array([w["d_mpc"] for w in wins])
    rng = np.random.default_rng(seed)
    dest = out / scenario
    dest.mkdir(parents=True, exist_ok=True)

    def pair(c, s, w, true_pair):
        r, a = inj[s], sky[c]
        f = base / "allsky" / f"{c}.fits"
        t = float(Time(fits.getheader(f, 1)["DATE-OBS"], scale="utc").gps)
        if true_pair:
            ra, dec, d = float(np.degrees(r["longitude"])), float(np.degrees(r["latitude"])), float(r["distance"])
            start, end = t + w["rel_start_s"], t + w["rel_end_s"]
        else:                                    # unrelated transient: anywhere, at its own distance, window on the event
            ra, dec, d = float(rng.uniform(0, 360)), float(np.degrees(np.arcsin(rng.uniform(-1, 1)))), w["d_mpc"]
            width = w["rel_end_s"] - w["rel_start_s"]
            start = t - rng.uniform(0, width)
            end = start + width
        kn = OpticalTransient(f"{'true' if true_pair else 'chance'}_{c}_{w['name']}", ra, dec,
                              redshift=Redshift(_z(d), w["z_err"], w["z_kind"], "simulated host"))
        post = posterior_for(kn)
        res = coinc_far(kn, {"far": FAR_REF, "superevent_id": f"{scenario}-{c}"},
                        MergerTimeWindow(start, end, w["method"]), gw_skymap=maps(f), post=post)
        return {"true_pair": true_pair, "coinc_event_id": c, "simulation_id": s,
                "bns": bool(r["mass1"] < NS_MAX and r["mass2"] < NS_MAX), "gw_distance_mpc": float(r["distance"]),
                "snr": float(a["snr"]), "area90_deg2": float(a["area(90)"]), "kn_distance_mpc": d,
                "window": {k: w[k] for k in ("set", "name", "fit_model", "same_model")},
                "window_h": (end - start) / 3600, "merger_in_window": bool(start <= t <= end),
                "ra_deg": ra, "dec_deg": dec,
                **{k: res.get(k) for k in ("temporal_coinc_far", "spatiotemporal_coinc_far",
                                           "spatiotemporal_distance_coinc_far", "spatiotemporal_area_coinc_far",
                                           "skymap_overlap", "skymap_searched_fraction",
                                           "distance_overlap", "distance_overlap_valid", "kn_rate")}}

    cache = {}

    def maps(f):
        if f not in cache:
            cache.clear()                        # one map in memory at a time
            cache[f] = read_gw_skymap(f)
        return cache[f]

    with open(dest / "pairs.jsonl", "w") as fh:
        n = 0
        for e in sel["bns"]:
            d = float(inj[e["simulation_id"]]["distance"])
            near = np.flatnonzero(np.abs(d_win - d) <= D_MATCH * d)
            if near.size == 0:                   # no simulated kilonova that far: not paired, counted in the report
                fh.write(json.dumps({"true_pair": True, "unmatched": True, "gw_distance_mpc": d,
                                     "coinc_event_id": e["coinc_event_id"]}) + "\n")
                continue
            for k in rng.choice(near, size=min(per_bns, near.size), replace=False):
                fh.write(json.dumps(pair(e["coinc_event_id"], e["simulation_id"], wins[int(k)], True)) + "\n")
            n += 1
            if n % 25 == 0:
                print(n, "BNS paired", flush=True)
                fh.flush()
        for n, e in enumerate(sel["bns"] + sel["other"]):
            for k in rng.integers(0, len(wins), size=per_event):
                fh.write(json.dumps(pair(e["coinc_event_id"], e["simulation_id"], wins[int(k)], False)) + "\n")
            if n % 50 == 0:
                print(n, "events with chance pairs", flush=True)
                fh.flush()


def _moc_overlaps(f: Path):
    """Of a multi-order sky map: the sky overlap of a point in each pixel, in decreasing order, and the
    fraction of the sky covered down to each."""
    t = Table.read(f)
    level = np.floor(np.log2(np.asarray(t["UNIQ"], dtype=float) / 4) / 2)
    area = 4 * np.pi / (12 * 4.0 ** level)
    rho = np.abs(np.asarray(t["PROBDENSITY"], dtype=float))
    ov = rho * 4 * np.pi / np.sum(rho * area)
    o = np.argsort(-ov)
    return ov[o], np.cumsum(area[o]) / (4 * np.pi)


def cmd_area(src: Path, out: Path, data: Path, scenario: str):
    """Adds to the pairs of ``src`` the fraction of the sky at least as probable as the transient position and
    the joint FAR made with it, and to the chance pairs the probability over all positions of passing each
    threshold (see the top of the file). Written to ``out``; ``src`` is not modified."""
    base = data / "runs" / scenario / "fullpop4" / "allsky"
    rows = [json.loads(line) for line in (src / scenario / "pairs.jsonl").read_text().splitlines()]
    cache = {}

    def above(c, v):                                 # fraction of the sky where the overlap is at least v
        if c not in cache:
            cache[c] = _moc_overlaps(base / f"{c}.fits")
        ov, cum = cache[c]
        k = int(np.searchsorted(-ov, -v * (1 - 1e-6), side="right"))
        return float(cum[k - 1]) if k else 0.0

    def within(c, a):                                # probability that the fraction is at most a
        ov, cum = cache[c]
        k = int(np.searchsorted(cum, a * (1 + 1e-9), side="right"))
        return float(cum[k - 1]) if k else 0.0
    unmatched = 0
    for r in rows:
        if r.get("unmatched"):
            continue
        c, i, ft = r["coinc_event_id"], r.get("skymap_overlap") or 0.0, r["temporal_coinc_far"]
        s = above(c, i) if i > 0 else 1.0
        if i > 0 and np.min(np.abs(cache[c][0] / i - 1)) > 1e-5:
            unmatched += 1                           # the stored overlap is not a pixel of the map: should not happen
        r["skymap_searched_fraction"] = s
        r["spatiotemporal_area_coinc_far"] = ft * s
        if not r["true_pair"]:
            r["exact"] = {"spatiotemporal_coinc_far": [above(c, ft / x) for x in THRESHOLDS.values()],
                          "spatiotemporal_area_coinc_far": [within(c, x / ft) for x in THRESHOLDS.values()]}
    (out / scenario).mkdir(parents=True, exist_ok=True)
    (out / scenario / "pairs.jsonl").write_text("".join(json.dumps(r) + "\n" for r in rows))
    print(scenario, len(rows), "pairs;", unmatched, "with an overlap not found in the map")


def cmd_report(out: Path, scenario: str):
    rows = [json.loads(line) for line in (out / scenario / "pairs.jsonl").read_text().splitlines()]
    true = [r for r in rows if r["true_pair"] and not r.get("unmatched")]
    unmatched = [r for r in rows if r.get("unmatched")]
    chance = [r for r in rows if not r["true_pair"]]
    keys = (("temporal_coinc_far", "time"), ("spatiotemporal_coinc_far", "time x sky"),
            ("spatiotemporal_distance_coinc_far", "time x sky x distance"))
    AREA, AREA_D = "spatiotemporal_area_coinc_far", "area_distance"
    with_area = any(r.get(AREA) is not None for r in true + chance)
    if with_area:                                    # the distance overlap applied to the area form: computed here
        for r in true + chance:
            r[AREA_D] = r[AREA] / r["distance_overlap"] if r.get("distance_overlap") else None
        keys = keys[:2] + ((AREA, "time x searched area"),) + keys[2:] + ((AREA_D, "time x searched area x distance"),)

    def frac(rs, key, x, need_window=False):
        v = [(r.get(key) is not None and r[key] <= x and (r["merger_in_window"] or not need_window)) for r in rs]
        return float(np.mean(v)) if v else float("nan")
    t = ["# Simulated coincidences (block C), scenario " + scenario, "",
         f"GW FAR of every event set to {FAR_REF:.2g} Hz (one per month); rate of optical candidates "
         f"{true[0]['kn_rate']:.3g} Hz. Joint FARs scale linearly with both.", "",
         f"- BNS of the simulation: {len({r['coinc_event_id'] for r in true}) + len(unmatched)}, of which "
         f"{len(unmatched)} farther than any simulated kilonova (not paired).",
         f"- True pairs: {len(true)}; the window contains the merger in "
         f"{np.mean([r['merger_in_window'] for r in true]):.3f} of them; median window "
         f"{np.median([r['window_h'] for r in true]):.0f} h.",
         f"- Chance pairs: {len(chance)} ({np.mean([r['bns'] for r in chance]):.2f} with a BNS alert).", "",
         "## Fraction of pairs with a joint FAR below a threshold", "",
         "| Pairs | Joint FAR | " + " | ".join(THRESHOLDS) + " |", "|---|---|" + "---|" * len(THRESHOLDS)]
    for label, rs, need in (("True (merger in the window)", true, True), ("Chance", chance, False)):
        for key, name in keys:
            t.append(f"| {label} | {name} | " + " | ".join(f"{frac(rs, key, x, need):.3f}" for x in THRESHOLDS.values()) + " |")
    t += ["", "## Is the joint FAR calibrated on chance pairs?", "",
          "For unrelated pairs, coincidences in time happen at the rate of the temporal FAR. The joint FAR is "
          "calibrated if those kept below a value x happen at a rate x: the ratio below should be 1 "
          "(below 1: conservative; above 1: the FAR is too optimistic). With its standard error and the "
          "number of chance pairs kept.", "",
          "| Joint FAR | " + " | ".join(THRESHOLDS) + " |", "|---|" + "---|" * len(THRESHOLDS)]
    ft = np.array([r["temporal_coinc_far"] for r in chance])
    for key, name in keys[1:]:
        ratios = []
        for x in THRESHOLDS.values():
            w = ft * np.array([r.get(key) is not None and r[key] <= x for r in chance])
            ratios.append(f"{w.mean() / x:.2f} +- {w.std() / np.sqrt(len(w)) / x:.2f} ({int((w > 0).sum())})")
        t.append(f"| {name} | " + " | ".join(ratios) + " |")
        if chance[0].get("exact") and key in chance[0]["exact"]:      # over all sky positions, not those drawn
            pr = np.array([r["exact"][key] for r in chance])
            t.append(f"| {name}, exact over the sky positions | " + " | ".join(
                f"{np.mean(ft * pr[:, k]) / x:.2f}" for k, x in enumerate(THRESHOLDS.values())) + " |")
    if with_area:
        ov = np.array([r["skymap_overlap"] or 0 for r in chance])
        prod = lambda rs: np.array([(r["skymap_overlap"] or 0) * r["skymap_searched_fraction"] for r in rs])
        jd = np.array([(r["skymap_overlap"] or 0) * (r["distance_overlap"] or 0) for r in chance])
        b = np.array([r["bns"] for r in chance])
        pt = prod(true)
        t += ["", "Why the FAR with the sky overlap is conservative: FAR_time / overlap is an upper bound of the rate "
              "of chance coincidences, not that rate. The overlap of an unrelated position has mean 1 (measured on "
              f"the chance pairs: {ov.mean():.2f} +- {ov.std() / np.sqrt(len(ov)):.2f}, so its normalisation is right) "
              "and exceeds c with a probability of at most 1 / c; for a real map, of much less. The rate is "
              "FAR_time x the fraction of the sky at least as probable as the position (searched area / 4 pi), and "
              "overlap x fraction says by how much the bound overstates it: for the true pairs, median "
              f"{np.median(pt):.2f} (10-90 %: {np.percentile(pt, 10):.2f}-{np.percentile(pt, 90):.2f}).",
              "", "The distance overlap of an unrelated pair has no reason to have mean 1 (its reference is a source "
              "uniform in volume out to the BNS horizon, which neither the alerts nor the transients are): overlap of "
              f"sky x distance, mean over the chance pairs {jd.mean():.2f} +- {jd.std() / np.sqrt(len(jd)):.2f} "
              f"({jd[b].mean():.2f} with a BNS alert, {jd[~b].mean():.3f} with another). The FAR with the distance is "
              "conservative by that factor on top of the sky bound, for this mix of alerts only."]
    so = np.array([r["skymap_overlap"] for r in true if r.get("skymap_overlap")])
    do = np.array([r["distance_overlap"] for r in true if r.get("distance_overlap")])
    sc = np.array([r["skymap_overlap"] or 0 for r in chance])
    t += ["", "## Overlaps", "",
          f"- True pairs: sky overlap median {np.median(so):.1f} (10-90 %: {np.percentile(so, 10):.1f}-"
          f"{np.percentile(so, 90):.0f}); distance overlap median {np.median(do):.1f} "
          f"(10-90 %: {np.percentile(do, 10):.1f}-{np.percentile(do, 90):.1f}).",
          f"- Chance pairs: sky overlap is 0 in {np.mean(sc == 0):.2f} of them, above 1 in {np.mean(sc > 1):.3f}."]
    if with_area:
        st = np.array([r["skymap_searched_fraction"] for r in true]) * 41252.96
        t.append(f"- True pairs: searched area (sky at least as probable as the true position) median {np.median(st):.0f} "
                 f"deg2 (10-90 %: {np.percentile(st, 10):.0f}-{np.percentile(st, 90):.0f}).")
    (out / scenario / "report.md").write_text("\n".join(t) + "\n")
    print("\n".join(t))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["fetch", "windows", "pairs", "area", "report"])
    ap.add_argument("--out", type=Path, default=Path("runs_coinc"))
    ap.add_argument("--src", type=Path, default=Path("runs_coinc"), help="area: the directory of the pairs to complete")
    ap.add_argument("--data", type=Path, default=Path("observing_scenarios"))
    ap.add_argument("--scenario", default="O4-HLV")
    ap.add_argument("--sims", type=Path, nargs="*", default=[])
    ap.add_argument("--n-other", type=int, default=600, help="events other than BNS, for the chance pairs")
    ap.add_argument("--per-bns", type=int, default=3, help="simulated kilonova windows per BNS")
    ap.add_argument("--per-event", type=int, default=5, help="chance pairs per event")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--max-bns", type=int, default=None, help="fetch: only the first BNS (a quick trial)")
    a = ap.parse_args()
    if a.cmd == "fetch":
        cmd_fetch(a.data, a.scenario, a.n_other, a.seed, a.max_bns)
    elif a.cmd == "windows":
        cmd_windows(a.out, a.sims)
    elif a.cmd == "pairs":
        cmd_pairs(a.out, a.data, a.scenario, a.per_bns, a.per_event, a.seed)
    elif a.cmd == "area":
        cmd_area(a.src, a.out, a.data, a.scenario)
    else:
        cmd_report(a.out, a.scenario)


if __name__ == "__main__":
    main()
