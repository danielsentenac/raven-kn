"""Block G: how much farther than an all-sky search does the targeted search of a kilonova find a signal?

Simulated binary neutron stars are added to the windows of block B (35 h, 83 h and 130 h in public O4b
data, each at the sky position of an optical transient) and searched as block B searches them: coherent
statistic, chirp mass 1.0 to 1.5, 200 time slides per sub-segment of 1024 s, no EM prior.

A signal changes only the sub-segment that holds its merger, so one injection costs one sub-segment: it is
searched alone with the signal added, and the rest of its window is taken from block B. The window is then
judged as a whole, by its p-value from the slides (`b_long.window_slides`): the signal is found if that
p-value is at most alpha and the candidate that gives it lies within 0.1 s of the merger.

The signals: at the position searched, at a random time of a searched sub-segment, component masses uniform
in 1.2 to 1.6 solar masses, isotropic orientation, distance uniform in its logarithm from 40 to 600 Mpc
(each then weighs as its volume, distance cubed), IMRPhenomD (the templates are TaylorF2).

The all-sky searches are not run: an injection counts as found by them from its optimal network SNR, in
two ways: above 8 (the convention of the LVK observing scenarios), or with the probability that an event of
that SNR reaches the level of a significant alert, one per seven months, as in the public O4 catalogue
(GWTC-4.1 and 5.0, 301 events: 0.09 at 7 to 8, 0.31 at 8 to 9, 0.65 at 9 to 10, 0.90 at 10 to 11, 0.94 at
11 to 12, 0.97 above).

    python g_reach.py plan    --b runs_b --out runs_g [--per-window 60]
    condor_submit paper/g_jobs.sub                                        (from ~/raven_kn_paper)
    python g_reach.py collect --b runs_b --out runs_g
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from b_long import LEAD_S, TAIL_S, both, window_pool, window_slides

IFOS = ("H1", "L1", "V1")
D_RANGE, M_RANGE = (40.0, 600.0), (1.2, 1.6)
CATALOGUE = ((7, 0.0), (8, 0.09), (9, 0.31), (10, 0.65), (11, 0.90), (12, 0.94), (1e9, 0.97))   # SNR below, probability
ALPHAS = (0.01, 0.05)


def _valid_subs(b_dir: Path, w: dict, require_complete: bool = False):
    out = []
    for c in w.get("chunks", []):
        try:
            r = json.loads((b_dir / "results" / f"{c['tag']}_targeted_result.json").read_text())
        except (OSError, ValueError):
            if require_complete:
                return None
            continue
        out += [s for s in r["subsegments"] if len(s.get("background") or []) == 200]
    return out


def cmd_plan(b_dir: Path, out: Path, per_window: int, seed: int):
    windows = json.loads((b_dir / "windows.json").read_text())
    (out / "inj").mkdir(parents=True, exist_ok=True)
    plan, lines = [], []
    for k, w in enumerate(windows):
        subs = _valid_subs(b_dir, w)
        if not subs:
            continue
        rng = np.random.default_rng([seed, k])
        for n in range(per_window):
            s = subs[int(rng.integers(len(subs)))]
            a, b = s["gps_start"], s["gps_end"]
            if b - a < 400:
                continue
            m1, m2 = sorted(rng.uniform(*M_RANGE, 2), reverse=True)
            inj = {"mass1": float(m1), "mass2": float(m2), "gps": float(rng.uniform(a + 180.0, b - 10.0)),
                   "distance_mpc": float(np.exp(rng.uniform(*np.log(D_RANGE)))),
                   "inclination": float(math.acos(rng.uniform(-1, 1))), "polarization": float(rng.uniform(0, math.pi)),
                   "coa_phase": float(rng.uniform(0, 2 * math.pi))}
            tag = f"{w['id']}_g{n:03d}"
            (out / "inj" / f"{tag}.json").write_text(json.dumps(inj, indent=1))
            fr = []
            for ifo in s["ifos"]:
                for f in w["frames"][ifo]:
                    g, d = (int(x) for x in f[:-4].rsplit("-", 2)[1:])
                    if g < b + TAIL_S and g + d > a - LEAD_S:
                        fr.append(f)
            plan.append({"tag": tag, "window": w["id"], "hours": w["hours"], "sub_start": a, "sub_end": b,
                         "ifos": s["ifos"], **inj})
            lines.append(f"{w['id']}, {tag}, {a:.0f}, {b:.0f}, {w['ra_deg']:.6f}, {w['dec_deg']:.6f}, "
                         + ", ".join(f"{b_dir}/frames/{f}" for f in fr) + "\n")
    (out / "plan.json").write_text(json.dumps(plan, indent=1))
    (out / "queue.txt").write_text("".join(lines))
    print(len(plan), "injections in", len({p["window"] for p in plan}), "windows")


def _allsky(snr: float) -> float:
    return next(p for lim, p in CATALOGUE if snr < lim)


def cmd_collect(b_dir: Path, out: Path):
    plan = json.loads((out / "plan.json").read_text())
    windows = {w["id"]: w for w in json.loads((b_dir / "windows.json").read_text())}
    base = {}
    every = {k: _valid_subs(b_dir, w, require_complete=True) for k, w in windows.items()}
    rows, missing, pending_background = [], 0, 0
    for p in plan:
        try:
            r = json.loads((out / "results" / f"{p['tag']}_targeted_result.json").read_text())
        except (OSError, ValueError):
            missing += 1
            continue
        if not every[p["window"]]:
            pending_background += 1
            continue
        if p["window"] not in base:
            base[p["window"]] = every[p["window"]]
        s = r["subsegments"][0]
        o = ((r["config"].get("injections") or [{}])[0].get("optimal_snr")) or {}
        net = o.get("network") or math.sqrt(sum(v ** 2 for k, v in o.items() if k in IFOS))
        row = {**{k: p[k] for k in ("tag", "window", "hours", "distance_mpc", "inclination", "mass1", "mass2", "ifos")},
               "optimal_snr": net, "optimal_snr_ifo": {k: v for k, v in o.items() if k in IFOS},
               "statistic": s["loudest_rho_net"], "at_time": abs(s["loudest_gps"] - p["gps"]) < 0.1,
               "p_sub": s["p_value"], "removed": "loudest removed" in s.get("notes", ""), "p_window": 1.0, "window_at_time": False}
        if len(s.get("background") or []) == 200:
            subs = [x for x in base[p["window"]] if x["gps_start"] != s["gps_start"]] + [s]
            ws = window_slides(subs, leave_out_removed=False)
            row.update(p_window=ws["p_window_slides"], window_at_time=abs(ws["ratio_gps"] - p["gps"]) < 0.1,
                       ratio=ws["ratio"])
            # what the slides cannot judge (a signal in one detector alone): the loudest candidate of the window
            # against the sub-segments of the other windows; then the smaller of the two p-values, doubled
            wp = window_pool(subs, [x["loudest_rho_net"] for k, v in every.items() if k != p["window"] and v for x in v])
            if wp:
                at = [row["window_at_time"], abs(wp["pool_gps"] - p["gps"]) < 0.1]
                ps = [row["p_window"], wp["p_window_pool"]]
                row.update(p_pool=wp["p_window_pool"], pool_at_time=at[1], pool_floor=wp["pool_floor"],
                           p_both=both(*ps), both_at_time=at[int(ps[1] < ps[0])])
        rows.append(row)
    (out / "results.json").write_text(json.dumps(rows, indent=1))
    if not rows:
        message = (f"# Reach of the targeted search beyond the all-sky searches (block G)\n\n"
                   f"No injections ready for window-level analysis: {missing} missing injection outputs, "
                   f"{pending_background} waiting for a complete B window (all planned output files; "
                   "eligible sub-segments have 200 slides).\n")
        (out / "report.md").write_text(message)
        print(message)
        return
    d = np.array([r["distance_mpc"] for r in rows])
    snr = np.array([r["optimal_snr"] for r in rows])
    w = d ** 3
    found = {a: np.array([r["window_at_time"] and r["p_window"] <= a for r in rows], dtype=float) for a in ALPHAS}
    # with the second p-value where the block was searched so that it exists (enough other windows)
    two = any("p_both" in r for r in rows)
    found2 = {a: np.array([r.get("both_at_time", False) and r.get("p_both", 1.0) <= a for r in rows], dtype=float) for a in ALPHAS}
    sub = np.array([r["at_time"] and r["p_sub"] <= 1 / 201 + 1e-9 for r in rows], dtype=float)
    a8 = (snr >= 8).astype(float)
    cat = np.array([_allsky(x) for x in snr])
    t = ["# Reach of the targeted search beyond the all-sky searches (block G)", "",
         f"{len(rows)} injections ready, {missing} missing, {pending_background} waiting for a complete B window; "
         f"{len({r['window'] for r in rows})} windows.", "",
         "Provisional legacy significance: slides may have had the loudest candidate removed. "
         "Use `b_significance.py` to compare against unmodified slides with symmetric normalization. "
         "Incomplete noise windows are excluded; the pooled background uses completed windows only. "
         "As in the original window statistic, coverage includes only sub-segments with 200 slides.", "",
         "| Optimal network SNR | injections | found, window p <= 0.01 | window p <= 0.05 | above all slides of its sub-segment | "
         "all-sky, SNR >= 8 | all-sky, significant alert (catalogue) |", "|---|---|---|---|---|---|---|"]
    edges = [0, 5, 6, 7, 8, 9, 10, 12, 1e9]
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (snr >= lo) & (snr < hi)
        if m.any():
            t.append(f"| {lo:g} to {hi:g} | {int(m.sum())} | " + " | ".join(f"{x[m].mean():.2f}" for x in
                     (found[0.01], found[0.05], sub, a8, cat)) + " |")
    t += ["", "| Distance (Mpc) | injections | found, window p <= 0.01 | window p <= 0.05 | all-sky, SNR >= 8 | "
          "all-sky, significant alert |", "|---|---|---|---|---|---|"]
    de = np.geomspace(*D_RANGE, 7)
    for lo, hi in zip(de[:-1], de[1:]):
        m = (d >= lo) & (d < hi)
        if m.any():
            t.append(f"| {lo:.0f} to {hi:.0f} | {int(m.sum())} | " + " | ".join(f"{x[m].mean():.2f}" for x in
                     (found[0.01], found[0.05], a8, cat)) + " |")
    rng = np.random.default_rng(1)

    def ratio(x, y, sel=None):
        """Cube root of the ratio of the sensitive volumes, with a 90 % interval by resampling."""
        idx = np.arange(len(d)) if sel is None else np.flatnonzero(sel)
        if not len(idx) or (w[idx] * y[idx]).sum() == 0:
            return None
        v = ((w[idx] * x[idx]).sum() / (w[idx] * y[idx]).sum()) ** (1 / 3)
        bs = []
        for _ in range(400):
            k = rng.choice(idx, len(idx))
            if (w[k] * y[k]).sum() > 0:
                bs.append(((w[k] * x[k]).sum() / (w[k] * y[k]).sum()) ** (1 / 3))
        return v, np.percentile(bs, 5), np.percentile(bs, 95)

    t += ["", "Reach of the targeted search over that of an all-sky search (cube root of the ratio of the sensitive "
          "volumes, each injection weighing as its distance cubed; 90 % interval by resampling):", "",
          "| Windows | window p at most | against SNR >= 8 | against a significant alert |", "|---|---|---|---|"]
    hours = np.array([r["hours"] for r in rows])
    for name, sel in [("all", None)] + [(f"{h:.0f} h", hours == h) for h in sorted(set(hours))]:
        for a in ALPHAS:
            cells = []
            for y in (a8, cat):
                r = ratio(found[a], y, sel)
                cells.append("-" if r is None else f"{r[0]:.2f} ({r[1]:.2f} to {r[2]:.2f})")
            t.append(f"| {name} | {a} | " + " | ".join(cells) + " |")
    t += ["", f"The injections are placed in searched sub-segments only; a window is searched over "
          f"{100 * np.median([sum(x['gps_end'] - x['gps_start'] for x in v) / 3600 / windows[k]['hours'] for k, v in base.items()]):.0f} % "
          "of its length (median), and a signal outside is not found."]
    if two:
        floors = [r["pool_floor"] for r in rows if "pool_floor" in r]
        t += ["", "## With the background of the other windows", "",
              "A signal in one detector alone is as loud in every slide and the slides never make it significant. Second "
              "p-value: the loudest candidate of the window against the loudest candidates of the sub-segments of the other "
              "windows (`b_long.window_pool`); then the smaller of the two, doubled. Its smallest value is about the length "
              f"of the window over that of the background: median {np.median(floors):.3f} here "
              f"(from {min(floors):.3f} to {max(floors):.3f}).", "",
              "| Optimal network SNR | injections | slides alone, p <= 0.01 | p <= 0.05 | both, p <= 0.01 | p <= 0.05 | "
              "all-sky, SNR >= 8 |", "|---|---|---|---|---|---|---|"]
        for lo, hi in zip(edges[:-1], edges[1:]):
            m = (snr >= lo) & (snr < hi)
            if m.any():
                t.append(f"| {lo:g} to {hi:g} | {int(m.sum())} | " + " | ".join(f"{x[m].mean():.2f}" for x in
                         (found[0.01], found[0.05], found2[0.01], found2[0.05], a8)) + " |")
        nd = np.array([len(r["ifos"]) for r in rows])
        second = np.array([sorted(r["optimal_snr_ifo"].values())[-2] if len(r.get("optimal_snr_ifo") or {}) > 1 else 0.0 for r in rows])
        t += ["", "| Injections | number | slides alone, p <= 0.05 | both, p <= 0.05 | all-sky, SNR >= 8 |", "|---|---|---|---|---|"]
        for name, m in (("second detector below 4 (optimal SNR)", second < 4), ("second detector at 4 or more", second >= 4),
                        ("two detectors observing", nd == 2), ("three detectors observing", nd == 3)):
            if m.any():
                t.append(f"| {name} | {int(m.sum())} | {found[0.05][m].mean():.2f} | {found2[0.05][m].mean():.2f} | {a8[m].mean():.2f} |")
        t += ["", "Reach over that of an all-sky search with the two p-values (as above):", "",
              "| Windows | p at most | against SNR >= 8 | against a significant alert |", "|---|---|---|---|"]
        for name, sel in [("all", None)] + [(f"{h:.0f} h", hours == h) for h in sorted(set(hours))]:
            for a in ALPHAS:
                cells = []
                for y in (a8, cat):
                    r = ratio(found2[a], y, sel)
                    cells.append("-" if r is None else f"{r[0]:.2f} ({r[1]:.2f} to {r[2]:.2f})")
                t.append(f"| {name} | {a} | " + " | ".join(cells) + " |")
    (out / "report.md").write_text("\n".join(t) + "\n")
    print("\n".join(t))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["plan", "collect"])
    ap.add_argument("--b", type=Path, default=Path("runs_b"), help="the directory of block B")
    ap.add_argument("--out", type=Path, default=Path("runs_g"))
    ap.add_argument("--per-window", type=int, default=60)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    cmd_plan(a.b, a.out, a.per_window, a.seed) if a.cmd == "plan" else cmd_collect(a.b, a.out)


if __name__ == "__main__":
    main()
