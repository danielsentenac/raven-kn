"""Block A with one detector alone: what a window of seconds gives when a single detector observes.

The injections, sites and requests are those of block A (``a_inject.py``); each is searched again with
H1 alone and with L1 alone (``a1_job.sh``: ``--single-detector --no-gate-veto``), without prior and with
the distance and inclination prior. With one detector the polarisation changes nothing, so the
``circular`` configuration of block A has no counterpart here. Found, as in block A: the loudest
candidate within 0.1 s of the merger and above the 100 off-source trials of its site, detector and
configuration.

    python a_single.py queue   --a runs_a --out runs_single/a      the list of jobs, from that of block A
    condor_submit runs_single/a1_jobs.sub
    python a_single.py collect --a runs_a --out runs_single/a      report.md, results.json
"""
import argparse
import json
from pathlib import Path

DETS = ("H1", "L1")
CONFIGS = ("free", "distance")
BINS = ((0, 5), (5, 6), (6, 7), (7, 8), (8, 9), (9, 10), (10, 12), (12, 1e9))


def _load(p: Path):
    try:
        return json.loads(p.read_text())
    except (OSError, ValueError):
        return None


def cmd_queue(a: Path, out: Path):
    lines = []
    for line in (a / "queue.txt").read_text().splitlines():
        site, kind, cfg, b, inj, tag, injfile, h, l, _ = [x.strip() for x in line.split(",")]
        if cfg not in CONFIGS:
            continue
        for det, frame in zip(DETS, (h, l)):
            lines.append(", ".join([site, kind, cfg, b, inj, tag, injfile, det, frame]))
            (out / site).mkdir(parents=True, exist_ok=True)
    (out / "queue.txt").write_text("\n".join(lines) + "\n")
    print(len(lines), "jobs")


def _frac(rows):
    return f"{sum(r['found'] for r in rows)}/{len(rows)}" if rows else "-"


def cmd_collect(a: Path, out: Path):
    plan = json.loads((a / "plan.json").read_text())
    net = {(r["site"], r["injection"], r["config"]): r for r in json.loads((a / "results.json").read_text())}
    rows, missing, gated = [], 0, 0
    for p in plan:
        for det in DETS:
            for cfg in CONFIGS if not p["control"] else ("free",):
                d = out / p["site"]
                bg = _load(d / f"bg_{cfg}_b{p['bin'] if cfg == 'distance' else 0}_{det}_targeted_result.json")
                res = _load(d / f"inj_{p['injection']}_{cfg}_{det}_targeted_result.json")
                if not bg or not res:
                    missing += 1
                    continue
                off = bg["subsegments"][0].get("offsource") or []
                s = res["subsegments"][0]
                at_time = abs(s["loudest_gps"] - p["gps"]) < 0.1
                gated += bool(s.get("gates", {}).get(det))
                rows.append({"site": p["site"], "injection": p["injection"], "bin": p["bin"],
                             "control": p["control"], "detector": det, "config": cfg,
                             "snr_detector": p["optimal_snr"][det], "snr_network": p["optimal_snr"]["network"],
                             "statistic": s["loudest_rho_net"], "at_time": at_time, "n_offsource": len(off),
                             "loudest_offsource": max(off) if off else None,
                             "median_offsource": sorted(off)[len(off) // 2] if off else None,
                             "gates": len(s.get("gates", {}).get(det) or []),
                             "found": bool(at_time and off and s["loudest_rho_net"] > max(off))})
    (out / "results.json").write_text(json.dumps(rows, indent=1))
    ins = [r for r in rows if not r["control"]]
    t = ["# Block A with one detector alone", "",
         f"{len(rows)} searches with results, {missing} missing; {gated} have a gate of their detector in the "
         "data read. Found: the loudest candidate within 0.1 s of the merger and above the 100 off-source "
         "trials of its site, detector and configuration. Candidates inside a gate are kept.", "",
         "## By the optimal SNR in the detector searched (injections inside the priors)", "",
         "| Optimal SNR in the detector | H1, no prior | H1, distance prior | L1, no prior | L1, distance prior |",
         "|---|---|---|---|---|"]
    for lo, hi in BINS + ((0, 1e9),):
        cells = [_frac([r for r in ins if r["detector"] == det and r["config"] == cfg
                        and lo <= r["snr_detector"] < hi]) for det in DETS for cfg in CONFIGS]
        t.append(f"| {'all' if hi - lo > 1e8 and lo == 0 else f'{lo} to {hi:g}'} | " + " | ".join(cells) + " |")
    t += ["", "## Against the three detectors together (block A), by the optimal network SNR", "",
          "Same injections. Network: block A, polarisation free and with the distance prior. One detector: "
          "found by H1 alone, by L1 alone, by either (two tries).", "",
          "| Optimal network SNR | network, no prior | network, distance prior | H1 alone | L1 alone | either | "
          "either, distance prior |", "|---|---|---|---|---|---|---|"]
    keys = sorted({(r["site"], r["injection"]) for r in ins})
    one = {(r["site"], r["injection"], r["detector"], r["config"]): r for r in ins}

    def either(k, cfg):
        got = [one.get(k + (det, cfg)) for det in DETS]
        return None if None in got else any(g["found"] for g in got)
    for lo, hi in BINS + ((0, 1e9),):
        ks = [k for k in keys if k + ("free",) in net and lo <= net[k + ("free",)]["optimal_snr"] < hi]
        def cell(vals):
            vals = [v for v in vals if v is not None]
            return f"{sum(vals)}/{len(vals)}" if vals else "-"
        t.append(f"| {'all' if hi - lo > 1e8 and lo == 0 else f'{lo} to {hi:g}'} | "
                 + " | ".join([cell([net[k + ('free',)]["found"] for k in ks]),
                               cell([net[k + ("distance",)]["found"] for k in ks if k + ("distance",) in net]),
                               cell([one[k + ("H1", "free")]["found"] for k in ks if k + ("H1", "free") in one]),
                               cell([one[k + ("L1", "free")]["found"] for k in ks if k + ("L1", "free") in one]),
                               cell([either(k, "free") for k in ks]),
                               cell([either(k, "distance") for k in ks])]) + " |")
    both = [(net[k + ("free",)]["found"], either(k, "free")) for k in keys
            if k + ("free",) in net and either(k, "free") is not None]
    t += ["", f"Injection by injection, no prior: found by the network and by one detector alone "
          f"{sum(a and b for a, b in both)}, by the network only {sum(a and not b for a, b in both)}, by one "
          f"detector only {sum(b and not a for a, b in both)}, by neither {sum(not a and not b for a, b in both)}.",
          "", "## Background: loudest of the 100 off-source trials", "",
          "| Detector | Configuration | median over the sites | smallest | largest |", "|---|---|---|---|---|"]
    for det in DETS:
        for cfg in CONFIGS:
            v = sorted({(r["site"], r["bin"] if cfg == "distance" else 0): r["loudest_offsource"] for r in rows
                        if r["detector"] == det and r["config"] == cfg and r["loudest_offsource"]}.values())
            if v:
                t.append(f"| {det} | {cfg} | {v[len(v) // 2]:.2f} | {v[0]:.2f} | {v[-1]:.2f} |")
    con = [r for r in rows if r["control"]]
    t += ["", f"Controls outside the inclination prior, no prior: H1 "
          f"{_frac([r for r in con if r['detector'] == 'H1'])}, L1 {_frac([r for r in con if r['detector'] == 'L1'])}."]
    (out / "report.md").write_text("\n".join(t) + "\n")
    print("\n".join(t))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["queue", "collect"])
    ap.add_argument("--a", type=Path, default=Path("runs_a"), help="the directory of block A")
    ap.add_argument("--out", type=Path, default=Path("runs_single/a"))
    args = ap.parse_args()
    cmd_queue(args.a, args.out) if args.cmd == "queue" else cmd_collect(args.a, args.out)


if __name__ == "__main__":
    main()
