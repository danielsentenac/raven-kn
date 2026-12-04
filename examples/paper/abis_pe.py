"""Block A bis: parameter estimation of injections of block A, with and without the EM priors.

About 20 injections that the circular search of block A found are taken, 4 per
distance bin: in each bin the two nearest to the edges of the distance
interval (lowest and highest) and the two nearest to its middle. Each gets
three Bilby runs on its candidate (time and chirp mass of the circular search):

* ``gw``: no EM prior (distance uniform in volume, isotropic orientation);
* ``em``: the intervals of the request of its bin (distance uniform in volume
  inside the bin, viewing angle below 30 degrees);
* ``em_samples``: distance and inclination samples in place of the intervals.

There is no kilonova fit for an injection, so the samples are simulated, as
a measurement of the true values with an error: the distance is Gaussian,
5 % wide, around the true distance moved by one draw of that error; the
viewing angle is Gaussian, 6 degrees wide, around the true one moved the same
way, kept below 30 degrees; face-on and face-away are both kept, since a
kilonova does not tell them apart. Both are cut to the intervals of the bin.

    python abis_pe.py plan    --a runs_a --out runs_abis      choice, requests, samples, list of jobs
    condor_submit paper/abis_jobs.sub                         (from ~/raven_kn_paper)
    python abis_pe.py collect --out runs_abis                 distances and viewing angles against the truth

Runs made with another likelihood (abis_jobs.sub with OPTS=like=multiband SUFFIX=_multiband OUT=runs_abis_exact):

    python abis_pe.py collect --out runs_abis_exact --chosen runs_abis/chosen.json --suffix _multiband
"""
import argparse
import json
import math
import shutil
from pathlib import Path

import numpy as np

IFOS = ("H1", "L1", "V1")
MODES = ("gw", "em", "em_samples")
PER_BIN, D_SIGMA, VIEW_SIGMA_DEG, N_SAMPLES = 4, 0.05, 6.0, 20000


def _view(incl: float) -> float:
    return math.degrees(min(incl, math.pi - incl))


def cmd_plan(a_dir: Path, out: Path, seed: int):
    plan = {(p["site"], p["injection"]): p for p in json.loads((a_dir / "plan.json").read_text())}
    sites = {s["id"]: s for s in json.loads((a_dir / "sites.json").read_text())}
    found = [r for r in json.loads((a_dir / "results.json").read_text())
             if r["config"] == "circular" and r["found"] and not r["control"]]
    out.mkdir(parents=True, exist_ok=True)
    chosen, lines = [], []
    for b in sorted({r["bin"] for r in found}):
        rs = []
        for r in (x for x in found if x["bin"] == b):
            lo, hi = json.loads((a_dir / r["site"] / f"req_b{b}.json").read_text())["priors"]["luminosity_distance_mpc"]
            rs.append((math.log(r["distance_mpc"] / lo) / math.log(hi / lo), r))      # place in the bin, 0 to 1
        rs.sort(key=lambda x: x[0])
        pick = [rs[0], rs[-1]] + sorted(rs[1:-1], key=lambda x: abs(x[0] - 0.5))[:PER_BIN - 2]
        for place, r in pick[:PER_BIN]:
            p = plan[(r["site"], r["injection"])]
            tag = f"{r['site']}_{r['injection']}"
            rng = np.random.default_rng([seed, int(r["site"][1:]), int(r["injection"][1:])])
            d = out / tag
            (d / "samples").mkdir(parents=True, exist_ok=True)
            req = json.loads((a_dir / r["site"] / f"req_b{b}.json").read_text())
            req["optical"] = tag
            (d / "req.json").write_text(json.dumps(req, indent=1))
            lo, hi = req["priors"]["luminosity_distance_mpc"]
            vmax = req["priors"]["viewing_angle_deg"][1]
            dist = rng.normal(p["distance_mpc"] * (1 + D_SIGMA * rng.normal()), D_SIGMA * p["distance_mpc"],
                              20 * N_SAMPLES)
            view = rng.normal(_view(p["inclination"]) + VIEW_SIGMA_DEG * rng.normal(), VIEW_SIGMA_DEG, 20 * N_SAMPLES)
            dist, view = dist[(dist > lo) & (dist < hi)][:N_SAMPLES], view[(view > 0) & (view < vmax)][:N_SAMPLES]
            n = min(len(dist), len(view))
            if n < 1000:                      # the measurement fell outside the bin: nothing to compare
                print(tag, "left out: its simulated measurement lies outside the intervals of the bin")
                shutil.rmtree(d)
                continue
            np.savez(d / "samples" / "dist_incl_samples.npz", luminosity_distance=dist[:n],
                     cos_iota=np.cos(np.radians(view[:n])) * rng.choice([-1.0, 1.0], n))
            (d / "samples" / "req.json").write_text(json.dumps({**req, "optical": tag + "_samples",
                                                                "samples": "dist_incl_samples.npz"}, indent=1))
            shutil.copy(a_dir / r["site"] / f"{r['injection']}.json", d / "inj.json")
            shutil.copy(a_dir / r["site"] / f"inj_{r['injection']}_circular_targeted_result.json", d / "cand.json")
            chosen.append({"tag": tag, "site": r["site"], "injection": r["injection"], "bin": b,
                           "place_in_bin": round(place, 3), "distance_mpc": p["distance_mpc"],
                           "distance_range_mpc": [lo, hi], "viewing_angle_deg": _view(p["inclination"]),
                           "optimal_snr": p["optimal_snr"]["network"], "statistic": r["statistic"],
                           "samples_distance_median": float(np.median(dist[:n])),
                           "samples_view_median": float(np.median(view[:n]))})
            fr = sites[r["site"]]["frames"]
            for m in MODES:
                lines.append(f"{tag}, {m}, {'em' if m != 'gw' else 'gw'}, {tag + ('_samples' if m == 'em_samples' else '')}, "
                             + ", ".join(fr[i] for i in IFOS) + "\n")
            print(tag, f"bin {b}, place {place:.2f}, {p['distance_mpc']:.0f} Mpc in {lo:.0f}-{hi:.0f}, "
                  f"viewing angle {_view(p['inclination']):.0f} deg, optimal SNR {p['optimal_snr']['network']:.1f}")
    (out / "chosen.json").write_text(json.dumps(chosen, indent=1))
    (out / "queue.txt").write_text("".join(lines))
    print(len(chosen), "injections,", len(lines), "jobs")


def _load(p: Path):
    try:
        return json.loads(p.read_text())
    except (OSError, ValueError):
        return None


def cmd_collect(out: Path, chosen_file: Path = None, suffix: str = ""):
    chosen = json.loads((chosen_file or out / "chosen.json").read_text())
    rows, missing = [], 0
    for c in chosen:
        for m in MODES:
            label = c["tag"] + ("_samples" if m == "em_samples" else "") + suffix + ("_pe_gw" if m == "gw" else "_pe_em")
            s, th = _load(out / c["tag"] / f"{label}_pe_summary.json"), _load(out / c["tag"] / f"{label}_pe_samples.json")
            if not s or not th:
                missing += 1
                continue
            d, v = np.array(th["luminosity_distance"]), np.array(th["viewing_angle_deg"])
            q = lambda x: [float(np.percentile(x, k)) for k in (5, 50, 95)]
            rows.append({**c, "mode": m, "distance": q(d), "view": q(v),
                         "distance_quantile_of_truth": float(np.mean(d < c["distance_mpc"])),
                         "view_quantile_of_truth": float(np.mean(v < c["viewing_angle_deg"])),
                         "distance_at_prior_edge": s.get("distance_at_prior_edge"),
                         "log_bayes_factor": s.get("log_bayes_factor"),
                         "ml_snr": (s.get("maximum_likelihood") or {}).get("snr")})
    (out / "results.json").write_text(json.dumps(rows, indent=1))
    t = ["# Parameter estimation of injections, with and without the EM priors (block A bis)", "",
         f"{len(chosen)} injections, {len(rows)} runs with results, {missing} missing. Medians and 90 % intervals.", ""]
    for m, title in zip(MODES, ("No EM prior", "EM intervals", "EM samples")):
        rs = [r for r in rows if r["mode"] == m]
        if not rs:
            continue
        dw = [(r["distance"][2] - r["distance"][0]) / r["distance_mpc"] for r in rs]
        db = [r["distance"][1] / r["distance_mpc"] - 1 for r in rs]
        vw = [r["view"][2] - r["view"][0] for r in rs]
        cov_d = sum(0.05 <= r["distance_quantile_of_truth"] <= 0.95 for r in rs)
        cov_v = sum(0.05 <= r["view_quantile_of_truth"] <= 0.95 for r in rs)
        t.append(f"- {title} ({len(rs)} runs): distance median off by {100 * np.median(db):+.0f} % (median over the "
                 f"runs), interval {100 * np.median(dw):.0f} % of the distance wide, truth inside it in {cov_d}; "
                 f"viewing angle interval {np.median(vw):.0f} deg wide, truth inside it in {cov_v}; "
                 f"{sum(r['distance_at_prior_edge'] is not None for r in rs)} with the distance at an edge of its prior.")
    t += ["", "| Injection | bin, place | true distance (Mpc), viewing angle | no EM prior | EM intervals | EM samples |",
          "|---|---|---|---|---|---|"]
    for c in chosen:
        cells = []
        for m in MODES:
            r = next((x for x in rows if x["tag"] == c["tag"] and x["mode"] == m), None)
            cells.append("-" if not r else f"{r['distance'][1]:.0f} ({r['distance'][0]:.0f}-{r['distance'][2]:.0f}), "
                         f"{r['view'][1]:.0f} ({r['view'][0]:.0f}-{r['view'][2]:.0f})")
        t.append(f"| {c['tag']} | {c['bin']}, {c['place_in_bin']:.2f} | {c['distance_mpc']:.0f}, "
                 f"{c['viewing_angle_deg']:.0f} | " + " | ".join(cells) + " |")
    (out / "report.md").write_text("\n".join(t) + "\n")
    print("\n".join(t))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["plan", "collect"])
    ap.add_argument("--a", type=Path, default=Path("runs_a"), help="plan: the directory of block A")
    ap.add_argument("--out", type=Path, default=Path("runs_abis"))
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--chosen", type=Path, default=None, help="collect: the choice of injections (default <out>/chosen.json)")
    ap.add_argument("--suffix", default="", help="collect: what the options of the jobs added to the labels (_multiband)")
    a = ap.parse_args()
    cmd_plan(a.a, a.out, a.seed) if a.cmd == "plan" else cmd_collect(a.out, a.chosen, a.suffix)


if __name__ == "__main__":
    main()
