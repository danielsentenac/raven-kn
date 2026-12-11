"""Audit the B/G significance on CIT without overwriting campaign results.

python paper/b_significance.py --b runs_b_c0 --g runs_g_c0 \
    --reruns runs_significance/g --out runs_significance/audit_c0

Use completed windows only. Synthetic experiments test the statistic's algebra,
not the physical exchangeability of time slides. No bootstrap realization is
counted as a new independent real-data window.
"""
import argparse
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy.stats import binomtest

from b_long import N_SLIDES, both, window_pool, window_slides
from window_significance import unremoved_window, window_statistics


def load_window(root, window):
    subs, missing, incomplete = [], [], []
    for chunk in window["chunks"]:
        path = root / "results" / (chunk["tag"] + "_targeted_result.json")
        try:
            result = json.loads(path.read_text())
        except (OSError, ValueError):
            missing.append(chunk["tag"])
            continue
        for sub in result["subsegments"]:
            if not sub.get("background") and sub.get("notes") == "fewer than two detectors with data":
                continue  # explicit data-availability cut, independent of the candidate
            if len(sub.get("background") or []) != N_SLIDES:
                incomplete.append(sub["gps_start"])
                continue  # same duration/slide-count eligibility as the original B/G statistic
            subs.append(sub)
    return subs, missing, incomplete


def calibration(rows, key):
    values = [r[key] for r in rows if r.get(key) is not None]
    out = []
    if not values:
        return out
    for alpha in (0.01, 0.05, 0.1, 0.5):
        k = sum(p <= alpha for p in values)
        ci = binomtest(k, len(values)).proportion_ci(confidence_level=0.95)
        out.append({"alpha": alpha, "k": k, "n": len(values), "fraction": k / len(values),
                    "ci95": [ci.low, ci.high] if key not in ("pool", "both") else None})
    return out


def synthetic(n=10000, seed=20261204):
    """Independent mock windows; heterogeneous sub-segment scales, same null per column."""
    rng = np.random.default_rng(seed)
    pvalues, differences = [], []
    for _ in range(n):
        values = np.round((5 + rng.exponential(0.5, (100, 201))) *
                          rng.uniform(0.8, 1.2, (100, 1)), 3)
        stats, _ = window_statistics(values)
        p = float(np.mean(stats >= stats[0]))
        # Legacy leave-one-out: zero lag never enters a slide's denominator.
        bg = values[:, 1:]
        top = np.partition(bg, -2, axis=1)[:, -2:]
        others = np.where(bg >= top[:, 1:], top[:, :1], top[:, 1:])
        old_bg = (bg / np.maximum(others, 5)).max(axis=0)
        old_on = (values[:, 0] / np.maximum(top[:, 1], 5)).max()
        old_p = float((1 + np.sum(old_bg >= old_on)) / 201)
        pvalues.append({"p": p, "legacy": old_p})
        differences.append(old_p - p)
    return {"windows": n, "seed": seed, "calibration": calibration(pvalues, "p"),
            "legacy_calibration": calibration(pvalues, "legacy"),
            "legacy_smaller": sum(d < -1e-14 for d in differences),
            "legacy_larger": sum(d > 1e-14 for d in differences)}


def audit(bdir, gdir, reruns, out, trials, queue=None, expect_reruns=0):
    windows = json.loads((bdir / "windows.json").read_text())
    complete, rows, status = {}, [], []
    for w in windows:
        subs, missing, short = load_window(bdir, w)
        status.append({"id": w["id"], "jobs": len(w["chunks"]) - len(missing),
                       "planned": len(w["chunks"]), "missing": missing, "excluded_short_slides": short})
        if missing or not subs:
            continue
        complete[w["id"]] = subs
        strict = unremoved_window(subs)
        filtered = window_slides(subs)
        legacy = window_slides(subs, leave_out_removed=False)
        rounded = window_slides([{**s, "loudest_rho_net": round(s["loudest_rho_net"], 3)} for s in subs],
                                leave_out_removed=False)
        rows.append({"id": w["id"], "hours": w["hours"], "n": len(subs),
                     "removed": sum("loudest removed" in s.get("notes", "") for s in subs),
                     "filtered": filtered.get("p_window_slides"), "legacy": legacy.get("p_window_slides"),
                     "legacy_rounded": rounded.get("p_window_slides"),
                     "unremoved": strict["p"], "status": strict["status"]})
    for r in rows:
        pool = [s["loudest_rho_net"] for k, ss in complete.items() if k != r["id"] for s in ss]
        wp = window_pool(complete[r["id"]], pool)
        r["pool"] = wp.get("p_window_pool")
        r["pool_floor"] = wp.get("pool_floor")
        r["both"] = both(r["unremoved"], r["pool"]) if r["unremoved"] is not None and wp else None
    injections = []
    if gdir:
        plan = json.loads((gdir / "plan.json").read_text())
        for p in plan:
            filename = p["tag"] + "_targeted_result.json"
            path = gdir / "results" / filename
            if reruns and (reruns / "results" / filename).exists():
                path = reruns / "results" / filename
            try:
                result = json.loads(path.read_text())
            except (OSError, ValueError):
                continue
            row = {"tag": p["tag"], "window": p["window"], "source": str(path)}
            ss = result["subsegments"]
            if reruns and path.parent.parent == reruns:
                original = json.loads((gdir / "results" / filename).read_text())["subsegments"]
                row["reproduces_original"] = (len(original) == len(ss) and all(
                    a["loudest_gps"] == b["loudest_gps"] and
                    np.isclose(a["loudest_rho_net"], b["loudest_rho_net"], rtol=1e-6, atol=1e-3) and
                    len(a["background"]) == len(b["background"]) and
                    np.allclose(a["background"], b["background"], rtol=1e-6, atol=1e-3)
                    for a, b in zip(original, ss)))
            if len(ss) != 1 or len(ss[0].get("background") or []) != N_SLIDES:
                row.update(status="incomplete_injection", unremoved=None)
            elif p["window"] not in complete:
                row.update(status="incomplete_noise_window", unremoved=None)
            else:
                sub = ss[0]
                base = complete[p["window"]]
                matching = [s for s in base if s["gps_start"] == sub["gps_start"] and
                            s["gps_end"] == sub["gps_end"] and s["ifos"] == sub["ifos"]]
                if len(matching) != 1:
                    row.update(status="unmatched_injection_segment", unremoved=None)
                    injections.append(row)
                    continue
                combined = [s for s in base if s is not matching[0]] + [sub]
                strict = unremoved_window(combined)
                old = window_slides(combined, leave_out_removed=False)
                row.update(status=strict["status"], removed="loudest removed" in sub.get("notes", ""),
                           legacy=old["p_window_slides"], unremoved=strict["p"],
                           legacy_at_time=abs(old["ratio_gps"] - p["gps"]) < 0.1,
                           unremoved_at_time=(abs(strict["gps"] - p["gps"]) < 0.1)
                           if strict["p"] is not None else None,
                           statistic=sub["loudest_rho_net"],
                           max_masked=max(sub["background"]),
                           max_unremoved=max(sub.get("background_unremoved") or sub["background"])
                           if strict["p"] is not None else None)
            injections.append(row)
    result = {"created_utc": datetime.now(timezone.utc).isoformat(), "b": str(bdir),
              "code_sha256": {name: hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
                              for name in ("b_significance.py", "window_significance.py", "b_long.py")},
              "window_status": status, "windows": rows, "injections": injections,
              "calibration": {k: calibration(rows, k) for k in ("legacy", "unremoved", "pool", "both")},
              "synthetic": synthetic(trials) if trials else None}
    out.mkdir(parents=True, exist_ok=True)
    if queue:
        needed = {r["tag"] for r in injections if r["status"] == "missing_unremoved_background"}
        lines = [line for line in queue.read_text().splitlines()
                 if len(line.split(",")) > 1 and line.split(",")[1].strip() in needed]
        if len(lines) != len(needed):
            raise ValueError("rerun queue does not contain every affected injection exactly once")
        (out / "rerun_queue.txt").write_text("\n".join(lines) + ("\n" if lines else ""))
    (out / "audit.json").write_text(json.dumps(result, indent=2) + "\n")
    text = ["# B/G significance audit", "", f"Snapshot: {result['created_utc']}; input `{bdir}`.", "",
            f"{len(rows)} complete usable windows of {len(windows)} planned; partial windows are excluded. "
            "As in the original B/G window statistic, only sub-segments with 200 slides enter the coverage. "
            "Missing detector data and shorter segments are excluded by this fixed eligibility rule; "
            f"{sum(len(s['excluded_short_slides']) for s in status)} short-slide sub-segments are listed in audit.json.", "",
            "The candidate statistic uses unmodified slides and identical leave-one-out normalization for all 201 "
            "columns, including zero lag. Both zero lag and slides are rounded to the saved three-decimal precision. "
            "This establishes algebraic symmetry only, not exchangeability of real time slides.", "",
            "| Window | N | Removed | Legacy filtered | Legacy all | Legacy rounded | Symmetric unremoved | Pool (model-dependent) | Combined |",
            "|---|---|---|---|---|---|---|---|---|"]
    fmt = lambda x: "pending" if x is None else f"{x:.5f}"
    for r in rows:
        text.append(f"| {r['id']} | {r['n']} | {r['removed']} | " +
                    " | ".join(fmt(r[k]) for k in ("filtered", "legacy", "legacy_rounded", "unremoved", "pool", "both")) + " |")
    text += ["", "## Noise-window calibration", "",
             "Exact binomial 95% intervals assume independent windows. The null need not give a continuous "
             "uniform distribution: finite ranks and ties can be conservative. These are counts of real windows, "
             "not recombinations of their slides. Pool and combined scores reuse the same reference windows, "
             "so their counts are dependent and no binomial interval is assigned.", "",
             "| Method | Threshold | Count | Fraction | 95% interval |", "|---|---|---|---|---|"]
    for key, counts in result["calibration"].items():
        for c in counts:
            interval = f"{c['ci95'][0]:.4f}–{c['ci95'][1]:.4f}" if c["ci95"] else "dependent"
            text.append(f"| {key} | {c['alpha']} | {c['k']}/{c['n']} | {c['fraction']:.4f} | "
                        f"{interval} |")
    text += ["", "## Completed injection outputs", "",
             "| Injection | Status | Removed | Legacy p | Unremoved p | Unremoved winner at injection | Max slide masked / raw |",
             "|---|---|---|---|---|---|---|"]
    for r in injections:
        text.append(f"| {r['tag']} | {r['status']} | {r.get('removed', '-')} | {fmt(r.get('legacy'))} | "
                    f"{fmt(r.get('unremoved'))} | {r.get('unremoved_at_time', '-')} | "
                    f"{fmt(r.get('max_masked'))} / {fmt(r.get('max_unremoved'))} |")
    rerun_rows = [r for r in injections if "reproduces_original" in r]
    if rerun_rows:
        text += ["", f"Reruns reproducing the original candidate time, statistic and masked slides "
                 f"(absolute tolerance 0.001, relative 1e-6): "
                 f"{sum(r['reproduces_original'] for r in rerun_rows)}/{len(rerun_rows)}."]
    if result["synthetic"]:
        s = result["synthetic"]
        text += ["", "## Synthetic algebra check", "",
                 f"{s['windows']} independent mock windows; seed {s['seed']}. "
                 f"Legacy p was smaller in {s['legacy_smaller']}, larger in {s['legacy_larger']}.", "",
                 "| Threshold | Symmetric count | 95% interval |", "|---|---|---|"]
        for c in s["calibration"]:
            text.append(f"| {c['alpha']} | {c['k']}/{c['n']} | {c['ci95'][0]:.4f}–{c['ci95'][1]:.4f} |")
    text += ["", "## Limits", "",
             "- A removed candidate without saved unmodified slides remains pending; dropping its sub-segment "
             "would change the search window.",
             "- The legacy normalization excludes zero lag from every background denominator. With the same input "
             "precision and unmodified data, its background ratios cannot be smaller than the symmetric ones, "
             "so this asymmetry is conservative, not evidence of inflated significance.",
             "- The legacy-rounded column isolates normalization from precision: the older outputs round slides "
             "but not zero lag. Matching precision can move a tied rank in either direction.",
             "- The pooled-background formula assumes comparable independent sub-segment draws. Different "
             "detector networks, noise epochs, sky positions and durations need stratification or validation. "
             "Doubling the smaller p-value cannot repair an uncalibrated component.",
             "- More synthetic or recombined windows do not supply independent evidence about the real-data tail.",
             "- Rank symmetry alone is insufficient for the actual deterministic/seeded slide selection. "
             "See [Hemerik & Goeman](https://arxiv.org/abs/1411.7565) for randomization-test assumptions and "
             "[Was et al.](https://arxiv.org/abs/0906.2120) for limitations from reusing detector data."]
    (out / "report.md").write_text("\n".join(text) + "\n")
    print(f"{out}: {len(rows)} complete windows, {len(injections)} injection outputs")
    if expect_reruns and (len(rerun_rows) != expect_reruns or
                         any(not r["reproduces_original"] or r["status"] != "available" for r in rerun_rows)):
        raise RuntimeError(f"Expected {expect_reruns} usable, reproducible reruns; inspect {out / 'report.md'}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--b", type=Path, required=True)
    parser.add_argument("--g", type=Path)
    parser.add_argument("--reruns", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--trials", type=int, default=10000)
    parser.add_argument("--queue", type=Path, help="original G queue; write affected injections to rerun_queue.txt")
    parser.add_argument("--expect-reruns", type=int, default=0,
                        help="fail after reporting if this many usable, reproducible reruns are not present")
    args = parser.parse_args()
    audit(args.b, args.g, args.reruns, args.out, args.trials, args.queue, args.expect_reruns)
