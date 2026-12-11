"""Block B: what does a window of days cost, and does the p-value stay calibrated?

Windows of 35 h, 83 h and 130 h (the lengths of the plan, `TODO.md`) are
placed in public O4b data, each at a random sky position. Every 4096 s GWOSC
file of H1, L1 and V1 that overlaps a window is downloaded; the searches use
the stretches with two detectors or more.

    python b_long.py windows --out runs_b [--per-length 10]    the windows and the list of files
    bash b_download.sh runs_b                                  the files (GWOSC), resumable
    python b_long.py plan    --out runs_b                      segments of each window, list of jobs
    condor_submit paper/b_jobs.sub                             (from ~/raven_kn_paper)
    python b_long.py collect --out runs_b                      p-values and cost per window
    python b_long.py compare --out runs_b --other runs_b_c0    the same windows searched with another setting

The search is the one the launcher starts for an optical transient without
EM priors: coherent statistic, polarisation free, chirp mass 1.0 to 1.5,
200 time slides per sub-segment of 1024 s. A window is cut in chunks of four
sub-segments (4096 s), one job each; a chunk is left out when no stretch of
it has two detectors analysable (GWOSC CBC_CAT1 timelines) for a whole
sub-segment. The data are read through a manifest of the window
(``raven_kn.targeted.datasource.ManifestSource``): the segments and the names
of the frames, which travel with the job.

The O4b span is cut in as many slots as there are windows; a window starts at
a random time inside its slot, so the windows do not overlap and are not
chosen by their coverage. Catalogued events are not avoided: in a window of
days there is always one, away from the position searched.
"""
import argparse
import json
import urllib.request
from pathlib import Path

import numpy as np

T0, T1 = 1396417050, 1422118818                  # O4b (gwosc.org/api/v2/runs)
DATASET = "O4b_4KHZ_R1"
IFOS = ("H1", "L1", "V1")
LENGTHS_H = (35.0, 83.0, 130.0)


def _links(ifo):
    u = f"https://gwosc.org/archive/links/{DATASET}/{ifo}/{T0}/{T1}/json/"
    with urllib.request.urlopen(u, timeout=600) as r:
        return [s for s in json.loads(r.read())["strain"] if s["format"] == "gwf"]


def cmd_windows(out: Path, per_length: int, seed: int):
    files = {ifo: _links(ifo) for ifo in IFOS}
    for ifo in IFOS:
        print(ifo, len(files[ifo]), "files,", round(sum(f["duration"] * f["duty_cycle"] / 100 for f in files[ifo])
                                                    / 86400, 1), "days of data in O4b")
    rng = np.random.default_rng(seed)
    n = per_length * len(LENGTHS_H)
    slot = (T1 - T0) / n
    lengths = [LENGTHS_H[k % len(LENGTHS_H)] for k in range(n)]
    windows, urls = [], {}
    for k, hours in enumerate(lengths):
        start = float(np.floor(T0 + k * slot + rng.uniform(0, slot - hours * 3600)))
        w = {"id": f"w{k:02d}", "hours": hours, "gps_start": start, "gps_end": start + hours * 3600,
             "ra_deg": float(rng.uniform(0, 360)), "dec_deg": float(np.degrees(np.arcsin(rng.uniform(-1, 1)))),
             "frames": {}, "data_hours": {}}
        for ifo in IFOS:
            fs = [f for f in files[ifo] if f["GPSstart"] < w["gps_end"] and f["GPSstart"] + f["duration"] > start
                  and f["duty_cycle"] > 0]
            w["frames"][ifo] = [f["url"].rsplit("/", 1)[1] for f in fs]
            w["data_hours"][ifo] = round(sum(f["duration"] * f["duty_cycle"] / 100 for f in fs) / 3600, 1)
            urls.update({f["url"].rsplit("/", 1)[1]: f["url"] for f in fs})
        windows.append(w)
        print(w["id"], f"{hours:.0f} h from {start:.0f}", {i: len(w["frames"][i]) for i in IFOS},
              "hours of data in these files:", w["data_hours"], flush=True)
    out.mkdir(parents=True, exist_ok=True)
    (out / "windows.json").write_text(json.dumps(windows, indent=1))
    (out / "files.txt").write_text("".join(f"{u}\n" for u in sorted(urls.values())))
    print(len(windows), "windows,", len(urls), "files to download (about", round(len(urls) * 0.12), "GB)")


CHUNK_S, SUB_S, LEAD_S, TAIL_S = 4096.0, 1024.0, 128.0, 40.0   # lead: longest template + padding


def _both(segs: dict, a: float, b: float, need: float) -> bool:
    """True if some stretch of [a, b] at least ``need`` s long is analysable in two detectors."""
    ev = sorted({a, b, *(x for s in segs.values() for seg in s for x in seg if a < x < b)})
    run = 0.0
    for x, y in zip(ev[:-1], ev[1:]):
        m = 0.5 * (x + y)
        if sum(any(p <= m < q for p, q in s) for s in segs.values()) >= 2:
            run += y - x
            if run >= need:
                return True
        else:
            run = 0.0
    return False


def _again(f, *args, tries: int = 6):
    """A query of the GWOSC timelines, repeated when the server fails (502 now and then)."""
    import time
    for k in range(tries):
        try:
            return f(*args)
        except Exception as e:
            if k == tries - 1:
                raise
            print(f"  {type(e).__name__}, again in {20 * (k + 1)} s", flush=True)
            time.sleep(20 * (k + 1))


def cmd_plan(out: Path):
    from raven_kn.targeted.datasource import PublicSource
    src = PublicSource(2048)
    windows = json.loads((out / "windows.json").read_text())
    (out / "manifests").mkdir(exist_ok=True)
    lines, n_left = [], 0
    for w in windows:
        a0, b0 = w["gps_start"], w["gps_end"]
        man = {"source": "public", "span": [a0 - 512, b0 + 512], "ifos": {}, "raw_calibration": {},
               "provenance": {"source": "public", "frames": DATASET, "segments": "GWOSC timelines CBC_CAT1, CBC_CAT2"}}
        segs = {}
        for ifo in IFOS:
            if not w["frames"][ifo]:
                continue
            segs[ifo] = _again(src.analysable, ifo, a0 - 512, b0 + 512)
            man["ifos"][ifo] = {"analysable": segs[ifo], "cat2": _again(src.vetoed, ifo, a0 - 512, b0 + 512),
                                "channel": src.channel(ifo), "frames": w["frames"][ifo]}
        (out / "manifests" / f"{w['id']}.json").write_text(json.dumps(man))
        w["analysable_hours"] = {i: round(sum(y - x for x, y in _clipped(s, a0, b0)) / 3600, 1) for i, s in segs.items()}
        w["chunks"], w["chunks_left_out"] = [], 0
        for c, a in enumerate(np.arange(a0, b0, CHUNK_S)):
            b = min(a + CHUNK_S, b0)
            if b - a < 16 or not _both(segs, a - LEAD_S, b + TAIL_S, min(SUB_S, b - a) + LEAD_S + TAIL_S):
                w["chunks_left_out"] += 1
                continue
            fr = []
            for ifo in segs:
                for f in w["frames"][ifo]:
                    g, d = (int(x) for x in f[:-4].rsplit("-", 2)[1:])
                    if g < b + TAIL_S and g + d > a - LEAD_S:
                        fr.append(f)
            tag = f"{w['id']}_c{c:03d}"
            w["chunks"].append({"tag": tag, "gps_start": float(a), "gps_end": float(b)})
            lines.append(f"{w['id']}, {tag}, {a:.0f}, {b:.0f}, {w['ra_deg']:.6f}, {w['dec_deg']:.6f}, "
                         + ", ".join(f"{out}/frames/{f}" for f in fr) + "\n")
        n_left += w["chunks_left_out"]
        print(w["id"], f"{w['hours']:.0f} h: {len(w['chunks'])} chunks to search, {w['chunks_left_out']} left out; "
              f"analysable hours {w['analysable_hours']}", flush=True)
    (out / "windows.json").write_text(json.dumps(windows, indent=1))
    (out / "queue.txt").write_text("".join(lines))
    print(len(lines), "jobs,", n_left, "chunks left out (fewer than two detectors)")


def _clipped(segs, a, b):
    return [(max(x, a), min(y, b)) for x, y in segs if y > a and x < b]


N_SLIDES, NOISE_FLOOR = 200, 5.0


def window_slides(subs: list, leave_out_removed: bool = True) -> dict:
    """Legacy window score: the maximum over sub-segments includes the window trials.

    Slide k applied to every sub-segment is one realisation of the window without a signal. The
    statistic of a sub-segment is its loudest candidate divided by the loudest of its own (other)
    slides: above 1 for a signal, about 1 for a glitch, whose slides are as loud. The statistic of the
    window is the largest over its sub-segments; its p-value is its rank among the same quantity of
    the 200 slides. Zero lag is absent from the slide denominators; this is not fully symmetric.
    See window_significance.py for the unremoved, symmetric validation statistic.
    ``snr_for_p01``: per sub-segment, the on-source statistic that would bring the
    window to p <= 0.01 (above all slides of the window but one)."""
    full = [s for s in subs if len(s.get("background") or []) == N_SLIDES]
    # a loud candidate seen in two detectors is removed from the slides of its sub-segment (hierarchical
    # removal): it is then above them by construction. Such sub-segments are kept apart, as candidates
    # to look at, and do not enter the p-value of the window.
    removed = [s for s in full if leave_out_removed and "loudest removed" in s.get("notes", "")]
    use = [s for s in full if s not in removed]
    if not use:
        return {}
    B = np.array([s["background"] for s in use], dtype=float)            # (sub-segments, slides)
    on = np.array([s["loudest_rho_net"] for s in use], dtype=float)
    top = np.sort(B, axis=1)[:, -2:]                                      # second largest, largest
    others = np.where(B >= top[:, 1:2], top[:, 0:1], top[:, 1:2])          # loudest of the other slides
    r_bg = (B / np.maximum(others, NOISE_FLOOR)).max(axis=0)              # one value per slide
    scale = np.maximum(top[:, 1], NOISE_FLOOR)
    r_on = on / scale
    k = int(np.argmax(r_on))
    r_need = np.sort(r_bg)[-2]
    return {"p_window_slides": float((np.sum(r_bg >= r_on[k]) + 1) / (N_SLIDES + 1)), "ratio": float(r_on[k]),
            "ratio_statistic": float(on[k]), "ratio_gps": use[k]["loudest_gps"],
            "ratio_for_p01": float(r_need), "snr_for_p01": [float(x) for x in np.percentile(r_need * scale, [10, 50, 90])],
            "slide_ratios": [float(x) for x in np.sort(r_bg)[-3:]], "subsegments_used": len(use),
            "removed": [{"gps": s["loudest_gps"], "statistic": s["loudest_rho_net"], "loudest_slide": max(s["background"]),
                         "mchirp": s["loudest_mchirp"], "rho_ifo": s["loudest_rho_ifo"]} for s in removed]}


def window_pool(subs: list, pool: list) -> dict:
    """p-value of a window from sub-segments searched elsewhere, for what the slides cannot judge.

    A signal seen by one detector alone is as loud in every slide of its sub-segment: its p-value from
    the slides is never small. Its background has to come from other data. Statistic of the window: its
    loudest candidate. ``pool``: the loudest candidates of sub-segments outside the window, searched the
    same way (here those of the other windows of the block; for an event, data before its window). With
    k of the M of the pool as loud as the candidate, one sub-segment reaches it with probability
    (k + 1) / (M + 1) and a window of N sub-segments with 1 - (1 - that)^N: at best about N / M, the
    length searched over the length of the background. The sub-segments of the window itself cannot be
    the background: the loudest of them is always the first of its own window."""
    full = [s for s in subs if len(s.get("background") or []) == N_SLIDES]
    if not full or not len(pool):
        return {}
    best = max(full, key=lambda s: s["loudest_rho_net"])
    k = int(np.sum(np.asarray(pool, dtype=float) >= best["loudest_rho_net"]))
    one = (k + 1) / (len(pool) + 1)
    return {"p_window_pool": float(1 - (1 - one) ** len(full)), "pool_statistic": best["loudest_rho_net"],
            "pool_gps": best["loudest_gps"], "pool_louder": k, "pool_size": len(pool), "pool_n": len(full),
            "pool_floor": float(1 - (1 - 1 / (len(pool) + 1)) ** len(full))}


def both(p_slides: float, p_pool: float) -> float:
    """One p-value from the two: the smaller, doubled for having looked at two."""
    return float(min(1.0, 2 * min(p_slides, p_pool)))


def cmd_collect(out: Path, logs: Path, cores: int = 4):
    """Per window: time searched, loudest candidate, p-value over its sub-segments with the trials
    factor (as ``raven_kn.targeted.search.merge_results``), cost. Over all sub-segments: is the
    p-value uniform, as it must be without a signal?"""
    import re
    windows = json.loads((out / "windows.json").read_text())
    rows, subs_all, missing, kept = [], [], 0, {}
    for w in windows:
        subs, wall, n_jobs = [], 0.0, 0
        for c in w.get("chunks", []):
            try:
                r = json.loads((out / "results" / f"{c['tag']}_targeted_result.json").read_text())
            except (OSError, ValueError):
                missing += 1
                continue
            n_jobs += 1
            subs += r["subsegments"]
            try:
                m = re.search(r"wall time (\d+) s", (logs / f"{c['tag']}.out").read_text())
                wall += float(m[1]) if m else 0.0
            except OSError:
                pass
        valid = [s for s in subs if s.get("background")]
        ps = [s["p_value"] for s in valid]
        best = max(valid, key=lambda s: s["loudest_rho_net"], default=None)
        rows.append({"id": w["id"], "hours": w["hours"], "jobs": n_jobs, "jobs_planned": len(w.get("chunks", [])),
                     "subsegments": len(valid),
                     "searched_hours": sum(s["gps_end"] - s["gps_start"] for s in valid) / 3600,
                     "three_detector_hours": sum(s["gps_end"] - s["gps_start"] for s in valid if len(s["ifos"]) == 3) / 3600,
                     "p_min": min(ps) if ps else None,
                     "p_window": float(1 - (1 - min(ps)) ** len(ps)) if ps else None,
                     "loudest": best["loudest_rho_net"] if best else None,
                     "loudest_gps": best["loudest_gps"] if best else None,
                     "core_hours": wall * cores / 3600, **window_slides(valid)})
        subs_all += [(len(s["ifos"]), s["p_value"], len(s["background"])) for s in valid]
        kept[w["id"]] = [s for s in valid if len(s["background"]) == N_SLIDES]
    for r in rows:      # the other windows of the block as the background of this one
        pool = [s["loudest_rho_net"] for k, v in kept.items() if k != r["id"] for s in v]
        # here nothing is left out: a candidate removed from its slides is judged like the others
        ws = window_slides(kept[r["id"]], leave_out_removed=False)
        wp = window_pool(kept[r["id"]], pool)
        if ws and wp:
            r.update(wp, p_window_slides_all=ws["p_window_slides"], p_window_both=both(ws["p_window_slides"], wp["p_window_pool"]))
    (out / "results.json").write_text(json.dumps(rows, indent=1))
    done = [r for r in rows if r["subsegments"]]
    t = ["# Long windows (block B)", "",
         "Provisional legacy significance. The primary table excludes sub-segments with hierarchical "
         "candidate removal; the pooled/combined table includes them, as G does. Partial windows may "
         "appear here. Use `b_significance.py` for calibration on complete windows with unmodified slides "
         "and symmetric normalization; these tables alone do not validate the p <= 0.01 tail.", "",
         f"{len(rows)} windows, {sum(r['jobs'] for r in rows)} jobs with a result, {missing} missing. "
         f"{len(subs_all)} sub-segments of 1024 s searched with two detectors or more.", "",
         "| Window | length (h) | searched (h) | with three detectors (h) | sub-segments | loudest | smallest p | p of the window | core-hours |",
         "|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        t.append(f"| {r['id']} | {r['hours']:.0f} | {r['searched_hours']:.1f} | {r['three_detector_hours']:.1f} | "
                 f"{r['subsegments']} | " + (f"{r['loudest']:.2f} | {r['p_min']:.4f} | {r['p_window']:.3f}"
                                             if r["subsegments"] else "- | - | -") + f" | {r['core_hours']:.0f} |")
    t.append("")
    for hours in LENGTHS_H:
        rs = [r for r in done if r["hours"] == hours]
        if rs:
            t.append(f"- {hours:.0f} h: {len(rs)} windows searched, median {np.median([r['searched_hours'] for r in rs]):.0f} h "
                     f"of data, {np.median([r['core_hours'] for r in rs]):.0f} core-hours, "
                     f"{np.median([r['subsegments'] for r in rs]):.0f} sub-segments (the trials factor).")
    if subs_all:
        p = np.array([x[1] for x in subs_all])
        t += ["", "Sub-segment p-values (uniform without a signal; the smallest possible is 1/(slides + 1)):", "",
              "| p at most | expected fraction | observed, all | two detectors | three detectors |", "|---|---|---|---|---|"]
        n = np.array([x[0] for x in subs_all])
        for x in (0.005, 0.01, 0.05, 0.1, 0.5):
            f = lambda sel: f"{np.mean(p[sel] <= x):.4f} ({int(np.sum(p[sel] <= x))}/{int(np.sum(sel))})" if sel.any() else "-"
            t.append(f"| {x} | {x} | {f(n >= 2)} | {f(n == 2)} | {f(n == 3)} |")
        pw = np.array([r["p_window"] for r in done])
        t += ["", f"Window p-values, {len(pw)} windows: " + ", ".join(f"{x:.3f}" for x in sorted(pw)) + ".",
              f"Below 0.1: {int(np.sum(pw <= 0.1))} (expected {0.1 * len(pw):.1f}); below 0.5: {int(np.sum(pw <= 0.5))} "
              f"(expected {0.5 * len(pw):.1f})."]
    ws = [r for r in done if "p_window_slides" in r]
    if ws:
        pv = np.array([r["p_window_slides"] for r in ws])
        t += ["", "## p-value of a window from its time slides", "",
              "Slide k over the whole window is one background realization; maximizing over sub-segments "
              "includes the window trials in the statistic. "
              "Statistic of a sub-segment: its loudest candidate over the loudest of its own slides; of the window: "
              "the largest over its sub-segments. The smallest p-value is 1/201 whatever the length.", "",
              "| Window | length (h) | p from the slides | p with the trials factor | largest ratio | statistic there | "
              "statistic needed for p <= 0.01, median over the sub-segments (10 % to 90 %) |", "|---|---|---|---|---|---|---|"]
        for r in ws:
            a, b, c = r["snr_for_p01"]
            t.append(f"| {r['id']} | {r['hours']:.0f} | {r['p_window_slides']:.3f} | {r['p_window']:.3f} | {r['ratio']:.2f} | "
                     f"{r['ratio_statistic']:.2f} | {b:.1f} ({a:.1f} to {c:.1f}) |")
        t += ["", f"{len(pv)} windows: " + ", ".join(f"{x:.3f}" for x in sorted(pv)) + ".",
              f"Below 0.1: {int(np.sum(pv <= 0.1))} (expected {0.1 * len(pv):.1f}); below 0.5: {int(np.sum(pv <= 0.5))} "
              f"(expected {0.5 * len(pv):.1f}); median {np.median(pv):.2f}."]
        rem = [(r["id"], x) for r in ws for x in r["removed"]]
        if rem:
            t += ["", f"Left out of these p-values, {len(rem)} sub-segments whose loudest candidate, loud in two detectors, "
                  "was removed from its own slides and is then above them by construction; to look at:", ""]
            t += [f"- {w}, GPS {x['gps']:.2f}: statistic {x['statistic']:.2f} (loudest slide {x['loudest_slide']:.2f}), chirp mass "
                  f"{x['mchirp']:.3f}, " + ", ".join(f"{i} {v:.1f}" for i, v in x["rho_ifo"].items()) for w, x in rem]
            t.append("")
        for hours in LENGTHS_H:
            rs = [r for r in ws if r["hours"] == hours]
            if rs:
                t.append(f"- {hours:.0f} h: statistic needed for p <= 0.01, median over the windows "
                         f"{np.median([r['snr_for_p01'][1] for r in rs]):.1f} "
                         f"(from {min(r['snr_for_p01'][1] for r in rs):.1f} to {max(r['snr_for_p01'][1] for r in rs):.1f}); "
                         f"ratio needed {np.median([r['ratio_for_p01'] for r in rs]):.2f}.")
    wp = [r for r in done if "p_window_pool" in r]
    if wp:
        t += ["", "## p-value of a window from the sub-segments of the other windows", "",
              "For a candidate the slides cannot judge (a signal in one detector alone is as loud in every slide). "
              "Statistic of the window: its loudest candidate; background: the loudest candidates of the sub-segments of the "
              "other windows, searched the same way. Its smallest value is about the number of sub-segments of the window "
              "over that of the background. Both: the smaller of the two p-values, doubled.", "",
              "| Window | length (h) | sub-segments | loudest candidate | as loud in the background | p from the other windows | "
              "its smallest value | p from the slides | both |", "|---|---|---|---|---|---|---|---|---|"]
        for r in wp:
            t.append(f"| {r['id']} | {r['hours']:.0f} | {r['pool_n']} | {r['pool_statistic']:.2f} | "
                     f"{r['pool_louder']} of {r['pool_size']} | {r['p_window_pool']:.3f} | {r['pool_floor']:.3f} | "
                     f"{r['p_window_slides_all']:.3f} | {r['p_window_both']:.3f} |")
        for name, key in (("from the other windows", "p_window_pool"), ("both", "p_window_both")):
            pv = np.array([r[key] for r in wp])
            t += ["", f"{name}, {len(pv)} windows: below 0.1: {int(np.sum(pv <= 0.1))} (expected {0.1 * len(pv):.1f}); below 0.5: "
                  f"{int(np.sum(pv <= 0.5))} (expected {0.5 * len(pv):.1f}); median {np.median(pv):.2f}."]
        for hours in LENGTHS_H:
            rs = [r for r in wp if r["hours"] == hours]
            if rs:
                t.append(f"- {hours:.0f} h: smallest p-value from the other windows, median {np.median([r['pool_floor'] for r in rs]):.3f}; "
                         f"statistic above which it is reached: {max(r['pool_statistic'] for r in wp):.1f} (the loudest "
                         "candidate of the block).")
    (out / "report.md").write_text("\n".join(t) + "\n")
    print("\n".join(t))


def _window_subs(out: Path, logs: Path, w: dict):
    """Sub-segments with their 200 slides, by start time, and the wall time of the jobs of a window."""
    import re
    subs, wall = {}, 0.0
    for c in w.get("chunks", []):
        try:
            r = json.loads((out / "results" / f"{c['tag']}_targeted_result.json").read_text())
        except (OSError, ValueError):
            continue
        subs.update({s["gps_start"]: s for s in r["subsegments"] if len(s.get("background") or []) == N_SLIDES})
        try:
            m = re.search(r"wall time (\d+) s", (logs / f"{c['tag']}.out").read_text())
            wall += float(m[1]) if m else 0.0
        except OSError:
            pass
    return subs, wall


def cmd_compare(out: Path, logs: Path, other: Path, other_logs: Path, names=("with", "without"), cores: int = 4):
    """The windows searched twice, with and without the requirement of two detectors above threshold
    (``--coinc-threshold 0`` in ``other``): what the requirement does to the noise. Only the sub-segments
    that both runs searched are compared."""
    windows = json.loads((out / "windows.json").read_text())
    rows, A, B = [], [], []
    for w in windows:
        a, wa = _window_subs(out, logs, w)
        b, wb = _window_subs(other, other_logs, w)
        common = sorted(set(a) & set(b))
        if not common:
            continue
        sa, sb = [a[g] for g in common], [b[g] for g in common]
        # leave_out_removed=False: a candidate removed from its slides counts, in both runs alike
        ra, rb = window_slides(sa, leave_out_removed=False), window_slides(sb, leave_out_removed=False)
        rows.append({"id": w["id"], "hours": w["hours"], "subsegments": len(common), "only_first": len(a) - len(common),
                     "only_other": len(b) - len(common), "core_hours": [wa * cores / 3600, wb * cores / 3600],
                     "p_window_slides": [ra["p_window_slides"], rb["p_window_slides"]],
                     "ratio_statistic": [ra["ratio_statistic"], rb["ratio_statistic"]],
                     "snr_for_p01": [ra["snr_for_p01"], rb["snr_for_p01"]],
                     "loudest": [max(s["loudest_rho_net"] for s in sa), max(s["loudest_rho_net"] for s in sb)],
                     "removed": [sum("loudest removed" in s.get("notes", "") for s in sa),
                                 sum("loudest removed" in s.get("notes", "") for s in sb)]})
        A += sa
        B += sb
    (other / "compare.json").write_text(json.dumps(rows, indent=1))
    n = np.array([len(s["ifos"]) for s in A])
    q = lambda x: f"{np.median(x):.2f} ({np.percentile(x, 90):.2f}, {np.max(x):.2f})"
    t = [f"# Block B: the same windows {names[0]} and {names[1]} the two-detector requirement", "",
         f"{len(rows)} windows, {len(A)} sub-segments of 1024 s searched in both runs "
         f"({int(np.sum(n == 2))} with two detectors, {int(np.sum(n == 3))} with three).", "",
         f"| Window | length (h) | sub-segments | loudest candidate, {names[0]} | {names[1]} | p of the window from the slides, "
         f"{names[0]} | {names[1]} | statistic needed for p <= 0.01, median (10 % to 90 %), {names[0]} | {names[1]} | "
         f"core-hours, {names[0]} | {names[1]} |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        f = lambda v: f"{v[1]:.1f} ({v[0]:.1f} to {v[2]:.1f})"
        t.append(f"| {r['id']} | {r['hours']:.0f} | {r['subsegments']} | {r['loudest'][0]:.2f} | {r['loudest'][1]:.2f} | "
                 f"{r['p_window_slides'][0]:.3f} | {r['p_window_slides'][1]:.3f} | {f(r['snr_for_p01'][0])} | "
                 f"{f(r['snr_for_p01'][1])} | {r['core_hours'][0]:.0f} | {r['core_hours'][1]:.0f} |")
    t += ["", "Over the sub-segments, median (90th percentile, largest):", "",
          f"| | sub-segments | loudest candidate, {names[0]} | {names[1]} | loudest of its 200 slides, {names[0]} | {names[1]} |",
          "|---|---|---|---|---|---|"]
    for name, sel in (("all", n >= 2), ("two detectors", n == 2), ("three detectors", n == 3)):
        if sel.any():
            k = np.flatnonzero(sel)
            t.append(f"| {name} | {len(k)} | " + " | ".join(q(np.array([f(S[i]) for i in k])) for f, S in (
                (lambda s: s["loudest_rho_net"], A), (lambda s: s["loudest_rho_net"], B),
                (lambda s: max(s["background"]), A), (lambda s: max(s["background"]), B))) + " |")
    for name, S in zip(names, (A, B)):
        p = np.array([s["p_value"] for s in S])
        over = [(s["loudest_rho_net"], max(s["background"])) for s in S if s["loudest_rho_net"] >= 10]
        t += ["", f"- {name}: p-value of a sub-segment at most 0.005 in {np.mean(p <= 0.005):.4f} of them, 0.05 in "
              f"{np.mean(p <= 0.05):.3f}, 0.5 in {np.mean(p <= 0.5):.3f}; loudest candidate at 10 or more in {len(over)} "
              f"sub-segments, at 8 or more in {sum(s['loudest_rho_net'] >= 8 for s in S)}; the loudest slide at 8 or more in "
              f"{sum(max(s['background']) >= 8 for s in S)}, at 10 or more in {sum(max(s['background']) >= 10 for s in S)}."]
    same = np.mean([abs(x["loudest_gps"] - y["loudest_gps"]) < 0.1 for x, y in zip(A, B)])
    t += ["", f"The loudest candidate of a sub-segment is the same in the two runs (within 0.1 s) in {same:.2f} of them."]
    (other / "compare.md").write_text("\n".join(t) + "\n")
    print("\n".join(t))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["windows", "plan", "collect", "compare"])
    ap.add_argument("--other", type=Path, default=Path("runs_b_c0"), help="compare: the second run of the same windows")
    ap.add_argument("--other-logs", type=Path, default=Path("logs/b_c0"), help="compare: its jobs' output files")
    ap.add_argument("--cores", type=int, default=4, help="collect: cores of a job (8 in the first run of the block)")
    ap.add_argument("--logs", type=Path, default=Path("logs/b"), help="collect: the jobs' output files (wall time)")
    ap.add_argument("--out", type=Path, default=Path("runs_b"))
    ap.add_argument("--per-length", type=int, default=10)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    if a.cmd == "windows":
        cmd_windows(a.out, a.per_length, a.seed)
    elif a.cmd == "plan":
        cmd_plan(a.out)
    elif a.cmd == "compare":
        cmd_compare(a.out, a.logs, a.other, a.other_logs, cores=a.cores)
    else:
        cmd_collect(a.out, a.logs, a.cores)


if __name__ == "__main__":
    main()
