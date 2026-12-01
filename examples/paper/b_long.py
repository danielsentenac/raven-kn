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


def cmd_collect(out: Path, logs: Path):
    """Per window: time searched, loudest candidate, p-value over its sub-segments with the trials
    factor (as ``raven_kn.targeted.search.merge_results``), cost. Over all sub-segments: is the
    p-value uniform, as it must be without a signal?"""
    import re
    windows = json.loads((out / "windows.json").read_text())
    rows, subs_all, missing = [], [], 0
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
                     "core_hours": wall * 8 / 3600})
        subs_all += [(len(s["ifos"]), s["p_value"], len(s["background"])) for s in valid]
    (out / "results.json").write_text(json.dumps(rows, indent=1))
    done = [r for r in rows if r["subsegments"]]
    t = ["# Long windows (block B)", "",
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
    (out / "report.md").write_text("\n".join(t) + "\n")
    print("\n".join(t))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["windows", "plan", "collect"])
    ap.add_argument("--logs", type=Path, default=Path("logs/b"), help="collect: the jobs' output files (wall time)")
    ap.add_argument("--out", type=Path, default=Path("runs_b"))
    ap.add_argument("--per-length", type=int, default=10)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    if a.cmd == "windows":
        cmd_windows(a.out, a.per_length, a.seed)
    elif a.cmd == "plan":
        cmd_plan(a.out)
    else:
        cmd_collect(a.out, a.logs)


if __name__ == "__main__":
    main()
