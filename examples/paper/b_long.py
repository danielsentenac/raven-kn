"""Block B: what does a window of days cost, and does the p-value stay calibrated?

Windows of 35 h, 83 h and 130 h (the lengths of the plan, `TODO.md`) are
placed in public O4b data, each at a random sky position. Every 4096 s GWOSC
file of H1, L1 and V1 that overlaps a window is downloaded; the searches use
the stretches with two detectors or more.

    python b_long.py windows --out runs_b [--per-length 10]    the windows and the list of files
    bash b_download.sh runs_b                                  the files (GWOSC), resumable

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


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["windows"])
    ap.add_argument("--out", type=Path, default=Path("runs_b"))
    ap.add_argument("--per-length", type=int, default=10)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    cmd_windows(a.out, a.per_length, a.seed)


if __name__ == "__main__":
    main()
