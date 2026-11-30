"""Block D: how many non-kilonovae pass the kilonova test, and when the simulated kilonovae pass it.

The transients that Fink classified "Kilonova candidate" in its ZTF archive
(2020 to today, a few hundred objects) are replayed through the test of the
search decision (:func:`raven_kn.treatment.kilonova_evidence.kilonova_evidence`)
as they were received: at each alert, with the photometry known at that time
and the classifier score of that alert. The host and its distance are looked
up once per object (:func:`raven_kn.connection.find_host`), as the Fink
listener does.

    python d_gate.py list   --out runs_gate [--first-year 2020]
    python d_gate.py run    --out runs_gate [--max N] [--no-host]     (resumable)
    python d_gate.py sims   --out runs_gate --runs ../injections/runs_inj ../injections/runs_inj_rubin ...
    python d_gate.py report --out runs_gate

What is real for each object: the type Fink found in TNS (``d:tns``) on any of
its alerts, and Fink's other classifications of its alerts. An object without
TNS type is "not classified", which is not "a kilonova": no kilonova is known
in this sample.

Needs the network (Fink, NED, VizieR): on CIT, a job of the local universe.
"""
import argparse
import collections
import datetime
import json
import time
from pathlib import Path

import numpy as np

from raven_kn.connection import FinkConnector, OpticalTransient, find_host, load_optical
from raven_kn.treatment.distance_inclination import posterior_for
from raven_kn.treatment.kilonova_evidence import kilonova_evidence

FINK = "https://api.ztf.fink-portal.org"
D_MAX_MPC = 500.0          # beyond: not worth a GW search (default of the decision)


def _post(session, path, body, tries=4):
    for k in range(tries):
        try:
            r = session.post(f"{FINK}{path}", json=body, timeout=120)
            r.raise_for_status()
            return r.json()
        except Exception:
            if k == tries - 1:
                raise
            time.sleep(10 * (k + 1))


def cmd_list(out: Path, first_year: int):
    import requests
    s, objects = requests.Session(), {}
    for year in range(first_year, datetime.date.today().year + 1):
        for a, b in ((f"{year}-01-01", f"{year}-06-30"), (f"{year}-07-01", f"{year}-12-31")):
            rows = _post(s, "/api/v1/latests", {"class": "Kilonova candidate", "n": "20000", "startdate": a,
                                                "stopdate": b, "columns": "i:objectId,i:jd"})
            for r in rows:
                o = objects.setdefault(r["i:objectId"], {"year": year, "n_alerts": 0, "first_jd": r["i:jd"]})
                o["n_alerts"] += 1
                o["first_jd"] = min(o["first_jd"], r["i:jd"])
            print(a, b, len(rows), "alerts,", len(objects), "objects so far", flush=True)
    out.mkdir(parents=True, exist_ok=True)
    (out / "objects.json").write_text(json.dumps(objects, indent=1))


def replay(kn: OpticalTransient, epochs: list[tuple[float, float | None]], d_mpc):
    """The test at each detection epoch ``(mjd, score)``, with what was known
    then. Returns the first epoch that passes for each kind of evidence."""
    first = {"any": None, "score": None, "light curve": None}
    t0 = epochs[0][0]
    for mjd, score in epochs:
        part = OpticalTransient(kn.name, kn.ra, kn.dec, photometry=[p for p in kn.photometry if p.mjd <= mjd + 1e-6],
                                kn_score=score, redshift=kn.redshift, distance=kn.distance)
        ev = kilonova_evidence(part, d_mpc)
        for kind in ("score", "light curve"):
            if first[kind] is None and any(kind in b for b in ev.by):
                first[kind] = {"age_d": mjd - t0, "reasons": ev.reasons}
        if first["any"] is None and ev.confirmed:
            first["any"] = {"age_d": mjd - t0, "by": ev.by, "reasons": ev.reasons, "peak_abs_mag": ev.peak_abs_mag}
    return first


def one(oid: str, host: bool, fink: FinkConnector) -> dict:
    rows = fink.fetch_rows(oid)
    valid = sorted((r for r in rows if r.get("d:tag", "valid") == "valid"), key=lambda r: r["i:jd"])
    if not valid:
        return {"object": oid, "error": "no valid alert"}
    kn = OpticalTransient(oid, float(valid[0]["i:ra"]), float(valid[0]["i:dec"]), source="Fink archive",
                          photometry=fink.parser(rows))
    rec = {"object": oid, "ra": kn.ra, "dec": kn.dec, "n_detections": len(kn.detections),
           "n_limits": len(kn.upper_limits), "span_d": valid[-1]["i:jd"] - valid[0]["i:jd"],
           "tns": sorted({r["d:tns"] for r in valid if r.get("d:tns")}),
           "fink_classes": dict(collections.Counter(r.get("v:classification") for r in valid)),
           "max_score": max((r.get("d:rf_kn_vs_nonkn") or 0.0) for r in valid),
           "mangrove_lum_dist": next((r["d:mangrove_lum_dist"] for r in valid
                                      if r.get("d:mangrove_lum_dist") not in (None, "None", "")), None)}
    if host:
        try:
            find_host(kn)
            rec["host_lookup"] = "found" if kn.redshift is not None else "no host redshift"
        except Exception as e:                     # catalogue or network failure: the object is kept, without distance
            rec["host_lookup"] = f"failed ({type(e).__name__}: {e})"[:200]
    rec["redshift"] = kn.redshift.__dict__ if kn.redshift else None
    d = None
    if kn.redshift is not None or kn.distance is not None:
        post = posterior_for(kn)
        if post.distance_informed:
            d = float(np.median(post.d_mpc))
    rec["d_mpc"] = d
    rec["within_reach"] = d is not None and d <= D_MAX_MPC
    epochs = [(float(r["i:jd"]) - 2400000.5, r.get("d:rf_kn_vs_nonkn")) for r in valid]
    rec["first_pass"] = replay(kn, epochs, d)
    return rec


def cmd_run(out: Path, max_n: int | None, host: bool):
    objects = json.loads((out / "objects.json").read_text())
    (out / "objects").mkdir(exist_ok=True)
    fink, done = FinkConnector(FINK), 0
    for i, oid in enumerate(sorted(objects)):
        p = out / "objects" / f"{oid}.json"
        if p.exists():
            continue
        if max_n is not None and done >= max_n:
            break
        try:
            rec = one(oid, host, fink)
        except Exception as e:                     # written, so that a second run tries it again only on request
            rec = {"object": oid, "error": f"{type(e).__name__}: {e}"[:300]}
        rec["year"] = objects[oid]["year"]
        p.write_text(json.dumps(rec, indent=1, default=float))
        done += 1
        fp = (rec.get("first_pass") or {}).get("any")
        print(f"{i + 1}/{len(objects)} {oid}: " + (rec.get("error") or
              f"{rec['n_detections']} detections, d = {rec['d_mpc']}, "
              f"{'PASS by ' + ', '.join(fp['by']) if fp else 'held'}, TNS {rec['tns'] or '-'}"), flush=True)
        time.sleep(0.5)


def cmd_sims(out: Path, runs: list[Path]):
    """The simulated kilonovae of the injection study through the same test:
    they have no classifier score, so the light curve alone decides."""
    res = []
    for run in runs:
        for f in sorted(run.glob("inj*.json")):
            d0 = json.loads(f.read_text())
            if not isinstance(d0, dict) or "photometry" not in d0:      # the table of the true parameters
                continue
            kn = load_optical(f)
            post = posterior_for(kn)
            d = float(np.median(post.d_mpc)) if post.distance_informed else None
            dets = kn.detections
            first = replay(kn, [(p.mjd, None) for p in dets], d) if dets else {"any": None}
            res.append({"set": run.name, "name": kn.name, "d_mpc": d, "n_detections": len(dets),
                        "span_d": dets[-1].mjd - dets[0].mjd if dets else None, "first_pass": first["any"],
                        "final": kilonova_evidence(kn, d).reasons})
    out.mkdir(parents=True, exist_ok=True)
    (out / "sims.json").write_text(json.dumps(res, indent=1, default=float))
    for s in sorted({r["set"] for r in res}):
        rs = [r for r in res if r["set"] == s]
        ok = [r for r in rs if r["first_pass"]]
        print(f"{s}: {len(ok)}/{len(rs)} pass" + (f", median age at the pass "
              f"{np.median([r['first_pass']['age_d'] for r in ok]):.2f} d" if ok else ""))


def cmd_report(out: Path):
    recs = [json.loads(p.read_text()) for p in sorted((out / "objects").glob("*.json"))]
    bad = [r for r in recs if r.get("error")]
    recs = [r for r in recs if not r.get("error")]
    for r in recs:                                  # Fink writes "nan" where it found no TNS type
        r["tns"] = [x for x in r["tns"] if str(x).lower() not in ("nan", "none", "")]
    years = sorted({r["year"] for r in recs})
    lines = ["| Year | Objects | With a distance | Within 500 Mpc | Pass: score | Pass: light curve | Pass (any) | "
             "Pass and within reach |", "|---|---|---|---|---|---|---|---|"]

    def row(label, rs):
        p = lambda k: sum(1 for r in rs if r["first_pass"][k])                         # noqa: E731
        both = sum(1 for r in rs if r["first_pass"]["any"] and r["within_reach"])
        return (f"| {label} | {len(rs)} | {sum(r['d_mpc'] is not None for r in rs)} | "
                f"{sum(r['within_reach'] for r in rs)} | {p('score')} | {p('light curve')} | {p('any')} | {both} |")
    for y in years:
        lines.append(row(y, [r for r in recs if r["year"] == y]))
    lines.append(row("All", recs))
    passers = [r for r in recs if r["first_pass"]["any"] and r["within_reach"]]
    span = (max(years) - min(years) + 1) if years else 1
    tns = collections.Counter(", ".join(r["tns"]) or "not classified in TNS" for r in passers)
    text = ["# Kilonova test on the Fink ZTF archive (block D)", "",
            f"{len(recs)} objects classified 'Kilonova candidate' by Fink, {min(years)} to {max(years)}"
            + (f"; {len(bad)} not read" if bad else "") + ".", "", *lines, "",
            f"Pass the test and lie within reach: {len(passers)} objects, {len(passers) / span:.1f} per year "
            f"({len(passers) / span / 12:.2f} per month).", "", "What they are (TNS type found by Fink):", ""]
    text += [f"- {k}: {v}" for k, v in tns.most_common()]
    ages = [r["first_pass"]["any"]["age_d"] for r in passers]
    if ages:
        text += ["", f"Age at the pass, from the first detection: median {np.median(ages):.2f} d "
                     f"(10-90 %: {np.percentile(ages, 10):.2f}-{np.percentile(ages, 90):.2f} d)."]
    hl = collections.Counter((r.get("host_lookup") or "not asked").split(" (")[0] for r in recs)
    text += ["", "Host lookup: " + ", ".join(f"{k} {v}" for k, v in hl.most_common()) + "."]
    if (out / "sims.json").exists():
        sims = json.loads((out / "sims.json").read_text())
        text += ["", "## Simulated kilonovae through the same test (light curve only)", "",
                 "| Set | Pass | Median age at the pass |", "|---|---|---|"]
        for s in sorted({r["set"] for r in sims}):
            rs = [r for r in sims if r["set"] == s]
            ok = [r["first_pass"]["age_d"] for r in rs if r["first_pass"]]
            text.append(f"| {s} | {len(ok)}/{len(rs)} | {np.median(ok):.2f} d |" if ok else f"| {s} | 0/{len(rs)} | - |")
    (out / "report.md").write_text("\n".join(text) + "\n")
    (out / "passers.json").write_text(json.dumps(passers, indent=1, default=float))
    print("\n".join(text))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["list", "run", "sims", "report"])
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--first-year", type=int, default=2020)
    ap.add_argument("--max", type=int, default=None)
    ap.add_argument("--no-host", action="store_true")
    ap.add_argument("--runs", type=Path, nargs="*", default=[])
    a = ap.parse_args()
    if a.cmd == "list":
        cmd_list(a.out, a.first_year)
    elif a.cmd == "run":
        cmd_run(a.out, a.max, not a.no_host)
    elif a.cmd == "sims":
        cmd_sims(a.out, a.runs)
    else:
        cmd_report(a.out)


if __name__ == "__main__":
    main()
