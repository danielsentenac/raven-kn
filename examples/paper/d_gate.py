"""Block D: how many non-kilonovae pass the kilonova test, and when the simulated kilonovae pass it.

The transients that Fink classified "Kilonova candidate" in its ZTF archive
(2020 to today, a few hundred objects) are replayed through the test of the
search decision (:func:`raven_kn.treatment.kilonova_evidence.kilonova_evidence`)
as they were received: at each alert, with the photometry known at that time
and the classifier score of that alert. The host and its distance are looked
up once per object (:func:`raven_kn.connection.find_host`), as the Fink
listener does.

The test passes on the classifier score of the alert or on the light curve.
Both are recorded apart, so the light curve can be judged alone, and its
conditions one by one: two detection epochs, a fast evolution (fading or
reddening), a distance, a peak absolute magnitude in the kilonova range.

The same commands run on any other class of the Fink archive, as a control
sample (supernovae classified in TNS, Fink's supernova candidates):

    python d_gate.py list   --out runs_gate [--first-year 2020]
    python d_gate.py list   --out runs_gate/control --classes "(TNS) SN Ia" "(TNS) SN II" [--new-only] \\
                            [--start 2025-03-01 --stop 2025-03-31] [--max-per-class 150]
    python d_gate.py run    --out runs_gate [--max N] [--no-host | --lazy-host] [--workers 4] [--hosts-from OLD]
                                                                                              (resumable)
    python d_gate.py sims   --out runs_gate --runs ../injections/runs_inj ../injections/runs_inj_rubin ...
    python d_gate.py report --out runs_gate [--title "..."] [--days 31 | --no-rate]

``run`` keeps what it downloads: the alerts of an object in ``rows/``, its
host in ``hosts/``. The test is then replayed from these without the network
(``objects/`` is rewritten at each run). ``--hosts-from``: the directory of an
earlier run, whose hosts are taken where it has them. An object that Fink's
``/api/v1/objects`` does not return (HTTP 500 for some objects, at each try)
is read from ALeRCE, which holds the same ZTF alerts, with the classifier
scores of the alerts that Fink lists under the class.

What is real for each object: the type Fink found in TNS (``d:tns``) on any of
its alerts, the type in TNS today (Fink's resolver: a classification made after
the last alert is only there), and Fink's other classifications of its alerts.
An object without TNS type is "not classified", which is not "a kilonova": no
kilonova is known in this sample.

Needs the network (Fink, ALeRCE, NED, VizieR): on CIT, a job of the local universe.
"""
import argparse
import collections
import datetime
import inspect
import json
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from raven_kn.connection import ALeRCEConnector, FinkConnector, OpticalTransient, find_host, load_optical
from raven_kn.treatment.distance_inclination import posterior_for
from raven_kn.treatment.kilonova_evidence import kilonova_evidence

FINK = "https://api.ztf.fink-portal.org"
D_MAX_MPC = 500.0          # beyond: not worth a GW search (default of the decision)
KN_CLASS = "Kilonova candidate"
KEEP = ("i:jd", "i:fid", "i:magpsf", "i:sigmapsf", "i:diffmaglim", "i:ra", "i:dec", "i:candid", "d:tag",
        "d:rf_kn_vs_nonkn", "d:tns", "v:classification", "d:mangrove_lum_dist")
_P = inspect.signature(kilonova_evidence).parameters
MIN_DECLINE, MIN_REDDENING = _P["min_decline"].default, _P["min_reddening"].default
M_RANGE, MIN_SCORE = _P["abs_mag_range"].default, _P["min_score"].default
_local, _listed, _listed_lock = threading.local(), {}, threading.Lock()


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


def _halves(first_year: int):
    for year in range(first_year, datetime.date.today().year + 1):
        yield f"{year}-01-01", f"{year}-06-30"
        yield f"{year}-07-01", f"{year}-12-31"


def cmd_list(out: Path, first_year: int, classes: list, start, stop, max_per_class, seed: int, new_only: bool):
    import requests
    s, objects = requests.Session(), {}
    spans = [(start, stop)] if start and stop else list(_halves(first_year))
    for cls in classes:
        found = {}
        for a, b in spans:
            rows = _post(s, "/api/v1/latests", {"class": cls, "n": "20000", "startdate": a, "stopdate": b,
                                                "columns": "i:objectId,i:jd"})
            for r in rows:
                if r["i:objectId"] in objects or (new_only and r["i:objectId"][3:5] != a[2:4]):
                    continue                             # new only: a ZTF name of the year of the alert
                o = found.setdefault(r["i:objectId"], {"year": int(a[:4]), "n_alerts": 0, "first_jd": r["i:jd"],
                                                       "list_class": cls})
                o["n_alerts"] += 1
                o["first_jd"] = min(o["first_jd"], r["i:jd"])
            jd = [r["i:jd"] for r in rows]
            print(cls, a, b, len(rows), "alerts" + (f" over {max(jd) - min(jd):.2f} d" if jd else "") + ",",
                  len(found), "objects so far", flush=True)
        ids = sorted(found)
        if max_per_class and len(ids) > max_per_class:           # a random subset, the same at each call
            ids = sorted(np.random.default_rng(seed).choice(ids, max_per_class, replace=False).tolist())
            print(cls, "kept", len(ids), "of", len(found), "at random", flush=True)
        objects.update({i: found[i] for i in ids})
    out.mkdir(parents=True, exist_ok=True)
    (out / "objects.json").write_text(json.dumps(objects, indent=1))
    print(len(objects), "objects")


# --- the alerts of an object ----------------------------------------------------------------------------

def _fink() -> FinkConnector:
    if not hasattr(_local, "fink"):
        _local.fink = FinkConnector(FINK)
    return _local.fink


def _class_alerts(cls: str, jd: float) -> list:
    """The alerts that Fink lists under ``cls`` in the half-year of ``jd``, with their classifier score."""
    day = datetime.date(1858, 11, 17) + datetime.timedelta(days=int(jd - 2400000.5))
    a, b = (f"{day.year}-01-01", f"{day.year}-06-30") if day.month <= 6 else (f"{day.year}-07-01", f"{day.year}-12-31")
    with _listed_lock:                                   # asked once per class and half-year
        if (cls, a) not in _listed:
            _listed[cls, a] = _post(_fink().session, "/api/v1/latests", {
                "class": cls, "n": "20000", "startdate": a, "stopdate": b,
                "columns": "i:objectId,i:jd,i:candid,d:rf_kn_vs_nonkn,d:tns"})   # no v: column: HTTP 500
        return _listed[cls, a]


def _rows_alerce(oid: str, info: dict) -> tuple:
    """The object in Fink's row format, from ALeRCE: the alerts (detections with a stamp) as valid rows, the
    non-detections as upper limits. Classifier score, TNS type and class from Fink's list of the class,
    for the alerts it holds (matched by alert identifier); unknown for the others."""
    lc = ALeRCEConnector(session=_fink().session).fetch(oid)
    cls, listed, note = info.get("list_class", KN_CLASS), {}, None
    try:
        for r in _class_alerts(cls, info["first_jd"]):
            if r["i:objectId"] == oid:
                listed[str(r["i:candid"])] = r
    except Exception as e:
        note = f"no classifier score: {type(e).__name__}: {e}"[:200]
    rows = []
    for d in lc.get("detections", []):
        if d.get("dubious") or d.get("isdiffpos") in (-1, "f", "0", 0) or d.get("magpsf") is None or not d.get("has_stamp"):
            continue
        f = listed.get(str(d.get("candid")), {})
        rows.append({"i:jd": float(d["mjd"]) + 2400000.5, "i:fid": int(d["fid"]), "i:magpsf": float(d["magpsf"]),
                     "i:sigmapsf": float(d.get("sigmapsf") or 0.1), "i:ra": d.get("ra"), "i:dec": d.get("dec"),
                     "i:candid": d.get("candid"), "d:tag": "valid", "d:rf_kn_vs_nonkn": f.get("d:rf_kn_vs_nonkn"),
                     "d:tns": f.get("d:tns"), "v:classification": cls if f else None})
    for n in lc.get("non_detections", []):
        if n.get("diffmaglim") is not None:
            rows.append({"i:jd": float(n["mjd"]) + 2400000.5, "i:fid": int(n["fid"]),
                         "i:diffmaglim": float(n["diffmaglim"]), "d:tag": "upperlim"})
    return rows, note or f"classifier score for {sum(1 for r in rows if r.get('v:classification'))} of " \
                         f"{sum(1 for r in rows if r['d:tag'] == 'valid')} alerts"


def get_rows(out: Path, oid: str, info: dict, network: bool = True) -> dict:
    p = out / "rows" / f"{oid}.json"
    if p.exists():
        return json.loads(p.read_text())
    if not network:
        return {"object": oid, "error": "not downloaded"}
    err = None
    for k in range(3):                                   # Fink answers 502 now and then: tried again
        try:
            rows = _fink().fetch_rows(oid)
            rec = {"object": oid, "source": "Fink", "rows": [{c: r.get(c) for c in KEEP if c in r} for r in rows]}
            break
        except Exception as e:
            err = f"{type(e).__name__}: {e}"[:200]
            time.sleep(3 * (k + 1))
    else:
        try:                                             # an error at each try: the same alerts from ALeRCE
            rows, note = _rows_alerce(oid, info)
            rec = {"object": oid, "source": "ALeRCE", "fink_error": err, "scores": note, "rows": rows}
        except Exception as e:
            return {"object": oid, "error": f"Fink: {err}; ALeRCE: {type(e).__name__}: {e}"[:400]}   # not kept: tried again
    p.write_text(json.dumps(rec))
    return rec


# --- the host --------------------------------------------------------------------------------------------

def get_host(out: Path, kn: OpticalTransient, lookup: bool, hosts_from: Path | None) -> dict:
    p = out / "hosts" / f"{kn.name}.json"
    if p.exists():
        return json.loads(p.read_text())
    old = hosts_from / "objects" / f"{kn.name}.json" if hosts_from else None
    if old is not None and old.exists() and "host_lookup" in (o := json.loads(old.read_text())):
        h = {k: o.get(k) for k in ("host_lookup", "redshift", "d_mpc")}
        h["from"] = str(hosts_from)
    elif not lookup:
        return {"host_lookup": "not asked", "redshift": None, "d_mpc": None}
    else:
        h = {}
        try:
            find_host(kn)
            h["host_lookup"] = "found" if kn.redshift is not None else "no host redshift"
        except Exception as e:                     # catalogue or network failure: the object is kept, without distance
            h["host_lookup"] = f"failed ({type(e).__name__}: {e})"[:200]
        h["redshift"] = kn.redshift.__dict__ if kn.redshift else None
        d = None
        if kn.redshift is not None or kn.distance is not None:
            post = posterior_for(kn)
            if post.distance_informed:
                d = float(np.median(post.d_mpc))
        h["d_mpc"] = d
    p.write_text(json.dumps(h, indent=1, default=float))
    return h


def get_tns(out: Path, oid: str, network: bool) -> list | None:
    """The entries of TNS for the object today (Fink's resolver): name, type, redshift. The type that Fink
    wrote on an alert is the one known when the alert came; a classification made later is only here."""
    p = out / "tns" / f"{oid}.json"
    if p.exists():
        return json.loads(p.read_text())
    if not network:
        return None
    try:
        rows = _post(_fink().session, "/api/v1/resolver", {"resolver": "tns", "name": oid, "reverse": True}, tries=3)
    except Exception:
        return None                                      # not kept: asked again at the next run
    rec = [{"name": r.get("d:fullname"), "type": r.get("d:type"), "redshift": r.get("d:redshift")} for r in rows]
    p.write_text(json.dumps(rec))
    return rec


def _tns_now(rec: dict, out: Path, oid: str, network: bool, first: dict, lazy: bool):
    """TNS today: for every object, or with ``lazy`` for those that pass or have a fast evolution."""
    t = get_tns(out, oid, network and (not lazy or bool(first["fast"] or first["any"])))
    rec["tns_now"] = None if t is None else sorted({x["type"] for x in t if str(x["type"]).lower() not in ("nan", "none", "")})
    rec["tns_name"] = None if not t else sorted(x["name"] for x in t if x.get("name"))[-1]


# --- the test --------------------------------------------------------------------------------------------

def replay(kn: OpticalTransient, epochs: list[tuple[float, float | None]], d_mpc):
    """The test at each detection epoch ``(mjd, score)``, with what was known then. Returns the first epoch
    that passes for each kind of evidence, and for the conditions of the light curve taken apart:
    ``fast`` (two epochs and a significant fading or reddening, whatever the distance)."""
    first = {"any": None, "score": None, "light curve": None, "fast": None}
    two = False
    t0 = epochs[0][0]
    for mjd, score in epochs:
        part = OpticalTransient(kn.name, kn.ra, kn.dec, photometry=[p for p in kn.photometry if p.mjd <= mjd + 1e-6],
                                kn_score=score, redshift=kn.redshift, distance=kn.distance)
        ev = kilonova_evidence(part, d_mpc)
        two = two or ev.n_epochs >= 2
        for kind in ("score", "light curve"):
            if first[kind] is None and any(kind in b for b in ev.by):
                first[kind] = {"age_d": mjd - t0, "reasons": ev.reasons, "peak_abs_mag": ev.peak_abs_mag}
        if first["any"] is None and ev.confirmed:
            first["any"] = {"age_d": mjd - t0, "by": ev.by, "reasons": ev.reasons, "peak_abs_mag": ev.peak_abs_mag}
        fast = ev.n_epochs >= 2 and ((ev.max_decline_mag_per_day or 0.0) >= MIN_DECLINE
                                     or (ev.max_reddening_mag_per_day or 0.0) >= MIN_REDDENING)
        if first["fast"] is None and fast:
            first["fast"] = {"age_d": mjd - t0, "peak_abs_mag": ev.peak_abs_mag,
                             "decline": ev.max_decline_mag_per_day, "reddening": ev.max_reddening_mag_per_day}
    return first, two


def one(out: Path, oid: str, info: dict, host: bool, hosts_from: Path | None, network: bool = True,
        lazy: bool = False) -> dict:
    got = get_rows(out, oid, info, network)
    if got.get("error"):
        return {"object": oid, "error": got["error"]}
    rows = got["rows"]
    valid = sorted((r for r in rows if r.get("d:tag", "valid") == "valid"), key=lambda r: r["i:jd"])
    if not valid:
        return {"object": oid, "error": "no valid alert"}
    kn = OpticalTransient(oid, float(valid[0]["i:ra"]), float(valid[0]["i:dec"]), source=f"{got['source']} archive",
                          photometry=FinkConnector.parse_ztf_rows(rows))
    rec = {"object": oid, "source": got["source"], "ra": kn.ra, "dec": kn.dec, "n_detections": len(kn.detections),
           "n_limits": len(kn.upper_limits), "span_d": valid[-1]["i:jd"] - valid[0]["i:jd"],
           "tns": sorted({r["d:tns"] for r in valid if r.get("d:tns")}),
           "fink_classes": dict(collections.Counter(str(r.get("v:classification")) for r in valid)),
           "max_score": max((r.get("d:rf_kn_vs_nonkn") or 0.0) for r in valid),
           "mangrove_lum_dist": next((r["d:mangrove_lum_dist"] for r in valid
                                      if r.get("d:mangrove_lum_dist") not in (None, "None", "")), None)}
    epochs = [(float(r["i:jd"]) - 2400000.5, r.get("d:rf_kn_vs_nonkn")) for r in valid]
    if lazy and not (out / "hosts" / f"{oid}.json").exists():
        # the light curve cannot pass without a fast evolution: the host (minutes, where there is none)
        # is looked up only for the objects that have one, and for those that pass by the score
        first, two = replay(kn, epochs, None)
        if first["fast"] is None and first["any"] is None:
            rec.update(host_lookup="not asked (no fast evolution, no pass)", redshift=None, d_mpc=None, within_reach=False,
                       first_pass=first, two_epochs=two)
            _tns_now(rec, out, oid, network, first, lazy)
            return rec
    rec.update(get_host(out, kn, host and network, hosts_from))
    d = rec["d_mpc"]
    rec["within_reach"] = d is not None and d <= D_MAX_MPC
    rec["first_pass"], rec["two_epochs"] = replay(kn, epochs, d)
    _tns_now(rec, out, oid, network, rec["first_pass"], lazy)
    return rec


def cmd_run(out: Path, max_n: int | None, host: bool, workers: int, hosts_from: Path | None, network: bool,
            lazy: bool):
    objects = json.loads((out / "objects.json").read_text())
    for sub in ("objects", "rows", "hosts", "tns"):
        (out / sub).mkdir(exist_ok=True)
    ids = sorted(objects)[:max_n]
    lock, n = threading.Lock(), [0]

    def work(oid):
        try:
            rec = one(out, oid, objects[oid], host, hosts_from, network, lazy)
        except Exception as e:
            rec = {"object": oid, "error": f"{type(e).__name__}: {e}"[:300]}
        rec["year"], rec["list_class"] = objects[oid]["year"], objects[oid].get("list_class", KN_CLASS)
        (out / "objects" / f"{oid}.json").write_text(json.dumps(rec, indent=1, default=float))
        fp = (rec.get("first_pass") or {}).get("any")
        with lock:
            n[0] += 1
            print(f"{n[0]}/{len(ids)} {oid}: " + (rec.get("error") or
                  f"{rec['source']}, {rec['n_detections']} detections, d = {rec['d_mpc']}, "
                  f"{'PASS by ' + ', '.join(fp['by']) if fp else 'held'}"
                  f"{', light curve passes' if rec['first_pass']['light curve'] else ''}, "
                  f"TNS {rec.get('tns_now') or rec['tns'] or '-'}"),
                  flush=True)

    with ThreadPoolExecutor(max(1, workers)) as ex:
        list(ex.map(work, ids))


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
            first, two = replay(kn, [(p.mjd, None) for p in dets], d) if dets else ({"any": None, "fast": None}, False)
            res.append({"set": run.name, "name": kn.name, "d_mpc": d, "n_detections": len(dets),
                        "span_d": dets[-1].mjd - dets[0].mjd if dets else None, "first_pass": first["any"],
                        "fast": first["fast"], "two_epochs": two, "final": kilonova_evidence(kn, d).reasons})
    out.mkdir(parents=True, exist_ok=True)
    (out / "sims.json").write_text(json.dumps(res, indent=1, default=float))
    for s in sorted({r["set"] for r in res}):
        rs = [r for r in res if r["set"] == s]
        ok = [r for r in rs if r["first_pass"]]
        print(f"{s}: {len(ok)}/{len(rs)} pass" + (f", median age at the pass "
              f"{np.median([r['first_pass']['age_d'] for r in ok]):.2f} d" if ok else ""))


# --- the report ------------------------------------------------------------------------------------------

def _types(rs) -> str:
    c = collections.Counter(", ".join(r["tns"]) or "not classified in TNS" for r in rs)
    return ", ".join(f"{k} {v}" for k, v in c.most_common()) or "-"


def _funnel(rs, fast, d, m, ok, reach) -> list:
    """Counts of the conditions of the light-curve test, each from accessors of a record."""
    both = [r for r in rs if fast(r) and d(r) is not None]
    bright = sum(1 for r in both if m(r) is not None and m(r) < M_RANGE[0])
    faint = sum(1 for r in both if m(r) is not None and m(r) > M_RANGE[1])
    return [len(rs), sum(1 for r in rs if r.get("two_epochs")), sum(1 for r in rs if fast(r)),
            sum(1 for r in rs if d(r) is not None), len(both), f"{bright} / {faint}", sum(1 for r in rs if ok(r)),
            sum(1 for r in rs if ok(r) and reach(r))]


FUNNEL = ("Objects", "Two epochs", "Fast evolution", "With a distance", "Fast, with a distance",
          "of which too bright / too faint at that epoch", "Pass: light curve", "Pass and within 500 Mpc")


def cmd_report(out: Path, title: str | None, days: float | None, no_rate: bool):
    recs = [json.loads(p.read_text()) for p in sorted((out / "objects").glob("*.json"))]
    bad = [r for r in recs if r.get("error")]
    recs = [r for r in recs if not r.get("error")]
    for r in recs:                                  # Fink writes "nan" where it found no TNS type
        r["tns"] = sorted({x for x in r["tns"] if str(x).lower() not in ("nan", "none", "")} | set(r.get("tns_now") or []))
    years = sorted({r["year"] for r in recs})
    classes = sorted({r.get("list_class", KN_CLASS) for r in recs})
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
    span = days / 365.25 if days else (max(years) - min(years) + 1) if years else 1
    over = f"{days:g} days of alerts" if days else f"{span} years"

    def rate(n):            # none for a random subset of a class, which has no period
        return "" if no_rate else f", {n / span:.1f} per year ({n / span / 12:.2f} per month) from {over}"
    src = collections.Counter(r.get("source", "Fink") for r in recs)
    text = [f"# {title or 'Kilonova test on the Fink ZTF archive (block D)'}", "",
            f"{len(recs)} objects of class " + ", ".join(f"'{c}'" for c in classes) + f" in Fink, {min(years)} to {max(years)}"
            + (f" ({', '.join(f'{v} read from {k}' for k, v in src.most_common())})" if len(src) > 1 else "")
            + (f"; {len(bad)} not read" if bad else "") + ".", "", *lines, "",
            f"Pass the test and lie within reach: {len(passers)} objects{rate(len(passers))}.", "",
            "What they are (TNS type: the one Fink wrote on an alert, or the one in TNS today):", ""]
    tns = collections.Counter(", ".join(r["tns"]) or "not classified in TNS" for r in passers)
    text += [f"- {k}: {v}" for k, v in tns.most_common()]
    ages = [r["first_pass"]["any"]["age_d"] for r in passers]
    if ages:
        text += ["", f"Age at the pass, from the first detection: median {np.median(ages):.2f} d "
                     f"(10-90 %: {np.percentile(ages, 10):.2f}-{np.percentile(ages, 90):.2f} d)."]
    hl = collections.Counter((r.get("host_lookup") or "not asked").split(" (")[0] for r in recs)
    text += ["", "Host lookup: " + ", ".join(f"{k} {v}" for k, v in hl.most_common()) + "."]

    # the light curve alone, its conditions one by one
    fast = lambda r: r["first_pass"]["fast"] is not None                                # noqa: E731
    m = lambda r: (r["first_pass"]["fast"] or {}).get("peak_abs_mag")                   # noqa: E731
    ok = lambda r: r["first_pass"]["light curve"] is not None                           # noqa: E731
    groups = [("All", recs)] + ([(c, [r for r in recs if r.get("list_class", KN_CLASS) == c]) for c in classes]
                                if len(classes) > 1 else [])
    text += ["", "## The light curve alone (the test without the classifier score)", "",
             f"Fast evolution: two detection epochs and a fading of {MIN_DECLINE} mag/d or a reddening of "
             f"{MIN_REDDENING} mag/d, significant, in the first days; pass: also a distance and a peak absolute "
             f"magnitude in {list(M_RANGE)} at the same epoch.", "",
             "| | " + " | ".join(g for g, _ in groups) + " |", "|---|" + "---|" * len(groups)]
    cols = [_funnel(rs, fast, lambda r: r["d_mpc"], m, ok, lambda r: r["within_reach"]) for _, rs in groups]
    text += [f"| {name} | " + " | ".join(str(c[i]) for c in cols) + " |" for i, name in enumerate(FUNNEL)]
    if any("no fast evolution" in (r.get("host_lookup") or "") for r in recs):
        text += ["", "The host was looked up only for the objects with a fast evolution or that pass by the score: "
                     "'with a distance' and 'within 500 Mpc' count those only, here and in the table by year."]
    lc = [r for r in recs if ok(r)]
    lc_reach = [r for r in lc if r["within_reach"]]
    text += ["", f"Pass by the light curve and lie within reach: {len(lc_reach)} objects{rate(len(lc_reach))}.",
             f"- TNS types of the {len(lc)} that pass by the light curve: {_types(lc)}.",
             f"- TNS types of the {sum(1 for r in recs if fast(r))} with a fast evolution: "
             f"{_types([r for r in recs if fast(r)])}.",
             f"- TNS types of all {len(recs)}: {_types(recs)}."]
    if lc:
        a = [r["first_pass"]["light curve"]["age_d"] for r in lc]
        text += [f"- Age at the pass by the light curve: median {np.median(a):.2f} d ({min(a):.2f} to {max(a):.2f})."]
        text += ["", "| Object | Year | Distance (Mpc) | Age at the pass (d) | TNS | Why |", "|---|---|---|---|---|---|"]
        text += [f"| {r['object']} | {r['year']} | {r['d_mpc']:.0f} | {r['first_pass']['light curve']['age_d']:.2f} | "
                 f"{', '.join(r['tns']) or '-'} | {r['first_pass']['light curve']['reasons'][-1]} |" for r in lc]
    if (out / "sims.json").exists():
        sims = json.loads((out / "sims.json").read_text())
        sets = sorted({r["set"] for r in sims})
        text += ["", "## Simulated kilonovae through the same test (light curve only)", "",
                 "| Set | Pass | Median age at the pass |", "|---|---|---|"]
        for s in sets:
            rs = [r for r in sims if r["set"] == s]
            okk = [r["first_pass"]["age_d"] for r in rs if r["first_pass"]]
            text.append(f"| {s} | {len(okk)}/{len(rs)} | {np.median(okk):.2f} d |" if okk else f"| {s} | 0/{len(rs)} | - |")
        if sims and "fast" in sims[0]:
            sg = [("All", sims)] + [(s, [r for r in sims if r["set"] == s]) for s in sets]
            cols = [_funnel(rs, lambda r: r["fast"] is not None, lambda r: r["d_mpc"],
                            lambda r: (r["fast"] or {}).get("peak_abs_mag"), lambda r: r["first_pass"] is not None,
                            lambda r: r["d_mpc"] is not None and r["d_mpc"] <= D_MAX_MPC) for _, rs in sg]
            text += ["", "| | " + " | ".join(g for g, _ in sg) + " |", "|---|" + "---|" * len(sg)]
            text += [f"| {name} | " + " | ".join(str(c[i]) for c in cols) + " |" for i, name in enumerate(FUNNEL)]
    (out / "report.md").write_text("\n".join(text) + "\n")
    (out / "passers.json").write_text(json.dumps(passers, indent=1, default=float))
    (out / "passers_light_curve.json").write_text(json.dumps(lc, indent=1, default=float))
    print("\n".join(text))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["list", "run", "sims", "report"])
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--first-year", type=int, default=2020)
    ap.add_argument("--classes", nargs="*", default=[KN_CLASS], help="Fink classes to list")
    ap.add_argument("--start", help="list: first day (YYYY-MM-DD), in place of every half-year since --first-year")
    ap.add_argument("--stop", help="list: last day")
    ap.add_argument("--max-per-class", type=int, default=None, help="list: a random subset of that size per class")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--new-only", action="store_true",
                    help="list: only the objects first seen in the year of the alert (ZTF name of that year); "
                         "the others have detections years before, and the test starts at the first one")
    ap.add_argument("--max", type=int, default=None)
    ap.add_argument("--no-host", action="store_true")
    ap.add_argument("--workers", type=int, default=1, help="run: objects treated at the same time")
    ap.add_argument("--hosts-from", type=Path, default=None, help="run: directory of an earlier run, for its hosts")
    ap.add_argument("--offline", action="store_true", help="run: replay from what is stored, no download")
    ap.add_argument("--lazy-host", action="store_true",
                    help="run: look the host up only for the objects with a fast evolution or that pass by the "
                         "score (the others cannot pass); for large samples")
    ap.add_argument("--runs", type=Path, nargs="*", default=[])
    ap.add_argument("--title", default=None)
    ap.add_argument("--days", type=float, default=None,
                    help="report: length of the period listed, for the rates (default: the whole years listed)")
    ap.add_argument("--no-rate", action="store_true", help="report: no rate (a random subset of a class)")
    a = ap.parse_args()
    if a.cmd == "list":
        cmd_list(a.out, a.first_year, a.classes, a.start, a.stop, a.max_per_class, a.seed, a.new_only)
    elif a.cmd == "run":
        cmd_run(a.out, a.max, not a.no_host, a.workers, a.hosts_from, not a.offline, a.lazy_host)
    elif a.cmd == "sims":
        cmd_sims(a.out, a.runs)
    else:
        cmd_report(a.out, a.title, a.days, a.no_rate)


if __name__ == "__main__":
    main()
