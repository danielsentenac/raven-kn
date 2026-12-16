"""Ask the BHTOM community to follow an optical transient, and read back what it observed.

BHTOM (Black Hole Target and Observation Manager, https://bhtom.space) is a
network of telescopes that share a list of targets, each with an importance
and a cadence, and a service that calibrates what they observe. Interface
read on 2026-12-15 in its documentation (``Documentation/DocumentationAPI.md``
of ``BHTOM-Team/bhtom2``); it has not been tried against the live service.

* **Send** (:func:`send`): the optical transient of a candidate becomes a
  BHTOM target (``POST /targets/createTarget/``: name, position, discovery
  date, importance, cadence, a description). BHTOM is asked first for a
  target at that position (``/targets/getTargetList/``, cone search): one
  already there is adopted, not created twice. A transient is sent once.
* **Read back** (:func:`refresh`): the photometry BHTOM has for the target
  (``/targets/download-photometry/``: MJD, magnitude, error, facility, filter,
  observer). It is kept beside the transient as *reported* photometry;
  nothing enters the transient until a person accepts it (:func:`accept`,
  survey ``BHTOM <facility>``), as for the magnitudes read in GCN Circulars.

Who sends. A person who has a BHTOM account, with their own token: from the
logbook application (``POST /api/optical/<name>/bhtom`` of the service, the
token in the header ``X-BHTOM-Token``; it is used for that call, never kept
or logged, and the target is created under their account) or with
``raven-kn bhtom send`` (``BHTOM_TOKEN`` of whoever runs it). A reading token
of the service alone sends nothing. Or the service itself, with the token of
the machine, when ``RAVEN_KN_BHTOM_AUTO=1``: at each look at the
candidates (:class:`raven_kn.subscribe.CandidateWatch`) it sends the optical
transient of every follow-up that *became* a candidate since the automatic
sending was switched on. The candidates already there at that moment are
only recorded (``<store>/bhtom/auto.json``): they are sent by hand if wanted.

What is sent is public to the BHTOM community: the name, the position, the
date of the first detection, and the reasons that make the follow-up a
candidate *as the public sees them* (never those of the LVK scope).

Settings of the machine, never written in the store or in the journal:
``BHTOM_TOKEN`` (personal token of a BHTOM account, used for the automatic
sending and for reading back; without it neither is done), ``BHTOM_URL`` (default :data:`URL`),
``RAVEN_KN_BHTOM_AUTO`` (``1``: automatic sending),
``RAVEN_KN_BHTOM_IMPORTANCE`` and ``RAVEN_KN_BHTOM_CADENCE`` (defaults
:data:`IMPORTANCE`, :data:`CADENCE`).

Records: ``<store>/bhtom/<name>.json``. BHTOM asks that its data be
acknowledged and that its team be contacted before they are used in a
publication (https://about.bhtom.space).
"""

from __future__ import annotations

import json
import logging
import os
import re
from datetime import datetime, timedelta, timezone
from pathlib import Path
from typing import Any, Optional

from .journal import _safe, _write_atomic, iso, journal_of, parse_iso, utcnow

log = logging.getLogger("raven_kn.bhtom")

URL = "https://bh-tom2.astrouw.edu.pl"
IMPORTANCE = 9.0                 # of 10
CADENCE = 1.0                    # as BHTOM counts it (days in its pages; not checked on the live service)
CLASSIFICATION = "Unknown"       # BHTOM has no kilonova class: it is said in the description
RADIUS_ARCSEC = 3.0              # a BHTOM target nearer than this is the same object
REFRESH_H = 6.0
TIMEOUT_S = 30.0
ACKNOWLEDGEMENT = ("The data was obtained via BHTOM (https://bhtom.space), which has received funding from the "
                   "European Union's Horizon 2020 research and innovation program under grant agreement "
                   "No. 101004719 (OPTICON-RadioNet Pilot).")


def configured() -> bool:
    return bool(os.environ.get("BHTOM_TOKEN"))


def automatic() -> bool:
    return configured() and os.environ.get("RAVEN_KN_BHTOM_AUTO", "0") == "1"


def _number(var: str, default: float) -> float:
    try:
        return float(os.environ.get(var) or default)
    except ValueError:
        return default


def _reason(e: Exception) -> str:
    """Why a call failed, without the address asked (long, and it could carry a token)."""
    return re.split(r" for url| with url|: /|\(Caused by", f"{type(e).__name__}: {e}")[0][:200]


class BHTOMConnector:
    """The three calls used. ``session``: anything with ``post`` like ``requests``."""

    def __init__(self, token: Optional[str] = None, url: Optional[str] = None, session: Any = None,
                 timeout: float = TIMEOUT_S):
        self.token = token if token is not None else os.environ.get("BHTOM_TOKEN", "")
        self.url = (url or os.environ.get("BHTOM_URL") or URL).rstrip("/")
        self.session, self.timeout = session, timeout

    def _post(self, path: str, body: dict) -> Any:
        if not self.token:
            raise RuntimeError("no BHTOM token (BHTOM_TOKEN)")
        if self.session is None:
            import requests
            self.session = requests.Session()
        r = self.session.post(f"{self.url}{path}", json=body, timeout=self.timeout,
                              headers={"Authorization": f"Token {self.token}", "Content-Type": "application/json"})
        if r.status_code >= 400:
            raise RuntimeError(f"BHTOM answered {r.status_code}: {' '.join(str(r.text).split())[:160]}")
        return r

    def find(self, ra: float, dec: float, radius_arcsec: float = RADIUS_ARCSEC) -> Optional[str]:
        """Name of a BHTOM target within the radius, else None."""
        r = self._post("/targets/getTargetList/",
                       {"coneSearchRaDecRadius": f"{ra:.6f},{dec:.6f},{radius_arcsec / 3600.0:.6f}"})
        d = r.json()
        rows = d.get("data") or d.get("results") or d.get("targets") or [] if isinstance(d, dict) else d
        for t in rows if isinstance(rows, list) else []:
            if isinstance(t, dict) and t.get("name"):
                return str(t["name"])
        return None

    def create(self, name: str, ra: float, dec: float, discovery: Optional[str], description: str,
               importance: float, cadence: float) -> None:
        body = {"name": name, "ra": ra, "dec": dec, "epoch": 2000.0, "classification": CLASSIFICATION,
                "importance": importance, "cadence": cadence, "description": description}
        if discovery:
            body["discovery_date"] = discovery
        self._post("/targets/createTarget/", body)

    def photometry(self, name: str) -> list[dict]:
        """The points BHTOM has for a target, oldest first."""
        return parse_photometry(self._post("/targets/download-photometry/", {"name": name}).text)


def parse_photometry(text: str) -> list[dict]:
    """``MJD;Magnitude;Error;Facility;Filter;Observer`` lines. A line that is
    not a measurement (header, message) is left out."""
    out = []
    for ln in str(text).splitlines():
        f = [x.strip() for x in ln.split(";")]
        if len(f) < 5:
            continue
        try:
            mjd, mag = float(f[0]), float(f[1])
        except ValueError:
            continue
        try:
            err: Optional[float] = float(f[2])
        except ValueError:
            err = None
        if not (30000 < mjd < 90000 and -5 < mag < 35):
            continue
        out.append({"mjd": mjd, "time": iso(datetime(1858, 11, 17, tzinfo=timezone.utc) + timedelta(days=mjd)),
                    "mag": mag, "mag_err": err if err is not None and 0 <= err < 5 else None,
                    "facility": f[3], "filter": f[4], "band": band_of(f[4]),
                    "observer": f[5] if len(f) > 5 else ""})
    return sorted(out, key=lambda p: p["mjd"])


def band_of(flt: str) -> str:
    """Band of the pipeline for a BHTOM filter (``GaiaSP/g``, ``SDSS/r``,
    ``g(ZTF)``, ``V``): the last letter that names a band."""
    from .circulars import pipeline_band
    core = re.sub(r"\(.*?\)", "", flt).strip()
    core = re.split(r"[/._ ]", core)[-1] if core else flt
    return pipeline_band(core or flt)


# --------------------------------------------------------------------------
# Records
# --------------------------------------------------------------------------

def _path(root: str | Path, name: str) -> Path:
    return Path(root) / "bhtom" / f"{_safe(name)}.json"


def stored(root: str | Path, name: str) -> Optional[dict]:
    try:
        return json.loads(_path(root, name).read_text())
    except (OSError, ValueError):
        return None


def _keep(root: str | Path, rec: dict) -> dict:
    p = _path(root, rec["optical"])
    p.parent.mkdir(parents=True, exist_ok=True)
    _write_atomic(p, json.dumps(rec, indent=1))
    return rec


def _transient(store: Any, name: str) -> dict:
    """The optical transient as a dictionary, from a reading or a writing store."""
    if hasattr(store, "optical"):
        d = store.optical(name)
    else:
        d = next((t.to_dict() for t in store.transients() if t.name == name), None)
    if not d:
        raise ValueError(f"no optical transient {name} in the store")
    return d


def describe(name: str, reasons: Optional[list[str]] = None) -> str:
    text = "Kilonova candidate followed by RAVEN-KN (gravitational-wave search triggered by an EM counterpart)."
    if reasons:
        text += " " + "; ".join(reasons) + "."
    return text[:500]


def send(store: Any, name: str, by: str = "person", reasons: Optional[list[str]] = None,
         connector: Optional[BHTOMConnector] = None, journal: Any = None) -> dict:
    """Make the optical transient ``name`` a BHTOM target, once. Returns its
    record: ``status`` ``created`` (a new target), ``adopted`` (BHTOM had one
    at the position: ``target`` is its name there) or ``error`` (with
    ``note``; it can be sent again). Raises ValueError for a transient that is
    not in the store, RuntimeError without a token."""
    old = stored(store.root, name)
    if old and old.get("status") in ("created", "adopted"):
        return old
    kn = _transient(store, name)
    con = connector or BHTOMConnector()
    if not con.token:
        raise RuntimeError("no BHTOM token (BHTOM_TOKEN)")
    det = sorted(p["mjd"] for p in kn.get("photometry") or [] if not p.get("upper_limit"))
    discovery = iso(datetime(1858, 11, 17, tzinfo=timezone.utc) + timedelta(days=det[0])) if det else None
    rec = {"optical": name, "target": name, "ra": kn["ra"], "dec": kn["dec"], "by": by, "time": iso(utcnow()),
           "importance": _number("RAVEN_KN_BHTOM_IMPORTANCE", IMPORTANCE),
           "cadence": _number("RAVEN_KN_BHTOM_CADENCE", CADENCE),
           "description": describe(name, reasons), "discovery_date": discovery,
           "url": f"{con.url}/targets/{name}/", "photometry": (old or {}).get("photometry") or []}
    try:
        there = con.find(kn["ra"], kn["dec"])
        if there:
            rec.update(status="adopted", target=there, url=f"{con.url}/targets/{there}/")
        else:
            con.create(name, kn["ra"], kn["dec"], discovery, rec["description"], rec["importance"], rec["cadence"])
            rec["status"] = "created"
    except Exception as e:
        log.warning("%s: not sent to BHTOM (%s)", name, type(e).__name__)
        rec.update(status="error", note=_reason(e))
    _keep(store.root, rec)
    jr = journal or journal_of(store)
    if rec["status"] == "error":
        jr.log("bhtom", f"{name}: not sent to BHTOM ({rec['note']})", level="warning",
                              optical=name, status="error", by=by)
    else:
        what = "sent to BHTOM" if rec["status"] == "created" else f"already a BHTOM target ({rec['target']})"
        jr.log("bhtom", f"{name}: {what}, importance {rec['importance']:g}, "
                              f"cadence {rec['cadence']:g} ({by})", optical=name, status=rec["status"],
                              by=by, target=rec["target"])
    return rec


def refresh(root: str | Path, name: str, max_age_h: Optional[float] = None,
            connector: Optional[BHTOMConnector] = None) -> Optional[dict]:
    """Read the photometry BHTOM has for a transient that was sent. With
    ``max_age_h``, nothing is asked if it was read less than that ago. A call
    that fails keeps the points already read and writes ``photometry_note``."""
    rec = stored(root, name)
    if not rec or rec.get("status") not in ("created", "adopted"):
        return rec
    if max_age_h is not None and rec.get("photometry_time"):
        if (utcnow() - parse_iso(rec["photometry_time"])).total_seconds() / 3600 < max_age_h:
            return rec
    try:
        rec["photometry"] = (connector or BHTOMConnector()).photometry(rec["target"])
        rec.pop("photometry_note", None)
    except Exception as e:
        log.warning("%s: BHTOM photometry not read (%s)", name, type(e).__name__)
        rec["photometry_note"] = _reason(e)
    rec["photometry_time"] = iso(utcnow())
    return _keep(root, rec)


def refresh_all(root: str | Path, max_age_h: float = REFRESH_H) -> int:
    """Read back every target sent, each at most every ``max_age_h`` hours.
    Returns the number asked. Never raises."""
    if not configured():
        return 0
    n = 0
    for p in sorted((Path(root) / "bhtom").glob("*.json")):
        if p.name == "auto.json":
            continue
        try:
            rec = json.loads(p.read_text())
            before = rec.get("photometry_time")
            after = refresh(root, rec["optical"], max_age_h)
            n += bool(after and after.get("photometry_time") != before)
        except Exception:
            log.exception("%s: BHTOM record not refreshed", p.name)
    return n


def reported(root: str | Path, kn: Any) -> list[dict]:
    """The BHTOM points of a transient, each with ``index`` and ``accepted``
    (already copied into the transient). ``kn``: the transient or its dictionary."""
    d = kn if isinstance(kn, dict) else kn.to_dict()
    rec = stored(root, d["name"]) or {}
    have = {(p.get("survey"), p.get("band"), round(float(p["mjd"]), 5)) for p in d.get("photometry") or []}
    return [{**pt, "index": i, "accepted": (f"BHTOM {pt['facility']}", pt["band"], round(pt["mjd"], 5)) in have}
            for i, pt in enumerate(rec.get("photometry") or [])]


def accept(store: Any, name: str) -> list[dict]:
    """Copy the BHTOM points into the photometry of the transient (survey
    ``BHTOM <facility>``) and assess it again. Returns the points added.
    Needs a writing store (:class:`raven_kn.listener.AlertStore`)."""
    from .circulars import assess_transient
    from .connection import PhotometryPoint
    from .listener import add_optical
    kn = next((t for t in store.transients() if t.name == name), None)
    if kn is None:
        raise ValueError(f"no optical transient {name} in the store")
    added = [pt for pt in reported(store.root, kn) if not pt["accepted"]]
    for pt in added:
        kn.photometry.append(PhotometryPoint(mjd=pt["mjd"], band=pt["band"], mag=pt["mag"], mag_err=pt["mag_err"],
                                             upper_limit=False, survey=f"BHTOM {pt['facility']}"))
    if added:
        add_optical(kn, store)
        assess_transient(kn, store)
        journal_of(store).log("bhtom", f"{name}: {len(added)} BHTOM point{'s' if len(added) > 1 else ''} "
                              "accepted into its photometry", optical=name, points=len(added))
    return added


# --------------------------------------------------------------------------
# Automatic sending
# --------------------------------------------------------------------------

def auto_send(store: Any, followups: list[dict], connector: Optional[BHTOMConnector] = None,
              journal: Any = None) -> list[dict]:
    """Send the optical transient of every follow-up that became a candidate
    since the automatic sending was switched on. ``followups``: those of the
    public scope. The candidates there at the first call are recorded and not
    sent. Returns the records of what was sent now. Never raises."""
    if not automatic() and connector is None:
        return []
    out = []
    try:
        p = Path(store.root) / "bhtom" / "auto.json"
        try:
            state = json.loads(p.read_text())
            known, first = set(state["candidates"]), False
        except (OSError, ValueError, KeyError, TypeError):
            state, known, first = {"since": iso(utcnow())}, set(), True
        for f in followups:
            if not (f.get("candidate") and f.get("optical")) or f["id"] in known:
                continue
            if not first:
                rec = send(store, f["optical"], by="automatic", reasons=list(f.get("reasons") or []),
                           connector=connector, journal=journal)
                if rec.get("status") == "error":
                    continue                          # not recorded: tried again at the next look
                out.append(rec)
            known.add(f["id"])
        if first or known != set(state.get("candidates") or []):
            p.parent.mkdir(parents=True, exist_ok=True)
            _write_atomic(p, json.dumps({**state, "candidates": sorted(known)}))
    except Exception:
        log.exception("automatic sending to BHTOM failed")
    return out
