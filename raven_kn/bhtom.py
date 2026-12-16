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
* **Look** (:func:`look`): BHTOM may already follow the object, asked by
  somebody else. For every optical transient of the store the service
  asks BHTOM, every 6 hours, for a target at its position; one found is
  adopted without anything being sent, and read back like the others.
* **Read back** (:func:`refresh`): the photometry BHTOM has for the target
  (``/targets/download-photometry/``: MJD, magnitude, error, facility, filter,
  observer). BHTOM also returns what the survey archives hold at the
  position, years back (ATLAS, GALEX, WISE): points earlier than 3 days
  before the first detection are marked ``archival`` and never accepted.
  It is kept beside the transient as *reported* photometry;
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
date of the first detection, and a message to the observers
(:func:`message`): what the pipeline knows about the transient (its
photometry, the alerts it is linked to *as the public sees them*, never
those of the LVK scope, its distance, where the kilonova test stands) and
what is missing to decide, which is what an observation would bring.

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
from urllib.parse import quote

from .journal import _safe, _write_atomic, iso, journal_of, parse_iso, utcnow
from .treatment.kilonova_evidence import FADE_D

log = logging.getLogger("raven_kn.bhtom")

URL = "https://bh-tom2.astrouw.edu.pl"
IMPORTANCE = 8.0                 # of 10; 10 with a GW alert (advise)
CADENCE = 1.0                    # as BHTOM counts it (days in its pages; not checked on the live service)
CLASSIFICATION = "Unknown"       # BHTOM has no kilonova class: it is said in the description
RADIUS_ARCSEC = 3.0              # a BHTOM target nearer than this is the same object
REFRESH_H = 6.0
ARCHIVE_D = 3.0                 # BHTOM points earlier than this before the first detection: survey archives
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
    """Band of the pipeline for a BHTOM filter. BHTOM writes ``Survey(band)``
    (``ATLAS(o)``, ``GaiaSP(g)``, ``WISE(W1)``): the band is what the brackets
    hold; ATLAS cyan and orange are ``atlasc`` and ``atlaso``, the letters of
    :func:`raven_kn.circulars.pipeline_band` their pipeline names, and
    anything else is kept as BHTOM writes it."""
    from .circulars import pipeline_band
    m = re.match(r"\s*([^()]*)\(([^()]+)\)\s*$", flt)
    survey, band = (m.group(1).strip(), m.group(2).strip()) if m else ("", flt.strip())
    if survey.upper() == "ATLAS" and band in ("c", "o"):
        return f"atlas{band}"
    known = pipeline_band(band)
    return known if known != band or len(band) <= 2 and band.isalpha() else flt.strip()


# --------------------------------------------------------------------------
# Whether to send: the advice shown beside the button
# --------------------------------------------------------------------------

MAX_MAG = 20.5                   # fainter than this at its last detection: out of reach of most BHTOM telescopes
MAX_AGE_D = FADE_D               # days since the first alert: a kilonova has faded (the window of the follow-ups)
MAX_SKY_FRACTION = 0.01          # a link by position and time means something below this part of the sky
MIN_RATE = 0.3                   # mag/day of fading or reddening: a first sign, before the test is passed


def advise(kn: dict, decision: Optional[dict], followup: Optional[dict], now: Optional[datetime] = None) -> dict:
    """Whether the optical transient ``kn`` (its dictionary) is worth sending
    to BHTOM. Advice only: a person may send whatever the answer.

    Send when all hold: (1) bright enough at its last detection
    (:data:`MAX_MAG`); (2) recent (:data:`MAX_AGE_D`); (3) not classified as
    something else than a kilonova; (4) not beyond the reach of a GW search;
    (5) a reason to care: a GW alert likely to involve a neutron star in its
    follow-up, a GRB or a neutrino attached by a rule that holds less than
    :data:`MAX_SKY_FRACTION` of the sky, a GRB redshift within reach, the
    kilonova test passed, or a first sign of it (fading or reddening of
    :data:`MIN_RATE` mag/day). ``followup``: that of the public scope.

    Returns ``{"send", "summary", "checks": [{"key", "label", "ok",
    "detail"}], "importance", "cadence"}``; the importance is 10 and the
    cadence a quarter of the default with a GW alert."""
    now = now or utcnow()
    checks = []

    def add(key, label, ok, detail):
        checks.append({"key": key, "label": label, "ok": bool(ok), "detail": detail})
    det = sorted((p for p in kn.get("photometry") or [] if not p.get("upper_limit")), key=lambda p: p["mjd"])
    if det:
        last = det[-1]
        age = (now - (datetime(1858, 11, 17, tzinfo=timezone.utc) + timedelta(days=float(last["mjd"])))).total_seconds() / 86400
        add("bright", "Bright enough", last["mag"] <= MAX_MAG,
            f"{last['mag']:.1f} at its last detection (limit {MAX_MAG:g})")
    else:
        add("bright", "Bright enough", False, "no detection")
    # recent: counted from the first alert of its follow-up (the merger, at best), as the
    # window of the follow-ups; from its first detection when it has no earlier alert
    start, what = None, ""
    if det:
        start = datetime(1858, 11, 17, tzinfo=timezone.utc) + timedelta(days=float(det[0]["mjd"]))
        what = "its first detection"
    try:
        alert = parse_iso(followup["time"]) if followup and followup.get("time") else None
    except (TypeError, ValueError):
        alert = None
    if alert and (start is None or alert < start):
        start = alert
        what = f"the first alert of its follow-up ({followup.get('origin_name') or followup.get('origin') or 'alert'})"
    if start:
        age = (now - start).total_seconds() / 86400
        add("recent", "Recent", age <= MAX_AGE_D, f"{age:.1f} days since {what} (limit {MAX_AGE_D:g})")
    else:
        add("recent", "Recent", False, "no detection")
    cls = (kn.get("classification") or "").strip()
    add("class", "Not classified as something else", not cls or "kilonova" in cls.lower(),
        f"classified {cls}" if cls else "no spectroscopic classification")
    f = followup or {}
    worth = ((decision or {}).get("detectability") or {}).get("worth_search")
    # without a distance the decision assumes one, and says out of reach: that is not a measurement
    di = (decision or {}).get("distance_inclination") or {}
    measured = bool(di.get("distance_informed")) or bool(kn.get("redshift")) or bool(kn.get("distance"))
    far = bool(f.get("too_far")) or (worth is False and measured)
    add("reach", "Within reach of a GW search", not far,
        ("its burst is too far" if f.get("too_far") else "its distance puts it out of reach") if far
        else ("its distance puts it within reach" if worth and measured else "no distance says otherwise"))
    why, gw = [], False
    for m in f.get("members") or []:
        if m.get("type") == "gw" and not m.get("retracted"):
            cl, pr = m.get("classification") or {}, m.get("properties") or {}
            if float(cl.get("BNS") or 0) + float(cl.get("NSBH") or 0) >= 0.5 or float(pr.get("HasRemnant") or 0) >= 0.5:
                gw = True
                why.append(f"GW alert {m.get('name')} likely to involve a neutron star")
        for a in m.get("attached") or []:
            if a.get("sky_fraction") is not None and a["sky_fraction"] < MAX_SKY_FRACTION:
                why.append(f"attached to {a.get('to', 'an alert').replace(':', ' ')} by a rule that holds "
                           f"{41252.96 * a['sky_fraction']:.2g} deg2")
        gate = (m.get("circulars") or {}).get("distance")
        if m.get("type") == "grb" and gate and gate.get("within_reach"):
            why.append("its GRB has a redshift within reach")
    ev = (decision or {}).get("kilonova_evidence") or {}
    if ev.get("confirmed"):
        why.append("passes the kilonova test (" + ", ".join(ev.get("by") or []) + ")")
    else:
        for k, word in (("max_decline_mag_per_day", "fades"), ("max_reddening_mag_per_day", "reddens")):
            if ev.get(k) is not None and ev[k] >= MIN_RATE:
                why.append(f"{word} by {ev[k]:.2f} mag/day")
    add("reason", "A reason to follow it", bool(why),
        "; ".join(why) if why else "no GW alert likely to involve a neutron star, no close GRB or neutrino, "
                                   "no sign of a kilonova in its light curve")
    send = all(c["ok"] for c in checks)
    no = [c["label"].lower() for c in checks if not c["ok"]]
    cadence = _number("RAVEN_KN_BHTOM_CADENCE", CADENCE)
    return {"send": send, "checks": checks, "message": message(kn, decision, followup),
            "summary": "Worth sending: " + "; ".join(why) + "." if send else "Not advised: not " + ", not ".join(
                {"bright enough": "bright enough", "recent": "recent",
                 "not classified as something else": "unclassified",
                 "within reach of a gw search": "within reach", "a reason to follow it": "linked to anything"}[n]
                for n in no) + ".",
            "importance": 10.0 if gw else _number("RAVEN_KN_BHTOM_IMPORTANCE", IMPORTANCE),
            "cadence": cadence / 4 if gw else cadence}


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


MESSAGE_MAX = 1500               # characters of the description of a target


def _day(mjd: float) -> str:
    return (datetime(1858, 11, 17, tzinfo=timezone.utc) + timedelta(days=float(mjd))).strftime("%Y-%m-%d %H:%M UTC")


def message(kn: dict, decision: Optional[dict] = None, followup: Optional[dict] = None) -> str:
    """What the BHTOM observers read with the target (its description): what
    the pipeline knows about the transient, and what is missing to decide
    whether it is a kilonova, which is what an observation would bring.
    ``followup``: that of the public scope; nothing of the LVK scope is said."""
    ev = (decision or {}).get("kilonova_evidence") or {}
    di = (decision or {}).get("distance_inclination") or {}
    det = sorted((p for p in kn.get("photometry") or [] if not p.get("upper_limit")), key=lambda p: p["mjd"])
    known, missing = [], []
    if det:
        bands = sorted({str(p.get("band", "")).split("::")[-1] for p in det})
        first, last = det[0], det[-1]
        text = f"first detected {_day(first['mjd'])} at {first['mag']:.1f} ({str(first.get('band', '')).split('::')[-1]})"
        if len(det) > 1:
            text += (f", last {_day(last['mjd'])} at {last['mag']:.1f} ({str(last.get('band', '')).split('::')[-1]}), "
                     f"{len(det)} detections in {', '.join(bands)}")
        known.append(text)
    else:
        known.append("no photometry held by the pipeline, only the position")
    for r in (followup or {}).get("reasons") or []:
        known.append(r)
    d = di.get("luminosity_distance_mpc") or {}
    z = (kn.get("redshift") or {}).get("z")
    has_distance = bool(d and di.get("distance_informed", True)) or z is not None
    if d and di.get("distance_informed", True):
        known.append(f"distance {d['median']:.0f} Mpc ({d['lower']:.0f} to {d['upper']:.0f})"
                     + (f", z = {z:.4g}" if z is not None else ""))
    elif z is not None:
        known.append(f"z = {z:.4g}")
    cls = (kn.get("classification") or "").strip()
    if cls:
        known.append(f"classified {cls}")
    if ev.get("confirmed"):
        known.append("passes the kilonova test (" + ", ".join(ev.get("by") or []) + ")")
    else:
        for k, word in (("max_decline_mag_per_day", "fades"), ("max_reddening_mag_per_day", "reddens")):
            if ev.get(k) is not None:
                known.append(f"{word} by {ev[k]:.2f} mag/day")
        if ev.get("peak_abs_mag") is not None:
            known.append(f"peak absolute magnitude {ev['peak_abs_mag']:.1f}")
    # what an observation would bring
    if not det:
        missing.append("any detection with its magnitude")
    if len(det) < 2 or int(ev.get("n_epochs") or 0) < 2:
        missing.append("a second epoch at least 6 hours after the first, to measure the fading "
                       "(a kilonova fades by 0.3 mag/day or more in its first days)")
    elif ev.get("max_decline_mag_per_day") is None and not ev.get("confirmed"):
        missing.append("more epochs in one band, to measure the fading")
    if ev.get("max_reddening_mag_per_day") is None:
        missing.append("a blue and a red band at the same epoch (g and i, or r and z), repeated, to measure "
                       "the reddening")
    if not has_distance:
        missing.append("a host redshift: without a distance the absolute magnitude is unknown")
    if not cls:
        missing.append("a spectrum to classify it")
    if ev.get("confirmed"):
        missing.append("photometry in several bands until it has faded")
    text = (f"RAVEN-KN (gravitational-wave search triggered by an EM counterpart) asks for a follow-up of "
            f"{kn.get('name')}, a kilonova candidate. KNOWN: " + "; ".join(known) + ". MISSING: "
            + "; ".join(missing) + ".")
    return text if len(text) <= MESSAGE_MAX else text[:MESSAGE_MAX - 3] + "..."


def send(store: Any, name: str, by: str = "person", reasons: Optional[list[str]] = None,
         connector: Optional[BHTOMConnector] = None, journal: Any = None,
         importance: Optional[float] = None, cadence: Optional[float] = None,
         description: Optional[str] = None) -> dict:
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
           "importance": importance if importance is not None else _number("RAVEN_KN_BHTOM_IMPORTANCE", IMPORTANCE),
           "cadence": cadence if cadence is not None else _number("RAVEN_KN_BHTOM_CADENCE", CADENCE),
           "description": description or message(
               kn, store.decision(name) if hasattr(store, "decision") else None, {"reasons": reasons or []}),
           "discovery_date": discovery,
           "url": f"{con.url}/targets/{quote(name)}/", "photometry": (old or {}).get("photometry") or [],
           **({"looked": old["looked"]} if (old or {}).get("looked") else {})}
    try:
        there = con.find(kn["ra"], kn["dec"])
        if there:
            rec.update(status="adopted", target=there, url=f"{con.url}/targets/{quote(there)}/")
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


def look(store: Any, name: str, max_age_h: Optional[float] = None,
         connector: Optional[BHTOMConnector] = None, journal: Any = None) -> Optional[dict]:
    """Ask BHTOM whether it already follows something at the position of a
    transient that nobody sent from here. A target found is adopted
    (``status: "adopted"``, ``by: "found"``): its photometry is then read back
    like that of a target we created. None found: ``status: "none"`` with the
    time of the look, and it can still be sent. With ``max_age_h``, nothing is
    asked if BHTOM was asked less than that ago. A call that fails changes
    nothing."""
    rec = stored(store.root, name)
    if rec and rec.get("status") in ("created", "adopted"):
        return rec
    if rec and max_age_h is not None and rec.get("looked"):
        if (utcnow() - parse_iso(rec["looked"])).total_seconds() / 3600 < max_age_h:
            return rec
    kn = _transient(store, name)
    con = connector or BHTOMConnector()
    try:
        there = con.find(kn["ra"], kn["dec"])
    except Exception as e:
        log.warning("%s: BHTOM not asked for a target at its position (%s)", name, type(e).__name__)
        return rec
    now = iso(utcnow())
    if not there:
        return _keep(store.root, {**(rec or {"optical": name, "status": "none"}), "looked": now})
    rec = _keep(store.root, {"optical": name, "target": there, "ra": kn["ra"], "dec": kn["dec"], "by": "found",
                             "time": now, "looked": now, "status": "adopted", "url": f"{con.url}/targets/{quote(there)}/",
                             "photometry": []})
    (journal or journal_of(store)).log("bhtom", f"{name}: BHTOM already follows it as {there}", optical=name,
                                       status="adopted", by="found", target=there)
    return rec


LOOKS_PER_CHECK = 20             # BHTOM is asked about at most this many transients at one look of the service


def look_all(store: Any, names: list[str], max_age_h: float = REFRESH_H, journal: Any = None) -> int:
    """:func:`look` for every optical transient of the store (``names``), each
    at most every ``max_age_h`` hours and at most :data:`LOOKS_PER_CHECK` at
    one call: a large store is gone through over several looks of the
    service. Returns the number found there. Never raises."""
    if not configured():
        return 0
    n = asked = 0
    for name in names:
        try:
            old = stored(store.root, name) or {}
            if old.get("status") in ("created", "adopted"):
                continue
            if old.get("looked") and (utcnow() - parse_iso(old["looked"])).total_seconds() / 3600 < max_age_h:
                continue
            if asked >= LOOKS_PER_CHECK:
                break
            asked += 1
            n += (look(store, name, journal=journal) or {}).get("status") == "adopted"
        except Exception:
            log.exception("%s: BHTOM not looked at", name)
    return n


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
    rec["url"] = str(rec.get("url") or "").replace(" ", "%20")       # records written before the address was encoded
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
    det = [float(p["mjd"]) for p in d.get("photometry") or [] if not p.get("upper_limit")]
    since = min(det) - ARCHIVE_D if det else None
    return [{**pt, "index": i, "accepted": (f"BHTOM {pt['facility']}", pt["band"], round(pt["mjd"], 5)) in have,
             # BHTOM also gives what the survey archives hold at the position, years back: not a follow-up
             "archival": since is not None and pt["mjd"] < since}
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
    added = [pt for pt in reported(store.root, kn) if not pt["accepted"] and not pt["archival"]]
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
