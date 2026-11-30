"""Optical transients from the BOOM / Babamul notices of GCN Kafka.

BOOM (the software of the Babamul broker, ZTF and Rubin alerts) publishes on
``gcn.notices.boom.alert`` the candidates of its fast-transient stream that
it cross-matched with a GW alert compatible with a BNS or NSBH merger, or
with a GRB of Fermi, SVOM or Swift (https://gcn.nasa.gov/missions/boom).
One notice (schema ``gcn/notices/boom/alert.schema.json``) carries:

* ``data.targets``: ``event_name``, ``ra``, ``dec``,
  ``classification_scores`` (label -> score) and ``gcn_crossmatch``
  (``ref_type``, ``ref_instrument``, ``ref_ID`` of the GW or GRB);
* ``data.photometry``: for each ``event_name``, ``observation_start``,
  ``instrument``, ``filter`` (``ztfg``, ``atlaso``, ``sdssr``...), ``mag``
  and ``mag_error`` for a detection, ``limiting_mag`` alone for a
  non-detection.

Each target becomes (or updates) an
:class:`~raven_kn.connection.OpticalTransient` of the listener's store through
:func:`raven_kn.listener.add_optical`, so it is matched against the stored
GRB notices, neutrino alerts and GW alerts with RAVEN-KN's own rules. BOOM's
cross-match is written in the notes and in the journal; it attaches nothing
by itself, since the notice gives neither the time nor the position of the
GW or GRB.

The parser follows the schema and its example (2026-11-30); it was not yet
checked on a live notice.
"""

from __future__ import annotations

import json
import logging
import re
from typing import Any

from astropy.time import Time

from .connection import OpticalTransient, PhotometryPoint

log = logging.getLogger("raven_kn.boom")

BOOM_TOPIC = "gcn.notices.boom.alert"
SOURCE = "BOOM GCN notice"
_FILTER_PREFIX = re.compile(r"^(ztf|atlas|sdss|lsst|ps1|decam)[:_ -]*", re.I)
SAME_EPOCH_S = 2.0      # same band and instrument within this time: the same measurement


def _band(name: str) -> str:
    """``ztfg`` -> ``g``, ``atlaso`` -> ``o``, ``sdssz`` -> ``z``; other
    names are kept."""
    name = str(name or "")
    return _FILTER_PREFIX.sub("", name) or name


def _survey(row: dict) -> str:
    inst = str(row.get("instrument") or row.get("telescope") or "")
    return "LSST" if inst.upper().startswith("LSST") else inst


def _points(rows: list[dict]) -> list[PhotometryPoint]:
    pts = []
    for r in rows:
        t = r.get("observation_start") or r.get("trigger_time")
        if not t:
            continue
        mjd = float(Time(str(t).rstrip("Z"), scale="utc").mjd)
        if r.get("mag") is not None:
            err = r.get("mag_error")
            pts.append(PhotometryPoint(mjd, _band(r.get("filter")), float(r["mag"]),
                                       float(err) if err is not None else 0.1, survey=_survey(r)))
        elif r.get("limiting_mag") is not None:
            pts.append(PhotometryPoint(mjd, _band(r.get("filter")), float(r["limiting_mag"]),
                                       upper_limit=True, survey=_survey(r)))
    return pts


def _kn_score(scores: dict) -> Any:
    for label, value in (scores or {}).items():
        if "kilonova" in label.lower() or label.strip().lower() == "kn":
            return float(value)
    return None


def parse_boom_alert(msg: dict | bytes | str) -> list[dict[str, Any]]:
    """Notice -> one record per target: ``optical`` (the transient with its
    photometry), ``scores``, ``crossmatch`` and ``test``."""
    if isinstance(msg, (bytes, str)):
        msg = json.loads(msg)
    data = msg.get("data") or {}
    test = msg.get("alert_tense") == "test" or "test" in str(msg.get("$schema", ""))
    out = []
    for tg in data.get("targets") or []:
        name = tg.get("event_name")
        name = name[0] if isinstance(name, list) and name else name
        if not name or tg.get("ra") is None or tg.get("dec") is None:
            continue
        rows = [r for r in data.get("photometry") or []
                if r.get("event_name") in (name, [name], None)]
        scores = dict(tg.get("classification_scores") or {})
        kn = OpticalTransient(name=str(name), ra=float(tg["ra"]), dec=float(tg["dec"]),
                              source=SOURCE, kn_score=_kn_score(scores), photometry=_points(rows))
        out.append({"optical": kn, "scores": scores, "test": test,
                    "crossmatch": list(tg.get("gcn_crossmatch") or [])})
    return out


def _merge(kn: OpticalTransient, store) -> OpticalTransient:
    """The stored transient of the same name with the new photometry, or
    ``kn``. A point at the same epoch, band and instrument as a stored one
    (the same image through another broker, times rounded differently) is
    not added again."""
    old = next((c for c in store.transients() if c.name == kn.name), None)
    if old is None:
        return kn
    new = [p for p in kn.photometry
           if not any(q.band == p.band and q.survey == p.survey and q.upper_limit == p.upper_limit
                      and abs(q.mjd - p.mjd) * 86400 < SAME_EPOCH_S for q in old.photometry)]
    old.add_photometry(new)
    if kn.kn_score is not None:
        old.kn_score = kn.kn_score
    return old


def _xmatch_text(x: dict) -> str:
    return " ".join(str(x[k]) for k in ("ref_type", "ref_instrument", "ref_ID") if x.get(k))


def handle_boom_alert(msg: dict | bytes | str, store, **add_kw) -> list[str]:
    """Create or update the optical transient of each target of a BOOM
    notice and match it against the stored alerts
    (:func:`raven_kn.listener.add_optical`). Test notices are ignored.
    Returns the names of the transients stored."""
    from .brokers import ask
    from .journal import journal_of
    from .listener import add_optical
    names = []
    for rec in parse_boom_alert(msg):
        if rec["test"]:
            continue
        kn = _merge(rec["optical"], store)
        xm = [_xmatch_text(x) for x in rec["crossmatch"]]
        scores = ", ".join(f"{k} {v:.2g}" for k, v in rec["scores"].items())
        note = "BOOM: " + "; ".join(s for s in (f"cross-matched with {', '.join(xm)}" if xm else "",
                                                 f"scores {scores}" if scores else "") if s) + "."
        if note != "BOOM: ." and note not in kn.notes:
            kn.notes = (kn.notes + " " + note).strip()
            journal_of(store).log("boom_notice", f"{kn.name}: {note}", optical=kn.name,
                                  crossmatch=rec["crossmatch"], scores=rec["scores"])
        add_optical(kn, store, **add_kw)
        ask(kn, store)                           # what the brokers have at its position
        names.append(kn.name)
    return names
