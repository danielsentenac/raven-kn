"""GCN Kafka listener: the real-time entry point of RAVEN-KN.

RAVEN listens to GraceDB/GCN and, for each new GW or external event, looks
for a counterpart in a fixed window. RAVEN-KN does the same with kilonova
optical transients, whose merger-time windows are hours to days long:

* ``igwn.gwalert`` (LVK JSON alerts): for each optical transient in the
  store whose t0 window contains the GW merger time, compute the joint FAR
  (temporal x sky x distance, :func:`raven_kn.search.coinc_far`) from the
  multi-order sky map carried in the alert. When LVK's own RAVEN found a
  GW + GRB coincidence, the alert's ``external_coinc`` section (observatory,
  time difference, temporal and sky-position joint FARs, combined sky map)
  is kept with the superevent and copied into every RAVEN-KN result; the
  combined map is used for the sky factor only on request (``use_combined``);
* GRB notices in GCN's unified JSON schema (``trigger_time``, ``ra``,
  ``dec``, ``ra_dec_error``): attach the GRB to optical transients at a compatible
  position whose first detection follows it, which narrows their window to
  RAVEN's [-5, +1] s;
* X-ray afterglow positions of a burst already known (Swift-XRT, SVOM-MXT):
  they replace the position of the stored GRB notice with the same trigger
  number, and keep its time (the X-ray time is that of the image, minutes
  after the burst);
* an optical transient added later (from a broker, a circular, by hand) is
  matched against the GW alerts already received;
* BOOM / Babamul notices (``gcn.notices.boom.alert``): each target becomes
  or updates an optical transient of the store (:mod:`raven_kn.boom`);
* GCN Circulars (``gcn.circulars``): each one is linked to the alerts of the
  store it is about and labelled (optical detection or upper limits, X-ray,
  radio...), which tells whether an alert was followed up
  (:mod:`raven_kn.circulars`).

Handlers work on decoded JSON, so they can be tested without Kafka;
:func:`listen` wires them to ``gcn_kafka.Consumer`` (``pip install
gcn-kafka``, credentials from https://gcn.nasa.gov). Retractions remove the
superevent from the store. Results are written as JSON under the store
directory and returned; nothing is uploaded to GraceDB from here.
"""

from __future__ import annotations

import base64
import io
import json
import logging
from dataclasses import asdict
from pathlib import Path
from typing import Any, Callable, Iterable, Optional

import healpy as hp
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.table import Table
from astropy.time import Time
import astropy.units as u

from .journal import Heartbeat, Journal, journal_of, save_sky_version
from .connection import (GRBAssociation, OpticalTransient, NeutrinoAssociation, load_optical,
                         save_optical)
from .search import coinc_far
from .treatment.distance_inclination import posterior_for
from .treatment.t0 import estimate_window

log = logging.getLogger("raven_kn.listener")

GW_TOPIC = "igwn.gwalert"
# GCN unified-schema JSON GRB topics (others can be passed to listen())
GRB_TOPICS = ("gcn.notices.swift.bat.guano", "gcn.notices.einstein_probe.wxt.alert",
              # topic names checked against the live broker (2026-11-10)
              "gcn.notices.svom.voevent.eclairs",           # SVOM/ECLAIRs (VOEvent)
              "gcn.classic.voevent.SWIFT_BAT_GRB_POS_ACK",  # Swift-BAT on-board GRB positions
              # classic VOEvent (XML): Fermi-GBM flight / ground / final positions
              "gcn.classic.voevent.FERMI_GBM_FLT_POS", "gcn.classic.voevent.FERMI_GBM_GND_POS",
              "gcn.classic.voevent.FERMI_GBM_FIN_POS",
              # X-ray afterglow positions (VOEvent), which refine the position of the
              # stored burst with the same trigger number (checked 2026-11-13)
              "gcn.classic.voevent.SWIFT_XRT_POSITION",     # Swift-XRT, a few arcsec
              "gcn.notices.svom.voevent.mxt")               # SVOM-MXT, R90 < 5 arcmin
# X-ray follow-up instrument -> instrument whose burst it localises
XRAY_FOLLOWUP = {"Swift-XRT": "Swift-BAT", "SVOM-MXT": "SVOM-ECLAIRs"}
# IceCube gold/bronze track alerts, unified JSON schema (checked against the live
# broker, 2026-11-10); the same alerts also come as classic VOEvents
# (gcn.classic.voevent.ICECUBE_ASTROTRACK_GOLD / _BRONZE), which parse too.
# KM3NeT (ARCA / ORCA high-energy and multiplet alerts): same neutrino schema. The
# topic name is that of GCN's KM3NeT page, still unpublished ("onboarding") on
# 2026-11-30 and not checked against the live broker; listen() leaves a topic out
# until the broker has it.
NU_TOPICS = ("gcn.notices.icecube.gold_bronze_track_alerts", "gcn.notices.km3net.alert")
# Optical transients published as GCN notices: BOOM / Babamul (raven_kn.boom)
OPTICAL_TOPICS = ("gcn.notices.boom.alert",)
TOPIC_CHECK_S = 3600.0      # how often a topic the broker does not have is looked for again
GBM_SYS_ERR_DEG = 3.7       # GBM systematic localisation error (Connaughton et al. 2015, core)
MAX_FLAT_ORDER = 9          # flattened GW maps: nside 512


# --------------------------------------------------------------------------
# Multi-order (MOC) sky maps
# --------------------------------------------------------------------------

def read_moc_bytes(data: bytes) -> Table:
    return Table.read(io.BytesIO(data), format="fits")


def uniq_to_order_ipix(uniq: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    uniq = np.asarray(uniq, dtype=np.int64)
    order = (np.floor(np.log2(uniq) / 2) - 1).astype(np.int64)
    return order, uniq - 4 * (np.int64(1) << (2 * order))


def moc_lookup(moc: Table, ra: float, dec: float) -> dict[str, float]:
    """Row of the multi-order map containing (ra, dec), degrees."""
    order, ipix = uniq_to_order_ipix(moc["UNIQ"])
    for o in np.unique(order):
        pix = hp.ang2pix(1 << int(o), ra, dec, lonlat=True, nest=True)
        hit = np.flatnonzero((order == o) & (ipix == pix))
        if hit.size:
            row = moc[int(hit[0])]
            return {c: float(row[c]) for c in moc.colnames if c != "UNIQ"}
    raise ValueError("position not covered by the multi-order map")


def moc_to_flat(moc: Table, max_order: int = MAX_FLAT_ORDER) -> dict:
    """Flat NESTED map (the dict of :func:`raven_kn.skymap.read_gw_skymap`).

    Pixels finer than ``max_order`` are merged (probability summed, distance
    parameters probability-weighted), coarser ones are repeated.
    """
    order, ipix = uniq_to_order_ipix(moc["UNIQ"])
    target = int(min(order.max(), max_order))
    npix = hp.nside2npix(1 << target)
    dens = np.asarray(moc["PROBDENSITY"], dtype=float)
    area = 4 * np.pi / (12 * 4.0 ** order)
    prob_row = dens * area
    layers = [c for c in ("DISTMU", "DISTSIGMA", "DISTNORM") if c in moc.colnames]
    prob = np.zeros(npix)
    acc = {c: np.zeros(npix) for c in layers}
    wsum = np.zeros(npix)
    for o in np.unique(order):
        sel = order == o
        if o <= target:
            k = 4 ** (target - o)
            idx = (ipix[sel][:, None] * k + np.arange(k)[None, :]).ravel()
            prob[idx] = np.repeat(prob_row[sel] / k, k)
            for c in layers:
                acc[c][idx] = np.repeat(np.asarray(moc[c], float)[sel], k)
            wsum[idx] = 1.0
        else:
            parent = ipix[sel] >> (2 * (o - target))
            w = prob_row[sel]
            prob += np.bincount(parent, w, npix)
            ws = np.bincount(parent, w, npix)
            for c in layers:
                v = np.asarray(moc[c], float)[sel]
                good = np.isfinite(v)
                acc[c] += np.bincount(parent[good], (w * v)[good], npix)
            wsum += ws
    out = {"PROB": prob, "nested": True, "meta": dict(moc.meta)}
    fine = order.max() > target
    for c in layers:
        if fine:
            with np.errstate(invalid="ignore", divide="ignore"):
                merged = np.where(wsum > 0, acc[c] / np.where(wsum > 0, wsum, 1), np.inf)
            out[c] = merged
        else:
            out[c] = acc[c]
    return out


# --------------------------------------------------------------------------
# Alert parsing
# --------------------------------------------------------------------------

def _gps(iso: str) -> float:
    return float(Time(iso.replace("Z", ""), format="isot", scale="utc").gps)


def parse_gw_alert(msg: dict | bytes | str) -> dict[str, Any]:
    """Decode an ``igwn.gwalert`` JSON message (sky map kept as a Table)."""
    if isinstance(msg, (bytes, str)):
        msg = json.loads(msg)
    ev = msg.get("event") or {}
    out = {"superevent_id": msg["superevent_id"], "alert_type": msg["alert_type"],
           "time_created": msg.get("time_created"), "gpstime": None, "far": None,
           "significant": ev.get("significant"), "group": ev.get("group"),
           "pipeline": ev.get("pipeline"), "search": ev.get("search"),
           "instruments": ev.get("instruments"), "classification": ev.get("classification"),
           "properties": ev.get("properties"), "skymap": None}
    if ev.get("time"):
        out["gpstime"] = _gps(ev["time"])
    if ev.get("far") is not None:
        out["far"] = float(ev["far"])
    if ev.get("skymap"):
        out["skymap"] = _decode_moc(ev["skymap"])
    out["external_coinc"], out["combined_skymap"] = parse_external_coinc(msg.get("external_coinc"))
    return out


def _decode_moc(sm: bytes | str) -> Table:
    return read_moc_bytes(base64.b64decode(sm) if isinstance(sm, str) else sm)


# fields of the alert's ``external_coinc`` section (LVK alert schema)
EXTERNAL_COINC_KEYS = ("gcn_notice_id", "ivorn", "observatory", "search", "time_difference",
                       "time_coincidence_far", "time_sky_position_coincidence_far")


def parse_external_coinc(ec: Optional[dict]) -> tuple[Optional[dict], Optional[Table]]:
    """RAVEN coincidence block of an LVK alert -> (metadata, combined MOC map).

    The metadata keeps every field except the map and adds ``raven_joint_far``,
    the sky-position FAR if given, else the temporal one."""
    if not ec:
        return None, None
    meta = {k: v for k, v in ec.items() if k != "combined_skymap"}
    for k in ("time_difference", "time_coincidence_far", "time_sky_position_coincidence_far"):
        if meta.get(k) is not None:
            meta[k] = float(meta[k])
    meta["raven_joint_far"] = (meta.get("time_sky_position_coincidence_far")
                               if meta.get("time_sky_position_coincidence_far") is not None
                               else meta.get("time_coincidence_far"))
    combined = _decode_moc(ec["combined_skymap"]) if ec.get("combined_skymap") else None
    meta["has_combined_skymap"] = combined is not None
    return meta, combined


def parse_voevent(xml: bytes | str) -> dict[str, Any]:
    """GCN VOEvent (Fermi-GBM, Swift-BAT and XRT, SVOM...): ISOTime, C1/C2
    and Error2Radius (degrees) from WhereWhen; trigger number from the
    parameters (``TrigID``, SVOM ``Burst_Id``). For GBM the systematic error
    is added in quadrature. Swift-XRT and SVOM-MXT notices are marked
    ``xray``: their time is the start of the X-ray image (81 s and 131 s
    after the burst in the two real notices of the tests), not the burst
    time. The XRT ``Cosmic_Ray`` flag is not used: it is set in the real
    on-board notice of trigger 1519536, whose position the ground analysis
    confirmed 72 min later, 11 arcsec away."""
    import xml.etree.ElementTree as ET
    root = ET.fromstring(xml.encode() if isinstance(xml, str) else xml)

    def find(tag):
        return next((e for e in root.iter() if e.tag.split("}")[-1] == tag), None)
    params = {e.get("name"): e.get("value") for e in root.iter()
              if e.tag.split("}")[-1] == "Param"}
    ivorn = root.get("ivorn", "")
    t = find("ISOTime").text.strip()
    ra, dec, err = (find(k) for k in ("C1", "C2", "Error2Radius"))
    if "Fermi" in ivorn or "GBM" in ivorn:
        instrument = "Fermi-GBM"
    elif "svom" in ivorn.lower():              # ivorn says only "fsc" (French science centre)
        instrument = "SVOM-" + (params.get("Instrument") or "ECLAIRs")
    elif "SWIFT" in ivorn.upper():
        instrument = "Swift-XRT" if "#XRT" in ivorn.upper() else "Swift-BAT"
    else:
        instrument = ivorn.split("/")[-1].split("#")[0]
    e = float(err.text) if err is not None else None
    if e is not None and instrument == "Fermi-GBM":
        e = float(np.hypot(e, GBM_SYS_ERR_DEG))
    return {"grb": GRBAssociation(gps=_gps(t), instrument=instrument,
                                  graceid=params.get("TrigID") or params.get("Burst_Id")),
            "ra": float(ra.text) if ra is not None else None,
            "dec": float(dec.text) if dec is not None else None,
            "err_deg": e, "role": root.get("role"),
            "xray": instrument in XRAY_FOLLOWUP,
            # SVOM "slewing" / "not-slewing": platform status, not a detection
            "slew": ivorn.endswith("slewing")}


def parse_grb_notice(msg: dict | bytes | str) -> dict[str, Any]:
    """GCN notice, unified JSON schema (time, position and error in
    degrees) or classic VOEvent XML (:func:`parse_voevent`)."""
    if isinstance(msg, (bytes, str)):
        text = msg.decode() if isinstance(msg, bytes) else msg
        if text.lstrip().startswith("<"):
            return parse_voevent(text)
        msg = json.loads(text)
    err = msg.get("ra_dec_error")
    return {"grb": GRBAssociation(gps=_gps(msg["trigger_time"]),
                                  instrument=msg.get("instrument", msg.get("mission", "")),
                                  graceid=msg.get("id") if isinstance(msg.get("id"), str) else None),
            "ra": msg.get("ra"), "dec": msg.get("dec"),
            "err_deg": float(err) if err is not None else None}


def parse_neutrino_notice(msg: dict | bytes | str) -> dict[str, Any]:
    """Neutrino alert. IceCube track: unified JSON
    (``gold_bronze_track_alerts``: ``trigger_time``, ``ra``, ``dec``,
    ``ra_dec_error`` at ``containment_probability`` 0.9, ``p_astro``, ``far``
    in Hz) or classic VOEvent (``ICECUBE_ASTROTRACK_*``: ISOTime, C1/C2,
    Error2Radius (90 %), ``signalness``, ``FAR`` in yr^-1). KM3NeT
    (``gcn.notices.km3net.alert``): the same JSON fields, ``event_name`` a
    string, no ``p_astro``, ``ra_dec_error`` at 90 % (the schema default; the
    50 % radius is ``src_error_50``); for a multiplet, the time and position
    of the alert, not of its events. A notice with ``alert_tense`` "test" is
    a test."""
    if isinstance(msg, (bytes, str)):
        text = msg.decode() if isinstance(msg, bytes) else msg
        if text.lstrip().startswith("<"):
            import xml.etree.ElementTree as ET
            root = ET.fromstring(text.encode())

            def find(tag):
                return next((e for e in root.iter() if e.tag.split("}")[-1] == tag), None)
            params = {e.get("name"): e.get("value") for e in root.iter()
                      if e.tag.split("}")[-1] == "Param"}
            ra, dec, err = (find(k) for k in ("C1", "C2", "Error2Radius"))
            far = params.get("FAR")
            sig = params.get("signalness")
            ivorn = root.get("ivorn", "")
            name = (f"IceCube_{params['run_id']}_{params['event_id']}"
                    if params.get("run_id") and params.get("event_id") else ivorn)
            return {"nu": NeutrinoAssociation(
                        gps=_gps(find("ISOTime").text.strip()), instrument="IceCube",
                        event_name=name,
                        ra=float(ra.text) if ra is not None else None,
                        dec=float(dec.text) if dec is not None else None,
                        err_deg=float(err.text) if err is not None else None,
                        p_astro=float(sig) if sig not in (None, "") else None,
                        far_hz=float(far) / (365.25 * 86400) if far not in (None, "") else None),
                    "role": root.get("role"), "alert_type": "retraction"
                    if "retract" in ivorn.lower() else "notice"}
        msg = json.loads(text)
    names = msg.get("event_name") or msg.get("id") or [None]
    name = names[0] if isinstance(names, list) else names
    err = msg.get("ra_dec_error")
    cont = msg.get("containment_probability")
    if err is not None and cont is not None and cont < 0.9:    # rescale to 90 % (2D Gaussian)
        from scipy.stats import chi2
        err = float(err) * np.sqrt(chi2.ppf(0.9, 2) / chi2.ppf(cont, 2))
    return {"nu": NeutrinoAssociation(
                gps=_gps(msg["trigger_time"]), instrument=msg.get("mission", "IceCube"),
                event_name=name, ra=msg.get("ra"), dec=msg.get("dec"),
                err_deg=float(err) if err is not None else None,
                p_astro=msg.get("p_astro"), far_hz=msg.get("far")),
            "role": "test" if ("test" in str(msg.get("$schema", ""))
                               or msg.get("alert_tense") == "test") else None,
            "alert_type": msg.get("alert_type", "")}


# --------------------------------------------------------------------------
# Store and handlers
# --------------------------------------------------------------------------

def optical_files(root: str | Path) -> list[Path]:
    """Optical-transient files of a store, by name: ``optical/*.json``, plus
    the files of ``candidates/`` (the folder name before the rename) whose
    transient has no file in ``optical/``. New files go to ``optical/``."""
    root = Path(root)
    new = {p.stem: p for p in (root / "optical").glob("*.json")}
    old = {p.stem: p for p in (root / "candidates").glob("*.json") if p.stem not in new}
    return [p for _, p in sorted({**old, **new}.items())]


class AlertStore:
    """Optical transients, received GW alerts and coincidence results,
    kept as JSON (and FITS sky maps) under one directory."""

    def __init__(self, root: str | Path, gw_memory_days: float = 14.0, source: str = "store"):
        self.root = Path(root)
        self.journal = Journal.for_store(self.root, source)   # the logbook (raven_kn.journal)
        for d in ("optical", "gw", "grb", "nu", "coinc", "circulars"):
            (self.root / d).mkdir(parents=True, exist_ok=True)
        self.gw_memory_s = gw_memory_days * 86400

    # optical transients
    def optical_files(self) -> list[Path]:
        """Files of the optical transients: ``optical/``, and those of a
        store written before the rename (``candidates/``) that have no newer
        copy."""
        return optical_files(self.root)

    def transients(self) -> list[OpticalTransient]:
        return [load_optical(p) for p in self.optical_files()]

    def save(self, kn: OpticalTransient) -> None:
        save_optical(kn, self.root / "optical" / f"{kn.name}.json")

    # GW alerts (latest per superevent)
    def gw_alerts(self) -> list[dict]:
        return [json.loads(p.read_text()) for p in sorted((self.root / "gw").glob("*.json"))]

    def gw_skymap(self, superevent_id: str, combined: bool = False) -> Optional[Table]:
        """GW-only map, or with ``combined`` the RAVEN GW x external map."""
        kind = "combined.multiorder" if combined else "multiorder"
        p = self.root / "gw" / f"{superevent_id}.{kind}.fits"
        return Table.read(p) if p.exists() else None

    def save_gw(self, alert: dict) -> None:
        """Latest alert per superevent. A RAVEN coincidence (``external_coinc``)
        seen in an earlier alert is kept when a later one omits it."""
        sid = alert["superevent_id"]
        jpath = self.root / "gw" / f"{sid}.json"
        prev = json.loads(jpath.read_text()) if jpath.exists() else {}
        meta = {k: v for k, v in alert.items() if k not in ("skymap", "combined_skymap")}
        if alert.get("skymap") is not None:
            alert["skymap"].write(self.root / "gw" / f"{sid}.multiorder.fits", overwrite=True)
        elif prev:
            meta.setdefault("skymap_from", "previous alert")
        if alert.get("combined_skymap") is not None:
            alert["combined_skymap"].write(self.root / "gw" / f"{sid}.combined.multiorder.fits",
                                           overwrite=True)
        if not meta.get("external_coinc") and prev.get("external_coinc"):
            meta["external_coinc"] = prev["external_coinc"]
            meta["external_coinc_from"] = "previous alert"
        jpath.write_text(json.dumps(meta, indent=1, default=str))

    # GRB notices (latest per trigger), kept so that a kilonova found later
    # can still be matched to the GRB that preceded it. An X-ray afterglow
    # position of the same trigger is kept beside the burst ("xray") and
    # replaces its position; it may arrive first when a backlog is replayed.
    def _grb_path(self, g: GRBAssociation) -> Path:
        key = g.graceid or f"{g.instrument}_{g.gps:.2f}"
        key = "".join(c if c.isalnum() or c in "-_." else "_" for c in key)
        return self.root / "grb" / f"{key}.json"

    @staticmethod
    def _grb_effective(rec: dict) -> Optional[dict]:
        """Stored record -> notice: burst time, X-ray position if there is
        one for this burst. None while only the X-ray position is known."""
        x = rec.get("xray")
        if not rec.get("grb"):
            return None
        out = {**rec, "grb": GRBAssociation(**rec["grb"])}
        if x and XRAY_FOLLOWUP.get(x["instrument"]) == out["grb"].instrument:
            out.update(ra=x["ra"], dec=x["dec"], err_deg=x["err_deg"],
                       position_from=x["instrument"])
        return out

    def save_grb(self, notice: dict) -> Optional[dict]:
        """Store a burst notice, or the X-ray position of a burst
        (``notice["xray"]``). Returns the notice to match optical transients against,
        None if the burst itself has not been received yet."""
        g = notice["grb"]
        p = self._grb_path(g)
        rec = json.loads(p.read_text()) if p.exists() else {}
        pos = {k: notice.get(k) for k in ("ra", "dec", "err_deg")}
        if notice.get("xray"):
            rec["xray"] = {"instrument": g.instrument, "image_gps": g.gps, **pos}
            rec.setdefault("grb", None)
        else:
            rec = {"grb": asdict(g), **pos, **({"xray": rec["xray"]} if rec.get("xray") else {})}
        p.write_text(json.dumps(rec, indent=1))
        return self._grb_effective(rec)

    def grb_notices(self) -> list[dict]:
        recs = (self._grb_effective(json.loads(p.read_text()))
                for p in sorted((self.root / "grb").glob("*.json")))
        return [r for r in recs if r is not None]

    # neutrino alerts (latest per event: updates refine time and position)
    @staticmethod
    def _nu_key(nu: NeutrinoAssociation) -> str:
        key = nu.event_name or f"{nu.instrument}_{nu.gps:.2f}"
        return "".join(c if c.isalnum() or c in "-_." else "_" for c in key)

    def save_nu(self, notice: dict) -> None:
        nu = notice["nu"]
        (self.root / "nu" / f"{self._nu_key(nu)}.json").write_text(
            json.dumps({"nu": asdict(nu)}, indent=1))

    def forget_nu(self, nu: NeutrinoAssociation) -> None:
        p = self.root / "nu" / f"{self._nu_key(nu)}.json"
        if p.exists():
            p.unlink()

    def nu_notices(self) -> list[dict]:
        out = []
        for p in sorted((self.root / "nu").glob("*.json")):
            nu = NeutrinoAssociation(**json.loads(p.read_text())["nu"])
            out.append({"nu": nu, "ra": nu.ra, "dec": nu.dec, "err_deg": nu.err_deg})
        return out

    def forget_gw(self, superevent_id: str) -> None:
        for p in (self.root / "gw").glob(f"{superevent_id}.*"):
            p.unlink()

    def save_coinc(self, res: dict) -> Path:
        p = self.root / "coinc" / f"{res['superevent_id']}__{res['external_event']}.json"
        p.write_text(json.dumps(res, indent=1, default=float))
        return p


def _evaluate(kn: OpticalTransient, gw: dict, moc: Optional[Table], combined: Optional[Table] = None,
              use_combined: bool = False, **coinc_kw) -> Optional[dict]:
    """Joint FAR if the GW time is inside the kilonova window, else None.

    ``combined`` is RAVEN's GW x external-trigger map. It is looked up at the
    kilonova position and reported; it is used for the FAR only with
    ``use_combined`` (it already folds in the GRB localisation, so the
    sky factor is then no longer GW-only)."""
    if gw.get("gpstime") is None or gw.get("far") is None:
        return None
    # same window as raven_kn.search.assess: the 95th-percentile EM distance
    # decides which non-detections constrain the merger time
    post = posterior_for(kn) if (kn.redshift or kn.distance or kn.lc_fit_samples) else None
    d95 = float(np.quantile(post.d_mpc, 0.95)) if post is not None and post.distance_informed else None
    window = estimate_window(kn, d_mpc_upper=d95)
    if not window.gps_start <= gw["gpstime"] <= window.gps_end:
        return None
    far_map = combined if (use_combined and combined is not None) else moc
    flat = moc_to_flat(far_map) if far_map is not None else None
    res = coinc_far(kn, {"superevent_id": gw["superevent_id"], "far": gw["far"]}, window,
                    gw_skymap=flat, post=post, **coinc_kw)
    res.update(alert_type=gw.get("alert_type"), gw_gpstime=gw["gpstime"],
               window=asdict(window), dt_from_first_detection_h=None)
    if kn.first_detection is not None:
        res["dt_from_first_detection_h"] = (kn.first_detection.gps - gw["gpstime"]) / 3600
    for key, m in (("gw_map_at_kn", moc), ("combined_map_at_kn", combined)):
        if m is not None:
            try:
                res[key] = moc_lookup(m, kn.ra, kn.dec)
            except ValueError:
                pass
    res["skymap_used"] = "combined" if far_map is combined and combined is not None else "gw"
    res["raven_external_coinc"] = gw.get("external_coinc")
    return res


def _best_far(res: dict) -> Optional[float]:
    return (res.get("spatiotemporal_distance_coinc_far") or res.get("spatiotemporal_coinc_far")
            or res.get("temporal_coinc_far"))


def _log_coinc(jr, res: dict, version: Optional[dict] = None) -> None:
    far = _best_far(res)
    jr.log("coincidence", f"{res['superevent_id']} in the window of {res['external_event']}"
           + (f": joint FAR {far:.3g} Hz" if far is not None else ""),
           optical=res["external_event"], superevent=res["superevent_id"], joint_far=far,
           sky_version=(version or {}).get("version"), result=res)


def is_mock(superevent_id: str) -> bool:
    """LVK mock superevents (``MS...``, sent hourly on igwn.gwalert outside
    observing runs) and their test/playground variants (``TS``, ``GS``)."""
    return superevent_id[:2] in ("MS", "TS", "GS")


def handle_gw_alert(msg: dict | bytes | str, store: AlertStore, use_combined: bool = False,
                    include_mock: bool = False, **coinc_kw) -> list[dict]:
    alert = parse_gw_alert(msg)
    sid = alert["superevent_id"]
    if is_mock(sid) and not include_mock:
        log.debug("%s: mock/test superevent ignored", sid)
        return []
    jr = journal_of(store)
    if alert["alert_type"] == "RETRACTION":
        store.forget_gw(sid)
        log.info("%s retracted", sid)
        vdir = store.root / "gw_versions" / sid               # kept for the logbook, marked
        if vdir.is_dir():
            (vdir / "retracted").write_text(str(alert.get("time_created") or ""))
        jr.log("gw_retraction", f"{sid} retracted", superevent=sid, level="warning",
               time_created=alert.get("time_created"))
        return []
    moc = alert["skymap"] if alert["skymap"] is not None else store.gw_skymap(sid)
    version = None
    try:                                         # reduced map kept for the logbook
        version = save_sky_version(store.root, alert, alert["skymap"], alert.get("combined_skymap"))
    except Exception:
        log.exception("%s: sky-map version not saved", sid)
    store.save_gw(alert)
    jr.log("gw_alert", f"{sid} {alert['alert_type']}: FAR {alert['far']:.3g} Hz"
           if alert.get("far") is not None else f"{sid} {alert['alert_type']}",
           superevent=sid, sky_version=version,
           **{k: alert.get(k) for k in ("alert_type", "time_created", "gpstime", "far", "significant",
                                        "group", "pipeline", "search", "instruments",
                                        "classification", "properties", "external_coinc")})
    ec = alert["external_coinc"]
    if ec:
        log.info("%s: RAVEN coincidence with %s %s, dt %s s, joint FAR %s Hz", sid,
                 ec.get("observatory"), ec.get("search"), ec.get("time_difference"),
                 ec.get("raven_joint_far"))
    gw = json.loads((store.root / "gw" / f"{sid}.json").read_text())   # with carried-over coinc
    combined = store.gw_skymap(sid, combined=True)
    out = []
    for kn in store.transients():
        res = _evaluate(kn, gw, moc, combined, use_combined, **coinc_kw)
        if res is not None:
            store.save_coinc(res)
            log.info("RAVEN-KN: %s in the window of %s, FAR %.3g Hz", sid, kn.name,
                     res.get("spatiotemporal_distance_coinc_far") or res.get("spatiotemporal_coinc_far") or res["temporal_coinc_far"])
            _log_coinc(jr, res, version)
            out.append(res)
    return out


# The rule that attaches a GRB or a neutrino to an optical transient: within the
# scale x the notice radius, first detection less than the lead after it.
# raven_kn.serve reports these with every link made by the rule.
GRB_ERR_SCALE = 2.0
NU_ERR_SCALE = 1.4
ATTACH_MAX_LEAD_DAYS = 3.0


def _grb_match(kn: OpticalTransient, n: dict, max_lead_days: float, min_err_deg: float,
               err_scale: float, key: str = "grb") -> Optional[float]:
    """Separation (deg) if the GRB (``key="grb"``) or neutrino (``"nu"``)
    notice ``n`` can belong to ``kn``: the first detection follows it by less
    than ``max_lead_days`` and the optical transient lies within ``err_scale`` x the
    notice radius; else None."""
    fd = kn.first_detection
    if fd is None or n.get("ra") is None or n.get("dec") is None:
        return None
    radius = max(err_scale * (n.get("err_deg") or 0.0), min_err_deg)
    lead = fd.gps - n[key].gps
    sep = SkyCoord(n["ra"] * u.deg, n["dec"] * u.deg).separation(
        SkyCoord(kn.ra * u.deg, kn.dec * u.deg)).deg
    if 0 < lead < max_lead_days * 86400 and sep <= radius + kn.pos_err_arcsec / 3600:
        return float(sep)
    return None


def _attach_grb(kn: OpticalTransient, n: dict, sep: float, how: str) -> None:
    kn.grb = n["grb"]
    where = f", {n['position_from']} position" if n.get("position_from") else ""
    kn.notes = (kn.notes + f" GRB {n['grb'].graceid or ''} ({n['grb'].instrument}{where}) "
                f"attached by listener ({how}), sep {sep:.4g} deg.").strip()


def _log_attach(jr, what: str, kn: OpticalTransient, n: dict, sep: float, how: str) -> None:
    """Journal entry of a GRB (``what="grb"``) or neutrino (``"nu"``) attached to an optical transient."""
    a = n[what]
    ident = (a.graceid if what == "grb" else a.event_name) or ""
    w = estimate_window(kn)
    jr.log(f"{what}_attached", f"{kn.name}: {a.instrument} {ident} attached ({how}), "
           f"separation {sep:.3g} deg; window now {w.gps_end - w.gps_start:.0f} s ({w.method})",
           optical=kn.name, instrument=a.instrument, trigger=ident, gps=a.gps, separation_deg=sep,
           how=how, ra=n.get("ra"), dec=n.get("dec"), err_deg=n.get("err_deg"),
           position_from=n.get("position_from"), window=asdict(w))


def _same_grb(a: Optional[GRBAssociation], b: GRBAssociation) -> bool:
    return (a is not None and a.graceid is not None and a.graceid == b.graceid
            and a.instrument == b.instrument)


def handle_grb_notice(msg: dict | bytes | str, store: AlertStore,
                      max_lead_days: float = ATTACH_MAX_LEAD_DAYS, min_err_deg: float = 0.0,
                      err_scale: float = GRB_ERR_SCALE) -> list[str]:
    """Attach a GRB to optical transients within ``err_scale`` x its error radius
    (or ``min_err_deg``) whose first detection follows it by
    < ``max_lead_days``. Notice radii are ~68 % (1-sigma-like) circles;
    x2 is ~99 % for a 2D Gaussian (GW170817: NGC 4993 lies 24 deg from the
    GBM ground position, radius 11.6 deg stat. + 3.7 deg sys.). Optical transients
    that already have a GRB are left alone; test notices are ignored. The
    notice is stored, so that an optical transient added later (the usual order: the
    GRB comes first, the optical counterpart hours later) is matched to it
    by :func:`add_optical`. Returns the names of the optical transients updated.

    A Swift-XRT or SVOM-MXT notice gives the afterglow position of a burst
    already received from Swift-BAT or SVOM-ECLAIRs (same trigger number).
    It replaces the position of the stored burst and keeps its time.
    Optical transients are matched again with the X-ray radius: those inside are
    attached, and an optical transient the listener had attached to this burst and
    that lies outside is detached. Without the burst notice the X-ray
    position is only stored, since it gives no burst time."""
    n = parse_grb_notice(msg)
    if n.get("role") == "test" or n["ra"] is None or n["dec"] is None:
        return []
    if n.get("slew"):
        return []
    jr = journal_of(store)
    raw = n
    n = store.save_grb(n)
    g = raw["grb"]
    jr.log("xray_position" if raw.get("xray") else "grb_notice",
           f"{g.instrument} {g.graceid or ''}: "
           + ("X-ray position" if raw.get("xray") else "burst notice")
           + f" at RA {raw['ra']:.3f}, Dec {raw['dec']:.3f}"
           + (f", radius {raw['err_deg']:.3g} deg" if raw.get("err_deg") is not None else "")
           + ("; burst notice not received yet" if n is None else ""),
           instrument=g.instrument, trigger=g.graceid, gps=g.gps, ra=raw["ra"], dec=raw["dec"],
           err_deg=raw.get("err_deg"), xray=bool(raw.get("xray")), burst_known=n is not None)
    if n is None:
        log.info("X-ray position stored; its burst notice has not been received")
        return []
    hits = []
    for kn in store.transients():
        mine = _same_grb(kn.grb, n["grb"])
        if kn.grb is not None and not (mine and n.get("position_from")):
            continue
        sep = _grb_match(kn, n, max_lead_days, min_err_deg, err_scale)
        if mine:
            if sep is None and "attached by listener" in kn.notes:
                kn.grb = None
                kn.notes = (kn.notes + f" GRB {n['grb'].graceid} detached: outside its "
                            f"{n['position_from']} position.").strip()
                store.save(kn)
                hits.append(kn.name)
                jr.log("grb_detached", f"{kn.name}: GRB {n['grb'].graceid} detached, outside its "
                       f"{n['position_from']} position", optical=kn.name, level="warning",
                       trigger=n["grb"].graceid, instrument=n["grb"].instrument)
        elif sep is not None:
            _attach_grb(kn, n, sep, "GRB after optical transient")
            store.save(kn)
            hits.append(kn.name)
            _log_attach(jr, "grb", kn, n, sep, "GRB after optical transient")
    return hits


def _attach_nu(kn: OpticalTransient, n: dict, sep: float, how: str) -> None:
    nu = n["nu"]
    new = kn.neutrino is None or kn.neutrino.event_name != nu.event_name
    kn.neutrino = nu
    if new:
        kn.notes = (kn.notes + f" Neutrino {nu.event_name or ''} ({nu.instrument}, p_astro "
                    f"{nu.p_astro}) attached by listener ({how}), sep {sep:.2f} deg.").strip()


def handle_neutrino_notice(msg: dict | bytes | str, store: AlertStore,
                           max_lead_days: float = ATTACH_MAX_LEAD_DAYS, min_err_deg: float = 0.0,
                           err_scale: float = NU_ERR_SCALE) -> list[str]:
    """Attach a neutrino alert (IceCube track, KM3NeT) to optical transients within ``err_scale`` x its
    90 % radius (x1.4: about 99 % for a 2D Gaussian, as the GRB rule) whose
    first detection follows it by < ``max_lead_days``; their window becomes
    +-500 s around the neutrino (unless a GRB gives a tighter one). The
    notice is stored for optical transients found later (:func:`add_optical`).
    An update of the same event refines the time and position of attached
    optical transients; a retraction removes the notice and detaches it. Test
    notices are ignored. Returns the names of the optical transients updated."""
    n = parse_neutrino_notice(msg)
    nu = n["nu"]
    if n.get("role") == "test":
        return []
    hits = []
    jr = journal_of(store)
    if "retract" in str(n.get("alert_type", "")).lower():
        store.forget_nu(nu)
        jr.log("nu_retraction", f"{nu.instrument} {nu.event_name or ''} retracted", level="warning",
               event=nu.event_name, instrument=nu.instrument)
        for kn in store.transients():
            if kn.neutrino is not None and kn.neutrino.event_name == nu.event_name:
                kn.neutrino = None
                kn.notes = (kn.notes + f" Neutrino {nu.event_name} retracted.").strip()
                store.save(kn)
                hits.append(kn.name)
                jr.log("nu_detached", f"{kn.name}: neutrino {nu.event_name} detached (retracted)",
                       optical=kn.name, level="warning", event=nu.event_name)
        return hits
    if nu.ra is None or nu.dec is None:
        return []
    n = {**n, "ra": nu.ra, "dec": nu.dec, "err_deg": nu.err_deg}
    store.save_nu(n)
    jr.log("nu_notice", f"{nu.instrument} {nu.event_name or ''}: RA {nu.ra:.3f}, Dec {nu.dec:.3f}"
           + (f", 90 % radius {nu.err_deg:.3g} deg" if nu.err_deg is not None else ""),
           instrument=nu.instrument, event=nu.event_name, gps=nu.gps, ra=nu.ra, dec=nu.dec,
           err_deg=nu.err_deg, p_astro=nu.p_astro, far_hz=nu.far_hz)
    for kn in store.transients():
        if kn.neutrino is not None and kn.neutrino.event_name != nu.event_name:
            continue
        sep = _grb_match(kn, n, max_lead_days, min_err_deg, err_scale, key="nu")
        if sep is not None:
            was = kn.neutrino is not None
            _attach_nu(kn, n, sep, "neutrino after optical transient")
            store.save(kn)
            hits.append(kn.name)
            _log_attach(jr, "nu", kn, n, sep, "position updated" if was else "neutrino after optical transient")
    return hits


def _log_optical(jr, kn: OpticalTransient, old: Optional[dict]) -> None:
    """``optical_new``, or ``optical_update`` when the stored optical transient
    changed (photometry, redshift, classification, score)."""
    pts = sorted(kn.photometry, key=lambda p: p.mjd)
    fd = kn.first_detection
    last = asdict(pts[-1]) if pts else None
    common = dict(optical=kn.name, ra=kn.ra, dec=kn.dec, origin=kn.source, n_photometry=len(pts),
                  first_detection=asdict(fd) if fd else None, latest=last, kn_score=kn.kn_score,
                  redshift=asdict(kn.redshift) if kn.redshift else None,
                  classification=kn.classification)
    if old is None:
        jr.log("optical_new", f"{kn.name}: new optical transient at RA {kn.ra:.4f}, Dec {kn.dec:.4f}"
               + (f", {fd.band} = {fd.mag:.2f}" if fd else "") + (f" ({kn.source})" if kn.source else ""),
               **common)
        return
    n_old = len(old.get("photometry") or [])
    changes = []
    if len(pts) != n_old:
        changes.append(f"{len(pts) - n_old:+d} photometry points ({len(pts)})")
    for key, new in (("redshift", common["redshift"]), ("classification", kn.classification),
                     ("kn_score", kn.kn_score)):
        if old.get(key) != new and new is not None:
            changes.append(f"{key} {new['z'] if key == 'redshift' else new}")
    if changes:
        jr.log("optical_update", f"{kn.name}: " + ", ".join(changes), changes=changes, **common)


def add_optical(kn: OpticalTransient, store: AlertStore, now_gps: Optional[float] = None,
                  use_combined: bool = False, grb_max_lead_days: float = ATTACH_MAX_LEAD_DAYS,
                  grb_min_err_deg: float = 0.0, grb_err_scale: float = GRB_ERR_SCALE,
                  nu_err_scale: float = NU_ERR_SCALE, **coinc_kw) -> list[dict]:
    """Store a new or updated optical transient, attach a stored GRB notice and a
    stored neutrino alert that preceded it (same rules as
    :func:`handle_grb_notice` and :func:`handle_neutrino_notice`; the closest
    in time if several), and match it against GW alerts received in the last
    ``gw_memory_days``."""
    jr = journal_of(store)
    cpath = next((p for p in optical_files(store.root) if p.stem == kn.name), None)
    old = json.loads(cpath.read_text()) if cpath is not None else None
    attached = []
    if kn.grb is None:
        best = None
        for n in store.grb_notices():
            sep = _grb_match(kn, n, grb_max_lead_days, grb_min_err_deg, grb_err_scale)
            if sep is not None and (best is None or n["grb"].gps > best[0]["grb"].gps):
                best = (n, sep)
        if best is not None:
            _attach_grb(kn, best[0], best[1], "GRB before optical transient")
            attached.append(("grb", best[0], best[1], "GRB before optical transient"))
    if kn.neutrino is None:
        best = None
        for n in store.nu_notices():
            sep = _grb_match(kn, n, grb_max_lead_days, 0.0, nu_err_scale, key="nu")
            if sep is not None and (best is None or n["nu"].gps > best[0]["nu"].gps):
                best = (n, sep)
        if best is not None:
            _attach_nu(kn, best[0], best[1], "neutrino before optical transient")
            attached.append(("nu", best[0], best[1], "neutrino before optical transient"))
    store.save(kn)
    _log_optical(jr, kn, old)
    for what, n, sep, how in attached:
        _log_attach(jr, what, kn, n, sep, how)
    now = now_gps if now_gps is not None else float(Time.now().gps)
    out = []
    for gw in store.gw_alerts():
        if gw.get("gpstime") is None or now - gw["gpstime"] > store.gw_memory_s:
            continue
        sid = gw["superevent_id"]
        res = _evaluate(kn, gw, store.gw_skymap(sid), store.gw_skymap(sid, combined=True),
                        use_combined, **coinc_kw)
        if res is not None:
            cp = store.root / "coinc" / f"{res['superevent_id']}__{res['external_event']}.json"
            prev = json.loads(cp.read_text()) if cp.exists() else None
            store.save_coinc(res)
            if prev is None or _best_far(prev) != _best_far(res):    # only a new or changed result
                _log_coinc(jr, res)
            out.append(res)
    return out


# --------------------------------------------------------------------------
# Kafka loop
# --------------------------------------------------------------------------

def _topics_on_broker(consumer, topics: list[str]) -> list[str]:
    """Those of ``topics`` the broker has; all of them if it cannot be asked."""
    try:
        known = set(consumer.list_topics(timeout=30).topics)
    except Exception as e:
        log.warning("topic list not read (%s): subscribing to all", e)
        return list(topics)
    return [t for t in topics if t in known] if known else list(topics)


def listen(store: AlertStore, client_id: str, client_secret: str,
           grb_topics: Iterable[str] = GRB_TOPICS, nu_topics: Iterable[str] = NU_TOPICS,
           optical_topics: Iterable[str] = OPTICAL_TOPICS, domain: Optional[str] = None,
           on_result: Optional[Callable[[dict], None]] = None, group_id: Optional[str] = "raven-kn",
           include_mock: bool = False, circulars: bool = True, **coinc_kw) -> None:
    """Consume GCN Kafka forever (``gcn_kafka.Consumer``). With a fixed
    ``group_id`` a restarted listener resumes from its last committed offset
    (messages that arrived while it was down are processed); ``None`` gives a
    new group each time (latest messages only). Mock superevents are skipped
    unless ``include_mock``. GCN Circulars are read unless ``circulars`` is
    false. A topic the broker does not have (announced, not yet opened) is
    left out, written in the journal, and looked for again every hour."""
    import time
    from gcn_kafka import Consumer
    from .boom import handle_boom_alert
    from .circulars import CIRCULARS_TOPIC, handle_circular
    kw = {"domain": domain} if domain else {}
    if group_id:
        kw["config"] = {"group.id": group_id}
    consumer = Consumer(client_id=client_id, client_secret=client_secret, **kw)
    nu_topics, optical_topics = tuple(nu_topics), tuple(optical_topics)
    wanted = [GW_TOPIC, *grb_topics, *nu_topics, *optical_topics,
              *([CIRCULARS_TOPIC] if circulars else [])]
    topics = _topics_on_broker(consumer, wanted)
    consumer.subscribe(topics)
    log.info("listening to %s", ", ".join(topics))
    hb = Heartbeat(store.root, store.journal.source, store.journal, topics)
    missing = [t for t in wanted if t not in topics]
    if missing:
        log.warning("not on the broker, left out: %s", ", ".join(missing))
        store.journal.log("topics_missing", "topics not on the broker, left out: "
                          + ", ".join(missing), level="warning", topics=missing)
    checked = time.monotonic()
    while True:
        hb.tick()
        if missing and time.monotonic() - checked > TOPIC_CHECK_S:
            checked = time.monotonic()
            found = _topics_on_broker(consumer, missing)
            if found:
                topics = [t for t in wanted if t in topics or t in found]
                missing = [t for t in wanted if t not in topics]
                consumer.subscribe(topics)
                hb.state["topics"] = list(topics)
                log.info("now on the broker, subscribed: %s", ", ".join(found))
                store.journal.log("topics_added", "topics now on the broker, subscribed: "
                                  + ", ".join(found), topics=found)
        for message in consumer.consume(timeout=1):
            if message.error():
                log.warning("kafka: %s", message.error())
                hb.kafka_error(str(message.error()))
                continue
            hb.message(message.topic())
            try:
                if message.topic() == GW_TOPIC:
                    for res in handle_gw_alert(message.value(), store, include_mock=include_mock,
                                               **coinc_kw):
                        if on_result:
                            on_result(res)
                elif message.topic() == CIRCULARS_TOPIC:
                    handle_circular(message.value(), store)
                elif message.topic() in nu_topics:
                    for name in handle_neutrino_notice(message.value(), store):
                        log.info("neutrino attached to %s", name)
                elif message.topic() in optical_topics:
                    for name in handle_boom_alert(message.value(), store, **coinc_kw):
                        log.info("BOOM notice: %s stored", name)
                else:
                    for name in handle_grb_notice(message.value(), store):
                        log.info("GRB attached to %s", name)
            except Exception as e:  # one bad message must not stop the listener
                log.exception("failed on a %s message", message.topic())
                hb.failure(message.topic(), e)


# names before the rename of the optical transient (2026-11): kept for scripts written with them
CandidateStore = AlertStore
add_candidate = add_optical
