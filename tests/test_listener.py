"""GCN listener handlers on synthetic igwn.gwalert and GRB unified-schema messages."""
import base64
import io
import json
from pathlib import Path

import healpy as hp
import numpy as np
import pytest
from astropy.table import Table
from astropy.time import Time
import astropy.units as u

from raven_kn.listener import (parse_grb_notice, parse_neutrino_notice, handle_neutrino_notice,
                               AlertStore, add_optical, handle_grb_notice,
                               handle_gw_alert, moc_lookup, moc_to_flat, uniq_to_order_ipix)
from test_pipeline import T0, make_kn

RA, DEC = 197.450374, -23.381495


def make_moc(ra=RA, dec=DEC, mu=40.0, sigma=8.0, coarse=3, fine=6):
    """Multi-order map: order ``coarse`` everywhere, the 3x3-ish block around
    (ra, dec) refined to order ``fine`` and holding all the probability."""
    hot_coarse = hp.ang2pix(1 << coarse, ra, dec, lonlat=True, nest=True)
    k = 4 ** (fine - coarse)
    uniq, dens = [], []
    for p in range(hp.nside2npix(1 << coarse)):
        if p == hot_coarse:
            for q in range(p * k, (p + 1) * k):
                uniq.append(4 * 4 ** fine + q)
                dens.append(1.0)
        else:
            uniq.append(4 * 4 ** coarse + p)
            dens.append(0.0)
    dens = np.array(dens)
    dens /= np.sum(dens * 4 * np.pi / hp.nside2npix(1 << fine))
    n = len(uniq)
    # r^2-ansatz parameters for a ~Gaussian distance posterior
    return Table({"UNIQ": np.array(uniq, dtype=np.int64), "PROBDENSITY": dens,
                  "DISTMU": np.full(n, mu), "DISTSIGMA": np.full(n, sigma),
                  "DISTNORM": np.full(n, 1 / (mu ** 2 + sigma ** 2))})


def gw_alert(t_gps=T0, far=1e-9, alert_type="PRELIMINARY", moc=None, sid="S170817a"):
    ev = None
    if alert_type != "RETRACTION":
        buf = io.BytesIO()
        (moc if moc is not None else make_moc()).write(buf, format="fits")
        ev = {"time": Time(t_gps, format="gps").utc.isot + "Z", "far": far, "significant": True,
              "instruments": ["H1", "L1", "V1"], "group": "CBC", "pipeline": "gstlal",
              "search": "AllSky", "classification": {"BNS": 0.99},
              "skymap": base64.b64encode(buf.getvalue()).decode()}
    return {"superevent_id": sid, "alert_type": alert_type,
            "time_created": "2017-08-17T12:41:30Z", "event": ev}


def test_moc_decoding():
    moc = make_moc()
    order, ipix = uniq_to_order_ipix(moc["UNIQ"])
    assert set(order) == {3, 6}
    flat = moc_to_flat(moc, max_order=5)        # finer pixels merged
    assert flat["PROB"].sum() == pytest.approx(1, rel=1e-9)
    assert np.isfinite(flat["DISTMU"][flat["PROB"] > 0]).all()
    assert moc_lookup(moc, RA, DEC)["DISTMU"] == 40.0
    assert moc_lookup(moc, RA, DEC)["PROBDENSITY"] > 50     # 1 / order-3 pixel area


def test_gw_alert_in_window_gives_joint_far(tmp_path):
    store = AlertStore(tmp_path)
    store.save(make_kn())
    far_kn = make_kn(); far_kn.name = "elsewhere"; far_kn.ra += 120
    store.save(far_kn)
    res = handle_gw_alert(gw_alert(), store)
    by = {r["external_event"]: r for r in res}
    assert set(by) == {"test", "elsewhere"}       # both windows contain T0
    near, off = by["test"], by["elsewhere"]
    assert near["skymap_overlap"] > 100 and off["skymap_overlap"] == 0
    assert near["spatiotemporal_distance_coinc_far"] < near["spatiotemporal_coinc_far"] < near["temporal_coinc_far"]
    assert near["distance_overlap_valid"] is True and near["gw_map_at_kn"]["DISTMU"] == 40.0
    assert 10 < near["dt_from_first_detection_h"] < 12
    assert (tmp_path / "coinc" / "S170817a__test.json").exists()


def test_mock_superevents_skipped_unless_asked(tmp_path):
    """LVK sends a mock superevent (MS...) every hour on igwn.gwalert outside
    observing runs (seen live on CIT, 2026-11-10): ignored by default."""
    from raven_kn.listener import is_mock
    store = AlertStore(tmp_path)
    store.save(make_kn())
    assert handle_gw_alert(gw_alert(sid="MS261007w"), store) == []
    assert not (tmp_path / "gw" / "MS261007w.json").exists()
    res = handle_gw_alert(gw_alert(sid="MS261007w"), store, include_mock=True)
    assert [r["external_event"] for r in res] == ["test"]
    assert is_mock("TS250101a") and not is_mock("S250818k")


def _moc_b64(moc):
    buf = io.BytesIO()
    moc.write(buf, format="fits")
    return base64.b64encode(buf.getvalue()).decode()


def external_coinc(moc=None):
    return {"gcn_notice_id": 524666471, "ivorn": "ivo://nasa.gsfc.gcn/Fermi#GBM_x",
            "observatory": "Fermi", "search": "GRB", "time_difference": -1.74,
            "time_coincidence_far": 5.3e-11, "time_sky_position_coincidence_far": 1.2e-12,
            "combined_skymap": _moc_b64(moc if moc is not None else make_moc(mu=42.0))}


def test_external_coinc_parsed_kept_and_reported(tmp_path):
    from raven_kn.listener import parse_gw_alert
    msg = {**gw_alert(far=1e-6), "external_coinc": external_coinc()}
    a = parse_gw_alert(msg)
    assert a["external_coinc"]["observatory"] == "Fermi"
    assert a["external_coinc"]["raven_joint_far"] == 1.2e-12
    assert "combined_skymap" not in a["external_coinc"] and a["combined_skymap"] is not None
    assert parse_gw_alert(gw_alert())["external_coinc"] is None

    store = AlertStore(tmp_path)
    store.save(make_kn())
    res = handle_gw_alert(msg, store)[0]
    assert res["raven_external_coinc"]["time_difference"] == -1.74
    assert res["skymap_used"] == "gw" and res["combined_map_at_kn"]["DISTMU"] == 42.0
    assert (tmp_path / "gw" / "S170817a.combined.multiorder.fits").exists()

    # a later update without external_coinc keeps the coincidence
    res2 = handle_gw_alert(gw_alert(far=1e-6, alert_type="UPDATE"), store)[0]
    assert res2["raven_external_coinc"]["raven_joint_far"] == 1.2e-12
    assert store.gw_alerts()[0]["external_coinc_from"] == "previous alert"

    # combined map for the sky factor on request
    res3 = handle_gw_alert(msg, store, use_combined=True)[0]
    assert res3["skymap_used"] == "combined"
    late = add_optical(make_kn(), store, now_gps=T0 + 86400, use_combined=True)[0]
    assert late["skymap_used"] == "combined" and late["raven_external_coinc"]["observatory"] == "Fermi"


def test_gw_alert_outside_window_ignored_and_retraction(tmp_path):
    store = AlertStore(tmp_path)
    store.save(make_kn())
    assert handle_gw_alert(gw_alert(t_gps=T0 - 5 * 86400, sid="S1"), store) == []
    assert (tmp_path / "gw" / "S1.json").exists()
    handle_gw_alert(gw_alert(alert_type="RETRACTION", sid="S1"), store)
    assert not list((tmp_path / "gw").glob("S1.*"))


def test_late_candidate_matched_to_stored_alert(tmp_path):
    store = AlertStore(tmp_path)
    assert handle_gw_alert(gw_alert(), store) == []          # no candidate yet
    res = add_optical(make_kn(), store, now_gps=T0 + 2 * 86400)
    assert len(res) == 1 and res[0]["skymap_overlap"] > 100
    assert add_optical(make_kn(), store, now_gps=T0 + 30 * 86400) == []   # alert too old


def test_grb_notice_attached_and_narrows_window(tmp_path):
    store = AlertStore(tmp_path)
    kn = make_kn(); store.save(kn)
    notice = {"trigger_time": Time(T0 + 1.74, format="gps").utc.isot + "Z",
              "instrument": "BAT", "id": ["x"], "ra": RA + 1.0, "dec": DEC, "ra_dec_error": 3.0}
    assert handle_grb_notice(notice, store) == ["test"]
    kn2 = store.transients()[0]
    assert kn2.grb.gps == pytest.approx(T0 + 1.74, abs=1e-3)
    far = {**notice, "ra": RA + 60}
    kn3 = make_kn(); kn3.name = "other"; store.save(kn3)
    assert handle_grb_notice(far, store) == []
    res = handle_gw_alert(gw_alert(), store)
    w = {r["external_event"]: r["window"] for r in res}
    assert w["test"]["gps_end"] - w["test"]["gps_start"] == pytest.approx(6.0)



def test_grb_before_candidate_is_stored_and_attached_later(tmp_path):
    """Usual order: the GRB notice arrives hours before the optical counterpart."""
    store = AlertStore(tmp_path)
    notice = {"trigger_time": Time(T0 + 1.74, format="gps").utc.isot + "Z",
              "instrument": "BAT", "id": ["x"], "ra": RA + 1.0, "dec": DEC, "ra_dec_error": 3.0}
    assert handle_grb_notice(notice, store) == []            # nothing to attach to yet
    assert len(store.grb_notices()) == 1
    add_optical(make_kn(), store, now_gps=T0 + 86400)
    kn = store.transients()[0]
    assert kn.grb is not None and kn.grb.gps == pytest.approx(T0 + 1.74, abs=1e-3)
    assert "GRB before optical transient" in kn.notes
    other = make_kn(); other.name = "far"; other.ra = RA + 60
    add_optical(other, store, now_gps=T0 + 86400)
    assert next(c for c in store.transients() if c.name == "far").grb is None

GBM_VOEVENT = """<?xml version='1.0' encoding='UTF-8'?>
<voe:VOEvent xmlns:voe="http://www.ivoa.net/xml/VOEvent/v2.0" role="{role}" version="2.0"
  ivorn="ivo://nasa.gsfc.gcn/Fermi#GBM_Gnd_Pos_2017-08-17T12:41:06.47_524666471_0-002">
 <What><Param name="TrigID" value="524666471"/><Param name="Burst_Signif" value="4.8"/></What>
 <WhereWhen><ObsDataLocation><ObservationLocation><AstroCoords coord_system_id="UTC-FK5-GEO">
  <Time unit="s"><TimeInstant><ISOTime>{iso}</ISOTime></TimeInstant></Time>
  <Position2D unit="deg"><Name1>RA</Name1><Name2>Dec</Name2>
   <Value2><C1>{ra}</C1><C2>{dec}</C2></Value2><Error2Radius>11.6</Error2Radius></Position2D>
 </AstroCoords></ObservationLocation></ObsDataLocation></WhereWhen>
</voe:VOEvent>"""


def test_gbm_voevent_attached(tmp_path):
    from raven_kn.listener import parse_grb_notice
    iso = Time(T0 + 1.74, format="gps").utc.isot
    xml = GBM_VOEVENT.format(role="observation", iso=iso, ra=176.8, dec=-39.8)
    n = parse_grb_notice(xml.encode())
    assert n["grb"].instrument == "Fermi-GBM" and n["grb"].graceid == "524666471"
    assert n["err_deg"] == pytest.approx(np.hypot(11.6, 3.7))
    store = AlertStore(tmp_path)
    store.save(make_kn())
    assert handle_grb_notice(GBM_VOEVENT.format(role="test", iso=iso, ra=RA, dec=DEC), store) == []
    # GW170817's GBM ground position is 24 deg from NGC 4993: inside 2 x 12.2 deg
    assert handle_grb_notice(xml, store, err_scale=1.0) == []
    assert handle_grb_notice(xml, store) == ["test"]
    far = GBM_VOEVENT.format(role="observation", iso=iso, ra=RA + 60, dec=DEC)
    kn = make_kn(); kn.name = "other"; store.save(kn)
    assert handle_grb_notice(far, store) == []


LIVE = Path(__file__).parent / "data" / "gcn_live"


@pytest.mark.parametrize("fname,instrument,max_err", [
    ("gcn.classic.voevent.SWIFT_BAT_GRB_POS_ACK.xml", "Swift-BAT", 0.2),
    ("gcn.notices.svom.voevent.eclairs.xml", "SVOM-ECLAIRs", 0.5),
    ("gcn.classic.voevent.FERMI_GBM_GND_POS.msg", "Fermi-GBM", 60.0),
    ("gcn.notices.einstein_probe.wxt.alert.msg", "WXT", 0.5),
    ("gcn.classic.voevent.SWIFT_XRT_POSITION.xml", "Swift-XRT", 0.002),
    ("gcn.notices.svom.voevent.mxt.xml", "SVOM-MXT", 0.1),
])
def test_live_grb_notices_parse(fname, instrument, max_err):
    """Real notices read from GCN Kafka on CIT (2026-11-10; X-ray: 2026-11-13)."""
    g = parse_grb_notice((LIVE / fname).read_bytes())
    assert g["grb"].instrument == instrument
    assert -90 <= g["dec"] <= 90 and 0 <= g["ra"] < 360 and 0 < g["err_deg"] <= max_err
    assert g["grb"].gps > 1.4e9
    if instrument == "Fermi-GBM":
        assert g["err_deg"] >= 3.7                     # systematic added in quadrature



def _moved(xml: bytes, ra: float, dec: float, iso: str) -> str:
    """A real notice put at another position and time."""
    import re
    xml = re.sub(r"<C1>[^<]*</C1>", f"<C1>{ra:.4f}</C1>", xml.decode())
    xml = re.sub(r"<C2>[^<]*</C2>", f"<C2>{dec:.4f}</C2>", xml)
    return re.sub(r"<ISOTime>[^<]*</ISOTime>", f"<ISOTime>{iso}</ISOTime>", xml)


def test_live_xray_notices_belong_to_their_burst():
    """Same trigger number as the burst, and an image time after it: the two
    real XRT notices follow BAT trigger 1519536 by 81 s; MXT gives the burst
    sequence time (Alert_Seq_T0) 131 s before its own."""
    bat = parse_grb_notice((LIVE / "gcn.classic.voevent.SWIFT_BAT_GRB_POS_ACK.xml").read_bytes())
    xrt = parse_grb_notice((LIVE / "gcn.classic.voevent.SWIFT_XRT_POSITION.xml").read_bytes())
    assert xrt["xray"] and not bat["xray"]
    assert xrt["grb"].graceid == bat["grb"].graceid == "1519536"
    assert xrt["grb"].gps - bat["grb"].gps == pytest.approx(80.96, abs=0.01)
    mxt = parse_grb_notice((LIVE / "gcn.notices.svom.voevent.mxt.xml").read_bytes())
    ecl = parse_grb_notice((LIVE / "gcn.notices.svom.voevent.eclairs.xml").read_bytes())
    assert mxt["xray"] and mxt["grb"].graceid == "sb26110812" and mxt["err_deg"] == 0.0212
    assert not ecl["xray"] and ecl["grb"].graceid == "sb26102601"


@pytest.mark.parametrize("burst,xray,order", [
    ("gcn.classic.voevent.SWIFT_BAT_GRB_POS_ACK.xml", "gcn.classic.voevent.SWIFT_XRT_POSITION.xml",
     "burst first"),
    ("gcn.classic.voevent.SWIFT_BAT_GRB_POS_ACK.xml", "gcn.classic.voevent.SWIFT_XRT_POSITION.xml",
     "x-ray first"),
])
def test_xray_position_refines_stored_burst(tmp_path, burst, xray, order):
    """BAT attaches two candidates 2 arcmin apart; XRT keeps the one at its
    position, detaches the other, and the burst time is unchanged."""
    iso = Time(T0 + 1.74, format="gps").utc.isot
    b = _moved((LIVE / burst).read_bytes(), RA + 0.02, DEC, iso)
    x = _moved((LIVE / xray).read_bytes(), RA, DEC, Time(T0 + 83, format="gps").utc.isot)
    store = AlertStore(tmp_path)
    store.save(make_kn())
    off = make_kn(); off.name = "offset"; off.ra = RA + 0.04; store.save(off)
    if order == "burst first":
        assert sorted(handle_grb_notice(b, store)) == ["offset", "test"]
        assert handle_grb_notice(x, store) == ["offset"]          # detached
    else:
        assert handle_grb_notice(x, store) == []                  # no burst time yet
        assert store.grb_notices() == []
        assert handle_grb_notice(b, store) == ["test"]
    kn = {c.name: c for c in store.transients()}
    assert kn["offset"].grb is None
    assert kn["test"].grb.instrument == "Swift-BAT"
    assert kn["test"].grb.gps == pytest.approx(T0 + 1.74, abs=1e-3)   # burst, not image, time
    (n,) = store.grb_notices()
    assert n["position_from"] == "Swift-XRT" and n["ra"] == pytest.approx(RA, abs=1e-4)
    assert n["err_deg"] == pytest.approx(0.0013)
    # a candidate found later is matched with the X-ray position
    late = make_kn(); late.name = "late"; add_optical(late, store, now_gps=T0 + 86400)
    far = make_kn(); far.name = "late_far"; far.ra = RA + 0.04
    add_optical(far, store, now_gps=T0 + 86400)
    kn = {c.name: c for c in store.transients()}
    assert "Swift-XRT position" in kn["late"].notes and kn["late_far"].grb is None
    # a later BAT notice of the same trigger does not undo the X-ray position
    handle_grb_notice(b, store)
    assert store.grb_notices()[0]["position_from"] == "Swift-XRT"
    # the ground-analysis XRT notice of the same trigger replaces the on-board one
    g = (LIVE / "gcn.classic.voevent.SWIFT_XRT_POSITION.ground.xml").read_bytes()
    handle_grb_notice(_moved(g, RA + 0.001, DEC, iso), store)
    (n,) = store.grb_notices()
    assert n["ra"] == pytest.approx(RA + 0.001, abs=1e-4) and n["grb"].gps == pytest.approx(T0 + 1.74, abs=1e-3)


def test_mxt_position_waits_for_its_eclairs_burst(tmp_path):
    iso = Time(T0 + 1.74, format="gps").utc.isot
    store = AlertStore(tmp_path)
    store.save(make_kn())
    # SVOM-MXT position alone: stored, attached to nothing
    m = _moved((LIVE / "gcn.notices.svom.voevent.mxt.xml").read_bytes(), RA, DEC, iso)
    assert handle_grb_notice(m, store) == [] and store.transients()[0].grb is None
    # its ECLAIRs burst (same Burst_Id) then takes the MXT position
    e = _moved((LIVE / "gcn.notices.svom.voevent.eclairs.xml").read_bytes(), RA + 0.1, DEC, iso)
    e = e.replace("sb26102601", "sb26110812")
    assert handle_grb_notice(e, store) == ["test"]
    (n,) = store.grb_notices()
    assert n["grb"].instrument == "SVOM-ECLAIRs" and n["position_from"] == "SVOM-MXT"
    slew = e.replace("_eclairs-wakeup", "_slewing")
    assert parse_grb_notice(slew)["slew"] and handle_grb_notice(slew, store) == []


# ---------------- neutrino alerts (IceCube) ----------------

LIVE = Path(__file__).parent / "data" / "gcn_live"


def test_live_icecube_notices_parse_and_formats_agree():
    j = parse_neutrino_notice((LIVE / "gcn.notices.icecube.gold_bronze_track_alerts.001.json").read_bytes())
    x = parse_neutrino_notice((LIVE / "gcn.classic.voevent.ICECUBE_ASTROTRACK_BRONZE.001.xml").read_bytes())
    assert j["nu"].event_name == "IceCube-261020A" and j["alert_type"] == "initial"
    assert j["nu"].gps == pytest.approx(x["nu"].gps, abs=0.2)
    assert (j["nu"].ra, j["nu"].dec) == pytest.approx((x["nu"].ra, x["nu"].dec), abs=0.01)
    assert j["nu"].err_deg == pytest.approx(x["nu"].err_deg, abs=0.01)
    assert j["nu"].far_hz == pytest.approx(x["nu"].far_hz, rel=0.01)
    assert j["nu"].p_astro == pytest.approx(0.3798)
    upd = parse_neutrino_notice((LIVE / "gcn.notices.icecube.gold_bronze_track_alerts.002.json").read_bytes())
    assert upd["alert_type"] == "update" and upd["nu"].err_deg > j["nu"].err_deg   # systematics added


def _nu_notice(dt_s=-100.0, dra=0.3, err=0.5, alert_type="initial", name="IceCube-170817A"):
    d = json.loads((LIVE / "gcn.notices.icecube.gold_bronze_track_alerts.001.json").read_text())
    d.update(trigger_time=Time(T0 + dt_s, format="gps").utc.isot + "Z", ra=RA + dra, dec=DEC,
             ra_dec_error=err, alert_type=alert_type, event_name=[name])
    return d


def test_neutrino_before_candidate_sets_500s_window(tmp_path):
    store = AlertStore(tmp_path)
    assert handle_neutrino_notice(_nu_notice(), store) == []        # stored, nothing to attach yet
    add_optical(make_kn(), store, now_gps=T0 + 86400)
    kn = store.transients()[0]
    assert kn.neutrino is not None and kn.neutrino.event_name == "IceCube-170817A"
    from raven_kn.treatment.t0 import estimate_window
    w = estimate_window(kn)
    assert w.method == "neutrino" and w.duration == pytest.approx(1000.0)
    assert w.gps_start < T0 < w.gps_end
    far = make_kn(); far.name = "far"; far.ra = RA + 5     # 5 deg away: outside 1.4 x 0.5 deg
    add_optical(far, store, now_gps=T0 + 86400)
    assert next(c for c in store.transients() if c.name == "far").neutrino is None


def test_grb_window_wins_over_neutrino():
    from raven_kn.connection import GRBAssociation, NeutrinoAssociation
    from raven_kn.treatment.t0 import estimate_window
    kn = make_kn()
    kn.neutrino = NeutrinoAssociation(T0 - 100)
    kn.grb = GRBAssociation(T0 + 1.74, "Fermi-GBM")
    assert estimate_window(kn).duration == pytest.approx(6.0)


def test_neutrino_after_candidate_update_and_retraction(tmp_path):
    store = AlertStore(tmp_path)
    store.save(make_kn())
    assert handle_neutrino_notice(_nu_notice(), store) == ["test"]
    upd = _nu_notice(dt_s=-90.0, alert_type="update")
    assert handle_neutrino_notice(upd, store) == ["test"]
    assert store.transients()[0].neutrino.gps == pytest.approx(T0 - 90.0, abs=1e-3)
    other = _nu_notice(name="IceCube-170817B", dt_s=-50)       # a second event leaves the first alone
    assert handle_neutrino_notice(other, store) == []
    assert handle_neutrino_notice(_nu_notice(alert_type="retraction"), store) == ["test"]
    kn = store.transients()[0]
    assert kn.neutrino is None and "retracted" in kn.notes
    assert [n["nu"].event_name for n in store.nu_notices()] == ["IceCube-170817B"]


def test_test_neutrino_notices_ignored(tmp_path):
    store = AlertStore(tmp_path)
    store.save(make_kn())
    d = _nu_notice()
    d["$schema"] = d["$schema"].replace("/icecube/", "/icecube/test/")
    assert handle_neutrino_notice(d, store) == [] and store.nu_notices() == []


# ---------------- KM3NeT alerts and BOOM notices (examples of the GCN schema) ----------------

SCHEMA = Path(__file__).parent / "data" / "gcn_schema"


def test_km3net_examples_parse():
    n = parse_neutrino_notice((SCHEMA / "gcn.notices.km3net.alert.example.json").read_bytes())
    nu = n["nu"]
    assert (nu.instrument, nu.event_name) == ("KM3NeT", "KM3-240901A")
    assert (nu.ra, nu.dec, nu.err_deg) == pytest.approx((10.82, 20.01, 0.9))     # 90 % radius
    assert nu.far_hz == pytest.approx(8.029e-8) and nu.p_astro is None
    assert nu.gps == pytest.approx(Time("2024-09-01T01:16:47", scale="utc").gps, abs=1e-3)
    assert n["alert_type"] == "initial" and n["role"] is None
    m = parse_neutrino_notice((SCHEMA / "gcn.notices.km3net.alert.multiplet.example.json").read_bytes())
    assert m["nu"].event_name == "KM3-240901B" and m["nu"].err_deg == pytest.approx(0.41)


def test_km3net_alert_attached_and_test_ignored(tmp_path):
    store = AlertStore(tmp_path)
    d = json.loads((SCHEMA / "gcn.notices.km3net.alert.example.json").read_text())
    d.update(trigger_time=Time(T0 - 100, format="gps").utc.isot + "Z", ra=RA + 0.3, dec=DEC)
    assert handle_neutrino_notice({**d, "alert_tense": "test"}, store) == []
    assert store.nu_notices() == []
    assert handle_neutrino_notice(d, store) == []
    add_optical(make_kn(), store, now_gps=T0 + 86400)
    kn = store.transients()[0]
    assert kn.neutrino.instrument == "KM3NeT" and kn.neutrino.event_name == "KM3-240901A"
    assert handle_neutrino_notice({**d, "alert_type": "retraction"}, store) == ["test"]
    assert store.transients()[0].neutrino is None


def test_boom_example_parses():
    from raven_kn.boom import parse_boom_alert
    (rec,) = parse_boom_alert((SCHEMA / "gcn.notices.boom.alert.example.json").read_bytes())
    kn = rec["optical"]
    assert (kn.name, kn.ra, kn.dec) == ("ZTF25acffkdr", pytest.approx(150.175649), pytest.approx(15.2832185))
    assert len(kn.detections) == 6 and len(kn.upper_limits) == 1
    lim, first = kn.upper_limits[0], kn.first_detection
    assert (lim.band, lim.survey, lim.mag) == ("o", "ATLAS", 19.53)
    assert (first.band, first.survey, first.mag, first.mag_err) == ("g", "ZTF", 18.1, 0.02)
    assert first.mjd == pytest.approx(Time("2025-11-28T10:07:08.003", scale="utc").mjd)
    assert {p.band for p in kn.photometry} == {"o", "g", "r", "z"}
    assert kn.kn_score is None and rec["scores"] == {"Type II": 0.9}
    assert rec["crossmatch"][0]["ref_ID"] == "S251117bs" and not rec["test"]


def test_boom_notice_stored_merged_and_matched(tmp_path):
    from raven_kn.boom import handle_boom_alert
    store = AlertStore(tmp_path)
    d = json.loads((SCHEMA / "gcn.notices.boom.alert.example.json").read_text())
    tg = d["data"]["targets"][0]
    tg["classification_scores"]["Kilonova"] = 0.7
    # a GRB 100 s before the first detection, at the position of the transient
    first = Time("2025-11-28T10:07:08.003", scale="utc")
    handle_grb_notice({"trigger_time": (first - 100 * u.s).isot + "Z", "ra": tg["ra"], "dec": tg["dec"],
                       "ra_dec_error": 0.5, "instrument": "BAT", "id": "GRB-x"}, store)
    assert handle_boom_alert({**d, "alert_tense": "test"}, store) == [] and store.transients() == []
    assert handle_boom_alert(d, store) == ["ZTF25acffkdr"]
    kn = store.transients()[0]
    assert kn.source == "BOOM GCN notice" and kn.kn_score == 0.7 and len(kn.photometry) == 7
    assert kn.grb is not None and kn.grb.graceid == "GRB-x"          # matched by RAVEN-KN's own rule
    assert "cross-matched with GW LVK S251117bs" in kn.notes and "Type II 0.9" in kn.notes
    # the same notice again, times rounded differently, and one new point
    for r in d["data"]["photometry"]:
        r["observation_start"] = r["observation_start"][:19] + "Z"
    d["data"]["photometry"].append({"event_name": "ZTF25acffkdr", "observation_start": "2025-12-01T09:00:00Z",
                                    "instrument": "ZTF", "filter": "ztfg", "mag": 18.4, "mag_error": 0.05})
    assert handle_boom_alert(d, store) == ["ZTF25acffkdr"]
    kn = store.transients()[0]
    assert len(kn.photometry) == 8 and kn.notes.count("BOOM:") == 1 and kn.grb.graceid == "GRB-x"


def test_listen_leaves_out_topics_the_broker_does_not_have():
    from types import SimpleNamespace
    from raven_kn.listener import _topics_on_broker

    class C:
        def __init__(self, topics):
            self.t = topics

        def list_topics(self, timeout):
            if self.t is None:
                raise RuntimeError("no broker")
            return SimpleNamespace(topics={t: None for t in self.t})
    want = ["igwn.gwalert", "gcn.notices.km3net.alert"]
    assert _topics_on_broker(C(["igwn.gwalert", "other"]), want) == ["igwn.gwalert"]
    assert _topics_on_broker(C(None), want) == want and _topics_on_broker(C([]), want) == want
