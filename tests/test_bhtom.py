"""An optical transient sent to BHTOM once, by a person or by the service; its photometry read back."""
import json

from raven_kn import bhtom
from raven_kn.connection import OpticalTransient, PhotometryPoint
from raven_kn.listener import AlertStore


class Answer:
    def __init__(self, status=200, data=None, text=""):
        self.status_code, self._data, self.text = status, data, text

    def json(self):
        return self._data


class Session:
    """A BHTOM that knows the targets of ``there`` and records what it is asked."""

    def __init__(self, there=(), photometry="", fail=False):
        self.there, self.text, self.fail, self.calls = list(there), photometry, fail, []

    def post(self, url, json=None, timeout=None, headers=None):
        assert headers["Authorization"] == "Token secret"
        self.calls.append((url.rsplit("/", 2)[1], json))
        if self.fail:
            return Answer(500, text="server error")
        if url.endswith("/getTargetList/"):
            return Answer(data={"data": [{"name": n} for n in self.there]})
        if url.endswith("/createTarget/"):
            return Answer(data={"status": "ok"})
        return Answer(text=self.text)


def store_with(tmp_path, name="AT2026abc"):
    store = AlertStore(tmp_path, source="t")
    kn = OpticalTransient(name=name, ra=197.45, dec=-23.38, photometry=[
        PhotometryPoint(mjd=61000.5, band="ps1::r", mag=18.2, mag_err=0.05, survey="ZTF"),
        PhotometryPoint(mjd=61000.1, band="ps1::r", mag=20.5, upper_limit=True, survey="ZTF")])
    store.save(kn)
    return store


def con(session):
    return bhtom.BHTOMConnector(token="secret", url="https://bhtom.test", session=session)


def test_sent_once_with_what_the_public_sees(tmp_path):
    store, s = store_with(tmp_path), Session()
    rec = bhtom.send(store, "AT2026abc", reasons=["optical transient confirmed as a kilonova (light curve)"],
                     connector=con(s))
    assert rec["status"] == "created" and rec["by"] == "person" and rec["target"] == "AT2026abc"
    assert [c[0] for c in s.calls] == ["getTargetList", "createTarget"]
    body = s.calls[1][1]
    assert body["name"] == "AT2026abc" and body["ra"] == 197.45 and body["classification"] == "Unknown"
    assert body["importance"] == bhtom.IMPORTANCE and body["cadence"] == bhtom.CADENCE
    assert body["discovery_date"].startswith("2025-11-21T12:00")          # the first detection, not the limit
    assert "kilonova candidate. KNOWN: first detected 2025-11-21 12:00 UTC at 18.2 (r)" in body["description"]
    assert "optical transient confirmed as a kilonova (light curve)" in body["description"]
    assert "secret" not in json.dumps(bhtom.stored(tmp_path, "AT2026abc"))
    again = bhtom.send(store, "AT2026abc", connector=con(s))
    assert again["time"] == rec["time"] and len(s.calls) == 2              # not sent twice


def test_a_target_already_there_is_adopted(tmp_path):
    store, s = store_with(tmp_path), Session(there=["Gaia26xyz"])
    rec = bhtom.send(store, "AT2026abc", connector=con(s))
    assert rec["status"] == "adopted" and rec["target"] == "Gaia26xyz"
    assert [c[0] for c in s.calls] == ["getTargetList"]


def test_a_failure_is_recorded_and_can_be_sent_again(tmp_path):
    store = store_with(tmp_path)
    rec = bhtom.send(store, "AT2026abc", connector=con(Session(fail=True)))
    assert rec["status"] == "error" and "500" in rec["note"]
    assert bhtom.send(store, "AT2026abc", connector=con(Session()))["status"] == "created"


def test_photometry_read_back_and_marked_once_in_the_transient(tmp_path):
    store = store_with(tmp_path)
    text = ("MJD;Magnitude;Error;Facility;Filter;Observer\n"
            "61001.25;18.90;0.04;ROAD;GaiaSP(r);someone\n"
            "61002.25;19.80;0.06;LCO 1m;GaiaSP(g);other\n"
            "52896.14;17.10;0.03;ATLAS;ATLAS(o);\n"
            "not a line\n")
    s = Session(photometry=text)
    assert bhtom.refresh(tmp_path, "AT2026abc", connector=con(s)) is None      # never sent: nothing asked
    bhtom.send(store, "AT2026abc", connector=con(s))
    rec = bhtom.refresh(tmp_path, "AT2026abc", connector=con(s))
    assert [(p["facility"], p["band"], p["mag"]) for p in rec["photometry"]] == \
        [("ATLAS", "atlaso", 17.1), ("ROAD", "ps1::r", 18.9), ("LCO 1m", "ps1::g", 19.8)]
    assert [bhtom.band_of(f) for f in ("ATLAS(c)", "GALEX(NUV)", "WISE(W1)", "V", "SDSS(i)")] == \
        ["atlasc", "GALEX(NUV)", "WISE(W1)", "V", "ps1::i"]
    n = len(s.calls)
    bhtom.refresh(tmp_path, "AT2026abc", max_age_h=6, connector=con(s))
    assert len(s.calls) == n                                                # read a moment ago: not asked
    kn = store.transients()[0]
    assert not any(p["accepted"] for p in bhtom.reported(tmp_path, kn))
    assert [p["archival"] for p in bhtom.reported(tmp_path, kn)] == [True, False, False]   # 2003: a survey archive
    kn.photometry.append(PhotometryPoint(mjd=61001.25, band="ps1::r", mag=18.9, mag_err=0.04, survey="BHTOM ROAD"))
    assert [p["accepted"] for p in bhtom.reported(tmp_path, kn)] == [False, True, False]


def test_automatic_sends_only_what_becomes_a_candidate_after_it_is_switched_on(tmp_path):
    store, s = store_with(tmp_path), Session()
    store_with(tmp_path, "AT2026new")
    old = {"id": "optical:AT2026abc", "optical": "AT2026abc", "candidate": True, "reasons": ["two types linked"]}
    new = {"id": "optical:AT2026new", "optical": "AT2026new", "candidate": True, "reasons": []}
    nothing = {"id": "gw:S1", "optical": None, "candidate": True}
    assert bhtom.auto_send(store, [old, nothing], connector=con(s)) == [] and not s.calls   # the first look
    assert bhtom.auto_send(store, [old, {**new, "candidate": False}], connector=con(s)) == []
    out = bhtom.auto_send(store, [old, new, nothing], connector=con(s))
    assert [r["optical"] for r in out] == ["AT2026new"] and out[0]["by"] == "automatic"
    assert bhtom.stored(tmp_path, "AT2026abc") is None
    assert bhtom.auto_send(store, [old, new], connector=con(s)) == [] and len(s.calls) == 2


def test_nothing_without_a_token(tmp_path, monkeypatch):
    monkeypatch.delenv("BHTOM_TOKEN", raising=False)
    monkeypatch.setenv("RAVEN_KN_BHTOM_AUTO", "1")
    assert not bhtom.configured() and not bhtom.automatic()
    assert bhtom.auto_send(store_with(tmp_path), [{"id": "a", "optical": "AT2026abc", "candidate": True}]) == []
    assert bhtom.refresh_all(tmp_path) == 0


def test_service_sends_on_request_and_shows_the_record(tmp_path, monkeypatch):
    import threading
    import urllib.error
    import urllib.request
    from raven_kn.serve import make_server
    store_with(tmp_path)
    srv = make_server(tmp_path, "127.0.0.1", 0, token="pub-token")
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{srv.server_address[1]}"

    def ask(path, method="GET", mine=None):
        req = urllib.request.Request(base + path, method=method, data=b"{}" if method == "POST" else None,
                                     headers={"Authorization": "Bearer pub-token",
                                              **({"X-BHTOM-Token": mine} if mine else {})})
        try:
            with urllib.request.urlopen(req) as r:
                return r.status, json.loads(r.read())
        except urllib.error.HTTPError as e:
            return e.code, json.loads(e.read())
    used = []

    def connector(token=None, **kw):
        used.append(token)
        return con_for(token)

    real = bhtom.BHTOMConnector

    def con_for(token):                    # a BHTOM that knows one account
        class One(Session):
            def post(self, url, json=None, timeout=None, headers=None):
                if headers["Authorization"] != "Token secret":
                    return Answer(401, text="Invalid token.")
                return super().post(url, json, timeout, headers)
        return real(token=token, url="https://bhtom.test", session=One())
    try:
        monkeypatch.setenv("BHTOM_TOKEN", "secret")                         # the machine has one
        assert ask("/api/health")[1]["bhtom"] == {"configured": True, "automatic": False}
        monkeypatch.setattr(bhtom, "BHTOMConnector", connector)
        state = ask("/api/optical")[1]["optical"][0]["bhtom_state"]            # what the BHTOM tab shows, in short
        code, out = ask("/api/optical/AT2026abc/bhtom", "POST")
        assert code == 403 and "your BHTOM token" in out["error"] and not used   # a reading token is not enough
        assert ask("/api/optical/AT2026abc/bhtom", "POST", mine="wrong")[0] == 403    # BHTOM refuses it
        assert ask("/api/optical/nothing/bhtom", "POST", mine="secret")[0] == 404
        code, out = ask("/api/optical/AT2026abc/bhtom", "POST", mine="secret")
        assert code == 200 and out["bhtom"]["status"] == "created" and out["bhtom"]["by"] == "person"
        assert used == ["wrong", "secret", "secret"]                               # the sender's token, not the machine's
        assert ask("/api/optical")[1]["optical"][0]["bhtom_state"] != state     # sent: the application reads the page again
        detail = ask("/api/optical/AT2026abc")[1]
        assert detail["bhtom"]["target"] == "AT2026abc"
        assert detail["bhtom_advice"]["send"] is False and len(detail["bhtom_advice"]["checks"]) == 5
        assert "secret" not in "".join(p.read_text() for p in tmp_path.rglob("*") if p.is_file())
    finally:
        srv.shutdown()
        srv.server_close()


def test_advice_check_by_check():
    from datetime import datetime, timezone
    now = datetime(2025, 11, 22, 12, tzinfo=timezone.utc)                    # a day after MJD 61000.5
    kn = {"name": "AT1", "photometry": [{"mjd": 61000.5, "mag": 18.2, "upper_limit": False},
                                        {"mjd": 61001.4, "mag": 22.0, "upper_limit": True}]}
    a = bhtom.advise(kn, None, None, now)
    assert not a["send"] and [c["key"] for c in a["checks"] if not c["ok"]] == ["reason"]
    assert a["summary"] == "Not advised: not linked to anything."
    fading = {"kilonova_evidence": {"confirmed": False, "max_decline_mag_per_day": 0.7}}
    a = bhtom.advise(kn, fading, None, now)
    assert a["send"] and "fades by 0.70 mag/day" in a["summary"] and (a["importance"], a["cadence"]) == (8.0, 1.0)
    gw = {"members": [{"type": "gw", "name": "S250101a", "classification": {"BNS": 0.9}}]}
    a = bhtom.advise(kn, None, gw, now)
    assert a["send"] and "S250101a" in a["summary"] and (a["importance"], a["cadence"]) == (10.0, 0.25)
    # recent from the first alert of its follow-up, not from its detections
    early = {**gw, "time": "2025-11-14T12:00:00Z", "origin_name": "S250101a"}
    a = bhtom.advise(kn, None, early, now)
    assert not a["send"] and [c["detail"] for c in a["checks"] if c["key"] == "recent"] == \
        ["8.0 days since the first alert of its follow-up (S250101a) (limit 6)"]
    assert [c["detail"] for c in bhtom.advise(kn, None, None, now)["checks"] if c["key"] == "recent"] == \
        ["1.0 days since its first detection (limit 6)"]
    wide = {"members": [{"type": "optical", "attached": [{"to": "grb:1", "sky_fraction": 0.2}]}]}
    near = {"members": [{"type": "optical", "attached": [{"to": "grb:1", "sky_fraction": 0.0001}]}]}
    assert not bhtom.advise(kn, None, wide, now)["send"] and bhtom.advise(kn, None, near, now)["send"]
    # each of the other conditions alone stops it
    faint = {**kn, "photometry": [{"mjd": 61000.5, "mag": 21.3, "upper_limit": False}]}
    old = datetime(2025, 12, 1, tzinfo=timezone.utc)
    for case, key in ((bhtom.advise(faint, fading, None, now), "bright"), (bhtom.advise(kn, fading, None, old), "recent"),
                      (bhtom.advise({**kn, "classification": "SN Ia"}, fading, None, now), "class"),
                      (bhtom.advise(kn, fading, {"too_far": True}, now), "reach"),
                      (bhtom.advise({**kn, "redshift": {"z": 0.3}}, {**fading, "detectability": {"worth_search": False}},
                                    None, now), "reach")):
        assert not case["send"] and [c["key"] for c in case["checks"] if not c["ok"]] == [key]
    assert bhtom.advise({**kn, "classification": "Kilonova"}, fading, None, now)["send"]
    # out of reach only by an assumed distance: not held against it
    assert bhtom.advise(kn, {**fading, "detectability": {"worth_search": False}}, None, now)["send"]
    assert [c["key"] for c in bhtom.advise({"name": "x"}, None, None, now)["checks"] if not c["ok"]] == ["bright", "recent", "reason"]


def test_a_target_bhtom_already_follows_is_found_without_sending(tmp_path):
    store = store_with(tmp_path)
    nothing, there = Session(), Session(there=["Gaia26xyz"], photometry="61001.25;18.90;0.04;ROAD;GaiaSP(r);someone\n")
    rec = bhtom.look(store, "AT2026abc", connector=con(nothing))
    assert rec["status"] == "none" and rec["looked"] and [c[0] for c in nothing.calls] == ["getTargetList"]
    bhtom.look(store, "AT2026abc", max_age_h=6, connector=con(nothing))
    assert len(nothing.calls) == 1                                          # asked a moment ago
    rec = bhtom.look(store, "AT2026abc", connector=con(there))              # somebody added it meanwhile
    assert rec["status"] == "adopted" and rec["by"] == "found" and rec["target"] == "Gaia26xyz"
    assert [c[0] for c in there.calls] == ["getTargetList"]                 # nothing created
    assert len(bhtom.refresh(tmp_path, "AT2026abc", connector=con(there))["photometry"]) == 1
    bhtom.look(store, "AT2026abc", connector=con(there))
    assert sum(c[0] == "getTargetList" for c in there.calls) == 1           # found: not asked again
    assert bhtom.send(store, "AT2026abc", connector=con(there))["by"] == "found"     # and not sent on top


def test_looked_at_and_none_found_can_still_be_sent(tmp_path):
    store, s = store_with(tmp_path), Session()
    bhtom.look(store, "AT2026abc", connector=con(s))
    rec = bhtom.send(store, "AT2026abc", connector=con(s))
    assert rec["status"] == "created" and rec["looked"]
    assert bhtom.look(store, "AT2026abc", connector=con(Session(fail=True)))["status"] == "created"


def test_every_transient_of_the_store_is_looked_at_a_few_at_a_time(tmp_path, monkeypatch):
    store = store_with(tmp_path, "A")
    for n in ("B", "C"):
        store_with(tmp_path, n)
    s = Session(there=["Gaia26xyz"])
    monkeypatch.setenv("BHTOM_TOKEN", "secret")
    monkeypatch.setattr(bhtom, "BHTOMConnector", lambda *a, **k: real(token="secret", url="https://bhtom.test", session=s))
    monkeypatch.setattr(bhtom, "LOOKS_PER_CHECK", 2)
    assert bhtom.look_all(store, ["A", "B", "C"]) == 2 and len(s.calls) == 2       # two now
    assert bhtom.look_all(store, ["A", "B", "C"]) == 1 and len(s.calls) == 3       # the third at the next look
    assert bhtom.look_all(store, ["A", "B", "C"]) == 0 and len(s.calls) == 3       # all known
    assert all(bhtom.stored(tmp_path, n)["by"] == "found" for n in "ABC")


real = bhtom.BHTOMConnector


def test_message_says_what_is_known_and_what_is_missing():
    one = {"name": "AT1", "photometry": [{"mjd": 61000.5, "mag": 18.2, "band": "ps1::r", "upper_limit": False}]}
    m = bhtom.message(one, {"kilonova_evidence": {"confirmed": False, "n_epochs": 1}},
                      {"reasons": ["GW alert in the merger-time window of the optical transient"]})
    known, missing = m.split(" MISSING: ")
    assert "first detected 2025-11-21 12:00 UTC at 18.2 (r)" in known and "GW alert in the merger-time window" in known
    for need in ("a second epoch at least 6 hours", "a blue and a red band", "a host redshift", "a spectrum"):
        assert need in missing
    two = {**one, "redshift": {"z": 0.0098}, "classification": "Kilonova", "photometry": one["photometry"] + [
        {"mjd": 61001.5, "mag": 19.0, "band": "ps1::r", "upper_limit": False}]}
    ev = {"confirmed": True, "by": ["light curve"], "n_epochs": 2, "max_decline_mag_per_day": 0.8,
          "max_reddening_mag_per_day": 0.4}
    m = bhtom.message(two, {"kilonova_evidence": ev, "distance_inclination": {
        "distance_informed": True, "luminosity_distance_mpc": {"median": 41.0, "lower": 38.0, "upper": 44.0}}})
    assert "2 detections in r" in m and "distance 41 Mpc (38 to 44), z = 0.0098" in m and "passes the kilonova test" in m
    assert m.split(" MISSING: ")[1] == "photometry in several bands until it has faded."
    nothing = bhtom.message({"name": "GRB1-OT", "photometry": []})
    assert "no photometry held by the pipeline" in nothing and "any detection with its magnitude" in nothing
    assert len(bhtom.message({**one, "name": "x" * 3000})) == bhtom.MESSAGE_MAX
    assert bhtom.advise(one, None, None)["message"] == bhtom.message(one, None, None)


def test_followup_of_any_optical_transient_of_it():
    from raven_kn.serve import followup_of
    grb = {"optical": "ZTF-A", "time": "2026-12-08T16:22:00Z",
           "members": [{"type": "grb", "id": "818439723"}, {"type": "optical", "id": "ZTF-A"},
                       {"type": "optical", "id": "ZTF-B"}]}                    # two attached to one GRB
    alone = {"optical": "ZTF-C", "members": [{"type": "optical", "id": "ZTF-C"}]}
    assert followup_of([alone, grb], "ZTF-B") is grb                          # not only the first one
    assert followup_of([alone, grb], "ZTF-C") is alone and followup_of([grb], "nothing") is None
