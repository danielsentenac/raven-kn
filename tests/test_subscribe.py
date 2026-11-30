"""Mails about the candidates: addresses, what changed, the watch, the service."""
import json
import threading
import urllib.error
import urllib.request

import pytest

from raven_kn.listener import AlertStore, add_optical, handle_gw_alert
from raven_kn.serve import Store, make_server
from raven_kn.subscribe import CandidateWatch, changes, compose, snapshot, subscribe, subscribers, subscription
from test_listener import gw_alert
from test_pipeline import T0, make_kn


class Outbox(list):
    def __call__(self, subject, body, to=None):
        self.append((to, subject, body))
        return True


def test_addresses_are_set_changed_and_removed(tmp_path):
    out = Outbox()
    s = subscribe(tmp_path, " Someone@Example.org ", True, False, mail=out)
    assert s["email"] == "someone@example.org" and s["new"] and not s["updates"] and s["mailed"]
    assert "each new candidate" in out[-1][2] and out[-1][0] == "someone@example.org"
    assert (tmp_path / "subscribers.json").stat().st_mode & 0o077 == 0
    since = s["since"]
    s = subscribe(tmp_path, "someone@example.org", True, True, lvk=True, mail=out)
    assert s["updates"] and s["since"] == since and subscribers(tmp_path)["someone@example.org"]["lvk"]
    assert subscription(tmp_path, "other@example.org") == {"email": "other@example.org", "new": False,
                                                           "updates": False, "since": None}
    subscribe(tmp_path, "someone@example.org", False, False, mail=out)
    assert subscribers(tmp_path) == {} and "stopped" in out[-1][1]
    for bad in ("", "no-at-sign", "a@b", "x y@example.org", "a@b.c\nBcc: z@example.org"):
        with pytest.raises(ValueError):
            subscribe(tmp_path, bad, True, True, mail=out)


def _fu(fid, candidate, members, steps=None, ready=False, reasons=("two detection types",)):
    return {"id": fid, "title": fid.upper(), "candidate": candidate, "ready": ready, "origin": "gw",
            "origin_name": "S1", "time": "2026-11-30T00:00:00Z", "notes": [],
            "members": [{"key": m, "type": m.split(":")[0], "name": m.split(":")[1]} for m in members],
            "reasons": list(reasons) if candidate else [],
            "steps": [{"label": k, "status": v, "detail": ""} for k, v in (steps or {}).items()]}


def test_changes_between_two_looks():
    a = snapshot([_fu("gw:S1", True, ["gw:S1"]), _fu("optical:X", False, ["optical:X"], {"Search decision": "pending"})])
    assert changes(a, a) == []
    # the optical transient joins the GW alert: the same candidate under another id, not a new one
    b = snapshot([_fu("optical:X", True, ["optical:X", "gw:S1"], {"Search decision": "held"})])
    (c,) = changes(a, b)
    assert c["kind"] == "update" and "Alert added: optical X" in c["lines"]
    # a step changes status, it becomes ready; a detail alone says nothing
    c2 = snapshot([_fu("optical:X", True, ["optical:X", "gw:S1"], {"Search decision": "done"}, ready=True)])
    (c,) = changes(b, c2)
    assert c["kind"] == "update" and "Search decision: held -> done" in c["lines"] and any("ready" in x for x in c["lines"])
    d = json.loads(json.dumps(c2))
    d["optical:X"]["steps"]["Search decision"][1] = "12 photometry points"
    assert changes(c2, d) == []
    # a new candidate, and one that stops being one
    e = snapshot([_fu("optical:X", False, ["optical:X", "gw:S1"]), _fu("gw:S2", True, ["gw:S2"])])
    kinds = {x["title"]: (x["kind"], x["lines"][0]) for x in changes(c2, e)}
    assert kinds["GW:S2"][0] == "new" and kinds["OPTICAL:X"] == ("update", "No longer a candidate.")
    assert changes(e, {})[0]["lines"] == ["No longer a candidate: its alerts are no longer in the store."]
    ch = changes(c2, e)
    assert compose(ch, False, False) is None
    assert compose(ch, True, False)[0] == "[RAVEN-KN] New candidate: GW:S2"
    assert compose(ch, True, True)[0] == "[RAVEN-KN] 1 new candidate, 1 candidate update"


def test_watch_mails_new_candidates_and_updates_by_choice(tmp_path):
    out = Outbox()
    store = AlertStore(tmp_path, source="t")
    add_optical(make_kn(), store, now_gps=T0 + 86400)                # an optical transient alone: no candidate
    subscribe(tmp_path, "new@example.org", True, False, mail=lambda *a, **k: True)
    subscribe(tmp_path, "upd@example.org", False, True, mail=lambda *a, **k: True)
    watch = CandidateWatch(Store(tmp_path), mail=out, journal=store.journal)
    assert watch.check() == 0 and watch.check() == 0                 # first look records, nothing changed since
    handle_gw_alert(gw_alert(), store)                               # BNS alert in its window: a candidate
    assert watch.check() == 1
    to, subject, body = out[-1]
    assert to == "new@example.org" and subject == "[RAVEN-KN] New candidate: GW S170817a"
    assert "optical test" in body and "Why it is a candidate" in body and "Settings, Email alerts" in body
    assert watch.check() == 0
    handle_gw_alert(gw_alert(alert_type="RETRACTION"), store)
    assert watch.check() == 1 and out[-1][0] == "upd@example.org" and "Candidate update" in out[-1][1]
    log = (tmp_path / "journal" / "t.jsonl").read_text()
    assert "subscribers_mailed" in log and "example.org" not in log   # no address in the journal


def test_service_sets_and_gives_a_subscription(tmp_path, monkeypatch):
    import raven_kn.subscribe as sub
    out = Outbox()
    monkeypatch.setattr(sub.subscribe, "__defaults__", (False, out))
    AlertStore(tmp_path, source="t")
    srv = make_server(tmp_path, "127.0.0.1", 0, token="pub", lvk_token="lvk")
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{srv.server_address[1]}/api/subscription"

    def call(token="pub", body=None, query=""):
        req = urllib.request.Request(base + query, data=json.dumps(body).encode() if body is not None else None,
                                     headers={"Authorization": f"Bearer {token}"})
        with urllib.request.urlopen(req) as r:
            return json.loads(r.read())["subscription"]
    try:
        assert call(query="?email=me@example.org")["new"] is False
        s = call("lvk", {"email": "me@example.org", "new": True, "updates": True})
        assert s["new"] and s["updates"] and s["mailed"] and out[-1][0] == "me@example.org"
        assert subscribers(tmp_path)["me@example.org"]["lvk"] is True
        assert call(query="?email=me@example.org")["updates"] is True
        for token, body, code in (("wrong", {"email": "me@example.org"}, 401), ("pub", {"email": "nope"}, 400)):
            with pytest.raises(urllib.error.HTTPError) as e:
                call(token, body)
            assert e.value.code == code
        assert call(body={"email": "me@example.org", "new": False, "updates": False})["since"] is None
        assert subscribers(tmp_path) == {}
    finally:
        srv.shutdown()
        srv.server_close()
