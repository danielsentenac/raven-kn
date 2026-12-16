"""Mails about the candidates, for the addresses given from the logbook application.

A user of the application gives an address in its Settings and chooses what
to receive:

* ``new``: a mail when a follow-up becomes a **candidate** (the label of
  :meth:`raven_kn.serve.Store.followups`: two detection types linked, an
  optical transient confirmed as a kilonova, a GW alert likely to involve a
  neutron star, a GRB within reach);
* ``updates``: a mail when the status of a candidate changes: a step of its
  pipeline changes status (host, association, decision, coincidence, request,
  search, parameter estimation), it becomes ready for a targeted search or
  stops being so, an alert joins or leaves it, the reasons that make it a
  candidate change, or it is no longer a candidate.

The service (``raven-kn serve``) looks at the candidates every minute
(:class:`CandidateWatch`), compares them with what it saw last
(``<store>/announce/candidates.json``) and sends one mail per address with
all the changes, through :func:`raven_kn.notify.send_mail` (the local
sendmail). The first look after the service starts on a store never watched
only records the candidates: nothing is mailed about what was already there.

An address subscribed with the LVK token gets the status as that token sees
it (runs on LVK data included); the others the public one.

The addresses are kept in ``<store>/subscribers.json`` (mode 600). They are
never written in the journal, and the service gives the subscription of an
address only to a request that names it.
"""

from __future__ import annotations

import json
import logging
import os
import re
import threading
from pathlib import Path
from typing import Any, Callable, Optional

from .journal import _write_atomic, iso, utcnow
from .notify import send_mail

log = logging.getLogger("raven_kn.subscribe")

MAX_SUBSCRIBERS = 200
_EMAIL = re.compile(r"^[A-Za-z0-9._%+-]{1,64}@[A-Za-z0-9-]+(\.[A-Za-z0-9-]+)+$")
_lock = threading.Lock()
HOW_TO_STOP = ("To change what you receive or to stop: logbook application, Settings, Email alerts.")


# --------------------------------------------------------------------------
# Addresses
# --------------------------------------------------------------------------

def _file(root: str | Path) -> Path:
    return Path(root) / "subscribers.json"


def subscribers(root: str | Path) -> dict[str, dict]:
    """``{address: {"new", "updates", "lvk", "since"}}``."""
    try:
        d = json.loads(_file(root).read_text())
        return d if isinstance(d, dict) else {}
    except (OSError, ValueError):
        return {}


def clean_address(email: Any) -> str:
    """The address in lower case; ValueError if it is not one."""
    a = str(email or "").strip().lower()
    if len(a) > 254 or not _EMAIL.match(a):
        raise ValueError("not an email address")
    return a


def subscription(root: str | Path, email: Any) -> dict:
    """What an address receives (both false: not subscribed)."""
    a = clean_address(email)
    s = subscribers(root).get(a) or {}
    return {"email": a, "new": bool(s.get("new")), "updates": bool(s.get("updates")),
            "since": s.get("since")}


def subscribe(root: str | Path, email: Any, new: bool, updates: bool, lvk: bool = False,
              mail: Callable[..., bool] = send_mail) -> dict:
    """Set what an address receives; both false removes it. A mail tells the
    address what was set (``mailed`` in the answer: whether it was handed to
    the mail system)."""
    a = clean_address(email)
    with _lock:
        subs = subscribers(root)
        had = a in subs
        if new or updates:
            if not had and len(subs) >= MAX_SUBSCRIBERS:
                raise ValueError("too many subscribers")
            subs[a] = {"new": bool(new), "updates": bool(updates), "lvk": bool(lvk),
                       "since": (subs.get(a) or {}).get("since") or iso(utcnow())}
        else:
            subs.pop(a, None)
        f = _file(root)
        _write_atomic(f, json.dumps(subs, indent=1))
        try:
            os.chmod(f, 0o600)
        except OSError:
            pass
    out = subscription(root, a)
    if new or updates:
        what = [w for w, on in (("each new candidate", new), ("each change of status of a candidate", updates)) if on]
        out["mailed"] = bool(mail("[RAVEN-KN] Email alerts set for this address",
                                  "This address was given in the RAVEN-KN logbook application.\n"
                                  f"It will receive a mail for {' and for '.join(what)}.\n\n{HOW_TO_STOP}\n", to=a))
    elif had:
        out["mailed"] = bool(mail("[RAVEN-KN] Email alerts stopped for this address",
                                  "This address will no longer receive mails about the RAVEN-KN candidates.\n", to=a))
    return out


# --------------------------------------------------------------------------
# What changed
# --------------------------------------------------------------------------

def snapshot(followups: list[dict]) -> dict[str, dict]:
    """What is compared from one look to the next, per follow-up id."""
    out = {}
    for f in followups:
        out[f["id"]] = {
            "title": f.get("title"), "candidate": bool(f.get("candidate")), "ready": bool(f.get("ready")),
            "origin": f"{f.get('origin')} {f.get('origin_name')}", "time": f.get("time"),
            "members": {m["key"]: f"{m['type']} {m['name']}" for m in f.get("members") or []},
            "reasons": list(f.get("reasons") or []), "notes": list(f.get("notes") or []),
            "steps": {s["label"]: [s["status"], s.get("detail") or ""] for s in f.get("steps") or []}}
    return out


def _describe(f: dict) -> list[str]:
    lines = [f"Started from: {f['origin']}" + (f", {f['time']}" if f.get("time") else ""),
             "Alerts: " + ", ".join(f["members"].values())]
    lines += ["Why it is a candidate:"] + [f"  - {r}" for r in f["reasons"]]
    if f["steps"]:
        lines += ["Status:"] + [f"  - {k}: {v[0]}" + (f" ({v[1]})" if v[1] else "") for k, v in f["steps"].items()]
    if f["ready"]:
        lines.append("Ready for a targeted search; none was asked for yet.")
    return lines


def _diff(p: dict, f: dict) -> list[str]:
    lines = []
    if f["ready"] != p["ready"]:
        lines.append("Now ready for a targeted search; none was asked for yet." if f["ready"]
                     else "No longer waiting for a targeted search (one was asked for, or the decision changed).")
    for k, (status, detail) in f["steps"].items():
        old = (p["steps"].get(k) or [None])[0]
        if old != status:
            lines.append(f"{k}: {old or 'not there'} -> {status}" + (f" ({detail})" if detail else ""))
    for key, name in f["members"].items():
        if key not in p["members"]:
            lines.append(f"Alert added: {name}")
    for key, name in p["members"].items():
        if key not in f["members"]:
            lines.append(f"Alert removed: {name}")
    for r in f["reasons"]:
        if r not in p["reasons"]:
            lines.append(f"New reason: {r}")
    for r in p["reasons"]:
        if r not in f["reasons"]:
            lines.append(f"Reason that no longer holds: {r}")
    return lines


def changes(prev: dict[str, dict], now: dict[str, dict]) -> list[dict]:
    """``[{"kind": "new" | "update", "title", "lines"}]`` between two
    snapshots. A follow-up is followed through a change of its id (an optical
    transient that joins a GRB becomes the name of the group) by the alerts
    it holds."""
    by_member = {m: pid for pid, p in prev.items() if p["candidate"] for m in p["members"]}
    out, kept = [], set()
    for fid, f in now.items():
        # the candidate it was: under the same id, else the one that held one of its alerts
        pid = fid if fid in prev and prev[fid]["candidate"] else \
            next((by_member[m] for m in f["members"] if m in by_member), fid if fid in prev else None)
        p = prev.get(pid) if pid is not None else None
        if p is not None and p["candidate"]:
            kept.add(pid)
        if f["candidate"] and (p is None or not p["candidate"]):
            out.append({"kind": "new", "title": f["title"], "lines": _describe(f)})
        elif f["candidate"]:
            d = _diff(p, f)
            if d:
                out.append({"kind": "update", "title": f["title"], "lines": d})
        elif p is not None and p["candidate"]:
            out.append({"kind": "update", "title": p["title"],
                        "lines": ["No longer a candidate."] + [f"  - {n}" for n in f["notes"]]
                        + [f"Reason that no longer holds: {r}" for r in p["reasons"] if r not in f["reasons"]]})
    for pid, p in prev.items():
        if p["candidate"] and pid not in kept:
            out.append({"kind": "update", "title": p["title"],
                        "lines": ["No longer a candidate: its alerts are no longer in the store."]})
    return out


def compose(ch: list[dict], want_new: bool, want_updates: bool) -> Optional[tuple[str, str]]:
    """(subject, text) of the mail of an address, None if nothing is for it."""
    mine = [c for c in ch if (c["kind"] == "new" and want_new) or (c["kind"] == "update" and want_updates)]
    if not mine:
        return None
    head = {"new": "New candidate", "update": "Candidate update"}
    if len(mine) == 1:
        subject = f"[RAVEN-KN] {head[mine[0]['kind']]}: {mine[0]['title']}"
    else:
        n = sum(c["kind"] == "new" for c in mine)
        parts = ([f"{n} new candidate{'s' if n > 1 else ''}"] if n else []) + \
                ([f"{len(mine) - n} candidate update{'s' if len(mine) - n > 1 else ''}"] if len(mine) - n else [])
        subject = "[RAVEN-KN] " + ", ".join(parts)
    body = "\n\n".join(f"{head[c['kind']]}: {c['title']}\n" + "\n".join(c["lines"]) for c in mine)
    return subject, (body + f"\n\nSent by the RAVEN-KN service on {os.uname().nodename}. Nothing was started: "
                     f"see the logbook application.\n{HOW_TO_STOP}\n")


# --------------------------------------------------------------------------
# The watch
# --------------------------------------------------------------------------

class CandidateWatch:
    """Compares the candidates of a :class:`raven_kn.serve.Store` with those
    of the last look and mails the changes to the subscribers."""

    def __init__(self, store: Any, lvk: bool = False, mail: Callable[..., bool] = send_mail,
                 journal: Any = None):
        self.store, self.lvk, self.mail, self.journal = store, lvk, mail, journal
        self.path = Path(store.root) / "announce" / "candidates.json"

    def _seen(self) -> dict:
        try:
            return json.loads(self.path.read_text())
        except (OSError, ValueError):
            return {}

    def check(self) -> int:
        """One look. Returns the number of mails handed to the mail system."""
        seen, sent, n_changes = self._seen(), 0, 0
        subs = subscribers(self.store.root)
        for scope in ("public", "lvk") if self.lvk else ("public",):
            fu = self.store.followups(scope == "lvk")
            if scope == "public":                     # what goes to BHTOM is what the public sees
                from . import bhtom
                bhtom.look_all(self.store, self.store.optical_names(), journal=self.journal)   # already followed?
                bhtom.auto_send(self.store, fu, journal=self.journal)
                bhtom.refresh_all(self.store.root)
            now = snapshot(fu)
            first = scope not in seen
            ch = [] if first else changes(seen[scope], now)
            seen[scope] = now
            if scope == "public":
                n_changes = len(ch)
            for a, s in subs.items() if ch else ():
                if (scope == "lvk") != bool(s.get("lvk") and self.lvk):
                    continue
                m = compose(ch, bool(s.get("new")), bool(s.get("updates")))
                if m and self.mail(m[0], m[1], to=a):
                    sent += 1
        self.path.parent.mkdir(parents=True, exist_ok=True)
        _write_atomic(self.path, json.dumps(seen, separators=(",", ":")))
        if sent and self.journal is not None:
            self.journal.log("subscribers_mailed", f"candidates: {n_changes} change{'s' if n_changes != 1 else ''} "
                             f"mailed to {sent} address{'es' if sent != 1 else ''}", changes=n_changes, mails=sent)
        return sent

    def run(self, interval_s: float, stop: threading.Event) -> None:
        while not stop.is_set():
            try:
                self.check()
            except Exception:                          # the watch must never stop the service
                log.exception("candidate watch failed")
            stop.wait(interval_s)
