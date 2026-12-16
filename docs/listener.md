# Real-time listener

`raven-kn listen` subscribes to GCN Kafka and matches every incoming alert against a store of kilonova
optical transients, in both time orders: an alert after an optical transient, or an optical transient after an alert.

```bash
export GCN_CLIENT_ID=... GCN_CLIENT_SECRET=...   # from gcn.nasa.gov; pip install gcn-kafka
raven-kn listen --store kn_store/                 # GW alerts, GRB notices, neutrino alerts, circulars
raven-kn add optical.json --store kn_store/     # add or update an optical transient
```

## What it does with each message

| Message | Topic | Action |
|---|---|---|
| GW alert | `igwn.gwalert` | Decodes the multi-order sky map in the alert. For every stored optical transient whose window contains the merger time, computes the joint FAR and writes `kn_store/coinc/<superevent>__<optical>.json`. Updates replace the stored alert; retractions delete it. |
| GRB notice, unified JSON | Swift-BAT GUANO, Einstein Probe WXT, SVOM-ECLAIRs | Stored, and attached to optical transients within 2× the error radius whose first detection follows within 3 days; their window becomes [−5, +1] s around the GRB. |
| GRB notice, VOEvent | Fermi-GBM flight / ground / final positions, Swift-BAT positions | Same, with the 3.7° GBM systematic error added. |
| X-ray afterglow position, VOEvent | Swift-XRT (`gcn.classic.voevent.SWIFT_XRT_POSITION`), SVOM-MXT (`gcn.notices.svom.voevent.mxt`) | Replaces the position of the stored Swift-BAT or SVOM-ECLAIRs burst with the same trigger number; the burst time is kept. Optical transients are matched again within 2× the X-ray radius; one that the listener had attached to this burst and that lies outside is detached. |
| New optical transient | `raven-kn add` | Matched against stored GRB notices and neutrino alerts (the latest one up to 3 days before its first detection) and against GW alerts of the last 14 days. |
| Neutrino alert | `gcn.notices.icecube.gold_bronze_track_alerts` (IceCube), `gcn.notices.km3net.alert` (KM3NeT) | Stored, and attached to optical transients within 1.4× its 90 % error radius whose first detection follows within 3 days; their window becomes ±500 s around the neutrino, unless a GRB gives a tighter one. Updates refine the time and position; retractions remove the alert and detach it. |
| BOOM / Babamul notice | `gcn.notices.boom.alert` | Each target (a ZTF or Rubin fast transient that BOOM cross-matched with a BNS / NSBH GW alert or a Fermi, SVOM or Swift GRB) becomes or updates an optical transient, with the photometry of the notice, and is matched like one added by hand. BOOM's cross-match and classification scores go to the notes and the journal (`boom_notice`). `--optical-topics` with no value leaves them out. |
| GCN Circular | `gcn.circulars` | Linked to the alerts of the store it is about, labelled (bands, optical detection or upper limits, redshift) and stored: see [GCN Circulars](#gcn-circulars). `--no-circulars` leaves them out. |

**Topics the broker does not have yet.** At start the listener asks the broker for its topics and leaves
out those it does not have (journal: `topics_missing`); it looks for them again every hour and subscribes
when they appear (`topics_added`). This is the case of `gcn.notices.km3net.alert`: on 2026-11-30 KM3NeT is
still "onboarding" at GCN, its page is not published, and the topic name comes from the source of that
page. The KM3NeT and BOOM parsers follow the GCN schema and its examples (`tests/data/gcn_schema/`); they
were not yet checked on live notices.

## The store

Everything the listener knows is in the `--store` directory, as JSON files that can be read and edited by
hand. `raven-kn listen`, `raven-kn add` and `raven-kn fink-listen` share it.

| Subdirectory | Contents | Written when |
|---|---|---|
| `optical/` | one file per optical transient: position, photometry, host, attached GRB and neutrino, notes | `raven-kn add`, `raven-kn fink-listen`; updated when a notice is attached or detached |
| `gw/` | latest alert per superevent, with its multi-order sky map (and RAVEN's combined map if any) | each GW alert; deleted on retraction; used for 14 days |
| `grb/` | latest notice per trigger: time, position, radius, and the X-ray position when there is one | each GRB or X-ray notice |
| `nu/` | latest alert per IceCube event | each neutrino alert; deleted on retraction |
| `coinc/` | `<superevent>__<optical>.json`: window, joint FAR and its factors | each GW alert or new optical transient whose window contains the merger time |
| `circulars/` | one file per GCN Circular linked to an alert: subject, text, labels, links; `unlinked/` holds for 30 days those that name an event not linked yet | each circular |

Each coincidence result is also printed on standard output as one JSON line. The log (standard error)
records the topics subscribed to, the optical transients updated by each notice, Kafka errors, and the traceback
of any message that could not be handled; such a message is skipped and the listener goes on.

## Running it permanently

The listener is one long-lived process. `examples/listener_service/` holds the two scripts used for the
production instance:

| Script | Role |
|---|---|
| `run_listener.sh` | Reads the GCN credentials from `~/.config/gcn_kafka.env`, runs `raven-kn listen` in a loop and restarts it 60 s after any exit. Results go to `results.jsonl`, the log to `listener.log`. |
| `ensure_listener.sh` | Starts `run_listener.sh` in a `screen` session if it is not running, and does nothing otherwise. |

```bash
mkdir ~/raven-kn-run && cp examples/listener_service/*.sh ~/raven-kn-run/
crontab -e      # add:  */5 * * * * $HOME/raven-kn-run/ensure_listener.sh
```

The cron line brings the listener back within 5 minutes of a reboot or of a kill (tested by stopping it:
cron restarted it at the next tick). An `@reboot` entry is not enough: it runs once, and failed on two
consecutive boots of the production server, where the home directory is a network mount. With the fixed
consumer group a restarted listener resumes from its last committed offset, so the messages of the gap
are processed as long as the broker still retains them.

To update the code (installed with `pip install -e`): `git pull` in the clone, then
`pkill -f "raven-kn listen"`; the loop starts the new version 60 s later (tested).

## GCN Circulars

A notice gives the time and position of an alert. Whether anybody searched for its optical counterpart,
and what was found, is reported by the observers in GCN Circulars, which are free text. The listener
reads them (`raven_kn.circulars`) and does three things with each one.

**Links** to the alerts of the store, in this order:

| Alert | Linked when |
|---|---|
| GW | a superevent of the store is named in the subject |
| Neutrino | a stored IceCube event is named in the subject |
| Optical transient | its name is in the subject or the text |
| GRB or X-ray notice | its trigger number is in the subject or the text (Swift `trigger=1263718`, Fermi `trigger 751960088.32731 / 241030242`, SVOM `sb26111302`) |
| | else a time written in the text is within 1.5 s of its trigger time, on the date of the event name (`GRB 261113A`: 2026-11-13). Einstein Probe notices carry no trigger number |
| | else the event name, once a circular linked by one of the two rules above has carried it: most follow-up reports only say `GRB 261113A` |
| Optical transient of a burst | the circular is an optical report about that burst: the afterglow it describes is that transient (this includes the circular the transient was created from) |

A circular linked to nothing is kept 30 days in `circulars/unlinked/` when it names an event, and is
linked when a later circular gives the trigger number of that event.

**Labels**, from keywords of the subject: the bands (`optical`, `xray`, `radio`, `gamma`, `gw`, `nu`),
and for an optical report its result: `detection`, `upper_limit`, or `observation` when neither the
subject nor the text says which. A redshift announced in the subject or the text (`z = 3.580`) is
recorded with the circular; it is not applied to an optical transient. These are keyword rules, not a
reading of the text: the subject is kept beside the labels, and the list of optical facilities
(`BANDS` in `raven_kn/circulars.py`) is the one met in the circulars of October and November 2026.

**Distance gate**: a redshift announced for a GRB gives its luminosity distance (Planck 2018), which is
compared with the 500 Mpc beyond which a search is not worth it (`d_max_useful_mpc` of the search
decision). The result is written in the journal (`grb_distance`). In the follow-ups of the service a GRB
within that range is a candidate, and a GRB beyond it is marked too far (`notes`, `too_far`): GRB 261114A
at z = 3.716 is at 33.6 Gpc, so no GW search can be about it. A too-far follow-up is not a candidate unless it holds a GW alert: a
burst at z = 3.7 linked to its own afterglow is two detection types, and no GW source.

**Optical transient of a reported counterpart**: a circular labelled as an optical detection, about one
GRB or X-ray notice, and giving a position (`RA (J2000) = 23h03m15.21s`, `Dec = -32d19m01.2s`, or decimal
degrees; the stated uncertainty, else 1″) creates the optical transient of that burst when it has none.
Its source is `GCN circular <number>`, its name the `AT` name of the text or `<event>-OT`, and the burst
is attached to it, so that its merger-time window is that of the GRB. The position must lie within 2× the
error radius of the burst (plus 1′); reports of stellar flares and other Galactic sources create nothing.
A redshift that a circular gives as spectroscopic is applied to the transient attached to the burst
(source `GCN circular <number>`), unless it already has a spectroscopic redshift from another source.
Each time such a transient is created, gets another redshift, or gets accepted photometry, the search
decision is run again (as `raven-kn fink-listen --assess` does for its transients) and written in the
journal when it changes: a revised redshift that brings a burst within reach changes the decision by
itself. The decision still needs the kilonova confirmation to trigger a search, and a search is still
launched by a person.

**Reported quantities and links**: the numbers written in the text are read by keyword rules
(`raven_kn/circular_facts.py`) and kept with the circular as *reported, unverified*, each with its
sentence: prompt emission (T90, fluence, peak flux, peak energy, spectral index, isotropic energy and
luminosity, short or long), afterglow (decay index, X-ray flux, column density, radio flux density) and
spectroscopy (lines named, sentences about the host). The web addresses of the text are listed with the
words that introduce them, as image, data or page. Nothing of this enters a decision. The service gives
them with each circular (`/api/circulars`) and by alert (`/api/reported?keys=grb:<id>,optical:<name>`);
the application shows them in the tabs Prompt emission, Afterglow, Spectroscopy (values, plots and pages),
Available data (the data files) and, for sky maps, under the sky view. An address that is not about the
event (no number of five digits: the page of a telescope or of a collaboration) is marked `general` and
not shown.
Values in a table are not read.

**Ready for a search, announced**: nothing in the pipeline starts a targeted search; a person does,
from the application. When the decision of a transient becomes positive (confirmed as a kilonova and
within reach), it is announced once (`raven_kn/notify.py`): an `announcement` entry in the journal,
which the application shows as a banner and at the top of its candidates, and a mail to the address of
`RAVEN_KN_MAIL_TO` (in `~/.config/raven_kn_notify.env`, mode 600; sent with the local sendmail). If the
decision is later withdrawn, that is announced too.

**Mails about the candidates, set from the application** (`raven_kn/subscribe.py`): in its Settings a
user gives an address and chooses a mail for each new candidate, for each change of status of a candidate,
or both. `raven-kn serve` looks at the candidates every minute (`--notify-interval`, 0 for never),
compares them with its last look and sends one mail per address with all the changes, with the local
sendmail. A candidate is a follow-up the service labels so (two detection types linked, an optical
transient confirmed as a kilonova, a GW alert likely to involve a neutron star, a GRB within reach). Its
status changes when a step changes status (host, association, decision, coincidence, request, search,
parameter estimation), when it becomes ready for a targeted search or stops being so, when an alert joins
or leaves it, when a reason changes, or when it is no longer a candidate; a new photometry point alone
changes nothing. The first look on a store only records what is there. The addresses are kept in
`<store>/subscribers.json` (mode 600), never in the journal, which only gets `subscribers_mailed` with
the number of mails; an address subscribed with the LVK token gets the status as that token sees it. A
mail confirms each subscription to the address itself.

**Fink streams in service**: `examples/listener_service/run_fink.sh <survey> [topics]` and
`ensure_fink.sh` run `raven-kn fink-listen` like the GCN listener (screen session, cron check), from an
environment that has `fink-client` (`~/raven-kn/.venv-fink`). `--max-new-per-night N` (default 50)
leaves out the new objects of a night beyond N, with a warning in the journal; `--count-only` writes
nothing and reports each alert, to measure a topic before using it. In November 2026 the Rubin topic
`fink_extragalactic_new_candidate_lsst` gave up to 1200 new objects in a night: too many to follow.

**Brokers**: each time an optical transient is created or updated, whatever it comes from (a GCN
Circular, a Fink alert, a BOOM notice), and at most every 12 hours (two Lasair calls per transient, against
100 per hour for a token), the alert
brokers are asked for the object nearest to its position, within 3 arcsec (`raven_kn/brokers.py`):
Lasair (ZTF; Sherlock classification, proposed host with its redshift, TNS name), Fink (ZTF and Rubin),
ALeRCE and ANTARES. The answers are kept in `<store>/brokers/<name>.json`, given by the service with the
transient and shown in the Brokers tab of the application. They are not applied to the transient: a host
redshift of a broker is a catalogue match, not a measurement. A broker that does not answer is marked,
its last answer kept. Lasair needs the token of a free account, as `LASAIR_TOKEN` in
`~/.config/raven_kn_brokers.env` (mode 600), read by `run_listener.sh`; without it the others are still
asked. By hand:

```bash
raven-kn brokers --store kn_store/                 # all the transients of the store
raven-kn brokers GRB261114A-OT --store kn_store/ --radius 5
```

**BHTOM network** (`raven_kn/bhtom.py`): the optical transient of a candidate can be made a target of
[BHTOM](https://bhtom.space), a network of telescopes that share a list of targets and calibrate what
they observe. BHTOM is first asked for a target within 3 arcsec: one already there is adopted, not
created twice. The service also asks, every 6 hours and for every optical transient of the store,
whether BHTOM already follows it (asked by somebody else): a target found is adopted and read back
without anything being sent. A transient is sent once, with its name, position, date of first detection, an importance
(8 of 10; 10 with a GW alert), a cadence (1; a quarter with a GW alert) and the reasons that make it a
candidate as the public sees them. The service gives with each transient an advice on sending it
(`bhtom_advice`, shown beside the button): bright enough at its last detection (20.5), recent (6 days since the first alert of its follow-up, or its first detection: the window of the follow-ups),
not classified as something else, within reach of a GW search, and a reason to follow it (a GW alert
likely to involve a neutron star, a GRB or neutrino attached by a rule holding less than 1 % of the sky,
a GRB redshift within reach, the kilonova test passed or a first sign of it). It is advice: a person
sends what they judge worth it, and the automatic sending does not use it yet. What BHTOM
observes is read back every 6 hours and given by `/api/optical/<name>` (`bhtom`); it enters the
photometry of the transient only when a person accepts it. The interface was read in the BHTOM
documentation on 2026-12-15 and has not been tried against the live service.

Who sends: a person who has a BHTOM account, with their own token, from the logbook application
(`POST /api/optical/<name>/bhtom` with the header `X-BHTOM-Token`; the token is used for that call and
never kept, and a reading token of the service alone sends nothing) or by hand; or the
service itself with `RAVEN_KN_BHTOM_AUTO=1`, for every follow-up that becomes a candidate *after* the
automatic sending is switched on (those already there are recorded in `<store>/bhtom/auto.json` and
left to a person). Settings of the machine: `BHTOM_TOKEN` (the personal token of a BHTOM account;
without it nothing is sent or read), `BHTOM_URL`, `RAVEN_KN_BHTOM_IMPORTANCE`, `RAVEN_KN_BHTOM_CADENCE`.
BHTOM asks for an acknowledgement and to be contacted before its data are used in a publication.

```bash
raven-kn bhtom send AT2026abc --store kn_store/      # make it a BHTOM target
raven-kn bhtom refresh AT2026abc --store kn_store/   # read the photometry BHTOM has
raven-kn bhtom accept AT2026abc --store kn_store/    # copy it into the transient (survey "BHTOM <facility>")
```

**Reported photometry**: magnitudes written as `r = 19.95 +/- 0.06` or `r > 21.56` are extracted with the
time found near them (a delay after the trigger in the same sentence or the three before, else a date)
and kept with the circular as *reported, unverified*. They are given by `/api/optical/<name>`
(`reported_photometry`, each with the sentence it comes from) and are **not** in the photometry of the
transient, so they do not enter the kilonova test: early points of a GRB are afterglow, and the
extraction is a pattern, not a reading. Magnitudes in tables are not read, and a point may have no time (12 of the 20
extracted from the 72 linked circulars have one). After reading them:

```bash
raven-kn accept-photometry GRB261114A-OT --store kn_store/                    # list them
raven-kn accept-photometry GRB261114A-OT --store kn_store/ --circular 46278 --accept
```

copies those that have a time into the transient (survey `GCN <number>`), as `raven-kn add` would.

On the same 441 circulars, three transients were created: `GRB261113A-OT` (z = 3.58, 12 reported
magnitudes) and `GRB261114A-OT` (z = 3.716, 3 magnitudes), both too far, and `GCN46276-OT`, an optical
fading source reported by SVOM/GWAC in the error box of the Fermi-GBM burst 816291960, which is a
candidate (GRB and optical linked, no redshift).

**Journal and service**: a `circular` entry is written when a circular is linked, and
[`/api/sky` and `/api/followups`](logbook.md) give for each alert the digest of its circulars: how
many, in which bands, whether an optical search was reported and its best outcome, the time of the
first optical report, the latest redshift.

```bash
raven-kn circular 46261 46270-46290 --store kn_store/    # from the archive, by number or range
```

reads circulars from the archive (`https://gcn.nasa.gov/circulars/<number>.json`): those sent before
the listener subscribed, or all of them again after a change of the rules. A circular already stored is
replaced, and written in the journal again only if its links changed.

Checked on 2026-11-19 with the 441 circulars 45880–46320 (10 October to 18 November 2026) and the 17
notices of the production store (10 to 18 November): 72 circulars were linked, to 11 of the 17 notices.

| Notices | Circulars | Optical search reported |
|---|---|---|
| SVOM-ECLAIRs sb26111302 (GRB 261113A) | 34 | detection, 27 reports, z = 3.58 |
| SVOM-ECLAIRs sb26111401 (GRB 261114A) | 10 | detection, 7 reports, z = 3.716 |
| Einstein Probe WXT (EP261115a) | 6 | upper limits, 3 reports |
| Einstein Probe WXT (EP261114a) | 3 | upper limits, 1 report |
| Fermi-GBM 816291960 (GRB 261113B) | 6 | 1 report: an optical fading source that may be associated |
| Fermi-GBM 816089232, 816473458, 816645341 | 4, 3, 1 | upper limits, 1 report each (MASTER) |
| Fermi-GBM 816659441, 816700674 | 1 each | none (the Fermi GBM localisation only) |
| Fermi-GBM, 6 other triggers | 0 | none |

Of the 72 circulars, 22 were linked by a trigger number, 8 by a trigger time (among them the first
circular of each of the two Einstein Probe transients) and 42 by the event name alone.

## Optical transients from Fink

`raven-kn fink-listen` fills the same store from the Fink broker's Kafka livestream (ZTF or Rubin):

```bash
pip install .[fink]                      # fink-client
finkctl auth register -survey ztf -username ... -groupid ... -servers ...   # values sent by Fink
raven-kn fink-listen --survey ztf --store kn_store/ --find-host --assess
```

Each alert becomes or updates an optical transient and goes through the same matching as `raven-kn add`
(stored GRB notices, neutrino alerts, GW alerts). `--find-host` looks the host galaxy up once per
optical transient, which the light-curve kilonova test needs; `--assess` re-runs the search decision on every
update and logs when a search becomes worth it. For ZTF the default topics are Fink's three kilonova
streams; Fink has no Rubin kilonova stream yet, so Rubin topics are chosen with `--topics`
(`finkctl topic list -survey lsst`). The closest Rubin topics are
`fink_fast_transient_gvom_lsst` (new, brighter than 21, extragalactic, fast-evolving) and
`fink_extragalactic_new_candidate_lsst` (new, brighter than 24, rising or fading). Both surveys were
checked on live alerts in November 2026.

If an LVK alert carries its own GW + GRB coincidence (`external_coinc`), it is kept and copied into every
RAVEN-KN result, with the combined sky map at the optical transient.

Mock superevents (`MS…`, sent hourly outside observing runs) and test notices are skipped unless
`--include-mock` is given. A fixed Kafka consumer group (`--group-id`, default `raven-kn`) lets a
restarted listener resume where it stopped.

Nothing is uploaded to GraceDB from the listener.

## Live test

On 2026-11-10, 514 retained messages were replayed with no parse failure: 336 GW alerts (preliminary,
initial and retraction, one with `external_coinc`), 162 Fermi-GBM and 16 Einstein Probe notices. Real
SVOM-ECLAIRs and Swift-BAT notices parse too.

Swift-XRT and SVOM-MXT were added on 2026-11-13 from real notices (three XRT, one MXT). Their time is
that of the X-ray image, 81 s (XRT) and 131 s (MXT) after the burst in these notices, so it is never used
as a merger time: an X-ray position whose burst notice was not received is stored and attached to
nothing. Position radii are 3.6–4.7″ for XRT and 76″ for the MXT notice, against 3′ for BAT. The on-board
XRT notice of trigger 1519536 has the `Cosmic_Ray` flag set although the ground analysis confirmed its
position 72 min later, 11″ away; the flag is therefore not used.

Outbound port 9092 is blocked on some campus networks, so the listener may have to run elsewhere: on a
server as described [above](#running-it-permanently), or on a cluster as an HTCondor local-universe job.
