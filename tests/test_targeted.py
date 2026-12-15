"""Targeted search on synthetic Gaussian noise (aLIGO design PSD) with and
without an injected TaylorT4 signal at a known sky position."""
import numpy as np
import pytest

pycbc = pytest.importorskip("pycbc")

from raven_kn.targeted.search import (TargetedSearchConfig, build_bank,  # noqa: E402
                                      run, template_duration)

RA, DEC, PSI = 197.45, -23.38, 0.3
T_INJ = 1000000500.0          # geocentric merger time
FS = 2048


def synthetic_fetcher(inject: bool, distance_mpc: float = 120.0, seed: int = 1, flip=()):
    import pycbc.noise
    import pycbc.psd
    from pycbc.detector import Detector
    from pycbc.waveform import get_td_waveform

    cache = {}

    def fetch(ifo, start, end):
        key = (ifo, start, end)
        if key in cache:
            return cache[key]
        n = int((end - start) * FS)
        df = 1.0 / 16
        psd = pycbc.psd.aLIGOZeroDetHighPower(int(FS / 2 / df) + 1, df, 10.0)
        s = seed + {"H1": 0, "L1": 7}.get(ifo, 13)
        ts = pycbc.noise.noise_from_psd(n, 1.0 / FS, psd, seed=s)
        ts.start_time = start
        if inject:
            m = 1.2 * 2 ** 0.2
            hp, hc = get_td_waveform(approximant="TaylorT4", mass1=m, mass2=m, delta_t=1.0 / FS,
                                     f_lower=35.0, distance=distance_mpc)
            hp.start_time += T_INJ
            hc.start_time += T_INJ
            sig = Detector(ifo).project_wave(hp, hc, np.radians(RA), np.radians(DEC), PSI)
            if ifo in flip:                    # not a signal from that direction
                sig *= -1
            i0 = int(round((float(sig.start_time) - start) * FS))
            a, h = ts.numpy(), sig.numpy()
            lo, hi = max(i0, 0), min(i0 + len(h), n)      # overlap only (no wrap-around)
            if hi > lo:
                a[lo:hi] += h[lo - i0:hi - i0]
        cache[key] = ts
        return ts
    return fetch


def _cfg():
    return TargetedSearchConfig(RA, DEC, T_INJ - 40, T_INJ + 24, ifos=("H1", "L1"),
                                mchirp_min=1.19, mchirp_max=1.21, f_low=40.0, sample_rate=FS,
                                subsegment_s=64, n_slides=60, slide_step_s=1.0, gate_threshold=None)


def test_bank_covers_range():
    b = build_bank(1.19, 1.21, 40.0)
    assert b[0] == 1.19 and b[-1] == pytest.approx(1.21) and 3 < len(b) < 200
    assert template_duration(1.2, 40.0) == pytest.approx(25, rel=0.15)


def test_injection_recovered():
    res = run(_cfg(), synthetic_fetcher(inject=True), progress=False)
    s = res.subsegments[0]
    assert abs(s.loudest_gps - T_INJ) < 0.05
    assert abs(s.loudest_mchirp - 1.2) < 0.005
    assert s.loudest_rho_net > 10
    assert s.p_value == pytest.approx(1 / (len(s.background) + 1))
    assert max(s.background) < s.loudest_rho_net


def test_injection_option_adds_the_signal_and_reports_its_snr(tmp_path):
    """The injection of the configuration: recovered at its time and chirp mass
    with about its optimal SNR, written in the result, and absent from data that
    do not overlap it (the off-source trials)."""
    import json
    from raven_kn.targeted.search import (InjectedFetcher, injection_optimal_snr, read_injections,
                                          with_injections)
    m = 1.2 * 2 ** 0.2
    f = tmp_path / "inj.json"
    f.write_text(json.dumps({"mass1": m, "mass2": m, "distance_mpc": 120.0, "gps": T_INJ, "polarization": PSI,
                             "approximant": "TaylorT4", "f_lower": 35.0}))
    cfg = _cfg()
    cfg.injections = read_injections(f, cfg.ra_deg, cfg.dec_deg)
    assert cfg.injections[0]["ra_deg"] == RA and cfg.injections[0]["inclination"] == 0.0
    noise = synthetic_fetcher(inject=False)
    snr = injection_optimal_snr(cfg.injections[0], noise, cfg.ifos, cfg.f_low)
    assert set(snr) == {"H1", "L1", "network"} and snr["network"] > 10
    res = run(cfg, synthetic_fetcher(inject=False, seed=1), tmp_path, progress=False)
    s = res.subsegments[0]
    assert abs(s.loudest_gps - T_INJ) < 0.05 and abs(s.loudest_mchirp - 1.2) < 0.005
    assert s.loudest_rho_net == pytest.approx(snr["network"], rel=0.25)
    # the same signal as the fixture adds by hand
    ref = run(_cfg(), synthetic_fetcher(inject=True, seed=1), progress=False).subsegments[0]
    assert s.loudest_rho_net == pytest.approx(ref.loudest_rho_net, rel=0.02)
    saved = json.loads((tmp_path / "targeted_targeted_result.json").read_text())
    assert saved["config"]["injections"][0]["distance_mpc"] == 120.0
    # data away from the injection are untouched; a wrapped source is not wrapped twice
    inj = with_injections(cfg, synthetic_fetcher(inject=False, seed=3))
    assert isinstance(inj, InjectedFetcher) and with_injections(cfg, inj) is inj
    far = inj("H1", T_INJ + 5000, T_INJ + 5064).numpy()
    assert np.array_equal(far, synthetic_fetcher(inject=False, seed=3)("H1", T_INJ + 5000, T_INJ + 5064).numpy())
    with pytest.raises(ValueError):
        read_injections({"mass1": 1.4, "mass2": 1.4, "gps": T_INJ}, RA, DEC)        # no distance


def test_noise_only_not_significant():
    res = run(_cfg(), synthetic_fetcher(inject=False), progress=False)
    s = res.subsegments[0]
    assert s.loudest_rho_net < 9
    assert s.p_value > 0.05


def test_config_from_assess_request(tmp_path):
    from raven_kn.search import assess
    from test_pipeline import make_kn
    assess(make_kn(), tmp_path, chirp_mass_msun=1.2, require_kn_evidence=False)
    cfg = TargetedSearchConfig.from_request(tmp_path / "test_targeted_search_request.json")
    assert cfg.mchirp_min == pytest.approx(1.08) and cfg.mchirp_max == pytest.approx(1.32)
    assert cfg.gps_start < cfg.gps_end and cfg.ra_deg == pytest.approx(197.450374)
    assert cfg.polarisation == "circular" and cfg.distance_range_mpc[0] < 43 < cfg.distance_range_mpc[1]
    assert cfg.prior_samples and len(cfg.inclination_ranges_rad) == 2


def test_request_mass_range_in_detector_frame(tmp_path):
    import json
    from raven_kn.search import assess, redshift_range
    from test_pipeline import make_kn
    assert redshift_range([43.0, 1000.0]) == pytest.approx([0.0097, 0.199], rel=0.03)
    assess(make_kn(z=0.05), tmp_path, require_kn_evidence=False, d_max_useful_mpc=None, p_min=0.0)
    r = json.loads((tmp_path / "test_targeted_search_request.json").read_text())
    zlo, zhi = r["redshift_range"]
    assert 0.02 < zlo < 0.05 < zhi < 0.09
    assert r["mchirp_source_range"] == [1.0, 1.5]
    assert r["mchirp_range"] == pytest.approx([1.0 * (1 + zlo), 1.5 * (1 + zhi)])


def _glitchy():
    base = synthetic_fetcher(inject=False, seed=3)

    def fetch(ifo, start, end):
        ts = base(ifo, start, end).copy()
        if ifo == "H1":
            t = np.arange(len(ts)) / FS + float(ts.start_time) - (T_INJ - 10)
            ts.data += 4e-21 * np.exp(-(t / 0.02) ** 2) * np.sin(2 * np.pi * 150 * t)
        return ts
    return fetch


def test_chisq_suppresses_glitch():
    """A loud sine-Gaussian in H1 only (gating off): chi-square down-weights it."""
    no_coinc = {**_cfg().__dict__, "coinc_threshold": 0.0}
    raw = run(TargetedSearchConfig(**{**no_coinc, "chisq_bins": None}), _glitchy(), progress=False)
    rw = run(TargetedSearchConfig(**no_coinc), _glitchy(), progress=False)
    a, b = raw.subsegments[0], rw.subsegments[0]
    # the template merger time lies ~0.7 s after its 150 Hz part, where the glitch is
    assert a.loudest_rho_net > 12 and abs(a.loudest_gps - (T_INJ - 10)) < 2
    assert b.loudest_rho_ifo["H1"] < 0.7 * a.loudest_rho_ifo["H1"]


def test_single_detector_glitch_not_a_candidate():
    """An H1-only glitch with marginal L1 noise may still be the loudest value,
    but it is not removed from the background (2nd detector too weak), so its
    slid copies keep it non-significant."""
    s = run(_cfg(), _glitchy(), progress=False).subsegments[0]
    assert "removed from background" not in s.notes
    assert s.p_value > 0.05 and s.p_value_extrapolated > 0.05


def test_chisq_keeps_real_signal():
    raw = run(TargetedSearchConfig(**{**_cfg().__dict__, "chisq_bins": None}),
              synthetic_fetcher(inject=True), progress=False).subsegments[0]
    rw = run(_cfg(), synthetic_fetcher(inject=True), progress=False).subsegments[0]
    # TaylorT4 signal vs TaylorF2 templates: a few % mismatch raises chi-square at SNR ~25
    # (excess ~ 2 x mismatch x SNR^2), so newSNR loses 10-20 %; GW170817 keeps L1 24.5/26.4
    assert rw.loudest_rho_net > 0.8 * raw.loudest_rho_net


def _coh_cfg(**kw):
    return TargetedSearchConfig(**{**_cfg().__dict__, "ifos": ("H1", "L1", "V1"),
                                   "statistic": "coherent", **kw})


def test_coherent_projector_and_null_cut():
    from raven_kn.targeted.search import coherent_projector, null_cut
    P2 = coherent_projector([1.0, 2.0], [0.3, -0.5], [0.6, 0.2])
    assert np.allclose(P2, np.eye(2))                   # 2 detectors: no null stream
    P3 = coherent_projector([1.0, 1.0, 0.5], [0.3, -0.5, 0.1], [0.6, 0.2, -0.7])
    assert np.allclose(P3 @ P3, P3) and np.trace(P3) == pytest.approx(2)
    assert list(null_cut(np.array([10.0, 10.0, 30.0]), np.array([5.0, 6.0, 7.0]))) == \
        [False, True, False]                            # 30: threshold 5.25 + 0.2 * 10


def test_coherent_recovers_injection():
    s = run(_coh_cfg(), synthetic_fetcher(inject=True), progress=False).subsegments[0]
    assert s.statistic == "coherent" and abs(s.loudest_gps - T_INJ) < 0.01
    assert abs(s.loudest_mchirp - 1.2) < 0.005
    assert s.loudest_rho_coh > 10 and s.loudest_rho_null < 3
    assert s.loudest_rho_coh == pytest.approx(s.loudest_rho_network, rel=0.05)
    assert s.p_value == pytest.approx(1 / (len(s.background) + 1))


def test_coherent_null_stream_rejects_inconsistent_phases():
    """V1's signal sign-flipped: loud in every detector, but no source at that
    sky position gives those relative phases, so the null stream vetoes it."""
    ok = run(_coh_cfg(), synthetic_fetcher(inject=True, distance_mpc=60), progress=False).subsegments[0]
    bad = run(_coh_cfg(), synthetic_fetcher(inject=True, distance_mpc=60, flip=("V1",)),
              progress=False).subsegments[0]
    assert ok.loudest_rho_coh > 20 and ok.loudest_rho_null < 4
    assert "failed the null cut" in bad.notes
    assert bad.loudest_rho_net < 0.6 * ok.loudest_rho_net


def test_coherent_noise_only():
    s = run(_coh_cfg(), synthetic_fetcher(inject=False), progress=False).subsegments[0]
    assert s.loudest_rho_net < 9 and s.p_value > 0.05


def test_slide_shifts():
    from raven_kn.targeted.search import slide_shifts
    two = slide_shifts(2, 50, 1000)
    assert len(two) == 49 and all(s[1] != 0 for s in two)
    three = slide_shifts(3, 50, 1000)
    assert len(three) == 1000 and len(set(three)) == 1000
    assert all(s[1] != s[2] and s[1] and s[2] for s in three)


def test_pygrb_overrides_and_bank(tmp_path):
    import configparser
    from raven_kn.targeted.pygrb import write_pygrb_overrides
    from pycbc.types import angle_as_radians
    from pycbc.waveform.bank import TemplateBank
    tpl = tmp_path / "GRB170817A.ini"
    tpl.write_text("[workflow]\ntrigger-name = 170817A\ntrigger-time = 1187008884\n"
                   "ra = 3.44 rad\ndec = -0.41 rad\nsky-error = 0.0 rad\n"
                   "[workflow-injections]\nnsns-config-files = nsns.ini, GRB170817A.ini\n"
                   "[prior-ra+dec]\nmean_ra = ${workflow|ra}\n")
    cfg = TargetedSearchConfig(197.45, -23.38, 1187008000.0, 1187010048.0, mchirp_min=1.19,
                               mchirp_max=1.21, f_low=30.0, subsegment_s=1024, label="GW170817")
    files = write_pygrb_overrides(cfg, tmp_path / "out", base_config=["analysis.ini", "data.ini"],
                                  event_template=tpl)
    assert len(files) == 2
    cp = configparser.ConfigParser(interpolation=None)
    cp.optionxform = str
    cp.read(files[0])
    w = cp["workflow"]
    assert w["trigger-time"] == "1187008512" and w["sky-error"] == "0.0 rad"
    assert angle_as_radians(w["ra"]) == pytest.approx(np.radians(197.45))
    assert angle_as_radians(w["dec"]) == pytest.approx(np.radians(-23.38))
    assert cp["workflow-injections"]["nsns-config-files"] == "nsns.ini, GW170817_seg000.ini"
    assert cp["prior-ra+dec"]["mean_ra"] == "${workflow|ra}"
    run = (tmp_path / "out" / "run_pygrb.sh").read_text()
    assert "--config-files analysis.ini data.ini GW170817_seg000.ini" in run
    assert "workflow-exttrig_segments:on-before:512" in run
    m = [x for x in run.split() if x.startswith("workflow-tmpltbank:tmpltbank-pregenerated-bank:")][0]
    bank = TemplateBank(m.split(":", 2)[2])
    assert len(bank.table) > 3 and np.allclose(bank.table.mass1, bank.table.mass2)


def test_veto_free_subsegments(tmp_path):
    from raven_kn.targeted.pygrb import veto_free_subsegments, write_pygrb_overrides
    v = [(1187009326, 1187009328), (1187009900, 1187009905)]
    segs = veto_free_subsegments(1187008000, 1187010048, 1024, v)
    assert all(b - a <= 1024 for a, b in segs)
    for a, b in segs:                      # no on-source overlaps a (guarded) veto
        assert all(b <= va - 1 or a >= vb + 1 for va, vb in v)
    assert sum(b - a for a, b in segs) == pytest.approx(2048 - 2 - 5 - 4)
    cfg = TargetedSearchConfig(197.45, -23.38, 1187008000.0, 1187010048.0, mchirp_min=1.19,
                               mchirp_max=1.21, f_low=30.0, subsegment_s=1024, label="GW170817")
    files = write_pygrb_overrides(cfg, tmp_path, bank=[1.19, 1.2, 1.21], vetoes=v)
    run = (tmp_path / "run_pygrb.sh").read_text()
    import configparser
    for f in files:
        cp = configparser.ConfigParser(interpolation=None)
        cp.read(f)
        t = int(cp["workflow"]["trigger-time"])
        name = cp["workflow"]["trigger-name"]
        half = int(run.split(f"--workflow-name {name}")[1].split("on-before:")[1].split()[0])
        assert all(t + half <= va or t - half >= vb for va, vb in v)


def test_offsource_trials():
    from raven_kn.targeted.search import offsource_windows
    cfg = TargetedSearchConfig(**{**_cfg().__dict__, "n_offsource": 4, "n_slides": 20})
    w = offsource_windows(cfg, 64, 4)
    assert w[0][1] == cfg.gps_start - 64 and w[1][0] == cfg.gps_end + 64
    assert all(b <= cfg.gps_start or a >= cfg.gps_end for a, b in w)
    s = run(cfg, synthetic_fetcher(inject=True), progress=False).subsegments[0]
    assert len(s.offsource) == 4 and max(s.offsource) < 9
    assert s.p_value_offsource == pytest.approx(1 / 5)


def test_short_window_uses_offsource_pvalue():
    from raven_kn.targeted.search import SubsegmentResult, subsegment_pvalue
    r = SubsegmentResult(0.0, 6.0, ["H1", "L1"], 9.0, 3.0, 1.2, {}, [5.0], 0.5, {}, "")
    assert subsegment_pvalue(r) == 0.5                       # no off-source trials: slides
    r.p_value_offsource = 0.01
    assert subsegment_pvalue(r) == 0.01                      # 1 slide only: off-source alone
    r.background = [5.0] * 50
    assert subsegment_pvalue(r) == 0.5                       # enough slides: the larger


def _spiked(fetch, ifo="L1", dt=-1.1, amp=5e-19):
    """A loud short glitch in one detector ``dt`` s from the merger, as in
    GW170817's L1 data: the search gates it, and the gate cuts the chirp."""
    def f(i, start, end):
        ts = fetch(i, start, end).copy()
        if i == ifo:
            k = int(round((T_INJ + dt - float(ts.start_time)) * FS))
            if 0 <= k < len(ts):
                ts.data[k - 2:k + 3] += amp * np.array([0.3, 0.7, 1.0, 0.7, 0.3])
        return ts
    return f


def test_gate_aware_chisq_keeps_gated_signal():
    """The injection overlaps a gate in L1. With the template gated like the
    data, L1's chi-square stays near 1 and newSNR keeps most of the gated SNR;
    the plain chi-square sees the zeroed stretch of the chirp as a power
    deficit and cuts L1 hard (GW170817: 24 -> 16)."""
    base = {**_cfg().__dict__, "gate_threshold": 50.0}
    fetch = _spiked(synthetic_fetcher(inject=True, distance_mpc=60))
    aware = run(TargetedSearchConfig(**base), fetch, progress=False).subsegments[0]
    plain = run(TargetedSearchConfig(**{**base, "gate_aware_chisq": False}), fetch,
                progress=False).subsegments[0]
    raw = run(TargetedSearchConfig(**{**base, "chisq_bins": None}), fetch, progress=False).subsegments[0]
    assert aware.gates["L1"] and abs(aware.gates["L1"][0] - (T_INJ - 1.1)) < 0.1
    assert abs(aware.loudest_gps - T_INJ) < 0.01
    l1_raw, l1_aware, l1_plain = (r.loudest_rho_ifo["L1"] for r in (raw, aware, plain))
    assert l1_aware > 0.85 * l1_raw
    assert l1_plain < 0.8 * l1_aware


def test_gate_aware_chisq_is_standard_away_from_gates():
    """No gate in the template span: identical to the standard chi-square."""
    a = run(TargetedSearchConfig(**{**_cfg().__dict__}), synthetic_fetcher(inject=True),
            progress=False).subsegments[0]
    b = run(TargetedSearchConfig(**{**_cfg().__dict__, "gate_aware_chisq": False}),
            synthetic_fetcher(inject=True), progress=False).subsegments[0]
    assert a.loudest_rho_net == pytest.approx(b.loudest_rho_net)


def test_coherent_network_chisq_keeps_gated_signal():
    """Coherent statistic, injection overlapping an L1 gate: the coherent SNR
    reweighted by the network chi-square (PyGRB) stays close to the raw one."""
    base = {**_coh_cfg().__dict__, "gate_threshold": 50.0}
    fetch = _spiked(synthetic_fetcher(inject=True, distance_mpc=60))
    rw = run(TargetedSearchConfig(**base), fetch, progress=False).subsegments[0]
    raw = run(TargetedSearchConfig(**{**base, "chisq_bins": None}), fetch, progress=False).subsegments[0]
    assert rw.gates["L1"] and abs(rw.loudest_gps - T_INJ) < 0.01
    assert "network chi-square" in rw.notes and rw.loudest_chisq_r is not None
    assert rw.loudest_rho_net > 0.85 * raw.loudest_rho_net


def test_coherent_network_chisq_suppresses_glitch():
    """A loud H1-only sine-Gaussian (no gating, no coincidence requirement):
    the network chi-square brings the coherent statistic down."""
    base = {**_coh_cfg().__dict__, "coinc_threshold": 0.0}
    raw = run(TargetedSearchConfig(**{**base, "chisq_bins": None}), _glitchy(), progress=False).subsegments[0]
    rw = run(TargetedSearchConfig(**base), _glitchy(), progress=False).subsegments[0]
    assert raw.loudest_rho_net > 10
    assert rw.loudest_rho_net < 0.7 * raw.loudest_rho_net


def test_masses_from_chirp_mass_and_ratio():
    from raven_kn.targeted.search import _mass_equal, _masses, pygrb_chisq_bins
    m1, m2 = _masses(0.5, 4.0)
    assert m1 / m2 == pytest.approx(4.0)
    assert (m1 * m2) ** 0.6 / (m1 + m2) ** 0.2 == pytest.approx(0.5)
    assert _masses(0.5, 0.25) == pytest.approx((m1, m2))          # ratio given as m2/m1
    assert _masses(1.2) == pytest.approx((_mass_equal(1.2),) * 2)
    assert pygrb_chisq_bins(0.5, 4.0) < pygrb_chisq_bins(0.5)     # heavier system: lower ISCO


def test_circular_projectors():
    from raven_kn.targeted.search import circular_projectors, circular_snr_fraction, coherent_projector
    sig, fp, fx = [1.0, 1.2, 0.5], np.array([0.3, -0.5, 0.1]), np.array([0.6, 0.2, -0.7])
    on, away = circular_projectors(sig, fp, fx)
    for P in (on, away):
        assert np.allclose(P @ P, P) and np.trace(P).real == pytest.approx(1)
    z = np.asarray(sig) * (fp - 1j * fx) * np.exp(0.7j)            # face-on signal, any phase
    assert np.vdot(z, on @ z).real == pytest.approx(np.vdot(z, z).real)
    assert np.vdot(z, away @ z).real < 0.9 * np.vdot(z, z).real
    assert np.allclose(coherent_projector(sig, fp, fx) @ on, on)   # inside the two-polarisation plane
    assert circular_snr_fraction(sig, fp, fx, 0.0) == pytest.approx(1)
    assert circular_snr_fraction(sig, fp, fx, np.pi, "face_away") == pytest.approx(1)
    assert circular_snr_fraction(sig, fp, fx, np.radians(30)) > 0.99
    assert circular_snr_fraction(sig, fp, fx, np.radians(85)) < 0.9
    assert len(circular_projectors(sig, fp, fx, "face_on")) == 1


def test_polarisation_from_priors():
    from raven_kn.targeted.search import polarisation_from_priors
    both = [[0.0, 0.5], [np.pi - 0.5, np.pi]]
    assert polarisation_from_priors({"viewing_angle_deg": [0, 30], "inclination_ranges_rad": both}) == \
        {"polarisation": "circular", "viewing_angle_max_deg": 30.0}
    assert polarisation_from_priors({"viewing_angle_deg": [0, 30], "inclination_ranges_rad": both[1:]}
                                    )["polarisation"] == "face_away"
    assert polarisation_from_priors({"viewing_angle_deg": [0, 80], "inclination_ranges_rad": both}) == {}
    assert polarisation_from_priors({}) == {}


def test_coherent_circular_statistic():
    """The injection is face-on (inclination 0): the face-on and circular
    statistics keep its coherent SNR, the face-away one does not, and the
    two-detector network gains a null stream."""
    f = synthetic_fetcher(inject=True)
    free = run(_coh_cfg(), f, progress=False).subsegments[0]
    on = run(_coh_cfg(polarisation="face_on"), f, progress=False).subsegments[0]
    circ = run(_coh_cfg(polarisation="circular", viewing_angle_max_deg=30.0), f, progress=False).subsegments[0]
    away = run(_coh_cfg(polarisation="face_away"), f, progress=False).subsegments[0]
    assert on.loudest_rho_coh == pytest.approx(free.loudest_rho_coh, rel=0.01)
    assert circ.loudest_rho_coh == pytest.approx(on.loudest_rho_coh)
    assert abs(on.loudest_gps - T_INJ) < 0.01 and on.p_value == pytest.approx(1 / (len(on.background) + 1))
    assert away.loudest_rho_net < 0.9 * on.loudest_rho_net
    assert "keeps >=" in circ.notes
    two = run(_coh_cfg(ifos=("H1", "L1"), polarisation="face_on"), f, progress=False).subsegments[0]
    assert "null cut" in two.notes and two.loudest_rho_null < 4
    assert two.loudest_rho_coh == pytest.approx(two.loudest_rho_network, rel=0.03)


def test_prior_lnl_prefers_the_expected_amplitude():
    from raven_kn.targeted.search import prior_draws, prior_lnl
    sig, fp, fx = np.array([900.0, 1100.0, 400.0]), np.array([0.3, -0.5, 0.1]), np.array([0.6, 0.2, -0.7])
    face_on = [(0.0, 0.3)]
    cfg = TargetedSearchConfig(RA, DEC, 0, 1, distance_range_mpc=(90.0, 110.0), inclination_ranges_rad=face_on)
    ap, ax, psi = prior_draws(cfg)
    assert len(ap) == 1024 and np.all(ap > 0.95 / 110) and np.all(ap < 1 / 90) and np.all(ax > 0)
    z = lambda d: (sig * (fp - 1j * fx) / d * np.exp(1.1j))[:, None]      # face-on signal at d Mpc
    rho2 = float(np.sum(np.abs(z(100.0)) ** 2))
    at = prior_lnl(z(100.0), sig, fp, fx, (ap, ax, psi))[0]
    assert 0.8 * rho2 / 2 < at < rho2 / 2                    # close to the maximum, rho^2 / 2
    weak = prior_lnl(z(400.0), sig, fp, fx, (ap, ax, psi))[0]   # 4 times too weak for the prior
    assert weak < 0
    away = prior_lnl(z(100.0).conj(), sig, fp, fx, (ap, ax, psi))[0]   # wrong handedness
    assert away < at
    with pytest.raises(ValueError):
        prior_draws(TargetedSearchConfig(RA, DEC, 0, 1))


def test_coherent_distance_prior():
    """Injection at 120 Mpc, face-on. A prior around that distance keeps it
    (statistic close to the coherent SNR) and gives its distance; a prior that
    puts the source 5 times closer leaves no candidate, in signal or noise."""
    f = synthetic_fetcher(inject=True)
    near = [(0.0, 0.5), (np.pi - 0.5, np.pi)]
    ok = run(_coh_cfg(distance_prior=True, distance_range_mpc=(90.0, 150.0), inclination_ranges_rad=near,
                      n_slides=20), f, progress=False).subsegments[0]
    assert ok.loudest_prior_lnl > 0 and abs(ok.loudest_gps - T_INJ) < 0.01
    assert 0.9 * ok.loudest_rho_coh < ok.loudest_rho_net <= ok.loudest_rho_coh
    assert ok.loudest_distance_circular_mpc == pytest.approx(120.0, rel=0.15)
    assert max(ok.background) < 6 and "marginalised" in ok.notes
    bad = run(_coh_cfg(distance_prior=True, distance_range_mpc=(20.0, 25.0), inclination_ranges_rad=near,
                       n_slides=20), f, progress=False).subsegments[0]
    assert bad.loudest_rho_net == 0.0 and max(bad.background) == 0.0


def test_coherent_in_parallel_is_the_same():
    """The templates of a sub-segment shared between processes: same loudest
    candidate, same background, same counts as in one process."""
    cfg = {**_coh_cfg().__dict__, "gate_threshold": 50.0}
    fetch = _spiked(synthetic_fetcher(inject=True, distance_mpc=60))
    one = run(TargetedSearchConfig(**cfg), fetch, progress=False).subsegments[0]
    three = run(TargetedSearchConfig(**{**cfg, "workers": 3}), fetch, progress=False).subsegments[0]
    assert three.loudest_rho_net == one.loudest_rho_net and three.loudest_gps == one.loudest_gps
    assert three.loudest_rho_ifo == one.loudest_rho_ifo and three.loudest_mchirp == one.loudest_mchirp
    assert three.background == one.background and three.notes == one.notes


def test_gated_chisq_on_the_stretch_agrees():
    """The gated chi-square computed on the stretch of data the template spans
    gives the same candidate as over the whole sub-segment, to a fraction of a
    per cent in the statistic."""
    cfg = {**_coh_cfg().__dict__, "gate_threshold": 50.0}
    fetch = _spiked(synthetic_fetcher(inject=True, distance_mpc=60))
    new = run(TargetedSearchConfig(**cfg), fetch, progress=False).subsegments[0]
    old = run(TargetedSearchConfig(**{**cfg, "gate_chisq_stretch": False}), fetch,
              progress=False).subsegments[0]
    assert new.gates["L1"] and abs(new.loudest_gps - old.loudest_gps) < 1e-3
    assert new.loudest_rho_net == pytest.approx(old.loudest_rho_net, rel=0.01)
    assert max(new.background) == pytest.approx(max(old.background), rel=0.03)


def _one(statistic, **kw):
    return TargetedSearchConfig(**{**_cfg().__dict__, "ifos": ("H1",), "statistic": statistic,
                                   "n_offsource": 4, **kw})


@pytest.mark.parametrize("statistic", ["network", "coherent"])
def test_single_detector_is_searched_only_on_request(statistic):
    """One detector with data: skipped by default; with ``single_detector`` the
    signal is its loudest candidate, there is no slide, and its p-value comes
    from the off-source trials of the same detector."""
    fetch = synthetic_fetcher(inject=True, distance_mpc=60)
    off = run(_one(statistic), fetch, progress=False).subsegments[0]
    assert off.loudest_rho_net == 0 and "fewer than two" in off.notes and not off.offsource
    s = run(_one(statistic, single_detector=True), fetch, progress=False).subsegments[0]
    assert s.ifos == ["H1"] and abs(s.loudest_gps - T_INJ) < 0.05
    assert s.loudest_rho_net > 10 and not s.background and s.p_value == 1.0
    assert s.loudest_rho_net == pytest.approx(s.loudest_rho_ifo["H1"], rel=0.2)
    assert "one detector" in s.notes
    assert len(s.offsource) == 4 and max(s.offsource) < 9
    assert s.p_value_offsource == pytest.approx(1 / 5)


def test_single_detector_trials_use_that_detector_alone():
    """On-source H1 alone (L1 has no data there), off-source both: the trials
    are searched with H1 alone, as the on-source is."""
    inner = synthetic_fetcher(inject=True, distance_mpc=60)
    cfg = TargetedSearchConfig(**{**_cfg().__dict__, "statistic": "coherent", "n_offsource": 2,
                                  "single_detector": True})
    asked = []

    def fetch(ifo, start, end):
        asked.append((ifo, start))
        if ifo == "L1" and start < cfg.gps_end and end > cfg.gps_start:
            raise ValueError("no data")
        return inner(ifo, start, end)

    s = run(cfg, fetch, progress=False).subsegments[0]
    assert s.ifos == ["H1"] and len(s.offsource) == 2
    assert not [a for a in asked if a[0] == "L1" and a[1] > cfg.gps_end]


def test_two_detectors_unchanged_by_single_detector_option():
    a = run(_cfg(), synthetic_fetcher(inject=True), progress=False).subsegments[0]
    b = run(TargetedSearchConfig(**{**_cfg().__dict__, "single_detector": True}),
            synthetic_fetcher(inject=True), progress=False).subsegments[0]
    assert (a.loudest_rho_net, a.loudest_gps, a.background) == (b.loudest_rho_net, b.loudest_gps, b.background)


def test_glitch_gated_on_the_merger_one_detector():
    """One detector, a glitch gated on the merger itself. The gate removes the
    last half second of a signal tens of seconds long: without the veto of the
    candidates inside a gate most of it is found, with the veto none of it."""
    clean = run(_one("coherent", single_detector=True, n_offsource=0),
                synthetic_fetcher(inject=True, distance_mpc=60), progress=False).subsegments[0]
    fetch = _spiked(synthetic_fetcher(inject=True, distance_mpc=60), ifo="H1", dt=0.0)
    base = dict(single_detector=True, n_offsource=0, gate_threshold=50.0)
    kept = run(_one("coherent", gate_veto=False, **base), fetch, progress=False).subsegments[0]
    lost = run(_one("coherent", **base), fetch, progress=False).subsegments[0]
    assert kept.gates["H1"] and abs(kept.loudest_gps - T_INJ) < 0.01
    assert kept.loudest_rho_net > 0.75 * clean.loudest_rho_net
    assert abs(lost.loudest_gps - T_INJ) > 1 and lost.loudest_rho_net < 7


def test_sky_offsets():
    from raven_kn.targeted.search import _delays, sky_offsets
    ifos = ("H1", "L1", "V1")
    sky = sky_offsets(ifos, RA, DEC, T_INJ, 10.0, FS)
    assert sky[0] == (RA, DEC, (0, 0, 0))
    assert len({o for _, _, o in sky}) == len(sky) > 10 and all(o[0] == 0 for _, _, o in sky)
    ref = _delays(ifos, RA, DEC, T_INJ)
    for ra, dec, off in sky[1:]:                       # the offsets are the changes of the time differences
        d = _delays(ifos, ra, dec, T_INJ)
        for i, o in zip(ifos[1:], off[1:]):
            assert abs(-o / FS - ((d[i] - ref[i]) - (d["H1"] - ref["H1"]))) <= 0.5 / FS + 1e-9
    assert len(sky_offsets(ifos, RA, DEC, T_INJ, 10.0, FS, step=2)) < len(sky)
    assert len(sky_offsets(("H1", "L1"), RA, DEC, T_INJ, 10.0, FS)) < len(sky)


def test_coherent_sky_radius_finds_a_signal_away_from_the_centre():
    """The search is centred 8 degrees from the injection: at that point alone the detectors' SNRs are
    combined at the wrong time differences; with the positions within 12 degrees the signal is
    found as at its true position."""
    f = synthetic_fetcher(inject=True)
    true = run(_coh_cfg(n_slides=0), f, progress=False).subsegments[0]
    kw = {"n_slides": 0, "ra_deg": RA + 6.0, "dec_deg": DEC + 6.0}
    point = run(_coh_cfg(**kw), f, progress=False).subsegments[0]
    grid = run(_coh_cfg(sky_radius_deg=12.0, **kw), f, progress=False).subsegments[0]
    assert point.loudest_rho_coh < 0.9 * true.loudest_rho_coh
    assert grid.loudest_rho_coh > 0.97 * true.loudest_rho_coh and abs(grid.loudest_gps - T_INJ) < 0.03
    assert grid.n_sky > 10 and "sky positions" in grid.notes and point.n_sky is None
    ra, dec = grid.loudest_ra_dec_deg
    assert abs(dec - DEC) < 12 and grid.loudest_rho_null < 4
    par = run(_coh_cfg(sky_radius_deg=12.0, workers=2, **kw), f, progress=False).subsegments[0]
    assert par.loudest_rho_net == pytest.approx(grid.loudest_rho_net) and par.loudest_ra_dec_deg == grid.loudest_ra_dec_deg
