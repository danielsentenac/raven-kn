"""Structural checks, not a substitute for real-noise calibration. Run on CIT."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "examples" / "paper"))
from window_significance import unremoved_window, window_statistics


def segment(on, bg, removed=False):
    return {"gps_start": 0, "loudest_gps": 10, "loudest_rho_net": on,
            "background": list(bg), "notes": "loudest removed" if removed else ""}


def test_column_permutations_preserve_statistics():
    rng = np.random.default_rng(42)
    values = rng.uniform(5, 15, (13, 201))
    expected, _ = window_statistics(values)
    for _ in range(10):
        perm = rng.permutation(201)
        actual, _ = window_statistics(values[:, perm])
        np.testing.assert_array_equal(actual, expected[perm])


def test_ties_and_precision_cannot_create_significance():
    assert unremoved_window([segment(7.0004, [7] * 200)])["p"] == 1
    assert unremoved_window([segment(0, [0] * 200)])["p"] == 1
    assert unremoved_window([segment(8, [7] * 200)])["p"] == pytest.approx(1 / 201)


def test_missing_background_keeps_whole_window_pending():
    missing = segment(20, [7] * 200, True)
    assert unremoved_window([segment(8, [7] * 200), missing])["p"] is None
    missing["background_unremoved"] = [21] * 200
    assert unremoved_window([missing])["p"] == 1
    assert unremoved_window([segment(8, [7] * 199)])["p"] is None


def test_rank_enumeration_is_superuniform_with_ties():
    rng = np.random.default_rng(18)
    for values in (rng.uniform(5, 10, (40, 201)), rng.integers(5, 10, (40, 201))):
        stats, _ = window_statistics(values)
        p = np.mean(stats[None, :] >= stats[:, None], axis=1)
        for alpha in (1 / 201, 0.01, 0.05, 0.1, 0.5):
            assert np.mean(p <= alpha) <= alpha + 1e-14


def test_bad_statistics_are_rejected():
    for values in ([], [[1]], [[-1, 2]], [[np.nan, 2]]):
        with pytest.raises(ValueError):
            window_statistics(values)


def test_coherent_output_preserves_pre_removal_slides(monkeypatch, tmp_path):
    pytest.importorskip("pycbc")
    import json
    from raven_kn.targeted import search
    cfg = search.TargetedSearchConfig(0, 0, 0, 4, sample_rate=16, workers=2,
                                     slide_step_s=1, n_slides=3, removal_window_s=0.25)
    maxima = np.full((4, 16), 4.0)
    maxima[1:, 2] = [21, 22, 23]
    best = {"stat": 30.0, "it": 0, "ib": 8, "rho_ifo": {"H1": 20, "L1": 20},
            "coh": 30, "null": 0, "net": 30}
    monkeypatch.setattr(search, "_antenna", lambda *a: {"H1": (1, 0), "L1": (0, 1)})
    monkeypatch.setattr(search, "_coherent_parallel",
                        lambda *a: [(maxima.copy(), best, {"H1": 0, "L1": 0}, 0)])
    args = ([1.2, 1.3], ["H1", "L1"], {}, {}, {"H1": 0, "L1": 0}, {}, 0, 4)
    masked = search._coherent_subsegment(cfg, *args)
    assert masked.background_unremoved == [21, 22, 23]
    assert masked.background == [4, 4, 4]
    cfg.hierarchical_removal = False
    raw = search._coherent_subsegment(cfg, *args)
    assert raw.background == masked.background_unremoved
    assert raw.loudest_rho_net == masked.loudest_rho_net
    result = search.TargetedSearchResult({}, 2, [masked], 1, {})
    result.to_json(tmp_path / "result.json")
    assert json.loads((tmp_path / "result.json").read_text())["subsegments"][0]["background_unremoved"] == [21, 22, 23]


def test_g_does_not_evaluate_an_incomplete_noise_window(tmp_path):
    import json
    from g_reach import cmd_collect
    b, g = tmp_path / "b", tmp_path / "g"
    b.mkdir()
    (g / "results").mkdir(parents=True)
    (b / "windows.json").write_text(json.dumps([
        {"id": "w", "chunks": [{"tag": "missing_chunk"}]}]))
    (g / "plan.json").write_text(json.dumps([{"tag": "inj", "window": "w"}]))
    (g / "results" / "inj_targeted_result.json").write_text("{}")
    cmd_collect(b, g)
    assert json.loads((g / "results.json").read_text()) == []
    assert "1 waiting for a complete B window" in (g / "report.md").read_text()


def test_audit_does_not_count_partial_windows(tmp_path):
    import json
    from b_significance import audit
    (tmp_path / "results").mkdir()
    s = segment(8, [7] * 200)
    s.update(gps_end=1024, ifos=["H1", "L1"])
    (tmp_path / "results" / "a_targeted_result.json").write_text(json.dumps({"subsegments": [s]}))
    (tmp_path / "windows.json").write_text(json.dumps([
        {"id": "w", "hours": 35, "chunks": [{"tag": "a"}, {"tag": "b"}]}]))
    audit(tmp_path, None, None, tmp_path / "audit", 0)
    result = json.loads((tmp_path / "audit" / "audit.json").read_text())
    assert result["windows"] == []
    assert result["window_status"][0]["missing"] == ["b"]
    with pytest.raises(RuntimeError, match="Expected 4"):
        audit(tmp_path, None, None, tmp_path / "audit", 0, expect_reruns=4)


def test_missing_detector_data_is_an_explicit_coverage_cut(tmp_path):
    import json
    from b_significance import load_window
    from g_reach import _valid_subs
    (tmp_path / "results").mkdir()
    s = segment(8, [7] * 200)
    unavailable = {"gps_start": 1024, "background": [], "notes": "fewer than two detectors with data"}
    (tmp_path / "results" / "a_targeted_result.json").write_text(json.dumps({"subsegments": [s, unavailable]}))
    w = {"chunks": [{"tag": "a"}]}
    assert load_window(tmp_path, w) == ([s], [], [])
    assert _valid_subs(tmp_path, w, require_complete=True) == [s]
