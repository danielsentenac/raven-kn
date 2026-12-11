"""Candidate window statistic for the B/G audit, without candidate removal.

This fixes algebraic symmetry; it does not establish exchangeability of actual
time slides or stationarity of different detector epochs. Keep the legacy
reports for comparison until the real-data calibration is adequate.
"""
import numpy as np

from b_long import N_SLIDES, NOISE_FLOOR


def window_statistics(values):
    """One statistic per column; every column may serve as zero lag.

    Rows are sub-segments, columns are zero lag and all slides. Divide each
    entry by the largest OTHER entry in its row, then maximize over rows.
    Tied maxima share the same denominator. No column has a privileged role.
    """
    values = np.asarray(values, dtype=float)
    if values.ndim != 2 or not values.shape[0] or values.shape[1] < 2:
        raise ValueError("need sub-segments and at least two realizations")
    if not np.all(np.isfinite(values)) or np.any(values < 0):
        raise ValueError("statistics must be finite and nonnegative")
    top = np.partition(values, -2, axis=1)[:, -2:]
    others = np.where(values >= top[:, 1:], top[:, :1], top[:, 1:])
    ratios = values / np.maximum(others, NOISE_FLOOR)
    return ratios.max(axis=0), ratios[:, 0]


def unremoved_window(subs):
    """Return no p-value if any required unmodified slide is unavailable.

    All complete sub-segments must be supplied by the caller; missing or short
    backgrounds must not silently shorten the searched window. Quantize zero
    lag like the saved slides (three decimals), with ties counted as louder.
    """
    if not subs:
        return {"status": "empty", "p": None}
    missing = []
    rows = []
    for s in subs:
        removed = "loudest removed" in s.get("notes", "")
        background = s.get("background_unremoved") if removed else s.get("background")
        if background is None or len(background) != N_SLIDES:
            missing.append(s["gps_start"])
            continue
        rows.append([s["loudest_rho_net"], *background])
    if missing:
        return {"status": "missing_unremoved_background", "p": None, "missing_gps": missing}
    stats, on = window_statistics(np.round(rows, 3))
    best = int(np.argmax(on))
    return {"status": "available", "p": float(np.mean(stats >= stats[0])),
            "ratio": float(stats[0]), "gps": subs[best]["loudest_gps"],
            "statistic": subs[best]["loudest_rho_net"], "n": len(subs)}
