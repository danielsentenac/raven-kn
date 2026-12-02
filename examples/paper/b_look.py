"""Block B: the SNR of each detector around a candidate, as the search computes it.

The data of the sub-segment are prepared as `raven_kn.targeted.search.search_subsegment` does (same
stretch, high-pass, gating, taper, noise spectrum) and filtered with the template of the candidate; the
modulus of the complex SNR of each detector, shifted by its delay for the position searched, is written
around the candidate, with and without the gating of loud glitches.

    python b_look.py --out runs_b --window w07 --gps 1402598883.69 [--span 4]
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np


def series(cfg, fetch, ifos, start, end, mchirp, gate):
    import pycbc.psd
    from pycbc.types import FrequencySeries
    from pycbc.waveform import get_fd_waveform
    from raven_kn.targeted import search as S
    tmax = S.template_duration(min(S.build_bank(cfg.mchirp_min, cfg.mchirp_max, cfg.f_low, cfg.min_match,
                                                cfg.sample_rate, cfg.max_templates)), cfg.f_low)
    lead = tmax + 4 * cfg.pad_s
    fs = cfg.sample_rate
    L = int(round((end - start) * fs))
    delays = S._delays(ifos, cfg.ra_deg, cfg.dec_deg, 0.5 * (start + end))
    m1, m2 = S._masses(mchirp, cfg.mass_ratio)
    out = {}
    for ifo in ifos:
        try:
            ts = fetch(ifo, start - lead, end + 4 * cfg.pad_s)
        except Exception as e:
            out[ifo] = {"error": f"{type(e).__name__}: {e}"}
            continue
        ts = ts[len(ts) - S._fast_even_len(len(ts)):]
        ts, g = S._condition(ts, cfg.f_low, cfg.gate_threshold if gate else None, cfg.gate_width_s, cfg.gate_taper_s,
                               cfg.gate_passes)
        ts = S._taper_ends(ts, cfg.pad_s)
        psd = pycbc.psd.welch(ts, seg_len=int(16 * fs), seg_stride=int(8 * fs), avg_method="median")
        st = ts.to_frequencyseries()
        psd = pycbc.psd.interpolate(psd, st.delta_f)
        if len(psd) != len(st):
            psd.resize(len(st))
        psd = pycbc.psd.inverse_spectrum_truncation(psd, int(4 * fs), low_frequency_cutoff=cfg.f_low)
        base, _ = get_fd_waveform(approximant="TaylorF2", mass1=m1, mass2=m2, delta_f=st.delta_f, f_lower=cfg.f_low)
        base.resize(len(st))
        freqs = np.arange(len(st)) * float(st.delta_f)
        t0 = float(st.start_time)
        x = (start + delays[ifo] - t0) * fs
        i0 = int(round(x))
        hp = base.numpy() * np.exp(-2j * np.pi * freqs * (x - i0) / fs)
        su, corr, norm = S._matched_filter(hp, st, psd, cfg.f_low)
        out[ifo] = {"z": np.abs(su[i0:i0 + L] * norm), "gates": g, "delay_ms": 1e3 * delays[ifo],
                    "strain_max_over_rms": float(np.max(np.abs(ts.numpy())) / np.std(ts.numpy()))}
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, default=Path("runs_b"))
    ap.add_argument("--window", required=True)
    ap.add_argument("--gps", type=float, required=True)
    ap.add_argument("--span", type=float, default=4.0)
    a = ap.parse_args()
    from raven_kn.targeted.datasource import ManifestSource
    from raven_kn.targeted.search import TargetedSearchConfig
    w = next(x for x in json.loads((a.out / "windows.json").read_text()) if x["id"] == a.window)
    c = next(x for x in w["chunks"] if x["gps_start"] <= a.gps < x["gps_end"])
    res = json.loads((a.out / "results" / f"{c['tag']}_targeted_result.json").read_text())
    s = next(x for x in res["subsegments"] if x["gps_start"] <= a.gps < x["gps_end"])
    cfg = TargetedSearchConfig(w["ra_deg"], w["dec_deg"], s["gps_start"], s["gps_end"], statistic="coherent")
    fetch = ManifestSource.load(a.out / "manifests" / f"{a.window}.json", cfg.sample_rate, str(a.out / "frames"))
    print(f"{c['tag']}, sub-segment [{s['gps_start']:.0f}, {s['gps_end']:.0f}], detectors {s['ifos']}; the search: statistic "
          f"{s['loudest_rho_net']:.2f} at {s['loudest_gps']:.2f}, chirp mass {s['loudest_mchirp']:.4f}, SNR "
          f"{ {k: round(v, 1) for k, v in s['loudest_rho_ifo'].items()} }, gates {s['gates']}")
    fs, k0 = cfg.sample_rate, int(round((s["loudest_gps"] - s["gps_start"]) * cfg.sample_rate))
    n = int(a.span * fs)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 1, figsize=(13, 8), sharex=True)
    for row, gate in enumerate((True, False)):
        r = series(cfg, fetch, s["ifos"], s["gps_start"], s["gps_end"], s["loudest_mchirp"], gate)
        print("with the gating of loud glitches:" if gate else "without gating:")
        for ifo, d in r.items():
            if "error" in d:
                print(" ", ifo, d["error"])
                continue
            z = d["z"]
            lo, hi = max(k0 - n, 0), min(k0 + n, len(z))
            k = int(np.argmax(z))
            print(f"  {ifo}: SNR at the candidate {z[k0]:.1f}; largest within {a.span:g} s {z[lo:hi].max():.1f} at "
                  f"{(lo + int(np.argmax(z[lo:hi])) - k0) / fs:+.3f} s; largest of the sub-segment {z[k]:.1f} at "
                  f"{(k - k0) / fs:+.1f} s; median {np.median(z):.2f}; samples above 6: {int(np.sum(z > 6))}; gates at "
                  f"{[round(g - s['loudest_gps'], 2) for g in d['gates']]} s; delay {d['delay_ms']:+.1f} ms; strain max/rms "
                  f"{d['strain_max_over_rms']:.0f}")
            ax[row].plot((np.arange(lo, hi) - k0) / fs, z[lo:hi], label=ifo, lw=0.8)
        ax[row].set_ylabel("|SNR|, " + ("gated" if gate else "not gated"))
        ax[row].set_yscale("log")
        ax[row].legend()
    ax[1].set_xlabel("s from the candidate")
    fig.tight_layout()
    fig.savefig(a.out / "qscans" / f"snr_{a.window}_{a.gps:.0f}.png", dpi=70)


if __name__ == "__main__":
    main()
