# B/G significance audit

Snapshot: 2026-12-04T15:06:48.822171+00:00; input `runs_b_c0`.

7 complete usable windows of 30 planned; partial windows are excluded. As in the original B/G window statistic, only sub-segments with 200 slides enter the coverage. Missing detector data and shorter segments are excluded by this fixed eligibility rule; 2 short-slide sub-segments are listed in audit.json.

The candidate statistic uses unmodified slides and identical leave-one-out normalization for all 201 columns, including zero lag. Both zero lag and slides are rounded to the saved three-decimal precision. This establishes algebraic symmetry only, not exchangeability of real time slides.

| Window | N | Removed | Legacy filtered | Legacy all | Legacy rounded | Symmetric unremoved | Pool (model-dependent) | Combined |
|---|---|---|---|---|---|---|---|---|
| w01 | 211 | 0 | 0.77612 | 0.77612 | 0.77612 | 0.77612 | 0.23821 | 0.47642 |
| w13 | 155 | 0 | 0.37811 | 0.37811 | 0.37811 | 0.37811 | 0.52621 | 0.75622 |
| w17 | 289 | 0 | 0.67164 | 0.67164 | 0.67164 | 0.66667 | 0.56363 | 1.00000 |
| w19 | 88 | 0 | 0.46766 | 0.46766 | 0.46766 | 0.46766 | 0.69350 | 0.93532 |
| w21 | 57 | 0 | 0.64179 | 0.64179 | 0.64179 | 0.64179 | 0.38887 | 0.77774 |
| w22 | 79 | 0 | 0.58209 | 0.58209 | 0.58209 | 0.58209 | 0.45740 | 0.91481 |
| w27 | 107 | 0 | 0.55224 | 0.55224 | 0.55224 | 0.55224 | 0.98854 | 1.00000 |

## Noise-window calibration

Exact binomial 95% intervals assume independent windows. The null need not give a continuous uniform distribution: finite ranks and ties can be conservative. These are counts of real windows, not recombinations of their slides. Pool and combined scores reuse the same reference windows, so their counts are dependent and no binomial interval is assigned.

| Method | Threshold | Count | Fraction | 95% interval |
|---|---|---|---|---|
| legacy | 0.01 | 0/7 | 0.0000 | 0.0000–0.4096 |
| legacy | 0.05 | 0/7 | 0.0000 | 0.0000–0.4096 |
| legacy | 0.1 | 0/7 | 0.0000 | 0.0000–0.4096 |
| legacy | 0.5 | 2/7 | 0.2857 | 0.0367–0.7096 |
| unremoved | 0.01 | 0/7 | 0.0000 | 0.0000–0.4096 |
| unremoved | 0.05 | 0/7 | 0.0000 | 0.0000–0.4096 |
| unremoved | 0.1 | 0/7 | 0.0000 | 0.0000–0.4096 |
| unremoved | 0.5 | 2/7 | 0.2857 | 0.0367–0.7096 |
| pool | 0.01 | 0/7 | 0.0000 | dependent |
| pool | 0.05 | 0/7 | 0.0000 | dependent |
| pool | 0.1 | 0/7 | 0.0000 | dependent |
| pool | 0.5 | 3/7 | 0.4286 | dependent |
| both | 0.01 | 0/7 | 0.0000 | dependent |
| both | 0.05 | 0/7 | 0.0000 | dependent |
| both | 0.1 | 0/7 | 0.0000 | dependent |
| both | 0.5 | 1/7 | 0.1429 | dependent |

## Completed injection outputs

| Injection | Status | Removed | Legacy p | Unremoved p | Unremoved winner at injection | Max slide masked / raw |
|---|---|---|---|---|---|---|
| w00_g000 | incomplete_noise_window | - | pending | pending | - | pending / pending |
| w00_g003 | incomplete_noise_window | - | pending | pending | - | pending / pending |
| w01_g043 | available | True | 0.00498 | 0.05473 | True | 7.68100 / 18.87400 |
| w13_g019 | available | False | 0.37313 | 0.37313 | False | 48.84500 / 48.84500 |
| w13_g034 | available | False | 0.37811 | 0.37811 | False | 7.99500 / 7.99500 |
| w13_g044 | available | False | 0.37811 | 0.37811 | False | 31.95100 / 31.95100 |
| w17_g035 | available | False | 0.67164 | 0.66667 | False | 7.88300 / 7.88300 |
| w19_g031 | available | True | 0.00498 | 0.01493 | True | 7.56700 / 19.08100 |
| w22_g016 | available | True | 0.00498 | 0.00498 | True | 8.04300 / 31.88700 |
| w27_g058 | available | True | 0.00498 | 0.00995 | True | 7.74700 / 41.79500 |

Reruns reproducing the original candidate time, statistic and masked slides (absolute tolerance 0.001, relative 1e-6): 4/4.

## Synthetic algebra check

10000 independent mock windows; seed 20261204. Legacy p was smaller in 0, larger in 1150.

| Threshold | Symmetric count | 95% interval |
|---|---|---|
| 0.01 | 89/10000 | 0.0072–0.0109 |
| 0.05 | 500/10000 | 0.0458–0.0545 |
| 0.1 | 1020/10000 | 0.0961–0.1081 |
| 0.5 | 4973/10000 | 0.4875–0.5071 |

## Limits

- A removed candidate without saved unmodified slides remains pending; dropping its sub-segment would change the search window.
- The legacy normalization excludes zero lag from every background denominator. With the same input precision and unmodified data, its background ratios cannot be smaller than the symmetric ones, so this asymmetry is conservative, not evidence of inflated significance.
- The legacy-rounded column isolates normalization from precision: the older outputs round slides but not zero lag. Matching precision can move a tied rank in either direction.
- The pooled-background formula assumes comparable independent sub-segment draws. Different detector networks, noise epochs, sky positions and durations need stratification or validation. Doubling the smaller p-value cannot repair an uncalibrated component.
- More synthetic or recombined windows do not supply independent evidence about the real-data tail.
- Rank symmetry alone is insufficient for the actual deterministic/seeded slide selection. See [Hemerik & Goeman](https://arxiv.org/abs/1411.7565) for randomization-test assumptions and [Was et al.](https://arxiv.org/abs/0906.2120) for limitations from reusing detector data.
