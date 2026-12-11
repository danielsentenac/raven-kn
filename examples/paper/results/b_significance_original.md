# B/G significance audit

Snapshot: 2026-12-04T14:55:04.664529+00:00; input `runs_b`.

28 complete usable windows of 30 planned; partial windows are excluded. As in the original B/G window statistic, only sub-segments with 200 slides enter the coverage. Missing detector data and shorter segments are excluded by this fixed eligibility rule; 9 short-slide sub-segments are listed in audit.json.

The candidate statistic uses unmodified slides and identical leave-one-out normalization for all 201 columns, including zero lag. Both zero lag and slides are rounded to the saved three-decimal precision. This establishes algebraic symmetry only, not exchangeability of real time slides.

| Window | N | Removed | Legacy filtered | Legacy all | Legacy rounded | Symmetric unremoved | Pool (model-dependent) | Combined |
|---|---|---|---|---|---|---|---|---|
| w00 | 37 | 0 | 0.86567 | 0.86567 | 0.86567 | 0.86567 | 0.03740 | 0.07480 |
| w01 | 211 | 0 | 0.59701 | 0.59701 | 0.60199 | 0.60199 | 0.30291 | 0.60582 |
| w02 | 380 | 0 | 0.24876 | 0.24876 | 0.24876 | 0.24876 | 0.08076 | 0.16152 |
| w03 | 79 | 0 | 0.52239 | 0.52239 | 0.52239 | 0.52239 | 0.82777 | 1.00000 |
| w04 | 186 | 0 | 0.10448 | 0.10448 | 0.10448 | 0.10448 | 0.40215 | 0.20896 |
| w05 | 324 | 0 | 0.11443 | 0.11443 | 0.11443 | 0.11443 | 0.99374 | 0.22886 |
| w06 | 87 | 0 | 0.41791 | 0.41791 | 0.41791 | 0.41791 | 0.18074 | 0.36148 |
| w07 | 237 | 0 | 0.74627 | 0.74627 | 0.74627 | 0.74627 | 0.09681 | 0.19363 |
| w08 | 301 | 0 | 0.03483 | 0.03483 | 0.03483 | 0.03483 | 0.87814 | 0.06965 |
| w09 | 101 | 0 | 0.86070 | 0.86070 | 0.86070 | 0.86070 | 0.65333 | 1.00000 |
| w10 | 97 | 0 | 0.33831 | 0.33831 | 0.33831 | 0.33831 | 0.67995 | 0.67662 |
| w12 | 62 | 0 | 0.24378 | 0.24378 | 0.24378 | 0.24378 | 0.81079 | 0.48756 |
| w13 | 155 | 0 | 0.39303 | 0.39303 | 0.39303 | 0.39303 | 0.42716 | 0.78607 |
| w14 | 325 | 0 | 0.50746 | 0.50746 | 0.49751 | 0.49254 | 0.63123 | 0.98507 |
| w15 | 111 | 0 | 0.68657 | 0.68657 | 0.68657 | 0.68657 | 0.24338 | 0.48676 |
| w16 | 222 | 0 | 0.12438 | 0.12438 | 0.12438 | 0.12438 | 0.80246 | 0.24876 |
| w17 | 289 | 0 | 0.58209 | 0.58209 | 0.58209 | 0.57214 | 0.43192 | 0.86384 |
| w18 | 87 | 0 | 0.60697 | 0.60697 | 0.60697 | 0.60697 | 0.88284 | 1.00000 |
| w19 | 88 | 0 | 0.45771 | 0.45771 | 0.45771 | 0.45771 | 0.98716 | 0.91542 |
| w21 | 57 | 0 | 0.60697 | 0.60697 | 0.60697 | 0.60697 | 0.55388 | 1.00000 |
| w22 | 79 | 0 | 0.49254 | 0.49254 | 0.49254 | 0.49254 | 0.56889 | 0.98507 |
| w23 | 348 | 0 | 0.00995 | 0.00995 | 0.00995 | 0.00995 | 0.26391 | 0.01990 |
| w24 | 16 | 0 | 0.33831 | 0.33831 | 0.33831 | 0.33831 | 0.51392 | 0.67662 |
| w25 | 214 | 0 | 0.93532 | 0.93532 | 0.93532 | 0.93532 | 0.93383 | 1.00000 |
| w26 | 271 | 0 | 0.83085 | 0.83085 | 0.83085 | 0.83085 | 0.16134 | 0.32269 |
| w27 | 107 | 0 | 0.74129 | 0.74129 | 0.74627 | 0.74627 | 0.98099 | 1.00000 |
| w28 | 186 | 0 | 0.50249 | 0.50249 | 0.50249 | 0.50249 | 0.24181 | 0.48361 |
| w29 | 235 | 0 | 0.11443 | 0.11443 | 0.11443 | 0.10945 | 0.53139 | 0.21891 |

## Noise-window calibration

Exact binomial 95% intervals assume independent windows. The null need not give a continuous uniform distribution: finite ranks and ties can be conservative. These are counts of real windows, not recombinations of their slides. Pool and combined scores reuse the same reference windows, so their counts are dependent and no binomial interval is assigned.

| Method | Threshold | Count | Fraction | 95% interval |
|---|---|---|---|---|
| legacy | 0.01 | 1/28 | 0.0357 | 0.0009–0.1835 |
| legacy | 0.05 | 2/28 | 0.0714 | 0.0088–0.2350 |
| legacy | 0.1 | 2/28 | 0.0714 | 0.0088–0.2350 |
| legacy | 0.5 | 14/28 | 0.5000 | 0.3065–0.6935 |
| unremoved | 0.01 | 1/28 | 0.0357 | 0.0009–0.1835 |
| unremoved | 0.05 | 2/28 | 0.0714 | 0.0088–0.2350 |
| unremoved | 0.1 | 2/28 | 0.0714 | 0.0088–0.2350 |
| unremoved | 0.5 | 15/28 | 0.5357 | 0.3387–0.7249 |
| pool | 0.01 | 0/28 | 0.0000 | dependent |
| pool | 0.05 | 1/28 | 0.0357 | dependent |
| pool | 0.1 | 3/28 | 0.1071 | dependent |
| pool | 0.5 | 12/28 | 0.4286 | dependent |
| both | 0.01 | 0/28 | 0.0000 | dependent |
| both | 0.05 | 1/28 | 0.0357 | dependent |
| both | 0.1 | 3/28 | 0.1071 | dependent |
| both | 0.5 | 14/28 | 0.5000 | dependent |

## Completed injection outputs

| Injection | Status | Removed | Legacy p | Unremoved p | Unremoved winner at injection | Max slide masked / raw |
|---|---|---|---|---|---|---|

## Limits

- A removed candidate without saved unmodified slides remains pending; dropping its sub-segment would change the search window.
- The legacy normalization excludes zero lag from every background denominator. With the same input precision and unmodified data, its background ratios cannot be smaller than the symmetric ones, so this asymmetry is conservative, not evidence of inflated significance.
- The legacy-rounded column isolates normalization from precision: the older outputs round slides but not zero lag. Matching precision can move a tied rank in either direction.
- The pooled-background formula assumes comparable independent sub-segment draws. Different detector networks, noise epochs, sky positions and durations need stratification or validation. Doubling the smaller p-value cannot repair an uncalibrated component.
- More synthetic or recombined windows do not supply independent evidence about the real-data tail.
- Rank symmetry alone is insufficient for the actual deterministic/seeded slide selection. See [Hemerik & Goeman](https://arxiv.org/abs/1411.7565) for randomization-test assumptions and [Was et al.](https://arxiv.org/abs/0906.2120) for limitations from reusing detector data.
