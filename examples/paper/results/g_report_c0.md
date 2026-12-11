# Reach of the targeted search beyond the all-sky searches (block G)

1675 injections ready, 0 missing, 0 waiting for a complete B window; 28 windows.

Provisional legacy significance: slides may have had the loudest candidate removed. Use `b_significance.py` to compare against unmodified slides with symmetric normalization. Incomplete noise windows are excluded; the pooled background uses completed windows only. As in the original window statistic, coverage includes only sub-segments with 200 slides.

| Optimal network SNR | injections | found, window p <= 0.01 | window p <= 0.05 | above all slides of its sub-segment | all-sky, SNR >= 8 | all-sky, significant alert (catalogue) |
|---|---|---|---|---|---|---|
| 0 to 5 | 658 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 |
| 5 to 6 | 117 | 0.00 | 0.00 | 0.02 | 0.00 | 0.00 |
| 6 to 7 | 96 | 0.00 | 0.01 | 0.05 | 0.00 | 0.00 |
| 7 to 8 | 84 | 0.10 | 0.13 | 0.18 | 0.00 | 0.09 |
| 8 to 9 | 72 | 0.21 | 0.25 | 0.36 | 1.00 | 0.31 |
| 9 to 10 | 57 | 0.39 | 0.44 | 0.63 | 1.00 | 0.65 |
| 10 to 12 | 98 | 0.47 | 0.53 | 0.63 | 1.00 | 0.92 |
| 12 to 1e+09 | 493 | 0.71 | 0.72 | 0.83 | 1.00 | 0.97 |

| Distance (Mpc) | injections | found, window p <= 0.01 | window p <= 0.05 | all-sky, SNR >= 8 | all-sky, significant alert |
|---|---|---|---|---|---|
| 40 to 63 | 284 | 0.66 | 0.67 | 0.92 | 0.87 |
| 63 to 99 | 244 | 0.47 | 0.49 | 0.77 | 0.71 |
| 99 to 155 | 278 | 0.31 | 0.34 | 0.64 | 0.54 |
| 155 to 243 | 293 | 0.14 | 0.16 | 0.25 | 0.19 |
| 243 to 382 | 294 | 0.04 | 0.04 | 0.07 | 0.04 |
| 382 to 600 | 282 | 0.00 | 0.00 | 0.00 | 0.00 |

Reach of the targeted search over that of an all-sky search (cube root of the ratio of the sensitive volumes, each injection weighing as its distance cubed; 90 % interval by resampling):

| Windows | window p at most | against SNR >= 8 | against a significant alert |
|---|---|---|---|
| all | 0.01 | 0.84 (0.78 to 0.89) | 0.94 (0.88 to 1.01) |
| all | 0.05 | 0.86 (0.81 to 0.92) | 0.98 (0.92 to 1.04) |
| 35 h | 0.01 | 0.88 (0.76 to 1.00) | 0.98 (0.87 to 1.10) |
| 35 h | 0.05 | 0.89 (0.78 to 1.03) | 1.00 (0.89 to 1.11) |
| 83 h | 0.01 | 0.74 (0.65 to 0.82) | 0.86 (0.77 to 0.92) |
| 83 h | 0.05 | 0.80 (0.71 to 0.88) | 0.92 (0.84 to 1.00) |
| 130 h | 0.01 | 0.87 (0.80 to 0.92) | 0.98 (0.89 to 1.06) |
| 130 h | 0.05 | 0.89 (0.83 to 0.94) | 1.00 (0.91 to 1.09) |

The injections are placed in searched sub-segments only; a window is searched over 65 % of its length (median), and a signal outside is not found.

## With the background of the other windows

A signal in one detector alone is as loud in every slide and the slides never make it significant. Second p-value: the loudest candidate of the window against the loudest candidates of the sub-segments of the other windows (`b_long.window_pool`); then the smaller of the two, doubled. Its smallest value is about the length of the window over that of the background: median 0.039 here (from 0.003 to 0.081).

| Optimal network SNR | injections | slides alone, p <= 0.01 | p <= 0.05 | both, p <= 0.01 | p <= 0.05 | all-sky, SNR >= 8 |
|---|---|---|---|---|---|---|
| 0 to 5 | 658 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 |
| 5 to 6 | 117 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 |
| 6 to 7 | 96 | 0.00 | 0.01 | 0.00 | 0.01 | 0.00 |
| 7 to 8 | 84 | 0.10 | 0.13 | 0.10 | 0.12 | 0.00 |
| 8 to 9 | 72 | 0.21 | 0.25 | 0.19 | 0.24 | 1.00 |
| 9 to 10 | 57 | 0.39 | 0.44 | 0.35 | 0.40 | 1.00 |
| 10 to 12 | 98 | 0.47 | 0.53 | 0.41 | 0.50 | 1.00 |
| 12 to 1e+09 | 493 | 0.71 | 0.72 | 0.70 | 0.73 | 1.00 |

| Injections | number | slides alone, p <= 0.05 | both, p <= 0.05 | all-sky, SNR >= 8 |
|---|---|---|---|---|
| second detector below 4 (optimal SNR) | 1097 | 0.01 | 0.01 | 0.18 |
| second detector at 4 or more | 578 | 0.79 | 0.77 | 0.91 |
| two detectors observing | 1134 | 0.20 | 0.20 | 0.40 |
| three detectors observing | 541 | 0.44 | 0.43 | 0.50 |

Reach over that of an all-sky search with the two p-values (as above):

| Windows | p at most | against SNR >= 8 | against a significant alert |
|---|---|---|---|
| all | 0.01 | 0.82 (0.76 to 0.88) | 0.93 (0.86 to 0.99) |
| all | 0.05 | 0.85 (0.80 to 0.91) | 0.97 (0.90 to 1.03) |
| 35 h | 0.01 | 0.87 (0.74 to 1.00) | 0.98 (0.85 to 1.09) |
| 35 h | 0.05 | 0.89 (0.78 to 1.01) | 1.00 (0.88 to 1.12) |
| 83 h | 0.01 | 0.71 (0.62 to 0.80) | 0.82 (0.74 to 0.90) |
| 83 h | 0.05 | 0.79 (0.72 to 0.86) | 0.91 (0.82 to 0.99) |
| 130 h | 0.01 | 0.87 (0.79 to 0.92) | 0.98 (0.89 to 1.06) |
| 130 h | 0.05 | 0.88 (0.81 to 0.93) | 0.99 (0.88 to 1.06) |
