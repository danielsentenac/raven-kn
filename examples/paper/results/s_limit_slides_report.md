# The same injections without the merger time: a sub-segment of 1024 s and its time slides

960 injections with results, 0 missing. Found: the loudest candidate of the sub-segment within 0.1 s of the merger and a p-value from its time slides of at most 0.01 (at most one slide of 200 as loud), the slides as they are. The SNR is the optimal SNR in the detectors searched.

| Detectors | 4 to 5 | 5 to 6 | 6 to 7 | 7 to 8 | 8 to 9 | 9 to 10 | all | SNR at which half are found | second loudest slide, median (range) | number of slides |
|---|---|---|---|---|---|---|---|---|---|---|
| H1L1 | 0/48 | 0/41 | 2/36 | 10/32 | 16/37 | 41/46 | 69/240 | 8.3 | 7.87 (7.58 to 10.89) | 200 to 200 |
| H1V1 | 0/30 | 1/46 | 3/46 | 10/37 | 11/37 | 23/44 | 48/240 | 9.3 | 7.92 (7.61 to 12.14) | 200 to 200 |
| L1V1 | 0/36 | 0/35 | 5/35 | 8/44 | 18/48 | 23/42 | 54/240 | 9.1 | 7.85 (7.55 to 10.41) | 200 to 200 |
| H1L1V1 | 0/39 | 2/46 | 5/38 | 11/38 | 27/44 | 30/35 | 75/240 | 8.1 | 7.88 (7.71 to 10.01) | 200 to 200 |

## Other definitions of found

| Detectors | n | candidate at the merger time | p at most 0.01 | p at most 0.05 | p at most 0.01, candidate removed from its slides | removed, of those at the merger time | half found, p at most 0.05 | half found, removed |
|---|---|---|---|---|---|---|---|---|
| H1L1 | 240 | 102 | 69 | 83 | 69 | 26/102 | 7.9 | 8.3 |
| H1V1 | 240 | 109 | 48 | 65 | 48 | 3/109 | 8.6 | 9.3 |
| L1V1 | 240 | 115 | 54 | 69 | 54 | 2/115 | 8.5 | 9.1 |
| H1L1V1 | 240 | 109 | 75 | 91 | 75 | 13/109 | 7.7 | 8.1 |
| all | 960 | 435 | 246 | 308 | 246 | 44/435 | 8.2 | 8.7 |

## The signal in its own slides

Without the two-detector requirement a signal loud in one detector is as loud in every slide. Slides of the noise alone: those of the weakest injection of the same site and configuration (optimal SNR 4.0 to 6.4). Found against them: candidate at the merger time and above their second loudest.

| Detectors | n | found, its own slides | found, slides of the noise alone | second loudest slide, its own, injections at the merger time (median) | of the noise alone | half found, its own | half found, noise alone |
|---|---|---|---|---|---|---|---|
| H1L1 | 240 | 69 | 79 | 7.94 | 7.78 | 8.3 | 8.0 |
| H1V1 | 240 | 48 | 89 | 8.66 | 7.77 | 9.3 | 7.8 |
| L1V1 | 240 | 54 | 92 | 8.20 | 7.80 | 9.1 | 7.9 |
| H1L1V1 | 240 | 75 | 75 | 7.97 | 7.89 | 8.1 | 8.1 |
| all | 960 | 246 | 335 | 8.05 | 7.82 | 8.7 | 7.9 |

## Against the window of seconds (runs_limit), injection by injection

The same injections: in the window of 6 s with its 100 off-source trials (found: no trial louder, p = 1/101; or at most one louder), and here. Threshold: the statistic a candidate has to exceed, median over the injections.

| Detectors | n | seconds, none louder | seconds, at most one louder | slides of the noise alone | slides, p at most 0.01 | found in seconds (none louder) and not here | the reverse | threshold, seconds (loudest trial) | threshold, slides (second loudest slide) | half found, seconds | half found, slides |
|---|---|---|---|---|---|---|---|---|---|---|---|
| H1L1 | 240 | 79 | 103 | 79 | 69 | 22 | 12 | 7.46 | 7.87 | 8.1 | 8.3 |
| H1V1 | 240 | 88 | 108 | 89 | 48 | 46 | 6 | 7.45 | 7.92 | 7.8 | 9.3 |
| L1V1 | 240 | 103 | 112 | 92 | 54 | 53 | 4 | 7.33 | 7.85 | 7.6 | 9.1 |
| H1L1V1 | 240 | 86 | 113 | 75 | 75 | 20 | 9 | 7.58 | 7.88 | 7.8 | 8.1 |
| all | 960 | 356 | 436 | 335 | 246 | 141 | 31 | 7.45 | 7.88 | 7.8 | 8.7 |

Candidate at the merger time: 593 in the window of seconds, 435 here. Statistic of those at the merger time in both, this run over the window of seconds (median): 0.995 (434).
