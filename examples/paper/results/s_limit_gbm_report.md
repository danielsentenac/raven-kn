# Limit of detectability in a window of seconds (binary neutron stars, O4b)

960 injections with results, 0 missing. Found: the loudest candidate within 0.1 s of the merger and above the 100 off-source trials of its site and configuration. The SNR is the optimal SNR in the detectors searched.

| Detectors | 4 to 5 | 5 to 6 | 6 to 7 | 7 to 8 | 8 to 9 | 9 to 10 | all | SNR at which half are found (90 % interval) | loudest off-source trial, median (range) |
|---|---|---|---|---|---|---|---|---|---|
| H1L1 | 0/48 | 1/41 | 5/36 | 13/32 | 22/37 | 42/46 | 83/240 | 7.9 (7.7 to 8.1) | 7.38 (7.00 to 15.43) |
| H1V1 | 0/30 | 4/46 | 6/46 | 17/37 | 27/37 | 38/44 | 92/240 | 7.7 (7.5 to 8.0) | 7.31 (6.99 to 27.33) |
| L1V1 | 0/36 | 1/35 | 8/35 | 23/44 | 40/48 | 38/42 | 110/240 | 7.4 (7.3 to 7.6) | 7.17 (6.88 to 13.35) |
| H1L1V1 | 0/39 | 1/46 | 8/38 | 18/38 | 29/44 | 32/35 | 88/240 | 7.8 (7.5 to 8.0) | 7.56 (7.15 to 15.50) |

## With one louder off-source trial allowed

Found: at most one of the 100 off-source trials is louder (false-alarm probability at most 2/101). A single glitch among the trials of a site then no longer hides every signal of that site.

| Detectors | found, none louder | found, at most one louder | same, SNR of 8 and above | SNR at which half are found | distance found by half (Mpc) | second loudest off-source trial, median (range) | sites with a trial above 8.5 |
|---|---|---|---|---|---|---|---|
| H1L1 | 83/240 | 103/240 | 75/83 | 7.4 | 298 (166 to 520) | 7.21 (6.95 to 7.64) | s06, s11, s12, s14 |
| H1V1 | 92/240 | 112/240 | 75/81 | 7.2 | 250 (116 to 373) | 7.21 (6.76 to 7.61) | s11, s12, s14 |
| L1V1 | 110/240 | 119/240 | 82/90 | 7.2 | 234 (117 to 399) | 7.09 (6.81 to 8.02) | s06 |
| H1L1V1 | 88/240 | 112/240 | 71/79 | 7.1 | 321 (207 to 538) | 7.33 (7.07 to 8.74) | s06, s11, s12, s14 |

## As a distance

Distance at which half are found for two stars of 1.4 solar masses seen face-on, at the position and time of each site (median over the sites, smallest and largest), and the distance at which the same source has an optimal SNR of 8 in the same detectors.

| Detectors | found by half (Mpc) | optimal SNR of 8 (Mpc) | ratio |
|---|---|---|---|
| H1L1 | 276 (153 to 482) | 274 | 1.01 |
| H1V1 | 232 (107 to 346) | 225 | 1.03 |
| L1V1 | 227 (114 to 387) | 211 | 1.07 |
| H1L1V1 | 295 (190 to 494) | 287 | 1.03 |

## By kind of source

| Detectors | within 30 degrees of the axis | others | total mass at most 3.2 | above | mass ratio below 1.3 | above | statistic over optimal SNR, found (median) |
|---|---|---|---|---|---|---|---|
| H1L1 | 42/120 | 41/120 | 31/93 | 52/147 | 50/141 | 33/99 | 1.01 |
| H1V1 | 45/120 | 47/120 | 29/81 | 63/159 | 56/146 | 36/94 | 1.05 |
| L1V1 | 55/120 | 55/120 | 43/86 | 67/154 | 66/134 | 44/106 | 1.01 |
| H1L1V1 | 45/120 | 43/120 | 32/87 | 56/153 | 60/148 | 28/92 | 1.04 |

## Against the reference (runs_limit_grb), injection by injection

The same injections and sites in the reference run and in this run, each with its own off-source trials, by the viewing angle from the nearer pole. Gained: found here and not in the reference; lost: the reverse. p: two-sided sign test on gained and lost.

### Found: no off-source trial louder

| Detectors | Viewing angle (degrees) | n | reference | this run | gained | lost | p | loudest trial, reference (median) | this run |
|---|---|---|---|---|---|---|---|---|---|
| H1L1 | below 30 | 138 | 55 | 49 | 0 | 6 | 0.031 | 7.05 | 7.37 |
| H1L1 | 30 to 60 | 50 | 17 | 15 | 0 | 2 | 0.5 | 7.07 | 7.35 |
| H1L1 | above 60 | 52 | 18 | 19 | 1 | 0 | 1 | 7.02 | 7.38 |
| H1V1 | below 30 | 133 | 51 | 50 | 1 | 2 | 1 | 7.17 | 7.31 |
| H1V1 | 30 to 60 | 47 | 18 | 17 | 0 | 1 | 1 | 7.19 | 7.31 |
| H1V1 | above 60 | 60 | 24 | 25 | 1 | 0 | 1 | 7.09 | 7.30 |
| L1V1 | below 30 | 136 | 71 | 63 | 0 | 8 | 0.0078 | 6.87 | 7.15 |
| L1V1 | 30 to 60 | 41 | 18 | 17 | 0 | 1 | 1 | 6.84 | 7.19 |
| L1V1 | above 60 | 63 | 34 | 30 | 0 | 4 | 0.12 | 6.85 | 7.13 |
| H1L1V1 | below 30 | 140 | 59 | 54 | 0 | 5 | 0.062 | 7.05 | 7.47 |
| H1L1V1 | 30 to 60 | 47 | 24 | 21 | 0 | 3 | 0.25 | 7.10 | 7.61 |
| H1L1V1 | above 60 | 53 | 13 | 13 | 2 | 2 | 1 | 7.06 | 7.56 |
| all | below 30 | 547 | 236 | 216 | 1 | 21 | 1.1e-05 | 6.99 | 7.35 |
| all | 30 to 60 | 185 | 77 | 70 | 0 | 7 | 0.016 | 7.05 | 7.38 |
| all | above 60 | 228 | 89 | 87 | 4 | 6 | 0.75 | 6.97 | 7.32 |

### Found: at most one off-source trial louder

| Detectors | Viewing angle (degrees) | n | reference | this run | gained | lost | p | loudest trial, reference (median) | this run |
|---|---|---|---|---|---|---|---|---|---|
| H1L1 | below 30 | 138 | 67 | 62 | 1 | 6 | 0.12 | 7.05 | 7.37 |
| H1L1 | 30 to 60 | 50 | 23 | 20 | 0 | 3 | 0.25 | 7.07 | 7.35 |
| H1L1 | above 60 | 52 | 21 | 21 | 0 | 0 | 1 | 7.02 | 7.38 |
| H1V1 | below 30 | 133 | 65 | 63 | 1 | 3 | 0.62 | 7.17 | 7.31 |
| H1V1 | 30 to 60 | 47 | 22 | 19 | 0 | 3 | 0.25 | 7.19 | 7.31 |
| H1V1 | above 60 | 60 | 29 | 30 | 1 | 0 | 1 | 7.09 | 7.30 |
| L1V1 | below 30 | 136 | 75 | 70 | 0 | 5 | 0.062 | 6.87 | 7.15 |
| L1V1 | 30 to 60 | 41 | 18 | 17 | 0 | 1 | 1 | 6.84 | 7.19 |
| L1V1 | above 60 | 63 | 38 | 32 | 0 | 6 | 0.031 | 6.85 | 7.13 |
| H1L1V1 | below 30 | 140 | 71 | 67 | 0 | 4 | 0.12 | 7.05 | 7.47 |
| H1L1V1 | 30 to 60 | 47 | 29 | 26 | 0 | 3 | 0.25 | 7.10 | 7.61 |
| H1L1V1 | above 60 | 53 | 23 | 19 | 0 | 4 | 0.12 | 7.06 | 7.56 |
| all | below 30 | 547 | 278 | 262 | 2 | 18 | 0.0004 | 6.99 | 7.35 |
| all | 30 to 60 | 185 | 92 | 82 | 0 | 10 | 0.002 | 7.05 | 7.38 |
| all | above 60 | 228 | 111 | 102 | 1 | 10 | 0.012 | 6.97 | 7.32 |

Statistic of the injections whose candidate is at the merger time in both runs, this run over the reference (median): viewing angle below 30, 1.012 (343); viewing angle 30 to 60, 1.013 (113); viewing angle above 60, 1.014 (129).

