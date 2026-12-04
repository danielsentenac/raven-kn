# Simulated coincidences (block C), scenario O4-HLV

GW FAR of every event set to 3.9e-07 Hz (one per month); rate of optical candidates 1.14e-05 Hz. Joint FARs scale linearly with both.

- BNS of the simulation: 281, of which 66 farther than any simulated kilonova (not paired).
- True pairs: 643; the window contains the merger in 0.998 of them; median window 83 h.
- Chance pairs: 4405 (0.32 with a BNS alert).

## Fraction of pairs with a joint FAR below a threshold

| Pairs | Joint FAR | one per month | one per year | one per 10 years |
|---|---|---|---|---|
| True (merger in the window) | time | 0.008 | 0.000 | 0.000 |
| True (merger in the window) | time x sky | 0.876 | 0.488 | 0.118 |
| True (merger in the window) | time x searched area | 0.956 | 0.768 | 0.393 |
| True (merger in the window) | time x sky x distance | 0.879 | 0.451 | 0.168 |
| True (merger in the window) | time x searched area x distance | 0.955 | 0.740 | 0.392 |
| Chance | time | 0.015 | 0.000 | 0.000 |
| Chance | time x sky | 0.052 | 0.005 | 0.000 |
| Chance | time x searched area | 0.369 | 0.033 | 0.003 |
| Chance | time x sky x distance | 0.014 | 0.001 | 0.000 |
| Chance | time x searched area x distance | 0.101 | 0.015 | 0.000 |

## Is the joint FAR calibrated on chance pairs?

For unrelated pairs, coincidences in time happen at the rate of the temporal FAR. The joint FAR is calibrated if those kept below a value x happen at a rate x: the ratio below should be 1 (below 1: conservative; above 1: the FAR is too optimistic). With its standard error and the number of chance pairs kept.

| Joint FAR | one per month | one per year | one per 10 years |
|---|---|---|---|
| time x sky | 0.16 +- 0.01 (231) | 0.16 +- 0.04 (24) | 0.01 +- 0.01 (1) |
| time x sky, exact over the sky positions | 0.14 | 0.15 | 0.04 |
| time x searched area | 0.98 +- 0.02 (1625) | 1.08 +- 0.11 (144) | 1.16 +- 0.37 (14) |
| time x searched area, exact over the sky positions | 0.99 | 1.00 | 1.00 |
| time x sky x distance | 0.04 +- 0.01 (60) | 0.03 +- 0.02 (4) | 0.00 +- 0.00 (0) |
| time x searched area x distance | 0.32 +- 0.02 (445) | 0.38 +- 0.06 (64) | 0.18 +- 0.14 (2) |

Why the FAR with the sky overlap is conservative: FAR_time / overlap is an upper bound of the rate of chance coincidences, not that rate. The overlap of an unrelated position has mean 1 (measured on the chance pairs: 0.97 +- 0.10, so its normalisation is right) and exceeds c with a probability of at most 1 / c; for a real map, of much less. The rate is FAR_time x the fraction of the sky at least as probable as the position (searched area / 4 pi), and overlap x fraction says by how much the bound overstates it: for the true pairs, median 0.23 (10-90 %: 0.06-0.34).

The distance overlap of an unrelated pair has no reason to have mean 1 (its reference is a source uniform in volume out to the BNS horizon, which neither the alerts nor the transients are): overlap of sky x distance, mean over the chance pairs 0.23 +- 0.07 (0.65 with a BNS alert, 0.032 with another). The FAR with the distance is conservative by that factor on top of the sky bound, for this mix of alerts only.

## Overlaps

- True pairs: sky overlap median 42.9 (10-90 %: 2.3-384); distance overlap median 1.0 (10-90 %: 0.4-6.5).
- Chance pairs: sky overlap is 0 in 0.00 of them, above 1 in 0.116.
- True pairs: searched area (sky at least as probable as the true position) median 206 deg2 (10-90 %: 7-4726).
