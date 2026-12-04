# Simulated coincidences (block C), scenario O5a-HLV

GW FAR of every event set to 3.9e-07 Hz (one per month); rate of optical candidates 1.14e-05 Hz. Joint FARs scale linearly with both.

- BNS of the simulation: 530, of which 239 farther than any simulated kilonova (not paired).
- True pairs: 873; the window contains the merger in 0.998 of them; median window 83 h.
- Chance pairs: 5650 (0.47 with a BNS alert).

## Fraction of pairs with a joint FAR below a threshold

| Pairs | Joint FAR | one per month | one per year | one per 10 years |
|---|---|---|---|---|
| True (merger in the window) | time | 0.006 | 0.000 | 0.000 |
| True (merger in the window) | time x sky | 0.910 | 0.677 | 0.293 |
| True (merger in the window) | time x searched area | 0.971 | 0.860 | 0.548 |
| True (merger in the window) | time x sky x distance | 0.867 | 0.597 | 0.300 |
| True (merger in the window) | time x searched area x distance | 0.962 | 0.789 | 0.507 |
| Chance | time | 0.013 | 0.000 | 0.000 |
| Chance | time x sky | 0.041 | 0.004 | 0.000 |
| Chance | time x searched area | 0.376 | 0.033 | 0.003 |
| Chance | time x sky x distance | 0.008 | 0.001 | 0.000 |
| Chance | time x searched area x distance | 0.081 | 0.013 | 0.001 |

## Is the joint FAR calibrated on chance pairs?

For unrelated pairs, coincidences in time happen at the rate of the temporal FAR. The joint FAR is calibrated if those kept below a value x happen at a rate x: the ratio below should be 1 (below 1: conservative; above 1: the FAR is too optimistic). With its standard error and the number of chance pairs kept.

| Joint FAR | one per month | one per year | one per 10 years |
|---|---|---|---|
| time x sky | 0.11 +- 0.01 (229) | 0.13 +- 0.03 (25) | 0.11 +- 0.11 (1) |
| time x sky, exact over the sky positions | 0.12 | 0.15 | 0.07 |
| time x searched area | 0.99 +- 0.02 (2126) | 0.96 +- 0.08 (189) | 0.58 +- 0.18 (15) |
| time x searched area, exact over the sky positions | 0.99 | 1.00 | 1.00 |
| time x sky x distance | 0.02 +- 0.00 (48) | 0.02 +- 0.01 (5) | 0.00 +- 0.00 (0) |
| time x searched area x distance | 0.23 +- 0.01 (455) | 0.44 +- 0.06 (71) | 0.28 +- 0.12 (7) |

Why the FAR with the sky overlap is conservative: FAR_time / overlap is an upper bound of the rate of chance coincidences, not that rate. The overlap of an unrelated position has mean 1 (measured on the chance pairs: 0.81 +- 0.14, so its normalisation is right) and exceeds c with a probability of at most 1 / c; for a real map, of much less. The rate is FAR_time x the fraction of the sky at least as probable as the position (searched area / 4 pi), and overlap x fraction says by how much the bound overstates it: for the true pairs, median 0.21 (10-90 %: 0.07-0.34).

The distance overlap of an unrelated pair has no reason to have mean 1 (its reference is a source uniform in volume out to the BNS horizon, which neither the alerts nor the transients are): overlap of sky x distance, mean over the chance pairs 0.13 +- 0.03 (0.27 with a BNS alert, 0.012 with another). The FAR with the distance is conservative by that factor on top of the sky bound, for this mix of alerts only.

## Overlaps

- True pairs: sky overlap median 107.4 (10-90 %: 3.7-2594); distance overlap median 0.8 (10-90 %: 0.2-6.4).
- Chance pairs: sky overlap is 0 in 0.00 of them, above 1 in 0.092.
- True pairs: searched area (sky at least as probable as the true position) median 81 deg2 (10-90 %: 2-1547).
