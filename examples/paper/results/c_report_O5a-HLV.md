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
| True (merger in the window) | time x sky x distance | 0.867 | 0.597 | 0.300 |
| Chance | time | 0.013 | 0.000 | 0.000 |
| Chance | time x sky | 0.041 | 0.004 | 0.000 |
| Chance | time x sky x distance | 0.008 | 0.001 | 0.000 |

## Is the joint FAR calibrated on chance pairs?

For unrelated pairs, coincidences in time happen at the rate of the temporal FAR. The joint FAR is calibrated if those kept below a value x happen at a rate x: the ratio below should be 1 (below 1: conservative; above 1: the FAR is too optimistic).

| Joint FAR | one per month | one per year | one per 10 years |
|---|---|---|---|
| time x sky | 0.11 | 0.13 | 0.11 |
| time x sky x distance | 0.02 | 0.02 | 0.00 |

## Overlaps

- True pairs: sky overlap median 107.4 (10-90 %: 3.7-2594); distance overlap median 0.8 (10-90 %: 0.2-6.4).
- Chance pairs: sky overlap is 0 in 0.00 of them, above 1 in 0.092.
