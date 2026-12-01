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
| True (merger in the window) | time x sky x distance | 0.879 | 0.451 | 0.168 |
| Chance | time | 0.015 | 0.000 | 0.000 |
| Chance | time x sky | 0.052 | 0.005 | 0.000 |
| Chance | time x sky x distance | 0.014 | 0.001 | 0.000 |

## Is the joint FAR calibrated on chance pairs?

For unrelated pairs, coincidences in time happen at the rate of the temporal FAR. The joint FAR is calibrated if those kept below a value x happen at a rate x: the ratio below should be 1 (below 1: conservative; above 1: the FAR is too optimistic).

| Joint FAR | one per month | one per year | one per 10 years |
|---|---|---|---|
| time x sky | 0.16 | 0.16 | 0.01 |
| time x sky x distance | 0.04 | 0.03 | 0.00 |

## Overlaps

- True pairs: sky overlap median 42.9 (10-90 %: 2.3-384); distance overlap median 1.0 (10-90 %: 0.4-6.5).
- Chance pairs: sky overlap is 0 in 0.00 of them, above 1 in 0.116.
