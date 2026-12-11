# Kilonova test on the Fink ZTF archive (block D)

874 objects of class 'Kilonova candidate' in Fink, 2020 to 2026 (853 read from Fink, 21 read from ALeRCE); 2 not read.

| Year | Objects | With a distance | Within 500 Mpc | Pass: score | Pass: light curve | Pass (any) | Pass and within reach |
|---|---|---|---|---|---|---|---|
| 2020 | 71 | 9 | 7 | 18 | 1 | 19 | 2 |
| 2021 | 77 | 4 | 3 | 28 | 1 | 29 | 2 |
| 2022 | 200 | 56 | 37 | 16 | 1 | 17 | 4 |
| 2023 | 159 | 49 | 37 | 22 | 1 | 23 | 3 |
| 2024 | 101 | 38 | 31 | 9 | 0 | 9 | 1 |
| 2025 | 194 | 48 | 40 | 31 | 0 | 31 | 8 |
| 2026 | 72 | 27 | 21 | 5 | 0 | 5 | 1 |
| All | 874 | 231 | 176 | 129 | 4 | 133 | 21 |

Pass the test and lie within reach: 21 objects, 3.0 per year (0.25 per month) from 7 years.

What they are (TNS type: the one Fink wrote on an alert, or the one in TNS today):

- not classified in TNS: 8
- SN II: 5
- SN Ia: 3
- SN IIb: 1
- SN Ib-Ca-rich: 1
- SN Ia-91bg-like: 1
- SN Ia-91T-like: 1
- SN, SN II: 1

Age at the pass, from the first detection: median 0.07 d (10-90 %: 0.04-3.04 d).

Host lookup: no host redshift 643, found 231.

## The light curve alone (the test without the classifier score)

Fast evolution: two detection epochs and a fading of 0.3 mag/d or a reddening of 0.3 mag/d, significant, in the first days; pass: also a distance and a peak absolute magnitude in [-17.5, -12.5] at the same epoch.

| | All |
|---|---|
| Objects | 874 |
| Two epochs | 715 |
| Fast evolution | 124 |
| With a distance | 231 |
| Fast, with a distance | 14 |
| of which too bright / too faint at that epoch | 8 / 2 |
| Pass: light curve | 4 |
| Pass and within 500 Mpc | 4 |

Pass by the light curve and lie within reach: 4 objects, 0.6 per year (0.05 per month) from 7 years.
- TNS types of the 4 that pass by the light curve: not classified in TNS 2, SN Ib-Ca-rich 1, SN II 1.
- TNS types of the 124 with a fast evolution: not classified in TNS 117, CV 3, SN IIb 2, SN Ib-Ca-rich 1, SN II 1.
- TNS types of all 874: not classified in TNS 708, SN Ia 87, SN II 28, CV 18, SN IIb 6, SN Ia-91T-like 4, SN 3, SN Ib 2, Varstar 2, Other, SN II 2, SN IIP 2, Nova 2, SN Ib-Ca-rich 1, SN Ia-pec 1, SN Ia-91bg-like 1, SN Ic 1, SLSN-II 1, SN Ic-BL 1, SN, SN II 1, SN Ib/c 1, NA/Unknown, SN IIb, SN Ic-BL 1, SN II, SN Ibn 1.
- Age at the pass by the light curve: median 2.07 d (1.00 to 3.96).

| Object | Year | Distance (Mpc) | Age at the pass (d) | TNS | Why |
|---|---|---|---|---|---|
| ZTF20acowast | 2020 | 26 | 2.12 | - | light curve: peak M = -14.3 in the kilonova range; fading 0.35 +- 0.07 mag/d in g within 4 d |
| ZTF21aagnbev | 2021 | 10 | 3.96 | - | light curve: peak M = -13.3 in the kilonova range; fading 0.33 +- 0.02 mag/d in r within 4 d |
| ZTF22aapisdk | 2022 | 79 | 2.02 | SN Ib-Ca-rich | light curve: peak M = -15.3 in the kilonova range; fading 0.40 +- 0.09 mag/d in g within 4 d |
| ZTF23abtycgb | 2023 | 90 | 1.00 | SN II | light curve: peak M = -15.6 in the kilonova range; fading 0.78 +- 0.14 mag/d in g within 4 d |

## Simulated kilonovae through the same test (light curve only)

| Set | Pass | Median age at the pass |
|---|---|---|
| runs_inj | 23/29 | 1.03 d |
| runs_inj_mixed | 24/30 | 1.30 d |
| runs_inj_rubin | 17/27 | 3.03 d |

| | All | runs_inj | runs_inj_mixed | runs_inj_rubin |
|---|---|---|---|---|
| Objects | 86 | 29 | 30 | 27 |
| Two epochs | 83 | 26 | 30 | 27 |
| Fast evolution | 68 | 23 | 26 | 19 |
| With a distance | 86 | 29 | 30 | 27 |
| Fast, with a distance | 68 | 23 | 26 | 19 |
| of which too bright / too faint at that epoch | 4 / 0 | 0 / 0 | 2 / 0 | 2 / 0 |
| Pass: light curve | 64 | 23 | 24 | 17 |
| Pass and within 500 Mpc | 64 | 23 | 24 | 17 |
