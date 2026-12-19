# Further checks: bubbles by latitude band, eROSITA lobes, isotropic spectrum, 12–21 GeV feature (2026-12-02)

`scripts/referee_open_items.py`, `scripts/referee_open_items_figures.py`; 2° response-folded cells; the six diffuse configurations and four bubbles descriptions of the 11-18 diagnostics (24 fits). Intensities are E² dN/dE in 10⁻⁷ GeV cm⁻² s⁻¹ sr⁻¹.

## Bubbles intensity by latitude band, against Hooper & Slatyer (2013)

Hooper & Slatyer give no table. Their points are read from the vector figure files of Fig. 4 in the arXiv source (coordinates, not by eye; `external/hooper_slatyer_2013/`). Ours: fitted bubbles counts in each band, north and south together, over the exposure inside the 2014 outline; with NFW; median over the six diffuse configurations [range]. H&S: mean of their points whose energy lies in our bin [their 1σ on that mean]. Ratio: ours / H&S.

| band | E (GeV) | H&S | structured | flat | residual-derived | substructured | ratio (four descriptions) |
|---|---|---|---|---|---|---|---|
| 10-20° | 7.3 | 3.7 ± 0.5 | 9.3 [8.9–9.5] | 5.2 [5.0–5.3] | 3.8 [2.6–4.2] | 6.6 [6.3–6.7] | 3.83–9.27 |
| 10-20° | 12.3 | 3.4 ± 0.6 | 7.5 [7.1–7.6] | 5.0 [4.9–5.1] | 3.6 [2.7–3.9] | 6.1 [5.9–6.1] | 3.59–7.45 |
| 10-20° | 20.8 | 2.9 ± 0.5 | 6.6 [6.3–6.7] | 4.3 [4.3–4.4] | 3.2 [2.2–3.4] | 5.6 [5.4–5.7] | 3.18–6.58 |
| 10-20° | 35.1 | 2.7 ± 0.8 | 6.6 [6.4–6.8] | 4.0 [3.9–4.1] | 2.9 [2.4–3.3] | 5.8 [5.6–5.9] | 2.91–6.62 |
| 10-20° | 59.2 | 0.7 ± 1.1 | 5.7 [5.4–5.7] | 3.4 [3.3–3.5] | 2.4 [1.7–2.7] | 4.5 [4.4–4.6] | 2.37–5.69 |
| 20-30° | 7.3 | 5.6 ± 0.4 | 7.2 [6.9–7.3] | 5.2 [5.0–5.3] | 5.3 [4.3–5.8] | 6.9 [6.7–7.0] | 5.17–7.18 |
| 20-30° | 12.3 | 3.9 ± 0.4 | 5.8 [5.5–5.9] | 5.0 [4.9–5.1] | 4.9 [4.0–5.3] | 6.5 [6.3–6.6] | 4.90–6.45 |
| 20-30° | 20.8 | 3.6 ± 0.4 | 5.1 [4.9–5.2] | 4.3 [4.3–4.4] | 4.3 [3.4–4.6] | 5.7 [5.6–5.8] | 4.33–5.70 |
| 20-30° | 35.1 | 2.4 ± 0.6 | 5.1 [4.9–5.3] | 4.0 [3.9–4.1] | 3.8 [3.2–4.2] | 5.5 [5.3–5.6] | 3.78–5.46 |
| 20-30° | 59.2 | 2.7 ± 0.7 | 4.4 [4.2–4.4] | 3.4 [3.3–3.5] | 3.3 [2.7–3.6] | 4.6 [4.5–4.7] | 3.29–4.57 |
| 30-40° | 7.3 | 4.6 ± 0.3 | 4.6 [4.4–4.7] | 5.2 [5.0–5.3] | 5.0 [4.7–5.3] | 5.7 [5.5–5.9] | 4.62–5.73 |
| 30-40° | 12.3 | 4.7 ± 0.4 | 3.7 [3.5–3.8] | 5.0 [4.9–5.1] | 4.5 [4.4–4.9] | 5.4 [5.2–5.5] | 3.71–5.36 |
| 30-40° | 20.8 | 3.6 ± 0.4 | 3.3 [3.2–3.3] | 4.3 [4.3–4.4] | 4.0 [3.7–4.3] | 4.7 [4.6–4.8] | 3.28–4.70 |
| 30-40° | 35.1 | 2.5 ± 0.5 | 3.3 [3.2–3.4] | 4.0 [3.9–4.1] | 3.6 [3.3–3.8] | 4.3 [4.2–4.5] | 3.30–4.31 |
| 30-40° | 59.2 | 2.3 ± 0.6 | 2.8 [2.7–2.9] | 3.4 [3.3–3.5] | 3.1 [3.0–3.3] | 3.8 [3.7–3.9] | 2.84–3.79 |
| 40-50° | 7.3 | 5.5 ± 0.4 | 4.8 [4.6–4.9] | 5.2 [5.0–5.3] | 5.2 [4.8–5.4] | 4.6 [4.5–4.8] | 4.65–5.21 |
| 40-50° | 12.3 | 5.1 ± 0.5 | 3.8 [3.7–3.9] | 5.0 [4.9–5.1] | 4.7 [4.4–4.9] | 4.3 [4.2–4.4] | 3.84–4.97 |
| 40-50° | 20.8 | 4.4 ± 0.5 | 3.4 [3.3–3.4] | 4.3 [4.3–4.4] | 4.1 [3.9–4.3] | 3.8 [3.7–3.9] | 3.39–4.35 |
| 40-50° | 35.1 | 3.3 ± 0.7 | 3.4 [3.3–3.5] | 4.0 [3.9–4.1] | 3.8 [3.4–3.9] | 3.6 [3.5–3.7] | 3.41–3.99 |
| 40-50° | 59.2 | 3.4 ± 0.8 | 2.9 [2.8–3.0] | 3.4 [3.3–3.5] | 3.2 [3.0–3.4] | 3.1 [3.0–3.2] | 2.93–3.42 |

Ours / H&S, summed over the five bins 5.6–77 GeV, by band: 10-20°: structured 2.65, flat 1.63, residual-derived 1.18, substructured 2.12; 20-30°: structured 1.52, flat 1.20, residual-derived 1.19, substructured 1.60; 30-40°: structured 1.01, flat 1.24, residual-derived 1.14, substructured 1.35; 40-50°: structured 0.85, flat 1.01, residual-derived 0.97, substructured 0.89.

## Do the uniform eROSITA lobes hold emission assigned to the bubbles elsewhere?

Inside the 2014 footprint at |b| ≥ 10°, with NFW; median over the six diffuse configurations [range]. Bubbles: counts over the exposure inside the outline. 'Lobes' is the brightness of the fitted (uniform) eROSITA lobes there. 'Without lobes' is the bubbles intensity when the fit is repeated without the two lobe templates. Ackermann et al. 2014: Table 2 value [systematic band], mean over the points in our bin.

| bubbles | E (GeV) | bubbles | lobes | bubbles + lobes | bubbles, fit without lobes | Ackermann et al. 2014 |
|---|---|---|---|---|---|---|
| structured | 12.3 | 4.99 [4.74–5.10] | 0.74 [0.67–0.78] | 5.74 [5.41–5.87] | 5.10 [4.90–5.18] | 5.81 [5.08–7.54] |
| structured | 20.8 | 4.41 [4.25–4.47] | 0.58 [0.51–0.59] | 4.99 [4.76–5.00] | 4.48 [4.37–4.53] | 5.52 [4.23–6.82] |
| structured | 35.1 | 4.44 [4.26–4.54] | 0.46 [0.34–0.51] | 4.88 [4.74–4.97] | 4.48 [4.30–4.55] | 4.65 [3.76–5.75] |
| flat | 12.3 | 4.97 [4.93–5.10] | 0.71 [0.63–0.75] | 5.69 [5.63–5.86] | 5.03 [4.86–5.13] | 5.81 [5.08–7.54] |
| flat | 20.8 | 4.35 [4.32–4.42] | 0.55 [0.49–0.57] | 4.90 [4.88–4.96] | 4.40 [4.32–4.46] | 5.52 [4.23–6.82] |
| flat | 35.1 | 3.99 [3.90–4.08] | 0.47 [0.33–0.57] | 4.48 [4.37–4.55] | 4.01 [3.87–4.10] | 4.65 [3.76–5.75] |
| residual-derived | 12.3 | 4.41 [3.96–4.57] | 0.34 [0.29–0.40] | 4.76 [4.32–4.92] | 4.47 [4.02–4.61] | 5.81 [5.08–7.54] |
| residual-derived | 20.8 | 3.86 [3.36–4.01] | 0.17 [0.12–0.23] | 4.03 [3.56–4.17] | 3.88 [3.40–4.02] | 5.52 [4.23–6.82] |
| residual-derived | 35.1 | 3.53 [3.20–3.65] | 0.14 [0.09–0.22] | 3.66 [3.33–3.78] | 3.56 [3.23–3.67] | 4.65 [3.76–5.75] |
| substructured | 12.3 | 5.42 [5.28–5.54] | 0.84 [0.73–0.93] | 6.23 [6.07–6.47] | 5.41 [5.33–5.50] | 5.81 [5.08–7.54] |
| substructured | 20.8 | 4.84 [4.72–4.94] | 0.67 [0.53–0.70] | 5.49 [5.31–5.62] | 4.82 [4.76–4.92] | 5.52 [4.23–6.82] |
| substructured | 35.1 | 4.62 [4.52–4.80] | 0.56 [0.44–0.67] | 5.21 [5.01–5.46] | 4.58 [4.51–4.71] | 4.65 [3.76–5.75] |

Over the 24 fits: the lobes inside the footprint are 2%–17% of the bubbles intensity at 12–35 GeV. Without the lobes the bubbles change by -1.8% to +3.7% (5.6–130 GeV) and −2lnL rises by 109–464 (12 fewer parameters). ΔZ -0.3 to +4.9; NFW counts at 20.8 GeV 0.92–1.53 of the fit with lobes.
Check: the fits with lobes reproduce the 11-18 results (Z within 0.00, NFW counts at 20.8 GeV within 0.0%).

## The isotropic component with the LAT isotropic spectrum

`iso_P8R3_ULTRACLEAN_V3_v1` evaluated at the bin centers. 'Fixed': held at the LAT level. 'One normalization': LAT spectral shape, one free normalization across bins. Δ(−2lnL) is relative to the paper's fit (free per bin), with NFW. Ranges over the bubbles descriptions.

**5.6–130 GeV (six bins)**

| configuration | fixed: Δ(−2lnL) (6 fewer) | NFW 20.8 GeV / free | ΔZ | one normalization: Δ(−2lnL) (5 fewer) | normalization / LAT | NFW 20.8 GeV / free | ΔZ |
|---|---|---|---|---|---|---|---|
| Totani, 1-gas | 37–126 | 1.04–1.10 | +0.9–+3.3 | 0.9–8.6 | 0.71–0.82 | 0.99–0.99 | -0.0–+0.0 |
| Totani, 5-ring | 11–91 | 0.71–1.01 | -2.0–-0.2 | 2.8–4.9 | 0.56–0.91 | 0.98–1.15 | -0.1–+0.6 |
| best, 1-gas | 180–331 | 1.04–1.17 | +5.5–+9.1 | 2.4–5.6 | 0.55–0.63 | 0.95–0.98 | -0.1–-0.0 |
| best, 5-ring | 36–163 | 1.01–1.41 | +0.0–+1.5 | 1.7–5.7 | 0.52–0.78 | 0.90–1.04 | -0.0–+0.3 |
| A2020 | 12–67 | 0.98–1.02 | -0.1–+0.3 | 0.7–6.1 | 0.42–0.78 | 0.99–1.01 | -0.1–+0.0 |
| Galp21, 1-gas | 194–343 | 1.04–1.17 | +3.5–+6.7 | 2.8–8.3 | 0.51–0.60 | 0.96–0.98 | -0.2–-0.0 |

**1.16–130 GeV (nine bins)**

| configuration | fixed: Δ(−2lnL) (9 fewer) | NFW 20.8 GeV / free | ΔZ | one normalization: Δ(−2lnL) (8 fewer) | normalization / LAT | NFW 20.8 GeV / free | ΔZ |
|---|---|---|---|---|---|---|---|
| Totani, 1-gas | 663–1077 | 1.04–1.10 | +1.2–+3.7 | 21.9–31.9 | 0.58–0.67 | 0.92–0.98 | -0.6–-0.0 |
| Totani, 5-ring | 247–1247 | 0.71–1.01 | -4.7–-0.2 | 37.6–119.1 | 0.28–0.78 | 0.85–2.22 | -0.3–+3.1 |
| best, 1-gas | 2342–3026 | 1.04–1.17 | +14.1–+23.5 | 59.6–72.8 | 0.35–0.42 | 0.83–0.93 | -1.1–-0.5 |
| best, 5-ring | 1084–2512 | 1.01–1.41 | -1.0–+3.7 | 49.8–78.1 | 0.23–0.54 | 1.03–1.46 | +1.0–+2.1 |
| A2020 | 338–949 | 0.98–1.02 | -3.5–-0.8 | 29.6–54.3 | 0.01–0.72 | 0.99–1.04 | -0.2–+0.4 |
| Galp21, 1-gas | 2677–3454 | 1.04–1.17 | +7.9–+13.9 | 70.2–83.8 | 0.29–0.42 | 0.85–0.95 | -1.7–-0.8 |

Inner fits short of the convergence criterion: 6.

## Can a foreground mismatch produce the 12–21 GeV feature without a halo?

Fitted model: best 1-gas, structured, unif, haslam (the paper's Fig. 2, left panel, black points). Each true model is fitted to the data WITHOUT an NFW component; 200 Poisson skies are drawn from it and fitted with the fitted model plus a signed NFW amplitude per bin. Entries: NFW counts, median [16–84%], and the number of skies at or above the data.

Data, NFW counts: 7.3 GeV: 5,658, 12.3 GeV: 6,869, 20.8 GeV: 4,271, 35.1 GeV: 1,471, 59.2 GeV: 492, 100 GeV: 279.

| true model (no halo) | 12.3 GeV | ≥ data | 20.8 GeV | ≥ data | both | largest at 20.8 GeV | 35.1 GeV | ≥ data |
|---|---|---|---|---|---|---|---|---|
| best 1-gas, structured, unif, haslam (matched) | 170 [-669, 719] | 0/200 | 11 [-574, 571] | 0/200 | 0/200 | 1,288 | -70 [-345, 301] | 0/200 |
| best 1-gas, flat, unif, haslam | -829 [-1,563, -91] | 0/200 | -370 [-851, 116] | 0/200 | 0/200 | 1,227 | -169 [-517, 168] | 0/200 |
| best 1-gas, substructured, unif, haslam | 2,784 [1,993, 3,477] | 0/200 | 1,507 [917, 2,088] | 0/200 | 0/200 | 3,027 | 773 [442, 1,158] | 4/200 |
| Totani 1-gas, structured, unif, haslam | 3,631 [2,848, 4,356] | 0/200 | 1,547 [1,155, 2,103] | 0/200 | 0/200 | 3,179 | 740 [448, 1,076] | 2/200 |
| Galp21, structured, unif, haslam | 1,936 [1,160, 2,571] | 0/200 | 851 [328, 1,339] | 0/200 | 0/200 | 2,195 | 508 [220, 857] | 0/200 |
| best 5-ring, structured, unif, haslam | 5,726 [4,912, 6,603] | 16/200 | 3,335 [2,860, 3,922] | 10/200 | 0/200 | 4,876 | 1,334 [990, 1,629] | 70/200 |
| A2020, structured, unif, haslam | 3,877 [3,139, 4,657] | 0/200 | 1,990 [1,488, 2,574] | 0/200 | 0/200 | 3,907 | 819 [463, 1,138] | 3/200 |
| best 1-gas, structured, flex, haslam | 891 [51, 1,628] | 0/200 | 976 [399, 1,498] | 0/200 | 0/200 | 2,516 | 144 [-166, 412] | 0/200 |
| best 1-gas, structured, unif, shells | -182 [-959, 637] | 0/200 | -26 [-561, 482] | 0/200 | 0/200 | 1,066 | -56 [-385, 250] | 0/200 |
| Galp21, substructured, flex, shells | 6,282 [5,318, 6,949] | 38/200 | 3,757 [3,263, 4,184] | 28/200 | 4/200 | 5,117 | 1,573 [1,212, 1,930] | 128/200 |

