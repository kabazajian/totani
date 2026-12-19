# Can foreground mismatch make a spherical halo fail the regional tests? (2026-11-21)

`scripts/referee_mismatch.py`; 2° response-folded cells, 5.6–130 GeV. Q₆ = Σ over six bins of −2lnL(common NFW) − (−2lnL(four regional NFW amplitudes)), standard quadrants and 45°-rotated wedges, as in Sec. V B. A foreground model is (diffuse, bubbles, eROSITA, Loop I): bubbles flat / structured / substructured (Cholis et al.); eROSITA unif (two lobes) / flex (twelve brightness-weighted pieces); Loop I haslam / shells.

## What Q₆ measures

**The question.** A spherical halo predicts one fixed map on the sky (the NFW ρ² profile seen from
the Sun). In each energy bin a single number, the NFW amplitude, sets how bright that map is. If
the excess is that halo, the amplitude cannot depend on where on the sky it is measured: north,
south, east and west must all give the same number, within noise. Q₆ measures how strongly the
data object to that.

**How it is built.**
1. Cut the NFW map into four pieces. Two cuts are used, both at |b| ≥ 10°:
   - *standard quadrants:* l < 0 or l ≥ 0, crossed with b > 0 or b < 0;
   - *rotated wedges* (the same cut turned by 45°): north (b > |l|), south (b < −|l|), east and
     west (|l| ≥ |b|, by the sign of l).
   Each piece is folded through the PSF and exposure like the full map.
2. In one energy bin, fit the sky twice with the same foreground templates, all free in both fits:
   - *common:* the four pieces share one amplitude (this is the ordinary fit with one NFW map);
   - *regional:* each piece has its own amplitude (three more parameters).
3. The regional fit can never be worse. The improvement, −2lnL(common) − (−2lnL(regional)), is the
   price the data pay for being forced to use one amplitude.
4. Q₆ is that improvement summed over the six bins from 5.6 to 130 GeV: 6 × 3 = 18 extra
   parameters in all. The amplitudes may be negative, so a region where the fit wants to remove
   emission counts as well.

**How to read the number.** If the halo is spherical and the foreground templates are right, the
four amplitudes differ only by noise and Q₆ follows a χ² distribution with 18 degrees of freedom:
typically 17–18, above 29 in 5% of skies, above 42 in 0.1%. Simulated skies fitted with the model
they were drawn from confirm this (medians 16–18). For three single-gas models the
data give 107–209 with the flat bubbles template and 25–86 with the substructured one (both cuts).

**What a large Q₆ does and does not say.** It says the fit improves by far more than noise allows
when the NFW map may be brighter in some regions than in others. It does not say why. There are two
causes, and Q₆ cannot tell them apart:
- the excess does not have the shape of the NFW map (it is not that halo, or not only that halo);
- the halo is spherical but a foreground template is wrong in a way that differs between regions.
  The four NFW amplitudes are the only regional freedom in the fit, so they take up the error.

Q₆ therefore tests the joint statement "spherical NFW halo *and* this foreground model". Rejecting
the joint statement rejects the halo only if the foreground model is trusted. This is the objection to reading
Q₆ as a test of the halo alone, and it is why the checks below ask how large Q₆ becomes for a halo that is exactly
spherical when the foregrounds are wrong.

**Three things to keep in mind.**
- *Q₆ is a significance, not a size.* A 5% difference between regions measured very precisely and
  a factor of two measured poorly can give the same Q₆. The size is carried by the ratios of
  regional to common amplitude (1 for a spherical halo), quoted alongside.
- *The two cuts see different errors.* The north and south wedges contain most of the bubbles; the
  east and west wedges contain the low-latitude emission on either side of them. A foreground
  template that has its own north and south pieces (the eROSITA lobes) can absorb a difference
  between standard quadrants and still leave one between wedges. That is how a fit can pass the
  standard cut and fail the rotated one.
- *The reference is only as good as the simulated skies.* "No sky of 200 reaches the data" holds
  for skies drawn from the fitted model itself. Skies drawn from a different foreground model,
  with the same spherical halo, give the relevant comparison; "exceed" in the tables
  counts how many of them reach the data's Q₆.

## 1. Spherical-halo skies with mismatched foregrounds

Each true model is fitted to the data together with a common (spherical) NFW halo; 200 Poisson skies are drawn from it and fitted with a different model. The halo in the skies is exactly spherical. 'Exceed' = skies with Q₆ at or above the data's value for the fitted model. Wedge ratios: median regional/common NFW amplitude at 20.8 GeV in the rotated wedges N / S / E / W (1 for a spherical halo and a correct model).

| true model | Q₆ standard: median [16–84%] | exceed | Q₆ rotated: median [16–84%] | exceed | wedge ratios N / S / E / W |
|---|---|---|---|---|---|
| **fitted: best 1-gas, flat, unif, haslam** — data: Q₆ standard 149, rotated 157 | | | | | data: 0.78 / 1.08 / 0.58 / 0.67 |
| best 1-gas, flat, unif, haslam (matched) | 17 [12, 24] | 0/200 | 18 [13, 23] | 0/200 | 1.00 / 0.99 / 0.97 / 0.99 |
| Totani 1-gas, flat, unif, haslam | 18 [12, 25] | 0/200 | 29 [22, 40] | 0/200 | 1.02 / 1.00 / 1.11 / 1.11 |
| Galp21, flat, unif, haslam | 33 [24, 42] | 0/200 | 31 [23, 43] | 0/200 | 0.94 / 1.03 / 0.97 / 1.05 |
| A2020, flat, unif, haslam | 27 [19, 34] | 0/200 | 28 [20, 37] | 0/200 | 0.94 / 1.02 / 0.96 / 1.02 |
| Totani 5-ring, flat, unif, haslam | 22 [16, 30] | 0/200 | 23 [16, 31] | 0/200 | 1.01 / 1.00 / 1.01 / 0.95 |
| best 5-ring, flat, unif, haslam | 21 [15, 28] | 0/200 | 24 [17, 31] | 0/200 | 1.00 / 1.00 / 1.02 / 0.99 |
| best 1-gas, structured, unif, haslam | 21 [15, 30] | 0/200 | 101 [81, 125] | 1/200 | 0.97 / 0.97 / 0.65 / 0.83 |
| best 1-gas, substructured, unif, haslam | 98 [81, 117] | 1/200 | 119 [98, 143] | 12/200 | 0.80 / 1.08 / 0.68 / 0.83 |
| best 1-gas, flat, flex, haslam | 98 [77, 117] | 0/200 | 54 [40, 65] | 0/200 | 0.92 / 1.08 / 1.20 / 1.06 |
| best 1-gas, flat, unif, shells | 18 [13, 25] | 0/200 | 19 [14, 24] | 0/200 | 1.01 / 0.99 / 0.97 / 0.94 |
| Galp21, substructured, flex, shells | 144 [124, 170] | 88/200 | 138 [116, 159] | 36/200 | 0.81 / 1.10 / 0.79 / 0.88 |
| **fitted: Totani 1-gas, flat, unif, haslam** — data: Q₆ standard 162, rotated 209 | | | | | data: 0.65 / 1.03 / 0.26 / 0.39 |
| Totani 1-gas, flat, unif, haslam (matched) | 17 [12, 24] | 0/200 | 16 [11, 23] | 0/200 | 1.00 / 1.00 / 0.99 / 1.01 |
| Galp21, flat, unif, haslam | 40 [29, 52] | 0/200 | 40 [29, 52] | 0/200 | 0.92 / 1.01 / 0.83 / 0.96 |
| best 1-gas, flat, unif, haslam | 19 [13, 26] | 0/200 | 25 [19, 35] | 0/200 | 0.98 / 0.97 / 0.85 / 0.86 |
| Galp21, substructured, flex, shells | 160 [138, 185] | 94/200 | 183 [158, 207] | 31/200 | 0.72 / 1.10 / 0.59 / 0.74 |
| **fitted: best 1-gas, flat, flex, haslam** — data: Q₆ standard 12, rotated 122 | | | | | data: 0.83 / 0.90 / 0.03 / 0.48 |
| best 1-gas, flat, flex, haslam (matched) | 17 [12, 23] | 168/200 | 17 [12, 23] | 0/200 | 0.99 / 1.02 / 1.01 / 1.02 |
| Galp21, flat, flex, haslam | 22 [15, 29] | 190/200 | 26 [19, 36] | 0/200 | 0.96 / 1.06 / 1.00 / 1.09 |
| best 1-gas, substructured, flex, haslam | 20 [15, 27] | 190/200 | 94 [77, 111] | 17/200 | 0.85 / 1.02 / 0.51 / 0.74 |
| Galp21, substructured, flex, shells | 20 [15, 28] | 188/200 | 126 [105, 146] | 120/200 | 0.87 / 1.04 / 0.51 / 0.87 |
| **fitted: best 1-gas, substructured, unif, haslam** — data: Q₆ standard 28, rotated 50 | | | | | data: 1.01 / 1.03 / 0.81 / 0.68 |
| best 1-gas, substructured, unif, haslam (matched) | 17 [11, 23] | 9/200 | 18 [13, 23] | 0/200 | 0.99 / 1.01 / 1.00 / 1.00 |
| Galp21, substructured, unif, haslam | 28 [21, 39] | 103/200 | 31 [22, 41] | 10/200 | 0.93 / 1.05 / 0.94 / 1.05 |
| best 1-gas, substructured, flex, haslam | 26 [18, 37] | 81/200 | 27 [20, 37] | 4/200 | 0.99 / 1.02 / 1.13 / 0.93 |
| Galp21, substructured, flex, shells | 32 [23, 42] | 133/200 | 31 [21, 43] | 4/200 | 0.97 / 1.02 / 1.10 / 1.02 |

## 2. The data refitted with regional freedom in the foregrounds

Components split into independently normalized pieces (cell masks) on the standard quadrants (std), the rotated wedges (rot), or their eight intersections (oct). 'structures' = bubbles, eROSITA, Loop I; IC and gas are the single GALPROP maps. Entries: Q₆ standard / Q₆ rotated; in parentheses the common NFW counts at 20.8 GeV.

| fitted model | no split | split | std | rot | oct |
|---|---|---|---|---|---|
| Totani 1-gas, substructured | 31 / 86 (3071) | structures | 116 / 96 (2603) | 31 / 98 (2151) | 127 / 96 (2108) |
| Totani 1-gas, substructured |  | structures+IC | 84 / 77 (2363) | 26 / 110 (439) | 130 / 83 (184) |
| Totani 1-gas, substructured |  | structures+IC+gas | 86 / 76 (2409) | 24 / 108 (223) | 124 / 73 (125) |
| best 1-gas, substructured | 28 / 50 (4592) | structures | 88 / 68 (4376) | 31 / 61 (4194) | 97 / 62 (4154) |
| best 1-gas, substructured |  | structures+IC | 80 / 58 (4005) | 39 / 90 (3287) | 104 / 72 (3040) |
| best 1-gas, substructured |  | structures+IC+gas | 74 / 54 (4093) | 38 / 92 (3199) | 100 / 66 (3117) |
| Galp21, substructured | 25 / 58 (3832) | structures | 88 / 109 (3494) | 20 / 74 (3312) | 91 / 79 (3145) |
| Galp21, substructured |  | structures+IC | 73 / 74 (3169) | 17 / 70 (1751) | 93 / 58 (1464) |
| Galp21, substructured |  | structures+IC+gas | 69 / 73 (3238) | 16 / 70 (1669) | 79 / 56 (1834) |
| Totani 1-gas, flat | 162 / 209 (4932) | structures | 124 / 121 (4638) | 98 / 128 (3947) | 138 / 126 (3706) |
| Totani 1-gas, flat |  | structures+IC | 99 / 112 (4655) | 100 / 92 (718) | 127 / 90 (873) |
| Totani 1-gas, flat |  | structures+IC+gas | 103 / 117 (4644) | 69 / 98 (1019) | 121 / 91 (1185) |
| best 1-gas, flat | 149 / 157 (6153) | structures | 117 / 75 (5798) | 98 / 75 (5300) | 128 / 75 (5177) |
| best 1-gas, flat |  | structures+IC | 118 / 74 (5697) | 118 / 87 (3255) | 126 / 82 (3331) |
| best 1-gas, flat |  | structures+IC+gas | 90 / 72 (5783) | 83 / 85 (3522) | 116 / 76 (3769) |
| Galp21, flat | 138 / 107 (5679) | structures | 109 / 66 (5431) | 112 / 87 (4899) | 122 / 92 (4771) |
| Galp21, flat |  | structures+IC | 118 / 59 (5318) | 121 / 93 (2651) | 163 / 94 (2531) |
| Galp21, flat |  | structures+IC+gas | 90 / 62 (5408) | 86 / 88 (2646) | 125 / 86 (2930) |

Null reference with the same freedom (200 skies drawn from each split model's own common-halo fit, oct split):

| fitted model | split | Q₆ standard: median, 95%, max | Q₆ rotated: median, 95%, max | data (std / rot) | exceed (std / rot) |
|---|---|---|---|---|---|
| Totani 1-gas, flat | structures | 15, 24, 38 | 17, 28, 41 | 138 / 126 | 0/200 / 0/200 |
| Totani 1-gas, flat | structures+IC+gas | 16, 26, 31 | 16, 26, 34 | 121 / 91 | 0/200 / 0/200 |
| best 1-gas, flat | structures | 16, 27, 35 | 17, 27, 41 | 128 / 75 | 0/200 / 0/200 |
| best 1-gas, flat | structures+IC+gas | 16, 25, 34 | 17, 29, 38 | 116 / 76 | 0/200 / 0/200 |
| best 1-gas, substructured | structures | 16, 26, 36 | 16, 29, 39 | 97 / 62 | 0/200 / 0/200 |
| best 1-gas, substructured | structures+IC+gas | 17, 29, 37 | 18, 30, 43 | 100 / 66 | 0/200 / 0/200 |

## What the two tests say

1. **Mismatch in the diffuse model or in Loop I does not reproduce the failure.** A spherical halo
   on another GALPROP row, Galp21, A2020 or a five-ring model, fitted with the single-gas models,
   gives rotated Q₆ medians of 23–41 (matched: 16–18) against 157–209 in the data; no sky of 200
   reaches the data. Loop I shells against the Haslam template change nothing.
2. **Mismatch in the bubbles does.** A spherical halo on structured or substructured bubbles, fitted
   with the flat template, gives rotated Q₆ medians of 101–119 (data 157; 1 and 12 skies of 200
   reach it), with the east and west wedges low, as in the data. With the diffuse model, eROSITA
   and Loop I mismatched as well, the medians are 138–183 and 31–36 of 200 skies reach the data's
   rotated value (88–94 of 200 the standard value). For the fit with twelve eROSITA pieces, where
   the paper finds the standard quadrants in agreement and the rotated wedges not, a spherical halo
   on substructured bubbles gives the same pattern: standard Q₆ 20 (data 12), rotated 94–126 (data
   122; 17–120 of 200 skies reach it).
3. **With the substructured bubbles fitted,** the remaining rotated-partition value (50, 0 of 200
   matched skies) is reached by 4–10 of 200 spherical-halo skies when the diffuse model or the
   eROSITA description differs (p ≈ 0.02–0.05), and the standard value (28) by 81–133 of 200.
4. **Regional normalization freedom does not restore a common halo.** With bubbles, eROSITA, Loop I,
   IC and gas free in each quadrant, wedge or octant, the rotated Q₆ stays at 54–128 in every
   case. The standard Q₆ is 69–163, except with the substructured bubbles split on the rotated
   wedges, where it stays at its unsplit level (16–39 against 25–31). Null values with the same
   freedom (octant splits, three models) are below 43 in 200 skies. The mismatch that matters is in the shape of the
   templates within a region, not in their regional normalization. With IC free in the rotated
   wedges or octants the common NFW counts at 20.8 GeV fall by 28–96% and become a southern feature
   (north near zero, west negative); with IC free in the standard quadrants only, by 5–23%.

**Consequence for the paper.** The rotated-partition result cannot be stated as evidence against a
dark matter halo. What the tests support: (i) the regional fits reject a single NFW normalization
*given each adopted foreground model*; (ii) a spherical halo produces the same rejection, of the
same size and pattern, when the true bubbles have substructure that the fitted template lacks, so
the test constrains the joint model; (iii) with the substructured bubbles the residual rejection is
at the few-percent level once other foreground differences are allowed; (iv) the NFW amplitude is
not stable under regional foreground freedom. The statements to revise are the abstract ("the
partition rotated by 45° still disfavors a single NFW normalization in each configuration tested"),
Sec. V B ("no exceedances among 200 null simulations", which holds only for matched foregrounds),
Sec. V D, and the conclusions ("This is evidence against describing the full excess with the adopted
NFW pattern and a single coefficient").

**Limits.** The true models are themselves fits to the data, so they contain whatever the data
contain that their templates can absorb; the skies show that a spherical halo is compatible with
the regional statistics under those models, not that the halo is there. Regional splits use cell
masks (2° cells; no PSF spill across piece boundaries). Five-ring and A2020 models were not split.
