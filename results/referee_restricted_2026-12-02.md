# Fits with less spectral freedom for the GALPROP components (2026-12-02)

`scripts/referee_restricted.py`, `src/totani/coupled.py`; 2° response-folded cells. The GALPROP gas and inverse Compton templates are fitted three ways: an independent normalization per bin (the paper), one normalization for all bins, and a normalization with a power-law index change. Every other component, the NFW template included, keeps a free normalization per bin. The GALPROP spectra are folded through the energy dispersion. The A2020 row is left out (no predicted spectrum). Each restricted fit is one likelihood over the stated energy range.

## Change from the free-per-bin fit, by treatment

Range over the configurations: 12 single-gas (three models x four bubbles descriptions) and 8 five-ring. The tied five-ring treatments are compared with the five-ring free-per-bin fit. For the five-ring models with the substructured bubbles the free-per-bin NFW amplitude is consistent with zero (1,590 ± 1,470 and 2,360 ± 1,120 counts), so its ratios are not informative and are left out of the ratio column.

| range | models | treatment | Δ(−2lnL) | NFW counts at 20.8 GeV, ratio to free | ΔZ | ΔQ₆ standard | ΔQ₆ rotated |
|---|---|---|---|---|---|---|---|
| 5.6–130 GeV | single-gas | one normalization | 19 to 90 | 0.83 to 1.04 | -0.0 to +2.5 | +1 to +22 | -9 to +22 |
| 5.6–130 GeV | single-gas | normalization + index | 11 to 20 | 0.83 to 0.95 | -0.5 to -0.0 | -1 to +2 | +0 to +7 |
| 5.6–130 GeV | five-ring | one normalization | 45 to 66 | 0.84 to 0.98 | +2.6 to +7.4 | +5 to +19 | +5 to +32 |
| 5.6–130 GeV | five-ring | normalization + index | 20 to 30 | 0.71 to 1.00 | +0.2 to +0.9 | +1 to +4 | +2 to +14 |
| 5.6–130 GeV | five-ring | one normalization, tied | 73 to 203 | 0.57 to 0.94 | -0.2 to +22.4 | -4 to +45 | +1 to +71 |
| 5.6–130 GeV | five-ring | normalizations + common index | 32 to 42 | 0.77 to 0.95 | +1.4 to +3.7 | +2 to +8 | +12 to +21 |
| 5.6–130 GeV | five-ring | normalization + index, tied | 60 to 180 | 0.57 to 0.92 | -1.1 to +21.5 | -6 to +33 | +4 to +70 |
| 1.16–130 GeV | single-gas | one normalization | 930 to 2428 | 0.89 to 1.33 | +3.5 to +21.7 | -55 to +251 | -128 to +233 |
| 1.16–130 GeV | single-gas | normalization + index | 72 to 177 | 0.58 to 0.85 | -3.2 to +0.3 | -5 to +16 | +19 to +72 |
| 1.16–130 GeV | five-ring | one normalization | 852 to 1623 | 0.88 to 1.09 | +10.9 to +29.9 | -30 to +203 | -114 to +272 |
| 1.16–130 GeV | five-ring | normalization + index | 140 to 272 | 0.63 to 0.82 | +1.3 to +5.8 | +8 to +19 | +21 to +73 |
| 1.16–130 GeV | five-ring | one normalization, tied | 1225 to 2358 | 0.67 to 1.02 | +0.4 to +31.8 | -37 to +206 | -95 to +224 |
| 1.16–130 GeV | five-ring | normalizations + common index | 152 to 303 | 0.68 to 0.82 | +3.8 to +17.3 | +1 to +22 | +28 to +69 |
| 1.16–130 GeV | five-ring | normalization + index, tied | 371 to 1177 | 0.40 to 0.82 | -7.4 to +21.9 | +0 to +34 | +51 to +135 |

## Fits over 5.6–130 GeV (six bins; primary)

Δ(−2lnL) is against the free-per-bin fit of the same configuration with the NFW component (positive = worse), with the number of parameters removed in parentheses. NFW counts at 20.8 GeV with Fisher uncertainties. Q⁺ = −2lnL(no NFW) − (−2lnL(NFW ≥ 0 per bin)); Z from the binomial χ² mixture, which the simulations below test for the restricted fits. Q₆: common against four regional NFW amplitudes in the six 5.6–130 GeV bins, standard quadrants / rotated wedges.

| diffuse model | bubbles | GALPROP treatment | Δ(−2lnL) (params removed) | NFW counts, 20.8 GeV | Q⁺ | Z | Q₆ std / rot |
|---|---|---|---|---|---|---|---|
| Totani, 1-gas | structured | free per bin | 0 (0) | 3,157 ± 560 | 64 | 7.3 | 156 / 223 |
| Totani, 1-gas | structured | one normalization | 41 (10) | 2,616 ± 501 | 70 | 7.7 | 161 / 229 |
| Totani, 1-gas | structured | normalization + index | 18 (8) | 2,621 ± 513 | 57 | 6.8 | 158 / 229 |
| Totani, 1-gas | flat | free per bin | 0 (0) | 4,932 ± 501 | 331 | 17.7 | 162 / 209 |
| Totani, 1-gas | flat | one normalization | 29 (10) | 4,512 ± 425 | 353 | 18.3 | 164 / 208 |
| Totani, 1-gas | flat | normalization + index | 14 (8) | 4,433 ± 438 | 328 | 17.6 | 163 / 211 |
| Totani, 1-gas | residual-derived | free per bin | 0 (0) | 6,759 ± 460 | 854 | 28.8 | 40 / 142 |
| Totani, 1-gas | residual-derived | one normalization | 60 (10) | 6,545 ± 347 | 941 | 30.3 | 58 / 162 |
| Totani, 1-gas | residual-derived | normalization + index | 14 (8) | 6,415 ± 413 | 851 | 28.8 | 41 / 142 |
| Totani, 1-gas | substructured | free per bin | 0 (0) | 3,071 ± 615 | 58 | 6.9 | 31 / 86 |
| Totani, 1-gas | substructured | one normalization | 19 (10) | 2,568 ± 563 | 58 | 6.9 | 33 / 89 |
| Totani, 1-gas | substructured | normalization + index | 14 (8) | 2,565 ± 572 | 54 | 6.6 | 31 / 89 |
| best, 1-gas | structured | free per bin | 0 (0) | 4,271 ± 519 | 206 | 13.8 | 140 / 185 |
| best, 1-gas | structured | one normalization | 39 (10) | 4,106 ± 495 | 222 | 14.3 | 144 / 188 |
| best, 1-gas | structured | normalization + index | 20 (8) | 3,875 ± 499 | 199 | 13.5 | 141 / 192 |
| best, 1-gas | flat | free per bin | 0 (0) | 6,153 ± 465 | 835 | 28.5 | 149 / 157 |
| best, 1-gas | flat | one normalization | 29 (10) | 6,020 ± 442 | 871 | 29.1 | 151 / 154 |
| best, 1-gas | flat | normalization + index | 16 (8) | 5,788 ± 425 | 834 | 28.5 | 149 / 159 |
| best, 1-gas | residual-derived | free per bin | 0 (0) | 6,445 ± 445 | 963 | 30.7 | 47 / 125 |
| best, 1-gas | residual-derived | one normalization | 64 (10) | 6,542 ± 332 | 1084 | 32.6 | 69 / 146 |
| best, 1-gas | residual-derived | normalization + index | 14 (8) | 6,087 ± 407 | 959 | 30.6 | 47 / 126 |
| best, 1-gas | substructured | free per bin | 0 (0) | 4,592 ± 574 | 282 | 16.3 | 28 / 50 |
| best, 1-gas | substructured | one normalization | 20 (10) | 4,355 ± 558 | 287 | 16.4 | 29 / 53 |
| best, 1-gas | substructured | normalization + index | 15 (8) | 4,262 ± 560 | 279 | 16.2 | 27 / 53 |
| Totani, 5-ring | structured | free per bin | 0 (0) | 4,576 ± 517 | 74 | 7.9 | 138 / 159 |
| Totani, 5-ring | structured | one normalization | 59 (40) | 4,357 ± 516 | 124 | 10.5 | 148 / 172 |
| Totani, 5-ring | structured | normalization + index | 30 (32) | 4,147 ± 500 | 77 | 8.1 | 141 / 173 |
| Totani, 5-ring | structured | one normalization, tied | 163 (46) | 2,616 ± 501 | 70 | 7.7 | 161 / 229 |
| Totani, 5-ring | structured | normalizations + common index | 38 (38) | 4,073 ± 530 | 99 | 9.3 | 146 / 177 |
| Totani, 5-ring | structured | normalization + index, tied | 140 (44) | 2,621 ± 513 | 57 | 6.8 | 158 / 229 |
| Totani, 5-ring | flat | free per bin | 0 (0) | 6,294 ± 711 | 112 | 9.9 | 144 / 162 |
| Totani, 5-ring | flat | one normalization | 47 (40) | 6,046 ± 480 | 220 | 14.3 | 149 / 167 |
| Totani, 5-ring | flat | normalization + index | 28 (32) | 5,586 ± 561 | 116 | 10.1 | 147 / 174 |
| Totani, 5-ring | flat | one normalization, tied | 115 (46) | 4,513 ± 425 | 353 | 18.3 | 164 / 208 |
| Totani, 5-ring | flat | normalizations + common index | 32 (38) | 5,779 ± 462 | 170 | 12.4 | 149 / 175 |
| Totani, 5-ring | flat | normalization + index, tied | 100 (44) | 4,433 ± 438 | 328 | 17.6 | 163 / 211 |
| Totani, 5-ring | residual-derived | free per bin | 0 (0) | 7,358 ± 532 | 196 | 13.4 | 29 / 95 |
| Totani, 5-ring | residual-derived | one normalization | 66 (40) | 6,815 ± 402 | 412 | 19.8 | 47 / 127 |
| Totani, 5-ring | residual-derived | normalization + index | 20 (32) | 7,332 ± 520 | 218 | 14.2 | 32 / 97 |
| Totani, 5-ring | residual-derived | one normalization, tied | 152 (46) | 6,032 ± 345 | 852 | 28.8 | 58 / 167 |
| Totani, 5-ring | residual-derived | normalizations + common index | 35 (38) | 6,994 ± 441 | 296 | 16.7 | 34 / 108 |
| Totani, 5-ring | residual-derived | normalization + index, tied | 126 (44) | 6,108 ± 412 | 795 | 27.8 | 46 / 153 |
| Totani, 5-ring | substructured | free per bin | 0 (0) | 1,590 ± 1,469 | 2 | 0.6 | 36 / 37 |
| Totani, 5-ring | substructured | one normalization | 50 (40) | 1,775 ± 723 | 26 | 4.2 | 41 / 52 |
| Totani, 5-ring | substructured | normalization + index | 21 (32) | 557 ± 942 | 5 | 1.3 | 37 / 41 |
| Totani, 5-ring | substructured | one normalization, tied | 133 (46) | 2,568 ± 563 | 58 | 6.9 | 33 / 89 |
| Totani, 5-ring | substructured | normalizations + common index | 42 (38) | 1,511 ± 792 | 19 | 3.4 | 39 / 52 |
| Totani, 5-ring | substructured | normalization + index, tied | 128 (44) | 2,565 ± 572 | 54 | 6.6 | 31 / 89 |
| Galp21, 1-gas | structured | free per bin | 0 (0) | 3,953 ± 546 | 123 | 10.4 | 141 / 148 |
| Galp21, 1-gas | structured | one normalization | 78 (10) | 3,864 ± 500 | 157 | 11.9 | 148 / 143 |
| Galp21, 1-gas | structured | normalization + index | 18 (8) | 3,441 ± 508 | 116 | 10.1 | 142 / 153 |
| Galp21, 1-gas | flat | free per bin | 0 (0) | 5,679 ± 474 | 551 | 23.0 | 138 / 107 |
| Galp21, 1-gas | flat | one normalization | 61 (10) | 5,717 ± 446 | 617 | 24.4 | 140 / 97 |
| Galp21, 1-gas | flat | normalization + index | 14 (8) | 5,208 ± 432 | 549 | 23.0 | 138 / 108 |
| Galp21, 1-gas | residual-derived | free per bin | 0 (0) | 6,544 ± 454 | 911 | 29.8 | 46 / 107 |
| Galp21, 1-gas | residual-derived | one normalization | 90 (10) | 6,811 ± 380 | 1065 | 32.3 | 62 / 117 |
| Galp21, 1-gas | residual-derived | normalization + index | 11 (8) | 6,152 ± 402 | 909 | 29.8 | 45 / 107 |
| Galp21, 1-gas | substructured | free per bin | 0 (0) | 3,832 ± 602 | 123 | 10.4 | 25 / 58 |
| Galp21, 1-gas | substructured | one normalization | 44 (10) | 3,718 ± 563 | 140 | 11.2 | 28 / 59 |
| Galp21, 1-gas | substructured | normalization + index | 13 (8) | 3,366 ± 541 | 121 | 10.3 | 23 / 59 |
| best, 5-ring | structured | free per bin | 0 (0) | 4,442 ± 700 | 33 | 4.9 | 124 / 164 |
| best, 5-ring | structured | one normalization | 62 (40) | 3,747 ± 621 | 89 | 8.8 | 135 / 183 |
| best, 5-ring | structured | normalization + index | 29 (32) | 3,146 ± 626 | 44 | 5.8 | 127 / 175 |
| best, 5-ring | structured | one normalization, tied | 110 (46) | 3,426 ± 496 | 131 | 10.8 | 140 / 196 |
| best, 5-ring | structured | normalizations + common index | 40 (38) | 3,441 ± 640 | 64 | 7.2 | 131 / 185 |
| best, 5-ring | structured | normalization + index, tied | 89 (44) | 3,312 ± 503 | 115 | 10.1 | 137 / 197 |
| best, 5-ring | flat | free per bin | 0 (0) | 5,679 ± 1,225 | 47 | 6.1 | 131 / 161 |
| best, 5-ring | flat | one normalization | 48 (40) | 5,549 ± 555 | 169 | 12.4 | 138 / 169 |
| best, 5-ring | flat | normalization + index | 26 (32) | 4,785 ± 555 | 53 | 6.5 | 133 / 169 |
| best, 5-ring | flat | one normalization, tied | 73 (46) | 5,354 ± 443 | 606 | 24.2 | 145 / 162 |
| best, 5-ring | flat | normalizations + common index | 34 (38) | 5,202 ± 555 | 109 | 9.8 | 136 / 176 |
| best, 5-ring | flat | normalization + index, tied | 60 (44) | 5,210 ± 428 | 577 | 23.6 | 143 / 165 |
| best, 5-ring | residual-derived | free per bin | 0 (0) | 7,333 ± 770 | 149 | 11.6 | 32 / 103 |
| best, 5-ring | residual-derived | one normalization | 61 (40) | 6,840 ± 442 | 379 | 19.0 | 51 / 130 |
| best, 5-ring | residual-derived | normalization + index | 20 (32) | 7,064 ± 531 | 168 | 12.4 | 35 / 107 |
| best, 5-ring | residual-derived | one normalization, tied | 203 (46) | 6,675 ± 397 | 1177 | 34.0 | 77 / 152 |
| best, 5-ring | residual-derived | normalizations + common index | 35 (38) | 6,723 ± 448 | 249 | 15.2 | 37 / 116 |
| best, 5-ring | residual-derived | normalization + index, tied | 180 (44) | 6,586 ± 407 | 1115 | 33.0 | 65 / 138 |
| best, 5-ring | substructured | free per bin | 0 (0) | 2,356 ± 1,124 | 9 | 2.1 | 30 / 29 |
| best, 5-ring | substructured | one normalization | 45 (40) | 2,621 ± 639 | 40 | 5.5 | 35 / 45 |
| best, 5-ring | substructured | normalization + index | 21 (32) | 2,316 ± 800 | 14 | 2.8 | 32 / 31 |
| best, 5-ring | substructured | one normalization, tied | 104 (46) | 3,610 ± 559 | 161 | 12.1 | 26 / 63 |
| best, 5-ring | substructured | normalizations + common index | 37 (38) | 2,701 ± 702 | 31 | 4.7 | 32 / 41 |
| best, 5-ring | substructured | normalization + index, tied | 99 (44) | 3,577 ± 563 | 157 | 11.9 | 24 / 62 |

## Fits over 1.16–130 GeV (all nine bins; check)

Δ(−2lnL) is against the free-per-bin fit of the same configuration with the NFW component (positive = worse), with the number of parameters removed in parentheses. NFW counts at 20.8 GeV with Fisher uncertainties. Q⁺ = −2lnL(no NFW) − (−2lnL(NFW ≥ 0 per bin)); Z from the binomial χ² mixture, which the simulations below test for the restricted fits. Q₆: common against four regional NFW amplitudes in the six 5.6–130 GeV bins, standard quadrants / rotated wedges.

| diffuse model | bubbles | GALPROP treatment | Δ(−2lnL) (params removed) | NFW counts, 20.8 GeV | Q⁺ | Z | Q₆ std / rot |
|---|---|---|---|---|---|---|---|
| Totani, 1-gas | structured | free per bin | 0 (0) | 3,157 ± 560 | 64 | 6.9 | 156 / 223 |
| Totani, 1-gas | structured | one normalization | 1311 (16) | 3,084 ± 495 | 154 | 11.5 | 117 / 109 |
| Totani, 1-gas | structured | normalization + index | 131 (14) | 1,834 ± 500 | 25 | 3.7 | 162 / 295 |
| Totani, 1-gas | flat | free per bin | 0 (0) | 4,932 ± 501 | 355 | 18.1 | 162 / 209 |
| Totani, 1-gas | flat | one normalization | 1193 (16) | 4,879 ± 441 | 746 | 26.7 | 107 / 81 |
| Totani, 1-gas | flat | normalization + index | 129 (14) | 3,690 ± 424 | 299 | 16.5 | 177 / 275 |
| Totani, 1-gas | residual-derived | free per bin | 0 (0) | 6,759 ± 460 | 908 | 29.6 | 40 / 142 |
| Totani, 1-gas | residual-derived | one normalization | 1846 (16) | 6,783 ± 312 | 1929 | 43.5 | 238 / 360 |
| Totani, 1-gas | residual-derived | normalization + index | 177 (14) | 5,010 ± 337 | 801 | 27.7 | 44 / 192 |
| Totani, 1-gas | substructured | free per bin | 0 (0) | 3,071 ± 615 | 59 | 6.6 | 31 / 86 |
| Totani, 1-gas | substructured | one normalization | 985 (16) | 2,724 ± 558 | 125 | 10.2 | 39 / 77 |
| Totani, 1-gas | substructured | normalization + index | 135 (14) | 1,804 ± 464 | 39 | 5.0 | 41 / 128 |
| best, 1-gas | structured | free per bin | 0 (0) | 4,271 ± 519 | 311 | 16.9 | 140 / 185 |
| best, 1-gas | structured | one normalization | 1215 (16) | 4,888 ± 494 | 646 | 24.8 | 124 / 96 |
| best, 1-gas | structured | normalization + index | 118 (14) | 3,333 ± 387 | 300 | 16.5 | 148 / 243 |
| best, 1-gas | flat | free per bin | 0 (0) | 6,153 ± 465 | 1602 | 39.5 | 149 / 157 |
| best, 1-gas | flat | one normalization | 1114 (16) | 6,721 ± 441 | 2279 | 47.3 | 112 / 49 |
| best, 1-gas | flat | normalization + index | 118 (14) | 5,212 ± 418 | 1590 | 39.4 | 165 / 210 |
| best, 1-gas | residual-derived | free per bin | 0 (0) | 6,445 ± 445 | 1383 | 36.7 | 47 / 125 |
| best, 1-gas | residual-derived | one normalization | 1846 (16) | 7,493 ± 309 | 2872 | 53.2 | 298 / 357 |
| best, 1-gas | residual-derived | normalization + index | 149 (14) | 4,971 ± 331 | 1336 | 36.0 | 42 / 156 |
| best, 1-gas | substructured | free per bin | 0 (0) | 4,592 ± 574 | 732 | 26.4 | 28 / 50 |
| best, 1-gas | substructured | one normalization | 930 (16) | 4,768 ± 558 | 933 | 30.0 | 44 / 65 |
| best, 1-gas | substructured | normalization + index | 125 (14) | 3,593 ± 440 | 726 | 26.3 | 36 / 80 |
| Totani, 5-ring | structured | free per bin | 0 (0) | 4,576 ± 517 | 145 | 11.1 | 138 / 159 |
| Totani, 5-ring | structured | one normalization | 1273 (64) | 4,989 ± 503 | 514 | 22.0 | 125 / 94 |
| Totani, 5-ring | structured | normalization + index | 143 (56) | 3,706 ± 494 | 177 | 12.4 | 149 / 205 |
| Totani, 5-ring | structured | one normalization, tied | 2358 (70) | 3,086 ± 495 | 154 | 11.5 | 117 / 109 |
| Totani, 5-ring | structured | normalizations + common index | 159 (62) | 3,682 ± 497 | 247 | 14.9 | 153 / 212 |
| Totani, 5-ring | structured | normalization + index, tied | 1177 (68) | 1,835 ± 500 | 25 | 3.7 | 162 / 295 |
| Totani, 5-ring | flat | free per bin | 0 (0) | 6,294 ± 711 | 147 | 11.2 | 144 / 162 |
| Totani, 5-ring | flat | one normalization | 1168 (64) | 6,407 ± 458 | 1181 | 33.8 | 113 / 48 |
| Totani, 5-ring | flat | normalization + index | 148 (56) | 5,163 ± 503 | 256 | 15.2 | 162 / 204 |
| Totani, 5-ring | flat | one normalization, tied | 1990 (70) | 4,880 ± 441 | 747 | 26.7 | 107 / 81 |
| Totani, 5-ring | flat | normalizations + common index | 158 (62) | 4,953 ± 438 | 592 | 23.7 | 165 / 194 |
| Totani, 5-ring | flat | normalization + index, tied | 925 (68) | 3,691 ± 424 | 299 | 16.5 | 177 / 275 |
| Totani, 5-ring | residual-derived | free per bin | 0 (0) | 7,358 ± 532 | 229 | 14.3 | 29 / 95 |
| Totani, 5-ring | residual-derived | one normalization | 1623 (64) | 6,478 ± 345 | 1749 | 41.3 | 231 / 367 |
| Totani, 5-ring | residual-derived | normalization + index | 272 (56) | 5,250 ± 479 | 392 | 19.1 | 43 / 169 |
| Totani, 5-ring | residual-derived | one normalization, tied | 2041 (70) | 5,889 ± 307 | 1558 | 39.0 | 221 / 319 |
| Totani, 5-ring | residual-derived | normalizations + common index | 303 (62) | 5,533 ± 349 | 964 | 30.5 | 47 / 164 |
| Totani, 5-ring | residual-derived | normalization + index, tied | 747 (68) | 4,709 ± 336 | 708 | 26.0 | 49 / 218 |
| Totani, 5-ring | substructured | free per bin | 0 (0) | 1,590 ± 1,469 | 2 | 0.3 | 36 / 37 |
| Totani, 5-ring | substructured | one normalization | 993 (64) | 3,015 ± 575 | 244 | 14.8 | 52 / 90 |
| Totani, 5-ring | substructured | normalization + index | 165 (56) | 443 ± 728 | 17 | 2.8 | 45 / 61 |
| Totani, 5-ring | substructured | one normalization, tied | 1945 (70) | 2,725 ± 558 | 125 | 10.2 | 39 / 77 |
| Totani, 5-ring | substructured | normalizations + common index | 198 (62) | 1,954 ± 549 | 118 | 9.9 | 37 / 74 |
| Totani, 5-ring | substructured | normalization + index, tied | 1094 (68) | 1,805 ± 464 | 39 | 5.0 | 41 / 128 |
| Galp21, 1-gas | structured | free per bin | 0 (0) | 3,953 ± 546 | 127 | 10.3 | 141 / 148 |
| Galp21, 1-gas | structured | one normalization | 2144 (16) | 5,274 ± 498 | 571 | 23.2 | 200 / 107 |
| Galp21, 1-gas | structured | normalization + index | 80 (14) | 2,830 ± 470 | 99 | 8.9 | 136 / 186 |
| Galp21, 1-gas | flat | free per bin | 0 (0) | 5,679 ± 474 | 747 | 26.7 | 138 / 107 |
| Galp21, 1-gas | flat | one normalization | 1977 (16) | 6,959 ± 445 | 1818 | 42.2 | 164 / 48 |
| Galp21, 1-gas | flat | normalization + index | 72 (14) | 4,646 ± 423 | 750 | 26.8 | 139 / 138 |
| Galp21, 1-gas | residual-derived | free per bin | 0 (0) | 6,544 ± 454 | 1059 | 32.0 | 46 / 107 |
| Galp21, 1-gas | residual-derived | one normalization | 2428 (16) | 8,273 ± 377 | 2926 | 53.7 | 254 / 296 |
| Galp21, 1-gas | residual-derived | normalization + index | 123 (14) | 5,129 ± 335 | 1021 | 31.4 | 48 / 152 |
| Galp21, 1-gas | substructured | free per bin | 0 (0) | 3,832 ± 602 | 177 | 12.4 | 25 / 58 |
| Galp21, 1-gas | substructured | one normalization | 1738 (16) | 4,786 ± 563 | 539 | 22.5 | 107 / 152 |
| Galp21, 1-gas | substructured | normalization + index | 77 (14) | 2,797 ± 533 | 184 | 12.7 | 23 / 77 |
| best, 5-ring | structured | free per bin | 0 (0) | 4,442 ± 700 | 35 | 4.7 | 124 / 164 |
| best, 5-ring | structured | one normalization | 1078 (64) | 4,099 ± 401 | 375 | 18.6 | 121 / 135 |
| best, 5-ring | structured | normalization + index | 148 (56) | 2,819 ± 819 | 62 | 6.8 | 134 / 213 |
| best, 5-ring | structured | one normalization, tied | 1392 (70) | 3,970 ± 494 | 280 | 15.9 | 122 / 108 |
| best, 5-ring | structured | normalizations + common index | 168 (62) | 3,019 ± 521 | 162 | 11.8 | 140 / 217 |
| best, 5-ring | structured | normalization + index, tied | 441 (68) | 2,757 ± 495 | 91 | 8.5 | 142 / 245 |
| best, 5-ring | flat | free per bin | 0 (0) | 5,679 ± 1,225 | 50 | 5.9 | 131 / 161 |
| best, 5-ring | flat | one normalization | 984 (64) | 5,751 ± 370 | 1126 | 33.0 | 116 / 79 |
| best, 5-ring | flat | normalization + index | 140 (56) | 4,358 ± 588 | 159 | 11.7 | 148 / 197 |
| best, 5-ring | flat | one normalization, tied | 1225 (70) | 5,817 ± 441 | 1262 | 35.0 | 114 / 66 |
| best, 5-ring | flat | normalizations + common index | 152 (62) | 4,282 ± 458 | 562 | 23.0 | 152 / 189 |
| best, 5-ring | flat | normalization + index, tied | 371 (68) | 4,646 ± 420 | 760 | 27.0 | 156 / 212 |
| best, 5-ring | residual-derived | free per bin | 0 (0) | 7,333 ± 770 | 219 | 14.0 | 32 / 103 |
| best, 5-ring | residual-derived | one normalization | 1321 (64) | 6,903 ± 329 | 1961 | 43.8 | 217 / 326 |
| best, 5-ring | residual-derived | normalization + index | 213 (56) | 5,428 ± 490 | 374 | 18.6 | 46 / 146 |
| best, 5-ring | residual-derived | one normalization, tied | 1792 (70) | 6,608 ± 313 | 2136 | 45.8 | 238 / 302 |
| best, 5-ring | residual-derived | normalizations + common index | 263 (62) | 6,047 ± 332 | 1014 | 31.3 | 52 / 144 |
| best, 5-ring | residual-derived | normalization + index, tied | 809 (68) | 5,575 ± 335 | 1321 | 35.8 | 65 / 185 |
| best, 5-ring | substructured | free per bin | 0 (0) | 2,356 ± 1,124 | 28 | 4.0 | 30 / 29 |
| best, 5-ring | substructured | one normalization | 852 (64) | 2,835 ± 437 | 273 | 15.7 | 54 / 107 |
| best, 5-ring | substructured | normalization + index | 151 (56) | 2,117 ± 612 | 56 | 6.4 | 39 / 50 |
| best, 5-ring | substructured | one normalization, tied | 1267 (70) | 3,843 ± 558 | 369 | 18.5 | 43 / 70 |
| best, 5-ring | substructured | normalizations + common index | 181 (62) | 3,179 ± 447 | 190 | 12.9 | 33 / 68 |
| best, 5-ring | substructured | normalization + index, tied | 593 (68) | 3,042 ± 449 | 238 | 14.6 | 30 / 87 |

## Fitted GALPROP parameters, single-gas models, with the NFW component

a: normalization relative to the GALPROP prediction (at 10 GeV for the power-law treatment); δ: index change, the predicted spectrum times (E/10 GeV)^δ, so δ > 0 is harder than predicted. Fisher uncertainties.

| diffuse model | bubbles | range | a gas | a IC | a gas | δ gas | a IC | δ IC |
|---|---|---|---|---|---|---|---|---|
| | | | *one normalization* | | *normalization + index* | | | |
| Totani, 1-gas | structured | 5.6–130 | 1.26 ± 0.01 | 0.96 ± 0.04 | 1.26 ± 0.01 | 0.11 ± 0.02 | 0.96 ± 0.04 | -0.28 ± 0.10 |
| Totani, 1-gas | structured | 1.16–130 | 0.99 ± 0.00 | 1.23 ± 0.02 | 1.31 ± 0.01 | 0.17 ± 0.00 | 1.01 ± 0.03 | -0.11 ± 0.02 |
| Totani, 1-gas | flat | 5.6–130 | 1.23 ± 0.01 | 0.97 ± 0.04 | 1.24 ± 0.01 | 0.09 ± 0.02 | 0.97 ± 0.04 | -0.19 ± 0.09 |
| Totani, 1-gas | flat | 1.16–130 | 0.98 ± 0.00 | 1.27 ± 0.02 | 1.28 ± 0.01 | 0.17 ± 0.01 | 1.02 ± 0.03 | -0.13 ± 0.02 |
| Totani, 1-gas | residual-derived | 5.6–130 | 1.48 ± 0.01 | 0.68 ± 0.04 | 1.48 ± 0.02 | 0.14 ± 0.02 | 0.68 ± 0.04 | -0.51 ± 0.15 |
| Totani, 1-gas | residual-derived | 1.16–130 | 1.10 ± 0.00 | 1.12 ± 0.02 | 1.52 ± 0.01 | 0.21 ± 0.00 | 0.77 ± 0.03 | -0.24 ± 0.02 |
| Totani, 1-gas | substructured | 5.6–130 | 1.18 ± 0.01 | 1.15 ± 0.04 | 1.18 ± 0.01 | 0.06 ± 0.02 | 1.15 ± 0.04 | -0.08 ± 0.07 |
| Totani, 1-gas | substructured | 1.16–130 | 0.96 ± 0.00 | 1.36 ± 0.02 | 1.23 ± 0.01 | 0.15 ± 0.01 | 1.17 ± 0.03 | -0.08 ± 0.02 |
| best, 1-gas | structured | 5.6–130 | 1.27 ± 0.01 | 1.43 ± 0.06 | 1.28 ± 0.01 | 0.10 ± 0.02 | 1.43 ± 0.06 | -0.18 ± 0.08 |
| best, 1-gas | structured | 1.16–130 | 1.01 ± 0.00 | 1.75 ± 0.02 | 1.32 ± 0.01 | 0.17 ± 0.01 | 1.48 ± 0.04 | -0.09 ± 0.02 |
| best, 1-gas | flat | 5.6–130 | 1.25 ± 0.01 | 1.40 ± 0.05 | 1.26 ± 0.01 | 0.08 ± 0.02 | 1.40 ± 0.06 | -0.13 ± 0.08 |
| best, 1-gas | flat | 1.16–130 | 1.00 ± 0.00 | 1.76 ± 0.02 | 1.30 ± 0.01 | 0.16 ± 0.01 | 1.46 ± 0.04 | -0.11 ± 0.02 |
| best, 1-gas | residual-derived | 5.6–130 | 1.48 ± 0.01 | 1.18 ± 0.05 | 1.49 ± 0.01 | 0.14 ± 0.02 | 1.18 ± 0.06 | -0.32 ± 0.10 |
| best, 1-gas | residual-derived | 1.16–130 | 1.11 ± 0.00 | 1.71 ± 0.02 | 1.53 ± 0.01 | 0.20 ± 0.00 | 1.28 ± 0.04 | -0.18 ± 0.02 |
| best, 1-gas | substructured | 5.6–130 | 1.20 ± 0.01 | 1.59 ± 0.06 | 1.20 ± 0.01 | 0.06 ± 0.02 | 1.59 ± 0.06 | -0.06 ± 0.06 |
| best, 1-gas | substructured | 1.16–130 | 0.98 ± 0.00 | 1.86 ± 0.02 | 1.26 ± 0.01 | 0.15 ± 0.01 | 1.62 ± 0.04 | -0.07 ± 0.02 |
| Galp21, 1-gas | structured | 5.6–130 | 1.51 ± 0.02 | 0.83 ± 0.04 | 1.53 ± 0.02 | 0.17 ± 0.02 | 0.82 ± 0.04 | -0.18 ± 0.10 |
| Galp21, 1-gas | structured | 1.16–130 | 1.08 ± 0.00 | 0.84 ± 0.01 | 1.54 ± 0.01 | 0.22 ± 0.00 | 0.87 ± 0.03 | 0.05 ± 0.02 |
| Galp21, 1-gas | flat | 5.6–130 | 1.48 ± 0.02 | 0.85 ± 0.04 | 1.49 ± 0.02 | 0.14 ± 0.02 | 0.83 ± 0.04 | -0.06 ± 0.09 |
| Galp21, 1-gas | flat | 1.16–130 | 1.07 ± 0.00 | 0.88 ± 0.01 | 1.51 ± 0.01 | 0.21 ± 0.01 | 0.89 ± 0.03 | 0.03 ± 0.02 |
| Galp21, 1-gas | residual-derived | 5.6–130 | 1.63 ± 0.02 | 0.90 ± 0.04 | 1.65 ± 0.02 | 0.18 ± 0.02 | 0.88 ± 0.04 | -0.12 ± 0.08 |
| Galp21, 1-gas | residual-derived | 1.16–130 | 1.15 ± 0.00 | 0.99 ± 0.01 | 1.67 ± 0.01 | 0.23 ± 0.00 | 0.96 ± 0.03 | 0.00 ± 0.02 |
| Galp21, 1-gas | substructured | 5.6–130 | 1.40 ± 0.02 | 1.08 ± 0.04 | 1.42 ± 0.02 | 0.11 ± 0.02 | 1.06 ± 0.04 | 0.03 ± 0.07 |
| Galp21, 1-gas | substructured | 1.16–130 | 1.05 ± 0.00 | 0.99 ± 0.01 | 1.44 ± 0.01 | 0.20 ± 0.01 | 1.09 ± 0.03 | 0.09 ± 0.02 |

## Fitted GALPROP parameters, five-ring models, 5.6–130 GeV, with the NFW component

Order: gas rings 0–1.5, 1.5–3.5, 3.5–8, 8–10, 10–50 kpc; inverse Compton components 1–3 (optical, infrared, CMB). A normalization of 0 or an index change of ±1.5 is at its numerical bound and is marked \*.

| diffuse model | bubbles | treatment | normalizations | index changes |
|---|---|---|---|---|
| Totani, 5-ring | structured | one normalization | 0.00\*, 0.00\*, 1.38, 1.19, 0.00\*, 0.00\*, 0.47, 8.35 | – |
| Totani, 5-ring | structured | normalization + index | 0.00\*, 0.00\*, 1.39, 1.19, 0.00\*, 0.00\*, 0.95, 6.98 | -1.50\*, +1.50\*, +0.24, +0.03, -0.40, +0.18, -1.50\*, +0.03 |
| Totani, 5-ring | structured | normalizations + common index | 0.00\*, 0.00\*, 1.40, 1.20, 0.00\*, 0.10, 0.00\*, 8.64 | gas 0.10 ± 0.02, IC -0.13 ± 0.09 |
| Totani, 5-ring | flat | one normalization | 0.00\*, 0.00\*, 1.29, 1.19, 0.00\*, 0.24, 0.00\*, 8.14 | – |
| Totani, 5-ring | flat | normalization + index | 0.57, 0.00\*, 1.30, 1.19, 0.00\*, 0.15, 0.00\*, 8.26 | +1.50\*, -1.50\*, +0.20, +0.03, +0.03, +0.91, -0.77, -0.40 |
| Totani, 5-ring | flat | normalizations + common index | 0.00\*, 0.00\*, 1.30, 1.19, 0.00\*, 0.23, 0.00\*, 8.11 | gas 0.08 ± 0.02, IC -0.06 ± 0.09 |
| Totani, 5-ring | residual-derived | one normalization | 0.00\*, 0.35, 1.62, 1.17, 18.27, 0.41, 1.44, 0.10 | – |
| Totani, 5-ring | residual-derived | normalization + index | 0.00\*, 0.42, 1.62, 1.17, 12.82, 0.00\*, 2.83, 0.00\* | +1.50\*, -0.58, +0.19, +0.04, +0.97, -0.20, -1.04, -1.47 |
| Totani, 5-ring | residual-derived | normalizations + common index | 0.00\*, 0.38, 1.62, 1.17, 13.52, 0.00\*, 3.03, 0.00\* | gas 0.11 ± 0.02, IC -0.62 ± 0.15 |
| Totani, 5-ring | substructured | one normalization | 12.49, 0.00\*, 1.28, 1.14, 0.00\*, 1.04, 0.81, 3.32 | – |
| Totani, 5-ring | substructured | normalization + index | 12.65, 0.00\*, 1.29, 1.13, 0.00\*, 1.21, 0.13, 2.87 | +0.75, +1.50\*, +0.20, -0.00, +0.45, +0.14, +1.04, -1.42 |
| Totani, 5-ring | substructured | normalizations + common index | 13.33, 0.00\*, 1.29, 1.14, 0.00\*, 1.19, 0.32, 3.37 | gas 0.07 ± 0.02, IC -0.07 ± 0.11 |
| best, 5-ring | structured | one normalization | 2.50, 0.00\*, 1.58, 1.19, 0.00\*, 1.01, 1.41, 2.28 | – |
| best, 5-ring | structured | normalization + index | 3.09, 0.00\*, 1.60, 1.19, 0.00\*, 0.90, 1.98, 0.85 | +1.18, -1.50\*, +0.24, +0.03, -0.42, +0.32, -1.50\*, -1.50\* |
| best, 5-ring | structured | normalizations + common index | 3.66, 0.00\*, 1.60, 1.19, 0.00\*, 1.10, 1.48, 1.61 | gas 0.11 ± 0.02, IC -0.26 ± 0.14 |
| best, 5-ring | flat | one normalization | 3.18, 0.00\*, 1.48, 1.19, 0.00\*, 1.21, 0.79, 2.57 | – |
| best, 5-ring | flat | normalization + index | 3.88, 0.00\*, 1.49, 1.19, 0.00\*, 1.35, 0.33, 2.04 | +1.08, -1.50, +0.19, +0.03, -0.26, +0.13, -1.50\*, -1.50\* |
| best, 5-ring | flat | normalizations + common index | 4.17, 0.00\*, 1.50, 1.19, 0.00\*, 1.45, 0.00\*, 2.72 | gas 0.09 ± 0.02, IC -0.12 ± 0.08 |
| best, 5-ring | residual-derived | one normalization | 0.00\*, 2.35, 1.89, 1.10, 6.07, 0.79, 0.84, 0.85 | – |
| best, 5-ring | residual-derived | normalization + index | 0.00\*, 2.22, 1.90, 1.10, 6.77, 0.80, 0.53, 0.53 | +0.85, -0.10, +0.21, +0.01, +0.82, -1.15, -0.94, +0.47 |
| best, 5-ring | residual-derived | normalizations + common index | 0.00\*, 2.09, 1.90, 1.10, 9.04, 1.08, 0.00\*, 0.00\* | gas 0.11 ± 0.02, IC -0.61 ± 0.20 |
| best, 5-ring | substructured | one normalization | 13.46, 0.00\*, 1.45, 1.13, 0.97, 1.57, 1.97, 0.00\* | – |
| best, 5-ring | substructured | normalization + index | 12.95, 0.00\*, 1.46, 1.13, 0.48, 1.35, 2.39, 0.00\* | +0.72, -0.62, +0.18, -0.00, -1.50\*, -0.64, +0.30, -1.50\* |
| best, 5-ring | substructured | normalizations + common index | 13.27, 0.00\*, 1.45, 1.13, 0.00\*, 1.27, 3.04, 0.00\* | gas 0.06 ± 0.02, IC -0.16 ± 0.09 |

## Injection test (5.6–130 GeV)

Skies drawn from the fit without NFW under each treatment plus f × the NFW spectrum fitted to the data, refitted with the same treatment (30 Poisson skies per case). 'Exact': the expectation itself refitted (no noise), largest |recovered − injected| over bins and f in counts. Slope: recovered against injected NFW counts summed over the six bins. Pull: mean of (recovered − injected)/σ at 20.8 GeV over all skies, σ the scatter of the skies. GALPROP parameters: largest |mean recovered − true| in units of the scatter.

| diffuse model | bubbles | treatment | exact | slope | pull at 20.8 GeV | GALPROP parameters |
|---|---|---|---|---|---|---|
| Totani, 1-gas | flat | free per bin | 4e-05 | 1.000 | +0.01 | – |
| Totani, 1-gas | flat | one normalization | 5e-05 | 0.998 | +0.00 | 0.08 |
| Totani, 1-gas | flat | normalization + index | 0.0007 | 1.004 | +0.00 | 0.05 |
| Totani, 1-gas | substructured | free per bin | 1e-06 | 1.033 | +0.08 | – |
| Totani, 1-gas | substructured | one normalization | 4e-07 | 1.042 | +0.15 | 0.12 |
| Totani, 1-gas | substructured | normalization + index | 4e-07 | 0.997 | +0.23 | 0.15 |
| best, 1-gas | flat | free per bin | 2e-05 | 1.002 | +0.04 | – |
| best, 1-gas | flat | one normalization | 0.0005 | 1.005 | +0.12 | 0.07 |
| best, 1-gas | flat | normalization + index | 0.0002 | 1.000 | -0.12 | 0.08 |
| best, 1-gas | substructured | free per bin | 2e-06 | 1.013 | +0.08 | – |
| best, 1-gas | substructured | one normalization | 4e-07 | 0.995 | +0.33 | 0.06 |
| best, 1-gas | substructured | normalization + index | 4e-07 | 0.986 | +0.38 | 0.21 |
| Galp21, 1-gas | flat | free per bin | 0.0001 | 0.998 | -0.41 | – |
| Galp21, 1-gas | flat | one normalization | 0.0009 | 0.998 | +0.06 | 0.14 |
| Galp21, 1-gas | flat | normalization + index | 0.0002 | 1.003 | -0.23 | 0.15 |
| Galp21, 1-gas | substructured | free per bin | 4e-06 | 1.001 | +0.20 | – |
| Galp21, 1-gas | substructured | one normalization | 3e-07 | 1.012 | +0.39 | 0.04 |
| Galp21, 1-gas | substructured | normalization + index | 4e-07 | 1.036 | +0.18 | 0.18 |

## Null distribution of Q⁺ (5.6–130 GeV, K = 6)

500 skies per case drawn from the fit without NFW under each treatment and refitted with it. Columns: fraction of skies with Q⁺ above the mixture's thresholds for tail probabilities 0.5, 0.1 and 0.01 (Q⁺ = 2.27, 6.67, 12.27); mean Q⁺ (mixture: 3.00).

| diffuse model | bubbles | treatment | P(> 0.5 thr.) | P(> 0.1 thr.) | P(> 0.01 thr.) | mean Q⁺ |
|---|---|---|---|---|---|---|
| Totani, 1-gas | flat | free per bin | 0.454 | 0.090 | 0.014 | 2.79 |
| Totani, 1-gas | flat | one normalization | 0.548 | 0.132 | 0.012 | 3.30 |
| Totani, 1-gas | flat | normalization + index | 0.504 | 0.112 | 0.014 | 3.10 |
| Totani, 1-gas | substructured | free per bin | 0.506 | 0.102 | 0.002 | 2.91 |
| Totani, 1-gas | substructured | one normalization | 0.558 | 0.118 | 0.008 | 3.34 |
| Totani, 1-gas | substructured | normalization + index | 0.548 | 0.114 | 0.016 | 3.25 |
| best, 1-gas | flat | free per bin | 0.508 | 0.102 | 0.014 | 3.03 |
| best, 1-gas | flat | one normalization | 0.558 | 0.142 | 0.020 | 3.55 |
| best, 1-gas | flat | normalization + index | 0.516 | 0.112 | 0.016 | 3.26 |
| best, 1-gas | substructured | free per bin | 0.670 | 0.158 | 0.024 | 3.94 |
| best, 1-gas | substructured | one normalization | 0.630 | 0.158 | 0.020 | 3.80 |
| best, 1-gas | substructured | normalization + index | 0.664 | 0.190 | 0.028 | 4.20 |
| Galp21, 1-gas | flat | free per bin | 0.470 | 0.082 | 0.008 | 2.81 |
| Galp21, 1-gas | flat | one normalization | 0.520 | 0.108 | 0.006 | 3.12 |
| Galp21, 1-gas | flat | normalization + index | 0.520 | 0.084 | 0.002 | 3.00 |
| Galp21, 1-gas | substructured | free per bin | 0.526 | 0.108 | 0.004 | 3.03 |
| Galp21, 1-gas | substructured | one normalization | 0.610 | 0.172 | 0.022 | 3.77 |
| Galp21, 1-gas | substructured | normalization + index | 0.594 | 0.138 | 0.020 | 3.53 |

## Null distribution of Q₆ (common-halo skies, 5.6–130 GeV)

200 skies per case drawn from the fit with a common NFW halo under each treatment and refitted. Median [16–84%] of Q₆ (χ² with 18 degrees of freedom: 17.3 [12.1, 23.9]); 'exceed' = skies at or above the data's Q₆.

| diffuse model | bubbles | treatment | Q₆ standard: sims | data | exceed | Q₆ rotated: sims | data | exceed |
|---|---|---|---|---|---|---|---|---|
| Totani, 1-gas | flat | free per bin | 18 [12, 24] | 162 | 0/200 | 17 [12, 25] | 209 | 0/200 |
| Totani, 1-gas | flat | one normalization | 16 [12, 24] | 164 | 0/200 | 17 [12, 24] | 208 | 0/200 |
| Totani, 1-gas | flat | normalization + index | 16 [12, 23] | 163 | 0/200 | 18 [13, 23] | 211 | 0/200 |
| Totani, 1-gas | substructured | free per bin | 17 [12, 23] | 31 | 9/200 | 17 [13, 24] | 86 | 0/200 |
| Totani, 1-gas | substructured | one normalization | 17 [12, 24] | 33 | 4/200 | 17 [13, 24] | 89 | 0/200 |
| Totani, 1-gas | substructured | normalization + index | 17 [12, 24] | 31 | 4/200 | 17 [13, 23] | 89 | 0/200 |
| best, 1-gas | flat | free per bin | 17 [12, 23] | 149 | 0/200 | 17 [13, 23] | 157 | 0/200 |
| best, 1-gas | flat | one normalization | 17 [12, 24] | 151 | 0/200 | 17 [13, 23] | 154 | 0/200 |
| best, 1-gas | flat | normalization + index | 18 [14, 24] | 149 | 0/200 | 17 [12, 24] | 159 | 0/200 |
| best, 1-gas | substructured | free per bin | 16 [12, 23] | 28 | 9/200 | 17 [12, 23] | 50 | 0/200 |
| best, 1-gas | substructured | one normalization | 18 [13, 25] | 29 | 9/200 | 17 [12, 23] | 53 | 0/200 |
| best, 1-gas | substructured | normalization + index | 17 [11, 24] | 27 | 10/200 | 18 [13, 26] | 53 | 0/200 |
| Galp21, 1-gas | flat | free per bin | 17 [13, 24] | 138 | 0/200 | 18 [13, 24] | 107 | 0/200 |
| Galp21, 1-gas | flat | one normalization | 17 [12, 23] | 140 | 0/200 | 17 [12, 23] | 97 | 0/200 |
| Galp21, 1-gas | flat | normalization + index | 18 [13, 24] | 138 | 0/200 | 17 [12, 24] | 108 | 0/200 |
| Galp21, 1-gas | substructured | free per bin | 18 [13, 25] | 25 | 34/200 | 18 [13, 24] | 58 | 0/200 |
| Galp21, 1-gas | substructured | one normalization | 17 [13, 23] | 28 | 9/200 | 16 [12, 23] | 59 | 0/200 |
| Galp21, 1-gas | substructured | normalization + index | 17 [12, 23] | 23 | 25/200 | 17 [11, 23] | 59 | 0/200 |

## Without energy dispersion in the GALPROP spectra

The same fits with the dispersion factors left out, against those with them. Largest absolute change over the 12 single-gas configurations.

| range | treatment | NFW counts at 20.8 GeV | −2lnL | Q⁺ | Q₆ | GALPROP parameters |
|---|---|---|---|---|---|---|
| 5.6–130 GeV | one normalization | 0.6% | 1.0 | 2.0 | 0.6 | 0.051 |
| 5.6–130 GeV | normalization + index | 0.4% | 1.2 | 0.5 | 0.5 | 0.048 |
| 1.16–130 GeV | one normalization | 5.8% | 178.1 | 103.5 | 24.8 | 0.079 |
| 1.16–130 GeV | normalization + index | 2.3% | 26.6 | 12.6 | 12.8 | 0.064 |

## Numerical checks

- Minimizing over all parameters at once from the nested solution lowers −2lnL by at most 3e-07 over the 840 data fits.
- Inner per-bin fits of the final evaluations that stopped short of the convergence criterion: 5.
- The free-per-bin fits through this code reproduce the per-bin −2lnL of `referee_diagnostics` (the paper's fitter) to 10⁻³.

