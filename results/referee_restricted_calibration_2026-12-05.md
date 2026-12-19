# Null distribution of Q⁺ with shared spectral parameters (2026-12-05)

`scripts/referee_restricted_calibration.py`; simulations by `scripts/referee_restricted.py null` (single-gas) and `null --five` (five-ring). 500 no-halo skies per case, drawn from the fit without NFW under each treatment and refitted with the same treatment; 5.6–130 GeV, six bins, 2° cells. Mixture thresholds for tail probabilities 0.5, 0.1, 0.01: Q⁺ = 2.27, 6.67, 12.27; mixture mean 3.00. 'Scale' is mean Q⁺ / 3. 'After rescaling' divides each simulated Q⁺ by the scale. 'Z rescaled' applies the same division to the data where the scale exceeds one; it is an estimate extrapolated from the simulated range.

| diffuse model | bubbles | treatment | P(> 0.5) | P(> 0.1) | P(> 0.01) | mean Q⁺ | scale | after rescaling: P(> 0.1), P(> 0.01) | data Q⁺ | Z mixture | Z rescaled |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Totani, 1-gas | flat | free per bin | 0.454 | 0.090 | 0.014 | 2.79 | 0.93 | 0.102, 0.018 | 331.2 | 17.7 | 17.7 |
| Totani, 1-gas | flat | one normalization | 0.548 | 0.132 | 0.012 | 3.30 | 1.10 | 0.104, 0.008 | 353.4 | 18.3 | 17.4 |
| Totani, 1-gas | flat | normalization + index | 0.504 | 0.112 | 0.014 | 3.10 | 1.03 | 0.110, 0.014 | 328.4 | 17.6 | 17.3 |
| Totani, 1-gas | substructured | free per bin | 0.506 | 0.102 | 0.002 | 2.91 | 0.97 | 0.106, 0.002 | 58.1 | 6.9 | 6.9 |
| Totani, 1-gas | substructured | one normalization | 0.558 | 0.118 | 0.008 | 3.34 | 1.11 | 0.088, 0.006 | 58.0 | 6.9 | 6.4 |
| Totani, 1-gas | substructured | normalization + index | 0.548 | 0.114 | 0.016 | 3.25 | 1.08 | 0.088, 0.012 | 54.3 | 6.6 | 6.3 |
| best, 1-gas | flat | free per bin | 0.514 | 0.102 | 0.014 | 3.03 | 1.01 | 0.102, 0.012 | 835.3 | 28.5 | 28.4 |
| best, 1-gas | flat | one normalization | 0.558 | 0.142 | 0.020 | 3.55 | 1.18 | 0.086, 0.008 | 871.4 | 29.1 | 26.7 |
| best, 1-gas | flat | normalization + index | 0.516 | 0.112 | 0.016 | 3.26 | 1.09 | 0.092, 0.012 | 833.8 | 28.5 | 27.3 |
| best, 1-gas | substructured | free per bin | 0.670 | 0.158 | 0.024 | 3.94 | 1.31 | 0.072, 0.006 | 281.6 | 16.3 | 14.1 |
| best, 1-gas | substructured | one normalization | 0.630 | 0.158 | 0.020 | 3.80 | 1.27 | 0.068, 0.006 | 287.4 | 16.4 | 14.5 |
| best, 1-gas | substructured | normalization + index | 0.664 | 0.190 | 0.028 | 4.20 | 1.40 | 0.088, 0.002 | 279.2 | 16.2 | 13.5 |
| Galp21, 1-gas | flat | free per bin | 0.470 | 0.082 | 0.008 | 2.81 | 0.94 | 0.092, 0.014 | 550.5 | 23.0 | 23.0 |
| Galp21, 1-gas | flat | one normalization | 0.520 | 0.108 | 0.006 | 3.12 | 1.04 | 0.100, 0.006 | 616.6 | 24.4 | 23.9 |
| Galp21, 1-gas | flat | normalization + index | 0.522 | 0.084 | 0.002 | 3.00 | 1.00 | 0.084, 0.002 | 549.0 | 23.0 | 23.0 |
| Galp21, 1-gas | substructured | free per bin | 0.526 | 0.108 | 0.004 | 3.03 | 1.01 | 0.106, 0.004 | 123.0 | 10.4 | 10.4 |
| Galp21, 1-gas | substructured | one normalization | 0.610 | 0.172 | 0.022 | 3.77 | 1.26 | 0.096, 0.006 | 139.9 | 11.2 | 9.9 |
| Galp21, 1-gas | substructured | normalization + index | 0.594 | 0.138 | 0.020 | 3.53 | 1.18 | 0.088, 0.008 | 120.9 | 10.3 | 9.5 |
| Totani, 5-ring | flat | free per bin | 0.580 | 0.106 | 0.006 | 3.33 | 1.11 | 0.082, 0.002 | 112.0 | 9.9 | 9.4 |
| Totani, 5-ring | flat | one normalization, tied | 0.492 | 0.092 | 0.006 | 2.97 | 0.99 | 0.098, 0.006 | 353.4 | 18.3 | 18.3 |
| Totani, 5-ring | flat | normalizations + common index | 0.716 | 0.212 | 0.032 | 4.53 | 1.51 | 0.070, 0.000 | 170.2 | 12.4 | 10.0 |
| Totani, 5-ring | substructured | free per bin | 0.284 | 0.032 | 0.000 | 1.74 | 0.58 | 0.114, 0.022 | 2.1 | 0.6 | 0.6 |
| Totani, 5-ring | substructured | one normalization, tied | 0.562 | 0.078 | 0.012 | 3.20 | 1.07 | 0.066, 0.012 | 58.1 | 6.9 | 6.6 |
| Totani, 5-ring | substructured | normalizations + common index | 0.670 | 0.146 | 0.004 | 3.87 | 1.29 | 0.064, 0.000 | 18.6 | 3.4 | 2.9 |
| best, 5-ring | flat | free per bin | 0.666 | 0.180 | 0.024 | 4.11 | 1.37 | 0.072, 0.004 | 47.4 | 6.1 | 5.1 |
| best, 5-ring | flat | one normalization, tied | 0.578 | 0.136 | 0.016 | 3.57 | 1.19 | 0.090, 0.006 | 606.3 | 24.2 | 22.1 |
| best, 5-ring | flat | normalizations + common index | 0.766 | 0.244 | 0.038 | 4.93 | 1.64 | 0.062, 0.000 | 108.8 | 9.8 | 7.4 |
| best, 5-ring | substructured | free per bin | 0.412 | 0.050 | 0.002 | 2.32 | 0.77 | 0.108, 0.006 | 9.3 | 2.1 | 2.1 |
| best, 5-ring | substructured | one normalization, tied | 0.596 | 0.144 | 0.018 | 3.68 | 1.23 | 0.086, 0.006 | 161.4 | 12.1 | 10.8 |
| best, 5-ring | substructured | normalizations + common index | 0.696 | 0.146 | 0.006 | 3.87 | 1.29 | 0.064, 0.000 | 31.1 | 4.7 | 4.0 |

## Summary

| treatments | cases | mean Q⁺ | P(> 0.1 threshold) | P(> 0.01 threshold) | change in Z after rescaling | rescaled skies above the 0.1, 0.01 thresholds |
|---|---|---|---|---|---|---|
| free per bin | 10 | 1.74–4.11 | 0.032–0.180 | 0.000–0.024 | -17% to 0% | 0.072–0.114, 0.002–0.022 |
| shared parameters | 20 | 2.97–4.93 | 0.078–0.244 | 0.002–0.038 | -24% to 0% | 0.062–0.110, 0.000–0.014 |
