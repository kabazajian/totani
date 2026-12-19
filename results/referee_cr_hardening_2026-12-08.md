# Gas-emission hardening expected from the measured cosmic-ray break (2026-12-08)

`scripts/referee_cr_hardening.py`. Pion-decay emissivity for the local proton and helium spectra of the Galp21 SA0_R12 run, and with an extra smooth break J → J [1 + (R/R0)^(Δ/s)]^s (AMS-02: s = 0.024 for protons, 0.027 for helium). Cross section: Kelner, Aharonian & Bugayov (2006). A: their formula for all protons above 10 GeV; B: their delta-function approximation below 100 GeV; K: the Kamae et al. (2006) parametrization that the GALPROP run used (non-diffractive + diffractive). δ is the slope of the logarithm of the ratio against ln E over the six bin centers, the quantity the fits measure. The bremsstrahlung part of the gas emission is not included.

Model proton index at R = 8.5 kpc: 2.799 at 100 GeV, 2.767 at 3 TeV (a built-in hardening of 0.032).

- Check, treatment A: gamma-ray index of the unmodified model over 5.6–130 GeV = 2.797 (GALPROP's own pion-decay + bremsstrahlung maps give 2.80 in the Totani region).
- Check, treatment B: gamma-ray index of the unmodified model over 5.6–130 GeV = 2.752 (GALPROP's own pion-decay + bremsstrahlung maps give 2.80 in the Totani region).
- Check, treatment K: gamma-ray index of the unmodified model over 5.6–130 GeV = 2.762 (GALPROP's own pion-decay + bremsstrahlung maps give 2.80 in the Totani region).

| extra break | treatment | 7.3 GeV | 12.3 GeV | 20.8 GeV | 35.1 GeV | 59.2 GeV | 100.0 GeV | δ |
|---|---|---|---|---|---|---|---|---|
| AMS-02 p and He, minus the model's own 0.032 in p (p: 336 GV, Δ = 0.101; He: 245 GV, Δ = 0.119) | A | 1.006 | 1.013 | 1.026 | 1.050 | 1.086 | 1.136 | +0.046 |
| AMS-02 p and He, minus the model's own 0.032 in p (p: 336 GV, Δ = 0.101; He: 245 GV, Δ = 0.119) | B | 1.008 | 1.016 | 1.044 | 1.060 | 1.088 | 1.136 | +0.045 |
| AMS-02 p and He, minus the model's own 0.032 in p (p: 336 GV, Δ = 0.101; He: 245 GV, Δ = 0.119) | K | 1.006 | 1.013 | 1.026 | 1.049 | 1.084 | 1.133 | +0.045 |
| AMS-02 p and He, in full (p: 336 GV, Δ = 0.133; He: 245 GV, Δ = 0.119) | A | 1.006 | 1.014 | 1.030 | 1.057 | 1.101 | 1.162 | +0.054 |
| AMS-02 p and He, in full (p: 336 GV, Δ = 0.133; He: 245 GV, Δ = 0.119) | B | 1.009 | 1.018 | 1.050 | 1.069 | 1.103 | 1.162 | +0.053 |
| AMS-02 p and He, in full (p: 336 GV, Δ = 0.133; He: 245 GV, Δ = 0.119) | K | 1.007 | 1.015 | 1.029 | 1.055 | 1.097 | 1.159 | +0.053 |
| 336 GV, 0.15, both (p: 336 GV, Δ = 0.150; He: 336 GV, Δ = 0.150) | A | 1.006 | 1.013 | 1.030 | 1.060 | 1.109 | 1.181 | +0.060 |
| 336 GV, 0.15, both (p: 336 GV, Δ = 0.150; He: 336 GV, Δ = 0.150) | B | 1.008 | 1.016 | 1.051 | 1.072 | 1.112 | 1.181 | +0.059 |
| 336 GV, 0.15, both (p: 336 GV, Δ = 0.150; He: 336 GV, Δ = 0.150) | K | 1.006 | 1.014 | 1.029 | 1.058 | 1.106 | 1.178 | +0.059 |
| 336 GV, 0.20, both (p: 336 GV, Δ = 0.200; He: 336 GV, Δ = 0.200) | A | 1.007 | 1.018 | 1.040 | 1.082 | 1.151 | 1.254 | +0.082 |
| 336 GV, 0.20, both (p: 336 GV, Δ = 0.200; He: 336 GV, Δ = 0.200) | B | 1.010 | 1.022 | 1.069 | 1.099 | 1.155 | 1.254 | +0.081 |
| 336 GV, 0.20, both (p: 336 GV, Δ = 0.200; He: 336 GV, Δ = 0.200) | K | 1.008 | 1.019 | 1.040 | 1.079 | 1.146 | 1.248 | +0.080 |
| 500 GV, 0.15, both (p: 500 GV, Δ = 0.150; He: 500 GV, Δ = 0.150) | A | 1.003 | 1.008 | 1.018 | 1.038 | 1.073 | 1.128 | +0.043 |
| 500 GV, 0.15, both (p: 500 GV, Δ = 0.150; He: 500 GV, Δ = 0.150) | B | 1.004 | 1.009 | 1.030 | 1.045 | 1.074 | 1.128 | +0.043 |
| 500 GV, 0.15, both (p: 500 GV, Δ = 0.150; He: 500 GV, Δ = 0.150) | K | 1.003 | 1.008 | 1.017 | 1.035 | 1.069 | 1.124 | +0.042 |
| 500 GV, 0.20, both (p: 500 GV, Δ = 0.200; He: 500 GV, Δ = 0.200) | A | 1.004 | 1.010 | 1.024 | 1.051 | 1.100 | 1.178 | +0.059 |
| 500 GV, 0.20, both (p: 500 GV, Δ = 0.200; He: 500 GV, Δ = 0.200) | B | 1.004 | 1.012 | 1.041 | 1.062 | 1.102 | 1.178 | +0.059 |
| 500 GV, 0.20, both (p: 500 GV, Δ = 0.200; He: 500 GV, Δ = 0.200) | K | 1.005 | 1.011 | 1.023 | 1.048 | 1.094 | 1.172 | +0.057 |

Protons only (no helium), AMS-02 minus the model's own, treatment A: δ = +0.034.

Protons only (no helium), AMS-02 minus the model's own, treatment B: δ = +0.034.

Protons only (no helium), AMS-02 minus the model's own, treatment K: δ = +0.033.
