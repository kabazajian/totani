# Helium in the Galp21 SA0_R12 output, and its effect on the gas-hardening estimate (2026-12-18)

Local index, -d ln J / d ln E_k, of the propagated
spectra in the `nuclei` output of the SA0_R12 run at R = 8.5 kpc, z = 0 (E_k is kinetic energy per nucleon;
rigidity R = (E_k + 0.938 GeV) A/Z):

| E_k per nucleon (GeV) | protons + secondary protons | R (GV) | helium-3 + helium-4 | helium-4 | R (GV) |
|---|---|---|---|---|---|
| 30 | 2.801 | 31 | 2.673 | 2.649 | 62 |
| 100 | 2.799 | 101 | 2.715 | 2.700 | 202 |
| 186 | 2.799 | 187 | 2.710 | 2.697 | 374 |
| 300 | 2.792 | 301 | 2.700 | 2.689 | 602 |
| 1000 | 2.767 | 1001 | 2.705 | 2.698 | 2002 |
| 3000 | 2.767 | 3001 | 2.708 | 2.703 | 6002 |
| 10000 | 2.766 | 10001 | 2.710 | 2.707 | 20002 |

The proton spectrum hardens by 0.032 between 300 GeV and 1 TeV. The helium spectrum has no step.

The table below is the output of `scripts/referee_cr_hardening.py` with one case added: the AMS-02 helium
break reduced by 0.030 (0.119 to 0.089), as it would be if the model's helium already contained the same
break as its protons. That case is hypothetical and is not in the script.

| extra break | treatment | 7.3 GeV | 12.3 GeV | 20.8 GeV | 35.1 GeV | 59.2 GeV | 100.0 GeV | δ |
|---|---|---|---|---|---|---|---|---|
| AMS-02 p and He, minus the model's own 0.032 in p (p: 336 GV, Δ = 0.101; He: 245 GV, Δ = 0.119) | A | 1.006 | 1.013 | 1.026 | 1.050 | 1.086 | 1.136 | +0.046 |
| AMS-02 p and He, minus the model's own 0.032 in p (p: 336 GV, Δ = 0.101; He: 245 GV, Δ = 0.119) | B | 1.008 | 1.016 | 1.044 | 1.060 | 1.088 | 1.136 | +0.045 |
| AMS-02 p and He, minus the model's own 0.032 in p (p: 336 GV, Δ = 0.101; He: 245 GV, Δ = 0.119) | K | 1.006 | 1.013 | 1.026 | 1.049 | 1.084 | 1.133 | +0.045 |
| HYPOTHETICAL He break reduced by 0.030 (p: 336 GV, Δ = 0.101; He: 245 GV, Δ = 0.089) | A | 1.005 | 1.011 | 1.023 | 1.043 | 1.075 | 1.120 | +0.041 |
| HYPOTHETICAL He break reduced by 0.030 (p: 336 GV, Δ = 0.101; He: 245 GV, Δ = 0.089) | B | 1.007 | 1.014 | 1.038 | 1.052 | 1.077 | 1.120 | +0.039 |
| HYPOTHETICAL He break reduced by 0.030 (p: 336 GV, Δ = 0.101; He: 245 GV, Δ = 0.089) | K | 1.005 | 1.012 | 1.023 | 1.042 | 1.073 | 1.117 | +0.039 |
Protons only (no helium), AMS-02 minus the model's own, treatment A: δ = +0.034.
Protons only (no helium), AMS-02 minus the model's own, treatment B: δ = +0.034.
Protons only (no helium), AMS-02 minus the model's own, treatment K: δ = +0.033.
