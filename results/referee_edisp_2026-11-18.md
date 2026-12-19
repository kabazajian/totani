# Energy dispersion (2026-11-18)

**What the submitted analysis did.** No energy dispersion anywhere: every template is counts per
true-energy bin (intensity × exposure), compared with counts per measured-energy bin.

**Response built.** `scripts/edisp_response.py` → `runs/edisp/response_P8R3_ULTRACLEAN_V3_evtype3.npz`:
P8R3_ULTRACLEAN_V3, FRONT+BACK, weighted by effective area and by the livetime-vs-inclination
distribution of this analysis's livetime cube, on 241 true energies (0.3–3000 GeV) × the 13 reduced
measured bins, at the Galactic Center and eight directions across the fitted region. Same method as
gce-fisher's `edisp_matrix.py`, which reproduced gtlike's own dispersion to ≤ 1% for a point source.
`src/totani/edisp.py` gives, for any spectrum, the factor measured/true-energy counts per bin.

**Size of the effect.**

- Bin-to-bin migration (E^-2.4): 84–86% of the photons of a bin are measured in it, 10–12% in the
  bin below, 3% in the bin above (bins are a factor 1.69 wide; LAT resolution 6–10% with a low tail).
- The net factor on a smooth spectrum is nearly the same in every bin:

| spectrum | 1.5 | 2.6 | 4.3 | 7.3 | 12.3 | 20.8 | 35.1 | 59.2 | 100 GeV |
|---|---|---|---|---|---|---|---|---|---|
| E^-2.0 | 0.958 | 0.954 | 0.965 | 0.977 | 0.981 | 0.982 | 0.980 | 0.978 | 0.975 |
| E^-2.7 | 0.941 | 0.941 | 0.955 | 0.969 | 0.972 | 0.972 | 0.970 | 0.968 | 0.964 |
| GALPROP gas (2012 grid, Galp21) | 0.944 | 0.939 | 0.954 | 0.968 | 0.972 | 0.972 | 0.970 | 0.967 | 0.963 |
| GALPROP IC (single) | 0.953 | 0.946 | 0.959 | 0.972 | 0.974 | 0.974 | 0.970 | 0.967 | 0.963 |
| bubbles (flat, as fitted) | 0.964 | 0.954 | 0.967 | 0.976 | 0.977 | 0.979 | 0.975 | 0.972 | 0.968 |
| 500 GeV b b-bar | 0.989 | 0.976 | 0.977 | 0.984 | 0.983 | 0.977 | 0.968 | 0.958 | 0.952 |
| 420 GeV W+W- | 0.992 | 0.975 | 0.976 | 0.984 | 0.983 | 0.979 | 0.972 | 0.964 | 0.955 |
| 500 GeV tau+tau- | 1.006 | 0.996 | 1.003 | 1.014 | 1.017 | 1.016 | 1.009 | 0.997 | 0.978 |

- Dependence on sky direction across the region: ≤ 0.01 in the factor (≤ 0.015 for the DM spectra
  at 100 GeV).

**Consequences.**

1. *Fits with a free normalization per bin (everything in the submitted paper except the shape
   test).* A factor on a template in a bin is absorbed exactly by its free normalization: the
   likelihoods, NFW counts, Z, and regional tests do not change. What changes is the reading of the
   normalizations: gas and IC ratios to GALPROP rise by 1/factor, 3–4% above 5.6 GeV and 5–6%
   below, against the 20–60% departures of the fitted from the predicted GALPROP spectra. The spatial templates are assumed to
   keep their shape within a bin, as before.
2. *Halo spectrum.* The fitted NFW counts are per measured-energy bin; as intensities at true energy
   they rise by 2–3.5% (factor 0.98 → 0.965 from 7 to 100 GeV for the fitted spectrum), well inside
   the statistical intervals.
3. *Shape test (Sec. IV B), rerun with folded spectra*
   (`scripts/dm_shape_test_edisp.py`, `results/dm_shape_test_edisp_cells2_psfuc_2026-11-18.md`; the
   true-energy column reproduces the 2026-10-01 table). 5.6–130 GeV, 24 configurations:
   - fitted coefficients rise by 0.7–3.3% (b b-bar), 1.3–3.8% (W+W-), 2.3–4.9% (tau+tau-);
   - Δ changes by −1.3 to +0.2 (b b-bar), −1.7 to +0.1 (W+W-); p-values move slightly toward
     acceptance. One configuration crosses p = 0.05: best single-gas with the residual-construction
     bubbles, b b-bar 0.046 → 0.067. tau+tau- remains excluded everywhere it was.
   - Numbers quoted in the paper that move: W+W- "0.05–0.7" → 0.06–0.7 (the two p = 0.05 cases
     become 0.064 and 0.08); best single-gas b b-bar "0.02–0.05" → 0.03–0.07, W+W- "≃ 10⁻³" →
     (1.5–2.8) × 10⁻³; A2020 flat/residual "p ≤ 0.003" → p ≤ 0.004; W+W- coefficient range
     "(5.0–8.4)" → (5.1–8.7) × 10⁻²⁵ cm³ s⁻¹.
4. *For the fits with the GALPROP normalization tied across bins:* the gas and IC factors vary by < 1%
   over 5.6–130 GeV and by 3% over all nine bins; the tied fits will use folded GALPROP spectra.

**Not done.** Dispersion is applied to the spectrum of each component, not pixel by pixel; the
dependence on direction (≤ 1%) is neglected. The azimuthal dependence of the response is neglected.
