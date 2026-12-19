# Hooper & Slatyer (2013): bubbles spectrum by latitude band

`fig4_points.csv` holds the points of Fig. 4 of D. Hooper and T. R. Slatyer, Phys. Dark Univ. 2,
118 (2013), arXiv:1302.6589, for the bands 10-20, 20-30, 30-40 and 40-50 deg in |b|. The paper
gives no table of these spectra.

**How the values were obtained.** The figure files in the arXiv source
(`plots/bubblesspec-bestfit-{10-20,20-30,30-40,40-50}-KN.pdf`) are vector graphics. Each marker
and error bar is stored as coordinates, which `scripts/hooper_slatyer_points.py` reads after
`pdftocairo -svg`. The axes are calibrated from the labeled tick marks. Nothing was read off by
eye. The stored coordinates have a step of 0.12 pt, which is 0.2% in intensity; energies are
snapped to the thirty logarithmic bins between 0.3 and 300 GeV that the points fall on.

**What the points are.** E^2 dN/dE of the bubbles in each latitude band from their "diffuse
model" fit: Fermi P6V11 diffuse model, an isotropic template, and five flat bubbles templates cut
from the Su et al. (2010) outline by latitude, with |b| < 1 deg masked. Error bars are 1 sigma
statistical.

**Columns.** `band_deg, E_GeV, E2dNdE, bar_low, bar_high, flag`, intensities in
GeV cm^-2 s^-1 sr^-1.
- flag 0: marker and both ends of the bar are inside the axes.
- flag 1: the bar reaches the bottom of the axes, so the lower end is at or below 1e-8.
- flag 2: only the upper end of the bar is inside the axes; the central value is below 1e-8 or
  negative and is not recoverable from the figure.
Bins with nothing drawn inside the axes are absent (for example 84 GeV in the 10-20 deg band).

Extracted 2026-12-02.
