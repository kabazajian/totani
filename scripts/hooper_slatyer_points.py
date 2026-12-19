#!/usr/bin/env python
"""Read the plotted points of Fig. 4 of Hooper & Slatyer (2013) from the figure's vector file.

    pdftocairo -svg plots/bubblesspec-bestfit-10-20-KN.pdf s10-20.svg      (and 20-30, 30-40, 40-50)
    python scripts/hooper_slatyer_points.py DIR_WITH_SVG

The paper (Phys. Dark Univ. 2, 118; arXiv:1302.6589) has no table of the bubbles spectra. The
figure files in its arXiv source are vector graphics, so every marker and error bar is stored as
coordinates; nothing is read off by eye. The axes are calibrated from the labeled tick marks
(0.5, 1, 5, 10, 50, 100 GeV; 1, 2, 5 per decade from 1e-8 to 2e-6 GeV cm^-2 s^-1 sr^-1), which are
the same in the four panels. Coordinates are stored to 0.12 pt, which is 0.2% in intensity.

Fig. 4 shows E^2 dN/dE of the bubbles template in four latitude bands from the "diffuse model"
fit (Fermi P6V11 diffuse model, isotropic, five latitude-sliced flat bubbles templates on the Su
et al. 2010 outline), masking |b| < 1 deg, with 1 sigma statistical errors. Columns written:
band, E (GeV), value, lower and upper end of the error bar (GeV cm^-2 s^-1 sr^-1), flag.
flag 0: marker and both ends inside the axes. 1: the bar reaches the bottom of the axes
(1e-8), so the lower end is at or below 1e-8. 2: no marker inside the axes, only the upper end.
"""
import re
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
X1, XDEC = 217.20, 127.92         # x of 1 GeV and points per decade (ticks at 0.5, 1, 5, 10, 50, 100 GeV)
Y8, YDEC = 132.00, 121.08         # y of 1e-8 and points per decade (ticks at 1, 2, 5 x 1e-8, 1e-7, 1e-6)
E_BINS = 0.3 * 10 ** (0.1 * (np.arange(30) + 0.5))      # thirty logarithmic bins from 0.3 to 300 GeV


def subpaths(svg):
    out = []
    for d in re.findall(r'<path fill="none"[^>]* d="([^"]+)"', Path(svg).read_text()):
        for cmd, x, y in re.findall(r"([ML]) ([-\d.]+) ([-\d.]+)", d):
            if cmd == "M":
                out.append([])
            out[-1].append((float(x), float(y)))
    return [np.array(s) for s in out]


def panel(svg):
    sp = subpaths(svg)
    ticks = sorted(s[0, 0] for s in sp if len(s) == 2 and abs(np.ptp(s[:, 1]) - 7.2) < 0.01 and abs(s[:, 1].min() - Y8) < 0.01)
    assert np.allclose(ticks, [178.68, 217.20, 306.60, 345.12, 434.52, 473.04], atol=0.01), ticks
    yt = sorted(s[0, 1] for s in sp if len(s) == 2 and abs(np.ptp(s[:, 0]) - 7.2) < 0.01 and abs(s[:, 0].min() - 162.0) < 0.01)
    assert np.allclose(yt, [132.0, 168.48, 216.60, 253.08, 289.56, 337.80, 374.16, 410.64], atol=0.01), yt
    F = lambda y: 10 ** (-8 + (y - Y8) / YDEC)
    mark = [(s[:4, 0].mean(), s[:4, 1].mean()) for s in sp
            if len(s) == 5 and np.allclose(s[0], s[-1]) and abs(np.ptp(s[:, 1]) - 4.8) < 0.2 and 140 < s[:, 1].mean() < 425]
    rows = []
    for s in sp:                                                 # error bars: vertical lines inside the axes
        if len(s) != 2 or abs(s[0, 0] - s[1, 0]) > 1e-3 or np.ptp(s[:, 1]) < 1.0:
            continue
        x, lo, hi = s[0, 0], s[:, 1].min(), s[:, 1].max()
        if not (165 < x < 531) or lo < Y8 - 0.01 or hi > 425:     # outside the axes: lettering, top ticks
            continue
        if abs(lo - Y8) < 0.01 and min(abs(np.ptp(s[:, 1]) - t) for t in (2.4, 7.2)) < 0.01:
            continue                                              # a tick on the bottom axis
        e = 10 ** ((x - X1) / XDEC); k = np.abs(np.log(E_BINS / e)).argmin()
        m = next((my for mx, my in mark if abs(mx - x) < 0.2), None); at_floor = abs(lo - Y8) < 0.01
        if abs(np.log10(E_BINS[k] / e)) > 0.01 or (m is None and not at_floor) or (m is not None and not lo - 0.01 <= m <= hi + 0.01):
            continue                                              # lettering inside the axes
        rows.append((E_BINS[k], F(m) if m is not None else np.nan, F(lo), F(hi), 2 if m is None else int(at_floor)))
    assert sum(r[4] < 2 for r in rows) == len(mark), (len(rows), len(mark))
    return sorted(rows)


def main() -> int:
    src = Path(sys.argv[1]); out = ROOT / "external" / "hooper_slatyer_2013" / "fig4_points.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    L = ["# Hooper & Slatyer (2013), arXiv:1302.6589, Fig. 4: bubbles spectrum by latitude band; see README.md",
         "# band_deg,E_GeV,E2dNdE,bar_low,bar_high,flag   (GeV cm^-2 s^-1 sr^-1; flag: 0 complete, 1 bar reaches the axis floor 1e-8, 2 no marker)"]
    for band in ("10-20", "20-30", "30-40", "40-50"):
        rows = panel(src / f"s{band}.svg")
        print(band, len(rows), "points;", sum(r[4] == 1 for r in rows), "at floor;", sum(r[4] == 2 for r in rows), "without marker")
        L += [f"{band},{e:.4g},{v:.4g},{lo:.4g},{hi:.4g},{f}" for e, v, lo, hi, f in rows]
    out.write_text("\n".join(L) + "\n"); print("wrote", out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
