#!/usr/bin/env python
"""Energy-dispersion response of the paper's event selection.

Run in the Fermitools environment (pyIrfLoader):
    conda run -n fermi-2.5.3 python scripts/edisp_response.py

For P8R3_ULTRACLEAN_V3, FRONT+BACK (evtype 3), and this analysis's livetime cube
(runs/_ltcubes/ltcube_788ab00a4d3b.fits: weeks 9-791, zmax 100), on a fine grid of TRUE energies
E_i (60 per decade, 0.3-3000 GeV):

    R[d, j, i] = probability that a detected photon of true energy E_i from sky direction d is
                 MEASURED in analysis bin j (the 13 reduced bins, 1.16-1058 GeV; bins 0-8 are fitted),
    A[d, i]    = livetime-weighted effective area at E_i, FRONT+BACK (cm^2 s, the exposure),

averaged over the photon's inclination with the livetime distribution of the direction and over
FRONT and BACK by effective area. Directions: the Galactic Center and eight others spanning the
fitted region (|l|, |b| <= 60 deg), to show how far the response depends on position.

With these, the counts a spectrum Phi(E) gives in measured bin j are  int Phi A R_j dE, against
int_bin_j Phi A dE  without dispersion; `totani.edisp` forms the ratio for any spectrum. The method
is gce-fisher's scripts/edisp_matrix.py (validated there against gtlike's own dispersion to <= 1% for a
point source, results/s1_edisp_convention_2026-10-22.md), without its assumed in-bin power law.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
IRF = "P8R3_ULTRACLEAN_V3"
LTCUBE = ROOT / "runs" / "_ltcubes" / "ltcube_788ab00a4d3b.fits"
RUN = ROOT / "runs" / "fff2de5bc7e0"
OUT = ROOT / "runs" / "edisp" / f"response_{IRF}_evtype3.npz"
DIRS_LB = [(0, 0), (0, 35), (0, -35), (45, 35), (-45, 35), (45, -35), (-45, -35), (0, 60), (0, -60)]


def livetime_weights(l_deg, b_deg):
    """Livetime per inclination bin at the ltcube pixel nearest (l, b)."""
    from astropy import units as u
    from astropy.coordinates import SkyCoord
    from astropy.io import fits
    c = SkyCoord(l=l_deg * u.deg, b=b_deg * u.deg, frame="galactic").icrs
    with fits.open(LTCUBE) as h:
        ex = h["EXPOSURE"].data
        ra, dec = np.radians(np.asarray(ex["RA"], float)), np.radians(np.asarray(ex["DEC"], float))
        r0, d0 = c.ra.rad, c.dec.rad
        cosd = np.sin(dec) * np.sin(d0) + np.cos(dec) * np.cos(d0) * np.cos(ra - r0)
        pix = int(np.argmax(cosd))
        lt = np.asarray(ex["COSBINS"][pix], float)
        cb = h["CTHETABOUNDS"].data
        cmin = np.asarray(cb[cb.columns.names[0]], float); cmax = np.asarray(cb[cb.columns.names[1]], float)
    th = np.degrees(np.arccos(np.clip(0.5 * (cmin + cmax), -1, 1)))
    return th, lt, float(np.degrees(np.arccos(min(cosd[pix], 1.0))))


def main() -> int:
    import pyIrfLoader as L
    L.Loader.go()
    fac = L.IrfsFactory.instance()
    irfs = [fac.create(f"{IRF}::{t}") for t in ("FRONT", "BACK")]
    edges = np.asarray(json.loads((RUN / "config.json").read_text())["energy_edges_gev"], float) * 1e3   # MeV
    nm = len(edges) - 1
    Et = np.geomspace(300.0, 3.0e6, 4 * 60 + 1)                                                          # MeV
    # the response depends on (E, theta, type) only: tabulate once, then weight per direction
    th0, _, _ = livetime_weights(0, 0)
    th_use = th0[th0 < 80.0]
    P = np.zeros((2, len(th_use), nm, len(Et))); Ae = np.zeros((2, len(th_use), len(Et)))
    for t, irf in enumerate(irfs):
        ae, ed = irf.aeff(), irf.edisp()
        for a, th in enumerate(th_use):
            for i, E in enumerate(Et):
                A = ae.value(float(E), float(th), 0.0)
                Ae[t, a, i] = A
                if A <= 0:
                    continue
                for j in range(nm):
                    P[t, a, j, i] = ed.integral(float(edges[j]), float(edges[j + 1]), float(E), float(th), 0.0)
        print(f"tabulated {('FRONT', 'BACK')[t]}", flush=True)
    R = np.zeros((len(DIRS_LB), nm, len(Et))); A = np.zeros((len(DIRS_LB), len(Et))); off = []
    for d, (l, b) in enumerate(DIRS_LB):
        th, lt, sep = livetime_weights(l, b)
        w = lt[th < 80.0]                                                    # (ntheta,)
        A[d] = np.einsum("a,tai->i", w, Ae)
        R[d] = np.einsum("a,tai,taji->ji", w, Ae, P) / np.maximum(A[d], 1e-300)
        off.append(sep)
        print(f"(l, b) = ({l:+d}, {b:+d}): pixel {sep:.2f} deg away, mean inclination "
              f"{np.average(th[th < 80.0], weights=w):.1f} deg", flush=True)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    np.savez(OUT, R=R, A=A, E_true_mev=Et, meas_edges_mev=edges, dirs_lb=np.array(DIRS_LB, float), irf=IRF,
             ltcube=str(LTCUBE.relative_to(ROOT)), theta_deg=th_use)
    print("wrote", OUT)
    return 0


if __name__ == "__main__":
    sys.exit(main())
