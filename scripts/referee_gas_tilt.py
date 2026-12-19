#!/usr/bin/env python
"""Where does the hardening of the fitted gas spectrum come from? (2026-12-08)

Two checks for the single-gas models over 5.6-130 GeV
(2 deg response-folded cells, NFW free and signed in each bin, every structure free per bin):

  (i)  the fitted gas + inverse Compton total against the GALPROP prediction, bin by bin
       (free-per-bin fit), next to gas and inverse Compton separately;
  (ii) the index change of the gas (and of the inverse Compton) from the fit with one
       normalization and one index change per GALPROP component, when
         - the isotropic component is free per bin (as in the paper), has the LAT isotropic
           spectrum with one free normalization, or is held at the LAT isotropic model;
         - the fit uses every cell, only cells at |b| >= 30 deg, or only cells at |b| < 30 deg.
       The same with gas and inverse Compton added in the predicted ratio into ONE template with
       one normalization and one index change ("tied"): the index change of their total.

The index change delta multiplies the predicted spectrum by (E / 10 GeV)^delta, folded through
the energy dispersion (totani.coupled). delta > 0 is harder than GALPROP. Its uncertainty is from
the Fisher matrix with every per-bin normalization profiled. The region spectrum used for the
dispersion folding is that of the whole fitted region in every latitude selection.

    FINE_TAG=psfuc python scripts/referee_gas_tilt.py [--workers 6]

Writes results/fits/referee_gas_tilt_cells2_psfuc_2026-12-08.json and
results/referee_gas_tilt_2026-12-08.md.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "scripts"))

import cholis_bubbles as CB  # noqa: E402
import oscar_conditional as OC  # noqa: E402
import referee_open_items as OI  # noqa: E402
import referee_restricted as RR  # noqa: E402
from totani import coupled as CP, fine  # noqa: E402
from totani.cells import cell_centers  # noqa: E402

DATE = "2026-12-08"
CELL = 2.0
E = OC.E
BINS = OC.RESP_BINS
ROWS = RR.SIM_ROWS                                    # Totani 1-gas, best 1-gas, Galp21 1-gas
CONFIGS = ("structured", "flat", "construction", "chz_full")
ROWLAB = {ROWS[0]: "Totani, 1-gas", ROWS[1]: "best, 1-gas", ROWS[2]: "Galp21, 1-gas"}
CFGLAB = {"structured": "structured", "flat": "flat", "construction": "residual-derived", "chz_full": "substructured"}
CELLS = ("all", "b30", "low")
CELLLAB = {"all": "all cells", "b30": "|b| ≥ 30°", "low": "|b| < 30°"}
ISOS = ("free", "norm", "fixed")
ISOLAB = {"free": "free per bin", "norm": "LAT shape, one normalization", "fixed": "held at the LAT model"}
_W: dict = {}


class Held(CP.Coupled):
    """A `Coupled` whose last global normalization is held at one."""

    def bounds(self, delta_max=CP.DELTA_MAX):
        b = super().bounds(delta_max); b[self.ng - 1] = (1.0, 1.0)
        return b


def _init():
    RR._init(True)
    iso = np.loadtxt(OI.ISO)
    _W["phi"] = np.exp(np.interp(np.log(E * 1e3), np.log(iso[:, 0]), np.log(iso[:, 1])))
    _, Bc = cell_centers(cell_deg=CELL)
    _W["absb"] = np.abs(Bc[CB._W["lib"]["keep"]])


def fit(s, m, iso, plaw):
    """One fit on the cells `m`. Returns the Coupled and the names of its free templates.
    `plaw`: False (GALPROP free per bin), True (normalization + index each) or "tied" (gas +
    inverse Compton as one template with one normalization and index)."""
    K = len(BINS); fr = list(s["free_names"]); F = s["F"][:, BINS][:, :, m]; n = s["n"][BINS][:, m]
    G = s["G"][:, BINS][:, :, m]; sig = [s["J"][k][m][None] for k in BINS]
    tabs = [t.select(BINS) for t in s["tab"]]
    glob, tables, tilt = np.zeros((0, K, n.shape[1])), [], []
    if plaw == "tied":
        if "tab_sum" not in s:
            expo = CB._W["lib"]["templates"]["isotropic"][:, CB._W["lib"]["keep"]].sum(1)
            s["tab_sum"] = CP.ScaleTable(CP.region_spectrum(s["G"].sum(0).sum(1), expo, E * 1e3), fold=True)
        glob, tables, tilt = G.sum(0)[None], [s["tab_sum"].select(BINS)], [0]
    elif plaw:
        glob, tables, tilt = G, tabs, [0 if i in s["gas"] else 1 for i in range(G.shape[0])]
    else:
        F = np.concatenate([F, G]); fr = fr + list(s["glob_names"])
    if iso != "free":
        i = fr.index("isotropic")
        gi = (F[i] * _W["phi"][BINS][:, None])[None]
        F = np.delete(F, i, 0); fr.pop(i)
        glob = np.concatenate([glob, gi]); tables = tables + [OI.Unit(K)]; tilt = tilt + [-1]
    cls = Held if iso == "fixed" else CP.Coupled
    best = None
    ng, nt = glob.shape[0], (max(tilt) + 1 if tilt else 0)
    base = np.concatenate([np.ones(ng), np.zeros(nt)])
    starts = [base] + ([base + np.concatenate([np.zeros(ng), np.full(nt, d)]) for d in (0.3, -0.3)] if nt else [])
    for p0 in starts:
        c = cls(F, n, glob, tables, tilt=tilt if tilt else None, signals=sig, signed=True)
        c.fit(p0)
        if best is None or c.v < best.v - 1e-7:
            best = c
    return best, fr


def task(t):
    row, config = t
    s = RR.setup(row, config); absb = _W["absb"]
    masks = {"all": np.ones(absb.size, bool), "b30": absb >= 30, "low": absb < 30}
    out = {"row": list(row), "config": config, "fits": {}}
    gl = list(s["glob_names"]); ig, ii = gl.index("galprop_gas"), gl.index("galprop_ics")
    for cells, m in masks.items():
        pred = s["G"][:, BINS][:, :, m].sum(-1)                              # (2, K) predicted counts
        for iso in ISOS:
            r = {"n_cells": int(m.sum())}
            c, fr = fit(s, m, iso, False)
            a = c.free_amplitudes(); g = a[fr.index("galprop_gas")]; ic = a[fr.index("galprop_ics")]
            r["free"] = {"v": float(c.v), "fail": int(c.fail), "gas": g.tolist(), "ics": ic.tolist(),
                         "total": ((g * pred[ig] + ic * pred[ii]) / (pred[ig] + pred[ii])).tolist(),
                         "gas_share_pred": (pred[ig] / (pred[ig] + pred[ii])).tolist(),
                         "iso_over_lat": (a[fr.index("isotropic")] / _W["phi"][BINS]).tolist() if iso == "free" else None,
                         "nfw_counts": [float(x[0] * s["J"][k][m].sum()) for x, k in zip(c.signal_amplitudes(), BINS)]}
            c, fr = fit(s, m, iso, True)
            cov, _ = c.covariance(); sd = np.sqrt(np.diag(cov))
            ng = c.ng
            r["plaw"] = {"v": float(c.v), "fail": int(c.fail), "a_gas": float(c.p[ig]), "a_ics": float(c.p[ii]),
                         "d_gas": float(c.p[ng]), "d_ics": float(c.p[ng + 1]),
                         "sd_d_gas": float(sd[ng]), "sd_d_ics": float(sd[ng + 1]),
                         "iso_norm": float(c.p[ng - 1]) if iso != "free" else None,
                         "at_bound": bool(abs(abs(c.p[ng]) - CP.DELTA_MAX) < 1e-6 or abs(abs(c.p[ng + 1]) - CP.DELTA_MAX) < 1e-6)}
            c, fr = fit(s, m, iso, "tied")
            cov, _ = c.covariance(); sd = np.sqrt(np.diag(cov)); ng = c.ng
            r["tied"] = {"v": float(c.v), "fail": int(c.fail), "a": float(c.p[0]), "d": float(c.p[ng]), "sd_d": float(sd[ng]),
                         "at_bound": bool(abs(abs(c.p[ng]) - CP.DELTA_MAX) < 1e-6)}
            out["fits"][f"{cells}/{iso}"] = r
    return out


def report(res):
    R = {(tuple(r["row"]), r["config"]): r["fits"] for r in res}
    f2 = lambda x: f"{x:+.2f}"
    L = ["# Origin of the hardening of the fitted gas spectrum (2026-12-08)", "",
         "`scripts/referee_gas_tilt.py`; single-gas models, 5.6–130 GeV, 2° response-folded cells, NFW free and signed "
         "in each bin, every structure free per bin. δ multiplies the GALPROP "
         "spectrum by (E / 10 GeV)^δ; δ > 0 is harder than the prediction. Uncertainties are Fisher, with the per-bin "
         "normalizations profiled. Cells: " + ", ".join(f"{CELLLAB[c]} {R[(ROWS[0], 'flat')][c + '/free']['n_cells']}" for c in CELLS) + ".", ""]
    L += ["## (ii) Index change of the gas, by isotropic treatment and latitude selection", "",
          "Range over the four bubbles descriptions; the flat-bubbles value with its uncertainty in parentheses.", "",
          "'δ total' is from the fit with gas and inverse Compton tied in the predicted ratio; its Δ(−2lnL) is against the fit "
          "with separate normalizations and indices (two more parameters).", "",
          "| diffuse model | cells | isotropic | δ gas | δ inverse Compton | gas normalization | isotropic normalization | δ total | total normalization | Δ(−2lnL), tied |",
          "|---|---|---|---|---|---|---|---|---|---|"]
    for row in ROWS:
        for cells in CELLS:
            for iso in ISOS:
                P = [R[(row, c)][f"{cells}/{iso}"]["plaw"] for c in CONFIGS]; pf = R[(row, "flat")][f"{cells}/{iso}"]["plaw"]
                rng = lambda k: f"{min(p[k] for p in P):+.2f} to {max(p[k] for p in P):+.2f}"
                ison = "–" if iso != "norm" else f"{min(p['iso_norm'] for p in P):.2f}–{max(p['iso_norm'] for p in P):.2f}"
                L.append(f"| {ROWLAB[row]} | {CELLLAB[cells]} | {ISOLAB[iso]} | {rng('d_gas')} ({pf['d_gas']:+.2f} ± {pf['sd_d_gas']:.2f}) | "
                         f"{rng('d_ics')} ({pf['d_ics']:+.2f} ± {pf['sd_d_ics']:.2f}) | "
                         f"{min(p['a_gas'] for p in P):.2f}–{max(p['a_gas'] for p in P):.2f} | {ison} | "
                         + (lambda T, tf, dv: f"{min(t['d'] for t in T):+.2f} to {max(t['d'] for t in T):+.2f} ({tf['d']:+.2f} ± {tf['sd_d']:.2f}) | "
                            f"{min(t['a'] for t in T):.2f}–{max(t['a'] for t in T):.2f} | {min(dv):.0f}–{max(dv):.0f} |")(
                             [R[(row, c)][f"{cells}/{iso}"]["tied"] for c in CONFIGS], R[(row, "flat")][f"{cells}/{iso}"]["tied"],
                             [R[(row, c)][f"{cells}/{iso}"]["tied"]["v"] - R[(row, c)][f"{cells}/{iso}"]["plaw"]["v"] for c in CONFIGS]))
    L += ["", "## (i) Fitted over predicted, per bin: gas, inverse Compton, and their total", "",
          "Free-per-bin fits with the flat bubbles template, all cells, isotropic free per bin. 'Gas share' is the gas "
          "fraction of the predicted gas + inverse Compton counts.", "",
          "| diffuse model | quantity | " + " | ".join(f"{E[k]:.1f} GeV" for k in BINS) + " | slope in log E |", "|" + "---|" * (len(BINS) + 3)]
    le = np.log(E[BINS])
    for row in ROWS:
        f = R[(row, "flat")]["all/free"]["free"]
        for key, lab in (("gas", "gas"), ("ics", "inverse Compton"), ("total", "gas + inverse Compton"), ("gas_share_pred", "gas share (predicted)"),
                         ("iso_over_lat", "isotropic / LAT model")):
            v = np.array(f[key]); sl = np.polyfit(le, np.log(np.clip(v, 1e-9, None)), 1)[0]
            L.append(f"| {ROWLAB[row]} | {lab} | " + " | ".join(f"{x:.2f}" for x in v) + f" | {sl:+.2f} |")
    L += ["", "## Slope of the fitted / predicted total, all selections", "",
          "Slope in log E of the fitted over predicted gas + inverse Compton counts across the six bins (free-per-bin fits; "
          "unweighted). Range over the four bubbles descriptions.", "",
          "| diffuse model | cells | isotropic | slope: gas | slope: inverse Compton | slope: total | total at 7.3 GeV | total at 100 GeV |", "|---|---|---|---|---|---|---|---|"]
    for row in ROWS:
        for cells in CELLS:
            for iso in ISOS:
                fs = [R[(row, c)][f"{cells}/{iso}"]["free"] for c in CONFIGS]
                sl = lambda k: [np.polyfit(le, np.log(np.clip(np.array(f[k]), 1e-9, None)), 1)[0] for f in fs]
                rg = lambda v: f"{min(v):+.2f} to {max(v):+.2f}"
                L.append(f"| {ROWLAB[row]} | {CELLLAB[cells]} | {ISOLAB[iso]} | {rg(sl('gas'))} | {rg(sl('ics'))} | {rg(sl('total'))} | "
                         f"{min(f['total'][0] for f in fs):.2f}–{max(f['total'][0] for f in fs):.2f} | "
                         f"{min(f['total'][-1] for f in fs):.2f}–{max(f['total'][-1] for f in fs):.2f} |")
    fails = sum(f[k]["fail"] for r in res for f in r["fits"].values() for k in ("free", "plaw", "tied"))
    atb = sum(f["plaw"]["at_bound"] for r in res for f in r["fits"].values())
    L += ["", "## Numerical checks", "", f"- Inner fits short of the convergence criterion in the final evaluations: {fails}.",
          f"- Power-law fits with an index at its bound (±{CP.DELTA_MAX}): {atb} of {sum(len(r['fits']) for r in res)}."]
    out = ROOT / "results" / f"referee_gas_tilt_{DATE}.md"
    out.write_text("\n".join(L) + "\n"); print("wrote", out)


def main() -> int:
    ap = argparse.ArgumentParser(); ap.add_argument("--workers", type=int, default=6); ap.add_argument("--report", action="store_true")
    a = ap.parse_args()
    out = ROOT / "results" / "fits" / f"referee_gas_tilt_cells{CELL:g}{fine.tag()}_{DATE}.json"
    if not a.report:
        for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
            assert os.environ.get(v) == "1", f"set {v}=1 (shared machine)"
        tasks = [(r, c) for r in ROWS for c in CONFIGS]; t0 = time.time(); res = []
        with Pool(a.workers, initializer=_init) as pool:
            for k, x in enumerate(pool.imap_unordered(task, tasks, chunksize=1), 1):
                res.append(x); print(f"[{k}/{len(tasks)}] ({time.time() - t0:.0f} s)", flush=True)
        out.write_text(json.dumps({"date": DATE, "cell_deg": CELL, "tag": fine.tag(), "E_gev": E.tolist(), "bins": list(BINS),
                                   "pivot_gev": CP.E0_GEV, "delta_max": CP.DELTA_MAX, "results": res}, default=float))
        print("wrote", out)
    report(json.loads(out.read_text())["results"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
