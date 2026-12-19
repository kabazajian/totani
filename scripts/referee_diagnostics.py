#!/usr/bin/env python
"""Component diagnostics: what the fits do to every component.

    FINE_TAG=psfuc python scripts/referee_diagnostics.py            # fits -> JSON
    FINE_TAG=psfuc python scripts/referee_diagnostics.py --workers 4

The six representative diffuse configurations of Table I (oscar_conditional.ROWS)
on 2-deg response-folded cells, each with four bubbles descriptions (structured,
flat, Totani's residual construction, the Cholis et al. substructured model) and
the paper's companions (eROSITA uniform N/S, Haslam Loop I, solar IC, isotropic,
catalog sources). Each bin is fitted independently, without the NFW component
(H0) and with it (H1, signed profile fit), exactly as in the paper. Recorded per
configuration and bin:

* every component's fitted normalization. The 2012-grid and Galp21 templates are
  GALPROP's absolute prediction folded with the exposure, so their normalization
  is the ratio to the GALPROP prediction;
* every component's counts, the data and the total model, in the whole fitted
  region and in sub-regions (quadrants, latitude bands, inside/outside the 2014
  bubbles footprint). The whole-region residual of a Poisson fit with a free
  normalization per bin is zero by construction, so fractional residuals
  are informative only in sub-regions;
* the exposure integral (the isotropic template's sum) of each region, which
  converts counts to mean intensity for the spectra (all components; the bubbles
  over the 2014 footprint; the isotropic component);
* the correlation matrix of the fitted normalizations from the Fisher matrix
  at the H1 optimum (isotropic vs bubbles vs NFW).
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
from totani import fine, ranking, stats  # noqa: E402
from totani.cells import cell_centers  # noqa: E402
from totani.likelihood import fit_all_bins, fit_all_bins_profile, restrict_stack  # noqa: E402

DATE = "2026-11-18"
CELL = 2.0
CONFIGS = ("structured", "flat", "construction", "chz_full")
E = OC.E
_R: dict = {}


def _init():
    CB._init(CELL)
    lib = CB._W["lib"]; keep = lib["keep"]
    Lc, Bc = cell_centers(cell_deg=CELL)
    plain = np.load(ranking.CACHE / "cells2" / "library.npz")
    foot = (np.abs(plain["T__bubble_flat"]).sum(0) > 0) & keep
    reg = {"all": keep, "bubbles2014": foot, "outside2014": keep & ~foot,
           "NE": keep & (Bc > 0) & (Lc > 0), "NW": keep & (Bc > 0) & (Lc < 0),
           "SE": keep & (Bc < 0) & (Lc > 0), "SW": keep & (Bc < 0) & (Lc < 0)}
    for lo, hi in ((10, 20), (20, 40), (40, 60)):
        reg[f"N{lo}-{hi}"] = keep & (Bc > lo) & (Bc < hi)
        reg[f"S{lo}-{hi}"] = keep & (Bc < -lo) & (Bc > -hi)
    _R["regions"] = reg


def evaluate(row_key, config):
    lib = CB._W["lib"]; keep, J = lib["keep"], lib["J"]; reg = _R["regions"]
    st = CB.stack_for(lib["counts"], row_key, config) if config != "construction" else OC.stack_for(lib["counts"], row_key, config)
    sr, Jr = restrict_stack(st, keep, J)
    bg = fit_all_bins(sr, halo_mask=keep)
    pf = fit_all_bins_profile(sr, Jr, halo_mask=keep, with_uncertainty=True, n_refine=OC.N_REFINE)
    names = pf["component_order"]; assert names == bg["component_order"]
    T = np.stack([sr["templates"][n] for n in names])               # (ncomp, 9, ny, nx)
    n = sr["counts"]
    a0 = np.array([[bg["per_bin"][k]["amplitudes"][c] for c in names] for k in range(9)])      # (9, ncomp)
    a1 = np.array([[pf["per_bin"][k]["bg_amplitudes"][c] for c in names] for k in range(9)])
    s = np.array([pf["per_bin"][k]["signal_amplitude"] for k in range(9)])
    lo = np.array([pf["per_bin"][k].get("signal_amplitude_lo", np.nan) for k in range(9)])
    hi = np.array([pf["per_bin"][k].get("signal_amplitude_hi", np.nan) for k in range(9)])
    ts = [bg["per_bin"][k]["neg2lnl"] - pf["per_bin"][k]["neg2lnl"] for k in range(9)]
    out = {"row": list(row_key), "config": config, "names": names + ["nfw"],
           "norm_H0": a0.T.tolist(), "norm_H1": a1.T.tolist(), "nfw_amp": s.tolist(),
           "v0": [bg["per_bin"][k]["neg2lnl"] for k in range(9)], "v1": [pf["per_bin"][k]["neg2lnl"] for k in range(9)],
           "ts": ts, "resp": stats.summarize(ts, s, OC.RESP_BINS), "regions": {}, "corr": [], "sigma": []}
    iso = lib["templates"]["isotropic"]
    for rn, m in reg.items():
        tsum = T[:, :, m].sum(-1)                                   # (ncomp, 9)
        jsum = Jr[:, m].sum(-1)                                     # (9,)
        out["regions"][rn] = {
            "data": n[:, m].sum(-1).tolist(), "expo_sr": iso[:, m].sum(-1).tolist(),
            "template": np.vstack([tsum, jsum[None]]).tolist(),     # normalization-1 counts (GALPROP prediction)
            "counts_H0": np.vstack([a0.T * tsum, np.zeros((1, 9))]).tolist(),
            "counts_H1": np.vstack([a1.T * tsum, (s * jsum)[None]]).tolist(),
            "nfw_lo": (lo * jsum).tolist(), "nfw_hi": (hi * jsum).tolist()}
    for k in range(9):                                               # Fisher matrix at the H1 optimum, NFW last
        Tk = np.vstack([T[:, k][:, keep], Jr[k][keep][None]])
        amp = np.append(a1[k], s[k])
        mu = amp @ Tk
        use = np.abs(amp[:, None] * Tk).sum(1) > 0                   # drop components that are identically zero in this bin
        ok = mu > 0                                                  # masked cells inside the region carry no template
        F = (Tk[use][:, ok] / mu[ok]) @ Tk[use][:, ok].T
        try:
            C = np.linalg.inv(F); d = np.sqrt(np.diag(C)); corr = C / np.outer(d, d)
        except np.linalg.LinAlgError:
            corr = np.full(F.shape, np.nan); d = np.full(F.shape[0], np.nan)
        full = np.full((len(amp), len(amp)), np.nan); full[np.ix_(use, use)] = corr
        sig = np.full(len(amp), np.nan); sig[use] = d
        out["corr"].append(full.tolist()); out["sigma"].append(sig.tolist())
    return out


def task(t):
    return evaluate(*t)


def main() -> int:
    ap = argparse.ArgumentParser(); ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        assert os.environ.get(v) == "1", f"set {v}=1 (shared machine)"
    tasks = [(r, c) for r in OC.ROWS for c in CONFIGS]
    t0 = time.time()
    with Pool(a.workers, initializer=_init) as pool:
        res = []
        for x in pool.imap(task, tasks):
            res.append(x)
            print(f"{x['row'][0]} {x['row'][1]} {x['config']}: Z={x['resp']['Z_2018']:.1f}  "
                  f"NFW(20.8)={x['regions']['all']['counts_H1'][-1][5]:.0f}  [{time.time() - t0:.0f} s]", flush=True)
    out = ROOT / "results" / "fits" / f"referee_diagnostics_cells{CELL:g}{fine.tag()}_{DATE}.json"
    out.write_text(json.dumps({"date": DATE, "cell_deg": CELL, "tag": fine.tag(), "E_gev": E.tolist(),
                               "edges_gev": list(map(float, CB.EDGES)), "results": res}))
    print("wrote", out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
