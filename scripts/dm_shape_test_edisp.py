#!/usr/bin/env python
"""The Sec. IV B shape test with energy dispersion.

    FINE_TAG=psfuc python scripts/dm_shape_test_edisp.py --workers 4      (thread caps set to 1)

`dm_shape_test.py` repeated on the same configurations (six diffuse rows x structured, flat and
residual-construction bubbles, plus the Cholis et al. substructured model), with every annihilation
spectrum's per-bin yield (a) as in the paper, at true energy, and (b) forward-folded through the
detector response of the selection (totani.edisp: P8R3_ULTRACLEAN_V3, FRONT+BACK, this analysis's
livetime cube). The foreground templates keep a free normalization in every bin, which absorbs any
dispersion factor on them exactly, so the free-amplitude fit and the data are unchanged; only the
tested spectrum's relative bin yields change. Reported per configuration and range: the fitted
coefficient, TS against zero, Delta against free bin amplitudes and its chi-square p-value, both ways.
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
from scipy.stats import chi2

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "scripts"))

import cholis_bubbles as CB  # noqa: E402
import oscar_conditional as OC  # noqa: E402
from dm_shape_test import EDGES, RANGES, SPECTRA, sub_stack  # noqa: E402
from totani import dmspectra, edisp, fine  # noqa: E402
from totani.likelihood import fit_all_bins_profile, restrict_stack  # noqa: E402

DATE = "2026-11-18"
CELL = 2.0
CONFIGS = ("structured", "flat", "construction", "chz_full")


def factors():
    """Dispersion factor per analysis bin (0-8) for each tested spectrum, region-mean response."""
    return {f"{ch} {m:g}": edisp.factor(lambda e, ch=ch, m=m: dmspectra.dnde(ch, m, e / 1e3))[:9] for ch, m in SPECTRA}


def task(t):
    row_key, config = t
    lib = CB._W["lib"]; keep, J = lib["keep"], lib["J"]
    st = OC.stack_for(lib["counts"], row_key, config) if config in OC.CONFIGS else CB.stack_for(lib["counts"], row_key, config)
    F = factors()
    out = {"row": list(row_key), "config": config}
    for rname, bins in RANGES.items():
        s, Js, edges = sub_stack(st, J, bins)
        sr, Jr = restrict_stack(s, keep, Js)
        pf = fit_all_bins_profile(sr, Jr, halo_mask=keep, with_uncertainty=False, n_refine=OC.N_REFINE)["per_bin"]
        v_free = float(sum(p["neg2lnl"] for p in pf))
        rec = {"v_free": v_free, "K": len(bins), "spectra": {}}
        for ch, m in SPECTRA:
            N = dmspectra.bin_yields(ch, m, edges)
            r = {}
            for kind, y in (("true", N), ("folded", N * F[f"{ch} {m:g}"][bins])):
                jf = dmspectra.joint_fit(s, Js, ch, m, edges, halo_mask=keep, n_scan=31, with_intervals=False, yields=y)
                d = jf["neg2lnl_best"] - v_free
                r[kind] = {"sigmav_best": jf["sigmav_best"], "ts_vs_zero": jf["ts_vs_zero"], "delta": d,
                           "p_shape": float(chi2.sf(max(d, 0.0), len(bins) - 1))}
            rec["spectra"][f"{ch} {m:g}"] = r
        out[rname] = rec
    return out


def main() -> int:
    ap = argparse.ArgumentParser(); ap.add_argument("--workers", type=int, default=4); a = ap.parse_args()
    for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        assert os.environ.get(v) == "1", f"set {v}=1 (shared machine)"
    t0 = time.time()
    tasks = [(r, c) for r in OC.ROWS for c in CONFIGS]
    with Pool(a.workers, initializer=CB._init, initargs=(CELL,)) as pool:
        res = []
        for k, x in enumerate(pool.imap(task, tasks), 1):
            res.append(x); print(f"[{k}/{len(tasks)}] {x['row']} {x['config']} ({time.time()-t0:.0f}s)", flush=True)
    tag = fine.tag(); F = factors()
    (ROOT / "results" / "fits" / f"dm_shape_test_edisp_cells{CELL:g}{tag}_{DATE}.json").write_text(
        json.dumps({"date": DATE, "factors": {k: v.tolist() for k, v in F.items()}, "edges_gev": list(map(float, EDGES)),
                    "results": res}, indent=1, default=float))
    L = [f"# Annihilation-spectrum shape test with and without energy dispersion, {CELL:g}° cells, response-folded ({DATE})", "",
         "Each cell: true-energy yields (the paper) → yields folded through the energy dispersion. "
         "⟨σv⟩ in 10⁻²⁵ cm³ s⁻¹; Δ = −2lnL(spectrum) − Σ −2lnL(free bin amplitudes), p from χ²(K−1).", "",
         "Dispersion factor on the yield per bin (measured / true-energy counts), bins 1.5–100 GeV:", ""]
    L += [f"- {k}: " + ", ".join(f"{x:.3f}" for x in v) for k, v in F.items()] + [""]
    for rname, label in (("resp", "5.6–130 GeV (K = 6, 5 dof)"), ("all", "all nine bins (K = 9, 8 dof)")):
        L += [f"## {label}", "", "| row | bubbles | " + " | ".join(f"{ch} {m:g} GeV: ⟨σv⟩; Δ (p)" for ch, m in SPECTRA) + " |", "|---|---|" + "---|" * len(SPECTRA)]
        for x in res:
            cells = []
            for s in x[rname]["spectra"].values():
                t, f = s["true"], s["folded"]
                cells.append(f"{t['sigmav_best']*1e25:+.2f} → {f['sigmav_best']*1e25:+.2f}; {t['delta']:.1f} ({t['p_shape']:.2g}) → {f['delta']:.1f} ({f['p_shape']:.2g})")
            L.append(f"| {x['row'][0]} {x['row'][1]} | {x['config']} | " + " | ".join(cells) + " |")
        L.append("")
    out = ROOT / "results" / f"dm_shape_test_edisp_cells{CELL:g}{tag}_{DATE}.md"
    out.write_text("\n".join(L) + "\n"); print("\n".join(L))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
