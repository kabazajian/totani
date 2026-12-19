#!/usr/bin/env python
"""Further checks of the bubbles, eROSITA, isotropic and 12-21 GeV results (2026-12-02).

    FINE_TAG=psfuc python scripts/referee_open_items.py bands
    FINE_TAG=psfuc python scripts/referee_open_items.py noero
    FINE_TAG=psfuc python scripts/referee_open_items.py isofix
    FINE_TAG=psfuc python scripts/referee_open_items.py feature --skies 200

2-deg response-folded cells; the six representative diffuse configurations and four bubbles
descriptions of `referee_diagnostics.py` (24 fits) unless stated.

bands    No fits: the summed bubbles templates and the exposure in the 2014 footprint
         cut into the latitude bands of Hooper & Slatyer (2013), 10-20, 20-30, 30-40 and 40-50
         deg, so that the normalizations already fitted give the bubbles intensity per band.
noero    Every fit repeated without the two uniform eROSITA lobes: do the lobes hold
         emission that the dedicated measurements assign to the bubbles?
isofix   The isotropic component with the spectrum of the LAT isotropic model
         (iso_P8R3_ULTRACLEAN_V3_v1) instead of a free normalization per bin: held at the LAT
         level, or with one free normalization across bins.
feature  Skies WITHOUT a halo drawn from foreground models that differ
         from the fitted one (representative single-gas model with the structured bubbles
         template), fitted with that model plus NFW per bin: can a foreground mismatch produce
         the NFW counts found in the data at 12-21 GeV?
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
import referee_mismatch as RM  # noqa: E402
from totani import coupled as CP  # noqa: E402
from totani import fine, ranking, stats  # noqa: E402
from totani.cells import cell_centers  # noqa: E402
from totani.likelihood import restrict_stack  # noqa: E402

DATE = "2026-12-02"
CELL = 2.0
E = OC.E
RESP = OC.RESP_BINS
K20 = 5
RANGES = {"resp": RESP, "all": list(range(9))}
CONFIGS = ("structured", "flat", "construction", "chz_full")
BANDS = ((10, 20), (20, 30), (30, 40), (40, 50))
ISO = Path("/opt/homebrew/Caskroom/miniforge/base/envs/fermi-2.5.3/share/fermitools/refdata/fermi/galdiffuse/iso_P8R3_ULTRACLEAN_V3_v1.txt")
M, SL, SO, G21, A20, SL5, SS5 = RM.M, RM.SL, RM.SO, RM.G21, RM.A20, RM.SL5, RM.SS5
FIT = M(SO, bub="structured")
TRUE = [FIT, M(SO), M(SO, bub="chz_full"), M(SL, bub="structured"), M(G21, bub="structured"), M(SS5, bub="structured"),
        M(A20, bub="structured"), M(SO, "structured", "flex"), M(SO, "structured", loop="shells"), M(G21, "chz_full", "flex", "shells")]
_W: dict = {}


class Unit:
    """Scale table of a component whose spectrum is not changed: multiplier 1 in every bin."""

    def __init__(self, K):
        self.K = K

    def __call__(self, d):
        return np.ones(self.K), np.zeros(self.K)


def is_bubbles(n):
    return n.startswith(("bubble_", "chz_flatE", "chz_inner", "chz_cocoons"))


def _init():
    RM._init()
    lib = CB._W["lib"]; keep = lib["keep"]
    Lc, Bc = cell_centers(cell_deg=CELL)
    plain = np.load(ranking.CACHE / "cells2" / "library.npz")
    foot = (np.abs(plain["T__bubble_flat"]).sum(0) > 0) & keep
    reg = {"foot": foot}
    for lo, hi in BANDS:
        reg[f"N{lo}-{hi}"] = foot & (Bc > lo) & (Bc < hi); reg[f"S{lo}-{hi}"] = foot & (Bc < -lo) & (Bc > -hi)
    _W["regions"] = reg
    iso = np.loadtxt(ISO)
    _W["phi"] = np.exp(np.interp(np.log(E * 1e3), np.log(iso[:, 0]), np.log(iso[:, 1])))     # MeV^-1 cm^-2 s^-1 sr^-1 at the bin centers


def templates(row, config):
    lib = CB._W["lib"]
    st = (OC if config in OC.CONFIGS else CB).stack_for(lib["counts"], row, config)["templates"]
    return {n: st[n] for n in sorted(st)}


# ---- fits -------------------------------------------------------------------------------

def three(F, n, J, bins, G=None, mode="free"):
    """Without NFW, with signed NFW and with NFW >= 0. `G` (1, K, N) is a component with a fixed
    spectrum: mode "fixed" holds its normalization at 1, "norm" fits one normalization."""
    K = len(bins); out = {}
    for name, sig, signed in (("H0", None, True), ("H1", [J[k][None] for k in bins], True), ("H1p", [J[k][None] for k in bins], False)):
        if G is None:
            c = CP.Coupled(F[:, bins], n[bins], np.zeros((0, K, n.shape[1])), [], signals=sig, signed=signed); c.fit()
        else:
            c = CP.Coupled(F[:, bins], n[bins], G[:, bins], [Unit(K)], signals=sig, signed=signed)
            if mode == "fixed":
                c.p = np.ones(1); c.v, _ = c.profiled(c.p); c.fail = 0; c.v, _ = c.profiled(c.p)
            else:
                c.fit()
        out[name] = {"v": float(c.v), "vk": c.vk.tolist(), "fail": int(c.fail), "p": np.asarray(c.p).tolist(), "free": c.free_amplitudes().tolist()}
        if sig is not None:
            out[name]["counts"] = [float(a[0] * J[k].sum()) for a, k in zip(c.signal_amplitudes(), bins)]
    q = out["H0"]["v"] - out["H1p"]["v"]
    out["TS_signed"] = out["H0"]["v"] - out["H1"]["v"]; out["Q_plus"] = q
    out["Z"] = float(stats.z_2018(stats.log_p_mixture(q, K))) if q > 0 else 0.0
    return out


def arrays(row, config, drop=()):
    lib = CB._W["lib"]; keep, J = lib["keep"], lib["J"]
    T = templates(row, config); names = [n for n in T if not n.startswith(drop)] if drop else list(T)
    return names, np.stack([T[n][:, keep] for n in names]), lib["counts"][:, keep].astype(float), J[:, keep], T


def task(t):
    kind = t[0]; lib = CB._W["lib"]; keep = lib["keep"]; reg = _W["regions"]
    if kind == "bands":
        _, row, config = t
        T = templates(row, config); iso = lib["templates"]["isotropic"]
        return {"row": list(row), "config": config,
                "regions": {r: {"expo_sr": iso[:, m].sum(-1).tolist(),
                                "template": {n: T[n][:, m].sum(-1).tolist() for n in T if is_bubbles(n) or n.startswith("erosita")}}
                            for r, m in reg.items()}}
    if kind == "noero":
        _, row, config = t
        out = {"row": list(row), "config": config}
        iso = lib["templates"]["isotropic"]; foot = reg["foot"]; out["expo_sr_foot"] = iso[:, foot].sum(-1).tolist()
        for label, drop in (("with", ()), ("without", ("erosita",))):
            names, F, n, J, T = arrays(row, config, drop)
            r = three(F, n, J, list(range(9)))
            rr = three(F, n, J, RESP)
            tsum = np.array([T[m][:, foot].sum(-1) for m in names])                       # (ncomp, 9)
            for h in ("H0", "H1"):
                a = np.array(r[h]["free"])
                r[h]["foot_counts"] = {g: (a * tsum)[[i for i, m in enumerate(names) if f(m)]].sum(0).tolist()
                                       for g, f in (("bubbles", is_bubbles), ("erosita", lambda m: m.startswith("erosita")))}
                del r[h]["free"]
            del r["H1p"]["free"]
            out[label] = {"names": names, "all": r, "resp": {k: rr[k] for k in ("TS_signed", "Q_plus", "Z")}}
        return out
    if kind == "isofix":
        _, row, config = t
        names, F, n, J, T = arrays(row, config)
        i = names.index("isotropic"); rest = [j for j in range(len(names)) if j != i]
        G = (F[i] * _W["phi"][:, None])[None]                                             # LAT isotropic model, counts
        out = {"row": list(row), "config": config, "fits": {}}
        for rname, bins in RANGES.items():
            for mode in ("free", "fixed", "norm"):
                r = three(F, n, J, bins) if mode == "free" else three(F[rest], n, J, bins, G, mode)
                if mode == "free":
                    r["iso_over_lat"] = (np.array(r["H1"]["free"])[i] / _W["phi"][bins]).tolist()
                for h in ("H0", "H1", "H1p"):
                    del r[h]["free"]
                out["fits"][f"{rname}/{mode}"] = r
        return out
    if kind == "truth0":
        _, key, model = t
        st = RM.stack(lib["counts"], model); J = lib["J"]
        sr, Jr = restrict_stack(st, keep, J); names = sorted(sr["templates"])
        mu = np.zeros_like(lib["counts"], dtype=float)
        for k in range(9):
            Tk = np.stack([sr["templates"][m][k] for m in names]); ok = np.abs(Tk).reshape(len(names), -1).sum(1) > 0
            A = Tk[ok][:, keep]; l1 = np.abs(A).sum(1); nk = sr["counts"][k][keep].astype(float)
            x0 = np.full(ok.sum(), nk.sum() / ok.sum())
            x, v, _, good = CP._newton(A / l1[:, None], nk, np.zeros(A.shape[1]), x0, np.zeros(ok.sum()), x0)
            mu[k][keep] = x @ (A / l1[:, None])
        return {"kind": kind, "key": key, "mu": mu}
    # one sky (or the data) fitted with FIT plus NFW in each of the six bins
    _, i, key, mu, seed = t
    counts = lib["counts"].astype(float)
    if mu is not None:
        rng = np.random.default_rng([43, i, 20261202, seed])
        counts[:, keep] = rng.poisson(np.clip(mu[:, keep], 0, None))
    st = RM.stack(counts, FIT); sr, Jr = restrict_stack(st, keep, lib["J"]); names = sorted(sr["templates"])
    cnt, ts = [], []
    for k in RESP:
        Tk = np.stack([sr["templates"][m][k] for m in names]); Tk = Tk[np.abs(Tk).reshape(len(names), -1).sum(1) > 0]
        nk = sr["counts"][k]
        v1, a = RM.joint(Tk, nk, [Jr[k]]); v0, _ = RM.joint(Tk, nk, [Jr[k]], fixed={0: 0.0})
        cnt.append(float(a[0] * Jr[k][keep].sum())); ts.append(float(v0 - v1))
    return {"kind": "sim", "sim": i, "key": key, "counts": cnt, "ts": ts}


def run(pool, tasks, label):
    t0 = time.time(); res = []
    for k, r in enumerate(pool.imap_unordered(task, tasks, chunksize=1), 1):
        res.append(r)
        if k % 25 == 0 or k == len(tasks):
            print(f"{label} [{k}/{len(tasks)}] ({time.time() - t0:.0f} s)", flush=True)
    return res


def main() -> int:
    ap = argparse.ArgumentParser(); ap.add_argument("mode", choices=("bands", "noero", "isofix", "feature"))
    ap.add_argument("--skies", type=int, default=200); ap.add_argument("--workers", type=int, default=6)
    a = ap.parse_args()
    for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        assert os.environ.get(v) == "1", f"set {v}=1 (shared machine)"
    out = ROOT / "results" / "fits" / f"referee_{a.mode}_cells{CELL:g}{fine.tag()}_{DATE}.json"
    grid = [(tuple(r), c) for r in OC.ROWS for c in CONFIGS]
    with Pool(a.workers, initializer=_init) as pool:
        if a.mode in ("bands", "noero", "isofix"):
            payload = {"results": sorted(run(pool, [(a.mode, r, c) for r, c in grid], a.mode), key=lambda x: (x["row"], x["config"]))}
        else:
            tr = {r["key"]: r["mu"] for r in run(pool, [("truth0", j, m) for j, m in enumerate(TRUE)], "truth")}
            data = run(pool, [("sim", 0, -1, None, 0)], "data")[0]
            sims = run(pool, [("sim", i, j, tr[j], j) for j in range(len(TRUE)) for i in range(a.skies)], "sims")
            payload = {"fit": RM.name(FIT), "data": {"counts": data["counts"], "ts": data["ts"]},
                       "cases": [{"true": RM.name(m), "counts": [s["counts"] for s in sorted((s for s in sims if s["key"] == j), key=lambda s: s["sim"])],
                                  "ts": [s["ts"] for s in sorted((s for s in sims if s["key"] == j), key=lambda s: s["sim"])]} for j, m in enumerate(TRUE)]}
    out.write_text(json.dumps({"date": DATE, "cell_deg": CELL, "tag": fine.tag(), "E_gev": E.tolist(), "bins": RESP, **payload}, default=float))
    print("wrote", out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
