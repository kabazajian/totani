#!/usr/bin/env python
"""Can foreground mismatch make a spherical halo fail the regional tests the way the data do?

    FINE_TAG=psfuc python scripts/referee_mismatch.py mismatch --skies 50 --workers 6
    FINE_TAG=psfuc python scripts/referee_mismatch.py freedom  --workers 6
    FINE_TAG=psfuc python scripts/referee_mismatch.py freedom_null --skies 100 --workers 6

A foreground model here is (diffuse row, bubbles, eROSITA, Loop I):
    bubbles  flat | structured | chz_full (Cholis et al. substructured)
    eROSITA  unif (two uniform lobes) | flex (twelve brightness-weighted pieces)
    Loop I   haslam | shells (two shells)
plus isotropic, catalog sources and solar IC, every normalization free in every bin; 2-deg
response-folded cells, 5.6-130 GeV (six bins).

mismatch  Skies are drawn from a TRUE model fitted to the data together with a common (spherical)
          NFW halo, then fitted with a DIFFERENT model. Q6 for the standard quadrants and the
          45-deg rotated wedges, and the four wedge amplitudes at 20.8 GeV, are recorded, with the
          matched case (true = fitted) as reference and the data's values for each fitted model.
          The halo in these skies is exactly spherical: any Q6 above the matched reference is
          produced by the foreground mismatch alone.
freedom   The data refitted with foreground components split into independently normalized
          regional pieces (standard quadrants, rotated wedges, or their eight-fold intersection),
          so that no partition is privileged by template boundaries; Q6 recomputed.
freedom_null  Matched common-halo skies for selected `freedom` models: the null Q6 distribution
          when the foregrounds have that regional freedom.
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
from ns_halo_spectra import joint  # noqa: E402
from totani import fine  # noqa: E402
from totani.cells import cell_centers  # noqa: E402
from totani.likelihood import restrict_stack  # noqa: E402

DATE = "2026-11-21"
CELL = 2.0
RESP = OC.RESP_BINS
K20 = 5
SL, SO, G21, A20 = ("SL_Z6_R30_T150_C2", "gas1_ics1"), ("SO_Z6_R30_T150_C5", "gas1_ics1"), ("G21_SA0_R12", "gas1_ics1"), ("a2020", "-")
SL5, SS5 = ("SL_Z6_R30_T150_C2", "gas5_ics3"), ("SS_Z10_R30_T150_C5", "gas5_ics3")
QN = {"std": ["WN", "WS", "EN", "ES"], "rot": ["N", "S", "E", "W"]}


def M(row, bub="flat", ero="unif", loop="haslam"):
    return (row, bub, ero, loop)


# (true model, fitted model); the first entry of each group is the matched reference
FIT_A, FIT_B, FIT_C, FIT_D = M(SO), M(SL), M(SO, ero="flex"), M(SO, bub="chz_full")
PAIRS = [
    (FIT_A, FIT_A), (M(SL), FIT_A), (M(G21), FIT_A), (M(A20), FIT_A), (M(SL5), FIT_A), (M(SS5), FIT_A),
    (M(SO, bub="structured"), FIT_A), (M(SO, bub="chz_full"), FIT_A), (M(SO, ero="flex"), FIT_A),
    (M(SO, loop="shells"), FIT_A), (M(G21, "chz_full", "flex", "shells"), FIT_A),
    (FIT_B, FIT_B), (M(G21), FIT_B), (M(SO), FIT_B), (M(G21, "chz_full", "flex", "shells"), FIT_B),
    (FIT_C, FIT_C), (M(G21, ero="flex"), FIT_C), (M(SO, "chz_full", "flex"), FIT_C), (M(G21, "chz_full", "flex", "shells"), FIT_C),
    (FIT_D, FIT_D), (M(G21, bub="chz_full"), FIT_D), (M(SO, "chz_full", "flex"), FIT_D), (M(G21, "chz_full", "flex", "shells"), FIT_D),
]
# regional freedom: which components are split, and how
SPLIT_SETS = {"structures": ("bubble", "chz_", "erosita", "loopI"), "structures+IC": ("bubble", "chz_", "erosita", "loopI", "galprop_ics"),
              "structures+IC+gas": ("bubble", "chz_", "erosita", "loopI", "galprop_ics", "galprop_gas")}
FREEDOM_MODELS = [M(SL), M(SO), M(G21), M(SL, bub="chz_full"), M(SO, bub="chz_full"), M(G21, bub="chz_full")]
_W: dict = {}


def _init():
    import erosita_flex_ns as EF
    CB._init(CELL); EF._init()
    lib = CB._W["lib"]; keep = lib["keep"]
    _W["lib"] = lib; _W["flex"] = EF._W["models"]["bright_flex"]
    z = np.load(fine.cache_dir(CELL) / "halo_quadrants.npz")
    _W["quads"] = {d: [z[f"{d}__{q}"] for q in QN[d]] for d in QN}
    L, B = cell_centers(cell_deg=CELL)
    std = [(L < 0) & (B > 0), (L < 0) & (B < 0), (L >= 0) & (B > 0), (L >= 0) & (B < 0)]
    rot = [B > np.abs(L), B < -np.abs(L), (L >= 0) & (L >= np.abs(B)), (L < 0) & (L <= -np.abs(B))]
    octs = [s & r for s in std for r in rot if (s & r & keep).any()]
    _W["parts"] = {"std": std, "rot": rot, "oct": octs}


def stack(counts, model, split=None):
    row, bub, ero, loop = model
    lib = _W["lib"]; keep = lib["keep"]
    st = CB.stack_for(counts, row, bub)
    T = st["templates"]
    if ero == "flex":
        T.pop("erosita_unif_N"); T.pop("erosita_unif_S"); T.update(_W["flex"])
    if loop == "shells":
        T.pop("loopI_haslam_raw"); T["loopI_shell1"] = lib["templates"]["loopI_shell1"]; T["loopI_shell2"] = lib["templates"]["loopI_shell2"]
    if split:
        prefixes, part = split
        for n in [n for n in T if n.startswith(prefixes)]:
            t = T.pop(n)
            for i, m in enumerate(_W["parts"][part]):
                piece = t * m[None]
                if np.abs(piece[:, keep]).sum() > 0:
                    T[f"{n}@{part}{i}"] = piece
    return st


def regional(counts, model, split=None):
    """Per bin (5.6-130 GeV): -2lnL common, Delta for four standard and four rotated amplitudes; the
    regional halo counts and the common halo counts."""
    lib = _W["lib"]; keep, J = lib["keep"], lib["J"]
    st = stack(counts, model, split)
    sr, Jr = restrict_stack(st, keep, J); names = sorted(sr["templates"])
    out = {"std": [], "rot": [], "common_counts": [], "std_counts": [], "rot_counts": [], "n_bg": len(names)}
    for k in RESP:
        T = np.stack([sr["templates"][n][k] for n in names]); n = sr["counts"][k]
        T = T[np.abs(T).reshape(len(names), -1).sum(1) > 0]
        v1, a1 = joint(T, n, [Jr[k]])
        out["common_counts"].append(float(a1[0] * Jr[k][keep].sum()))
        for d in ("std", "rot"):
            q = [x[k] * keep for x in _W["quads"][d]]
            v4, a4 = joint(T, n, q)
            out[d].append(float(v1 - v4)); out[f"{d}_counts"].append([float(a * x.sum()) for a, x in zip(a4, q)])
    out["Q6_std"] = float(sum(out["std"])); out["Q6_rot"] = float(sum(out["rot"]))
    return out


def truth(model, split=None):
    """Expected counts of `model` + a common signed NFW halo, fitted to the data per bin."""
    lib = _W["lib"]; keep, J = lib["keep"], lib["J"]
    st = stack(lib["counts"], model, split)
    sr, Jr = restrict_stack(st, keep, J); names = sorted(sr["templates"])
    mu = np.zeros_like(lib["counts"], dtype=float); halo = []
    for k in range(9):
        T = np.stack([sr["templates"][n][k] for n in names]); n = sr["counts"][k]
        ok = np.abs(T).reshape(len(names), -1).sum(1) > 0
        v, a, x = joint_full(T[ok], n, Jr[k])
        mu[k] = np.tensordot(x, T[ok], axes=(0, 0)) + a * Jr[k]
        halo.append(float(a * Jr[k][keep].sum()))
    return mu, halo


def joint_full(T, n, sig):
    """`joint` with one signal, returning the background normalizations as well."""
    from scipy.optimize import minimize
    from totani import likelihood as LK
    m = T.shape[0]; sb = np.maximum(np.abs(T).reshape(m, -1).sum(1), 1e-300); ss = max(np.abs(sig).sum(), 1e-300)
    Tb = (T / sb[:, None, None]).reshape(m, -1); Ts = (sig / ss).reshape(-1); nf = n.reshape(-1)

    def obj(x):
        mu = x[:m] @ Tb + x[m] * Ts; v, d = LK._poisson_val_grad_mu(mu, nf)
        return v, np.concatenate([Tb @ d, [Ts @ d]])
    x0 = np.concatenate([np.full(m, nf.sum() / (m + 1)), [0.0]])
    opt = dict(jac=True, method="L-BFGS-B", bounds=[(0, 1e14)] * m + [(-1e14, 1e14)], options={"maxiter": 8000, "ftol": 1e-15, "gtol": 1e-8})
    r = minimize(obj, x0, **opt)
    for _ in range(6):
        if r.status == 0:
            break
        r = minimize(obj, r.x, **opt)
    return float(r.fun), r.x[m] / ss, r.x[:m] / sb


def task(t):
    kind = t[0]; lib = _W["lib"]; keep = lib["keep"]
    if kind == "truth":
        _, key, model, split = t
        mu, halo = truth(model, split)
        return {"kind": kind, "key": key, "mu": mu, "halo": halo}
    if kind == "data":
        _, model, split = t
        return {"kind": kind, "model": model, "split": split, **regional(lib["counts"], model, split)}
    _, i, key, mu, model, split, seed = t
    rng = np.random.default_rng([41, i, 20261121, seed])
    counts = lib["counts"].astype(float); counts[:, keep] = rng.poisson(np.clip(mu[:, keep], 0, None))
    r = regional(counts, model, split)
    return {"kind": kind, "sim": i, "key": key, "Q6_std": r["Q6_std"], "Q6_rot": r["Q6_rot"],
            "rot20": r["rot_counts"][RESP.index(K20)], "std20": r["std_counts"][RESP.index(K20)],
            "common20": r["common_counts"][RESP.index(K20)]}


def name(model):
    row, bub, ero, loop = model
    return f"{row[0]} {row[1]} / {bub} / {ero} / {loop}"


def run(pool, tasks, label):
    t0 = time.time(); res = []
    for k, r in enumerate(pool.imap_unordered(task, tasks, chunksize=1), 1):
        res.append(r)
        if k % 25 == 0 or k == len(tasks):
            print(f"{label} [{k}/{len(tasks)}] ({time.time() - t0:.0f} s)", flush=True)
    return res


def main() -> int:
    ap = argparse.ArgumentParser(); ap.add_argument("mode", choices=("mismatch", "freedom", "freedom_null"))
    ap.add_argument("--skies", type=int, default=50); ap.add_argument("--workers", type=int, default=6)
    a = ap.parse_args()
    for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        assert os.environ.get(v) == "1", f"set {v}=1 (shared machine)"
    out = ROOT / "results" / "fits" / f"referee_{a.mode}_cells{CELL:g}{fine.tag()}_{DATE}.json"
    with Pool(a.workers, initializer=_init) as pool:
        if a.mode == "mismatch":
            truths = list(dict.fromkeys(p[0] for p in PAIRS)); fits = list(dict.fromkeys(p[1] for p in PAIRS))
            tr = {r["key"]: r for r in run(pool, [("truth", i, m, None) for i, m in enumerate(truths)], "truth")}
            data = run(pool, [("data", m, None) for m in fits], "data")
            sims = run(pool, [("sim", i, j, tr[truths.index(pt)]["mu"], pf, None, j) for j, (pt, pf) in enumerate(PAIRS) for i in range(a.skies)], "sims")
            payload = {"pairs": [{"true": name(pt), "fit": name(pf), "true_halo_counts": tr[truths.index(pt)]["halo"],
                                  "sims": sorted([s for s in sims if s["key"] == j], key=lambda s: s["sim"])} for j, (pt, pf) in enumerate(PAIRS)],
                       "data": [{"fit": name(d["model"]), **{k: v for k, v in d.items() if k not in ("kind", "model", "split")}} for d in data]}
        elif a.mode == "freedom":
            tasks = [("data", m, None) for m in FREEDOM_MODELS]
            tasks += [("data", m, (pre, part)) for m in FREEDOM_MODELS for pre in SPLIT_SETS.values() for part in ("std", "rot", "oct")]
            data = run(pool, tasks, "freedom")
            inv = {v: k for k, v in SPLIT_SETS.items()}
            payload = {"data": [{"fit": name(d["model"]), "split": None if d["split"] is None else [inv[tuple(d["split"][0])], d["split"][1]],
                                 **{k: v for k, v in d.items() if k not in ("kind", "model", "split")}} for d in data]}
        else:
            cases = [(m, (SPLIT_SETS[s], "oct"), s) for m in (M(SL), M(SO), M(SO, bub="chz_full")) for s in ("structures", "structures+IC+gas")]
            tr = {r["key"]: r for r in run(pool, [("truth", i, m, sp) for i, (m, sp, _) in enumerate(cases)], "truth")}
            sims = run(pool, [("sim", i, j, tr[j]["mu"], m, sp, 100 + j) for j, (m, sp, _) in enumerate(cases) for i in range(a.skies)], "sims")
            payload = {"cases": [{"fit": name(m), "split": [s, "oct"], "true_halo_counts": tr[j]["halo"],
                                  "sims": sorted([x for x in sims if x["key"] == j], key=lambda x: x["sim"])} for j, (m, sp, s) in enumerate(cases)]}
    out.write_text(json.dumps({"date": DATE, "cell_deg": CELL, "tag": fine.tag(), "skies": a.skies, "bins": RESP, **payload}, default=float))
    print("wrote", out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
