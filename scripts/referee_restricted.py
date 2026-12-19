#!/usr/bin/env python
"""Fits with less spectral freedom for the GALPROP components.

    FINE_TAG=psfuc python scripts/referee_restricted.py data    --workers 6
    FINE_TAG=psfuc python scripts/referee_restricted.py inject  --skies 30  --workers 6
    FINE_TAG=psfuc python scripts/referee_restricted.py null    --skies 500 --workers 6
    FINE_TAG=psfuc python scripts/referee_restricted.py regnull --skies 200 --workers 6
    (thread caps set to 1; add --nofold to leave the energy dispersion out of the GALPROP spectra)

The five GALPROP rows of Table I (the A2020 row is left out: its gas maps are column densities
with no predicted spectrum) x four bubbles descriptions, 2-deg response-folded cells. Three
treatments of the GALPROP gas and inverse Compton templates, every other component (bubbles,
eROSITA, Loop I, isotropic, sources, solar IC, NFW) free per bin as in the paper:

    free   an independent normalization in every bin (the paper)
    norm   one normalization per GALPROP template, the same in all bins
    plaw   each GALPROP template times a (E / 10 GeV)^delta, a and delta free

and for the five-ring rows three more: `norm_tied` and `plaw_tied` (the five gas rings summed, the
three inverse Compton components summed, i.e. held at their GALPROP ratios) and `plaw_common`
(eight normalizations, one index change for gas and one for inverse Compton). The GALPROP spectra
are folded through the energy dispersion (totani.edisp); the bins are coupled, so each fit is one
likelihood over the range: 5.6-130 GeV (`resp`, the paper's range, primary) or all nine bins (`all`).

data     per configuration, treatment and range: H0 (no NFW), H1 (signed NFW per bin), H1+ (NFW
         >= 0 per bin; Q+ = -2lnL(H0) - (-2lnL(H1+))), and four regional NFW amplitudes per bin in
         the standard quadrants and the rotated wedges (Q6 = -2lnL(common) - (-2lnL(regional)),
         regional pieces in the 5.6-130 GeV bins). GALPROP parameters with Fisher uncertainties.
inject   skies from the H0 fit of a treatment plus f x the fitted NFW spectrum (f = 0, 1, 2),
         refitted with the same treatment: recovered NFW counts and GALPROP parameters.
null     skies from the H0 fit, refitted: the null distribution of Q+ under each treatment.
regnull  skies from the H1 fit (a common halo), refitted: the null distributions of Q6.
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
from totani import coupled as CP, fine, stats  # noqa: E402

DATE = "2026-12-02"
CELL = 2.0
E = OC.E
RANGES = {"resp": OC.RESP_BINS, "all": list(range(9))}
K20 = 5
ROWS = [r for r in OC.ROWS if r[0] != "a2020"]
CONFIGS = ("structured", "flat", "construction", "chz_full")
QN = {"std": ["WN", "WS", "EN", "ES"], "rot": ["N", "S", "E", "W"]}
SIM_ROWS = [("SL_Z6_R30_T150_C2", "gas1_ics1"), ("SO_Z6_R30_T150_C5", "gas1_ics1"), ("G21_SA0_R12", "gas1_ics1")]
SIM_CONFIGS = ("flat", "chz_full")
SIM_TREATMENTS = ("free", "norm", "plaw")
ALL_TREATMENTS = SIM_TREATMENTS + ("norm_tied", "plaw_common", "plaw_tied")   # index seeds the skies
FIVE_ROWS = [r for r in ROWS if r[1] == "gas5_ics3"]
FIVE_TREATMENTS = ("free", "norm_tied", "plaw_common")
_W: dict = {"setup": {}}


def treatments(row):
    return ("free", "norm", "plaw") + (("norm_tied", "plaw_common", "plaw_tied") if row[1] == "gas5_ics3" else ())


def _init(fold):
    CB._init(CELL)
    _W["fold"] = fold
    z = np.load(fine.cache_dir(CELL) / "halo_quadrants.npz")
    _W["quads"] = {d: [z[f"{d}__{q}"] for q in QN[d]] for d in QN}


def setup(row, config):
    """Flattened arrays on the fitted cells for one configuration, cached per worker."""
    key = (row, config)
    if key not in _W["setup"]:
        lib = CB._W["lib"]; keep, J = lib["keep"], lib["J"]
        st = (OC if config in OC.CONFIGS else CB).stack_for(lib["counts"], row, config)["templates"]
        names = sorted(st); gl = [n for n in names if n.startswith("galprop_")]; fr = [n for n in names if n not in gl]
        iso = lib["templates"]["isotropic"][:, keep].sum(1)
        G = np.stack([st[n][:, keep] for n in gl])
        gas = [i for i, n in enumerate(gl) if "gas" in n]; ics = [i for i, n in enumerate(gl) if "ics" in n]
        Gt = np.stack([G[gas].sum(0), G[ics].sum(0)])
        tab = lambda g: CP.ScaleTable(CP.region_spectrum(g.sum(1), iso, E * 1e3), fold=_W["fold"])
        _W["setup"][key] = {
            "free_names": fr, "glob_names": gl, "F": np.stack([st[n][:, keep] for n in fr]), "G": G, "Gt": Gt,
            "tab": [tab(g) for g in G], "tab_t": [tab(g) for g in Gt], "n": lib["counts"][:, keep].astype(float),
            "J": J[:, keep], "gas": gas, "ics": ics,
            "quads": {d: np.stack([q[:, keep] for q in _W["quads"][d]]) for d in QN}}
    return _W["setup"][key]


def build(s, treatment, bins, signals=None, signed=True, counts=None):
    """A `Coupled` for one treatment. `signals`: None, "common", "std" or "rot"."""
    n = (s["n"] if counts is None else counts)[bins]
    if signals is None:
        sig = None
    else:
        sig = [s["J"][k][None] if (signals == "common" or k not in OC.RESP_BINS) else s["quads"][signals][:, k] for k in bins]
    F = s["F"][:, bins]
    if treatment == "free":
        return CP.Coupled(np.concatenate([F, s["G"][:, bins]]), n, np.zeros((0, len(bins), n.shape[1])), [], signals=sig, signed=signed)
    tied = treatment.endswith("_tied")
    G = (s["Gt"] if tied else s["G"])[:, bins]; tabs = [t.select(bins) for t in (s["tab_t"] if tied else s["tab"])]
    if treatment.startswith("norm"):
        tilt = None
    elif treatment == "plaw_common":
        tilt = [0 if i in s["gas"] else 1 for i in range(G.shape[0])]
    else:
        tilt = list(range(G.shape[0]))
    return CP.Coupled(F, n, G, tabs, tilt=tilt, signals=sig, signed=signed)


def solve(s, treatment, bins, signals=None, signed=True, counts=None, starts=None):
    """Best of the nested fits from `starts` (default: the prediction; for power laws also the
    indices displaced by +-0.3), polished."""
    best = None
    c0 = build(s, treatment, bins, signals, signed, counts)
    if starts is None:
        base = np.concatenate([np.ones(c0.ng), np.zeros(c0.nt)])
        starts = [base] + ([base + np.concatenate([np.zeros(c0.ng), np.full(c0.nt, d)]) for d in (0.3, -0.3)] if c0.nt else [])
    for p0 in starts:
        c = build(s, treatment, bins, signals, signed, counts)
        c.fit(p0)
        if best is None or c.v < best.v - 1e-7:
            best = c
    best.gain = best.polish()
    return best


def labels(s, treatment):
    if treatment == "free":
        return [], []
    gl = ["gas", "ics"] if treatment.endswith("_tied") else [n.replace("galprop_", "") for n in s["glob_names"]]
    if treatment.startswith("norm"):
        return gl, []
    return gl, (["gas", "ics"] if treatment == "plaw_common" else gl)


def summary(c, s, bins, signals):
    """Numbers kept from one fit."""
    out = {"v": c.v, "vk": c.vk.tolist(), "p": c.p.tolist(), "gain": c.gain, "fail": c.fail, "nfev": c.nfev}
    if c.ng:
        a, cc, _ = c.scales(c.p); lo, hi = np.array(c.bounds()).T
        out["scale"] = (a[:, None] * cc).tolist()                       # multiplier on each GALPROP template per bin
        out["at_bound"] = ((c.p <= lo + 1e-6) | (c.p >= hi - 1e-6)).tolist()
    if signals:
        amp = c.signal_amplitudes()
        tsum = [s["J"][k].sum() if (signals == "common" or k not in OC.RESP_BINS) else s["quads"][signals][:, k].sum(1) for k in bins]
        out["counts"] = [np.atleast_1d(a * t).tolist() for a, t in zip(amp, tsum)]
    return out


def evaluate(row, config):
    s = setup(row, config); res = []
    for rname, bins in RANGES.items():
        ref = None
        for tr in treatments(row):
            h0 = solve(s, tr, bins)
            h1 = solve(s, tr, bins, "common", starts=[h0.p] if h0.ng else None)
            hp = solve(s, tr, bins, "common", signed=False, starts=[h1.p] if h1.ng else None)
            rec = {"row": list(row), "config": config, "range": rname, "treatment": tr, "bins": bins,
                   "glob": labels(s, tr)[0], "tilts": labels(s, tr)[1],
                   "H0": summary(h0, s, bins, None), "H1": summary(h1, s, bins, "common"), "H1p": summary(hp, s, bins, "common")}
            C, lab = h1.covariance(); sd = np.sqrt(np.diag(C)); nP = h1.ng + h1.nt
            roi = s["J"][bins].sum(1)
            rec["H1"]["p_sigma"] = sd[:nP].tolist(); rec["H1"]["counts_sigma"] = (sd[nP:] * roi).tolist()
            j20 = nP + bins.index(K20)
            with np.errstate(invalid="ignore", divide="ignore"):
                rec["H1"]["corr_nfw20"] = (C[j20, :nP] / (sd[j20] * sd[:nP])).tolist()
            for d in QN:
                hr = solve(s, tr, bins, d, starts=[h1.p] if h1.ng else None)
                rec[d] = summary(hr, s, bins, d); rec[f"Q6_{d}"] = h1.v - hr.v
            rec["TS_signed"] = h0.v - h1.v; rec["Q_plus"] = h0.v - hp.v
            lp = stats.log_p_mixture(rec["Q_plus"], len(bins))
            rec["Z_mixture"] = stats.z_2018(lp) if rec["Q_plus"] > 0 else 0.0
            if tr == "free":
                ref = rec
            rec["dV_H0_vs_free"] = rec["H0"]["v"] - ref["H0"]["v"]; rec["dV_H1_vs_free"] = rec["H1"]["v"] - ref["H1"]["v"]
            rec["n_glob"] = h1.ng + h1.nt
            rec["n_removed"] = (len(s["glob_names"]) * len(bins)) - rec["n_glob"] if tr != "free" else 0
            res.append(rec)
    return res


# ---- simulations ------------------------------------------------------------------------

def truth(row, config, tr, hyp):
    """Expected counts (5.6-130 GeV) of the data's fit under a treatment: H0, or H1 (common halo);
    with the NFW counts model per bin of H1 and the global parameters."""
    key = ("truth", row, config, tr)
    if key not in _W:
        s = setup(row, config); bins = RANGES["resp"]
        h0 = solve(s, tr, bins); h1 = solve(s, tr, bins, "common", starts=[h0.p] if h0.ng else None)
        amp = np.array([a[0] for a in h1.signal_amplitudes()])
        _W[key] = {"H0": h0.model(), "H1": h1.model(), "nfw": amp[:, None] * s["J"][bins], "p0": h0.p, "p1": h1.p}
    return _W[key]


def sim(t):
    kind, row, config, tr, i, f = t
    s = setup(row, config); bins = RANGES["resp"]; T = truth(row, config, tr, None)
    rng = np.random.default_rng([20261202, {"inject": 1, "null": 2, "regnull": 3}[kind], ROWS.index(row), CONFIGS.index(config),
                                 ALL_TREATMENTS.index(tr), int(round(10 * f)), i + 1])
    counts = np.zeros_like(s["n"])
    out = {"kind": kind, "row": list(row), "config": config, "treatment": tr, "sim": i, "f": f}
    if kind == "inject":
        mu = np.clip(T["H0"] + f * T["nfw"], 0, None)
        counts[bins] = mu if i < 0 else rng.poisson(mu)               # i = -1: the expectation itself (no noise)
        h1 = solve(s, tr, bins, "common", counts=counts, starts=[T["p0"]] if len(T["p0"]) else None)
        out["rec"] = [a[0] * s["J"][k].sum() for a, k in zip(h1.signal_amplitudes(), bins)]
        out["inj"] = (f * T["nfw"].sum(1)).tolist(); out["p"] = h1.p.tolist(); out["p_true"] = T["p0"].tolist()
    elif kind == "null":
        counts[bins] = rng.poisson(np.clip(T["H0"], 0, None))
        st = [T["p0"]] if len(T["p0"]) else None
        h0 = solve(s, tr, bins, counts=counts, starts=st)
        hp = solve(s, tr, bins, "common", signed=False, counts=counts, starts=[h0.p] if h0.ng else None)
        out["Q_plus"] = h0.v - hp.v
    else:
        counts[bins] = rng.poisson(np.clip(T["H1"], 0, None))
        st = [T["p1"]] if len(T["p1"]) else None
        h1 = solve(s, tr, bins, "common", counts=counts, starts=st)
        for d in QN:
            out[f"Q6_{d}"] = h1.v - solve(s, tr, bins, d, counts=counts, starts=[h1.p] if h1.ng else None).v
    return out


def task(t):
    return evaluate(*t[1:]) if t[0] == "data" else sim(t)


def main() -> int:
    ap = argparse.ArgumentParser(); ap.add_argument("mode", choices=("data", "inject", "null", "regnull"))
    ap.add_argument("--skies", type=int, default=30); ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--nofold", action="store_true")
    ap.add_argument("--five", action="store_true", help="simulations for the five-ring models and their tied treatments")
    a = ap.parse_args()
    for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        assert os.environ.get(v) == "1", f"set {v}=1 (shared machine)"
    if a.mode == "data":
        tasks = [("data", r, c) for r in ROWS for c in CONFIGS]
    else:
        cases = [(r, c, tr) for r in (FIVE_ROWS if a.five else SIM_ROWS) for c in SIM_CONFIGS
                 for tr in (FIVE_TREATMENTS if a.five else SIM_TREATMENTS)]
        if a.mode == "inject":
            tasks = [("inject", r, c, tr, i, f) for r, c, tr in cases for f in (0.0, 1.0, 2.0) for i in range(-1, a.skies)]
        else:
            tasks = [(a.mode, r, c, tr, i, 0.0) for r, c, tr in cases for i in range(a.skies)]
    t0 = time.time(); res = []
    with Pool(a.workers, initializer=_init, initargs=(not a.nofold,)) as pool:
        for k, x in enumerate(pool.imap_unordered(task, tasks, chunksize=1 if a.mode == "data" else 8), 1):
            res.extend(x) if a.mode == "data" else res.append(x)
            if a.mode == "data" or k % 200 == 0 or k == len(tasks):
                print(f"[{k}/{len(tasks)}] ({time.time() - t0:.0f} s)", flush=True)
    out = ROOT / "results" / "fits" / f"referee_restricted_{a.mode}{'_five' if a.five else ''}{'_nofold' if a.nofold else ''}_cells{CELL:g}{fine.tag()}_{DATE}.json"
    out.write_text(json.dumps({"date": DATE, "cell_deg": CELL, "tag": fine.tag(), "fold": not a.nofold, "E_gev": E.tolist(),
                               "pivot_gev": CP.E0_GEV, "delta_max": CP.DELTA_MAX, "skies": a.skies, "results": res}, default=float))
    print("wrote", out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
