#!/usr/bin/env python
"""Null distribution of Q+ for the fits with shared GALPROP spectral parameters (2026-12-05).

Reads the no-halo simulations of scripts/referee_restricted.py (`null` for the single-gas models,
`null --five` for the five-ring models and their tied treatments; 500 skies per case, 5.6-130 GeV,
K = 6) and compares them with the binomial chi-square mixture used for the quoted significances.
For each case: the fraction of skies above the mixture's thresholds, the mean of Q+ (mixture: K/2),
and the significance of the data when Q+ is divided by mean/(K/2) where that exceeds one. The
rescaling is an estimate: it matches the simulated tail down to 1% and is extrapolated beyond.

Writes results/referee_restricted_calibration_2026-12-05.md.
"""
from __future__ import annotations

import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from totani import stats  # noqa: E402

K = 6
THR = (2.27, 6.67, 12.27)               # mixture thresholds for tail probabilities 0.5, 0.1, 0.01
FITS = ROOT / "results" / "fits"
ROWLAB = {("SL_Z6_R30_T150_C2", "gas1_ics1"): "Totani, 1-gas", ("SO_Z6_R30_T150_C5", "gas1_ics1"): "best, 1-gas",
          ("G21_SA0_R12", "gas1_ics1"): "Galp21, 1-gas", ("SL_Z6_R30_T150_C2", "gas5_ics3"): "Totani, 5-ring"}
CFGLAB = {"flat": "flat", "chz_full": "substructured"}
TRLAB = {"free": "free per bin", "norm": "one normalization", "plaw": "normalization + index",
         "norm_tied": "one normalization, tied", "plaw_common": "normalizations + common index"}


def z(q):
    return stats.z_2018(stats.log_p_mixture(q, K))


def main() -> int:
    data = json.loads((FITS / "referee_restricted_data_cells2_psfuc_2026-12-02.json").read_text())["results"]
    dq = {(tuple(d["row"]), d["config"], d["treatment"]): d["Q_plus"] for d in data if d["range"] == "resp"}
    lines = ["# Null distribution of Q⁺ with shared spectral parameters (2026-12-05)", "",
             "`scripts/referee_restricted_calibration.py`; simulations by `scripts/referee_restricted.py null` "
             "(single-gas) and `null --five` (five-ring). 500 no-halo skies per case, drawn from the fit without NFW "
             "under each treatment and refitted with the same treatment; 5.6–130 GeV, six bins, 2° cells. "
             f"Mixture thresholds for tail probabilities 0.5, 0.1, 0.01: Q⁺ = {THR[0]}, {THR[1]}, {THR[2]}; "
             "mixture mean 3.00. 'Scale' is mean Q⁺ / 3. 'After rescaling' divides each simulated Q⁺ by the scale. "
             "'Z rescaled' applies the same division to the data where the scale exceeds one; it is an estimate "
             "extrapolated from the simulated range.", "",
             "| diffuse model | bubbles | treatment | P(> 0.5) | P(> 0.1) | P(> 0.01) | mean Q⁺ | scale | after rescaling: "
             "P(> 0.1), P(> 0.01) | data Q⁺ | Z mixture | Z rescaled |", "|" + "---|" * 12]
    summ = defaultdict(list)
    for name in ("null", "null_five"):
        res = json.loads((FITS / f"referee_restricted_{name}_cells2_psfuc_2026-12-02.json").read_text())["results"]
        g = defaultdict(list)
        for r in res:
            g[(tuple(r["row"]), r["config"], r["treatment"])].append(r["Q_plus"])
        for k, v in g.items():
            v = np.array(v); s = v.mean() / (K / 2); q = dq[k]; z0 = z(q); z1 = z(q / s) if s > 1 else z0
            lab = ROWLAB.get(k[0], "best, 5-ring")
            lines.append(f"| {lab} | {CFGLAB[k[1]]} | {TRLAB[k[2]]} | " + " | ".join(f"{(v > t).mean():.3f}" for t in THR)
                         + f" | {v.mean():.2f} | {s:.2f} | {(v / s > THR[1]).mean():.3f}, {(v / s > THR[2]).mean():.3f} | "
                         f"{q:,.1f} | {z0:.1f} | {z1:.1f} |")
            summ["free" if k[2] == "free" else "shared"].append((s, v.mean(), (v > THR[1]).mean(), (v > THR[2]).mean(), z1 / z0 - 1,
                                                                 (v / s > THR[1]).mean(), (v / s > THR[2]).mean()))
    lines += ["", "## Summary", "", "| treatments | cases | mean Q⁺ | P(> 0.1 threshold) | P(> 0.01 threshold) | change in Z after rescaling "
              "| rescaled skies above the 0.1, 0.01 thresholds |", "|---|---|---|---|---|---|---|"]
    for n in ("free", "shared"):
        a = np.array(summ[n])
        lines.append(f"| {'free per bin' if n == 'free' else 'shared parameters'} | {len(a)} | {a[:, 1].min():.2f}–{a[:, 1].max():.2f} | "
                     f"{a[:, 2].min():.3f}–{a[:, 2].max():.3f} | {a[:, 3].min():.3f}–{a[:, 3].max():.3f} | "
                     f"{100 * a[:, 4].min():.0f}% to {100 * a[:, 4].max():.0f}% | {a[:, 5].min():.3f}–{a[:, 5].max():.3f}, "
                     f"{a[:, 6].min():.3f}–{a[:, 6].max():.3f} |")
    out = ROOT / "results" / "referee_restricted_calibration_2026-12-05.md"
    out.write_text("\n".join(lines) + "\n"); print("\n".join(lines[-4:])); print("wrote", out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
