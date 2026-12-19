#!/usr/bin/env python
"""The mismatched-foreground figure, in the manuscript style, from scripts/referee_mismatch.py.

    python scripts/referee_mismatch_figure.py

Reads results/fits/referee_mismatch_cells2_psfuc_2026-11-21.json and writes
results/referee_mismatch_paper.pdf: for skies with an exactly spherical NFW halo, drawn from
eleven true foreground models and all fitted with one model (best single-gas diffuse model, flat
bubbles, uniform eROSITA lobes, Haslam Loop I), the regional statistic Q6 in the standard
quadrants and the rotated wedges. Points: the skies (vertical jitter only). Bar and tick: the
16-84% range and the median. Vertical line: the data fitted with the same model.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from totani.paper_figures.rendering import STYLE, TEXT_WIDTH_INCHES  # noqa: E402

SRC = ROOT / "results" / "fits" / "referee_mismatch_cells2_psfuc_2026-11-21.json"
LABELS = ["same as fitted", "Totani's diffuse model", "Galp21 diffuse", "A2020 diffuse", "Totani's five-ring", "second five-ring",
          "structured bubbles", "substructured bubbles", "twelve-piece eROSITA", "Loop I shells", "all four changed"]
POINT, BAR, DATA = "0.55", "#0072b2", "#b22222"


def main() -> int:
    d = json.loads(SRC.read_text())
    fit = d["pairs"][0]["fit"]
    pairs = [p for p in d["pairs"] if p["fit"] == fit][:len(LABELS)]
    assert len(pairs) == len(LABELS) and pairs[0]["true"] == fit
    data = next(x for x in d["data"] if x["fit"] == fit)
    plt.rcParams.update(STYLE)
    w = TEXT_WIDTH_INCHES
    fig, axs = plt.subplots(1, 2, figsize=(w, w * 0.50), sharey=True)
    rng = np.random.default_rng(3)
    for ax, key, title in zip(axs, ("Q6_std", "Q6_rot"), ("Standard quadrants", "Rotated wedges")):
        for i, p in enumerate(pairs):
            q = np.array([s[key] for s in p["sims"]]); lo, med, hi = np.percentile(q, [16, 50, 84])
            ax.plot(q, i + rng.uniform(-0.28, 0.28, q.size), ".", ms=2.2, color=POINT, rasterized=True, zorder=1)
            ax.plot([lo, hi], [i, i], color=BAR, lw=3, solid_capstyle="butt", zorder=2)
            ax.plot([med, med], [i - 0.3, i + 0.3], color=BAR, lw=1.6, zorder=3)
        ax.axvline(data[key], color=DATA, lw=1.4, zorder=0)
        ax.text(data[key] + 4, -0.35, "data", color=DATA, va="center", ha="left")
        ax.set_xlim(0, 225); ax.set_ylim(len(pairs) - 0.4, -0.9); ax.set_title(title, pad=4)
        ax.set_xlabel("$Q_6$"); ax.tick_params(axis="y", which="both", length=0)
    axs[0].set_yticks(range(len(LABELS))); axs[0].set_yticklabels(LABELS)
    fig.subplots_adjust(left=0.235, right=0.985, top=0.93, bottom=0.115, wspace=0.06)
    out = ROOT / "results" / "referee_mismatch_paper.pdf"
    fig.savefig(out, dpi=300); print("wrote", out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
