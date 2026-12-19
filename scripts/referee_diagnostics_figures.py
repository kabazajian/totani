#!/usr/bin/env python
"""Figures and tables from scripts/referee_diagnostics.py (component
diagnostics).

    python scripts/referee_diagnostics_figures.py            # tables and working figures
    python scripts/referee_diagnostics_figures.py --paper    # the figures in the manuscript style

`--paper` draws with LaTeX in Computer Modern (totani.paper_figures.rendering.STYLE), every label
at 10 pt or more at the printed width, to results/referee_<name>_paper.pdf; the tables and the
working figures are left as they are.

Reads results/fits/referee_diagnostics_cells2_psfuc_<DATE>.json. Intensities are
region means: counts / (sum of the isotropic template) is the mean dN/dE in
MeV^-1 cm^-2 s^-1 sr^-1 (flat in-bin weighting), plotted as E^2 dN/dE at the
geometric bin center.

Published spectra: Ackermann et al. 2014 (ApJ 793, 64; arXiv:1407.7905) Table 2,
bubbles at |b| > 10 deg; Su, Slatyer & Finkbeiner 2010 (ApJ 724, 1044;
arXiv:1005.5480) Tables 3 and 4, "whole bubble" coefficients of fits at
|b| > 30 deg. Both transcribed from the arXiv PDFs with pdftotext on 2026-11-18.
The LAT isotropic spectrum is iso_P8R3_ULTRACLEAN_V3_v1.txt from fermitools 2.5.3.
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
DATE = "2026-11-18"
SRC = ROOT / "results" / "fits" / f"referee_diagnostics_cells2_psfuc_{DATE}.json"
ISO = Path("/opt/homebrew/Caskroom/miniforge/base/envs/fermi-2.5.3/share/fermitools/refdata/fermi/galdiffuse/iso_P8R3_ULTRACLEAN_V3_v1.txt")
RESP = [3, 4, 5, 6, 7, 8]

ROWLAB = {("SL_Z6_R30_T150_C2", "gas1_ics1"): "Totani, 1-gas", ("SL_Z6_R30_T150_C2", "gas5_ics3"): "Totani, 5-ring",
          ("SO_Z6_R30_T150_C5", "gas1_ics1"): "best, 1-gas", ("SS_Z10_R30_T150_C5", "gas5_ics3"): "best, 5-ring",
          ("a2020", "-"): "A2020", ("G21_SA0_R12", "gas1_ics1"): "Galp21, 1-gas"}
CFGLAB = {"structured": "structured", "flat": "flat", "construction": "residual-derived", "chz_full": "substructured"}
CFGCOL = {"structured": "#c0392b", "flat": "#e08a00", "construction": "#2a6fb0", "chz_full": "#3a8f4b"}

# Ackermann et al. 2014, Table 2: E, Emin, Emax, E2F, E2Fmin, E2Fmax, E2dFstat  [1e-7 GeV cm^-2 s^-1 sr^-1]
ACK14 = np.array([
    [0.12, 0.10, 0.14, 1.85, 0.83, 3.61, 0.11], [0.17, 0.14, 0.20, 2.57, 1.37, 4.44, 0.15], [0.24, 0.20, 0.28, 2.91, 1.70, 5.35, 0.13],
    [0.34, 0.28, 0.40, 3.51, 2.27, 6.11, 0.13], [0.48, 0.40, 0.57, 3.85, 2.51, 6.29, 0.14], [0.67, 0.57, 0.80, 4.35, 2.67, 6.69, 0.15],
    [0.95, 0.80, 1.13, 4.26, 2.90, 6.47, 0.16], [1.35, 1.13, 1.60, 4.53, 3.99, 7.49, 0.17], [1.90, 1.60, 2.26, 4.91, 4.52, 7.80, 0.18],
    [2.69, 2.26, 3.20, 5.40, 4.98, 7.88, 0.20], [3.81, 3.20, 4.53, 4.83, 4.48, 7.73, 0.20], [5.38, 4.53, 6.40, 4.96, 4.58, 7.56, 0.23],
    [7.61, 6.40, 9.05, 6.05, 5.42, 8.01, 0.26], [10.76, 9.05, 12.80, 6.04, 5.42, 7.91, 0.28], [15.22, 12.80, 18.10, 5.58, 4.73, 7.17, 0.31],
    [21.53, 18.10, 25.60, 5.52, 4.23, 6.82, 0.35], [30.44, 25.60, 36.20, 4.47, 3.80, 5.71, 0.37], [43.05, 36.20, 51.20, 4.84, 3.73, 5.80, 0.42],
    [60.89, 51.20, 72.41, 4.45, 3.76, 5.41, 0.46], [86.11, 72.41, 102.40, 3.49, 2.95, 4.06, 0.48], [121.77, 102.40, 144.82, 3.51, 3.07, 4.23, 0.57],
    [172.22, 144.82, 204.80, 2.07, 1.71, 2.77, 0.56], [243.55, 204.80, 289.63, 1.07, 0.88, 1.79, 0.57], [344.43, 289.63, 409.60, 1.23, 0.81, 2.06, 0.63]])
# Su et al. 2010, "whole bubble" coefficient: E [GeV], E2dN/dE and error [keV cm^-2 s^-1 sr^-1 = 1e-6 GeV ...]
SU_E = np.array([0.4, 0.7, 1.3, 2.2, 4.0, 7.1, 12.7, 22.5, 40.0, 71.1, 126.5, 225.0])
SU_T3 = np.array([[0.035, 0.033], [0.211, 0.037], [0.321, 0.044], [0.436, 0.036], [0.353, 0.043], [0.343, 0.049], [0.205, 0.055],
                  [0.263, 0.068], [0.217, 0.083], [0.251, 0.120], [0.319, 0.162], [-0.015, 0.194]])     # Table 3 (simple-disk fit, Fig. 12)
SU_T4 = np.array([[-0.026, 0.026], [0.008, 0.029], [0.258, 0.034], [0.375, 0.029], [0.428, 0.034], [0.371, 0.039], [0.269, 0.043],
                  [0.290, 0.053], [0.225, 0.066], [0.364, 0.096], [0.337, 0.127], [-0.104, 0.137]])     # Table 4 (0.5-1 GeV residual fit, Fig. 14)

plt.rcParams.update({"font.size": 10, "axes.labelsize": 10.5, "legend.fontsize": 10, "xtick.labelsize": 10, "ytick.labelsize": 10,
                     "font.family": "serif", "mathtext.fontset": "cm", "axes.linewidth": 0.7})
W = 510 / 72.27 * 0.98
PAPER = "--paper" in sys.argv
if PAPER:
    sys.path.insert(0, str(ROOT / "src"))
    from totani.paper_figures.rendering import STYLE  # noqa: E402
    plt.rcParams.update(STYLE)
    W = 510 / 72.27
DASH = "--" if PAPER else "–"


def load():
    d = json.loads(SRC.read_text())
    return d, np.array(d["E_gev"]), {(tuple(r["row"]), r["config"]): r for r in d["results"]}


def e2(counts, expo, E):
    """mean E^2 dN/dE in 1e-7 GeV cm^-2 s^-1 sr^-1 from counts and the exposure integral (MeV cm^2 s sr)."""
    return np.asarray(counts) / np.asarray(expo) * (E * 1e3) ** 2 / 1e3 * 1e7


def group(name):
    if name.startswith("galprop_gas") or name.startswith(("HI_", "H2_", "dust_")):
        return "gas"
    if name.startswith(("galprop_ics", "ics_")):
        return "ics"
    if name.startswith(("bubble_", "chz_flatE", "chz_inner", "chz_cocoons")):
        return "bubbles"
    if name.startswith(("loopI", "chz_loop")):
        return "loopI"
    if name.startswith("erosita"):
        return "erosita"
    return {"isotropic": "isotropic", "point_sources": "sources", "sun_moon_ic": "solar", "nfw": "nfw"}[name]


GCOL = {"gas": "#2a6fb0", "ics": "#c0392b", "isotropic": "#7f7f7f", "sources": "#8e5bb5", "bubbles": "#e08a00", "loopI": "#3a8f4b",
        "erosita": "#17a2a2", "nfw": "k"}
GLAB = {"gas": "gas", "ics": "inverse Compton", "isotropic": "isotropic", "sources": "catalog sources", "bubbles": r"\textit{Fermi} bubbles" if "--paper" in sys.argv else r"$Fermi$ bubbles",
        "loopI": "Loop I", "erosita": "eROSITA bubbles", "nfw": "NFW"}


def grouped(r, region, key):
    c = np.array(r["regions"][region][key]); out = {}
    for n, v in zip(r["names"], c):
        out[group(n)] = out.get(group(n), 0) + v
    return out


def fig_norms(R, E):
    """Fitted normalization relative to the GALPROP prediction."""
    rows = [k for k in ROWLAB if k[0] != "a2020"]
    fig, axs = plt.subplots(2, 3, figsize=(W, W * 0.62)); axs = axs.ravel()
    sty = {"gas": ("#2a6fb0", "o"), "ics": ("#c0392b", "s")}
    ringcol = plt.cm.viridis(np.linspace(0.05, 0.9, 5)); icscol = plt.cm.autumn(np.linspace(0.0, 0.7, 3))
    for ax, rk in zip(axs, rows):
        names = R[(rk, "flat")]["names"]
        gp = [n for n in names if n.startswith("galprop_")]
        for i, n in enumerate(gp):
            j = names.index(n)
            # the template's position differs between bubbles descriptions (one, two or three bubbles templates come first)
            vals = np.array([R[(rk, c)]["norm_H1"][R[(rk, c)]["names"].index(n)] for c in CFGLAB])          # (4 configs, 9)
            sig = np.array(R[(rk, "flat")]["sigma"])[:, j]
            if len(gp) == 2:
                col, mk = sty[group(n)]; lab = GLAB[group(n)]
            else:
                isgas = "gas" in n; k = [m for m in gp if ("gas" in m) == isgas].index(n)
                col = ringcol[k] if isgas else icscol[k]; mk = "o" if isgas else "s"
                lab = (n.replace("galprop_gas_R", "gas ").replace("-", DASH) + " kpc") if isgas else {"1": "IC, optical", "2": "IC, infrared", "3": "IC, CMB"}[n[-1]]
            if len(gp) > 2 and any(t in n for t in ("R0-1.5", "R1.5-3.5", "R10-50")):
                continue                                             # < 1% of the gas counts at |b| >= 10 deg: unconstrained (see the table)
            y = np.where(vals[1] > 1e-3, vals[1], np.nan)           # normalizations at the lower bound are listed in the table
            # five-ring inverse Compton: every component is at zero for some bubbles description in most bins, so its
            # range runs from zero to the largest value and three such bands would cover the panel; see the table
            if len(gp) == 2 or "gas" in n:
                ax.fill_between(E, vals.min(0), vals.max(0), color=col, alpha=0.2 if len(gp) == 2 else 0.3, lw=0)
            ax.errorbar(E, y, yerr=np.where(sig < y, sig, 0.999 * y), color=col, marker=mk, ms=3.5, lw=1, label=lab, capsize=0)
        ax.axhline(1, color="k", lw=0.7, ls=":"); ax.axvspan(1.16, 5.6, color="0.92", zorder=0)
        ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(1.16, 130)
        if len(gp) == 2:
            ax.set_ylim(0.1, 4); ax.set_yticks([0.2, 0.5, 1, 2]); ax.set_yticklabels(["0.2", "0.5", "1", "2"])
        else:
            ax.set_ylim(0.05, 30); ax.set_yticks([0.1, 0.3, 1, 3, 10]); ax.set_yticklabels(["0.1", "0.3", "1", "3", "10"])
        ax.minorticks_off()
        ax.set_title(ROWLAB[rk], fontsize=10.5, pad=3)
        if not (PAPER and len(gp) > 2):
            ax.legend(fontsize=10 if PAPER or len(gp) == 2 else 8, ncol=2 if len(gp) > 2 else 1, frameon=False, loc="lower left", handlelength=1.2, columnspacing=0.8, labelspacing=0.2)
        elif not axs[5].get_legend():                                # one legend for both five-ring panels, in the empty panel
            h, l = ax.get_legend_handles_labels()
            axs[5].legend(h, l, title="5-ring panels", frameon=False, loc="center left", handlelength=1.2, labelspacing=0.35)
    axs[5].axis("off")
    if PAPER:                                                        # the reading notes go in the caption
        for ax in axs[[0, 3]]:
            ax.set_ylabel("fitted / GALPROP")
        for ax in axs[:5]:
            ax.set_xlabel("$E$ (GeV)", labelpad=1)
        fig.subplots_adjust(left=0.085, right=0.99, top=0.95, bottom=0.09, wspace=0.22, hspace=0.38)
        return fig
    axs[5].text(0.02, 0.95, "points: flat bubbles,\nwith NFW\nbands: range over four\nbubbles descriptions\n(5-ring: gas only)\ngray: below 5.6 GeV",
                transform=axs[5].transAxes, va="top", fontsize=10)
    for ax in axs[[0, 3]]:
        ax.set_ylabel("fitted / GALPROP")
    for ax in axs[:5]:
        ax.set_xlabel("$E$ (GeV)", labelpad=1)
    fig.subplots_adjust(left=0.085, right=0.99, top=0.95, bottom=0.09, wspace=0.22, hspace=0.38)
    return fig


def fig_spectra(R, E, config="flat"):
    """Component spectra, total model, data, and the GALPROP prediction."""
    fig, axs = plt.subplots(2, 3, figsize=(W, W * 0.66), sharex=True, sharey=True); axs = axs.ravel()
    for ax, rk in zip(axs, ROWLAB):
        r = R[(rk, config)]; reg = r["regions"]["all"]; expo = reg["expo_sr"]
        g1 = grouped(r, "all", "counts_H1"); gt = grouped(r, "all", "template")
        tot = sum(g1.values())
        ax.plot(E, e2(reg["data"], expo, E), "k.", ms=7, label="data", zorder=5)
        ax.plot(E, e2(tot, expo, E), color="0.4", lw=2.2, alpha=0.6, label="total model")
        for g in ("gas", "ics", "isotropic", "sources", "bubbles", "loopI", "erosita", "nfw"):
            y = e2(g1.get(g, np.zeros(9)), expo, E)
            if g == "nfw":
                lo, hi = e2(reg["nfw_lo"], expo, E), e2(reg["nfw_hi"], expo, E)
                ax.errorbar(E, np.where(y > 0, y, np.nan), yerr=[y - lo, hi - y], color="k", marker="D", ms=3.5, lw=1, label=GLAB[g])
            else:
                ax.plot(E, np.where(y > 0, y, np.nan), color=GCOL[g], lw=1.3, label=GLAB[g])
            if g in ("gas", "ics") and rk[0] != "a2020":
                ax.plot(E, e2(gt[g], expo, E), color=GCOL[g], lw=1.3, ls="--", label="GALPROP prediction" if g == "gas" else None)
        ax.axvspan(1.16, 5.6, color="0.92", zorder=0)
        ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(1.16, 130); ax.set_ylim(0.2, 300)
        ax.set_title(ROWLAB[rk], fontsize=10.5, pad=3)
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, ncol=4, frameon=False, loc="lower center", fontsize=10, columnspacing=1.0, handlelength=1.5)
    fig.supylabel(r"$E^2 dN/dE$ ($10^{-7}$ GeV cm$^{-2}$ s$^{-1}$ sr$^{-1}$)", fontsize=10.5, x=0.005, y=0.6)
    for ax in axs[3:]:
        ax.set_xlabel("$E$ (GeV)")
    fig.subplots_adjust(left=0.085, right=0.99, top=0.95, bottom=0.25, wspace=0.06, hspace=0.18)
    return fig


def fig_residuals(R, E, config="flat"):
    """(data - model)/model by sub-region."""
    regs = [("N10-20", "#c0392b", "-"), ("N20-40", "#e08a00", "-"), ("N40-60", "#d4c200", "-"),
            ("S10-20", "#2a6fb0", "--"), ("S20-40", "#17a2a2", "--"), ("S40-60", "#3a8f4b", "--")]
    fig, axs = plt.subplots(2, 3, figsize=(W, W * 0.62), sharex=True, sharey=True); axs = axs.ravel()
    for ax, rk in zip(axs, ROWLAB):
        r = R[(rk, config)]
        for i, (rn, col, ls) in enumerate(regs):
            reg = r["regions"][rn]; m = np.array(reg["counts_H1"]).sum(0); dta = np.array(reg["data"])
            lab = (r"$b>0$: " if rn[0] == "N" else r"$b<0$: ") + rn[1:].replace("-", DASH) + r"$^\circ$"
            ax.errorbar(E * (1 + 0.025 * (i - 2.5)), (dta - m) / m, yerr=np.sqrt(m) / m, color=col, ls=ls, marker="o", ms=3, lw=1, label=lab)
        ax.axhline(0, color="k", lw=0.7); ax.axvspan(1.16, 5.6, color="0.92", zorder=0)
        ax.set_xscale("log"); ax.set_xlim(1.16, 130); ax.set_ylim(-0.25, 0.25)
        ax.set_title(ROWLAB[rk], fontsize=10.5, pad=3)
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, ncol=3, frameon=False, loc="lower center", fontsize=10, columnspacing=1.0, handlelength=1.6)
    for ax in axs[[0, 3]]:
        ax.set_ylabel("(data $-$ model) / model")
    for ax in axs[3:]:
        ax.set_xlabel("$E$ (GeV)")
    fig.subplots_adjust(left=0.09, right=0.99, top=0.95, bottom=0.21, wspace=0.06, hspace=0.18)
    return fig


COVER: dict = {}


def bubbles_e2(r, key, E):
    """Mean bubbles intensity inside the 2014 outline at |b| >= 10 deg.

    The footprint is every 2-deg cell the flat template touches, and about a quarter of those cells are
    only partly inside the outline. Dividing the bubbles counts by the exposure of whole cells therefore
    gives a brightness 15% below the one inside the outline, which is what the dedicated measurements
    quote. The flat template is the exposure weighted by the covered fraction of each cell (it equals the
    isotropic template in interior cells), so its sum over the footprint is the right denominator."""
    if not COVER:
        d = json.loads(SRC.read_text())
        for x in d["results"]:
            if x["config"] == "flat":
                COVER[tuple(x["row"])] = np.array(x["regions"]["bubbles2014"]["template"][x["names"].index("bubble_flat")])
    return e2(grouped(r, "bubbles2014", key).get("bubbles", np.zeros(9)), COVER[tuple(r["row"])], E)


def fig_bubbles(R, E):
    """Bubbles spectrum over the 2014 footprint, |b| >= 10 deg, vs dedicated measurements."""
    fig, axs = plt.subplots(1, 4, figsize=(W, W * (0.50 if PAPER else 0.42)), sharex=True, sharey=True)
    for ax, c in zip(axs, CFGLAB):
        ax.fill_between(ACK14[:, 0], ACK14[:, 4], ACK14[:, 5], color="0.82", lw=0, label="Ackermann et al. 2014 (syst.)")
        ax.errorbar(ACK14[:, 0], ACK14[:, 3], yerr=ACK14[:, 6], color="0.25", marker=".", ms=4, lw=0, elinewidth=0.8, label="Ackermann et al. 2014")
        ax.errorbar(SU_E, SU_T4[:, 0] * 10, yerr=SU_T4[:, 1] * 10, color="#8e5bb5", marker="^", ms=3.5, lw=0, elinewidth=0.8, mfc="none",
                    label=r"Su et al. 2010 ($|b|>30^\circ$)")
        y1 = np.array([bubbles_e2(R[(rk, c)], "counts_H1", E) for rk in ROWLAB]); y0 = np.array([bubbles_e2(R[(rk, c)], "counts_H0", E) for rk in ROWLAB])
        ax.fill_between(E, y1.min(0), y1.max(0), color=CFGCOL[c], alpha=0.3, lw=0)
        ax.plot(E, np.median(y1, 0), color=CFGCOL[c], lw=1.6, label="this work, with NFW")
        ax.plot(E, np.median(y0, 0), color=CFGCOL[c], lw=1.6, ls="--", label="this work, without NFW")
        ax.axvspan(1.16, 5.6, color="0.93", zorder=0)
        ax.set_xscale("log"); ax.set_xlim(0.3, 300); ax.set_ylim(0, 9.5); ax.set_title(CFGLAB[c], fontsize=10.5, pad=3)
        ax.set_xlabel("$E$ (GeV)")
    axs[0].set_ylabel(r"$E^2 dN/dE$ ($10^{-7}$ GeV cm$^{-2}$ s$^{-1}$ sr$^{-1}$)", fontsize=10, y=0.5 if PAPER else 0.4)
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, ncol=3, frameon=False, loc="lower center", fontsize=10, columnspacing=0.9, handlelength=1.5)
    fig.subplots_adjust(left=0.075, right=0.99, top=0.93, bottom=0.31 if PAPER else 0.36, wspace=0.05)
    return fig


def fig_isotropic(R, E):
    """The fitted isotropic spectrum vs the LAT isotropic model for this event class."""
    iso = np.loadtxt(ISO)                                                    # MeV, MeV^-1 cm^-2 s^-1 sr^-1, err
    fig, ax = plt.subplots(figsize=(W * 0.5, W * (0.44 if PAPER else 0.4)))
    ax.plot(iso[:, 0] / 1e3, iso[:, 1] * iso[:, 0] ** 2 / 1e3 * 1e7, color="k", lw=1.4, label="LAT isotropic model" if PAPER else r"LAT isotropic model (ULTRACLEAN, with $\tt gll\_iem\_v07$)")
    for c in CFGLAB:
        y = np.array([e2(grouped(R[(rk, c)], "all", "counts_H1")["isotropic"], R[(rk, c)]["regions"]["all"]["expo_sr"], E) for rk in ROWLAB])
        ax.fill_between(E, y.min(0), y.max(0), color=CFGCOL[c], alpha=0.25, lw=0)
        ax.plot(E, np.median(y, 0), color=CFGCOL[c], lw=1.4, label=CFGLAB[c])
    ax.axvspan(1.16, 5.6, color="0.93", zorder=0)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(1.16, 130); ax.set_ylim(0.3, 100 if PAPER else 30)
    ax.set_xlabel("$E$ (GeV)"); ax.set_ylabel(r"$E^2 dN/dE$ ($10^{-7}$ GeV cm$^{-2}$ s$^{-1}$ sr$^{-1}$)", fontsize=10)
    ax.legend(frameon=False, fontsize=10 if PAPER else 8.5, labelspacing=0.25)
    fig.subplots_adjust(left=0.17, right=0.97, top=0.97, bottom=0.16 if PAPER else 0.17)
    return fig


def tables(R, E):
    L = [f"# Component diagnostics, 2-deg response-folded cells ({DATE})", "",
         "Six representative configurations x four bubbles descriptions; fits per energy bin as in the paper. "
         "Source: `scripts/referee_diagnostics.py`, figures `scripts/referee_diagnostics_figures.py`.", ""]
    L += ["## Check against Table I: Z_2018 over 5.6-130 GeV and NFW counts at 20.8 GeV", "", "| configuration | " + " | ".join(CFGLAB.values()) + " |", "|---|---|---|---|---|"]
    for rk in ROWLAB:
        L.append(f"| {ROWLAB[rk]} | " + " | ".join(f"{R[(rk, c)]['resp']['Z_2018']:.1f}, {R[(rk, c)]['regions']['all']['counts_H1'][-1][5]:,.0f}" for c in CFGLAB) + " |")
    L += ["", "## Fitted / GALPROP normalization (with NFW; flat bubbles template), by energy bin", "",
          "| configuration | template | " + " | ".join(f"{e:g}" for e in E) + " |", "|---|---|" + "---|" * 9]
    for rk in ROWLAB:
        if rk[0] == "a2020":
            continue
        r = R[(rk, "flat")]
        for j, n in enumerate(r["names"]):
            if n.startswith("galprop_"):
                L.append(f"| {ROWLAB[rk]} | {n[8:]} | " + " | ".join(f"{v:.2f}" for v in r["norm_H1"][j]) + " |")
    L += ["", "## Range of fitted / GALPROP over the four bubbles descriptions, 5.6-130 GeV (single-gas configurations)", "",
          "| configuration | template | min | max |", "|---|---|---|---|"]
    for rk in ROWLAB:
        if rk[1] != "gas1_ics1":
            continue
        for n in ("galprop_gas", "galprop_ics"):
            v = np.array([R[(rk, c)]["norm_H1"][R[(rk, c)]["names"].index(n)] for c in CFGLAB])[:, RESP]
            L.append(f"| {ROWLAB[rk]} | {n[8:]} | {v.min():.2f} | {v.max():.2f} |")
    L += ["", "## Correlation coefficients at the best fit with NFW (Fisher matrix), 20.8 GeV [range over 5.6-130 GeV]", "",
          "| configuration | bubbles | NFW-isotropic | NFW-bubbles | isotropic-bubbles | NFW-IC | NFW-gas |", "|---|---|---|---|---|---|---|"]
    for rk in ROWLAB:
        for c in CFGLAB:
            r = R[(rk, c)]; names = r["names"]; corr = np.array(r["corr"])          # (9, n, n)
            def pick(a, b):
                ia = [i for i, n in enumerate(names) if group(n) == a]; ib = [i for i, n in enumerate(names) if group(n) == b]
                # the largest-magnitude coefficient between any member of group a and any member of group b
                sub = corr[:, ia][:, :, ib].reshape(9, -1)
                sub = np.where(np.isnan(sub), 0, sub)
                best = sub[np.arange(9), np.abs(sub).argmax(1)]
                return f"{best[5]:+.2f} [{best[RESP].min():+.2f}, {best[RESP].max():+.2f}]"
            L.append(f"| {ROWLAB[rk]} | {CFGLAB[c]} | {pick('nfw', 'isotropic')} | {pick('nfw', 'bubbles')} | {pick('isotropic', 'bubbles')} | {pick('nfw', 'ics')} | {pick('nfw', 'gas')} |")
    L += ["", "For components with several templates (rings, bubbles pieces) the entry is the coefficient of largest magnitude.", "",
          "## Bubbles E^2 dN/dE over the 2014 footprint, |b| >= 10 deg (1e-7 GeV cm^-2 s^-1 sr^-1): median [min, max] over the six configurations", "",
          "| bubbles | NFW | " + " | ".join(f"{e:g}" for e in E) + " |", "|---|---|" + "---|" * 9]
    for c in CFGLAB:
        for key, lab in (("counts_H1", "with"), ("counts_H0", "without")):
            y = np.array([bubbles_e2(R[(rk, c)], key, E) for rk in ROWLAB])
            L.append(f"| {CFGLAB[c]} | {lab} | " + " | ".join(f"{np.median(y[:, k]):.1f} [{y[:, k].min():.1f}, {y[:, k].max():.1f}]" for k in range(9)) + " |")
    L += ["", "## Fitted isotropic E^2 dN/dE (1e-7 GeV cm^-2 s^-1 sr^-1), with NFW: median [min, max] over the 24 fits; LAT isotropic model at the bin center", "",
          "| | " + " | ".join(f"{e:g}" for e in E) + " |", "|---|" + "---|" * 9]
    y = np.array([e2(grouped(r, "all", "counts_H1")["isotropic"], r["regions"]["all"]["expo_sr"], E) for r in R.values()])
    iso = np.loadtxt(ISO); ref = np.exp(np.interp(np.log(E * 1e3), np.log(iso[:, 0]), np.log(iso[:, 1]))) * (E * 1e3) ** 2 / 1e3 * 1e7
    L.append("| fitted | " + " | ".join(f"{np.median(y[:, k]):.2f} [{y[:, k].min():.2f}, {y[:, k].max():.2f}]" for k in range(9)) + " |")
    L.append("| LAT model | " + " | ".join(f"{v:.2f}" for v in ref) + " |")
    L += ["", "## Largest |data - model| / model in the six latitude bands (with NFW), 5.6-130 GeV", "", "| configuration | " + " | ".join(CFGLAB.values()) + " |", "|---|---|---|---|---|"]
    for rk in ROWLAB:
        cells = []
        for c in CFGLAB:
            r = R[(rk, c)]; best = (0, "", 0, 0)
            for rn in ("N10-20", "N20-40", "N40-60", "S10-20", "S20-40", "S40-60"):
                reg = r["regions"][rn]; m = np.array(reg["counts_H1"]).sum(0); dta = np.array(reg["data"])
                for k in RESP:
                    f = (dta[k] - m[k]) / m[k]
                    if abs(f) > abs(best[0]):
                        best = (f, rn, E[k], f / (np.sqrt(m[k]) / m[k]))
            cells.append(f"{best[0]:+.1%} ({best[1]}, {best[2]:g} GeV, {best[3]:+.1f}σ)")
        L.append(f"| {ROWLAB[rk]} | " + " | ".join(cells) + " |")
    out = ROOT / "results" / f"referee_diagnostics_{DATE}.md"
    out.write_text("\n".join(L) + "\n"); print("\n".join(L))


def main() -> int:
    d, E, R = load()
    if PAPER:
        for name, f in (("norms", fig_norms), ("spectra", fig_spectra), ("residuals", fig_residuals), ("bubbles", fig_bubbles), ("isotropic", fig_isotropic)):
            fig = f(R, E); fig.savefig(ROOT / "results" / f"referee_{name}_paper.pdf"); plt.close(fig)
        return 0
    tables(R, E)
    for name, f in (("norms", fig_norms), ("spectra", fig_spectra), ("residuals", fig_residuals), ("bubbles", fig_bubbles), ("isotropic", fig_isotropic)):
        fig = f(R, E)
        for ext in ("pdf", "png"):
            fig.savefig(ROOT / "results" / f"referee_{name}_{DATE}.{ext}", dpi=170)
        plt.close(fig)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
