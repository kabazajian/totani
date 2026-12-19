#!/usr/bin/env python
"""Tables and figures for `referee_open_items.py`.

    python scripts/referee_open_items_figures.py

Writes results/referee_open_items_2026-12-02.md, results/referee_bubbles_bands_paper.pdf
(bubbles spectrum by latitude band against Hooper & Slatyer 2013, whose points are
read from the vector figure file, see external/hooper_slatyer_2013/README.md) and
results/referee_feature_paper.pdf (NFW counts fitted to no-halo skies).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts")); sys.argv.append("--paper")
import referee_diagnostics_figures as D  # noqa: E402  (manuscript style, labels, colors, Ackermann et al. table)
plt = D.plt

DATE = "2026-12-02"
FITS = ROOT / "results" / "fits"
RESP = D.RESP
BANDS = ("10-20", "20-30", "30-40", "40-50")
load = lambda name: json.loads((FITS / f"referee_{name}_cells2_psfuc_{DATE}.json").read_text())
key = lambda r: (tuple(r["row"]), r["config"])
rng = lambda v, f="{:.2f}": f"{f.format(np.min(v))}–{f.format(np.max(v))}"


def bubbles(n):
    return n.startswith(("bubble_", "chz_flatE", "chz_inner", "chz_cocoons"))


def cover(B, rk, regs):
    """Exposure weighted by the fraction of each cell inside the bubbles outline: the flat template summed
    over the region (see `referee_diagnostics_figures.bubbles_e2`)."""
    return sum(np.array(B[(rk, "flat")]["regions"][q]["template"]["bubble_flat"]) for q in regs)


def band_intensity(R, B, E, which=bubbles, hyp="norm_H1"):
    """{config: {band: (rows, 9)}} mean intensity over the footprint in a band, north and south together."""
    out = {}
    for c in D.CFGLAB:
        out[c] = {}
        for b in BANDS + ("foot",):
            y = []
            for rk in D.ROWLAB:
                r = R[(rk, c)]; g = B[(rk, c)]["regions"]; regs = ("foot",) if b == "foot" else (f"N{b}", f"S{b}")
                cnt = sum(np.array(r[hyp][r["names"].index(n)]) * np.array(g[q]["template"][n]) for q in regs for n in g[q]["template"] if which(n))
                y.append(D.e2(cnt, cover(B, rk, regs), E))
            out[c][b] = np.array(y)
    return out


def fig_bands(I, E, hs):
    fig, axs = plt.subplots(1, 4, figsize=(D.W, D.W * 0.40), sharex=True, sharey=True)
    for ax, b in zip(axs, BANDS):
        h = hs[hs["band"] == b]; ok = h["flag"] == 0; fl = h["flag"] == 1; ul = h["flag"] == 2
        ax.errorbar(h["E"][ok], h["v"][ok] * 1e7, yerr=[(h["v"][ok] - h["lo"][ok]) * 1e7, (h["hi"][ok] - h["v"][ok]) * 1e7], color="0.25", marker="D", ms=2.6,
                    mfc="none", lw=0, elinewidth=0.7, label="Hooper \\& Slatyer 2013", zorder=3)
        ax.errorbar(h["E"][fl], h["v"][fl] * 1e7, yerr=[h["v"][fl] * 1e7, (h["hi"][fl] - h["v"][fl]) * 1e7], color="0.25", marker="D", ms=2.6, mfc="none", lw=0,
                    elinewidth=0.7, zorder=3)
        ax.errorbar(h["E"][ul], h["hi"][ul] * 1e7, yerr=[h["hi"][ul] * 1e7, 0 * h["hi"][ul]], color="0.25", marker="_", ms=4, lw=0, elinewidth=0.7, zorder=3)
        for c in D.CFGLAB:
            y = I[c][b]
            ax.fill_between(E, y.min(0), y.max(0), color=D.CFGCOL[c], alpha=0.25, lw=0)
            ax.plot(E, np.median(y, 0), color=D.CFGCOL[c], lw=1.5, label=D.CFGLAB[c])
        ax.axvspan(1.16, 5.6, color="0.93", zorder=0)
        ax.set_xscale("log"); ax.set_xlim(0.38, 300); ax.set_ylim(0, 9.5)
        lo, hi = b.split("-")
        ax.set_title(r"$|b| = %s^\circ$--$%s^\circ$" % (lo, hi), fontsize=10.5, pad=3); ax.set_xlabel("$E$ (GeV)")
    axs[0].set_ylabel("$E^2 dN/dE$\n" + r"($10^{-7}$ GeV cm$^{-2}$ s$^{-1}$ sr$^{-1}$)", fontsize=10, y=0.5, linespacing=1.1)
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, ncol=5, frameon=False, loc="lower center", fontsize=10, columnspacing=1.0, handlelength=1.5)
    fig.subplots_adjust(left=0.085, right=0.99, top=0.93, bottom=0.27, wspace=0.07)
    return fig


def fig_feature(F, E):
    Er = E[RESP]; dc = np.array(F["data"]["counts"])
    fig, axs = plt.subplots(2, 5, figsize=(D.W, D.W * 0.50), sharex=True, sharey=True); axs = axs.ravel()
    for i, (ax, c) in enumerate(zip(axs, F["cases"])):
        x = np.array(c["counts"]); q = np.percentile(x, [2.5, 16, 50, 84, 97.5], axis=0)
        ax.fill_between(Er, q[0], q[4], color="#2a6fb0", alpha=0.18, lw=0); ax.fill_between(Er, q[1], q[3], color="#2a6fb0", alpha=0.35, lw=0)
        ax.plot(Er, q[2], color="#2a6fb0", lw=1.3); ax.plot(Er, x.max(0), color="#2a6fb0", lw=0.7, ls=":")
        ax.plot(Er, dc, color="k", marker="o", ms=3, lw=1.0)
        ax.axhline(0, color="k", lw=0.5); ax.set_xscale("log"); ax.set_xlim(6, 120)
        ax.set_title(title(c["true"], i == 0), fontsize=10, pad=3, linespacing=1.0)
    for ax in axs[5:]:
        ax.set_xlabel("$E$ (GeV)")
    for ax in axs[[0, 5]]:
        ax.set_ylabel("NFW counts")
    fig.subplots_adjust(left=0.085, right=0.99, top=0.92, bottom=0.10, wspace=0.07, hspace=0.33)
    return fig


ROWSHORT = {"SL_Z6_R30_T150_C2 gas1_ics1": "Totani 1-gas", "SL_Z6_R30_T150_C2 gas5_ics3": "Totani 5-ring", "SO_Z6_R30_T150_C5 gas1_ics1": "best 1-gas",
            "SS_Z10_R30_T150_C5 gas5_ics3": "best 5-ring", "a2020 -": "A2020", "G21_SA0_R12 gas1_ics1": "Galp21"}
BUBSHORT = {"structured": "structured", "flat": "flat", "chz_full": "substructured"}


def parts(name):
    row, bub, ero, loop = [s.strip() for s in name.split("/")]
    return ROWSHORT[row], BUBSHORT[bub], ero, loop


def title(name, matched=False):
    row, bub, ero, loop = parts(name)
    diff = [t for t, on in ((bub + " bubbles", bub != "structured"), ("12 eROSITA pieces", ero == "flex"), ("Loop I shells", loop == "shells")) if on]
    if matched:
        return row + "\n(matched)"
    return row + "\n" + (diff[0] if len(diff) == 1 else "diffuse model only" if not diff else "all changed")


def main() -> int:
    d = json.loads(D.SRC.read_text()); E = np.array(d["E_gev"]); R = {key(r): r for r in d["results"]}
    B = {key(r): r for r in load("bands")["results"]}
    hs = np.genfromtxt(ROOT / "external" / "hooper_slatyer_2013" / "fig4_points.csv", delimiter=",", dtype=[("band", "U5"), ("E", float), ("v", float), ("lo", float), ("hi", float), ("flag", int)])
    L = [f"# Further checks: bubbles by latitude band, eROSITA lobes, isotropic spectrum, 12–21 GeV feature ({DATE})", "",
         "`scripts/referee_open_items.py`, `scripts/referee_open_items_figures.py`; 2° response-folded cells; the six diffuse configurations and four bubbles "
         "descriptions of the 11-18 diagnostics (24 fits). Intensities are E² dN/dE in 10⁻⁷ GeV cm⁻² s⁻¹ sr⁻¹.", ""]

    # ---- Hooper & Slatyer bands ----
    I = band_intensity(R, B, E)
    L += ["## Bubbles intensity by latitude band, against Hooper & Slatyer (2013)", "",
          "Hooper & Slatyer give no table. Their points are read from the vector figure files of Fig. 4 in the arXiv source (coordinates, not by eye; "
          "`external/hooper_slatyer_2013/`). Ours: fitted bubbles counts in each band, north and south together, over the exposure inside the 2014 outline; "
          "with NFW; median over the six diffuse configurations [range]. H&S: mean of their points whose energy lies in our bin [their 1σ on that mean]. Ratio: ours / H&S.", "",
          "| band | E (GeV) | H&S | " + " | ".join(D.CFGLAB.values()) + " | ratio (four descriptions) |", "|---|---|---|---|---|---|---|---|"]
    edges = np.array(d["edges_gev"]); ratios = {b: [] for b in BANDS}
    for b in BANDS:
        h = hs[(hs["band"] == b)]
        for k in RESP[:5]:
            m = (h["E"] >= edges[k]) & (h["E"] < edges[k + 1]) & (h["flag"] < 2)
            if not m.any():
                continue
            v = h["v"][m].mean() * 1e7; s = np.sqrt((((h["hi"][m] - h["v"][m]) * 1e7) ** 2).sum()) / m.sum()
            med = [np.median(I[c][b][:, k]) for c in D.CFGLAB]; ratios[b].append([v] + med)
            L.append(f"| {b}° | {E[k]:g} | {v:.1f} ± {s:.1f} | " + " | ".join(f"{np.median(I[c][b][:, k]):.1f} [{rng(I[c][b][:, k], '{:.1f}')}]" for c in D.CFGLAB) + f" | {rng(med)} |")
    rs = {b: np.array(ratios[b]).sum(0) for b in BANDS}             # sums over the five bins, so a low-significance H&S point does not dominate
    L += ["", "Ours / H&S, summed over the five bins 5.6–77 GeV, by band: " + "; ".join(f"{b}°: " + ", ".join(f"{D.CFGLAB[c]} {rs[b][i + 1] / rs[b][0]:.2f}" for i, c in enumerate(D.CFGLAB)) for b in BANDS) + ".", ""]
    fig = fig_bands(I, E, hs); fig.savefig(ROOT / "results" / "referee_bubbles_bands_paper.pdf"); plt.close(fig)

    # ---- eROSITA lobes ----
    N = {key(r): r for r in load("noero")["results"]}
    # bubbles: over the covered exposure; the lobes are uniform, so their brightness is counts over the whole-cell exposure
    e2f = lambda r, w, g, h="H1": D.e2(r[w]["all"][h]["foot_counts"][g], r["expo_sr_foot"] if g == "erosita" else cover(B, tuple(r["row"]), ("foot",)), E)
    ack = lambda k: D.ACK14[(D.ACK14[:, 0] >= edges[k]) & (D.ACK14[:, 0] < edges[k + 1])]
    L += ["## Do the uniform eROSITA lobes hold emission assigned to the bubbles elsewhere?", "",
          "Inside the 2014 footprint at |b| ≥ 10°, with NFW; median over the six diffuse configurations [range]. Bubbles: counts over the exposure inside the outline. 'Lobes' is the brightness of the fitted (uniform) eROSITA lobes there. "
          "'Without lobes' is the bubbles intensity when the fit is repeated without the two lobe templates. Ackermann et al. 2014: Table 2 value [systematic band], mean over the points in our bin.", "",
          "| bubbles | E (GeV) | bubbles | lobes | bubbles + lobes | bubbles, fit without lobes | Ackermann et al. 2014 |", "|---|---|---|---|---|---|---|"]
    for c in D.CFGLAB:
        for k in (4, 5, 6):
            b0 = np.array([e2f(N[(rk, c)], "with", "bubbles")[k] for rk in D.ROWLAB]); er = np.array([e2f(N[(rk, c)], "with", "erosita")[k] for rk in D.ROWLAB])
            b1 = np.array([e2f(N[(rk, c)], "without", "bubbles")[k] for rk in D.ROWLAB]); a = ack(k)
            f = lambda v: f"{np.median(v):.2f} [{rng(v)}]"
            L.append(f"| {D.CFGLAB[c]} | {E[k]:g} | {f(b0)} | {f(er)} | {f(b0 + er)} | {f(b1)} | {a[:, 3].mean():.2f} [{a[:, 4].mean():.2f}–{a[:, 5].mean():.2f}] |")
    dv = np.array([sum(N[k]["without"]["all"]["H1"]["vk"][i] - N[k]["with"]["all"]["H1"]["vk"][i] for i in RESP) for k in N])
    ch = np.array([[e2f(N[k], "without", "bubbles")[i] / e2f(N[k], "with", "bubbles")[i] - 1 for i in RESP] for k in N])
    fr = np.array([[e2f(N[k], "with", "erosita")[i] / e2f(N[k], "with", "bubbles")[i] for i in (4, 5, 6)] for k in N])
    dz = np.array([N[k]["without"]["resp"]["Z"] - N[k]["with"]["resp"]["Z"] for k in N])
    n20 = np.array([N[k]["without"]["all"]["H1"]["counts"][5] / N[k]["with"]["all"]["H1"]["counts"][5] for k in N])
    old = np.array([[N[k]["with"]["resp"]["Z"] - R[k]["resp"]["Z_2018"], N[k]["with"]["all"]["H1"]["counts"][5] / R[k]["regions"]["all"]["counts_H1"][-1][5] - 1] for k in N])
    L += ["", f"Over the 24 fits: the lobes inside the footprint are {fr.min():.0%}–{fr.max():.0%} of the bubbles intensity at 12–35 GeV. Without the lobes the bubbles change by "
          f"{ch.min():+.1%} to {ch.max():+.1%} (5.6–130 GeV) and −2lnL rises by {dv.min():.0f}–{dv.max():.0f} (12 fewer parameters). ΔZ {dz.min():+.1f} to {dz.max():+.1f}; "
          f"NFW counts at 20.8 GeV {n20.min():.2f}–{n20.max():.2f} of the fit with lobes.",
          f"Check: the fits with lobes reproduce the 11-18 results (Z within {np.abs(old[:, 0]).max():.2f}, NFW counts at 20.8 GeV within {np.abs(old[:, 1]).max():.1%}).", ""]

    # ---- isotropic ----
    S = {key(r): r for r in load("isofix")["results"]}
    L += ["## The isotropic component with the LAT isotropic spectrum", "",
          "`iso_P8R3_ULTRACLEAN_V3_v1` evaluated at the bin centers. 'Fixed': held at the LAT level. 'One normalization': LAT spectral shape, one free normalization across bins. "
          "Δ(−2lnL) is relative to the paper's fit (free per bin), with NFW. Ranges over the bubbles descriptions.", ""]
    for rn, lab, nb in (("resp", "5.6–130 GeV (six bins)", 6), ("all", "1.16–130 GeV (nine bins)", 9)):
        i20 = 2 if rn == "resp" else 5
        L += [f"**{lab}**", "", f"| configuration | fixed: Δ(−2lnL) ({nb} fewer) | NFW 20.8 GeV / free | ΔZ | one normalization: Δ(−2lnL) ({nb - 1} fewer) | normalization / LAT | NFW 20.8 GeV / free | ΔZ |", "|---|---|---|---|---|---|---|---|"]
        for rk in D.ROWLAB:
            f, x, n = ([S[(rk, c)]["fits"][f"{rn}/{m}"] for c in D.CFGLAB] for m in ("free", "fixed", "norm"))
            g = lambda a, fn: [fn(u, v) for u, v in zip(a, f)]
            L.append(f"| {D.ROWLAB[rk]} | {rng(g(x, lambda u, v: u['H1']['v'] - v['H1']['v']), '{:.0f}')} | {rng(g(x, lambda u, v: u['H1']['counts'][i20] / v['H1']['counts'][i20]))} | "
                     f"{rng(g(x, lambda u, v: u['Z'] - v['Z']), '{:+.1f}')} | {rng(g(n, lambda u, v: u['H1']['v'] - v['H1']['v']), '{:.1f}')} | {rng([u['H1']['p'][0] for u in n])} | "
                     f"{rng(g(n, lambda u, v: u['H1']['counts'][i20] / v['H1']['counts'][i20]))} | {rng(g(n, lambda u, v: u['Z'] - v['Z']), '{:+.1f}')} |")
        L.append("")
    fails = sum(S[k]["fits"][f]["H1"]["fail"] + S[k]["fits"][f]["H0"]["fail"] + S[k]["fits"][f]["H1p"]["fail"] for k in S for f in S[k]["fits"])
    L += [f"Inner fits short of the convergence criterion: {fails}.", ""]

    # ---- the 12-21 GeV feature ----
    p = FITS / f"referee_feature_cells2_psfuc_{DATE}.json"
    if p.exists():
        F = json.loads(p.read_text()); dc = np.array(F["data"]["counts"]); Er = E[RESP]; ns = len(F["cases"][0]["counts"])
        L += ["## Can a foreground mismatch produce the 12–21 GeV feature without a halo?", "",
              f"Fitted model: {', '.join(parts(F['fit']))} (the paper's Fig. 2, left panel, black points). Each true model is fitted to the data WITHOUT an NFW component; {ns} Poisson skies are drawn from it "
              "and fitted with the fitted model plus a signed NFW amplitude per bin. Entries: NFW counts, median [16–84%], and the number of skies at or above the data.", "",
              "Data, NFW counts: " + ", ".join(f"{e:g} GeV: {c:,.0f}" for e, c in zip(Er, dc)) + ".", "",
              "| true model (no halo) | 12.3 GeV | ≥ data | 20.8 GeV | ≥ data | both | largest at 20.8 GeV | 35.1 GeV | ≥ data |", "|---|---|---|---|---|---|---|---|---|"]
        for i, c in enumerate(F["cases"]):
            x = np.array(c["counts"]); q = np.percentile(x, [16, 50, 84], axis=0)
            cell = lambda j: f"{q[1, j]:,.0f} [{q[0, j]:,.0f}, {q[2, j]:,.0f}]"
            L.append(f"| {', '.join(parts(c['true']))}{' (matched)' if i == 0 else ''} | {cell(1)} | {(x[:, 1] >= dc[1]).sum()}/{ns} | {cell(2)} | {(x[:, 2] >= dc[2]).sum()}/{ns} | "
                     f"{((x[:, 1] >= dc[1]) & (x[:, 2] >= dc[2])).sum()}/{ns} | {x[:, 2].max():,.0f} | {cell(3)} | {(x[:, 3] >= dc[3]).sum()}/{ns} |")
        L.append("")
        fig = fig_feature(F, E); fig.savefig(ROOT / "results" / "referee_feature_paper.pdf"); plt.close(fig)
    out = ROOT / "results" / f"referee_open_items_{DATE}.md"; out.write_text("\n".join(L) + "\n"); print("\n".join(L))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
