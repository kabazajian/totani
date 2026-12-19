#!/usr/bin/env python
"""Tables and the figure from scripts/referee_restricted.py.

    python scripts/referee_restricted_figures.py

Reads results/fits/referee_restricted_{data,data_nofold,inject,null,regnull}_cells2_psfuc_<DATE>.json
(the simulation and no-dispersion files are optional) and the per-bin GALPROP normalizations of
results/fits/referee_diagnostics_cells2_psfuc_2026-11-18.json. Writes
results/referee_restricted_<DATE>.md, the working figure results/referee_restricted_<DATE>.pdf and the
same figure in the manuscript style, results/referee_restricted_paper.pdf (the NFW panel's unit,
10^-7 GeV cm^-2 s^-1 sr^-1 as a mean over the fitted region, goes in the caption).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy.stats import chi2  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from totani import stats  # noqa: E402

DATE = "2026-12-02"
FITS = ROOT / "results" / "fits"
RESP = [3, 4, 5, 6, 7, 8]
ROWLAB = {("SL_Z6_R30_T150_C2", "gas1_ics1"): "Totani, 1-gas", ("SL_Z6_R30_T150_C2", "gas5_ics3"): "Totani, 5-ring",
          ("SO_Z6_R30_T150_C5", "gas1_ics1"): "best, 1-gas", ("SS_Z10_R30_T150_C5", "gas5_ics3"): "best, 5-ring",
          ("G21_SA0_R12", "gas1_ics1"): "Galp21, 1-gas"}
CFGLAB = {"structured": "structured", "flat": "flat", "construction": "residual-derived", "chz_full": "substructured"}
TRLAB = {"free": "free per bin", "norm": "one normalization", "plaw": "normalization + index", "norm_tied": "one normalization, tied",
         "plaw_common": "normalizations + common index", "plaw_tied": "normalization + index, tied"}
TRCOL = {"free": "#444444", "norm": "#c0392b", "plaw": "#2a6fb0"}

plt.rcParams.update({"font.size": 10, "axes.labelsize": 10.5, "legend.fontsize": 10, "xtick.labelsize": 10, "ytick.labelsize": 10,
                     "font.family": "serif", "mathtext.fontset": "cm", "axes.linewidth": 0.7})
W = 510 / 72.27 * 0.98


def load(kind):
    p = FITS / f"referee_restricted_{kind}_cells2_psfuc_{DATE}.json"
    return json.loads(p.read_text()) if p.exists() else None


def get(res, row, cfg, rng, tr):
    return next(x for x in res if tuple(x["row"]) == row and x["config"] == cfg and x["range"] == rng and x["treatment"] == tr)


def pm(v, s, f="{:.2f}"):
    return f.format(v) + " ± " + (f.format(s) if np.isfinite(s) else "–")


def data_tables(res, L):
    rows = list(dict.fromkeys(tuple(x["row"]) for x in res))
    for rng, title in (("resp", "5.6–130 GeV (six bins; primary)"), ("all", "1.16–130 GeV (all nine bins; check)")):
        L += [f"## Fits over {title}", "",
              "Δ(−2lnL) is against the free-per-bin fit of the same configuration with the NFW component (positive = worse), with the number of "
              "parameters removed in parentheses. NFW counts at 20.8 GeV with Fisher uncertainties. Q⁺ = −2lnL(no NFW) − (−2lnL(NFW ≥ 0 per bin)); "
              "Z from the binomial χ² mixture, which the simulations below test for the restricted fits. Q₆: common against four regional "
              "NFW amplitudes in the six 5.6–130 GeV bins, standard quadrants / rotated wedges.", "",
              "| diffuse model | bubbles | GALPROP treatment | Δ(−2lnL) (params removed) | NFW counts, 20.8 GeV | Q⁺ | Z | Q₆ std / rot |",
              "|---|---|---|---|---|---|---|---|"]
        for r in rows:
            for c in CFGLAB:
                for x in [y for y in res if tuple(y["row"]) == r and y["config"] == c and y["range"] == rng]:
                    i = x["bins"].index(5)
                    L.append(f"| {ROWLAB[r]} | {CFGLAB[c]} | {TRLAB[x['treatment']]} | {x['dV_H1_vs_free']:.0f} ({x['n_removed']}) | "
                             f"{x['H1']['counts'][i][0]:,.0f} ± {x['H1']['counts_sigma'][i]:,.0f} | {x['Q_plus']:.0f} | {x['Z_mixture']:.1f} | "
                             f"{x['Q6_std']:.0f} / {x['Q6_rot']:.0f} |")
        L.append("")
    L += ["## Fitted GALPROP parameters, single-gas models, with the NFW component", "",
          "a: normalization relative to the GALPROP prediction (at 10 GeV for the power-law treatment); δ: index change, the predicted "
          "spectrum times (E/10 GeV)^δ, so δ > 0 is harder than predicted. Fisher uncertainties.", "",
          "| diffuse model | bubbles | range | a gas | a IC | a gas | δ gas | a IC | δ IC |", "|---|---|---|---|---|---|---|---|---|",
          "| | | | *one normalization* | | *normalization + index* | | | |"]
    for r in [r for r in rows if r[1] == "gas1_ics1"]:
        for c in CFGLAB:
            for rng in ("resp", "all"):
                n, p = get(res, r, c, rng, "norm")["H1"], get(res, r, c, rng, "plaw")["H1"]
                L.append(f"| {ROWLAB[r]} | {CFGLAB[c]} | {'5.6–130' if rng == 'resp' else '1.16–130'} | {pm(n['p'][0], n['p_sigma'][0])} | {pm(n['p'][1], n['p_sigma'][1])} | "
                         f"{pm(p['p'][0], p['p_sigma'][0])} | {pm(p['p'][2], p['p_sigma'][2])} | {pm(p['p'][1], p['p_sigma'][1])} | {pm(p['p'][3], p['p_sigma'][3])} |")
    L += ["", "## Fitted GALPROP parameters, five-ring models, 5.6–130 GeV, with the NFW component", "",
          "Order: gas rings 0–1.5, 1.5–3.5, 3.5–8, 8–10, 10–50 kpc; inverse Compton components 1–3 (optical, infrared, CMB). "
          f"A normalization of 0 or an index change of ±1.5 is at its numerical bound and is marked \\*.", "",
          "| diffuse model | bubbles | treatment | normalizations | index changes |", "|---|---|---|---|---|"]
    order = lambda names: sorted(range(len(names)), key=lambda i: (("ics" in names[i]), float(names[i].split("_R")[1].split("-")[0]) if "_R" in names[i] else int(names[i][-1])))
    for r in [r for r in rows if r[1] == "gas5_ics3"]:
        for c in CFGLAB:
            for tr in ("norm", "plaw", "plaw_common"):
                x = get(res, r, c, "resp", tr); h = x["H1"]; ng = len(x["glob"]); o = order(x["glob"])
                star = lambda j: "\\*" if h["at_bound"][j] else ""
                a = ", ".join(f"{h['p'][j]:.2f}{star(j)}" for j in o)
                if tr == "plaw":
                    d = ", ".join(f"{h['p'][ng + j]:+.2f}{star(ng + j)}" for j in o)
                elif tr == "plaw_common":
                    d = f"gas {pm(h['p'][ng], h['p_sigma'][ng])}, IC {pm(h['p'][ng + 1], h['p_sigma'][ng + 1])}"
                else:
                    d = "–"
                L.append(f"| {ROWLAB[r]} | {CFGLAB[c]} | {TRLAB[tr]} | {a} | {d} |")
    L.append("")


def ranges(res, L):
    L += ["## Change from the free-per-bin fit, by treatment", "",
          "Range over the configurations: 12 single-gas (three models x four bubbles descriptions) and 8 five-ring. The tied five-ring "
          "treatments are compared with the five-ring free-per-bin fit. For the five-ring models with the substructured bubbles the free-per-bin "
          "NFW amplitude is consistent with zero (1,590 ± 1,470 and 2,360 ± 1,120 counts), so its ratios are not informative and are left "
          "out of the ratio column.", "",
          "| range | models | treatment | Δ(−2lnL) | NFW counts at 20.8 GeV, ratio to free | ΔZ | ΔQ₆ standard | ΔQ₆ rotated |", "|---|---|---|---|---|---|---|---|"]
    for rng in ("resp", "all"):
        for var, lab in (("gas1_ics1", "single-gas"), ("gas5_ics3", "five-ring")):
            for tr in TRLAB:
                xs = [x for x in res if x["range"] == rng and x["treatment"] == tr and x["row"][1] == var]
                if tr == "free" or not xs:
                    continue
                fs = [get(res, tuple(x["row"]), x["config"], rng, "free") for x in xs]
                i = xs[0]["bins"].index(5)
                rat = [x["H1"]["counts"][i][0] / f["H1"]["counts"][i][0] for x, f in zip(xs, fs) if not (var == "gas5_ics3" and x["config"] == "chz_full")]
                dz = [x["Z_mixture"] - f["Z_mixture"] for x, f in zip(xs, fs)]
                ds = [x["Q6_std"] - f["Q6_std"] for x, f in zip(xs, fs)]; dr = [x["Q6_rot"] - f["Q6_rot"] for x, f in zip(xs, fs)]
                dv = [x["dV_H1_vs_free"] for x in xs]
                L.append(f"| {'5.6–130' if rng == 'resp' else '1.16–130'} GeV | {lab} | {TRLAB[tr]} | {min(dv):.0f} to {max(dv):.0f} | {min(rat):.2f} to {max(rat):.2f} | "
                         f"{min(dz):+.1f} to {max(dz):+.1f} | {min(ds):+.0f} to {max(ds):+.0f} | {min(dr):+.0f} to {max(dr):+.0f} |")
    L.append("")


def sims(L):
    inj, nul, reg, data = load("inject"), load("null"), load("regnull"), load("data")["results"]
    cases = lambda d: list(dict.fromkeys((tuple(x["row"]), x["config"], x["treatment"]) for x in d["results"]))
    sel = lambda d, k: [x for x in d["results"] if (tuple(x["row"]), x["config"], x["treatment"]) == k]
    if inj:
        L += ["## Injection test (5.6–130 GeV)", "",
              f"Skies drawn from the fit without NFW under each treatment plus f × the NFW spectrum fitted to the data, refitted with the same "
              f"treatment ({inj['skies']} Poisson skies per case). 'Exact': the expectation itself refitted (no noise), largest |recovered − injected| "
              "over bins and f in counts. Slope: recovered against injected NFW counts summed over the six bins. Pull: mean of (recovered − injected)/σ "
              "at 20.8 GeV over all skies, σ the scatter of the skies. GALPROP parameters: largest |mean recovered − true| in units of the scatter.", "",
              "| diffuse model | bubbles | treatment | exact | slope | pull at 20.8 GeV | GALPROP parameters |", "|---|---|---|---|---|---|---|"]
        for k in cases(inj):
            xs = sel(inj, k); ex = [x for x in xs if x["sim"] < 0]; po = [x for x in xs if x["sim"] >= 0]
            e = max(np.abs(np.array(x["rec"]) - np.array(x["inj"])).max() for x in ex)
            f = np.array([x["f"] for x in po]); tot = np.array([sum(x["rec"]) for x in po]); it = np.array([sum(x["inj"]) for x in po])
            slope = np.polyfit(it, tot, 1)[0]
            d20 = np.array([x["rec"][2] - x["inj"][2] for x in po])
            pull = np.mean([d20[f == v].mean() / d20[f == v].std(ddof=1) for v in (0, 1, 2)])
            if po[0]["p"]:
                P = np.array([x["p"] for x in po]); gp = f"{np.abs((P.mean(0) - np.array(po[0]['p_true'])) / P.std(0, ddof=1)).max():.2f}"
            else:
                gp = "–"
            L.append(f"| {ROWLAB[k[0]]} | {CFGLAB[k[1]]} | {TRLAB[k[2]]} | {e:.1g} | {slope:.3f} | {pull:+.2f} | {gp} |")
        L.append("")
    if nul:
        qs = (0.5, 0.1, 0.01)
        # thresholds of the K = 6 mixture at tail probabilities qs
        def mix_thr(p):
            lo, hi = 0.0, 100.0
            for _ in range(80):
                mid = 0.5 * (lo + hi)
                lo, hi = (mid, hi) if np.exp(stats.log_p_mixture(mid, 6)) > p else (lo, mid)
            return 0.5 * (lo + hi)
        T = [mix_thr(p) for p in qs]
        L += ["## Null distribution of Q⁺ (5.6–130 GeV, K = 6)", "",
              f"{nul['skies']} skies per case drawn from the fit without NFW under each treatment and refitted with it. Columns: fraction of skies with Q⁺ "
              f"above the mixture's thresholds for tail probabilities 0.5, 0.1 and 0.01 (Q⁺ = {T[0]:.2f}, {T[1]:.2f}, {T[2]:.2f}); mean Q⁺ "
              "(mixture: 3.00).", "",
              "| diffuse model | bubbles | treatment | P(> 0.5 thr.) | P(> 0.1 thr.) | P(> 0.01 thr.) | mean Q⁺ |", "|---|---|---|---|---|---|---|"]
        for k in cases(nul):
            q = np.array([x["Q_plus"] for x in sel(nul, k)])
            L.append(f"| {ROWLAB[k[0]]} | {CFGLAB[k[1]]} | {TRLAB[k[2]]} | " + " | ".join(f"{(q > t).mean():.3f}" for t in T) + f" | {q.mean():.2f} |")
        L.append("")
    if reg:
        L += ["## Null distribution of Q₆ (common-halo skies, 5.6–130 GeV)", "",
              f"{reg['skies']} skies per case drawn from the fit with a common NFW halo under each treatment and refitted. Median [16–84%] of Q₆ "
              "(χ² with 18 degrees of freedom: 17.3 [12.1, 23.9]); 'exceed' = skies at or above the data's Q₆.", "",
              "| diffuse model | bubbles | treatment | Q₆ standard: sims | data | exceed | Q₆ rotated: sims | data | exceed |", "|---|---|---|---|---|---|---|---|---|"]
        for k in cases(reg):
            xs = sel(reg, k); d = get(data, k[0], k[1], "resp", k[2]); cells = []
            for n in ("std", "rot"):
                q = np.array([x[f"Q6_{n}"] for x in xs]); a, b, c = np.percentile(q, [16, 50, 84])
                cells += [f"{b:.0f} [{a:.0f}, {c:.0f}]", f"{d[f'Q6_{n}']:.0f}", f"{(q >= d[f'Q6_{n}']).sum()}/{len(q)}"]
            L.append(f"| {ROWLAB[k[0]]} | {CFGLAB[k[1]]} | {TRLAB[k[2]]} | " + " | ".join(cells) + " |")
        L.append("")


def nofold(res, L):
    nf = load("data_nofold")
    if not nf:
        return
    i = RESP.index(5); rows = []
    for x in res:
        if x["treatment"] == "free" or x["row"][1] != "gas1_ics1":
            continue
        y = get(nf["results"], tuple(x["row"]), x["config"], x["range"], x["treatment"])
        j = x["bins"].index(5)
        rows.append((x["range"], x["treatment"], y["H1"]["counts"][j][0] / x["H1"]["counts"][j][0] - 1, y["H1"]["v"] - x["H1"]["v"],
                     y["Q_plus"] - x["Q_plus"], max(abs(y["Q6_std"] - x["Q6_std"]), abs(y["Q6_rot"] - x["Q6_rot"])),
                     max(abs(a - b) for a, b, ab in zip(y["H1"]["p"], x["H1"]["p"], x["H1"]["at_bound"]) if not ab) if x["treatment"] in ("norm", "plaw", "norm_tied", "plaw_tied") else np.nan))
    L += ["## Without energy dispersion in the GALPROP spectra", "",
          "The same fits with the dispersion factors left out, against those with them. Largest absolute change over the 12 single-gas configurations.", "",
          "| range | treatment | NFW counts at 20.8 GeV | −2lnL | Q⁺ | Q₆ | GALPROP parameters |", "|---|---|---|---|---|---|---|"]
    for rng in ("resp", "all"):
        for tr in TRLAB:
            s = [r for r in rows if r[0] == rng and r[1] == tr]
            if s:
                gp = np.nanmax([r[6] for r in s]) if np.isfinite([r[6] for r in s]).any() else np.nan
                L.append(f"| {'5.6–130' if rng == 'resp' else '1.16–130'} GeV | {TRLAB[tr]} | {100 * max(abs(r[2]) for r in s):.1f}% | {max(abs(r[3]) for r in s):.1f} | "
                         f"{max(abs(r[4]) for r in s):.1f} | {max(r[5] for r in s):.1f} | {'–' if not np.isfinite(gp) else f'{gp:.3f}'} |")
    L.append("")


def figure(res, paper=False):
    """NFW spectrum and GALPROP normalizations under the three treatments, single-gas models, flat
    bubbles. `paper`: the manuscript style (LaTeX, Computer Modern, 10 pt at the printed width)."""
    if paper:
        from totani.paper_figures.rendering import STYLE
        plt.rcParams.update(STYLE)
    w = 510 / 72.27 if paper else W
    diag = json.loads((FITS / "referee_diagnostics_cells2_psfuc_2026-11-18.json").read_text())
    E = np.array(diag["E_gev"]); rows = [r for r in ROWLAB if r[1] == "gas1_ics1"]
    fig, ax = plt.subplots(3, 3, figsize=(w, w * 0.86), sharex=True)
    off = {"free": 0.955, "norm": 1.0, "plaw": 1.047}
    ylim = [(0.3, 1.9), (0.95, 2.45), (0.0, 2.4)]
    for j, r in enumerate(rows):
        d = next(x for x in diag["results"] if tuple(x["row"]) == r and x["config"] == "flat")
        expo = np.array(d["regions"]["all"]["expo_sr"])
        for tr in ("free", "norm", "plaw"):
            x = get(res, r, "flat", "resp", tr); b = x["bins"]
            c = np.array([v[0] for v in x["H1"]["counts"]]); s = np.array(x["H1"]["counts_sigma"])
            f = (E[b] * 1e3) ** 2 / 1e3 / expo[b] * 1e7                      # counts -> region-mean E^2 dN/dE, 1e-7 GeV cm^-2 s^-1 sr^-1
            ax[0, j].errorbar(E[b] * off[tr], c * f, s * f, fmt={"free": "o", "norm": "s", "plaw": "D"}[tr], ms=3.5, lw=1, color=TRCOL[tr], label=TRLAB[tr])
            for i, (comp, name) in enumerate((("gas", "galprop_gas"), ("ics", "galprop_ics")), 1):
                if tr == "free":
                    k = d["names"].index(name); a = np.array(d["norm_H1"][k])[b]; sg = np.array(d["sigma"])[b, k]
                    ax[i, j].errorbar(E[b], a, sg, fmt="o", ms=3.5, lw=1, color=TRCOL[tr])
                else:
                    g = x["glob"].index(comp)
                    ax[i, j].plot(E[b], np.array(x["H1"]["scale"][g]), "-" if tr == "norm" else "--", color=TRCOL[tr], lw=1.5)
        ax[0, j].set_title(ROWLAB[r], fontsize=10, pad=4); ax[0, j].set_xscale("log"); ax[0, j].set_xlim(5.6, 130)
        ax[2, j].set_xlabel("$E$ (GeV)")
        for i in range(3):
            ax[i, j].set_ylim(*ylim[i])
            if j:
                ax[i, j].set_yticklabels([])
            if i:
                ax[i, j].axhline(1, color="k", lw=0.7, ls=":", zorder=0)
    ax[0, 0].set_ylabel("NFW $E^2 dN/dE$"); ax[1, 0].set_ylabel("gas / GALPROP"); ax[2, 0].set_ylabel("IC / GALPROP")
    h, l = ax[0, 0].get_legend_handles_labels()
    fig.legend(h, l, frameon=False, loc="upper center", ncol=3, columnspacing=1.5, handletextpad=0.3)
    fig.subplots_adjust(left=0.085, right=0.99, top=0.90, bottom=0.075, wspace=0.05, hspace=0.07)
    fig.align_ylabels(ax[:, 0])
    out = ROOT / "results" / (f"referee_restricted_paper.pdf" if paper else f"referee_restricted_{DATE}.pdf")
    fig.savefig(out); plt.close(fig); print("wrote", out)


def main() -> int:
    d = load("data"); res = d["results"]
    L = [f"# Fits with less spectral freedom for the GALPROP components ({DATE})", "",
         "`scripts/referee_restricted.py`, `src/totani/coupled.py`; 2° response-folded cells. The GALPROP gas and inverse Compton templates are "
         "fitted three ways: an independent normalization per bin (the paper), one normalization for all bins, and a normalization with a "
         "power-law index change. Every other component, the NFW template included, keeps a free normalization per bin. The GALPROP spectra are "
         "folded through the energy dispersion. The A2020 row is left out (no predicted spectrum). Each restricted fit is one likelihood over "
         "the stated energy range.", ""]
    ranges(res, L); data_tables(res, L); sims(L); nofold(res, L)
    worst = max(abs(x[h]["gain"]) for x in res for h in ("H0", "H1", "H1p", "std", "rot"))
    fails = sum(x[h]["fail"] for x in res for h in ("H0", "H1", "H1p", "std", "rot"))
    L += ["## Numerical checks", "",
          f"- Minimizing over all parameters at once from the nested solution lowers −2lnL by at most {worst:.1g} over the {5 * len(res)} data fits.",
          f"- Inner per-bin fits of the final evaluations that stopped short of the convergence criterion: {fails}.",
          "- The free-per-bin fits through this code reproduce the per-bin −2lnL of `referee_diagnostics` (the paper's fitter) to 10⁻³.", ""]
    out = ROOT / "results" / f"referee_restricted_{DATE}.md"
    out.write_text("\n".join(L) + "\n"); print("wrote", out)
    figure(res); figure(res, paper=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
