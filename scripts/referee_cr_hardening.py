#!/usr/bin/env python
"""How much would the measured cosmic-ray hardening harden the gas emission?

The Galp21 models (Porter et al. cosmic-ray spectra) have a proton spectrum that hardens by 0.03
in index near 370 GeV; AMS-02 measures a hardening of 0.13 at 336 GV in protons and 0.12 at
245 GV in helium, and DAMPE a larger one near 500 GeV. This computes the pion-decay gamma-ray
spectrum for the model's own local proton and helium spectra (GALPROP `nuclei` output of
SA0_R12, at R = 8.5 kpc, z = 0; the spectral shape is the same at every radius to 0.005 in
index) and again with an extra smooth break applied,

    J -> J [1 + (R / R0)^(D / s)]^s,

for several (R0, D), and prints the ratio in the six analysis bins over 5.6-130 GeV and the
index change it corresponds to. No propagation and no line-of-sight integral: the gas emission
is the gas column times the emissivity, so its spectral change is that of the emissivity.

Cross sections: (K) Kamae et al. (2006), ApJ 647, 692, the one the GALPROP run used (pi0_decay = 3);
and Kelner, Aharonian & Bugayov (2006), Phys. Rev. D 74, 034018, Eqs. (58)-(61) with
sigma_inel of Eq. (79), written for 0.1-10^5 TeV protons. Two treatments of protons below
100 GeV bracket the result: (A) the same formula extended down to 10 GeV; (B) their
delta-function approximation below 100 GeV (K_pi = 0.17), matched at 100 GeV. Helium is taken at
the same energy per nucleon with the same kernel and a weight of 3.6 per nucleus (approximate
nuclear enhancement); the bremsstrahlung part of the gas emission (4-13% in these bins) is not
changed. The three treatments agree to 0.002 in the index change.

Needs the nuclei file in the cache (GALPROP output; not in the public release).
Writes results/referee_cr_hardening_2026-12-08.md.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "scripts"))
import oscar_conditional as OC  # noqa: E402
from totani import ranking  # noqa: E402

MP, MPI = 0.938272, 0.134977              # GeV
BINS = OC.RESP_BINS
HE_WEIGHT = 3.6
# AMS-02 fits of Phi = C (R/45 GV)^gamma [1 + (R/R0)^(D/s)]^s (checked against the papers 2026-12-08):
#   protons, PRL 114, 171103 (2015): gamma = -2.849, D = 0.133, s = 0.024, R0 = 336 GV
#   helium,  PRL 115, 211101 (2015): gamma = -2.780, D = 0.119, s = 0.027, R0 = 245 GV
AMS_P, AMS_HE = (336.0, 0.133, 0.024), (245.0, 0.119, 0.027)
MODEL_P_HARDENING = 0.032                 # already in the model's protons (2.799 -> 2.767); none in its helium
# (label, proton break (R0, D, s), helium break (R0, D, s))
CASES = [("AMS-02 p and He, minus the model's own 0.032 in p", (336.0, 0.133 - MODEL_P_HARDENING, 0.024), AMS_HE),
         ("AMS-02 p and He, in full", AMS_P, AMS_HE),
         ("336 GV, 0.15, both", (336.0, 0.15, 0.024), (336.0, 0.15, 0.024)),
         ("336 GV, 0.20, both", (336.0, 0.20, 0.024), (336.0, 0.20, 0.024)),
         ("500 GV, 0.15, both", (500.0, 0.15, 0.024), (500.0, 0.15, 0.024)),
         ("500 GV, 0.20, both", (500.0, 0.20, 0.024), (500.0, 0.20, 0.024))]


def sigma_inel(Ep):
    """mb; Ep total energy in GeV."""
    L = np.log(Ep / 1e3)
    return (34.3 + 1.88 * L + 0.25 * L ** 2) * np.clip(1 - (1.22 / Ep) ** 4, 0, None) ** 2


def F_gamma(x, Ep):
    """Kelner et al. (2006) Eq. (58): photons per collision per unit x = E_gamma / E_p."""
    L = np.log(Ep / 1e3)
    B = 1.30 + 0.14 * L + 0.011 * L ** 2
    beta = 1 / (1.79 + 0.11 * L + 0.008 * L ** 2)
    k = 1 / (0.801 + 0.049 * L + 0.014 * L ** 2)
    xb = x ** beta
    return (B * np.log(x) / x * ((1 - xb) / (1 + k * xb * (1 - xb))) ** 4
            * (1 / np.log(x) - 4 * beta * xb / (1 - xb) - 4 * k * beta * xb * (1 - 2 * xb) / (1 + k * xb * (1 - xb))))


def kamae_gamma(Eg, Tp):
    """Kamae et al. (2006), ApJ 647, 692: inclusive gamma-ray cross section per logarithmic
    interval of photon energy (mb, up to the constant that converts their bin width), for photon
    energy Eg and proton kinetic energies Tp (GeV). Non-diffractive [Eqs. (5)-(7), Tables 2-3,
    with r = 1.01] plus diffractive [Eqs. (8)-(10)]. The two resonance terms are left out: they
    matter only for Tp below a few GeV. Valid for Tp < 512 TeV."""
    x = np.log10(Eg); y = np.log10(Tp / 1e3); lt = np.log10(Tp); e = np.exp; tanh = np.tanh
    a0 = -0.51187 * (y + 3.3) + 7.6179 * (y + 3.3) ** 2 - 2.1332 * (y + 3.3) ** 3 + 0.22184 * (y + 3.3) ** 4
    a1 = -1.2592e-5 + 1.4439e-5 * e(-0.29360 * (y + 3.4)) + 5.9363e-5 / (y + 4.1485) + 2.2640e-6 * y - 3.3723e-7 * y ** 2
    a2 = -174.83 + 152.78 * np.log10(1.5682 * (y + 3.4)) - 808.74 / (y + 4.6157)
    a3 = 0.81177 + 0.56385 * y + 0.0040031 * y ** 2 - 0.0057658 * y ** 3 + 0.00012057 * y ** 4
    a4 = (0.68631 * (y + 3.32) + 10.145 * (y + 3.32) ** 2 - 4.6176 * (y + 3.32) ** 3 + 0.86824 * (y + 3.32) ** 4
          - 0.053741 * (y + 3.32) ** 5)
    a5 = (9.0466e-7 + 1.4539e-6 * np.log10(0.015204 * (y + 3.4)) + 1.3253e-4 / (y + 4.7171) ** 2 - 4.1228e-7 * y
          + 2.2036e-7 * y ** 2)
    a6 = -339.45 + 618.73 * np.log10(0.31595 * (y + 3.9)) + 250.20 / (y + 4.4395) ** 2
    a7 = -35.105 + 36.167 * y - 9.3575 * y ** 2 + 0.33717 * y ** 3
    a8 = 0.17554 + 0.37300 * y - 0.014938 * y ** 2 + 0.0032314 * y ** 3 + 0.0025579 * y ** 4
    with np.errstate(over="ignore"):
        fnd = a0 * e(-a1 * (x - a3 + a2 * (x - a3) ** 2) ** 2) + a4 * e(-a5 * (x - a8 + a6 * (x - a8) ** 2 + a7 * (x - a8) ** 3) ** 2)
        kl = 1 / ((e(np.clip(15 * (-2.6 - x), -700, 700)) + 1) * (e(np.clip(44 * (x - 0.96 * lt), -700, 700)) + 1))
        b0 = 60.142 * tanh(-0.37555 * (y + 2.2)) - 5.9564 * (y + 0.59913) ** 2 + 6.0162e-3 * (y + 9.4773) ** 4
        b1 = 35.322 + 3.8026 * tanh(-2.5979 * (y + 1.9)) - 2.1870e-4 * (y + 369.13) ** 2
        b2 = -15.732 - 0.082064 * tanh(-1.9621 * (y + 2.1)) + 2.3355e-4 * (y + 252.43) ** 2
        b3 = -0.086827 + 0.37646 * e(-0.53053 * ((y + 1.0444) / (1.0 + 0.27437 * (y + 1.0444))) ** 2)
        b4 = (2.5982 + 0.39131 * (y + 2.95) ** 2 - 0.0049693 * (y + 2.95) ** 4
              + 0.94131 * e(-24.347 * (y + 2.45 - 0.19717 * (y + 2.45) ** 2) ** 2))
        b5 = 0.11198 - 0.64582 * y + 0.16114 * y ** 2 + 2.2853 * e(-0.0032432 * ((y - 0.83562) / (1.0 + 0.33933 * (y - 0.83562))) ** 2)
        b6 = (1.7843 + 0.91914 * y + 0.050118 * y ** 2 + 0.038096 * y ** 3 - 0.027334 * y ** 4 - 0.0035556 * y ** 5
              + 0.0025742 * y ** 6)
        b7 = -0.19870 - 0.071003 * y + 0.019328 * y ** 2 - 0.28321 * e(-6.0516 * (y + 1.8441) ** 2)
        fd = (np.where(Tp < 5.52, 0.0, b0 * e(-b1 * ((x - b2) / (1 + b3 * (x - b2))) ** 2))
              + b4 * e(-b5 * ((x - b6) / (1 + b7 * (x - b6))) ** 2))
        kld = 1 / (e(np.clip(75 * (x - lt), -700, 700)) + 1)
    return np.clip(1.01 * fnd * kl, 0, None) + np.clip(fd * kld, 0, None)


def emissivity_kamae(Eg, J):
    """Relative emissivity with the Kamae et al. cross section; J(E_total)."""
    Tp = np.logspace(np.log10(1.0), np.log10(5.12e5), 4000)
    return np.array([np.trapezoid(J(Tp + MP) * kamae_gamma(e, Tp) * Tp, np.log(Tp)) / e for e in Eg])


def emissivity(Eg, J, mode):
    if mode == "K":
        return emissivity_kamae(Eg, J)
    """Relative gamma-ray emissivity dN/dE at Eg (GeV) for a nucleon spectrum J(E_total, GeV).
    mode "A": Eq. (58) for every proton energy above 10 GeV. mode "B": Eq. (58) above 100 GeV and
    the delta-function approximation below, matched at 100 GeV."""
    x = np.logspace(-3, 0, 601)[:-1]
    out = np.zeros_like(Eg)
    for i, e in enumerate(Eg):
        Ep = e / x
        ok = Ep >= (10.0 if mode == "A" else 100.0)
        f = np.where(ok, sigma_inel(Ep) * J(Ep) * F_gamma(x, Ep) / x, 0.0)
        out[i] = np.trapezoid(f, x)
    if mode == "B":
        Kpi = 0.17

        def low(e, top):                                              # delta-function approximation, protons below `top`
            emin = e + MPI ** 2 / (4 * e)
            Epi = np.logspace(np.log10(emin), np.log10(max(Kpi * (top - MP), emin * 1.0001)), 400)
            Ep = MP + Epi / Kpi
            q = sigma_inel(Ep) * J(Ep) / Kpi
            return 2 * np.trapezoid(q / np.sqrt(Epi ** 2 - MPI ** 2), Epi) if Kpi * (top - MP) > emin else 0.0
        # normalization of the delta-function part: continuity of the two descriptions for a test
        # photon energy where both apply (protons of 100-300 GeV)
        et = 10.0; xs = np.logspace(-3, 0, 601)[:-1]; Ept = et / xs; sel = (Ept >= 100) & (Ept < 300)
        full = np.trapezoid(np.where(sel, sigma_inel(Ept) * J(Ept) * F_gamma(xs, Ept) / xs, 0.0), xs)
        ntilde = full / (low(et, 300.0) - low(et, 100.0))
        out = out + ntilde * np.array([low(e, 100.0) for e in Eg])
    return out


def main() -> int:
    from astropy.io import fits
    src = ranking.CACHE / "galp21_nuclei__SA0_R12.fits"
    if not src.is_file():
        print(f"{src} is absent (GALPROP output, not in the public release); nothing to do"); return 0
    h = fits.open(src); d = h[0].data
    x = h[1].data["GAL-X"]; Ek = h[3].data["Energy"] / 1e3            # GeV per nucleon, kinetic
    names = [r[0].strip() for r in h[4].data]; ix = int(np.argmin(np.abs(x - 8.5)))
    sp = lambda *n: sum(d[names.index(k), :, 0, ix] for k in n) / (Ek * 1e3) ** 2    # stored as E^2 J
    Jp, Jhe = sp("secondary_protons", "Hydrogen_1"), sp("Helium_3", "Helium_4")
    lg = np.gradient(np.log(Jp), np.log(Ek))
    interp = lambda J: (lambda Et: np.exp(np.interp(np.log(np.clip(Et - MP, Ek[0], Ek[-1])), np.log(Ek), np.log(J))))
    rig_p = lambda Et: np.sqrt(np.clip(Et ** 2 - MP ** 2, 1e-9, None))              # GV, protons
    rig_he = lambda Et: 2 * rig_p(Et)                                               # GV, helium-4 at the same energy per nucleon
    brk = lambda R, b: (1 + (R / b[0]) ** (b[1] / b[2])) ** b[2]
    E = OC.E[BINS]
    fine = np.logspace(np.log10(4.0), np.log10(200.0), 60)

    def spectrum(bp, bhe, mode, helium=True):
        jp = lambda Et: interp(Jp)(Et) * (brk(rig_p(Et), bp) if bp else 1.0)
        tot = emissivity(fine, jp, mode)
        if helium:
            jh = lambda Et: interp(Jhe)(Et) * (brk(rig_he(Et), bhe) if bhe else 1.0)
            tot = tot + HE_WEIGHT * emissivity(fine, jh, mode)
        return tot

    L = ["# Gas-emission hardening expected from the measured cosmic-ray break (2026-12-08)", "",
         "`scripts/referee_cr_hardening.py`. Pion-decay emissivity for the local proton and helium spectra of the Galp21 "
         "SA0_R12 run, and with an extra smooth break J → J [1 + (R/R0)^(Δ/s)]^s (AMS-02: s = 0.024 for protons, 0.027 for helium). Cross section: Kelner, "
         "Aharonian & Bugayov (2006). A: their formula for all protons above 10 GeV; B: their delta-function approximation "
         "below 100 GeV; K: the Kamae et al. (2006) parametrization that the GALPROP run used (non-diffractive + diffractive). δ is the slope of the logarithm of the ratio against ln E over the six bin centers, the quantity "
         "the fits measure. The bremsstrahlung part of the gas emission is not included.", "",
         f"Model proton index at R = 8.5 kpc: {-lg[np.argmin(np.abs(Ek - 100))]:.3f} at 100 GeV, "
         f"{-lg[np.argmin(np.abs(Ek - 3000))]:.3f} at 3 TeV (a built-in hardening of "
         f"{lg[np.argmin(np.abs(Ek - 3000))] - lg[np.argmin(np.abs(Ek - 100))]:.3f}).", ""]
    MODES = "ABK"
    base = {m: spectrum(None, None, m) for m in MODES}
    for m in MODES:
        g = -np.polyfit(np.log(fine[(fine > 5.6) & (fine < 130)]), np.log(base[m][(fine > 5.6) & (fine < 130)]), 1)[0]
        L.append(f"- Check, treatment {m}: gamma-ray index of the unmodified model over 5.6–130 GeV = {g:.3f} "
                 "(GALPROP's own pion-decay + bremsstrahlung maps give 2.80 in the Totani region).")
    L += ["", "| extra break | treatment | " + " | ".join(f"{e:.1f} GeV" for e in E) + " | δ |", "|" + "---|" * (len(E) + 3)]
    rows = []
    for lab, bp, bhe in CASES:
        for m in MODES:
            r = np.interp(np.log(E), np.log(fine), spectrum(bp, bhe, m) / base[m])
            dl = np.polyfit(np.log(E), np.log(r), 1)[0]; rows.append((lab, m, dl))
            L.append(f"| {lab} (p: {bp[0]:.0f} GV, Δ = {bp[1]:.3f}; He: {bhe[0]:.0f} GV, Δ = {bhe[1]:.3f}) | {m} | "
                     + " | ".join(f"{v:.3f}" for v in r) + f" | {dl:+.3f} |")
    for m in MODES:
        r = np.interp(np.log(E), np.log(fine), spectrum(CASES[0][1], None, m, helium=False) / spectrum(None, None, m, helium=False))
        L += ["", f"Protons only (no helium), AMS-02 minus the model's own, treatment {m}: δ = {np.polyfit(np.log(E), np.log(r), 1)[0]:+.3f}."]
    out = ROOT / "results" / "referee_cr_hardening_2026-12-08.md"
    out.write_text("\n".join(L) + "\n"); print("\n".join(L)); print("wrote", out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
