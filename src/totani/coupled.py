"""Fits that couple the energy bins through the GALPROP components.

In the paper every template has a free normalization in every energy bin, so the bins are fitted
independently. Here selected templates (the GALPROP gas and inverse Compton components) keep their
predicted spectrum up to a few GLOBAL parameters,

    mu_k = sum_g a_g c_gk(delta_g) G_gk  +  sum_c b_ck T_ck  +  sum_r s_rk S_rk ,

    a_g      one normalization per GALPROP template g, the same in every bin (ratio to GALPROP),
    delta_g  optionally a power-law index change: the predicted spectrum times (E / E0)^delta,
    c_gk     what that rescaling, folded through the energy dispersion, does to the template's
             counts in measured bin k (`ScaleTable`); c_gk(0) is the dispersion factor alone,
    b_ck     every other component, non-negative, free per bin as in the paper,
    s_rk     signal amplitudes (the NFW template, or its regional pieces), free per bin.

Solved as a nested problem: for fixed global parameters each bin is the paper's convex per-bin fit
with a fixed additive offset; the outer minimization over (a, delta) uses the exact gradient of the
profiled -2lnL (envelope theorem: only the explicit dependence on the global parameters enters).
`Coupled.polish` then minimizes over all parameters at once from the nested solution, as a check
that nothing was left on the table.

Cells are flattened and restricted to the fitted region by the caller. -2lnL drops ln n!, as
everywhere in this package.
"""
from __future__ import annotations

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize

from . import edisp

MU_MIN = 1e-9          # below this expected count the log is continued quadratically (see `_val_grad`)

E0_GEV = 10.0          # pivot of the power-law rescaling
DELTA_MAX = 1.5        # numerical bound on the index change; a fit at the bound is flagged
A_MAX = 1e3            # numerical bound on a GALPROP normalization (ratio to the prediction)
_OPT = {"maxiter": 8000, "ftol": 1e-15, "gtol": 1e-8}


def _poisson_val_grad_mu(mu, n):
    """-2lnL and its derivative in mu, convex on the whole line.

    For mu >= MU_MIN this is `likelihood._poisson_val_grad_mu` exactly. Below it, that function
    clamps mu and returns a zero gradient, which leaves a signed signal that a line search has
    thrown far negative stranded on a plateau (seen here on the first test: NFW amplitudes of
    -1e10 counts reported as converged). Instead ln(mu) is continued by its second-order expansion
    about MU_MIN, which is concave and keeps pointing back to the feasible region, and the sum
    term is held at MU_MIN, so cells without counts cannot reward a negative model."""
    low = mu < MU_MIN
    m = np.where(low, MU_MIN, mu)
    u = np.where(low, (mu - MU_MIN) / MU_MIN, 0.0)
    val = 2.0 * (m.sum() - (n * (np.log(m) + u - 0.5 * u * u)).sum())
    d = np.where(low, -2.0 * n * (1.0 - u) / MU_MIN, 2.0 * (1.0 - n / m))
    return val, d


def _f(mu, n):
    """-2lnL for cells with counts (which need mu > 0) and without (where a negative model is
    not rewarded: the sum term is held at zero)."""
    has = n > 0
    return 2.0 * (np.maximum(mu, 0.0).sum() - (n[has] * np.log(mu[has])).sum())


def _newton(A, n, off, x0, lo, x_safe, tol=1e-11, max_iter=300):
    """Projected Newton for one bin: minimize -2lnL over x >= lo with mu = x A + off.

    The problem is convex and small (about ten parameters), so the exact Hessian is cheap and the
    solution is accurate to rounding, which the outer fit needs: its gradient is exact only at the
    inner optimum. `ok` is False when the search stopped with an expected further decrease above
    1e-6 (seen only with signed templates, where the objective has a kink at mu = 0 in cells
    without counts; the largest such decrease met on the data was 2e-3). Steps are cut back so that mu stays positive wherever there are counts. Starts
    from `x0` if that is feasible, otherwise from `x_safe`. Returns (x, -2lnL, d(-2lnL)/dmu, ok)."""
    has = n > 0
    x = np.maximum(np.asarray(x0, float), lo); mu = x @ A + off
    if (mu[has] <= 0).any():
        x = np.maximum(np.asarray(x_safe, float), lo); mu = x @ A + off
    f = _f(mu, n); ok = False; dec = np.inf
    for _ in range(max_iter):
        w = np.where(has, n / np.where(has, mu, 1.0) ** 2, 0.0)
        d = np.where(has, 2.0 * (1.0 - n / np.where(has, mu, 1.0)), np.where(mu > 0, 2.0, 0.0))
        g = A @ d
        act = (x <= lo) & (g > 0)
        fr = ~act
        if not fr.any():
            ok = True; break
        H = 2.0 * (A[fr] * w) @ A[fr].T
        H[np.diag_indices_from(H)] += 1e-13 * max(np.trace(H), 1e-300) / H.shape[0]
        try:
            step = -np.linalg.solve(H, g[fr])
        except np.linalg.LinAlgError:
            step = -np.linalg.lstsq(H, g[fr], rcond=None)[0]
        dec = -float(g[fr] @ step)
        if dec < tol:
            ok = True; break
        dx = np.zeros_like(x); dx[fr] = step
        t = 1.0; moved = False
        for _ in range(60):
            xn = np.maximum(x + t * dx, lo); mun = xn @ A + off
            if (mun[has] > 0).all():
                fn = _f(mun, n)
                if fn <= f - 1e-4 * t * dec or (fn <= f and t < 1e-6):
                    moved = True; break
            t *= 0.5
        if not moved:
            ok = dec < 1e-6; break
        x, mu, f = xn, mun, fn
    else:
        ok = dec < 1e-6                 # iteration cap reached while moving at rounding level
    d = np.where(has, 2.0 * (1.0 - n / np.where(has, mu, 1.0)), np.where(mu > 0, 2.0, 0.0))
    return x, float(f), d, ok


def region_spectrum(template_sum, exposure_sum, centers_mev):
    """phi(E_mev): the region-mean intensity of a template, from its counts per bin over the
    isotropic template's (the exposure integral), log-log interpolated between bin centers and
    continued with the end slopes. Only the shape matters to `ScaleTable`."""
    y = np.asarray(template_sum, float) / np.asarray(exposure_sum, float)
    ok = y > 0
    lx, ly = np.log(np.asarray(centers_mev, float)[ok]), np.log(y[ok])
    s_lo = (ly[1] - ly[0]) / (lx[1] - lx[0]); s_hi = (ly[-1] - ly[-2]) / (lx[-1] - lx[-2])

    def phi(E):
        le = np.log(np.asarray(E, float))
        out = np.interp(le, lx, ly)
        out = np.where(le < lx[0], ly[0] + s_lo * (le - lx[0]), out)
        out = np.where(le > lx[-1], ly[-1] + s_hi * (le - lx[-1]), out)
        return np.exp(out)
    return phi


class ScaleTable:
    """c_k(delta) = [counts measured in bin k for phi(E) (E/E0)^delta] / [true-energy counts in
    bin k for phi(E)], per analysis bin. `fold=False` leaves the energy dispersion out (then
    c_k(0) = 1 exactly)."""

    def __init__(self, phi, n_bins=9, fold=True, n_grid=61):
        self.grid = np.linspace(-DELTA_MAX, DELTA_MAX, n_grid)
        U0 = edisp.undispersed(phi)[:n_bins]
        f = edisp.measured if fold else edisp.undispersed
        e0 = E0_GEV * 1e3
        c = np.array([f(lambda E, d=d: phi(E) * (E / e0) ** d)[:n_bins] / U0 for d in self.grid])
        self._ln = CubicSpline(self.grid, np.log(c), axis=0)
        self.sel = slice(None)

    def select(self, bins):
        """The same table restricted to the analysis bins `bins`."""
        import copy
        t = copy.copy(self); t.sel = list(bins)
        return t

    def __call__(self, delta):
        """(c_k, dc_k/ddelta)."""
        c = np.exp(self._ln(delta))[self.sel]
        return c, c * self._ln(delta, 1)[self.sel]


class Coupled:
    """One coupled fit.

    free     (m, K, N) templates with a non-negative normalization per bin
    counts   (K, N)
    glob     (G, K, N) templates with one normalization across bins
    tables   G `ScaleTable`s
    tilt     length-G ints: index of the tilt parameter each global template uses, -1 for none
             (templates sharing an index share one index change)
    signals  per bin, an (r_k, N) array of signal templates (r_k may be 0)
    signed   signals may be negative (default); False bounds them at zero
    """

    def __init__(self, free, counts, glob, tables, tilt=None, signals=None, signed=True):
        self.n = np.asarray(counts, float); self.K, self.N = self.n.shape
        self.G = np.asarray(glob, float); self.ng = self.G.shape[0]
        self.tables = list(tables)
        self.tilt = np.full(self.ng, -1) if tilt is None else np.asarray(tilt, int)
        self.nt = int(self.tilt.max()) + 1 if self.ng else 0
        self.S = np.maximum(np.abs(self.G).sum((1, 2)), 1e-300)        # counts scale of each global template
        self.Tb, self.sb, self.idx, self.Ts, self.ss = [], [], [], [], []
        for k in range(self.K):
            t = np.asarray(free)[:, k]; l1 = np.abs(t).sum(1); use = np.flatnonzero(l1 > 0)
            self.idx.append(use); self.sb.append(l1[use]); self.Tb.append(t[use] / l1[use][:, None])
            s = np.zeros((0, self.N)) if signals is None else np.asarray(signals[k], float).reshape(-1, self.N)
            l1s = np.maximum(np.abs(s).sum(1), 1e-300)
            self.ss.append(l1s); self.Ts.append(s / l1s[:, None])
        self.A = [np.vstack([self.Tb[k], self.Ts[k]]) for k in range(self.K)]
        self.pos = [(tb >= 0).all(1) for tb in self.Tb]              # free templates without negative cells
        self.m_free = np.asarray(free).shape[0]
        self.fail = 0                                                  # inner fits that did not converge
        self.signed = signed
        self.x = [None] * self.K                                       # warm starts of the inner fits
        self.nfev = 0

    # ---- global parameters ------------------------------------------------------------
    def split(self, p):
        return np.asarray(p[:self.ng], float), np.asarray(p[self.ng:], float)

    def scales(self, p):
        """(G, K) multipliers a_g c_gk and their derivatives with respect to delta."""
        a, d = self.split(p)
        c = np.ones((self.ng, self.K)); dc = np.zeros((self.ng, self.K))
        for g in range(self.ng):
            c[g], dc[g] = self.tables[g](d[self.tilt[g]] if self.tilt[g] >= 0 else 0.0)
            if self.tilt[g] < 0:
                dc[g] = 0.0
        return a, c, dc

    def offset(self, p):
        a, c, _ = self.scales(p)
        return np.einsum("g,gk,gkn->kn", a, c, self.G)

    # ---- inner fits -------------------------------------------------------------------
    def _inner(self, k, off):
        A, n = self.A[k], self.n[k]; m = self.Tb[k].shape[0]; r = self.Ts[k].shape[0]
        lo = np.concatenate([np.zeros(m), np.full(r, -np.inf if self.signed else 0.0)])
        cold = np.concatenate([np.where(self.pos[k], max(n.sum() - off.sum(), 0.01 * n.sum()) / max(self.pos[k].sum(), 1), 0.0), np.zeros(r)])
        x, v, d, ok = _newton(A, n, off, cold if self.x[k] is None else self.x[k], lo, cold)
        if not ok:
            self.fail += 1
        self.x[k] = x
        return v, d

    def profiled(self, p):
        """-2lnL minimized over every per-bin parameter, and its gradient in p."""
        self.nfev += 1
        a, c, dc = self.scales(p); off = np.einsum("g,gk,gkn->kn", a, c, self.G)
        v = 0.0; ga = np.zeros(self.ng); gd = np.zeros(self.nt); self.vk = np.zeros(self.K)
        for k in range(self.K):
            vk, d = self._inner(k, off[k]); v += vk; self.vk[k] = vk
            proj = self.G[:, k] @ d                                    # (G,)
            ga += c[:, k] * proj
            for g in range(self.ng):
                if self.tilt[g] >= 0:
                    gd[self.tilt[g]] += a[g] * dc[g, k] * proj[g]
        return v, np.concatenate([ga, gd])

    def bounds(self, delta_max=DELTA_MAX):
        return [(0.0, A_MAX)] * self.ng + [(-delta_max, delta_max)] * self.nt

    def fit(self, p0=None, delta_max=DELTA_MAX):
        """Nested fit. Returns (-2lnL, p)."""
        if self.ng == 0:
            v, _ = self.profiled(np.zeros(0)); self.p = np.zeros(0); self.v = v
            return v, self.p
        p0 = np.concatenate([np.ones(self.ng), np.zeros(self.nt)]) if p0 is None else np.asarray(p0, float)
        kw = dict(jac=True, method="L-BFGS-B", bounds=self.bounds(delta_max), options={"maxiter": 500, "ftol": 1e-14, "gtol": 1e-6})
        res = minimize(self.profiled, p0, **kw)
        for _ in range(4):
            r2 = minimize(self.profiled, res.x, **kw)
            done = res.fun - r2.fun < 1e-6
            res = r2 if r2.fun <= res.fun else res
            if done:
                break
        self.fail = 0                   # count only the inner fits of the final evaluation
        self.v, _ = self.profiled(res.x); self.p = res.x
        return self.v, self.p

    # ---- everything at once (check) ---------------------------------------------------
    def polish(self):
        """Minimize over all parameters simultaneously from the nested solution. Returns the
        decrease in -2lnL (>= 0; should be ~0)."""
        ng, nt = self.ng, self.nt
        sizes = [len(x) for x in self.x]; cuts = np.cumsum([ng + nt] + sizes)
        Sd = float(self.S.sum())

        def obj(z):
            p = np.concatenate([z[:ng] / self.S, z[ng:ng + nt] / Sd])
            a, c, dc = self.scales(p); off = np.einsum("g,gk,gkn->kn", a, c, self.G)
            v = 0.0; grad = np.zeros_like(z)
            for k in range(self.K):
                A = np.vstack([self.Tb[k], self.Ts[k]]); x = z[cuts[k]:cuts[k + 1]]
                vk, d = _poisson_val_grad_mu(x @ A + off[k], self.n[k]); v += vk
                grad[cuts[k]:cuts[k + 1]] = A @ d
                proj = self.G[:, k] @ d
                grad[:ng] += c[:, k] * proj / self.S
                for g in range(ng):
                    if self.tilt[g] >= 0:
                        grad[ng + self.tilt[g]] += a[g] * dc[g, k] * proj[g] / Sd
            return v, grad
        z0 = np.concatenate([self.p[:ng] * self.S, self.p[ng:] * Sd] + self.x)
        b = [(0.0, A_MAX * s) for s in self.S] + [(-DELTA_MAX * Sd, DELTA_MAX * Sd)] * nt
        for k in range(self.K):
            b += [(0.0, 1e14)] * self.Tb[k].shape[0] + [((-1e14 if self.signed else 0.0), 1e14)] * self.Ts[k].shape[0]
        res = minimize(obj, z0, jac=True, method="L-BFGS-B", bounds=b, options=_OPT)
        gain = self.v - float(res.fun)
        if gain > 0:
            self.v = float(res.fun); self.p = np.concatenate([res.x[:ng] / self.S, res.x[ng:ng + nt] / Sd])
            self.x = [res.x[cuts[k]:cuts[k + 1]].copy() for k in range(self.K)]
        return gain

    # ---- results ----------------------------------------------------------------------
    def free_amplitudes(self):
        """(m, K) normalizations of the free templates, in the units they were passed in."""
        out = np.zeros((self.m_free, self.K))
        for k in range(self.K):
            out[self.idx[k], k] = self.x[k][:len(self.idx[k])] / self.sb[k]
        return out

    def signal_amplitudes(self):
        """Per bin, the signal amplitudes in the units the signal templates were passed in."""
        return [self.x[k][len(self.idx[k]):] / self.ss[k] for k in range(self.K)]

    def model(self):
        off = self.offset(self.p)
        return np.stack([self.x[k] @ np.vstack([self.Tb[k], self.Ts[k]]) + off[k] for k in range(self.K)])

    def covariance(self):
        """Inverse Fisher matrix at the optimum for (a, delta, signal amplitudes per bin), with
        every free normalization that is not at zero profiled. Returns (cov, labels); signal
        amplitudes are in passed-in units. Global parameters at a bound are left out (nan)."""
        a, c, dc = self.scales(self.p); mu = self.model(); ng, nt = self.ng, self.nt
        rows = []; labels = [("a", g) for g in range(ng)] + [("delta", t) for t in range(nt)]
        nP = ng + nt
        blocks = []
        for k in range(self.K):
            use = self.x[k][:len(self.idx[k])] > 0
            blocks.append((np.vstack([self.Tb[k][use], self.Ts[k]]), int(use.sum()), self.Ts[k].shape[0]))
        tot = nP + sum(b[0].shape[0] for b in blocks)
        F = np.zeros((tot, tot)); pos = nP; sig_idx = []
        for k in range(self.K):
            ok = mu[k] > 0; w = np.where(ok, 1.0 / np.where(ok, mu[k], 1.0), 0.0)
            Jg = np.zeros((nP, self.N))
            Jg[:ng] = c[:, k][:, None] * self.G[:, k]
            for g in range(ng):
                if self.tilt[g] >= 0:
                    Jg[ng + self.tilt[g]] += a[g] * dc[g, k] * self.G[g, k]
            B, nb, nr = blocks[k]; q = B.shape[0]
            F[:nP, :nP] += (Jg * w) @ Jg.T
            F[:nP, pos:pos + q] = (Jg * w) @ B.T; F[pos:pos + q, :nP] = F[:nP, pos:pos + q].T
            F[pos:pos + q, pos:pos + q] = (B * w) @ B.T
            for r in range(nr):
                sig_idx.append(pos + nb + r); labels.append(("signal", k, r))
            pos += q
        lo, hi = np.array(self.bounds()).T if nP else (np.zeros(0), np.zeros(0))
        atb = np.concatenate([(self.p <= lo + 1e-9) | (self.p >= hi - 1e-9), np.zeros(tot - nP, bool)])
        keep = ~atb & (np.diag(F) > 0)
        C = np.full((tot, tot), np.nan)
        C[np.ix_(keep, keep)] = np.linalg.pinv(F[np.ix_(keep, keep)], hermitian=True)
        sel = list(range(nP)) + sig_idx
        C = C[np.ix_(sel, sel)]
        scale = np.ones(len(sel)); j = nP
        for k in range(self.K):
            for r in range(self.Ts[k].shape[0]):
                scale[j] = 1.0 / self.ss[k][r]; j += 1
        return C * np.outer(scale, scale), labels
