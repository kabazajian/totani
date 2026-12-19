"""totani.coupled: fits with GALPROP-like templates tied across energy bins."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from totani import coupled as CP


class _Flat:
    """A scale table without dispersion for a pure power-law pivot: c_k = (E_k / E0)^delta."""

    def __init__(self, E):
        self.x = np.log(np.asarray(E) / CP.E0_GEV)

    def __call__(self, d):
        c = np.exp(d * self.x)
        return c, c * self.x


def _sky(seed=0, K=5, N=400):
    rng = np.random.default_rng(seed)
    E = np.geomspace(5, 100, K)
    G = rng.uniform(5, 50, (2, 1, N)) * (E[None, :, None] / 10) ** -0.5
    F = np.stack([np.ones((K, N)) * 3.0, np.tile(np.exp(-np.linspace(0, 3, N)), (K, 1)) * 20])
    S = np.tile(np.exp(-np.linspace(0, 6, N) ** 2), (K, 1)) * 10
    return E, G, F, S


def test_newton_matches_free_fit_gradient():
    E, G, F, S = _sky()
    rng = np.random.default_rng(1)
    n = rng.poisson(F.sum(0) + G.sum(0) + 0.5 * S).astype(float)
    c = CP.Coupled(np.concatenate([F, G]), n, np.zeros((0,) + n.shape), [], signals=[S[k][None] for k in range(len(E))])
    v, _ = c.fit()
    assert c.fail == 0
    # at the optimum every unbounded direction has zero gradient: sum over cells of T (1 - n/mu)
    mu = c.model()
    for k in range(len(E)):
        assert abs((S[k] * (1 - n[k] / mu[k])).sum()) < 1e-4


@pytest.mark.parametrize("tilt", [None, [0, 1]])
def test_recovers_global_parameters_exactly_without_noise(tilt):
    E, G, F, S = _sky()
    a, d = np.array([1.3, 0.8]), np.array([0.2, -0.15]) if tilt else np.zeros(2)
    tabs = [_Flat(E), _Flat(E)]
    mu = F.sum(0) + 0.7 * S + sum(a[g] * tabs[g](d[g])[0][:, None] * G[g] for g in range(2))
    c = CP.Coupled(F, mu, G, tabs, tilt=tilt, signals=[S[k][None] for k in range(len(E))])
    c.fit()
    assert np.allclose(c.p[:2], a, atol=1e-5)
    if tilt:
        assert np.allclose(c.p[2:], d[:2], atol=1e-5)
    assert np.allclose([s[0] for s in c.signal_amplitudes()], 0.7, atol=1e-5)
    assert c.polish() < 1e-6


def test_gradient_of_profiled_likelihood():
    E, G, F, S = _sky()
    rng = np.random.default_rng(2)
    n = rng.poisson(F.sum(0) + G.sum(0)).astype(float)
    c = CP.Coupled(F, n, G, [_Flat(E), _Flat(E)], tilt=[0, 1])
    p = np.array([1.1, 0.9, 0.05, -0.1])
    v, g = c.profiled(p)
    for i in range(4):
        h = np.zeros(4); h[i] = 1e-5
        num = (c.profiled(p + h)[0] - c.profiled(p - h)[0]) / 2e-5
        assert num == pytest.approx(g[i], rel=1e-4, abs=1e-3)


def test_scale_table_is_one_at_zero_tilt_without_dispersion():
    pytest.importorskip("scipy")
    if not CP.edisp.PATH.exists():
        pytest.skip("response file not built")
    t = CP.ScaleTable(lambda e: e ** -2.5, fold=False)
    c, _ = t(0.0)
    assert np.allclose(c, 1.0, atol=1e-10)
    c, dc = t(0.1)
    num = (t(0.1 + 1e-5)[0] - t(0.1 - 1e-5)[0]) / 2e-5
    assert np.allclose(dc, num, rtol=1e-4)
