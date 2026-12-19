"""Energy dispersion: what a spectrum's counts per analysis bin become when measured.

The response is `runs/edisp/response_P8R3_ULTRACLEAN_V3_evtype3.npz` (scripts/edisp_response.py):
R[d, j, i], the probability that a detected photon of true energy E_i from direction d is measured
in analysis bin j, and A[d, i], the exposure at E_i. For an intensity Phi(E) (any units per MeV),

    measured counts in bin j   M_j = int Phi(E) A(E) R_j(E) dE          (all true energies),
    undispersed counts         U_j = int_{bin j} Phi(E) A(E) dE,

and `factor` returns M_j / U_j: the number that multiplies a template built without dispersion
(every template in this pipeline) to give what the detector records. `bin_matrix` returns the
bin-to-bin migration matrix for a given spectrum, for display.

The pipeline's templates hold counts per bin as (bin-averaged intensity) x int_bin A dE, the
flat-in-bin approximation; `factor` is applied on top of that, so the correction isolates
dispersion and leaves the existing approximation as it is.
"""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path

import numpy as np

PATH = Path(__file__).resolve().parents[2] / "runs" / "edisp" / "response_P8R3_ULTRACLEAN_V3_evtype3.npz"


@lru_cache(maxsize=2)
def load(path: str = str(PATH)) -> dict:
    d = np.load(path, allow_pickle=True)
    return {k: d[k] for k in d.files}


def _response(direction):
    r = load()
    if direction is None:                       # mean over the tabulated directions, weighted by exposure
        A = r["A"].mean(0)
        R = (r["A"][:, None, :] * r["R"]).mean(0) / np.maximum(A, 1e-300)
    else:
        A, R = r["A"][direction], r["R"][direction]
    return r["E_true_mev"], r["meas_edges_mev"], A, R


def _trapz_ln(y, E):
    return np.trapezoid(y * E, np.log(E))


def measured(phi, direction=None) -> np.ndarray:
    """M_j for the callable phi(E_mev) -> intensity per MeV, over all tabulated true energies."""
    E, edges, A, R = _response(direction)
    f = np.asarray(phi(E), float) * A
    return np.array([_trapz_ln(f * R[j], E) for j in range(len(edges) - 1)])


def undispersed(phi, direction=None, n_sub: int = 200) -> np.ndarray:
    """U_j = int_bin phi A dE, the exposure interpolated in ln E."""
    E, edges, A, _ = _response(direction)
    out = np.empty(len(edges) - 1)
    for j in range(out.size):
        e = np.geomspace(edges[j], edges[j + 1], n_sub)
        out[j] = _trapz_ln(np.asarray(phi(e), float) * np.interp(np.log(e), np.log(E), A), e)
    return out


def factor(phi, direction=None) -> np.ndarray:
    """M_j / U_j per analysis bin (nan where the spectrum gives nothing in the bin)."""
    M, U = measured(phi, direction), undispersed(phi, direction)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(U > 0, M / U, np.nan)


def bin_matrix(phi, direction=None) -> np.ndarray:
    """D[j, i]: fraction of the photons whose true energy is in analysis bin i that are measured
    in bin j, for the spectrum phi (columns need not sum to 1)."""
    E, edges, A, R = _response(direction)
    n = len(edges) - 1
    D = np.zeros((n, n))
    for i in range(n):
        e = np.geomspace(edges[i], edges[i + 1], 200)
        w = np.asarray(phi(e), float) * np.interp(np.log(e), np.log(E), A)
        Rj = np.array([np.interp(np.log(e), np.log(E), R[j]) for j in range(n)])
        D[:, i] = [_trapz_ln(w * Rj[j], e) for j in range(n)] / _trapz_ln(w, e)
    return D
