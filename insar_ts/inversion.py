"""Per-pixel small-baseline (SBAS) inversion with a weak temporal constraint (NSBAS).

Unknowns per pixel are the N-1 displacement increments between consecutive
epochs plus a velocity v and offset c. Interferograms give rows
``sum(inc[i:j]) = d_ij``. If the network (or a pixel's subset of valid
interferograms) is split into disconnected blocks, the increments that bridge
the blocks are unconstrained. Following Lopez-Quiroz et al. (2009) and Doin et
al. (2011), as implemented in LiCSBAS (Morishita et al. 2020), we add rows
``gamma * (cum_i - v t_i - c) = 0`` for every epoch. With a small gamma these
rows only matter in the null space: they tie the blocks together through a
straight line and leave well-constrained increments untouched. A bridged
increment is not data, so the per-pixel set of uncovered increments is
returned and the trajectory fit (``model.fit_trajectories``) gives each one a
free offset.

Pixels differ in which interferograms are valid, so each pixel has its own
normal matrix. Pixels with identical validity patterns share it; we solve once
per unique pattern with many right-hand sides.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .network import Network


@dataclass
class InversionResult:
    cum: np.ndarray  # (n_epochs, n_pix) displacement relative to first epoch, same unit as input
    n_ifg: np.ndarray  # (n_pix,) number of valid interferograms used
    n_gap: np.ndarray  # (n_pix,) number of increments not spanned by any valid interferogram
    gap_days: (
        np.ndarray
    )  # (n_pix,) total duration of those increments, i.e. time bridged only by the line
    resid_rms: np.ndarray  # (n_pix,) RMS misfit of the interferogram rows
    constraint_velocity: (
        np.ndarray
    )  # (n_pix,) v from the constraint rows (only meaningful with gaps)
    uncovered: (
        np.ndarray
    )  # (n_epochs-1, n_pix) bool: increment spanned by none of the pixel's valid interferograms


def constraint_rows(t: np.ndarray, gamma: float) -> np.ndarray:
    """gamma * [C_cum, -t, -1]: rows tying cumulative displacement to a line."""
    n = len(t)
    ccum = np.tril(np.ones((n, n - 1)), k=-1)
    return gamma * np.hstack([ccum, -(t - t[0])[:, None], -np.ones((n, 1))])


def invert_nsbas(
    disp: np.ndarray,
    net: Network,
    gamma: float = 1e-4,
    min_ifg: int | None = None,
    pattern_chunk: int = 256,
) -> InversionResult:
    """Invert an interferogram stack for displacement time series.

    Parameters
    ----------
    disp : (n_pairs, n_pix) interferometric displacement, NaN where invalid.
    net : network matching the rows of ``disp``.
    gamma : weight of the temporal constraint rows relative to data rows (unit weight).
    min_ifg : pixels with fewer valid interferograms are returned as NaN
        (default: number of epochs, the minimum for a determined problem
        without the constraint).
    """
    n_pairs, n_pix = disp.shape
    if n_pairs != net.n_pairs:
        raise ValueError("disp rows must match the network pairs")
    n_ep = net.n_epochs
    n_inc = n_ep - 1
    min_ifg = n_ep if min_ifg is None else min_ifg

    G = net.increment_matrix()
    K = constraint_rows(net.t, gamma)
    KtK = K.T @ K
    # Outer products g_k g_k^T flattened, so W @ outer gives G^T diag(w) G for many
    # patterns at once.
    outer = np.einsum("ki,kj->kij", G, G).reshape(n_pairs, n_inc * n_inc)

    valid = np.isfinite(disp)
    n_ifg = valid.sum(axis=0)
    use = n_ifg >= min_ifg
    cum = np.full((n_ep, n_pix), np.nan)
    n_gap = np.full(n_pix, -1, dtype=np.int32)
    gap_days = np.full(n_pix, np.nan)
    inc_days = np.diff([e.toordinal() for e in net.epochs]).astype(float)
    resid = np.full(n_pix, np.nan)
    vcon = np.full(n_pix, np.nan)
    unc = np.zeros((n_inc, n_pix), dtype=bool)

    pix = np.flatnonzero(use)
    if pix.size == 0:
        return InversionResult(cum, n_ifg, n_gap, gap_days, resid, vcon, unc)
    packed = np.packbits(valid[:, pix].T, axis=1)
    uniq, inverse = np.unique(packed, axis=0, return_inverse=True)
    inverse = inverse.ravel()
    order = np.argsort(inverse, kind="stable")
    bounds = np.searchsorted(inverse[order], np.arange(len(uniq) + 1))

    for c0 in range(0, len(uniq), pattern_chunk):
        c1 = min(c0 + pattern_chunk, len(uniq))
        W = np.unpackbits(uniq[c0:c1], axis=1)[:, :n_pairs].astype(float)
        A_data = (W @ outer).reshape(-1, n_inc, n_inc)
        coverage = W @ G  # (patterns, n_inc): number of valid pairs spanning each increment
        for u in range(c0, c1):
            members = pix[order[bounds[u] : bounds[u + 1]]]
            if members.size == 0:
                continue
            A = KtK.copy()
            A[:n_inc, :n_inc] += A_data[u - c0]
            rows = np.flatnonzero(W[u - c0])
            Gw = G[rows]
            Dm = disp[np.ix_(rows, members)].astype(np.float64)  # all finite by construction
            B = np.zeros((n_ep + 1, members.size))
            B[:n_inc] = Gw.T @ Dm
            x = np.linalg.solve(A, B)
            inc = x[:n_inc]
            cum[1:, members] = np.cumsum(inc, axis=0)
            cum[0, members] = 0.0
            vcon[members] = x[n_inc]
            r = Gw @ inc - Dm
            resid[members] = np.sqrt(np.mean(r**2, axis=0))
            uncovered = coverage[u - c0] == 0
            n_gap[members] = int(uncovered.sum())
            gap_days[members] = float(inc_days[uncovered].sum())
            unc[:, members] = uncovered[:, None]
    return InversionResult(cum, n_ifg, n_gap, gap_days, resid, vcon, unc)
