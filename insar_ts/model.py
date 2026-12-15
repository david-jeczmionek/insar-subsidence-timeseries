"""Per-pixel trajectory model.

d(t) = a + v t + A sin(2 pi t) + B cos(2 pi t) [+ s H(t - t_s)] [+ gap offsets]

Pixels that share epochs, weights and design share the weighted least-squares
operator, so it is computed once per design and applied to many pixels as a
matrix product.

Gap offsets. Where none of a pixel's valid interferograms spans the interval
between epochs k and k+1, the SBAS inversion fills that increment from the
NSBAS line (``inversion.py``); the value is not data. ``fit_trajectories``
therefore gives each such interval a free offset H(t >= t_{k+1}), so velocity
and seasonal terms come only from the connected blocks of the series and their
errors grow accordingly. Pixels are grouped by their set of uncovered
intervals, one design per set.

Two uncertainty estimates for the velocity:

* formal: (X^T W X)^-1 scaled by the weighted residual variance with
  n - rank(X) degrees of freedom. This assumes independent residuals; where
  they are correlated in time (unmodelled motion, slowly varying atmosphere)
  it is too optimistic.
* block bootstrap of standardised residuals: the circular block bootstrap
  (Politis & Romano 1992), a variant of the moving-block bootstrap (Kunsch
  1989). Blocks of consecutive epochs, wrapped around the end of the series,
  are resampled, which keeps temporal correlation shorter than a block in each
  replicate. On a short series this reads low even for white noise: fit
  residuals are smaller than the errors and orthogonal to the design, and a
  10-epoch block on 98 epochs leaves only 10 blocks. ``white_noise_boot_ratio``
  gives the expected bootstrap / true sigma for white noise exactly, for the
  same epochs, weights, design and block length; the calibrated bootstrap
  sigma is the raw one divided by it. It then matches the true sigma for white
  noise and exceeds the formal one where residuals are positively correlated
  within a block. For correlation longer than a block it is still too low.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

BASE_NAMES = ["offset", "velocity", "sin", "cos"]


def design_matrix(
    t: np.ndarray,
    t_ref: float,
    step_time: float | None = None,
    gap_times: np.ndarray | tuple = (),
    quadratic: bool = False,
) -> np.ndarray:
    """Design matrix with columns 1, t - t_ref, sin(2 pi t), cos(2 pi t).

    Optional columns follow: H(t - t_step), one H(t - g) per gap, (t - t_ref)^2.

    Seasonal terms use calendar time (decimal year) so the fitted phase is a
    day of year; the linear term is centred to decorrelate offset and rate.
    ``gap_times`` are the first epochs after each uncovered interval.
    """
    cols = [np.ones_like(t), t - t_ref, np.sin(2 * np.pi * t), np.cos(2 * np.pi * t)]
    if step_time is not None:
        cols.append((t >= step_time).astype(float))
    cols += [(t >= g).astype(float) for g in gap_times]
    if quadratic:
        cols.append((t - t_ref) ** 2)
    return np.column_stack(cols)


def column_names(
    step_time: float | None = None, n_gaps: int = 0, quadratic: bool = False
) -> list[str]:
    return (
        BASE_NAMES
        + (["step"] if step_time is not None else [])
        + [f"gap{k}" for k in range(n_gaps)]
        + (["quad"] if quadratic else [])
    )


@dataclass
class FitResult:
    params: np.ndarray  # (n_par, n_pix)
    names: list[str]
    cov_unscaled: np.ndarray  # (n_par, n_par) = (X^T W X)^-1
    sigma2: np.ndarray  # (n_pix,) weighted residual variance (reduced chi-square scale)
    r2: np.ndarray  # (n_pix,) weighted coefficient of determination
    X: np.ndarray
    weights: np.ndarray
    t_ref: float
    dof: int  # n_epochs - rank(X)

    def sigma(self, name: str) -> np.ndarray:
        k = self.names.index(name)
        return np.sqrt(self.sigma2 * self.cov_unscaled[k, k])

    def get(self, name: str) -> np.ndarray:
        return self.params[self.names.index(name)]

    def seasonal_amplitude(self) -> tuple[np.ndarray, np.ndarray]:
        """Amplitude sqrt(A^2 + B^2) and its first-order standard error.

        The amplitude is biased high where it is comparable to its error (a
        Rice distribution), so small amplitudes should be read as upper bounds.
        """
        ia, ib = self.names.index("sin"), self.names.index("cos")
        A, B = self.params[ia], self.params[ib]
        amp = np.hypot(A, B)
        C = self.cov_unscaled
        with np.errstate(invalid="ignore", divide="ignore"):
            var = (
                self.sigma2 * (A**2 * C[ia, ia] + B**2 * C[ib, ib] + 2 * A * B * C[ia, ib]) / amp**2
            )
        return amp, np.sqrt(var)

    def peak_day_of_year(self) -> np.ndarray:
        """Day of year of the seasonal maximum: A sin + B cos = amp cos(2 pi t - phi)."""
        A, B = self.get("sin"), self.get("cos")
        frac = (np.arctan2(A, B) / (2 * np.pi)) % 1.0
        return frac * 365.25

    def predict(self, X: np.ndarray | None = None) -> np.ndarray:
        X = self.X if X is None else X
        return X @ self.params

    def hat(self) -> np.ndarray:
        """(p, n) operator with params = hat @ d."""
        return self.cov_unscaled @ (self.X.T * self.weights)


def is_full_rank(t: np.ndarray, weights: np.ndarray, **design) -> bool:
    X = design_matrix(t, float(np.mean(t)), **design)
    return int(np.linalg.matrix_rank(X * np.sqrt(weights)[:, None])) == X.shape[1]


def fit_wls(
    t: np.ndarray,
    D: np.ndarray,
    weights: np.ndarray | None = None,
    step_time: float | None = None,
    t_ref: float | None = None,
    gap_times: np.ndarray | tuple = (),
    quadratic: bool = False,
) -> FitResult:
    """Weighted least squares for every column of D (n_epochs x n_pix).

    Columns containing NaN get NaN parameters. The design must have full
    column rank (check with ``is_full_rank``).
    """
    t = np.asarray(t, dtype=float)
    n = len(t)
    w = np.ones(n) if weights is None else np.asarray(weights, dtype=float)
    t_ref = float(np.mean(t)) if t_ref is None else t_ref
    X = design_matrix(t, t_ref, step_time, gap_times, quadratic)
    names = column_names(step_time, len(gap_times), quadratic)
    p = X.shape[1]
    XtW = X.T * w
    cov = np.linalg.inv(XtW @ X)
    H = cov @ XtW  # (p, n): params = H @ d
    good = np.all(np.isfinite(D), axis=0)
    Dg = np.where(good, D, 0.0)
    params = H @ Dg
    resid = Dg - X @ params
    chi2 = np.sum(w[:, None] * resid**2, axis=0)
    sigma2 = chi2 / (n - p)
    mean_w = np.sum(w[:, None] * Dg, axis=0) / w.sum()
    sst = np.sum(w[:, None] * (Dg - mean_w) ** 2, axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        r2 = 1.0 - chi2 / sst
    params[:, ~good] = np.nan
    sigma2[~good] = np.nan
    r2[~good] = np.nan
    return FitResult(params, names, cov, sigma2, r2, X, w, t_ref, n - p)


def epoch_weights(t: np.ndarray, D: np.ndarray, step_time: float | None = None) -> np.ndarray:
    """Per-epoch weights 1/sigma_e^2 from the spread of OLS residuals across pixels.

    Each SBAS epoch carries one atmospheric screen that affects all pixels; a
    robust spatial spread of residuals at that epoch measures how noisy the
    epoch is. Normalised to mean 1 so the residual variance keeps its unit.
    Pass pixels without network gaps only: bridged epochs are not data.
    """
    fit = fit_wls(t, D, None, step_time)
    good = np.all(np.isfinite(D), axis=0)
    resid = D[:, good] - fit.predict()[:, good]
    med = np.median(resid, axis=1, keepdims=True)
    sig = 1.4826 * np.median(np.abs(resid - med), axis=1)
    sig = np.maximum(sig, 1e-6 * max(float(np.max(sig)), 1e-12))
    w = 1.0 / sig**2
    return w / w.mean()


# --------------------------------------------------------------------------- bootstrap
def _block_indices(n: int, block_len: int, rng: np.random.Generator) -> np.ndarray:
    """Circular block resample of positions 0..n-1 (block starts uniform on 0..n-1)."""
    n_blocks = int(np.ceil(n / block_len))
    starts = rng.integers(0, n, size=n_blocks)
    idx = (starts[:, None] + np.arange(block_len)[None, :]) % n
    return idx.ravel()[:n]


def block_indices(n: int, block_len: int, n_boot: int, seed: int) -> np.ndarray:
    """(n_boot, n) resampled positions; one draw shared by every design of a run."""
    rng = np.random.default_rng(seed)
    return np.stack([_block_indices(n, block_len, rng) for _ in range(n_boot)])


def _selection(Hs: np.ndarray, idx: np.ndarray) -> np.ndarray:
    """S[b, q, j] = sum over positions i with idx[b, i] == j of Hs[q, i]."""
    n_boot, n = idx.shape
    flat = (np.arange(n_boot)[:, None] * n + idx).ravel()
    S = np.empty((n_boot, Hs.shape[0], n))
    for q in range(Hs.shape[0]):
        S[:, q] = np.bincount(flat, weights=np.tile(Hs[q], n_boot), minlength=n_boot * n).reshape(
            n_boot, n
        )
    return S


def _selection_operators(
    fit: FitResult, block_len: int, n_boot: int, seed: int, idx: np.ndarray | None = None
) -> np.ndarray:
    """S[b, q, j]: bootstrap replicate b of parameter q is params_q + sum_j S[b,q,j] u_j.

    u_j = e_j sqrt(w_j) are standardised residuals; replicate residual at
    position i is u_{idx_b(i)} / sqrt(w_i), so heteroscedastic weights are kept.
    """
    idx = block_indices(len(fit.weights), block_len, n_boot, seed) if idx is None else idx
    return _selection(fit.hat() / np.sqrt(fit.weights)[None, :], idx)


def standardised_residuals(fit: FitResult, D: np.ndarray, cols: np.ndarray) -> np.ndarray:
    """Residuals of columns ``cols`` scaled by sqrt(weight): u_j = e_j sqrt(w_j)."""
    resid = D[:, cols].astype(float) - fit.X @ fit.params[:, cols]
    return resid * np.sqrt(fit.weights)[:, None]


def block_bootstrap_velocity(
    fit: FitResult,
    D: np.ndarray,
    block_len: int,
    n_boot: int = 500,
    seed: int = 0,
    chunk: int = 20_000,
    idx: np.ndarray | None = None,
) -> dict[str, np.ndarray]:
    """Raw bootstrap standard deviation and 95 % interval of the velocity per pixel.

    Not calibrated against the white-noise baseline.
    """
    S = _selection_operators(fit, block_len, n_boot, seed, idx)[:, fit.names.index("velocity"), :]
    n_pix = D.shape[1]
    out = {k: np.full(n_pix, np.nan) for k in ("std", "p2.5", "p97.5")}
    v = fit.get("velocity")
    for s in range(0, n_pix, chunk):
        sl = slice(s, min(s + chunk, n_pix))
        good = np.isfinite(v[sl])
        if not good.any():
            continue
        cols = np.arange(sl.start, sl.stop)[good]
        U = standardised_residuals(fit, D, cols)
        vb = v[cols][None, :] + S @ U  # (n_boot, n_cols)
        out["std"][cols] = vb.std(axis=0, ddof=1)
        out["p2.5"][cols], out["p97.5"][cols] = np.percentile(vb, [2.5, 97.5], axis=0)
    return out


def block_bootstrap_params(
    fit: FitResult,
    D: np.ndarray,
    cols: np.ndarray,
    block_len: int,
    n_boot: int = 2000,
    seed: int = 0,
) -> np.ndarray:
    """Full parameter replicates (n_boot, n_par, len(cols)) for a few pixels (time-series bands)."""
    S = _selection_operators(fit, block_len, n_boot, seed)
    U = standardised_residuals(fit, D, cols)
    return fit.params[:, cols][None] + np.einsum("bqj,jc->bqc", S, U)


def _residual_maker(fit: FitResult) -> np.ndarray:
    """Standardised residuals u = M eps, with M = I - P and P the weighted-design projection."""
    sw = np.sqrt(fit.weights)
    Xs = fit.X * sw[:, None]
    return np.eye(len(sw)) - Xs @ fit.cov_unscaled @ Xs.T


def white_noise_boot_ratio(
    fit: FitResult, block_len: int, rows: np.ndarray | None = None
) -> np.ndarray:
    """Expected circular-block-bootstrap sigma / true sigma for white noise, per linear functional.

    For errors e_i ~ N(0, s^2 / w_i) the standardised residuals are u = M eps
    with eps ~ N(0, s^2 I). A replicate adds sum_i c_i u_{idx(i)}, with c the
    functional's row of hat / sqrt(w); its true variance is s^2 |c|^2. Blocks
    are drawn independently, so the expected bootstrap variance is the sum
    over blocks of (mean over starts of a^T M[idx, idx] a) - (sum a)^2 1^T M 1 / n^2,
    times s^2, with a the block's slice of c. Exact (infinite replicates), no
    Monte Carlo. ``rows`` (k, n_par) are parameter combinations (default: velocity).
    """
    if rows is None:
        rows = np.eye(len(fit.names))[[fit.names.index("velocity")]]
    n = len(fit.weights)
    M = _residual_maker(fit)
    C = np.atleast_2d(rows) @ (fit.hat() / np.sqrt(fit.weights)[None, :])  # (k, n)
    one_m_one = M.sum()
    starts = np.arange(n)
    ev = np.zeros(C.shape[0])
    for s0 in range(0, n, block_len):
        L = min(block_len, n - s0)
        a = C[:, s0 : s0 + L]
        idx = (starts[:, None] + np.arange(L)[None, :]) % n
        Msub = M[idx[:, :, None], idx[:, None, :]]  # (n starts, L, L)
        ev += np.einsum("kr,srq,kq->k", a, Msub, a) / n - a.sum(axis=1) ** 2 * one_m_one / n**2
    return np.sqrt(ev / np.sum(C**2, axis=1))


def white_noise_residual_acf(fit: FitResult, lags) -> dict[int, float]:
    """Expected lag-k autocorrelation of standardised residuals for white noise.

    This is a fit artefact only: the projection M induces it, not the data.
    """
    M = _residual_maker(fit)
    tr = np.trace(M)
    return {k: float(np.trace(M, offset=k) / tr) for k in lags}


# ---------------------------------------------------- per-pixel fit with gap offsets
def fit_trajectories(
    t: np.ndarray,
    D: np.ndarray,
    weights: np.ndarray,
    uncovered: np.ndarray,
    block_len: int,
    n_boot: int = 500,
    seed: int = 0,
    step_time: float | None = None,
) -> tuple[dict[str, np.ndarray], dict]:
    """Fit every column of D with one free offset per uncovered interval of that pixel.

    uncovered : (n_epochs - 1, n_pix) bool, True where no valid interferogram of
        the pixel spans epoch k -> k+1.
    Returns per-pixel maps and a summary of the designs used. The velocity
    bootstrap uses the same resampled positions for every design and is
    divided by the white-noise ratio of that design (``white_noise_boot_ratio``).
    """
    n, n_pix = D.shape
    t = np.asarray(t, dtype=float)
    t_ref = float(np.mean(t))
    good = np.isfinite(D).all(axis=0)
    keys = (
        "velocity",
        "velocity_sigma",
        "velocity_sigma_boot_raw",
        "velocity_sigma_boot",
        "boot_white_noise_ratio",
        "seasonal_amp",
        "seasonal_amp_sigma",
        "peak_doy",
        "r2",
        "resid_std",
        "resid_std_unweighted",
        "dof",
    )
    out = {k: np.full(n_pix, np.nan) for k in keys}
    out["n_gap_offsets"] = np.zeros(n_pix, dtype=np.int32)
    idx = block_indices(n, block_len, n_boot, seed)
    cols_good = np.flatnonzero(good)
    packed = np.packbits(uncovered[:, cols_good].T, axis=1)
    uniq, inverse = np.unique(packed, axis=0, return_inverse=True)
    inverse = inverse.ravel()
    order = np.argsort(inverse, kind="stable")
    bounds = np.searchsorted(inverse[order], np.arange(len(uniq) + 1))
    deficient = 0
    for u in range(len(uniq)):
        members = cols_good[order[bounds[u] : bounds[u + 1]]]
        gaps = np.flatnonzero(np.unpackbits(uniq[u])[: n - 1])
        design = dict(step_time=step_time, gap_times=t[gaps + 1])
        if not is_full_rank(t, weights, **design):
            deficient += members.size
            continue
        Dm = D[:, members]
        fit = fit_wls(t, Dm, weights, t_ref=t_ref, **design)
        boot = block_bootstrap_velocity(fit, Dm, block_len, n_boot, seed, idx=idx)
        ratio = float(white_noise_boot_ratio(fit, block_len)[0])
        amp, amp_sig = fit.seasonal_amplitude()
        resid = Dm - fit.predict()
        out["velocity"][members] = fit.get("velocity")
        out["velocity_sigma"][members] = fit.sigma("velocity")
        out["velocity_sigma_boot_raw"][members] = boot["std"]
        out["velocity_sigma_boot"][members] = boot["std"] / ratio
        out["boot_white_noise_ratio"][members] = ratio
        out["seasonal_amp"][members] = amp
        out["seasonal_amp_sigma"][members] = amp_sig
        out["peak_doy"][members] = fit.peak_day_of_year()
        out["r2"][members] = fit.r2
        out["resid_std"][members] = np.sqrt(fit.sigma2)
        out["resid_std_unweighted"][members] = np.sqrt(np.sum(resid**2, axis=0) / fit.dof)
        out["dof"][members] = fit.dof
        out["n_gap_offsets"][members] = gaps.size
    info = {"designs": int(len(uniq)), "pixels_rank_deficient": int(deficient), "t_ref": t_ref}
    return out, info
