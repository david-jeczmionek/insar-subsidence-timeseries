"""Per-pixel trajectory model d(t) = a + v t + A sin(2 pi t) + B cos(2 pi t) [+ s H(t - t_s)].

All pixels share epochs and (per-epoch) weights, so the weighted least-squares
operator is computed once and applied to the whole stack as a matrix product.

Two uncertainty estimates for the velocity:

* formal: (X^T W X)^-1 scaled by the weighted residual variance of each pixel.
  This assumes independent residuals; where they are correlated in time
  (unmodelled motion, slowly varying atmosphere) it is too optimistic.
* block bootstrap of standardised residuals (circular variant of the
  moving-block bootstrap, Kunsch 1989): blocks of consecutive epochs, wrapped
  around the end of the series, are resampled, which keeps temporal
  correlation shorter than a block in each replicate.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

PARAM_NAMES = ["offset", "velocity", "sin", "cos", "step"]


def design_matrix(t: np.ndarray, t_ref: float, step_time: float | None = None) -> np.ndarray:
    """Columns: 1, t - t_ref, sin(2 pi t), cos(2 pi t)[, H(t - t_step)].

    Seasonal terms use calendar time (decimal year) so the fitted phase is a
    day of year; the linear term is centred to decorrelate offset and rate.
    """
    cols = [np.ones_like(t), t - t_ref, np.sin(2 * np.pi * t), np.cos(2 * np.pi * t)]
    if step_time is not None:
        cols.append((t >= step_time).astype(float))
    return np.column_stack(cols)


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
            var = self.sigma2 * (A**2 * C[ia, ia] + B**2 * C[ib, ib] + 2 * A * B * C[ia, ib]) / amp**2
        return amp, np.sqrt(var)

    def peak_day_of_year(self) -> np.ndarray:
        """Day of year of the seasonal maximum: A sin + B cos = amp cos(2 pi t - phi)."""
        A, B = self.get("sin"), self.get("cos")
        frac = (np.arctan2(A, B) / (2 * np.pi)) % 1.0
        return frac * 365.25

    def predict(self, X: np.ndarray | None = None) -> np.ndarray:
        X = self.X if X is None else X
        return X @ self.params


def fit_wls(
    t: np.ndarray,
    D: np.ndarray,
    weights: np.ndarray | None = None,
    step_time: float | None = None,
    t_ref: float | None = None,
) -> FitResult:
    """Weighted least squares for every column of D (n_epochs x n_pix).

    Columns containing NaN get NaN parameters.
    """
    t = np.asarray(t, dtype=float)
    n = len(t)
    w = np.ones(n) if weights is None else np.asarray(weights, dtype=float)
    t_ref = float(np.mean(t)) if t_ref is None else t_ref
    X = design_matrix(t, t_ref, step_time)
    names = PARAM_NAMES[: X.shape[1]]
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
    return FitResult(params, names, cov, sigma2, r2, X, w, t_ref)


def epoch_weights(t: np.ndarray, D: np.ndarray, step_time: float | None = None) -> np.ndarray:
    """Per-epoch weights 1/sigma_e^2 from the spread of OLS residuals across pixels.

    Each SBAS epoch carries one atmospheric screen that affects all pixels; a
    robust spatial spread of residuals at that epoch measures how noisy the
    epoch is. Normalised to mean 1 so the residual variance keeps its unit.
    """
    fit = fit_wls(t, D, None, step_time)
    good = np.all(np.isfinite(D), axis=0)
    resid = D[:, good] - fit.predict()[:, good]
    med = np.median(resid, axis=1, keepdims=True)
    sig = 1.4826 * np.median(np.abs(resid - med), axis=1)
    sig = np.maximum(sig, 1e-6 * max(float(np.max(sig)), 1e-12))
    w = 1.0 / sig**2
    return w / w.mean()


def _block_indices(n: int, block_len: int, rng: np.random.Generator) -> np.ndarray:
    """Circular moving-block resample of positions 0..n-1."""
    n_blocks = int(np.ceil(n / block_len))
    starts = rng.integers(0, n, size=n_blocks)
    idx = (starts[:, None] + np.arange(block_len)[None, :]) % n
    return idx.ravel()[:n]


def _selection_operators(fit: FitResult, block_len: int, n_boot: int, seed: int) -> np.ndarray:
    """S[b, q, j]: bootstrap replicate b of parameter q is params_q + sum_j S[b,q,j] u_j.

    u_j = e_j sqrt(w_j) are standardised residuals; replicate residual at
    position i is u_{idx_b(i)} / sqrt(w_i), so heteroscedastic weights are kept.
    """
    w = fit.weights
    n = len(w)
    H = fit.cov_unscaled @ (fit.X.T * w)  # (p, n)
    Hs = H / np.sqrt(w)[None, :]
    rng = np.random.default_rng(seed)
    S = np.zeros((n_boot, H.shape[0], n))
    for b in range(n_boot):
        idx = _block_indices(n, block_len, rng)
        for q in range(H.shape[0]):
            S[b, q] = np.bincount(idx, weights=Hs[q], minlength=n)
    return S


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
) -> dict[str, np.ndarray]:
    """Bootstrap standard deviation and 95 % interval of the velocity per pixel."""
    S = _selection_operators(fit, block_len, n_boot, seed)[:, fit.names.index("velocity"), :]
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
    fit: FitResult, D: np.ndarray, cols: np.ndarray, block_len: int, n_boot: int = 2000, seed: int = 0
) -> np.ndarray:
    """Full parameter replicates (n_boot, n_par, len(cols)) for a few pixels (time-series bands)."""
    S = _selection_operators(fit, block_len, n_boot, seed)
    U = standardised_residuals(fit, D, cols)
    return fit.params[:, cols][None] + np.einsum("bqj,jc->bqc", S, U)
