"""Loop-closure checks for unwrapping errors (after Morishita et al. 2020, LiCSBAS step 1-2).

For three interferograms ij, jk, ik unwrapped independently, the closure
phi_ij + phi_jk - phi_ik is zero up to noise and phase bias. An unwrapping error
in one of them shows up as a closure close to a multiple of 2*pi. We use this
three ways:

* per loop: RMS closure over the frame flags loops with widespread errors;
* per interferogram: an interferogram whose every loop is bad is dropped;
* per pixel and interferogram: a pixel is nulled in an interferogram if every
  loop through that interferogram that is valid at the pixel has |closure| > pi.
  This removes local unwrapping errors (e.g. across steep subsidence gradients)
  without discarding the whole interferogram.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass
class LoopResult:
    loop_rms: np.ndarray  # (n_loops,) RMS closure [rad] over pixels valid in all three
    loop_err_frac: np.ndarray  # (n_loops,) fraction of valid pixels with |closure| > pi
    loop_bias: (
        np.ndarray
    )  # (n_loops,) mean closure [rad] over pixels with |closure| < pi (phase bias)
    bad_loop: np.ndarray  # (n_loops,) bool
    bad_ifg: np.ndarray  # (n_pairs,) bool: every loop through the pair is bad
    no_loop_ifg: np.ndarray  # (n_pairs,) bool: pair is in no loop, cannot be checked
    n_loop_err: np.ndarray  # (n_pix,) number of loops with |closure| > pi at each pixel
    n_loop_valid: np.ndarray  # (n_pix,) number of loops valid at each pixel
    null_mask: np.ndarray  # (n_pairs, n_pix) bool: pixel-pair flagged as mis-unwrapped


def loop_closure(
    phase: np.ndarray,
    triplets: np.ndarray,
    rms_threshold: float = 1.5,
    err_frac_threshold: float = 0.1,
    chunk: int = 50_000,
) -> LoopResult:
    """Compute closure statistics for all loops.

    Parameters
    ----------
    phase : (n_pairs, n_pix) unwrapped phase [rad], NaN where invalid, already
        referenced to a common area (otherwise each interferogram's arbitrary
        unwrapping constant leaks into the closure).
    triplets : (n_loops, 3) pair indices (ij, jk, ik).
    rms_threshold : loop RMS [rad] above which the loop is bad (LiCSBAS default 1.5).
    err_frac_threshold : a loop is also bad if more than this fraction of its
        pixels close to a non-zero cycle.
    """
    n_pairs, n_pix = phase.shape
    n_loops = len(triplets)
    sum_sq = np.zeros(n_loops)
    n_valid = np.zeros(n_loops)
    n_err = np.zeros(n_loops)
    sum_small = np.zeros(n_loops)
    n_small = np.zeros(n_loops)
    n_loop_err = np.zeros(n_pix, dtype=np.int32)
    n_loop_valid = np.zeros(n_pix, dtype=np.int32)
    null_mask = np.zeros((n_pairs, n_pix), dtype=bool)

    for s in range(0, n_pix, chunk):
        sl = slice(s, min(s + chunk, n_pix))
        ph = phase[:, sl]
        cnt_bad = np.zeros((n_pairs, ph.shape[1]), dtype=np.int16)
        cnt_val = np.zeros((n_pairs, ph.shape[1]), dtype=np.int16)
        for li, (a, b, c) in enumerate(triplets):
            clo = ph[a] + ph[b] - ph[c]
            ok = np.isfinite(clo)
            err = ok & (np.abs(clo) > np.pi)
            v = clo[ok]
            sum_sq[li] += float(np.sum(v.astype(np.float64) ** 2))
            n_valid[li] += v.size
            n_err[li] += int(err.sum())
            small = v[np.abs(v) <= np.pi]
            sum_small[li] += float(np.sum(small, dtype=np.float64))
            n_small[li] += small.size
            n_loop_err[sl] += err
            n_loop_valid[sl] += ok
            for k in (a, b, c):
                cnt_bad[k] += err
                cnt_val[k] += ok
        null_mask[:, sl] = (cnt_val > 0) & (cnt_bad == cnt_val)

    with np.errstate(invalid="ignore", divide="ignore"):
        loop_rms = np.sqrt(sum_sq / n_valid)
        loop_err_frac = n_err / n_valid
        loop_bias = sum_small / n_small
    bad_loop = ~(loop_rms <= rms_threshold) | (loop_err_frac > err_frac_threshold)

    in_loop = np.zeros(n_pairs, dtype=int)
    in_bad = np.zeros(n_pairs, dtype=int)
    for li, tri in enumerate(triplets):
        for k in tri:
            in_loop[k] += 1
            in_bad[k] += int(bad_loop[li])
    bad_ifg = (in_loop > 0) & (in_bad == in_loop)
    return LoopResult(
        loop_rms=loop_rms,
        loop_err_frac=loop_err_frac,
        loop_bias=loop_bias,
        bad_loop=bad_loop,
        bad_ifg=bad_ifg,
        no_loop_ifg=in_loop == 0,
        n_loop_err=n_loop_err,
        n_loop_valid=n_loop_valid,
        null_mask=null_mask,
    )
