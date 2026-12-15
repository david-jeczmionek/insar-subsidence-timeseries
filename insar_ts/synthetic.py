"""Synthetic interferogram stacks with known velocity and seasonal terms (for tests)."""

from __future__ import annotations

from dataclasses import dataclass
from datetime import date, timedelta

import numpy as np

from .network import Network, decimal_year, pair_name, parse_pair, select_pairs


@dataclass
class SyntheticStack:
    net: Network
    disp: np.ndarray  # (n_pairs, n_pix) interferometric displacement [mm]
    cum_true: np.ndarray  # (n_epochs, n_pix) true displacement relative to first epoch [mm]
    velocity: np.ndarray  # (n_pix,) [mm/yr]
    sin: np.ndarray  # (n_pix,) [mm]
    cos: np.ndarray  # (n_pix,) [mm]


def make_epochs(
    start: date, n: int, step_days: int = 6, gap: tuple[int, int] | None = None
) -> list[date]:
    """Regular epochs; ``gap=(k, m)`` removes epochs k..k+m-1 to create a hole."""
    eps = [start + timedelta(days=step_days * k) for k in range(n)]
    if gap is not None:
        k, m = gap
        eps = eps[:k] + eps[k + m :]
    return eps


def make_stack(
    epochs: list[date],
    n_pix: int = 400,
    noise_mm: float = 1.0,
    seed: int = 0,
    n_short: int = 3,
    short_max_days: int = 48,
    break_network_after: int | None = None,
) -> SyntheticStack:
    """Build an interferogram stack for pixels with random linear + seasonal motion.

    ``break_network_after=k`` removes every pair spanning epoch k -> k+1, so the
    network has two disconnected components (the case the NSBAS constraint is for).
    """
    rng = np.random.default_rng(seed)
    names = [pair_name(a, b) for i, a in enumerate(epochs) for b in epochs[i + 1 : i + 1 + n_short]]
    names = [
        n for n, (a, b) in zip(names, map(parse_pair, names)) if (b - a).days <= short_max_days
    ]
    # add some ~annual pairs as in the real network
    long = [pair_name(a, b) for a in epochs[::4] for b in epochs if 350 <= (b - a).days <= 380]
    sel, kinds = select_pairs(
        names + long, n_short=n_short, short_max_days=short_max_days, long_tolerance_days=15
    )
    net = Network.from_names(sel, kinds)
    if break_network_after is not None:
        k = break_network_after
        keep = np.array([not (i <= k < j) for i, j in net.pairs])
        net = Network(
            net.epochs,
            [p for p, ok in zip(net.pairs, keep) if ok],
            [c for c, ok in zip(net.kind, keep) if ok],
        )
    t = np.array([decimal_year(d) for d in net.epochs])
    v = rng.uniform(-300, 20, n_pix)
    A = rng.uniform(-10, 10, n_pix)
    B = rng.uniform(-10, 10, n_pix)
    model = (
        (t - t[0])[:, None] * v
        + np.sin(2 * np.pi * t)[:, None] * A
        + np.cos(2 * np.pi * t)[:, None] * B
    )
    cum = model - model[0]
    noise = rng.normal(
        0, noise_mm, cum.shape
    )  # per-epoch noise, shared by every pair using the epoch
    obs = cum + noise
    disp = np.array([obs[j] - obs[i] for i, j in net.pairs])
    return SyntheticStack(net, disp, cum, v, A, B)
