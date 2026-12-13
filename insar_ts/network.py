"""Small-baseline interferogram network: pair selection, design matrix, loops, gaps.

Epochs are kept as ``datetime.date`` objects and pairs as (primary, secondary)
index tuples into the sorted epoch list. Everything downstream (loop closure,
inversion, plotting) works on indices, so this module is the single place where
dates are turned into numbers.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from datetime import date

import numpy as np

PairName = str  # "YYYYMMDD_YYYYMMDD"


def parse_date(s: str) -> date:
    return date(int(s[:4]), int(s[4:6]), int(s[6:8]))


def parse_pair(name: PairName) -> tuple[date, date]:
    a, b = name.split("_")
    return parse_date(a), parse_date(b)


def pair_name(d1: date, d2: date) -> PairName:
    return f"{d1:%Y%m%d}_{d2:%Y%m%d}"


def decimal_year(d: date) -> float:
    """Calendar-aware decimal year, so seasonal phase maps to day of year."""
    start = date(d.year, 1, 1)
    length = (date(d.year + 1, 1, 1) - start).days
    return d.year + (d - start).days / length


@dataclass
class Network:
    epochs: list[date]
    pairs: list[tuple[int, int]]
    kind: list[str] = field(default_factory=list)  # "short" / "long" per pair, for plots

    def __post_init__(self) -> None:
        if sorted(self.epochs) != list(self.epochs):
            raise ValueError("epochs must be sorted")
        for i, j in self.pairs:
            if not 0 <= i < j < len(self.epochs):
                raise ValueError(f"bad pair index ({i}, {j})")
        if not self.kind:
            self.kind = ["short"] * len(self.pairs)

    @classmethod
    def from_names(cls, names: list[PairName], kinds: list[str] | None = None) -> "Network":
        dates = sorted({d for n in names for d in parse_pair(n)})
        index = {d: k for k, d in enumerate(dates)}
        pairs = [(index[a], index[b]) for a, b in map(parse_pair, names)]
        return cls(dates, pairs, list(kinds) if kinds else [])

    @property
    def n_epochs(self) -> int:
        return len(self.epochs)

    @property
    def n_pairs(self) -> int:
        return len(self.pairs)

    @property
    def names(self) -> list[PairName]:
        return [pair_name(self.epochs[i], self.epochs[j]) for i, j in self.pairs]

    @property
    def t(self) -> np.ndarray:
        """Epoch times in decimal years."""
        return np.array([decimal_year(d) for d in self.epochs])

    @property
    def dt_days(self) -> np.ndarray:
        return np.array([(self.epochs[j] - self.epochs[i]).days for i, j in self.pairs])

    def subset(self, keep: np.ndarray) -> "Network":
        """Keep a subset of pairs; epochs no longer used by any pair are dropped."""
        keep = np.asarray(keep, dtype=bool)
        names = [n for n, k in zip(self.names, keep) if k]
        kinds = [c for c, k in zip(self.kind, keep) if k]
        return Network.from_names(names, kinds)

    def increment_matrix(self) -> np.ndarray:
        """SBAS design matrix G (n_pairs x n_epochs-1).

        Unknowns are the displacement increments between consecutive epochs,
        so a pair (i, j) is the sum of increments i..j-1 (Berardino et al. 2002).
        """
        G = np.zeros((self.n_pairs, self.n_epochs - 1))
        for k, (i, j) in enumerate(self.pairs):
            G[k, i:j] = 1.0
        return G

    def components(self) -> list[list[int]]:
        """Connected components of the epoch graph (union-find)."""
        parent = list(range(self.n_epochs))

        def find(a: int) -> int:
            while parent[a] != a:
                parent[a] = parent[parent[a]]
                a = parent[a]
            return a

        for i, j in self.pairs:
            ri, rj = find(i), find(j)
            if ri != rj:
                parent[rj] = ri
        groups: dict[int, list[int]] = {}
        for e in range(self.n_epochs):
            groups.setdefault(find(e), []).append(e)
        return sorted(groups.values(), key=lambda g: g[0])

    def gaps(self) -> np.ndarray:
        """Indices of increments (k -> k+1) not spanned by any pair.

        A gap splits the time series into blocks with unknown relative offset;
        the NSBAS temporal constraint is what bridges them.
        """
        covered = self.increment_matrix().sum(axis=0) > 0
        return np.flatnonzero(~covered)

    def triplets(self) -> np.ndarray:
        """All loops (ij, jk, ik) present in the network, as rows of pair indices.

        Closure of loop = phi_ij + phi_jk - phi_ik, which is zero for consistent
        unwrapping and a multiple of 2*pi where one of the three is mis-unwrapped.
        """
        lookup = {p: k for k, p in enumerate(self.pairs)}
        out = []
        by_primary: dict[int, list[int]] = {}
        for i, j in self.pairs:
            by_primary.setdefault(i, []).append(j)
        for i, js in by_primary.items():
            for j in js:
                for k in by_primary.get(j, []):
                    if (i, k) in lookup:
                        out.append((lookup[(i, j)], lookup[(j, k)], lookup[(i, k)]))
        return np.array(out, dtype=int).reshape(-1, 3)


def select_pairs(
    available: list[PairName],
    n_short: int = 3,
    short_max_days: int = 48,
    long_target_days: int = 365,
    long_tolerance_days: int = 24,
    long_every: int = 4,
    long_per_epoch: int = 2,
) -> tuple[list[PairName], list[str]]:
    """Pick a small-baseline network from the pairs LiCSAR has processed.

    Short pairs: each epoch to its next ``n_short`` epochs (6/12/18 d when S1A+B
    were both flying). Long pairs: every ``long_every``-th epoch gets up to
    ``long_per_epoch`` pairs closest to one year. One-year pairs have both ends in
    the same season and are less affected by the phase bias ("fading signal")
    of short multilooked pairs, which makes them a check on the long-term rate.
    Taking two per epoch to adjacent secondaries creates loops (i, j1, j2), but
    every such loop has two 1-year legs, so an unwrapping error shared by both
    closes to zero. Over fast subsidence they can be short by whole fringes;
    the Mexico City primary run therefore leaves them out (see README).
    """
    parsed = sorted((parse_pair(n), n) for n in available)
    by_primary: dict[date, list[tuple[int, PairName, date]]] = {}
    for (d1, d2), n in parsed:
        by_primary.setdefault(d1, []).append(((d2 - d1).days, n, d2))

    epochs = sorted({d for (d1, d2), _ in parsed for d in (d1, d2)})
    chosen: dict[PairName, str] = {}
    for d1 in epochs:
        cands = sorted(c for c in by_primary.get(d1, []) if c[0] <= short_max_days)
        for _, n, _ in cands[:n_short]:
            chosen[n] = "short"
    for e, d1 in enumerate(epochs):
        if e % long_every:
            continue
        cands = [
            (abs(dt - long_target_days), dt, n)
            for dt, n, _ in by_primary.get(d1, [])
            if abs(dt - long_target_days) <= long_tolerance_days
        ]
        for _, _, n in sorted(cands)[:long_per_epoch]:
            chosen.setdefault(n, "long")
    names = sorted(chosen)
    return names, [chosen[n] for n in names]
