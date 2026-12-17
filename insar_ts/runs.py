"""Run specifications (network variant, reference, corrections) and loading a run's stack."""

from __future__ import annotations

import csv
from dataclasses import dataclass

import numpy as np

from .config import Config
from .network import Network

NETWORK_VARIANTS = ("full", "short_only", "no_6day", "short_only_no_6day")


@dataclass
class RunSpec:
    name: str
    reference: str
    gacos: bool = True
    network: str = "short_only"  # one of NETWORK_VARIANTS


def network_rows(rows: list[dict], variant: str) -> list[dict]:
    """Pairs of a network variant from the selected rows of ``network_pairs.csv``.

    ``full`` = short pairs (6-48 d) + ~1-year pairs, ``short_only`` drops the
    1-year pairs, ``*no_6day`` additionally drops the 6-day pairs.
    """
    if variant not in NETWORK_VARIANTS:
        raise ValueError(variant)
    if variant.startswith("short_only"):
        rows = [r for r in rows if r["kind"] == "short"]
    if variant.endswith("no_6day"):
        rows = [r for r in rows if int(r["dt_days"]) > 6]
    return rows


def selected_network(cfg: Config, variant: str = "full") -> Network:
    with open(cfg.results_dir / "network_pairs.csv") as fh:
        rows = network_rows([r for r in csv.DictReader(fh) if r["selected"] == "1"], variant)
    return Network.from_names([r["pair"] for r in rows], [r["kind"] for r in rows])


def load_stack(cfg: Config, net: Network) -> tuple[np.ndarray, np.ndarray]:
    """unw [rad] and coherence [0-1] stacks, (n_pairs, H, W), NaN/0 where missing."""
    unw, coh = [], []
    for p in net.names:
        z = np.load(cfg.data_dir / "ifg" / f"{p}.npz")
        u = z["unw"].astype(np.float32)
        u[u == 0] = np.nan
        unw.append(u)
        coh.append(z["cc"].astype(np.float32) / 255.0)
    return np.stack(unw), np.stack(coh)


def load_gacos(cfg: Config, net: Network) -> dict[str, np.ndarray]:
    out = {}
    for e in net.epochs:
        f = cfg.data_dir / "gacos" / f"{e:%Y%m%d}.npz"
        if f.exists():
            a = np.load(f)["sltd"]
            if a.size:
                a = a.astype(np.float32)
                a[a == 0] = np.nan
                out[f"{e:%Y%m%d}"] = a
    return out
