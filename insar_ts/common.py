"""Helpers shared by the processing stages: JSON output, rounding, the crop grid and site masks."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from .config import Config
from .network import parse_pair


def _write_json(path: Path, obj) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=2, default=_json_default) + "\n")


def _json_default(o):
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    return str(o)


def _round(x, nd=2):
    return (
        None if x is None or not np.isfinite(x) else round(float(x), nd) + 0.0
    )  # + 0.0 turns -0.0 into 0.0


def in_period(cfg: Config, pair: str) -> bool:
    a, b = parse_pair(pair)
    return cfg.start <= a and b <= cfg.end


def load_frame_meta(cfg: Config) -> dict:
    z = np.load(cfg.data_dir / "frame_meta.npz")
    meta = json.loads(str(z["meta"]))
    out = {k: z[k] for k in ("E", "N", "U", "hgt")}
    out["transform"] = meta["transform"]
    out["footprint"] = out["U"] > 0
    return out


def grid_coords(transform: list[float], shape: tuple[int, int]) -> tuple[np.ndarray, np.ndarray]:
    """Pixel-centre lon (cols) and lat (rows) of the crop."""
    a, b, c, d, e, f = transform
    lon = c + a * (np.arange(shape[1]) + 0.5)
    lat = f + e * (np.arange(shape[0]) + 0.5)
    return lon, lat


def site_mask(lon: np.ndarray, lat: np.ndarray, site, radius_m: float | None = None) -> np.ndarray:
    """Boolean mask of a square box (half_size_deg) or a disc (radius_m) around a site."""
    LON, LAT = np.meshgrid(lon, lat)
    if radius_m is None:
        h = site.half_size_deg
        return (np.abs(LON - site.lon) <= h) & (np.abs(LAT - site.lat) <= h)
    dx = (LON - site.lon) * 111_320 * np.cos(np.radians(site.lat))
    dy = (LAT - site.lat) * 110_540
    return dx**2 + dy**2 <= radius_m**2
