"""Run configuration (TOML) and data/result locations."""

from __future__ import annotations

import os
import tomllib
from dataclasses import dataclass
from datetime import date
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent


@dataclass
class Site:
    key: str
    label: str
    lon: float
    lat: float
    half_size_deg: float = 0.0


@dataclass
class Config:
    raw: dict
    frame: str
    wavelength_m: float
    bbox: tuple[float, float, float, float]  # west, south, east, north
    start: date
    end: date
    references: dict[str, Site]
    primary_reference: str
    points: dict[str, Site]
    data_dir: Path
    results_dir: Path
    figures_dir: Path

    def section(self, name: str) -> dict:
        return self.raw.get(name, {})

    @property
    def mm_per_rad(self) -> float:
        """Millimetres of LOS displacement per radian of two-way phase: lambda / (4 pi), positive.

        The sign is applied where phase becomes displacement (stage_process:
        ``disp = -phase * mm_per_rad``), following LiCSBAS: positive = towards the
        satellite (uplift), so subsidence is negative.
        """
        import math

        return self.wavelength_m * 1000.0 / (4 * math.pi)


def load(path: str | Path) -> Config:
    path = Path(path)
    raw = tomllib.loads(path.read_text())
    a = raw["aoi"]
    refs = {
        k: Site(k, v["label"], v["lon"], v["lat"], v.get("half_size_deg", 0.005))
        for k, v in raw["references"].items()
    }
    pts = {k: Site(k, v["label"], v["lon"], v["lat"]) for k, v in raw["points"].items()}
    data_root = Path(
        os.environ.get("INSAR_TS_DATA", Path.home() / "data" / "insar-subsidence-timeseries")
    )
    return Config(
        raw=raw,
        frame=raw["frame"]["id"],
        wavelength_m=raw["frame"]["wavelength_m"],
        bbox=(a["west"], a["south"], a["east"], a["north"]),
        start=date.fromisoformat(raw["period"]["start"]),
        end=date.fromisoformat(raw["period"]["end"]),
        references=refs,
        primary_reference=raw["reference"]["primary"],
        points=pts,
        data_dir=data_root / raw["frame"]["id"],
        results_dir=REPO / "results",
        figures_dir=REPO / "docs" / "images",
    )
