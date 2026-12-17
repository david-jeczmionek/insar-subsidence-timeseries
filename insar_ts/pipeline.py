"""Processing stages: fetch -> process -> fit -> sensitivity -> validate -> figures.

Large arrays live in the data directory (outside the repo); small tables and
JSON summaries are written to ``results/`` and committed.

The stages live in their own modules: ``common`` (JSON output, rounding, the crop
grid, site masks), ``stage_fetch``, ``runs`` (run specifications and loading a
run's stack), ``stage_process`` (the SBAS inversion) and ``stage_fit`` (trajectory
model, maps and summaries); ``sensitivity`` and ``validation`` hold the later
stages. This module re-exports the first three stages under their old names.
"""

from __future__ import annotations

from .common import (
    _json_default,
    _round,
    _write_json,
    grid_coords,
    in_period,
    load_frame_meta,
    site_mask,
)
from .runs import (
    NETWORK_VARIANTS,
    RunSpec,
    load_gacos,
    load_stack,
    network_rows,
    selected_network,
)
from .stage_fetch import coverage_rejections, fetch, select_until_stable, transient_failures
from .stage_fit import (
    GAP_CLASSES,
    _bootstrap_diagnostics,
    _pixel_area_km2,
    _point_series,
    _rates_by_year,
    _vertical_tail,
    fit_run,
)
from .stage_process import process

__all__ = [
    "GAP_CLASSES",
    "NETWORK_VARIANTS",
    "RunSpec",
    "_bootstrap_diagnostics",
    "_json_default",
    "_pixel_area_km2",
    "_point_series",
    "_rates_by_year",
    "_round",
    "_vertical_tail",
    "_write_json",
    "coverage_rejections",
    "fetch",
    "fit_run",
    "grid_coords",
    "in_period",
    "load_frame_meta",
    "load_gacos",
    "load_stack",
    "network_rows",
    "process",
    "select_until_stable",
    "selected_network",
    "site_mask",
    "transient_failures",
]
