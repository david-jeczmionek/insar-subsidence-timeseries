"""Sensitivity runs, the 1-year-pair cycle check and comparison with published Mexico City rates.

The code lives in ``sensitivity`` (the sensitivity runs) and ``validation`` (the
checks and the published comparison); this module re-exports both under their old
names.
"""

from __future__ import annotations

from .sensitivity import (
    _DROP_6DAY,
    _TOGGLE_ANNUAL,
    _gacos_complete,
    annual_pair_runs,
    annual_toggle,
    sensitivity,
    sensitivity_specs,
)
from .validation import (
    AREAS,
    HEIGHT_BANDS_M,
    PUBLISHED,
    RESID_BINS,
    _area_peak,
    _circular_mean_doy,
    annual_pair_cycles,
    gacos_by_elevation,
    nan_median_filter,
    network_summary,
    stripe_check,
    validate,
)

__all__ = [
    "AREAS",
    "HEIGHT_BANDS_M",
    "PUBLISHED",
    "RESID_BINS",
    "_DROP_6DAY",
    "_TOGGLE_ANNUAL",
    "_area_peak",
    "_circular_mean_doy",
    "_gacos_complete",
    "annual_pair_cycles",
    "annual_pair_runs",
    "annual_toggle",
    "gacos_by_elevation",
    "nan_median_filter",
    "network_summary",
    "sensitivity",
    "sensitivity_specs",
    "stripe_check",
    "validate",
]
