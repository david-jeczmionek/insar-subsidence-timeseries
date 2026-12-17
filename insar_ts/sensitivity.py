"""Sensitivity runs: the run specifications that vary one choice each, and running them."""

from __future__ import annotations

import csv
import json

import numpy as np

from .common import _round, grid_coords, load_frame_meta, site_mask
from .config import Config
from .runs import RunSpec, load_gacos, selected_network
from .stage_fit import fit_run
from .stage_process import process

# Network variant with the ~1-year pairs toggled, and with the 6-day pairs dropped.
_TOGGLE_ANNUAL = {
    "short_only": "full",
    "full": "short_only",
    "short_only_no_6day": "no_6day",
    "no_6day": "short_only_no_6day",
}
_DROP_6DAY = {"short_only": "short_only_no_6day", "full": "no_6day"}


def annual_toggle(primary: RunSpec) -> RunSpec:
    """The sensitivity run that adds (or removes) the ~1-year pairs relative to the primary network."""
    alt = _TOGGLE_ANNUAL[primary.network]
    name = "with_annual" if alt in ("full", "no_6day") else "short_only"
    return RunSpec(name, primary.reference, primary.gacos, alt)


def annual_pair_runs(primary: RunSpec) -> tuple[str, str]:
    """(run that contains the 1-year pairs, run without them) for the cycle check."""
    alt = annual_toggle(primary)
    return (alt.name, primary.name) if alt.name == "with_annual" else (primary.name, alt.name)


def sensitivity_specs(references, primary: RunSpec) -> list[RunSpec]:
    """Primary first, then one run per changed choice (reference, 1-year pairs, 6-day pairs, GACOS)."""
    runs = [primary]
    for key in references:
        if key != primary.reference:
            runs.append(RunSpec(f"ref_{key}", key, primary.gacos, primary.network))
    runs.append(annual_toggle(primary))
    if primary.network in _DROP_6DAY:
        runs.append(
            RunSpec("no_6day", primary.reference, primary.gacos, _DROP_6DAY[primary.network])
        )
    # last, so a GACOS download still running in parallel has time to finish
    runs.append(
        RunSpec(
            "gacos_off" if primary.gacos else "gacos_on",
            primary.reference,
            not primary.gacos,
            primary.network,
        )
    )
    return runs


def sensitivity(cfg: Config, primary: RunSpec) -> None:
    """Re-run processing with one choice changed at a time and compare velocity maps."""
    runs = sensitivity_specs(cfg.references, primary)
    base = np.load(cfg.data_dir / "runs" / primary.name / "maps.npz")
    # pixels whose valid pairs leave gaps in the primary run (bridged by the NSBAS line)
    gap = np.load(cfg.data_dir / "runs" / primary.name / "timeseries.npz")["n_gap"] > 0
    fm = load_frame_meta(cfg)
    lon, lat = grid_coords(fm["transform"], fm["U"].shape)
    rows = []
    for spec in runs:
        if spec.gacos and not primary.gacos and not _gacos_complete(cfg):
            print("GACOS delays incomplete for this network: GACOS sensitivity run skipped")
            continue
        if spec.name != primary.name:
            process(cfg, spec)
            fit_run(cfg, spec)
        m = np.load(cfg.data_dir / "runs" / spec.name / "maps.npz")
        pj = json.loads((cfg.results_dir / "runs" / f"{spec.name}_process.json").read_text())
        fj = json.loads((cfg.results_dir / "runs" / f"{spec.name}_fit.json").read_text())
        common = np.isfinite(m["v_vert"]) & np.isfinite(base["v_vert"])
        dv = (m["v_vert"] - base["v_vert"])[common]
        off = float(np.median(dv))
        g = gap[common]
        z = (
            np.abs(dv - off) / base["v_vert_sigma_formal"][common]
        )  # change in units of the primary run's formal sigma
        row = {
            "run": spec.name,
            "reference": spec.reference,
            "gacos": int(spec.gacos),
            "network": spec.network,
            "pairs_used": pj["pairs_used"],
            "epochs_used": pj["epochs_used"],
            "pixels": fj["pixels"],
            "pixels_common": int(common.sum()),
            "dv_vert_median": _round(off, 1),
            "dv_vert_p95_abs_after_offset": _round(np.percentile(np.abs(dv - off), 95), 1),
            "dv_vert_p95_abs_after_offset_no_gap_pixels": _round(
                np.percentile(np.abs(dv[~g] - off), 95), 1
            ),
            "dv_vert_p95_abs_after_offset_gap_pixels": _round(
                np.percentile(np.abs(dv[g] - off), 95), 1
            )
            if g.any()
            else None,
            "dv_over_sigma_formal_p95_no_gap_pixels": _round(np.percentile(z[~g], 95), 2),
            "dv_over_sigma_formal_p95_gap_pixels": _round(np.percentile(z[g], 95), 2)
            if g.any()
            else None,
            "dv_vert_rms": _round(np.sqrt(np.mean(dv**2)), 1),
            "v_vert_p0.1": fj["v_vert_mm_yr_p0.1"],
            "sigma_boot_median_los": fj["sigma_boot_median"],
            "resid_std_median_mm": fj["resid_std_median_mm"],
        }
        for key, site in cfg.points.items():
            sel = site_mask(lon, lat, site, radius_m=250) & np.isfinite(m["v_vert"])
            row[f"v_vert_{key}"] = _round(np.median(m["v_vert"][sel]), 1) if sel.any() else None
        rows.append(row)
        print(row, flush=True)
    with open(cfg.results_dir / "sensitivity.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def _gacos_complete(cfg: Config) -> bool:
    net = selected_network(cfg)
    return len(load_gacos(cfg, net)) == net.n_epochs
