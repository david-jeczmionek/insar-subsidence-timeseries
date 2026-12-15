"""Sensitivity runs, the 1-year-pair cycle check and comparison with published Mexico City rates."""

from __future__ import annotations

import csv
import json
import warnings
from types import SimpleNamespace

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view

from .config import Config
from .model import fit_wls
from .network import decimal_year, parse_date
from .pipeline import (
    RunSpec,
    _round,
    _write_json,
    fit_run,
    grid_coords,
    load_frame_meta,
    process,
    site_mask,
)

# Published values used for comparison (vertical, mm/yr; negative = subsidence).
PUBLISHED = {
    "cigna_tapete_2021": {
        "citation": "Cigna, F. & Tapete, D. (2021). Present-day land subsidence rates, surface faulting hazard and risk "
        "in Mexico City with 2014-2020 Sentinel-1 IW InSAR. Remote Sensing of Environment 253, 112161. "
        "doi:10.1016/j.rse.2020.112161",
        "period": "2014-2020",
        "data": "Sentinel-1 IW, >300 scenes, parallel SBAS, 3D deformation field (vertical V_U and east-west)",
        "values": {
            "peak_nezahualcoyotl": -387.0,
            "peak_gam_venustiano_carranza": -320.0,
            "peak_iztapalapa": -391.0,
            "cathedral_up_to": -88.0,
            "east_west_within_bowls_up_to_abs": 50.0,
            "nezahualcoyotl_2019_2020_mm_per_month": -30.0,
        },
    },
    "chaussard_2014": {
        "citation": "Chaussard, E., Wdowinski, S., Cabral-Cano, E. & Amelung, F. (2014). Land subsidence in central "
        "Mexico detected by ALOS InSAR time-series. Remote Sensing of Environment 140, 94-106. "
        "doi:10.1016/j.rse.2013.08.038",
        "period": "2007-2011",
        "data": "ALOS PALSAR (L-band) ascending, SBAS, vertical = LOS / cos(34.3 deg)",
        "values": {"mexico_city_linear_vertical_over": -300.0, "precision": 10.0},
    },
}

# Areas for the comparison: discs around a centre (lon, lat, radius m). These
# approximate the boroughs named in Cigna & Tapete (2021); peaks are compared.
AREAS = {
    "nezahualcoyotl": (-99.015, 19.400, 3000),
    "venustiano_carranza_airport": (-99.085, 19.430, 2500),
    "iztapalapa": (-99.060, 19.355, 3500),
}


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
    from .pipeline import load_gacos, selected_network

    net = selected_network(cfg)
    return len(load_gacos(cfg, net)) == net.n_epochs


def nan_median_filter(v: np.ndarray, size: int = 5) -> np.ndarray:
    """Median over a size x size window that ignores NaN; NaN where less than half the window is valid.

    scipy.ndimage.median_filter is undefined with NaN input and returns wrong
    values next to coherence gaps, which is where the fastest pixels are.
    """
    h = size // 2
    win = sliding_window_view(np.pad(v, h, mode="edge"), (size, size)).reshape(
        *v.shape, size * size
    )
    n_ok = np.isfinite(win).sum(axis=-1)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)  # all-NaN windows
        med = np.nanmedian(win, axis=-1)
    return np.where(n_ok >= (size * size + 1) // 2, med, np.nan)


def _area_peak(v: np.ndarray, lon, lat, area) -> dict:
    """Peak (most negative) rate in a disc: raw minimum and minimum of a 5x5 median filter."""
    lo, la, r = area
    sel = site_mask(lon, lat, SimpleNamespace(lon=lo, lat=la), radius_m=r)
    smooth = nan_median_filter(v, 5)
    ok = sel & np.isfinite(v) & np.isfinite(smooth)
    return {
        "min_raw": _round(np.min(v[ok]), 1),
        "min_median5x5": _round(np.min(smooth[ok]), 1),
        "p1": _round(np.percentile(v[ok], 1), 1),
        "pixels": int(ok.sum()),
        "valid_fraction_in_disc": _round(np.isfinite(v[sel]).mean(), 3),
    }


RESID_BINS = np.round(np.arange(-2.5, 4.5001, 0.05), 3)


def annual_pair_cycles(
    cfg: Config, run: str, ref_run: str, fast_v_los: float = -150.0
) -> dict | None:
    """Residuals of the 1-year pairs against the short-pair-only time series, in fringes (lambda / 2).

    ``run`` contains the 1-year pairs, ``ref_run`` is the short-pair-only run.
    Every loop through a 1-year pair has two 1-year legs, so an unwrapping error
    shared by both closes to zero and passes the loop check; the short-only run
    is an independent prediction for the same dates. A residual that is a whole
    number of fringes is an unwrapping error in the 1-year pair; a phase bias in
    the short pairs would not be quantised, so the part left after removing whole
    fringes indicates the size of any bias between the short-pair chain and the
    1-year pairs (together with noise).
    Positive residual = the 1-year pair shows less subsidence.
    """
    rdir = cfg.data_dir / "runs"
    if not (rdir / ref_run / "timeseries.npz").exists():
        return None
    zp = np.load(rdir / run / "timeseries.npz")
    zs = np.load(rdir / ref_run / "timeseries.npz")
    vp = np.load(rdir / run / "maps.npz")["v_los"]
    vs = np.load(rdir / ref_run / "maps.npz")["v_los"]
    ref = zp["ref_mask"]
    coh_min = cfg.section("mask")["coherence_min"]
    fringe = cfg.wavelength_m * 1000.0 / 2
    epoch_index = {str(e): k for k, e in enumerate(zs["epochs"])}

    both = np.isfinite(vp) & np.isfinite(vs)
    classes = {"fast": both & (vs < fast_v_los), "slow": both & (np.abs(vs) < 20)}
    resid = {k: [] for k in classes}
    n_valid_annual = np.zeros(vs.shape, dtype=int)
    compared = 0
    for pair, kind in zip(zp["pairs"], zp["kinds"]):
        a, b = str(pair).split("_")
        if kind != "long" or a not in epoch_index or b not in epoch_index:
            continue
        z = np.load(cfg.data_dir / "ifg" / f"{pair}.npz")
        unw = z["unw"].astype(np.float64)
        unw[(unw == 0) | (z["cc"] / 255.0 < coh_min)] = np.nan
        unw -= np.nanmedian(unw[ref])
        pred = zs["cum"][epoch_index[b]] - zs["cum"][epoch_index[a]]
        r = (-unw * cfg.mm_per_rad - pred) / fringe
        n_valid_annual += np.isfinite(r)
        for k, m in classes.items():
            resid[k].append(r[m & np.isfinite(r)])
        compared += 1

    out = {
        "run": run,
        "reference_run": ref_run,
        "fringe_mm": _round(fringe, 2),
        "annual_pairs_compared": compared,
        "fast_class": f"v_los({ref_run}) < {fast_v_los} mm/yr",
        "slow_class": f"|v_los({ref_run})| < 20 mm/yr",
        "classes": {},
    }
    hist = {}
    for k, lst in resid.items():
        r = np.concatenate(lst) if lst else np.array([])
        if r.size == 0:
            continue
        near = np.round(r)
        hist[k] = np.histogram(r, RESID_BINS)[0] / r.size
        out["classes"][k] = {
            "pixels": int(classes[k].sum()),
            "pixel_pair_values": int(r.size),
            "median_valid_annual_pairs_per_pixel": _round(np.median(n_valid_annual[classes[k]]), 1),
            "median_residual_fringes": _round(np.median(r), 3),
            "fraction_by_nearest_whole_fringe": {
                str(int(c)): _round(np.mean(near == c), 3) for c in range(-2, 8)
            },
            "fraction_within_quarter_fringe_of_whole": _round(np.mean(np.abs(r - near) < 0.25), 3),
            "median_residual_after_whole_fringes_removed_mm": _round(
                np.median(r - near) * fringe, 2
            ),
            "v_los_run_minus_reference_run_median": _round(np.median((vp - vs)[classes[k]]), 1),
        }
    if hist:
        with open(cfg.results_dir / "annual_pair_residuals.csv", "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["bin_lo_fringes", "bin_hi_fringes", *(f"fraction_{k}" for k in hist)])
            for i in range(len(RESID_BINS) - 1):
                w.writerow(
                    [
                        RESID_BINS[i],
                        RESID_BINS[i + 1],
                        *(round(float(h[i]), 5) for h in hist.values()),
                    ]
                )
    return out


def network_summary(cfg: Config, run: str = "primary", fast_v_los: float = -150.0) -> dict:
    """Connectivity of a run's network and how much of each pixel's series the NSBAS line bridges."""
    from .network import Network
    from .pipeline import selected_network

    pj = json.loads((cfg.results_dir / "runs" / f"{run}_process.json").read_text())
    z = np.load(cfg.data_dir / "runs" / run / "timeseries.npz")
    v = np.load(cfg.data_dir / "runs" / run / "maps.npz")["v_los"]
    net = Network.from_names([str(p) for p in z["pairs"]], [str(k) for k in z["kinds"]])
    full = selected_network(cfg, "full")
    lost = sorted(set(full.epochs) - set(net.epochs))
    good = np.isfinite(v)
    out = {
        "run": run,
        "network": pj["network"],
        "pairs_used": net.n_pairs,
        "epochs_used": net.n_epochs,
        "first_epoch": f"{net.epochs[0]:%Y-%m-%d}",
        "last_epoch": f"{net.epochs[-1]:%Y-%m-%d}",
        "pair_dt_days_counts": {
            str(int(d)): int(c) for d, c in zip(*np.unique(net.dt_days, return_counts=True))
        },
        "max_epoch_interval_days": int(np.max(np.diff([e.toordinal() for e in net.epochs]))),
        "components": len(net.components()),
        "network_gaps": net.gaps().tolist(),
        "min_pairs_per_increment": int(net.increment_matrix().sum(axis=0).min()),
        "epochs_of_full_selection_not_in_network": [f"{e:%Y-%m-%d}" for e in lost],
        "loops": {
            k: pj.get(k)
            for k in (
                "loops_pass1",
                "loops_bad_pass1",
                "pairs_dropped_loop",
                "pairs_no_loop",
                "loops_pass2",
                "loop_rms_median_rad",
                "loop_rms_p95_rad",
                "pixel_pairs_nulled_fraction",
                "loop_bias_median_rad_by_long_leg_days",
            )
        },
        "pixels": {},
    }
    if "gap_days" not in z:
        return out
    for name, sel in (("all", good), ("fast", good & (v < fast_v_los))):
        gd = z["gap_days"][sel]
        has = z["n_gap"][sel] > 0
        out["pixels"][name] = {
            "pixels": int(sel.sum()),
            "fraction_with_gaps": _round(np.mean(has), 3),
            "gap_days_median_where_gaps": _round(np.median(gd[has]), 1) if has.any() else None,
            "gap_days_p95_where_gaps": _round(np.percentile(gd[has], 95), 1) if has.any() else None,
        }
    out["pixels"]["fast"]["class"] = f"v_los({run}) < {fast_v_los} mm/yr"
    return out


HEIGHT_BANDS_M = (
    (2200, 2300),
    (2300, 2400),
    (2400, 2500),
    (2500, 2700),
    (2700, 3000),
    (3000, 4000),
)


def _circular_mean_doy(doy: np.ndarray, amp: np.ndarray) -> tuple[float, float]:
    """Amplitude-weighted circular mean of peak days and the resultant length (1 = all in phase)."""
    z = np.sum(amp * np.exp(2j * np.pi * doy / 365.25)) / np.sum(amp)
    return float((np.angle(z) / (2 * np.pi)) % 1.0 * 365.25), float(np.abs(z))


def gacos_by_elevation(
    cfg: Config, run: str, other: str, stable_v_los: float = 15.0
) -> dict | None:
    """Seasonal term, residual scatter, sigma and velocity of stable pixels per DEM height band, for two runs.

    A stratified troposphere adds a delay that grows with height above the
    reference and changes with the season, so its signature is a seasonal term
    that grows with height. Frame-wide medians are dominated by the flat basin
    floor and hide it. Per band two amplitudes are given: the median of the
    per-pixel amplitudes (biased high by noise, Rice) and the amplitude fitted
    to the band-median series of pixels without network gaps (noise averages out).
    """
    rdir = cfg.data_dir / "runs"
    if not (rdir / other / "maps.npz").exists():
        return None
    h = load_frame_meta(cfg)["hgt"].astype(np.float64)
    runs = {
        r: (np.load(rdir / r / "maps.npz"), np.load(rdir / r / "timeseries.npz"))
        for r in (run, other)
    }
    m0 = runs[run][0]
    valid = np.isfinite(m0["v_los"]) & (h > 0)
    common = valid & np.isfinite(runs[other][0]["v_los"])
    stable = common & (np.abs(m0["v_los"]) < stable_v_los)
    no_gap = np.logical_and.reduce([z["n_gap"] == 0 for _, z in runs.values()])
    out = {
        "runs": [run, other],
        "stable_class": f"common pixels with |v_los({run})| < {stable_v_los} mm/yr",
        "fraction_of_pixels_below_2400m": _round(np.mean(h[valid] < 2400), 3),
        "note": "resid_std is weighted by each run's own epoch weights; resid_std_unweighted is not",
        "bands": [],
    }
    for lo, hi in HEIGHT_BANDS_M:
        s = stable & (h >= lo) & (h < hi)
        if s.sum() < 50:
            continue
        rec = {"band_m": [lo, hi], "pixels": int(s.sum()), "pixels_no_gap": int((s & no_gap).sum())}
        for r, (m, z) in runs.items():
            amp, doy = m["seasonal_amp"][s], m["peak_doy"][s]
            mean_doy, resultant = _circular_mean_doy(doy, amp)
            t = np.array([decimal_year(parse_date(str(e))) for e in z["epochs"]])
            series = np.median(z["cum"][:, s & no_gap], axis=1)
            f = fit_wls(t, series[:, None], m["weights"])
            band_amp, _ = f.seasonal_amplitude()
            rec[r] = {
                "median_seasonal_amp_mm": _round(np.median(amp), 2),
                "band_median_series_seasonal_amp_mm": _round(band_amp[0], 2),
                "band_median_series_peak_doy": _round(f.peak_day_of_year()[0], 0),
                "amp_weighted_mean_peak_doy": _round(mean_doy, 0),
                "peak_phase_resultant": _round(resultant, 2),
                "median_resid_std_mm": _round(np.median(m["resid_std"][s]), 2),
                "median_resid_std_unweighted_mm": _round(
                    np.median(m["resid_std_unweighted"][s]), 2
                ),
                "median_sigma_boot_mm_yr": _round(np.median(m["v_los_sigma_boot"][s]), 2),
                "median_v_los_mm_yr": _round(np.median(m["v_los"][s]), 2),
            }
        out["bands"].append(rec)
    fm = load_frame_meta(cfg)
    lon, lat = grid_coords(fm["transform"], fm["U"].shape)
    out["dem_height_m"] = {
        **{
            f"reference_{k}": _round(np.median(h[site_mask(lon, lat, r)]), 0)
            for k, r in cfg.references.items()
        },
        **{
            f"point_{k}": _round(np.median(h[site_mask(lon, lat, p, radius_m=250)]), 0)
            for k, p in cfg.points.items()
        },
    }
    return out


def stripe_check(
    cfg: Config, run: str, lat_min: float = 19.33, lon_max: float = -99.15, thresh: float = 0.04
) -> dict:
    """Columns that stand out in the bootstrap/formal sigma ratio map north of ``lat_min``, and what they have in common.

    Faint 1-pixel N-S stripes appear there. For every flagged column this compares the share of valid pixels in
    each interferogram with that of the two neighbouring columns, split by whether the file's geotransform
    matched the frame grid ("same") or was off by half a pixel ("shifted"; the crop is cut by pixel window either way).
    """
    z = np.load(cfg.data_dir / "runs" / run / "timeseries.npz")
    m = np.load(cfg.data_dir / "runs" / run / "maps.npz")
    rows = np.flatnonzero(m["lat"] > lat_min)
    cols = np.flatnonzero(m["lon"] < lon_max)
    ratio = (m["v_los_sigma_boot"] / m["v_los_sigma_formal"])[np.ix_(rows, cols)]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        cm = np.nanmedian(ratio, axis=0)
    smooth = np.convolve(np.pad(cm, 2, mode="edge"), np.ones(5) / 5, "valid")
    flagged = cols[np.flatnonzero(np.abs(cm - smooth) > thresh)]
    coh_min = cfg.section("mask")["coherence_min"]
    dev = {"same": [], "shifted": []}
    for pair in z["pairs"]:
        f = np.load(cfg.data_dir / "ifg" / f"{pair}.npz")
        grid = json.loads(str(f["meta"])).get("grid_unw")
        sub = slice(rows.min(), rows.max() + 1)
        valid = ((f["unw"][sub] != 0) & (f["cc"][sub] / 255.0 >= coh_min)).mean(axis=0)
        nb = (np.roll(valid, 1) + np.roll(valid, -1)) / 2
        if grid in dev:
            dev[grid].append((valid - nb)[flagged])
    v = m["v_los"][np.ix_(rows, cols)]
    return {
        "region": f"lat > {lat_min}, lon < {lon_max}",
        "ratio_deviation_threshold": thresh,
        "flagged_columns": [int(c) for c in flagged],
        "ratio_deviation_median": _round(np.median(np.abs(cm - smooth)[np.isin(cols, flagged)]), 3)
        if flagged.size
        else None,
        "valid_share_minus_neighbours_by_geotransform": {
            k: {"pairs": len(d), "mean_over_flagged_columns": _round(float(np.mean(d)), 4)}
            for k, d in dev.items()
            if d
        },
        "median_abs_column_deviation_v_los_mm_yr_flagged": _round(
            float(
                np.nanmedian(
                    np.abs(
                        np.nanmedian(v, axis=0)
                        - np.convolve(
                            np.pad(np.nanmedian(v, axis=0), 2, mode="edge"), np.ones(5) / 5, "valid"
                        )
                    )[np.isin(cols, flagged)]
                )
            ),
            3,
        )
        if flagged.size
        else None,
    }


def validate(cfg: Config, primary: RunSpec) -> dict:
    run = primary.name
    alt = annual_toggle(primary).name
    fm = load_frame_meta(cfg)
    lon, lat = grid_coords(fm["transform"], fm["U"].shape)
    fj = json.loads((cfg.results_dir / "runs" / f"{run}_fit.json").read_text())
    v = np.load(cfg.data_dir / "runs" / run / "maps.npz")["v_vert"]
    gap = np.load(cfg.data_dir / "runs" / run / "timeseries.npz")["n_gap"] > 0
    ours = {
        "period": f"{cfg.start}..{cfg.end}",
        "aoi_v_vert_min": fj["v_vert_mm_yr_min"],
        "aoi_v_vert_p0.1": fj["v_vert_mm_yr_p0.1"],
        "areas": {k: _area_peak(v, lon, lat, a) for k, a in AREAS.items()},
        "areas_no_gap_pixels": {
            k: _area_peak(np.where(gap, np.nan, v), lon, lat, a) for k, a in AREAS.items()
        },
        "points": {
            k: {
                "v_vert": p["v_vert"],
                "v_vert_sigma_formal": p["v_vert_sigma_formal"],
                "v_vert_sigma_boot": p["v_vert_sigma_boot"],
                "n_pixels": p["n_pixels"],
                "n_pixels_with_gaps": p.get("n_pixels_with_gaps"),
            }
            for k, p in fj["points"].items()
        },
    }
    alt_maps = cfg.data_dir / "runs" / alt / "maps.npz"
    if alt_maps.exists():
        va = np.load(alt_maps)["v_vert"]
        ours[f"areas_{alt}"] = {k: _area_peak(va, lon, lat, a) for k, a in AREAS.items()}
    c = PUBLISHED["cigna_tapete_2021"]["values"]
    comp = [
        ("Peak, Nezahualcoyotl", c["peak_nezahualcoyotl"], "nezahualcoyotl"),
        (
            "Peak, G.A. Madero / V. Carranza (airport area)",
            c["peak_gam_venustiano_carranza"],
            "venustiano_carranza_airport",
        ),
        ("Peak, Iztapalapa", c["peak_iztapalapa"], "iztapalapa"),
    ]
    table = []
    for q, p, area in comp:
        o = ours["areas"][area]["min_median5x5"]
        row = {
            "quantity": q,
            "cigna_tapete_2021_mm_yr": p,
            "this_study_mm_yr": o,
            "difference": _round(o - p, 1),
            "this_study_p1_mm_yr": ours["areas"][area]["p1"],
        }
        if f"areas_{alt}" in ours:
            row[f"this_study_{alt}_mm_yr"] = ours[f"areas_{alt}"][area]["min_median5x5"]
            row[f"this_study_{alt}_p1_mm_yr"] = ours[f"areas_{alt}"][area]["p1"]
        table.append(row)
    o = ours["points"]["centro"]["v_vert"]
    table.append(
        {
            "quantity": "Cathedral (historic centre)",
            "cigna_tapete_2021_mm_yr": c["cathedral_up_to"],
            "this_study_mm_yr": o,
            "difference": _round(o - c["cathedral_up_to"], 1) if o is not None else None,
        }
    )
    out = {
        "published": PUBLISHED,
        "this_study": ours,
        "comparison": table,
        "primary_network": network_summary(cfg, run),
        "annual_pair_cycle_check": annual_pair_cycles(cfg, *annual_pair_runs(primary)),
        "gacos_by_elevation": gacos_by_elevation(
            cfg, run, "gacos_off" if primary.gacos else "gacos_on"
        ),
        "north_stripe_check": stripe_check(cfg, run),
    }
    _write_json(cfg.results_dir / "validation.json", out)
    for r in table:
        print(r)
    print(
        json.dumps(
            {
                k: out[k]
                for k in ("primary_network", "annual_pair_cycle_check", "gacos_by_elevation")
            },
            indent=1,
        )
    )
    return out
