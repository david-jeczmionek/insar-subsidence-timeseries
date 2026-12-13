"""Sensitivity runs, the 1-year-pair cycle check and comparison with published Mexico City rates."""

from __future__ import annotations

import csv
import json
import warnings
from types import SimpleNamespace

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view

from .config import Config
from .pipeline import RunSpec, _round, _write_json, fit_run, grid_coords, load_frame_meta, process, site_mask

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


def sensitivity(cfg: Config, primary: RunSpec) -> None:
    """Re-run processing with one choice changed at a time and compare velocity maps."""
    runs = [primary]
    for key in cfg.references:
        if key != primary.reference:
            runs.append(RunSpec(f"ref_{key}", key, primary.gacos, primary.network))
    runs.append(RunSpec("short_only", primary.reference, primary.gacos, "short_only"))
    runs.append(RunSpec("no_6day", primary.reference, primary.gacos, "no_6day"))
    # last, so a GACOS download still running in parallel has time to finish
    runs.append(RunSpec("gacos_off" if primary.gacos else "gacos_on", primary.reference, not primary.gacos, primary.network))

    base = np.load(cfg.data_dir / "runs" / primary.name / "maps.npz")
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
    win = sliding_window_view(np.pad(v, h, mode="edge"), (size, size)).reshape(*v.shape, size * size)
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


def annual_pair_cycles(cfg: Config, run: str = "primary", ref_run: str = "short_only", fast_v_los: float = -150.0) -> dict | None:
    """Residuals of the 1-year pairs against the short-pair-only time series, in fringes (lambda / 2).

    Every loop through a 1-year pair has two 1-year legs, so an unwrapping error
    shared by both closes to zero and passes the loop check. The short-only run
    does not use them. A residual that is a whole number of fringes is an
    unwrapping error in the 1-year pair; a phase bias in the short pairs would
    not be quantised. Positive residual = the 1-year pair shows less subsidence.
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
    for k, lst in resid.items():
        r = np.concatenate(lst) if lst else np.array([])
        if r.size == 0:
            continue
        near = np.round(r)
        out["classes"][k] = {
            "pixels": int(classes[k].sum()),
            "pixel_pair_values": int(r.size),
            "median_valid_annual_pairs_per_pixel": _round(np.median(n_valid_annual[classes[k]]), 1),
            "median_residual_fringes": _round(np.median(r), 3),
            "fraction_by_nearest_whole_fringe": {str(int(c)): _round(np.mean(near == c), 3) for c in range(-2, 4)},
            "fraction_within_quarter_fringe_of_whole": _round(np.mean(np.abs(r - near) < 0.25), 3),
            "v_los_run_minus_reference_run_median": _round(np.median((vp - vs)[classes[k]]), 1),
        }
    return out


def validate(cfg: Config, run: str = "primary") -> dict:
    fm = load_frame_meta(cfg)
    lon, lat = grid_coords(fm["transform"], fm["U"].shape)
    fj = json.loads((cfg.results_dir / "runs" / f"{run}_fit.json").read_text())
    v = np.load(cfg.data_dir / "runs" / run / "maps.npz")["v_vert"]
    ours = {
        "period": f"{cfg.start}..{cfg.end}",
        "aoi_v_vert_min": fj["v_vert_mm_yr_min"],
        "aoi_v_vert_p0.1": fj["v_vert_mm_yr_p0.1"],
        "areas": {k: _area_peak(v, lon, lat, a) for k, a in AREAS.items()},
        "points": {k: {"v_vert": p["v_vert"], "v_vert_sigma_boot": p["v_vert_sigma_boot"]} for k, p in fj["points"].items()},
    }
    short = cfg.data_dir / "runs" / "short_only" / "maps.npz"
    if short.exists():
        vs = np.load(short)["v_vert"]
        ours["areas_short_only"] = {k: _area_peak(vs, lon, lat, a) for k, a in AREAS.items()}
    c = PUBLISHED["cigna_tapete_2021"]["values"]
    comp = [
        ("Peak, Nezahualcoyotl", c["peak_nezahualcoyotl"], "nezahualcoyotl"),
        ("Peak, G.A. Madero / V. Carranza (airport area)", c["peak_gam_venustiano_carranza"], "venustiano_carranza_airport"),
        ("Peak, Iztapalapa", c["peak_iztapalapa"], "iztapalapa"),
    ]
    table = []
    for q, p, area in comp:
        o = ours["areas"][area]["min_median5x5"]
        row = {"quantity": q, "cigna_tapete_2021_mm_yr": p, "this_study_mm_yr": o, "difference": _round(o - p, 1)}
        if "areas_short_only" in ours:
            row["this_study_short_only_mm_yr"] = ours["areas_short_only"][area]["min_median5x5"]
        table.append(row)
    o = ours["points"]["centro"]["v_vert"]
    table.append({"quantity": "Cathedral (historic centre)", "cigna_tapete_2021_mm_yr": c["cathedral_up_to"], "this_study_mm_yr": o,
                  "difference": _round(o - c["cathedral_up_to"], 1) if o is not None else None})
    out = {
        "published": PUBLISHED,
        "this_study": ours,
        "comparison": table,
        "annual_pair_cycle_check": annual_pair_cycles(cfg, run),
    }
    _write_json(cfg.results_dir / "validation.json", out)
    for r in table:
        print(r)
    print(json.dumps(out["annual_pair_cycle_check"], indent=1))
    return out
