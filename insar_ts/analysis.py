"""Sensitivity runs and comparison with published Mexico City rates."""

from __future__ import annotations

import csv
import json

import numpy as np
from scipy.ndimage import median_filter

from .config import Config
from .pipeline import RunSpec, _round, _write_json, fit_run, grid_coords, load_frame_meta, process, site_mask

# Published values used for comparison (vertical, mm/yr; negative = subsidence).
PUBLISHED = {
    "cigna_tapete_2021": {
        "citation": "Cigna, F. & Tapete, D. (2021). Present-day land subsidence rates, surface faulting hazard and risk "
        "in Mexico City with 2014-2020 Sentinel-1 IW InSAR. Remote Sensing of Environment 253, 112161. "
        "doi:10.1016/j.rse.2020.112161",
        "period": "2014-2020",
        "data": "Sentinel-1 IW, >300 scenes, ascending + descending, P-SBAS, 3D decomposition (vertical V_U)",
        "values": {
            "peak_nezahualcoyotl": -387.0,
            "peak_gam_venustiano_carranza": -320.0,
            "peak_iztapalapa": -391.0,
            "cathedral_up_to": -88.0,
            "east_west_within_bowls_up_to_abs": 50.0,
        },
    },
    "chaussard_2014": {
        "citation": "Chaussard, E., Wdowinski, S., Cabral-Cano, E. & Amelung, F. (2014). Land subsidence in central "
        "Mexico detected by ALOS InSAR time-series. Remote Sensing of Environment 140, 94-106. "
        "doi:10.1016/j.rse.2013.08.038",
        "period": "2007-2011",
        "data": "ALOS PALSAR (L-band) track 186, SBAS, LOS/cos(34.3 deg)",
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


def _area_peak(v: np.ndarray, lon, lat, area) -> dict:
    """Peak (most negative) rate in a disc: raw minimum and minimum of a 5x5 median filter."""
    from types import SimpleNamespace

    lo, la, r = area
    sel = site_mask(lon, lat, SimpleNamespace(lon=lo, lat=la), radius_m=r)
    smooth = median_filter(np.where(np.isfinite(v), v, np.nan), size=5, mode="nearest")
    ok = sel & np.isfinite(v) & np.isfinite(smooth)
    return {
        "min_raw": _round(np.min(v[ok]), 1),
        "min_median5x5": _round(np.min(smooth[ok]), 1),
        "p1": _round(np.percentile(v[ok], 1), 1),
        "pixels": int(ok.sum()),
    }


def validate(cfg: Config, run: str = "primary") -> dict:
    m = np.load(cfg.data_dir / "runs" / run / "maps.npz")
    fm = load_frame_meta(cfg)
    lon, lat = grid_coords(fm["transform"], fm["U"].shape)
    v = m["v_vert"]
    fj = json.loads((cfg.results_dir / "runs" / f"{run}_fit.json").read_text())
    ours = {
        "period": f"{cfg.start}..{cfg.end}",
        "aoi_v_vert_min": fj["v_vert_mm_yr_min"],
        "aoi_v_vert_p0.1": fj["v_vert_mm_yr_p0.1"],
        "areas": {k: _area_peak(v, lon, lat, a) for k, a in AREAS.items()},
        "points": {k: {"v_vert": p["v_vert"], "v_vert_sigma_boot": p["v_vert_sigma_boot"]} for k, p in fj["points"].items()},
    }
    c = PUBLISHED["cigna_tapete_2021"]["values"]
    comp = [
        ("Peak, Nezahualcoyotl", c["peak_nezahualcoyotl"], ours["areas"]["nezahualcoyotl"]["min_median5x5"]),
        ("Peak, G.A. Madero / V. Carranza (airport area)", c["peak_gam_venustiano_carranza"], ours["areas"]["venustiano_carranza_airport"]["min_median5x5"]),
        ("Peak, Iztapalapa", c["peak_iztapalapa"], ours["areas"]["iztapalapa"]["min_median5x5"]),
        ("Cathedral (historic centre)", c["cathedral_up_to"], ours["points"]["centro"]["v_vert"]),
    ]
    table = [{"quantity": q, "cigna_tapete_2021_mm_yr": p, "this_study_mm_yr": o, "difference": _round(o - p, 1) if o is not None else None} for q, p, o in comp]
    out = {"published": PUBLISHED, "this_study": ours, "comparison": table}
    _write_json(cfg.results_dir / "validation.json", out)
    for r in table:
        print(r)
    return out
