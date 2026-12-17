"""Stage 3, fit: per-pixel trajectory model, velocity maps, AOI summary and point series."""

from __future__ import annotations

import csv
import json
import time

import numpy as np

from .common import (
    _round,
    _write_json,
    grid_coords,
    load_frame_meta,
    site_mask,
)
from .config import Config
from .model import (
    block_bootstrap_params,
    block_bootstrap_velocity,
    design_matrix,
    epoch_weights,
    fit_trajectories,
    fit_wls,
    white_noise_boot_ratio,
    white_noise_residual_acf,
)
from .network import Network
from .runs import RunSpec

GAP_CLASSES = ((0, 0), (1, 1), (2, 3), (4, 6), (7, 10_000))


def fit_run(cfg: Config, spec: RunSpec, save_points: bool = False) -> dict:
    """Trajectory model per pixel (free offsets across network gaps), sigmas, vertical approximation, point summaries."""
    t0 = time.time()
    run_dir = cfg.data_dir / "runs" / spec.name
    z = np.load(run_dir / "timeseries.npz")
    fm = load_frame_meta(cfg)
    lon, lat = grid_coords(fm["transform"], fm["U"].shape)
    cum = z["cum"].astype(np.float64)
    n_ep, H, W = cum.shape
    D = cum.reshape(n_ep, -1)
    uncovered = z["uncovered"].reshape(n_ep - 1, -1)
    n_gap = z["n_gap"].ravel()
    net = Network.from_names(list(z["pairs"]), list(z["kinds"]))
    t = net.t
    mc = cfg.section("model")
    step = mc.get("step_time")

    finite = np.isfinite(D).all(axis=0)
    # epoch weights from pixels without gaps: bridged epochs are not data
    w = epoch_weights(t, D[:, finite & (n_gap == 0)], step)
    med_dt = float(np.median(np.diff(t)) * 365.25)
    block = max(2, int(round(mc["block_days"] / med_dt)))
    f, info = fit_trajectories(t, D, w, uncovered, block, mc["n_boot"], mc["seed"], step)
    U = fm["U"].ravel().astype(np.float64)
    with np.errstate(invalid="ignore", divide="ignore"):
        vert = f["velocity"] / U

    maps = {
        "v_los": f["velocity"],
        "v_los_sigma_formal": f["velocity_sigma"],
        "v_los_sigma_boot": f["velocity_sigma_boot"],
        "v_los_sigma_boot_raw": f["velocity_sigma_boot_raw"],
        "v_vert": vert,
        "v_vert_sigma_formal": f["velocity_sigma"] / U,
        "v_vert_sigma_boot": f["velocity_sigma_boot"] / U,
        "seasonal_amp": f["seasonal_amp"],
        "seasonal_amp_sigma": f["seasonal_amp_sigma"],
        "peak_doy": f["peak_doy"],
        "r2": f["r2"],
        "resid_std": f["resid_std"],
        "resid_std_unweighted": f["resid_std_unweighted"],
    }
    np.savez_compressed(
        run_dir / "maps.npz",
        **{k: v.reshape(H, W).astype(np.float32) for k, v in maps.items()},
        weights=w,
        block_epochs=block,
        lon=lon,
        lat=lat,
    )

    good = np.isfinite(f["velocity"])
    gapped = good & (n_gap > 0)
    v = maps["v_los"][good]
    vv = maps["v_vert"][good]
    cell_km2 = np.repeat(_pixel_area_km2(fm["transform"], lat), W)[good]
    sf, sb = maps["v_los_sigma_formal"], maps["v_los_sigma_boot"]
    # what the formal sigma would be if the line-bridged epochs counted as data (the fit without gap offsets)
    bridged = fit_wls(t, D[:, gapped], w, step)
    summary = {
        "run": spec.name,
        "pixels": int(good.sum()),
        "pixels_dropped_rank_deficient": info["pixels_rank_deficient"],
        "designs": info["designs"],
        "epochs": n_ep,
        "span_years": _round(t[-1] - t[0], 2),
        "block_epochs": block,
        "v_los_mm_yr_p1": _round(np.percentile(v, 1), 1),
        "v_los_mm_yr_min": _round(v.min(), 1),
        "v_vert_mm_yr_p1": _round(np.percentile(vv, 1), 1),
        "v_vert_mm_yr_p0.1": _round(np.percentile(vv, 0.1), 1),
        "v_vert_mm_yr_min": _round(vv.min(), 1),
        "v_vert_tail": _vertical_tail(vv, n_gap[good]),
        "area_km2_v_vert_below_-100": _round(cell_km2[vv < -100].sum(), 1),
        "area_km2_v_vert_below_-200": _round(cell_km2[vv < -200].sum(), 1),
        "sigma_formal_median": _round(np.median(sf[good]), 2),
        "sigma_boot_median": _round(np.median(sb[good]), 2),
        "sigma_boot_raw_median": _round(np.median(maps["v_los_sigma_boot_raw"][good]), 2),
        "sigma_boot_over_formal_median": _round(np.median(sb[good] / sf[good]), 2),
        "sigma_conservative_median": _round(np.median(np.fmax(sf, sb)[good]), 2),
        "boot_white_noise_ratio_no_gap_design": _round(
            np.median(f["boot_white_noise_ratio"][good & (n_gap == 0)]), 3
        ),
        "sigma_formal_median_by_gap_count": {
            f"{lo}" if lo == hi else f"{lo}+" if hi > 100 else f"{lo}-{hi}": {
                "pixels": int(np.sum(good & (n_gap >= lo) & (n_gap <= hi))),
                "sigma_formal": _round(np.median(sf[good & (n_gap >= lo) & (n_gap <= hi)]), 2),
                "sigma_boot": _round(np.median(sb[good & (n_gap >= lo) & (n_gap <= hi)]), 2),
            }
            for lo, hi in GAP_CLASSES
            if np.any(good & (n_gap >= lo) & (n_gap <= hi))
        },
        "sigma_formal_median_gap_pixels_if_bridged_epochs_counted": _round(
            np.median(bridged.sigma("velocity")), 2
        )
        if gapped.any()
        else None,
        "r2_median": _round(np.median(maps["r2"][good]), 3),
        "r2_median_where_abs_v_los_gt_50": _round(np.median(maps["r2"][good][np.abs(v) > 50]), 3),
        "bootstrap_diagnostics": _bootstrap_diagnostics(
            t, D[:, good & (n_gap == 0)], w, step, mc["seed"]
        ),
        "seasonal_amp_median_mm": _round(np.median(maps["seasonal_amp"][good]), 2),
        "resid_std_median_mm": _round(np.median(maps["resid_std"][good]), 2),
        "resid_std_unweighted_median_mm": _round(np.median(maps["resid_std_unweighted"][good]), 2),
        "points": {},
    }
    rows = []
    gap_days = z["gap_days"].ravel()
    for key, site in cfg.points.items():
        sel = site_mask(lon, lat, site, radius_m=250).ravel() & good
        rec = {
            "point": key,
            "label": site.label,
            "lon": site.lon,
            "lat": site.lat,
            "n_pixels": int(sel.sum()),
        }
        for k in (
            "v_los",
            "v_los_sigma_formal",
            "v_los_sigma_boot",
            "v_vert",
            "v_vert_sigma_formal",
            "v_vert_sigma_boot",
            "seasonal_amp",
            "peak_doy",
            "r2",
            "resid_std_unweighted",
        ):
            rec[k] = _round(np.median(maps[k][sel]), 2) if sel.any() else None
        # pixels whose own valid pairs leave gaps: each gap gets a free offset in the fit
        rec["n_pixels_with_gaps"] = int((n_gap[sel] > 0).sum())
        rec["n_gap_median"] = _round(np.median(n_gap[sel]), 1) if sel.any() else None
        rec["gap_days_median"] = _round(np.median(gap_days[sel]), 1) if sel.any() else None
        rows.append(rec)
        summary["points"][key] = rec
    if save_points:
        summary["point_series"] = _point_series(
            cfg, D, uncovered, good, lon, lat, net, block, w, info["t_ref"]
        )
    _write_json(cfg.results_dir / "runs" / f"{spec.name}_fit.json", summary)

    if save_points:
        with open(cfg.results_dir / "points.csv", "w", newline="") as fh:
            wr = csv.DictWriter(fh, fieldnames=list(rows[0]))
            wr.writeheader()
            wr.writerows(rows)
    print(
        json.dumps(
            {k: v for k, v in summary.items() if k not in ("points", "point_series")}, indent=1
        )
    )
    print(f"fit {spec.name}: {time.time() - t0:.0f}s")
    return summary


def _bootstrap_diagnostics(t, D, w, step, seed, n_sample=5000) -> dict:
    """Residual autocorrelation and bootstrap/formal sigma vs block length, with the white-noise baseline.

    Uses pixels without network gaps (one shared design). The white-noise
    values are what the same estimator gives for independent errors on these
    epochs and weights, so a measured value is read against them, not against 1.
    """
    rng = np.random.default_rng(seed)
    cols = rng.choice(D.shape[1], size=min(n_sample, D.shape[1]), replace=False)
    Ds = D[:, cols]
    f = fit_wls(t, Ds, w, step)
    u = (Ds - f.predict()) * np.sqrt(f.weights)[:, None]
    lags = (1, 2, 3, 5, 10)
    acf = {str(k): _round(np.mean(np.sum(u[:-k] * u[k:], 0) / np.sum(u * u, 0)), 3) for k in lags}
    acf_white = {str(k): _round(a, 3) for k, a in white_noise_residual_acf(f, lags).items()}
    raw, white, calib = {}, {}, {}
    for L in (1, 2, 5, 10, 20):
        b = block_bootstrap_velocity(f, Ds, L, 300, seed)
        r = float(white_noise_boot_ratio(f, L)[0])
        raw[str(L)] = _round(np.median(b["std"] / f.sigma("velocity")), 3)
        white[str(L)] = _round(r, 3)
        calib[str(L)] = _round(np.median(b["std"] / r / f.sigma("velocity")), 3)
    return {
        "pixels_sampled": int(len(cols)),
        "residual_acf_by_lag_epochs": acf,
        "white_noise_residual_acf_by_lag_epochs": acf_white,
        "median_raw_boot_over_formal_by_block_epochs": raw,
        "white_noise_boot_over_true_by_block_epochs": white,
        "median_calibrated_boot_over_formal_by_block_epochs": calib,
    }


def _vertical_tail(vv: np.ndarray, n_gap: np.ndarray) -> dict:
    """How much of the extreme tail of the vertical velocity map comes from pixels whose network has gaps.

    Gap pixels carry free offsets and much larger sigmas, so the fast tail and every pixel above +20 mm/yr
    (physically implausible uplift on this ground) are mostly their noise.
    """
    gap = n_gap > 0
    q = np.percentile(vv, 0.1)
    beyond = vv <= q
    up = vv > 20
    return {
        "p0.1_all_mm_yr": _round(q, 1),
        "pixels_beyond_p0.1": int(beyond.sum()),
        "share_gap_pixels_beyond_p0.1": _round(gap[beyond].mean(), 3),
        "share_gap_pixels_overall": _round(gap.mean(), 3),
        "p0.1_no_gap_pixels_mm_yr": _round(np.percentile(vv[~gap], 0.1), 1),
        "p1_no_gap_pixels_mm_yr": _round(np.percentile(vv[~gap], 1), 1),
        "min_no_gap_pixels_mm_yr": _round(vv[~gap].min(), 1),
        "pixels_above_+20_mm_yr": int(up.sum()),
        "share_gap_pixels_above_+20_mm_yr": _round(gap[up].mean(), 3) if up.any() else None,
        "max_mm_yr": _round(vv.max(), 1),
        "max_no_gap_pixels_mm_yr": _round(vv[~gap].max(), 1),
    }


_WGS84_A = 6_378_137.0
_WGS84_E2 = (1 / 298.257223563) * (2 - 1 / 298.257223563)


def _pixel_area_km2(transform: list[float], lat: np.ndarray) -> np.ndarray:
    """Area of one grid cell in each row [km2] on the WGS84 ellipsoid, for row-centre latitudes ``lat``.

    A cell of dphi by dlambda (the transform's pixel size) at latitude phi has area
    M N cos(phi) dphi dlambda, with M and N the meridional and prime-vertical radii of
    curvature; for 0.001-degree cells this matches the closed-form ellipsoidal area to
    about 1e-10.
    """
    a, _, _, _, e, _ = transform
    phi = np.radians(np.asarray(lat, dtype=np.float64))
    w = 1.0 - _WGS84_E2 * np.sin(phi) ** 2
    m = _WGS84_A * (1.0 - _WGS84_E2) / w**1.5
    n = _WGS84_A / np.sqrt(w)
    return m * n * np.cos(phi) * np.radians(abs(e)) * np.radians(abs(a)) / 1e6


def _rates_by_year(t, y, w, step, t_ref, gap_times, kink: float = 2020.0) -> dict:
    """LOS rate in the first and the second calendar year from a continuous two-segment linear trend.

    Same seasonal terms, gap offsets and weights as the main fit; one extra column ``(t - kink) H(t - kink)``
    lets the rate change at the turn of the year. Formal sigmas only, so these are lower bounds.
    """
    X = design_matrix(t, t_ref, step, gap_times)
    X = np.column_stack([X, np.where(t >= kink, t - kink, 0.0)])
    XtW = X.T * w
    cov = np.linalg.inv(XtW @ X)
    beta = cov @ XtW @ y
    s2 = float(np.sum(w * (y - X @ beta) ** 2) / (len(t) - np.linalg.matrix_rank(X)))
    v1, dv = float(beta[1]), float(beta[-1])
    sig1 = float(np.sqrt(s2 * cov[1, 1]))
    sig_dv = float(np.sqrt(s2 * cov[-1, -1]))
    sig2 = float(np.sqrt(s2 * (cov[1, 1] + cov[-1, -1] + 2 * cov[1, -1])))
    return {
        "v_los_first_year_mm_yr": _round(v1, 1),
        "v_los_first_year_sigma_formal": _round(sig1, 1),
        "v_los_second_year_mm_yr": _round(v1 + dv, 1),
        "v_los_second_year_sigma_formal": _round(sig2, 1),
        "v_los_rate_change_mm_yr": _round(dv, 1),
        "v_los_rate_change_sigma_formal": _round(sig_dv, 1),
        "rate_split_at": kink,
    }


def _point_series(cfg, D, uncovered, good, lon, lat, net, block, w, t_ref) -> dict:
    """Spatially averaged series at named points: fit, 95 % bands, curvature test, residual correlation, differences.

    The point series is the median of the pixel series; every interval left
    uncovered in any of those pixels gets a free offset.
    """
    t = net.t
    step = cfg.section("model").get("step_time")
    tg = np.linspace(t[0], t[-1], 300)
    out_series, out_band = [], []
    series, gaps, fits, out = {}, {}, {}, {"fits": {}}
    for key, site in cfg.points.items():
        sel = site_mask(lon, lat, site, radius_m=250).ravel() & good
        if not sel.any():
            continue
        series[key] = np.median(D[:, sel], axis=1)
        gaps[key] = np.flatnonzero(uncovered[:, sel].any(axis=1))
        gt = t[gaps[key] + 1]
        f1 = fit_wls(t, series[key][:, None], w, step, t_ref=t_ref, gap_times=gt)
        fits[key] = f1
        reps = block_bootstrap_params(
            f1, series[key][:, None], np.array([0]), block, n_boot=2000, seed=1
        )[:, :, 0]
        Xg = design_matrix(tg, t_ref, step, gt)
        pred = Xg @ f1.params[:, 0]
        # raw bootstrap deviations divided by their white-noise ratio, per time on the grid
        dev = np.percentile(reps @ Xg.T - pred, [2.5, 97.5], axis=0) / white_noise_boot_ratio(
            f1, block, rows=Xg
        )
        lo, hi = pred + dev[0], pred + dev[1]
        # prediction band adds residual scatter (per-epoch weights normalised to mean 1)
        s = float(np.sqrt(f1.sigma2[0]))
        half_pi = 1.96 * np.sqrt(((hi - lo) / 3.92) ** 2 + s**2)
        fitted = f1.predict()[:, 0]
        # curvature test: an extra (t - t_ref)^2 term; acceleration = 2 x its coefficient
        fq = fit_wls(t, series[key][:, None], w, step, t_ref=t_ref, gap_times=gt, quadratic=True)
        acc, acc_sig = 2 * float(fq.get("quad")[0]), 2 * float(fq.sigma("quad")[0])
        boot = block_bootstrap_velocity(f1, series[key][:, None], block, 2000, seed=1)
        yr = _rates_by_year(t, series[key], w, step, t_ref, gt)
        out["fits"][key] = {
            "v_los": _round(f1.get("velocity")[0], 2),
            "v_los_sigma_formal": _round(f1.sigma("velocity")[0], 2),
            "v_los_sigma_boot": _round(boot["std"][0] / white_noise_boot_ratio(f1, block)[0], 2),
            "gap_offsets": int(gaps[key].size),
            "resid_rms_mm": _round(np.sqrt(np.mean((series[key] - fitted) ** 2)), 2),
            "r2": _round(f1.r2[0], 3),
            "acceleration_mm_yr2": _round(acc, 1),
            "acceleration_sigma_formal_mm_yr2": _round(acc_sig, 1),
            "acceleration_over_sigma": _round(acc / acc_sig, 2),
            **yr,
        }
        unc_before = np.concatenate([[False], uncovered[:, sel].any(axis=1)])
        for e, d0 in enumerate(net.epochs):
            out_series.append(
                {
                    "point": key,
                    "date": f"{d0:%Y-%m-%d}",
                    "t": round(float(t[e]), 5),
                    "disp_los_mm": round(float(series[key][e]), 2),
                    "fit_mm": round(float(fitted[e]), 2),
                    "weight": round(float(w[e]), 4),
                    "gap_before": int(unc_before[e]),
                }
            )
        for g in range(len(tg)):
            out_band.append(
                {
                    "point": key,
                    "t": round(float(tg[g]), 5),
                    "fit_mm": round(float(pred[g]), 2),
                    "ci95_lo": round(float(lo[g]), 2),
                    "ci95_hi": round(float(hi[g]), 2),
                    "pi95_lo": round(float(pred[g] - half_pi[g]), 2),
                    "pi95_hi": round(float(pred[g] + half_pi[g]), 2),
                }
            )
    for name, rows in (("point_timeseries.csv", out_series), ("point_fit_band.csv", out_band)):
        with open(cfg.results_dir / name, "w", newline="") as fh:
            wr = csv.DictWriter(fh, fieldnames=list(rows[0]))
            wr.writeheader()
            wr.writerows(rows)

    # residuals shared by all points (reference window, long-wavelength atmosphere) make the
    # per-pixel sigmas spatially correlated; a difference of two points cancels the shared part
    keys = list(series)
    res = {k: series[k] - fits[k].predict()[:, 0] for k in keys}
    out["residual_correlation"] = {
        f"{a}-{b}": _round(np.corrcoef(res[a], res[b])[0, 1], 2)
        for i, a in enumerate(keys)
        for b in keys[i + 1 :]
    }
    out["differences"] = {}
    for i, a in enumerate(keys):
        for b in keys[i + 1 :]:
            d = series[a] - series[b]
            gt = t[np.union1d(gaps[a], gaps[b]) + 1]
            fd = fit_wls(t, d[:, None], w, step, t_ref=t_ref, gap_times=gt)
            bd = block_bootstrap_velocity(fd, d[:, None], block, 2000, seed=1)
            out["differences"][f"{a}-{b}"] = {
                "v_los": _round(fd.get("velocity")[0], 2),
                "v_los_sigma_formal": _round(fd.sigma("velocity")[0], 2),
                "v_los_sigma_boot": _round(bd["std"][0] / white_noise_boot_ratio(fd, block)[0], 2),
                "v_los_sigma_formal_if_independent": _round(
                    np.hypot(fits[a].sigma("velocity")[0], fits[b].sigma("velocity")[0]), 2
                ),
            }
    return out
