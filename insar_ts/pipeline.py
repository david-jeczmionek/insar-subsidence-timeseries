"""Processing stages: fetch -> process -> fit -> sensitivity -> validate -> figures.

Large arrays live in the data directory (outside the repo); small tables and
JSON summaries are written to ``results/`` and committed.
"""

from __future__ import annotations

import csv
import json
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from . import licsar
from .config import Config
from .inversion import invert_nsbas
from .loops import loop_closure
from .model import block_bootstrap_params, block_bootstrap_velocity, epoch_weights, fit_wls
from .network import Network, parse_pair, select_pairs


# --------------------------------------------------------------------------- helpers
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
    return None if x is None or not np.isfinite(x) else round(float(x), nd) + 0.0  # + 0.0 turns -0.0 into 0.0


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


# --------------------------------------------------------------------------- fetch
def fetch(cfg: Config, workers: int = 4, skip_gacos: bool = False) -> None:
    """Choose the network from what LiCSAR has processed and download AOI crops.

    The network table is written before the GACOS delays are fetched, so the
    interferogram-only processing can start while GACOS is still downloading.
    """
    from .download import download_gacos, download_metadata, download_pairs

    d = cfg.data_dir
    d.mkdir(parents=True, exist_ok=True)
    grid = download_metadata(cfg.frame, cfg.bbox, d)
    fm = load_frame_meta(cfg)
    meta_info = json.loads(str(np.load(d / "frame_meta.npz")["meta"]))
    avail_file = d / "pairs_available.txt"
    if not avail_file.exists():
        avail_file.write_text("\n".join(licsar.list_pairs(cfg.frame)) + "\n")
    available = [p for p in avail_file.read_text().split() if in_period(cfg, p)]
    print(f"{len(available)} pairs processed by LiCSAR in {cfg.start}..{cfg.end}")

    n = cfg.section("network")
    rules = {k: n[k] for k in ("n_short", "short_max_days", "long_target_days", "long_tolerance_days", "long_every", "long_per_epoch")}
    rejected: set[str] = set()
    metas: dict[str, dict] = {}
    for it in range(10):
        sel, kinds = select_pairs([p for p in available if p not in rejected], **rules)
        todo = [p for p in sel if p not in metas]
        metas.update(download_pairs(cfg.frame, todo, grid, d / "ifg", fm["footprint"], n["min_coverage"], workers))
        bad = {p for p in sel if metas[p]["coverage"] < n["min_coverage"]}
        print(f"iteration {it}: {len(sel)} pairs selected, {len(bad - rejected)} newly rejected for coverage", flush=True)
        if bad <= rejected:
            break
        rejected |= bad

    sel_kind = dict(zip(sel, kinds))
    net = Network.from_names(sel, kinds)
    epochs = [f"{e:%Y%m%d}" for e in net.epochs]

    rows = []
    for p in sorted(metas):
        m = metas[p]
        a, b = parse_pair(p)
        rows.append(
            {
                "pair": p,
                "dt_days": (b - a).days,
                "kind": sel_kind.get(p, ""),
                "selected": int(p in sel_kind),
                "coverage": round(m["coverage"], 4),
                "bytes": m.get("bytes", 0),
            }
        )
    with open(cfg.results_dir / "network_pairs.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    def summary(gmeta: list[dict]) -> None:
        crops = [d / "frame_meta.npz", *(d / "ifg" / f"{p}.npz" for p in metas), *(d / "gacos" / f"{e}.npz" for e in epochs)]
        _write_json(
            cfg.results_dir / "download_summary.json",
            {
                "frame": cfg.frame,
                "frame_url": licsar.frame_url(cfg.frame),
                "aoi_bbox_wsen": cfg.bbox,
                "period": [str(cfg.start), str(cfg.end)],
                "pairs_in_period": len(available),
                "pairs_downloaded": len(metas),
                "pairs_rejected_coverage": len(rejected),
                "pairs_read_errors": sorted(p for p, m in metas.items() if "error" in m),
                "files_with_shifted_geotransform": sum(m.get("grid_unw") == "shifted" for m in metas.values()),
                "pairs_selected": len(sel),
                "epochs_selected": net.n_epochs,
                "gacos_epochs_downloaded": sum("url" in m for m in gmeta),
                "gacos_epochs_missing": [m["epoch"] for m in gmeta if "url" not in m],
                "block_bytes_interferograms": sum(m.get("bytes", 0) for m in metas.values()),
                "block_bytes_gacos": sum(m.get("bytes", 0) for m in gmeta),
                "block_bytes_metadata": meta_info.get("bytes"),
                "local_bytes_crops": sum(f.stat().st_size for f in crops if f.exists()),
                "note": "block_bytes = compressed sizes of the TIFF blocks read (GDAL BLOCK_SIZE); excludes headers",
            },
        )

    summary([])
    if not skip_gacos:
        summary(download_gacos(cfg.frame, epochs, grid, d / "gacos", workers))


# --------------------------------------------------------------------------- process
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


def process(cfg: Config, spec: RunSpec) -> dict:
    """Stack -> masks -> GACOS -> reference -> loop closure -> NSBAS inversion."""
    t0 = time.time()
    run_dir = cfg.data_dir / "runs" / spec.name
    run_dir.mkdir(parents=True, exist_ok=True)
    fm = load_frame_meta(cfg)
    lon, lat = grid_coords(fm["transform"], fm["U"].shape)
    H, W = fm["U"].shape
    m = cfg.section("mask")
    lp = cfg.section("loops")

    net = selected_network(cfg, spec.network)
    unw, coh = load_stack(cfg, net)
    stats: dict = {"run": spec.name, "reference": spec.reference, "gacos": spec.gacos, "network": spec.network}
    stats["pairs_input"] = net.n_pairs
    stats["epochs_input"] = net.n_epochs
    coh_mean = np.nanmean(coh, axis=0)

    # 1. coherence mask
    unw[coh < m["coherence_min"]] = np.nan
    unw[:, ~fm["footprint"]] = np.nan
    del coh

    # 2. reference area (per interferogram median) -- needed before closure and GACOS stats
    ref = site_mask(lon, lat, cfg.references[spec.reference])
    flat = unw.reshape(net.n_pairs, -1)

    def ref_values(a):
        r = a.reshape(a.shape[0], -1)[:, ref.ravel()]
        frac = np.mean(np.isfinite(r), axis=1)
        with np.errstate(all="ignore"):
            med = np.nanmedian(r, axis=1)
        return med, frac

    # 3. GACOS: phase = 4 pi / lambda * (range_secondary - range_primary) in LiCSAR's
    # convention, so the tropospheric part is sltd_secondary - sltd_primary.
    # Sign check: in pairs of <= 12 days deformation is small (under 2 rad), so the
    # regression slope of the phase on the predicted delay difference should be
    # positive (near +1 if GACOS is accurate, negative if the sign were wrong).
    if spec.gacos:
        g = load_gacos(cfg, net)
        std_before, std_after, slopes, applied = [], [], [], np.zeros(net.n_pairs, bool)
        for k, (i, j) in enumerate(net.pairs):
            e1, e2 = f"{net.epochs[i]:%Y%m%d}", f"{net.epochs[j]:%Y%m%d}"
            if e1 in g and e2 in g:
                corr = g[e2] - g[e1]
                before = flat[k].copy()
                after = (unw[k] - corr).ravel()
                ok = np.isfinite(before) & np.isfinite(after)
                if ok.sum() > 1000:
                    rb = np.nanmedian(before[ref.ravel()])
                    ra = np.nanmedian(after[ref.ravel()])
                    std_before.append(float(np.std(before[ok] - rb)))
                    std_after.append(float(np.std(after[ok] - ra)))
                    if net.dt_days[k] <= 12:
                        x = corr.ravel()[ok] - corr.ravel()[ok].mean()
                        slopes.append(float(np.dot(x, before[ok] - before[ok].mean()) / np.dot(x, x)))
                    unw[k] -= corr
                    applied[k] = True
        sb, sa = np.array(std_before), np.array(std_after)
        stats["gacos_applied_pairs"] = int(applied.sum())
        stats["gacos_std_reduced_fraction"] = _round(np.mean(sa < sb), 3)
        stats["gacos_median_std_before_rad"] = _round(np.median(sb), 3)
        stats["gacos_median_std_after_rad"] = _round(np.median(sa), 3)
        stats["gacos_sign_check_pairs_le_12d"] = len(slopes)
        stats["gacos_sign_check_median_slope"] = _round(np.median(slopes), 3) if slopes else None
        stats["gacos_sign_check_fraction_positive"] = _round(np.mean(np.array(slopes) > 0), 3) if slopes else None
        np.savez_compressed(run_dir / "gacos_std.npz", before=sb, after=sa, applied=applied)

    med, frac = ref_values(unw)
    ok_ref = frac >= m["ref_valid_fraction_min"]
    unw -= med[:, None, None]
    stats["pairs_dropped_reference"] = int((~ok_ref).sum())

    # 4. loop closure, pass 1: drop interferograms whose every loop is bad
    keep = ok_ref.copy()
    net1 = net.subset(keep)
    ph = unw[keep].reshape(int(keep.sum()), -1)
    res1 = loop_closure(ph, net1.triplets(), lp["rms_threshold_rad"], lp["err_frac_threshold"])
    bad_names = {n for n, b in zip(net1.names, res1.bad_ifg) if b}
    keep2 = np.array([k and (n not in bad_names) for k, n in zip(keep, net.names)])
    stats["pairs_dropped_loop"] = len(bad_names)
    stats["loops_pass1"] = int(len(res1.loop_rms))
    stats["loops_bad_pass1"] = int(res1.bad_loop.sum())
    stats["pairs_no_loop"] = int(res1.no_loop_ifg.sum())
    del ph

    # pass 2 on the cleaned network: pixel-wise nulling of mis-unwrapped pixels
    net2 = net.subset(keep2)
    ph = unw[keep2].reshape(int(keep2.sum()), -1)
    tri2 = net2.triplets()
    res2 = loop_closure(ph, tri2, lp["rms_threshold_rad"], lp["err_frac_threshold"])
    n_valid_before = int(np.isfinite(ph).sum())
    ph[res2.null_mask] = np.nan
    stats["pixel_pairs_nulled_fraction"] = _round(res2.null_mask.sum() / max(n_valid_before, 1), 5)
    dt_loop = np.array([net2.dt_days[c] for c in tri2[:, 2]]) if len(tri2) else np.array([])
    np.savez_compressed(
        run_dir / "loops.npz",
        loop_rms=res2.loop_rms,
        loop_bias=res2.loop_bias,
        loop_err_frac=res2.loop_err_frac,
        loop_long_dt=dt_loop,
        n_loop_err=res2.n_loop_err.reshape(H, W),
        n_loop_valid=res2.n_loop_valid.reshape(H, W),
    )
    stats["loops_pass2"] = int(len(tri2))
    stats["loop_rms_median_rad"] = _round(np.nanmedian(res2.loop_rms), 3) if len(tri2) else None
    stats["loop_rms_p95_rad"] = _round(np.nanpercentile(res2.loop_rms, 95), 3) if len(tri2) else None
    stats["loop_bias_median_rad_by_long_leg_days"] = {
        str(int(d)): _round(np.median(res2.loop_bias[dt_loop == d]), 3) for d in np.unique(dt_loop) if (dt_loop == d).sum() >= 5
    }
    del unw

    # 5. pixel selection
    valid_frac = np.mean(np.isfinite(ph), axis=0)
    pix_ok = valid_frac >= m["valid_fraction_min"]
    ph[:, ~pix_ok] = np.nan
    stats["pixels_footprint"] = int(fm["footprint"].sum())
    stats["pixels_kept"] = int(pix_ok.sum())
    stats["pairs_used"] = net2.n_pairs
    stats["epochs_used"] = net2.n_epochs
    stats["network_components"] = len(net2.components())
    stats["network_gaps"] = net2.gaps().tolist()
    stats["network_min_pairs_per_increment"] = int(net2.increment_matrix().sum(axis=0).min())
    stats["first_epoch"] = f"{net2.epochs[0]:%Y-%m-%d}"
    stats["last_epoch"] = f"{net2.epochs[-1]:%Y-%m-%d}"

    # 6. NSBAS inversion in LOS millimetres (positive towards the satellite)
    disp = -ph * cfg.mm_per_rad
    del ph
    inv = invert_nsbas(disp, net2, gamma=cfg.section("inversion")["gamma"], min_ifg=int(0.5 * net2.n_epochs))
    good = np.isfinite(inv.cum).all(axis=0) & pix_ok
    stats["pixels_inverted"] = int(good.sum())
    stats["pixels_with_gaps"] = int((inv.n_gap[good] > 0).sum())
    gapped = good & (inv.n_gap > 0)
    stats["gap_days_median_where_gaps"] = _round(np.median(inv.gap_days[gapped]), 1) if gapped.any() else None
    stats["median_ifg_misfit_mm"] = _round(np.nanmedian(inv.resid_rms[good]), 2)
    cum = np.where(good[None], inv.cum, np.nan).astype(np.float32)

    np.savez_compressed(
        run_dir / "timeseries.npz",
        cum=cum.reshape(net2.n_epochs, H, W),
        epochs=np.array([f"{e:%Y%m%d}" for e in net2.epochs]),
        n_gap=inv.n_gap.reshape(H, W),
        gap_days=inv.gap_days.reshape(H, W).astype(np.float32),
        resid_rms=inv.resid_rms.reshape(H, W).astype(np.float32),
        n_ifg=inv.n_ifg.reshape(H, W),
        coh_mean=coh_mean.astype(np.float32),
        ref_mask=ref,
        pairs=np.array(net2.names),
        kinds=np.array(net2.kind),
        dropped_loop=np.array(sorted(bad_names)),
    )
    stats["minutes"] = round((time.time() - t0) / 60, 1)
    _write_json(cfg.results_dir / "runs" / f"{spec.name}_process.json", stats)
    print(json.dumps(stats, indent=1, default=_json_default))
    return stats


# --------------------------------------------------------------------------- fit
def fit_run(cfg: Config, spec: RunSpec, save_points: bool = False) -> dict:
    """Trajectory model per pixel, bootstrap sigma, vertical approximation, point summaries."""
    t0 = time.time()
    run_dir = cfg.data_dir / "runs" / spec.name
    z = np.load(run_dir / "timeseries.npz")
    fm = load_frame_meta(cfg)
    lon, lat = grid_coords(fm["transform"], fm["U"].shape)
    cum = z["cum"].astype(np.float64)
    n_ep, H, W = cum.shape
    D = cum.reshape(n_ep, -1)
    net = Network.from_names(list(z["pairs"]), list(z["kinds"]))
    t = net.t
    mc = cfg.section("model")
    step = mc.get("step_time")

    good = np.isfinite(D).all(axis=0)
    w = epoch_weights(t, D[:, good], step)
    fit = fit_wls(t, D, w, step)
    med_dt = float(np.median(np.diff(t)) * 365.25)
    block = max(2, int(round(mc["block_days"] / med_dt)))
    boot = block_bootstrap_velocity(fit, D, block, mc["n_boot"], mc["seed"])
    amp, amp_sig = fit.seasonal_amplitude()
    U = fm["U"].ravel().astype(np.float64)
    with np.errstate(invalid="ignore", divide="ignore"):
        vert = fit.get("velocity") / U

    maps = {
        "v_los": fit.get("velocity"),
        "v_los_sigma_formal": fit.sigma("velocity"),
        "v_los_sigma_boot": boot["std"],
        "v_vert": vert,
        "v_vert_sigma_boot": boot["std"] / U,
        "seasonal_amp": amp,
        "seasonal_amp_sigma": amp_sig,
        "peak_doy": fit.peak_day_of_year(),
        "r2": fit.r2,
        "resid_std": np.sqrt(fit.sigma2),
    }
    np.savez_compressed(
        run_dir / "maps.npz",
        **{k: v.reshape(H, W).astype(np.float32) for k, v in maps.items()},
        weights=w,
        block_epochs=block,
        lon=lon,
        lat=lat,
    )

    v = maps["v_los"][good]
    vv = maps["v_vert"][good]
    ratio = maps["v_los_sigma_boot"][good] / maps["v_los_sigma_formal"][good]
    summary = {
        "run": spec.name,
        "pixels": int(good.sum()),
        "epochs": n_ep,
        "span_years": _round(t[-1] - t[0], 2),
        "block_epochs": block,
        "v_los_mm_yr_p1": _round(np.percentile(v, 1), 1),
        "v_los_mm_yr_min": _round(v.min(), 1),
        "v_vert_mm_yr_p1": _round(np.percentile(vv, 1), 1),
        "v_vert_mm_yr_p0.1": _round(np.percentile(vv, 0.1), 1),
        "v_vert_mm_yr_min": _round(vv.min(), 1),
        "area_km2_v_vert_below_-100": _round(np.sum(vv < -100) * _pixel_area_km2(lat), 1),
        "area_km2_v_vert_below_-200": _round(np.sum(vv < -200) * _pixel_area_km2(lat), 1),
        "sigma_formal_median": _round(np.median(maps["v_los_sigma_formal"][good]), 2),
        "sigma_boot_median": _round(np.median(maps["v_los_sigma_boot"][good]), 2),
        "sigma_boot_over_formal_median": _round(np.median(ratio), 2),
        "r2_median": _round(np.median(maps["r2"][good]), 3),
        "r2_median_where_abs_v_los_gt_50": _round(np.median(maps["r2"][good][np.abs(v) > 50]), 3),
        "sigma_conservative_median": _round(np.median(np.fmax(maps["v_los_sigma_formal"], maps["v_los_sigma_boot"])[good]), 2),
        "bootstrap_diagnostics": _bootstrap_diagnostics(t, D[:, good], w, step, mc["seed"]),
        "seasonal_amp_median_mm": _round(np.median(amp[good]), 2),
        "resid_std_median_mm": _round(np.median(maps["resid_std"][good]), 2),
        "points": {},
    }
    rows = []
    n_gap = z["n_gap"].ravel()
    gap_days = z["gap_days"].ravel() if "gap_days" in z else np.full(n_gap.shape, np.nan)
    for key, site in cfg.points.items():
        sel = site_mask(lon, lat, site, radius_m=250).ravel() & good
        rec = {"point": key, "label": site.label, "lon": site.lon, "lat": site.lat, "n_pixels": int(sel.sum())}
        for k in ("v_los", "v_los_sigma_formal", "v_los_sigma_boot", "v_vert", "v_vert_sigma_boot", "seasonal_amp", "peak_doy", "r2"):
            rec[k] = _round(np.median(maps[k][sel]), 2) if sel.any() else None
        # pixels whose own valid pairs leave gaps: there the NSBAS line bridges part of the series
        rec["n_pixels_with_gaps"] = int((n_gap[sel] > 0).sum())
        rec["gap_days_median"] = _round(np.median(gap_days[sel]), 1) if sel.any() else None
        rows.append(rec)
        summary["points"][key] = rec
    _write_json(cfg.results_dir / "runs" / f"{spec.name}_fit.json", summary)

    if save_points:
        with open(cfg.results_dir / "points.csv", "w", newline="") as fh:
            wr = csv.DictWriter(fh, fieldnames=list(rows[0]))
            wr.writeheader()
            wr.writerows(rows)
        _point_series(cfg, fit, D, good, lon, lat, net, block, w)
    print(json.dumps({k: v for k, v in summary.items() if k != "points"}, indent=1))
    print(f"fit {spec.name}: {time.time() - t0:.0f}s")
    return summary


def _bootstrap_diagnostics(t, D, w, step, seed, n_sample=5000) -> dict:
    """Residual autocorrelation and bootstrap/formal sigma ratio vs block length (pixel sample)."""
    rng = np.random.default_rng(seed)
    cols = rng.choice(D.shape[1], size=min(n_sample, D.shape[1]), replace=False)
    Ds = D[:, cols]
    f = fit_wls(t, Ds, w, step)
    u = (Ds - f.predict()) * np.sqrt(f.weights)[:, None]
    acf = {str(k): _round(np.mean(np.sum(u[:-k] * u[k:], 0) / np.sum(u * u, 0)), 3) for k in (1, 2, 3, 5, 10)}
    ratio = {}
    for L in (1, 2, 5, 10, 20):
        b = block_bootstrap_velocity(f, Ds, L, 300, seed)
        ratio[str(L)] = _round(np.median(b["std"] / f.sigma("velocity")), 3)
    return {"pixels_sampled": int(len(cols)), "residual_acf_by_lag_epochs": acf, "median_boot_over_formal_by_block_epochs": ratio}


def _pixel_area_km2(lat: np.ndarray) -> float:
    return (0.001 * 111.32 * np.cos(np.radians(np.mean(lat)))) * (0.001 * 110.54)


def _point_series(cfg, fit, D, good, lon, lat, net, block, w) -> None:
    """Spatially averaged time series at named points, fit and 95 % bands (bootstrap)."""
    from .model import design_matrix

    t = net.t
    tg = np.linspace(t[0], t[-1], 300)
    Xg = design_matrix(tg, fit.t_ref, cfg.section("model").get("step_time"))
    out_series, out_band = [], []
    for key, site in cfg.points.items():
        sel = site_mask(lon, lat, site, radius_m=250).ravel() & good
        if not sel.any():
            continue
        series = np.median(D[:, sel], axis=1)
        f1 = fit_wls(t, series[:, None], w, cfg.section("model").get("step_time"), t_ref=fit.t_ref)
        reps = block_bootstrap_params(f1, series[:, None], np.array([0]), block, n_boot=2000, seed=1)[:, :, 0]
        curves = reps @ Xg.T
        lo, hi = np.percentile(curves, [2.5, 97.5], axis=0)
        pred = Xg @ f1.params[:, 0]
        # prediction band adds residual scatter (per-epoch weights normalised to mean 1)
        s = float(np.sqrt(f1.sigma2[0]))
        half_pi = 1.96 * np.sqrt(((hi - lo) / 3.92) ** 2 + s**2)
        fitted = f1.predict()[:, 0]
        for e, d0 in enumerate(net.epochs):
            out_series.append(
                {
                    "point": key,
                    "date": f"{d0:%Y-%m-%d}",
                    "t": round(float(t[e]), 5),
                    "disp_los_mm": round(float(series[e]), 2),
                    "fit_mm": round(float(fitted[e]), 2),
                    "weight": round(float(w[e]), 4),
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
