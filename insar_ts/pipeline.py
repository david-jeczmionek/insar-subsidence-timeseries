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


# --------------------------------------------------------------------------- fetch
def coverage_rejections(sel: list[str], metas: dict[str, dict], min_coverage: float) -> set[str]:
    """Selected pairs to replace: AOI coverage too low, or a permanent read error (cached as coverage 0).

    A transient read failure is not a rejection: the pair is retried on the
    next fetch, so a server outage cannot quietly change the network.
    """
    return {p for p in sel if not metas[p].get("transient") and metas[p]["coverage"] < min_coverage}


def select_until_stable(
    available: list[str],
    rules: dict,
    download,
    min_coverage: float,
    max_rounds: int = 10,
) -> tuple[list[str], list[str], dict[str, dict], set[str]]:
    """Select pairs, read the new ones, replace the rejected ones, until nothing new is rejected.

    ``download(pairs)`` returns the metadata of the given pairs. Returns the
    final selection, its pair kinds, the metadata of every pair read and the
    rejected pairs.
    Raises ``RuntimeError`` if the selection still changes after ``max_rounds``,
    instead of going on with a network that contains rejected pairs.
    """
    rejected: set[str] = set()
    metas: dict[str, dict] = {}
    for it in range(max_rounds):
        sel, kinds = select_pairs([p for p in available if p not in rejected], **rules)
        metas.update(download([p for p in sel if p not in metas]))
        bad = coverage_rejections(sel, metas, min_coverage)
        print(
            f"iteration {it}: {len(sel)} pairs selected, {len(bad - rejected)} newly rejected "
            "(coverage or permanent read error)",
            flush=True,
        )
        if bad <= rejected:
            return sel, kinds, metas, rejected
        rejected |= bad
    raise RuntimeError(
        f"pair selection still changing after {max_rounds} rounds ({len(rejected)} pairs rejected); "
        "check min_coverage and the downloaded coverage in the ifg cache"
    )


def transient_failures(metas: dict[str, dict]) -> dict[str, str]:
    return {p: m.get("error", "") for p, m in sorted(metas.items()) if m.get("transient")}


def fetch(
    cfg: Config, workers: int = 4, skip_gacos: bool = False, accept_read_errors: bool = False
) -> None:
    """Choose the network from what LiCSAR has processed and download AOI crops.

    The network table is written before the GACOS delays are fetched, so the
    interferogram-only processing can start while GACOS is still downloading.
    If a pair still fails after the retries, nothing in ``results/`` is written
    and the run stops; rerunning retries only the failed pairs.
    ``accept_read_errors`` instead caches such failures as rejections.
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
    rules = {
        k: n[k]
        for k in (
            "n_short",
            "short_max_days",
            "long_target_days",
            "long_tolerance_days",
            "long_every",
            "long_per_epoch",
        )
    }

    def download(todo: list[str]) -> dict[str, dict]:
        return download_pairs(
            cfg.frame,
            todo,
            grid,
            d / "ifg",
            fm["footprint"],
            n["min_coverage"],
            workers,
            accept_read_errors,
        )

    sel, kinds, metas, rejected = select_until_stable(available, rules, download, n["min_coverage"])
    failed = transient_failures(metas)
    if failed:
        for p, err in failed.items():
            print(f"  read failed: {p}: {err}")
        raise SystemExit(
            f"{len(failed)} pairs could not be read after retries; results/ not updated. Rerun fetch to retry them, "
            "or pass --accept-read-errors to treat them as rejected (this changes the network)."
        )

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
        crops = [
            d / "frame_meta.npz",
            *(d / "ifg" / f"{p}.npz" for p in metas),
            *(d / "gacos" / f"{e}.npz" for e in epochs),
        ]
        _write_json(
            cfg.results_dir / "download_summary.json",
            {
                "frame": cfg.frame,
                "frame_url": licsar.frame_url(cfg.frame),
                "aoi_bbox_wsen": cfg.bbox,
                "period": [str(cfg.start), str(cfg.end)],
                "pairs_in_period": len(available),
                "pairs_downloaded": len(metas),
                "pairs_rejected_coverage": sum("error" not in metas[p] for p in rejected),
                "pairs_rejected_read_error": sorted(p for p in rejected if "error" in metas[p]),
                "files_with_shifted_geotransform": sum(
                    m.get("grid_unw") == "shifted" for m in metas.values()
                ),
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
        gmeta = download_gacos(cfg.frame, epochs, grid, d / "gacos", workers)
        summary(gmeta)
        # "no GACOS" is a permanent answer (cached); any other error is a read failure that is retried on the
        # next fetch. Exit non-zero, as for interferograms, so the gacos_on run never silently corrects fewer pairs.
        gfailed = [m["epoch"] for m in gmeta if "error" in m and m["error"] != "no GACOS"]
        if gfailed:
            raise SystemExit(
                f"{len(gfailed)} GACOS epochs could not be read after retries ({', '.join(gfailed)}); "
                "rerun fetch to retry them. Until then the gacos_on run corrects fewer pairs."
            )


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
    stats: dict = {
        "run": spec.name,
        "reference": spec.reference,
        "gacos": spec.gacos,
        "network": spec.network,
    }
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
                        slopes.append(
                            float(np.dot(x, before[ok] - before[ok].mean()) / np.dot(x, x))
                        )
                    unw[k] -= corr
                    applied[k] = True
        sb, sa = np.array(std_before), np.array(std_after)
        stats["gacos_applied_pairs"] = int(applied.sum())
        stats["gacos_std_reduced_fraction"] = _round(np.mean(sa < sb), 3)
        stats["gacos_median_std_before_rad"] = _round(np.median(sb), 3)
        stats["gacos_median_std_after_rad"] = _round(np.median(sa), 3)
        stats["gacos_sign_check_pairs_le_12d"] = len(slopes)
        stats["gacos_sign_check_median_slope"] = _round(np.median(slopes), 3) if slopes else None
        stats["gacos_sign_check_fraction_positive"] = (
            _round(np.mean(np.array(slopes) > 0), 3) if slopes else None
        )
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
    stats["loop_rms_p95_rad"] = (
        _round(np.nanpercentile(res2.loop_rms, 95), 3) if len(tri2) else None
    )
    stats["loop_bias_median_rad_by_long_leg_days"] = {
        str(int(d)): _round(np.median(res2.loop_bias[dt_loop == d]), 3)
        for d in np.unique(dt_loop)
        if (dt_loop == d).sum() >= 5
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
    inv = invert_nsbas(
        disp, net2, gamma=cfg.section("inversion")["gamma"], min_ifg=int(0.5 * net2.n_epochs)
    )
    good = np.isfinite(inv.cum).all(axis=0) & pix_ok
    stats["pixels_inverted"] = int(good.sum())
    stats["pixels_with_gaps"] = int((inv.n_gap[good] > 0).sum())
    gapped = good & (inv.n_gap > 0)
    stats["gap_days_median_where_gaps"] = (
        _round(np.median(inv.gap_days[gapped]), 1) if gapped.any() else None
    )
    stats["median_ifg_misfit_mm"] = _round(np.nanmedian(inv.resid_rms[good]), 2)
    cum = np.where(good[None], inv.cum, np.nan).astype(np.float32)

    np.savez_compressed(
        run_dir / "timeseries.npz",
        cum=cum.reshape(net2.n_epochs, H, W),
        epochs=np.array([f"{e:%Y%m%d}" for e in net2.epochs]),
        n_gap=inv.n_gap.reshape(H, W),
        gap_days=inv.gap_days.reshape(H, W).astype(np.float32),
        uncovered=inv.uncovered.reshape(net2.n_epochs - 1, H, W),
        resid_rms=inv.resid_rms.reshape(H, W).astype(np.float32),
        n_ifg=inv.n_ifg.reshape(H, W),
        coh_mean=coh_mean.astype(np.float32),
        ref_mask=ref,
        pairs=np.array(net2.names),
        kinds=np.array(net2.kind),
        dropped_loop=np.array(sorted(bad_names)),
    )
    _write_json(cfg.results_dir / "runs" / f"{spec.name}_process.json", stats)
    print(json.dumps(stats, indent=1, default=_json_default))
    print(f"process {spec.name}: {time.time() - t0:.0f}s")
    return stats


# --------------------------------------------------------------------------- fit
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
        "area_km2_v_vert_below_-100": _round(np.sum(vv < -100) * _pixel_area_km2(lat), 1),
        "area_km2_v_vert_below_-200": _round(np.sum(vv < -200) * _pixel_area_km2(lat), 1),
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


def _pixel_area_km2(lat: np.ndarray) -> float:
    return (0.001 * 111.32 * np.cos(np.radians(np.mean(lat)))) * (0.001 * 110.54)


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
