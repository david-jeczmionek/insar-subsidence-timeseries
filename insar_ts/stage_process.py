"""Stage 2, process: per-run SBAS/NSBAS inversion of the selected network."""

from __future__ import annotations

import json
import time

import numpy as np

from .common import (
    _json_default,
    _round,
    _write_json,
    grid_coords,
    load_frame_meta,
    site_mask,
)
from .config import Config
from .inversion import invert_nsbas
from .loops import loop_closure
from .runs import RunSpec, load_gacos, load_stack, selected_network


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
