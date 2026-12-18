"""Synthetic stacks with unwrapping errors, gaps and noise, through the processing chain.

The first test checks the numerical core (loops -> NSBAS -> a plain linear + seasonal fit).
The second runs the pipeline's own stages, process() and fit_run(), on a synthetic data
folder, so the per-pixel network gaps go through fit_trajectories as in a real run.
"""

import csv
import dataclasses
import json
from datetime import date
from pathlib import Path

import numpy as np

from insar_ts import config as config_mod
from insar_ts.common import grid_coords, site_mask
from insar_ts.config import Site
from insar_ts.inversion import invert_nsbas
from insar_ts.loops import loop_closure
from insar_ts.model import block_bootstrap_velocity, fit_wls
from insar_ts.pipeline import RunSpec, fit_run, process
from insar_ts.synthetic import make_epochs, make_stack

MM_PER_RAD = 55.4658 / (4 * np.pi)
REPO = Path(__file__).resolve().parents[1]


def test_chain_recovers_velocity_with_injected_errors():
    s = make_stack(
        make_epochs(date(2019, 1, 1), 150, gap=(70, 4)), n_pix=800, noise_mm=1.5, seed=11
    )
    ph = -s.disp / MM_PER_RAD
    rng = np.random.default_rng(0)
    # unwrapping errors: +-2 pi patches in 5 % of short pairs
    short = np.flatnonzero(np.array(s.net.kind) == "short")
    for k in rng.choice(short, size=max(1, len(short) // 20), replace=False):
        a = rng.integers(0, 600)
        ph[k, a : a + 150] += 2 * np.pi * rng.choice([-1, 1])
    res = loop_closure(ph, s.net.triplets())
    ph_clean = ph.copy()
    ph_clean[res.null_mask] = np.nan
    disp = -ph_clean * MM_PER_RAD
    inv = invert_nsbas(disp, s.net, min_ifg=s.net.n_epochs // 2)
    fit = fit_wls(s.net.t, inv.cum)
    err = fit.get("velocity") - s.velocity
    assert np.sqrt(np.mean(err**2)) < 1.0  # mm/yr, with 2 pi = 27.7 mm errors injected
    # within the first connected block (before the gap) the time series match the
    # truth up to the per-epoch noise; without nulling, 2 pi errors leak in
    inv_raw = invert_nsbas(-ph * MM_PER_RAD, s.net, min_ifg=s.net.n_epochs // 2)
    first = slice(0, 70)
    rms_clean = np.sqrt(np.mean((inv.cum[first] - s.cum_true[first]) ** 2))
    rms_raw = np.sqrt(np.mean((inv_raw.cum[first] - s.cum_true[first]) ** 2))
    noise_floor = np.sqrt(2) * 1.5  # cum is relative to the (noisy) first epoch
    assert rms_clean < 1.1 * noise_floor
    assert rms_raw > rms_clean + 0.3
    assert np.median(inv.resid_rms) < 0.1 * np.median(inv_raw.resid_rms[inv_raw.resid_rms > 0])
    boot = block_bootstrap_velocity(fit, inv.cum, block_len=10, n_boot=200)
    assert np.all(boot["std"] > 0)


def _write_data_folder(cfg, net, ph, shape, transform):
    """The files process() reads: frame_meta.npz, ifg/<pair>.npz (0 = no data) and the pair list."""
    (cfg.data_dir / "ifg").mkdir(parents=True)
    cfg.results_dir.mkdir()
    for name, p in zip(net.names, ph):
        np.savez(
            cfg.data_dir / "ifg" / f"{name}.npz",
            unw=p.reshape(shape).astype(np.float32),
            cc=np.full(shape, 200, np.uint8),  # coherence 0.78
        )
    np.savez(
        cfg.data_dir / "frame_meta.npz",
        E=np.full(shape, -0.6),
        N=np.full(shape, -0.1),
        U=np.full(shape, 0.7),
        hgt=np.full(shape, 2240.0),
        meta=np.array(json.dumps({"transform": transform})),
    )
    with open(cfg.results_dir / "network_pairs.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["pair", "kind", "dt_days", "selected"])
        for name, kind, dt in zip(net.names, net.kind, net.dt_days):
            w.writerow([name, kind, int(dt), 1])


def test_pipeline_stages_recover_velocity_on_a_gapped_stack(tmp_path):
    shape, gap_after = (20, 40), 100
    n_pix = shape[0] * shape[1]
    transform = [0.001, 0.0, -99.10, 0.0, -0.001, 19.42]
    lon, lat = grid_coords(transform, shape)
    site = Site("ref", "synthetic reference", -99.097, 19.417, 0.0029)
    ref = site_mask(lon, lat, site).ravel()
    assert ref.sum() == 36
    cfg = dataclasses.replace(
        config_mod.load(REPO / "config" / "mexico_city.toml"),
        data_dir=tmp_path / "data",
        results_dir=tmp_path / "results",
        references={"ref": site},
        primary_reference="ref",
        points={},
    )
    net = make_stack(make_epochs(date(2019, 1, 1), 150, gap=(70, 4)), n_pix=4, seed=11).net
    t = net.t
    rng = np.random.default_rng(5)
    v = rng.uniform(-300, 20, n_pix)
    a, b = rng.uniform(-10, 10, n_pix), rng.uniform(-10, 10, n_pix)
    v[ref] = a[ref] = b[ref] = 0.0  # a stable reference window, as in the real run
    motion = (t - t[0])[:, None] * v + np.sin(2 * np.pi * t)[:, None] * a
    motion += np.cos(2 * np.pi * t)[:, None] * b
    obs = motion - motion[0] + rng.normal(0, 1.5, motion.shape)
    ph = -np.array([obs[j] - obs[i] for i, j in net.pairs]) / cfg.mm_per_rad
    # unwrapping errors: +-2 pi on 40 pixels in 5 % of the short pairs
    short = np.flatnonzero(np.array(net.kind) == "short")
    hit = rng.choice(short, size=len(short) // 20, replace=False)
    for k in hit:
        a0 = rng.integers(300, 740)
        ph[k, a0 : a0 + 40] += 2 * np.pi * rng.choice([-1, 1])
    # a network gap for a quarter of the pixels: every pair across epoch 100 -> 101 is missing
    gapped = np.arange(n_pix) >= 600
    across = np.array([i <= gap_after < j for i, j in net.pairs])
    ph[np.ix_(across, gapped)] = 0.0
    _write_data_folder(cfg, net, ph, shape, transform)

    spec = RunSpec("primary", "ref", gacos=False, network="short_only")
    stats = process(cfg, spec)
    summary = fit_run(cfg, spec)

    used = np.array(net.kind) == "short"
    n_valid = used.sum() * n_pix - (across & used).sum() * gapped.sum()
    assert stats["pairs_dropped_loop"] == 0
    assert abs(stats["pixel_pairs_nulled_fraction"] - len(hit) * 40 / n_valid) < 2e-4
    assert stats["pixels_inverted"] == n_pix and stats["pixels_with_gaps"] == gapped.sum()
    ts = np.load(cfg.data_dir / "runs" / "primary" / "timeseries.npz")
    assert np.array_equal(ts["n_gap"].ravel(), gapped.astype(int))
    maps = np.load(cfg.data_dir / "runs" / "primary" / "maps.npz")
    err = maps["v_los"].ravel() - v
    assert np.sqrt(np.mean(err[~gapped] ** 2)) < 1.0  # mm/yr
    assert np.sqrt(np.mean(err[gapped] ** 2)) < 1.0  # the free offset absorbs the bridged gap
    assert np.allclose(maps["v_vert"], maps["v_los"] / 0.7)
    # without the gap offset the line-bridged series bias the gap pixels' rates
    cum = ts["cum"].reshape(ts["cum"].shape[0], -1).astype(float)
    plain = fit_wls(t, cum[:, gapped]).get("velocity")
    assert np.sqrt(np.mean((plain - v[gapped]) ** 2)) > 2.0
    by_gap = summary["sigma_formal_median_by_gap_count"]
    assert by_gap["1"]["pixels"] == gapped.sum()
    assert by_gap["1"]["sigma_formal"] > by_gap["0"]["sigma_formal"]
    assert (cfg.results_dir / "runs" / "primary_fit.json").exists()
