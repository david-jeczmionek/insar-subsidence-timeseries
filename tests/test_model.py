from datetime import date

import numpy as np

from insar_ts.inversion import invert_nsbas
from insar_ts.model import (
    block_bootstrap_params,
    block_bootstrap_velocity,
    epoch_weights,
    fit_trajectories,
    fit_wls,
    white_noise_boot_ratio,
)
from insar_ts.network import decimal_year
from insar_ts.synthetic import make_epochs, make_stack


def _series(n_pix=500, noise=2.0, seed=0, step=None):
    rng = np.random.default_rng(seed)
    t = np.array([decimal_year(d) for d in make_epochs(date(2019, 1, 1), 180)])
    v = rng.uniform(-300, 10, n_pix)
    A = rng.uniform(-8, 8, n_pix)
    B = rng.uniform(-8, 8, n_pix)
    D = (
        5
        + np.outer(t - t.mean(), v)
        + np.outer(np.sin(2 * np.pi * t), A)
        + np.outer(np.cos(2 * np.pi * t), B)
    )
    if step is not None:
        D += np.outer(t >= step, np.full(n_pix, -15.0))
    D += rng.normal(0, noise, D.shape)
    return t, D, v, A, B


def test_recovers_velocity_and_seasonal_terms():
    t, D, v, A, B = _series()
    fit = fit_wls(t, D)
    for name, truth in (("velocity", v), ("sin", A), ("cos", B)):
        err = fit.get(name) - truth
        assert np.all(np.abs(err) < 5 * fit.sigma(name)), name
        assert np.sqrt(np.mean(err**2)) < 0.4, name
    # formal sigma is calibrated for white noise: z-scores have unit spread
    z = (fit.get("velocity") - v) / fit.sigma("velocity")
    assert 0.85 < z.std() < 1.15
    assert np.all(fit.r2[np.abs(v) > 50] > 0.9)  # R^2 is low only where there is little signal


def test_step_term():
    t, D, v, *_ = _series(step=2020.5)
    fit = fit_wls(t, D, step_time=2020.5)
    assert np.all(np.abs(fit.get("step") + 15.0) < 5 * fit.sigma("step"))
    assert abs(np.mean(fit.get("step")) + 15.0) < 0.1
    assert np.all(np.abs(fit.get("velocity") - v) < 5 * fit.sigma("velocity"))


def test_amplitude_and_peak_day():
    t = np.linspace(2019, 2022, 150)
    D = (10 * np.cos(2 * np.pi * (t - 100 / 365.25)))[:, None]
    fit = fit_wls(t, D)
    amp, _ = fit.seasonal_amplitude()
    assert abs(amp[0] - 10) < 1e-6
    assert abs(fit.peak_day_of_year()[0] - 100) < 0.5


def test_epoch_weights_downweight_noisy_epochs():
    t, D, *_ = _series(noise=1.0)
    rng = np.random.default_rng(5)
    noisy = np.arange(0, 180, 9)
    D[noisy] += rng.normal(0, 10, (len(noisy), D.shape[1]))
    w = epoch_weights(t, D)
    assert w[noisy].max() < 0.1 * np.median(w)


def test_block_bootstrap_inflates_sigma_for_correlated_noise():
    rng = np.random.default_rng(7)
    t, D, v, *_ = _series(noise=0.0)
    n, p = D.shape
    # AR(1) noise with long memory: formal sigma underestimates, bootstrap should not
    e = np.zeros((n, p))
    for i in range(1, n):
        e[i] = 0.9 * e[i - 1] + rng.normal(0, 2.0, p)
    fit = fit_wls(t, D + e)
    boot = block_bootstrap_velocity(fit, D + e, block_len=15, n_boot=300)
    ratio = np.median(boot["std"] / fit.sigma("velocity"))
    assert ratio > 1.5
    err = np.abs(fit.get("velocity") - v)
    # bootstrap 95 % interval covers the truth much more often than the formal one
    cover_boot = np.mean((v >= boot["p2.5"]) & (v <= boot["p97.5"]))
    cover_formal = np.mean(err <= 1.96 * fit.sigma("velocity"))
    assert cover_boot > cover_formal + 0.1


def test_bootstrap_params_shape():
    t, D, *_ = _series(n_pix=20)
    fit = fit_wls(t, D)
    reps = block_bootstrap_params(fit, D, np.array([0, 3, 5]), block_len=10, n_boot=50)
    assert reps.shape == (50, 4, 3)


def _irregular_epochs(n=98, seed=3):
    """About two years of 6-day epochs with some 12-24 day holes, as in the primary network."""
    rng = np.random.default_rng(seed)
    steps = rng.choice([6, 6, 6, 6, 12, 18, 24], size=n - 1)
    days = np.concatenate([[0], np.cumsum(steps)])
    return 2019.0 + days / 365.25


def test_block_bootstrap_white_noise_baseline():
    # heteroscedastic white noise: the formal sigma is right, the raw 10-epoch block
    # bootstrap reads low, and dividing by the exact white-noise ratio brings it back
    rng = np.random.default_rng(11)
    t = _irregular_epochs()
    w = rng.uniform(0.2, 3.0, t.size)
    w /= w.mean()
    n_pix = 3000
    v = rng.uniform(-200, 0, n_pix)
    D = np.outer(t - t.mean(), v) + rng.normal(0, 1, (t.size, n_pix)) * (4.0 / np.sqrt(w))[:, None]
    fit = fit_wls(t, D, w)
    sd_true = np.std(fit.get("velocity") - v)
    assert 0.95 < np.median(fit.sigma("velocity")) / sd_true < 1.05
    boot = block_bootstrap_velocity(fit, D, block_len=10, n_boot=300)
    ratio = white_noise_boot_ratio(fit, 10)[0]
    assert np.median(boot["std"]) / sd_true < 0.92
    assert 0.9 < np.median(boot["std"] / ratio) / sd_true < 1.1
    # the analytic ratio matches the Monte Carlo one (root-mean-square over pixels)
    assert abs(np.sqrt(np.mean(boot["std"] ** 2)) / sd_true - ratio) < 0.04
    assert (
        white_noise_boot_ratio(fit, 1)[0]
        > white_noise_boot_ratio(fit, 10)[0]
        > white_noise_boot_ratio(fit, 20)[0]
    )


def test_gap_offsets_give_calibrated_sigma():
    # a mid-series interval no pair spans: NSBAS bridges it with a line, which is wrong by
    # up to the seasonal amplitude. A free offset across it removes that error, and its
    # sigma covers the noise.
    eps = make_epochs(date(2019, 1, 1), 120)
    s = make_stack(eps, n_pix=2000, noise_mm=3.0, seed=21, break_network_after=60)
    inv = invert_nsbas(s.disp, s.net)
    assert np.all(inv.uncovered.sum(axis=0) == 1) and np.all(inv.uncovered[60])
    t = s.net.t
    w = np.ones(t.size)
    maps, info = fit_trajectories(t, inv.cum, w, inv.uncovered, block_len=10, n_boot=200)
    assert info["designs"] == 1 and info["pixels_rank_deficient"] == 0
    err = maps["velocity"] - s.velocity
    assert abs(err.mean()) < 3 * err.std() / np.sqrt(err.size)  # unbiased
    assert 0.85 < np.median(maps["velocity_sigma"]) / err.std() < 1.15
    assert 0.85 < np.median(maps["velocity_sigma_boot"]) / err.std() < 1.15
    old = fit_wls(t, inv.cum, w)  # bridged epochs counted as data
    err_old = old.get("velocity") - s.velocity
    assert np.median(old.sigma("velocity")) < 0.2 * err_old.std()
    assert err_old.std() > 3 * err.std()  # the line ignores the seasonal term across the gap


def test_gap_offsets_noise_only():
    # without any seasonal or nonlinear signal the bridged fit is still overconfident by about 2x
    # (its velocity is more precise here, because the line happens to be the true model)
    eps = make_epochs(date(2019, 1, 1), 100)
    s = make_stack(eps, n_pix=3000, noise_mm=3.0, seed=5, break_network_after=50)
    lin = (s.net.t - s.net.t[0])[:, None] * s.velocity
    rng = np.random.default_rng(2)
    obs = lin + rng.normal(0, 3.0, lin.shape)
    disp = np.array([obs[j] - obs[i] for i, j in s.net.pairs])
    inv = invert_nsbas(disp, s.net)
    t = s.net.t
    maps, _ = fit_trajectories(t, inv.cum, np.ones(t.size), inv.uncovered, block_len=10, n_boot=100)
    err = maps["velocity"] - s.velocity
    assert 0.85 < np.median(maps["velocity_sigma"]) / err.std() < 1.15
    old = fit_wls(t, inv.cum)
    assert np.median(old.sigma("velocity")) < 0.6 * np.std(old.get("velocity") - s.velocity)


def test_isolated_epoch_costs_one_dof():
    # two consecutive uncovered intervals leave an epoch with no pair: it is fitted exactly
    t = np.linspace(2019, 2021, 60)
    rng = np.random.default_rng(0)
    D = (-100 * (t - t.mean()))[:, None] + rng.normal(0, 2, (60, 50))
    unc = np.zeros((59, 50), dtype=bool)
    unc[29:31] = True
    maps, _ = fit_trajectories(t, D, np.ones(60), unc, block_len=5, n_boot=50)
    assert np.all(maps["dof"] == 60 - 6)
    fit = fit_wls(t, D, gap_times=t[[30, 31]])
    np.testing.assert_allclose((D - fit.predict())[30], 0, atol=1e-9)
