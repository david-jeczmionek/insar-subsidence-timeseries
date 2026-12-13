from datetime import date

import numpy as np

from insar_ts.model import block_bootstrap_params, block_bootstrap_velocity, epoch_weights, fit_wls
from insar_ts.network import decimal_year
from insar_ts.synthetic import make_epochs


def _series(n_pix=500, noise=2.0, seed=0, step=None):
    rng = np.random.default_rng(seed)
    t = np.array([decimal_year(d) for d in make_epochs(date(2019, 1, 1), 180)])
    v = rng.uniform(-300, 10, n_pix)
    A = rng.uniform(-8, 8, n_pix)
    B = rng.uniform(-8, 8, n_pix)
    D = 5 + np.outer(t - t.mean(), v) + np.outer(np.sin(2 * np.pi * t), A) + np.outer(np.cos(2 * np.pi * t), B)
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
