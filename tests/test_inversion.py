from datetime import date

import numpy as np

from insar_ts.inversion import invert_nsbas
from insar_ts.synthetic import make_epochs, make_stack


def test_noise_free_inversion_exact():
    s = make_stack(make_epochs(date(2019, 1, 1), 60), n_pix=50, noise_mm=0.0)
    res = invert_nsbas(s.disp, s.net)
    np.testing.assert_allclose(res.cum, s.cum_true, atol=1e-6)
    assert np.all(res.n_gap == 0) and np.all(res.gap_days == 0)


def test_missing_pixels_per_ifg():
    s = make_stack(make_epochs(date(2019, 1, 1), 60), n_pix=200, noise_mm=0.0, seed=3)
    rng = np.random.default_rng(1)
    disp = s.disp.copy()
    disp[rng.random(disp.shape) < 0.1] = np.nan  # 10 % random holes, many validity patterns
    res = invert_nsbas(disp, s.net, min_ifg=s.net.n_epochs - 1)
    ok = res.n_gap == 0
    assert ok.mean() > 0.8
    np.testing.assert_allclose(res.cum[:, ok], s.cum_true[:, ok], atol=1e-5)


def test_gap_bridged_by_temporal_constraint():
    # pure linear motion: the constraint line is exactly right, so the offset
    # between the two disconnected blocks is recovered
    eps = make_epochs(date(2019, 1, 1), 80)
    s = make_stack(eps, n_pix=30, noise_mm=0.0, seed=2, break_network_after=40)
    assert len(s.net.components()) == 2
    lin = (s.net.t - s.net.t[0])[:, None] * s.velocity
    disp = np.array([lin[j] - lin[i] for i, j in s.net.pairs])
    res = invert_nsbas(disp, s.net, gamma=1e-4)
    assert np.all(res.n_gap == 1)
    assert np.all(
        res.gap_days == (s.net.epochs[41] - s.net.epochs[40]).days
    )  # one 6-day increment bridged
    np.testing.assert_allclose(res.cum, lin, atol=1e-3)
    np.testing.assert_allclose(res.constraint_velocity, s.velocity, rtol=1e-6)


def test_gap_with_seasonal_signal_is_approximate():
    eps = make_epochs(date(2019, 1, 1), 120)
    s = make_stack(eps, n_pix=100, noise_mm=0.0, seed=4, break_network_after=60)
    res = invert_nsbas(s.disp, s.net)
    # within each block the increments are exact; across the gap only the line is used
    err = res.cum - s.cum_true
    first = err[:61] - err[0]
    second = err[61:] - err[61]
    np.testing.assert_allclose(first, 0, atol=1e-5)
    np.testing.assert_allclose(second, 0, atol=1e-5)
    assert np.abs(err[61:].mean(axis=0)).max() < 30  # offset error bounded by seasonal amplitude
