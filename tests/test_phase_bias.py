"""Phase-bias experiment: span-bias fit from loop closures and its velocity effect."""

from datetime import date

import numpy as np

from insar_ts.network import Network, pair_name
from insar_ts.phase_bias import (
    fit_span_bias,
    linear_span_velocity,
    loop_design,
    phase_bias_experiment,
    velocity_effect,
)
from insar_ts.synthetic import make_epochs

MM_PER_RAD = 55.4658 / (4 * np.pi)


def _net(n_epochs: int = 40, max_step: int = 4) -> Network:
    """Epochs every 6 days, each joined to the next `max_step` (pairs of 6-24 days)."""
    eps = make_epochs(date(2019, 1, 1), n_epochs)
    names = [
        pair_name(eps[i], eps[j])
        for i in range(n_epochs)
        for j in range(i + 1, min(i + 1 + max_step, n_epochs))
    ]
    return Network.from_names(names)


def test_loop_design_counts_legs_with_sign_and_cannot_see_a_linear_bias():
    net = _net()
    tri = net.triplets()
    A, spans = loop_design(net, tri)
    assert spans.tolist() == [6, 12, 18, 24] and len(tri) > 10
    assert np.linalg.matrix_rank(A) == len(spans) - 1  # only the linear direction is unseen
    assert np.all(A.sum(axis=1) == 1)  # two legs in, one out
    dt = net.dt_days
    a, b, c = tri[0]
    expect = np.zeros(len(spans))
    for k, sign in ((a, 1), (b, 1), (c, -1)):
        expect[np.searchsorted(spans, dt[k])] += sign
    np.testing.assert_array_equal(A[0], expect)
    np.testing.assert_allclose(A @ (0.003 * spans), 0.0, atol=1e-12)  # delta = k s closes to 0


def test_span_bias_is_recovered_from_exact_closures():
    net = _net()
    A, spans = loop_design(net, net.triplets())
    true = 0.05 * np.exp(-spans / 12.0)  # a fading bias
    true -= true[-1] * spans / spans[-1]  # remove the part closures cannot see, so delta(last) = 0
    delta, info = fit_span_bias(A, A @ true, pin=len(spans) - 1)
    np.testing.assert_allclose(delta, true, atol=1e-10)
    assert info["closure_rms_after_fit_rad"] < 1e-10
    # non-finite closures are left out
    y = A @ true
    y[0] = np.nan
    delta2, info2 = fit_span_bias(A, y, pin=len(spans) - 1)
    assert info2["loops"] == len(y) - 1
    np.testing.assert_allclose(delta2, true, atol=1e-10)


def test_velocity_effect_of_a_linear_bias_is_the_invisible_velocity():
    net = _net()
    k = 0.002  # rad per day of span
    v, cum = velocity_effect(net, k * net.dt_days, MM_PER_RAD, gamma=1e-4)
    assert abs(v - linear_span_velocity(k, MM_PER_RAD)) < 0.05
    v0, cum0 = velocity_effect(net, np.zeros(net.n_pairs), MM_PER_RAD, gamma=1e-4)
    assert v0 == 0.0 and np.all(cum0 == 0.0)


def test_experiment_reports_both_variants_and_a_linear_sensitivity():
    net = _net()
    tri = net.triplets()
    A, spans = loop_design(net, tri)
    rng = np.random.default_rng(0)
    closure = A @ (0.04 * np.exp(-spans / 10.0)) + rng.normal(0, 0.01, len(tri))
    out = phase_bias_experiment(net, tri, closure, MM_PER_RAD, 1e-4, up_component=0.7)
    pinned = out["variants"]["longest_span_unbiased"]
    assert pinned["delta_rad_by_span_days"][str(int(spans[-1]))] == 0.0
    assert pinned["v_vert_mm_yr"] == pinned["v_los_mm_yr"] / 0.7
    # the velocity is linear in delta: g . delta equals the full inversion
    g = np.array([out["v_los_mm_yr_per_rad_by_span_days"][str(int(s))] for s in spans])
    d = np.array([pinned["delta_rad_by_span_days"][str(int(s))] for s in spans])
    assert abs(g @ d - pinned["v_los_mm_yr"]) < 1e-6
    assert pinned["v_los_sigma_mm_yr_loops_independent"] > 0
    # the two variants differ by a linear-in-span bias only, so their closures agree
    mn = out["variants"]["minimum_norm"]
    assert abs(mn["closure_rms_after_fit_rad"] - pinned["closure_rms_after_fit_rad"]) < 1e-9
