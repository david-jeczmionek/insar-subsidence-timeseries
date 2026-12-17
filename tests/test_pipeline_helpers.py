from datetime import date, timedelta
from types import SimpleNamespace

import numpy as np
import pytest

from insar_ts.analysis import nan_median_filter
from insar_ts.pipeline import grid_coords, select_until_stable, site_mask


def test_grid_coords_pixel_centres():
    lon, lat = grid_coords([0.001, 0, -99.3, 0, -0.001, 19.65], (450, 450))
    assert np.isclose(lon[0], -99.2995) and np.isclose(lat[0], 19.6495)
    assert np.isclose(lon[-1], -98.8505) and np.isclose(lat[-1], 19.2005)


def test_site_mask_box_and_disc():
    lon, lat = grid_coords([0.001, 0, -99.3, 0, -0.001, 19.65], (450, 450))
    box = site_mask(lon, lat, SimpleNamespace(lon=-99.1, lat=19.4, half_size_deg=0.005))
    assert box.sum() == 100  # 10 x 10 pixels at 0.001 deg
    disc = site_mask(lon, lat, SimpleNamespace(lon=-99.1, lat=19.4), radius_m=250)
    # ~ pi * 250^2 / (105 m * 110.5 m) pixels
    assert 14 <= disc.sum() <= 24


def test_nan_median_filter_ignores_gaps():
    v = np.full((7, 7), 10.0)
    v[3, 3] = -50.0  # a single outlier is removed by the median
    v[:2, :] = np.nan  # coherence gap along the top edge
    out = nan_median_filter(v, 5)
    assert out[3, 3] == 10.0
    assert out[2, 3] == 10.0  # NaN neighbours are skipped, not propagated
    assert np.isnan(out[0, 0])  # fewer than half of the window valid


def test_vertical_tail_counts_gap_pixels():
    from insar_ts.pipeline import _vertical_tail

    vv = np.concatenate([np.linspace(-300, 0, 990), np.full(5, -400.0), np.full(5, 50.0)])
    n_gap = np.concatenate([np.zeros(990, int), np.ones(10, int)])
    tail = _vertical_tail(vv, n_gap)
    assert tail["share_gap_pixels_above_+20_mm_yr"] == 1.0
    assert tail["share_gap_pixels_beyond_p0.1"] == 1.0
    assert tail["p0.1_no_gap_pixels_mm_yr"] > tail["p0.1_all_mm_yr"]
    assert tail["max_no_gap_pixels_mm_yr"] == 0.0


def test_rates_by_year_recovers_two_rates():
    from insar_ts.pipeline import _rates_by_year

    t = np.linspace(2019.0, 2021.0, 98)
    y = np.where(t < 2020, -100 * (t - 2019), -100 - 200 * (t - 2020)) + 5 * np.sin(2 * np.pi * t)
    r = _rates_by_year(t, y, np.ones_like(t), None, 2020.0, ())
    assert abs(r["v_los_first_year_mm_yr"] + 100) < 3
    assert abs(r["v_los_second_year_mm_yr"] + 200) < 3


def _quadrangle_km2(lat0, lat1, dlon_deg):
    """Closed-form area of a WGS84 quadrangle between two parallels (authalic formula)."""
    a, f = 6_378_137.0, 1 / 298.257223563
    e2 = f * (2 - f)
    e = np.sqrt(e2)

    def g(p):
        s = np.sin(np.radians(p))
        return s / (1 - e2 * s**2) + np.log((1 + e * s) / (1 - e * s)) / (2 * e)

    return a**2 * (1 - e2) / 2 * np.radians(dlon_deg) * abs(g(lat1) - g(lat0)) / 1e6


def test_pixel_area_follows_latitude_on_the_wgs84_ellipsoid():
    from insar_ts.pipeline import _pixel_area_km2

    # a 1 x 1 degree box (19-20 N) in 0.01-degree cells adds up to the closed-form area
    transform = [0.01, 0.0, -99.5, 0.0, -0.01, 20.0]
    lon, lat = grid_coords(transform, (100, 100))
    rows = _pixel_area_km2(transform, lat)
    assert rows.shape == (100,)
    assert rows.sum() * 100 == pytest.approx(_quadrangle_km2(19.0, 20.0, 1.0), rel=1e-8)
    # each row matches its own quadrangle, and cells shrink towards the pole
    assert rows[0] == pytest.approx(_quadrangle_km2(19.99, 20.0, 0.01), rel=1e-8)
    assert np.all(np.diff(rows) > 0)
    # the pixel size comes from the transform, not from a fixed 0.001 degrees
    small = [0.001, 0.0, -99.3, 0.0, -0.001, 19.65]
    big = [0.002, 0.0, -99.3, 0.0, -0.002, 19.65]
    assert _pixel_area_km2(big, [19.4])[0] == pytest.approx(4 * _pixel_area_km2(small, [19.4])[0])
    # the earlier constant degree lengths (110.54 km per degree of latitude, the equator's)
    # made a cell at 19.4 N 0.1-0.3 % too small
    constant = (0.001 * 111.32 * np.cos(np.radians(19.4))) * (0.001 * 110.54)
    assert 1.001 < _pixel_area_km2(small, [19.4])[0] / constant < 1.003


DAYS = [date(2019, 1, 1) + timedelta(days=6 * k) for k in range(6)]
ALL_PAIRS = [f"{a:%Y%m%d}_{b:%Y%m%d}" for i, a in enumerate(DAYS) for b in DAYS[i + 1 :]]
RULES = dict(
    n_short=1,
    short_max_days=48,
    long_target_days=365,
    long_tolerance_days=24,
    long_every=4,
    long_per_epoch=2,
)


def _reader(low_coverage):
    calls = []

    def download(pairs):
        calls.append(list(pairs))
        return {p: {"pair": p, "coverage": 0.1 if low_coverage(p) else 1.0} for p in pairs}

    return download, calls


def test_rejected_pair_is_replaced_and_only_new_pairs_are_read():
    first = ALL_PAIRS[0]  # first epoch to the next one
    download, calls = _reader(lambda p: p == first)
    sel, kinds, metas, rejected = select_until_stable(ALL_PAIRS, RULES, download, 0.8)
    assert rejected == {first} and first not in sel and "20190101_20190113" in sel
    assert len(calls) == 2 and calls[1] == ["20190101_20190113"]
    assert set(metas) == set(calls[0]) | {"20190101_20190113"}


def test_selection_that_does_not_settle_raises():
    # Every pair from the first epoch has low coverage: each round rejects one more.
    download, calls = _reader(lambda p: p.startswith("20190101_"))
    with pytest.raises(RuntimeError, match="still changing after 3 rounds"):
        select_until_stable(ALL_PAIRS, RULES, download, 0.8, max_rounds=3)
    sel, _, _, rejected = select_until_stable(ALL_PAIRS, RULES, download, 0.8, max_rounds=10)
    assert len(rejected) == 5  # all five pairs from the first epoch
    assert not any(p.startswith("20190101_") for p in sel)
