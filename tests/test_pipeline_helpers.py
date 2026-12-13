from types import SimpleNamespace

import numpy as np

from insar_ts.analysis import nan_median_filter
from insar_ts.pipeline import grid_coords, site_mask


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
