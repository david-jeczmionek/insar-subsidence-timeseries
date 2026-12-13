from types import SimpleNamespace

import pytest

from insar_ts.download import Grid, check_grid

GRID = Grid((0.001, 0.0, -101.5010556, 0.0, -0.001, 20.8757778), 2868, 2730, (2201, 1226, 450, 450))


def _ds(transform, w=2868, h=2730):
    return SimpleNamespace(width=w, height=h, transform=transform)


def test_same_grid():
    assert check_grid(_ds(GRID.transform), GRID) == "same"


def test_half_pixel_shifted_rewrite_accepted():
    # geotransform seen in re-written LiCSAR files: same array, metadata off by half a pixel
    t = (0.001000349, 0.0, -101.501555774, 0.0, -0.001000366, 20.876277983)
    assert check_grid(_ds(t), GRID) == "shifted"


def test_other_grid_rejected():
    with pytest.raises(ValueError):
        check_grid(_ds(GRID.transform, w=2000), GRID)
    with pytest.raises(ValueError):
        check_grid(_ds((0.002, 0.0, -101.5, 0.0, -0.002, 20.87)), GRID)


def test_crop_transform():
    a, b, c, d, e, f = GRID.crop_transform
    assert abs(c - (-101.5010556 + 2.201)) < 1e-9 and abs(f - (20.8757778 - 1.226)) < 1e-9
