"""GeoTIFF (COG) export: georeferencing, values, nodata and the gap/mask layers."""

import json
from types import SimpleNamespace

import numpy as np
import pytest

from insar_ts.export import FLOAT_LAYERS, export_run

rasterio = pytest.importorskip("rasterio")

# a 0.001 degree crop like the LiCSAR one (Affine order: a, b, c, d, e, f)
TRANSFORM = [0.001, 0.0, -99.3005, 0.0, -0.001, 19.6505]


def _fake_run(root, h=6, w=8):
    rng = np.random.default_rng(0)
    U = np.full((h, w), 0.71, np.float32)
    U[0, 0] = 0.0  # outside the frame footprint
    np.savez_compressed(
        root / "frame_meta.npz",
        E=np.zeros((h, w), np.float32),
        N=np.zeros((h, w), np.float32),
        U=U,
        hgt=np.zeros((h, w), np.float32),
        meta=json.dumps({"transform": TRANSFORM}),
    )
    run = root / "runs" / "primary"
    run.mkdir(parents=True)
    maps = {k: rng.normal(size=(h, w)).astype(np.float32) for k in FLOAT_LAYERS}
    for k in maps:
        maps[k][0, :2] = np.nan  # no velocity: outside the footprint and one masked pixel
    np.savez_compressed(run / "maps.npz", **maps)
    n_gap = np.zeros((h, w), np.int32)
    n_gap[2, 3] = 4
    n_gap[0, :2] = -1
    np.savez_compressed(run / "timeseries.npz", n_gap=n_gap)
    return maps, n_gap


def test_export_writes_georeferenced_cogs(tmp_path):
    maps, n_gap = _fake_run(tmp_path)
    paths = export_run(SimpleNamespace(data_dir=tmp_path), "primary", tmp_path / "out")
    assert sorted(p.name for p in paths) == sorted(
        [f"{k}.tif" for k in FLOAT_LAYERS] + ["mask.tif", "n_gap.tif"]
    )
    for p in paths:
        with rasterio.open(p) as src:
            assert src.crs.to_epsg() == 4326
            assert list(src.transform)[:6] == pytest.approx(TRANSFORM, abs=1e-12)
            assert src.tags(ns="IMAGE_STRUCTURE")["LAYOUT"] == "COG"
            assert src.tags()["units"] == "mm/yr"
            # pixel (row 2, col 3) is centred where grid_coords puts it
            lon, lat = src.xy(2, 3)
            assert lon == pytest.approx(-99.3005 + 0.001 * 3.5)
            assert lat == pytest.approx(19.6505 - 0.001 * 2.5)
    for k in FLOAT_LAYERS:
        with rasterio.open(tmp_path / "out" / f"{k}.tif") as src:
            np.testing.assert_array_equal(src.read(1), maps[k])
            assert np.isnan(src.nodata)
    with rasterio.open(tmp_path / "out" / "mask.tif") as src:
        mask = src.read(1)
        assert src.nodata == 255
    assert mask[0, 0] == 255 and mask[0, 1] == 0 and mask[1, 1] == 1
    with rasterio.open(tmp_path / "out" / "n_gap.tif") as src:
        gaps = src.read(1)
        assert src.nodata == -1 and gaps.dtype == np.int16
    assert gaps[2, 3] == 4 and gaps[0, 1] == -1 and gaps[1, 1] == 0
