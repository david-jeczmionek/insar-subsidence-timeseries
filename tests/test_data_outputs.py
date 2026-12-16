"""Checks on the real Mexico City run (need the downloaded crops; skipped in CI)."""

import csv
import json

import numpy as np
import pytest

from insar_ts.config import REPO, load

pytestmark = pytest.mark.data
CFG = load(REPO / "config" / "mexico_city.toml")
TS = CFG.data_dir / "runs" / "primary" / "timeseries.npz"


@pytest.mark.skipif(not TS.exists(), reason="primary run not available")
def test_primary_run_consistent():
    z = np.load(TS)
    maps = np.load(CFG.data_dir / "runs" / "primary" / "maps.npz")
    assert z["cum"].shape[1:] == maps["v_los"].shape
    # time series start at zero by construction
    assert np.nanmax(np.abs(z["cum"][0])) == 0
    # the reference area moves by ~0 relative to itself
    ref = z["ref_mask"] & np.isfinite(maps["v_los"])
    assert abs(np.median(maps["v_los"][ref])) < 5


@pytest.mark.skipif(not (REPO / "results" / "points.csv").exists(), reason="no results")
def test_points_table_matches_run_json():
    with open(REPO / "results" / "points.csv") as fh:
        rows = {r["point"]: r for r in csv.DictReader(fh)}
    fit = json.loads((REPO / "results" / "runs" / "primary_fit.json").read_text())
    for k, r in rows.items():
        assert float(r["v_los"]) == fit["points"][k]["v_los"]


GEOTIFF = CFG.data_dir / "runs" / "primary" / "geotiff"


@pytest.mark.skipif(not (GEOTIFF / "v_vert.tif").exists(), reason="run `make export` first")
def test_exported_geotiffs_match_the_run():
    rasterio = pytest.importorskip("rasterio")
    maps = np.load(CFG.data_dir / "runs" / "primary" / "maps.npz")
    with rasterio.open(GEOTIFF / "v_vert.tif") as src:
        assert src.crs.to_epsg() == 4326
        np.testing.assert_array_equal(src.read(1), maps["v_vert"])
        lon, lat = src.xy(0, 0)  # centre of the first pixel, as in the run's own grid
        assert lon == pytest.approx(maps["lon"][0], abs=1e-9)
        assert lat == pytest.approx(maps["lat"][0], abs=1e-9)
    with rasterio.open(GEOTIFF / "mask.tif") as src:
        assert int((src.read(1) == 1).sum()) == int(np.isfinite(maps["v_los"]).sum())
