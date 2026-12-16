"""Cloud-optimised GeoTIFF export of a run's velocity, sigma, gap count and mask.

One single-band COG per layer, on the frame's own WGS 84 longitude/latitude grid
(EPSG:4326, the LiCSAR 0.001 degree pixels of the crop), so the maps open in QGIS
or GDAL without this package. Needs rasterio (the `data` extra).

Layers (units and sign as in the README: mm/yr, positive = towards the satellite / up):

  v_los, v_vert               velocity, LOS and approximate vertical (LOS / up component)
  v_los_sigma_formal          formal sigma of v_los
  v_los_sigma_boot            calibrated block-bootstrap sigma of v_los
  n_gap                       increments of the pixel's own network spanned by no pair
                              (0 = no gaps; -1 = not inverted)
  mask                        1 = has a velocity, 0 = in the frame footprint without one,
                              255 = outside the footprint (nodata)

The sigmas are temporal noise only (see docs/uncertainty.md); pixels with n_gap > 0
carry free offsets and dominate the extreme tails of the map (README, `v_vert_tail`).
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

FLOAT_LAYERS = {
    "v_los": "LOS velocity [mm/yr], positive towards the satellite",
    "v_vert": (
        "approximate vertical velocity [mm/yr] = v_los / up component; assumes no horizontal motion"
    ),
    "v_los_sigma_formal": "formal 1-sigma of v_los [mm/yr], temporal noise only",
    "v_los_sigma_boot": "calibrated block-bootstrap 1-sigma of v_los [mm/yr], temporal noise only",
}
MASK_NODATA = 255
N_GAP_NODATA = -1


def write_cog(
    path: Path,
    array: np.ndarray,
    transform,
    nodata,
    description: str,
    tags: dict[str, str],
    crs: str = "EPSG:4326",
) -> None:
    """Write one band as a deflate-compressed cloud-optimised GeoTIFF."""
    import rasterio
    from rasterio.transform import Affine

    h, w = array.shape
    with rasterio.open(
        path,
        "w",
        driver="COG",
        width=w,
        height=h,
        count=1,
        dtype=array.dtype,
        crs=crs,
        transform=Affine(*list(transform)[:6]),
        nodata=nodata,
        compress="deflate",
    ) as dst:
        dst.write(array, 1)
        dst.set_band_description(1, description)
        dst.update_tags(**tags)


def export_maps(
    out_dir: Path,
    maps: dict[str, np.ndarray],
    n_gap: np.ndarray,
    footprint: np.ndarray,
    transform,
    tags: dict[str, str],
) -> list[Path]:
    """Write the layers of the module docstring to `out_dir`; returns the paths."""
    out_dir.mkdir(parents=True, exist_ok=True)
    written = []
    for name, desc in FLOAT_LAYERS.items():
        path = out_dir / f"{name}.tif"
        write_cog(path, maps[name].astype(np.float32), transform, np.nan, desc, tags)
        written.append(path)
    has_v = np.isfinite(maps["v_los"])
    mask = np.where(footprint, has_v.astype(np.uint8), MASK_NODATA).astype(np.uint8)
    path = out_dir / "mask.tif"
    write_cog(
        path,
        mask,
        transform,
        MASK_NODATA,
        "1 = has a velocity, 0 = in the frame footprint without one, 255 = outside",
        tags,
    )
    written.append(path)
    gaps = np.where(has_v, n_gap, N_GAP_NODATA).astype(np.int16)
    path = out_dir / "n_gap.tif"
    write_cog(
        path,
        gaps,
        transform,
        N_GAP_NODATA,
        "increments of the pixel's own network spanned by no pair (0 = no gaps)",
        tags,
    )
    written.append(path)
    return written


def export_run(cfg, run: str = "primary", out_dir: Path | None = None) -> list[Path]:
    """Export one processed and fitted run (default: data_dir/runs/<run>/geotiff/)."""
    from .pipeline import load_frame_meta

    rdir = cfg.data_dir / "runs" / run
    maps = dict(np.load(rdir / "maps.npz"))
    n_gap = np.load(rdir / "timeseries.npz")["n_gap"]
    fm = load_frame_meta(cfg)
    tags = {
        "run": run,
        "units": "mm/yr",
        "sign": "positive = towards the satellite (LOS) / up (vertical)",
        "reference": "relative to the run's reference area (README)",
        "source": "insar-subsidence-timeseries, COMET LiCSAR interferograms",
    }
    paths = export_maps(
        out_dir or rdir / "geotiff", maps, n_gap, fm["footprint"], fm["transform"], tags
    )
    for p in paths:
        print(p)
    return paths
