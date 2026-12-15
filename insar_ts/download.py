"""Windowed reads of LiCSAR GeoTIFFs over HTTPS with GDAL /vsicurl/.

LiCSAR GeoTIFFs are deflate-compressed (row strips, or 256 x 256 tiles in
re-written files), so a crop costs only the blocks it touches plus the header.
We read just the AOI and store small local arrays. Bytes transferred are
estimated from the compressed block sizes GDAL reports
(``BLOCK_SIZE_<x>_<y>`` in the TIFF metadata domain).

Grid handling: every product of a frame is the same 2868 x 2730 array on the
frame's 0.001 deg grid, but some re-written files carry a geotransform that is
off by half a pixel with a slightly stretched pixel size (checked: valid-data
edges fall on the same column indices as in the coherence and metadata files).
So we cut every file by the *pixel* window defined on the frame's metadata grid
and only check that the file's shape matches and its geotransform agrees to
within one pixel.
"""

from __future__ import annotations

import json
import os
import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from . import licsar

GDAL_ENV = dict(
    GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",
    CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif",
    GDAL_HTTP_MAX_RETRY="5",
    GDAL_HTTP_RETRY_DELAY="3",
    GDAL_HTTP_USERAGENT=licsar.USER_AGENT,
    VSI_CACHE="FALSE",
)

# GDAL falls back to environment variables for config options, which also
# makes them visible in the worker threads used below.
for _k, _v in GDAL_ENV.items():
    os.environ.setdefault(_k, _v)


@dataclass(frozen=True)
class Grid:
    transform: tuple[float, ...]  # (a, b, c, d, e, f) of the full frame grid
    width: int
    height: int
    window: tuple[int, int, int, int]  # col_off, row_off, width, height of the AOI

    @property
    def crop_transform(self) -> list[float]:
        a, b, c, d, e, f = self.transform
        col, row = self.window[0], self.window[1]
        return [a, b, c + a * col, d, e, f + e * row]


def frame_grid(frame: str, bbox: tuple[float, float, float, float]) -> Grid:
    """Reference grid from the frame's metadata (LOS up-component file)."""
    import rasterio
    from rasterio.windows import from_bounds

    with rasterio.open("/vsicurl/" + licsar.metadata_url(frame, "geo.U.tif")) as ds:
        win = from_bounds(*bbox, transform=ds.transform).round_offsets().round_lengths()
        return Grid(
            tuple(ds.transform)[:6],
            ds.width,
            ds.height,
            (int(win.col_off), int(win.row_off), int(win.width), int(win.height)),
        )


def check_grid(ds, grid: Grid) -> str:
    """'same' or 'shifted' (within one pixel); raise if the file is on another grid."""
    if (ds.width, ds.height) != (grid.width, grid.height):
        raise ValueError(f"shape {ds.width}x{ds.height} != frame grid {grid.width}x{grid.height}")
    t = tuple(ds.transform)[:6]
    a, e = grid.transform[0], grid.transform[4]
    if np.allclose(t, grid.transform, rtol=0, atol=1e-9):
        return "same"
    ok_size = abs(t[0] / a - 1) < 1e-3 and abs(t[4] / e - 1) < 1e-3
    ok_origin = abs(t[2] - grid.transform[2]) <= abs(a) and abs(t[5] - grid.transform[5]) <= abs(e)
    if ok_size and ok_origin:
        return "shifted"
    raise ValueError(f"geotransform {t} incompatible with frame grid {grid.transform}")


def read_crop(url: str, grid: Grid) -> tuple[np.ndarray, int, str]:
    """Read the AOI pixel window of a remote GeoTIFF on the frame grid.

    Returns (array, estimated compressed bytes transferred, grid variant).
    """
    import rasterio
    from rasterio.windows import Window

    c0, r0, w, h = grid.window
    with rasterio.open("/vsicurl/" + url) as ds:
        variant = check_grid(ds, grid)
        arr = ds.read(1, window=Window(c0, r0, w, h))
        bh, bw = ds.block_shapes[0]
        nbytes = 0
        for by in range(r0 // bh, (r0 + h - 1) // bh + 1):
            for bx in range(c0 // bw, (c0 + w - 1) // bw + 1):
                size = ds.get_tag_item(f"BLOCK_SIZE_{bx}_{by}", "TIFF", bidx=1)
                nbytes += int(size) if size else 0
    return arr, nbytes, variant


RETRY_DELAY_S = 5.0


def download_pairs(
    frame: str,
    pairs: list[str],
    grid: Grid,
    out_dir: Path,
    footprint: np.ndarray,
    min_coverage: float,
    workers: int = 4,
    accept_read_errors: bool = False,
) -> dict[str, dict]:
    """Crop unw (+ cc) for each pair into ``out_dir/<pair>.npz`` (resumable).

    Coverage = unwrapped fraction of the frame footprint inside the AOI. Some
    acquisitions cover only part of the frame and some interferograms are
    unwrapped over part of it; for those the coherence file is not fetched.
    Rows that were not unwrapped (zeros) compress to almost nothing, so finding
    out costs little.

    Only permanent outcomes are cached: a crop, missing products, or a file on
    another grid. A read that still fails after the retries is returned with
    ``"transient": True`` and not written, so the next call tries it again;
    with ``accept_read_errors`` it is cached as a coverage-0 rejection instead.
    """
    out_dir.mkdir(parents=True, exist_ok=True)

    def one(p):
        f = out_dir / f"{p}.npz"
        if f.exists():
            return json.loads(str(np.load(f)["meta"]))
        try:
            links = licsar.pair_links(frame, p)
            if "geo.unw.tif" not in links or "geo.cc.tif" not in links:
                meta = {"pair": p, "error": "missing products", "coverage": 0.0}
                np.savez_compressed(f, meta=json.dumps(meta))
                return meta
            unw, nb1, var1 = read_crop(links["geo.unw.tif"], grid)
            cov = float(np.mean(((unw != 0) & np.isfinite(unw))[footprint]))
            meta = {"pair": p, "unw_url": links["geo.unw.tif"], "coverage": cov, "grid_unw": var1}
            arrays = {"unw": unw.astype(np.float32)}
            nb2 = 0
            if cov >= min_coverage:
                cc, nb2, var2 = read_crop(links["geo.cc.tif"], grid)
                arrays["cc"] = cc.astype(np.uint8)
                meta["cc_url"] = links["geo.cc.tif"]
                meta["grid_cc"] = var2
            meta["bytes"] = nb1 + nb2
            np.savez_compressed(f, **arrays, meta=json.dumps(meta))
            return meta
        except ValueError as exc:  # incompatible grid: permanent
            meta = {"pair": p, "error": str(exc), "coverage": 0.0}
            np.savez_compressed(f, meta=json.dumps(meta))
            return meta
        except Exception as exc:
            return {"pair": p, "error": str(exc), "coverage": 0.0, "transient": True}

    def one_with_retry(p, attempts: int = 3):
        """Retry transient HTTP/TIFF read failures.

        A pair that still fails is not cached unless read errors are accepted.
        """
        for k in range(attempts):
            meta = one(p)
            if not meta.get("transient"):
                return meta
            if k < attempts - 1:
                time.sleep(RETRY_DELAY_S * (k + 1))
        if accept_read_errors:
            meta.pop("transient")
            np.savez_compressed(out_dir / f"{p}.npz", meta=json.dumps(meta))
        return meta

    metas = {}
    t0 = time.time()
    with ThreadPoolExecutor(workers) as ex:
        for k, m in enumerate(ex.map(one_with_retry, sorted(pairs))):
            metas[m["pair"]] = m
            if k % 25 == 0:
                print(
                    f"pairs {k + 1}/{len(pairs)} {m['pair']} coverage={m.get('coverage', 0):.2f} "
                    f"{m.get('error', '')} [{time.time() - t0:.0f}s]",
                    flush=True,
                )
    return metas


def download_gacos(
    frame: str, epochs: list[str], grid: Grid, out_dir: Path, workers: int = 4
) -> list[dict]:
    """GACOS slant total delay [rad] per epoch, as published by LiCSAR."""
    out_dir.mkdir(parents=True, exist_ok=True)

    def one(e):
        f = out_dir / f"{e}.npz"
        if f.exists():
            return json.loads(str(np.load(f)["meta"]))
        for attempt in range(3):
            try:
                links = licsar.epoch_links(frame, e)
                url = links.get("sltd.geo.tif")
                if url is None:
                    meta = {"epoch": e, "error": "no GACOS"}
                    np.savez_compressed(f, sltd=np.zeros((0, 0), np.float32), meta=json.dumps(meta))
                    return meta
                arr, nb, var = read_crop(url, grid)
                meta = {"epoch": e, "url": url, "bytes": nb, "grid": var}
                np.savez_compressed(f, sltd=arr.astype(np.float32), meta=json.dumps(meta))
                return meta
            except Exception as exc:
                err = str(exc)
                time.sleep(RETRY_DELAY_S * (attempt + 1))
        return {"epoch": e, "error": err}

    with ThreadPoolExecutor(workers) as ex:
        return list(ex.map(one, epochs))


def download_metadata(frame: str, bbox, out_dir: Path) -> Grid:
    """Frame grid, LOS unit vectors (E, N, U), DEM height, baselines and frame metadata."""
    out_dir.mkdir(parents=True, exist_ok=True)
    f = out_dir / "frame_meta.npz"
    if f.exists():
        info = json.loads(str(np.load(f)["meta"]))
        grid = Grid(
            tuple(info["grid_transform"]),
            info["grid_width"],
            info["grid_height"],
            tuple(info["window"]),
        )
    else:
        grid = frame_grid(frame, bbox)
        arrays = {}
        nbytes = 0
        for name in ("geo.E.tif", "geo.N.tif", "geo.U.tif", "geo.hgt.tif"):
            arr, nb, _ = read_crop(licsar.metadata_url(frame, name), grid)
            arrays[name.split(".")[1]] = arr.astype(np.float32)
            nbytes += nb
        info = {
            "transform": grid.crop_transform,
            "grid_transform": list(grid.transform),
            "grid_width": grid.width,
            "grid_height": grid.height,
            "window": list(grid.window),
            "bytes": nbytes,
        }
        np.savez_compressed(f, **arrays, meta=json.dumps(info))
    for name in ("baselines", "metadata.txt"):
        g = out_dir / name
        if not g.exists():
            g.write_bytes(licsar.http_get(f"{licsar.frame_url(frame)}/metadata/{name}"))
    return grid
