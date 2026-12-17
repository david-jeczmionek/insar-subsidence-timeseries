"""Stage 1, fetch: download the LiCSAR crops and select the interferogram network."""

from __future__ import annotations

import csv
import json

import numpy as np

from . import licsar
from .common import (
    _write_json,
    in_period,
    load_frame_meta,
)
from .config import Config
from .network import Network, parse_pair, select_pairs


def coverage_rejections(sel: list[str], metas: dict[str, dict], min_coverage: float) -> set[str]:
    """Selected pairs to replace: AOI coverage too low, or a permanent read error (cached as coverage 0).

    A transient read failure is not a rejection: the pair is retried on the
    next fetch, so a server outage cannot quietly change the network.
    """
    return {p for p in sel if not metas[p].get("transient") and metas[p]["coverage"] < min_coverage}


def select_until_stable(
    available: list[str],
    rules: dict,
    download,
    min_coverage: float,
    max_rounds: int = 10,
) -> tuple[list[str], list[str], dict[str, dict], set[str]]:
    """Select pairs, read the new ones, replace the rejected ones, until nothing new is rejected.

    ``download(pairs)`` returns the metadata of the given pairs. Returns the
    final selection, its pair kinds, the metadata of every pair read and the
    rejected pairs.
    Raises ``RuntimeError`` if the selection still changes after ``max_rounds``,
    instead of going on with a network that contains rejected pairs.
    """
    rejected: set[str] = set()
    metas: dict[str, dict] = {}
    for it in range(max_rounds):
        sel, kinds = select_pairs([p for p in available if p not in rejected], **rules)
        metas.update(download([p for p in sel if p not in metas]))
        bad = coverage_rejections(sel, metas, min_coverage)
        print(
            f"iteration {it}: {len(sel)} pairs selected, {len(bad - rejected)} newly rejected "
            "(coverage or permanent read error)",
            flush=True,
        )
        if bad <= rejected:
            return sel, kinds, metas, rejected
        rejected |= bad
    raise RuntimeError(
        f"pair selection still changing after {max_rounds} rounds ({len(rejected)} pairs rejected); "
        "check min_coverage and the downloaded coverage in the ifg cache"
    )


def transient_failures(metas: dict[str, dict]) -> dict[str, str]:
    return {p: m.get("error", "") for p, m in sorted(metas.items()) if m.get("transient")}


def fetch(
    cfg: Config, workers: int = 4, skip_gacos: bool = False, accept_read_errors: bool = False
) -> None:
    """Choose the network from what LiCSAR has processed and download AOI crops.

    The network table is written before the GACOS delays are fetched, so the
    interferogram-only processing can start while GACOS is still downloading.
    If a pair still fails after the retries, nothing in ``results/`` is written
    and the run stops; rerunning retries only the failed pairs.
    ``accept_read_errors`` instead caches such failures as rejections.
    """
    from .download import download_gacos, download_metadata, download_pairs

    d = cfg.data_dir
    d.mkdir(parents=True, exist_ok=True)
    grid = download_metadata(cfg.frame, cfg.bbox, d)
    fm = load_frame_meta(cfg)
    meta_info = json.loads(str(np.load(d / "frame_meta.npz")["meta"]))
    avail_file = d / "pairs_available.txt"
    if not avail_file.exists():
        avail_file.write_text("\n".join(licsar.list_pairs(cfg.frame)) + "\n")
    available = [p for p in avail_file.read_text().split() if in_period(cfg, p)]
    print(f"{len(available)} pairs processed by LiCSAR in {cfg.start}..{cfg.end}")

    n = cfg.section("network")
    rules = {
        k: n[k]
        for k in (
            "n_short",
            "short_max_days",
            "long_target_days",
            "long_tolerance_days",
            "long_every",
            "long_per_epoch",
        )
    }

    def download(todo: list[str]) -> dict[str, dict]:
        return download_pairs(
            cfg.frame,
            todo,
            grid,
            d / "ifg",
            fm["footprint"],
            n["min_coverage"],
            workers,
            accept_read_errors,
        )

    sel, kinds, metas, rejected = select_until_stable(available, rules, download, n["min_coverage"])
    failed = transient_failures(metas)
    if failed:
        for p, err in failed.items():
            print(f"  read failed: {p}: {err}")
        raise SystemExit(
            f"{len(failed)} pairs could not be read after retries; results/ not updated. Rerun fetch to retry them, "
            "or pass --accept-read-errors to treat them as rejected (this changes the network)."
        )

    sel_kind = dict(zip(sel, kinds))
    net = Network.from_names(sel, kinds)
    epochs = [f"{e:%Y%m%d}" for e in net.epochs]

    rows = []
    for p in sorted(metas):
        m = metas[p]
        a, b = parse_pair(p)
        rows.append(
            {
                "pair": p,
                "dt_days": (b - a).days,
                "kind": sel_kind.get(p, ""),
                "selected": int(p in sel_kind),
                "coverage": round(m["coverage"], 4),
                "bytes": m.get("bytes", 0),
            }
        )
    with open(cfg.results_dir / "network_pairs.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    def summary(gmeta: list[dict]) -> None:
        crops = [
            d / "frame_meta.npz",
            *(d / "ifg" / f"{p}.npz" for p in metas),
            *(d / "gacos" / f"{e}.npz" for e in epochs),
        ]
        _write_json(
            cfg.results_dir / "download_summary.json",
            {
                "frame": cfg.frame,
                "frame_url": licsar.frame_url(cfg.frame),
                "aoi_bbox_wsen": cfg.bbox,
                "period": [str(cfg.start), str(cfg.end)],
                "pairs_in_period": len(available),
                "pairs_downloaded": len(metas),
                "pairs_rejected_coverage": sum("error" not in metas[p] for p in rejected),
                "pairs_rejected_read_error": sorted(p for p in rejected if "error" in metas[p]),
                "files_with_shifted_geotransform": sum(
                    m.get("grid_unw") == "shifted" for m in metas.values()
                ),
                "pairs_selected": len(sel),
                "epochs_selected": net.n_epochs,
                "gacos_epochs_downloaded": sum("url" in m for m in gmeta),
                "gacos_epochs_missing": [m["epoch"] for m in gmeta if "url" not in m],
                "block_bytes_interferograms": sum(m.get("bytes", 0) for m in metas.values()),
                "block_bytes_gacos": sum(m.get("bytes", 0) for m in gmeta),
                "block_bytes_metadata": meta_info.get("bytes"),
                "local_bytes_crops": sum(f.stat().st_size for f in crops if f.exists()),
                "note": "block_bytes = compressed sizes of the TIFF blocks read (GDAL BLOCK_SIZE); excludes headers",
            },
        )

    summary([])
    if not skip_gacos:
        gmeta = download_gacos(cfg.frame, epochs, grid, d / "gacos", workers)
        summary(gmeta)
        # "no GACOS" is a permanent answer (cached); any other error is a read failure that is retried on the
        # next fetch. Exit non-zero, as for interferograms, so the gacos_on run never silently corrects fewer pairs.
        gfailed = [m["epoch"] for m in gmeta if "error" in m and m["error"] != "no GACOS"]
        if gfailed:
            raise SystemExit(
                f"{len(gfailed)} GACOS epochs could not be read after retries ({', '.join(gfailed)}); "
                "rerun fetch to retry them. Until then the gacos_on run corrects fewer pairs."
            )
