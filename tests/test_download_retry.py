"""A read that fails after the retries is not cached, so the next fetch tries it again."""

import numpy as np
import pytest

from insar_ts import download
from insar_ts.download import Grid, download_pairs
from insar_ts.pipeline import coverage_rejections, transient_failures

GRID = Grid((0.001, 0.0, -99.3, 0.0, -0.001, 19.65), 2868, 2730, (0, 0, 4, 4))
FOOT = np.ones((4, 4), dtype=bool)
LINKS = {
    "geo.unw.tif": "https://example.invalid/a.geo.unw.tif",
    "geo.cc.tif": "https://example.invalid/a.geo.cc.tif",
}


@pytest.fixture
def server(monkeypatch):
    state = {"calls": 0, "failing": True, "links": LINKS}

    def pair_links(frame, pair):
        state["calls"] += 1
        if state["failing"]:
            raise OSError("simulated slow server")
        return state["links"]

    monkeypatch.setattr(download.licsar, "pair_links", pair_links)
    monkeypatch.setattr(
        download, "read_crop", lambda url, grid: (np.full((4, 4), 1.5, np.float32), 100, "same")
    )
    monkeypatch.setattr(download, "RETRY_DELAY_S", 0.0)
    return state


def test_transient_failure_is_retried_on_next_fetch(server, tmp_path):
    pair = "20190101_20190107"
    first = download_pairs("078A_07049_131313", [pair], GRID, tmp_path, FOOT, 0.8, workers=1)
    assert first[pair]["transient"] and server["calls"] == 3
    assert not (tmp_path / f"{pair}.npz").exists()
    assert transient_failures(first) == {pair: "simulated slow server"}
    assert coverage_rejections([pair], first, 0.8) == set()  # not replaced by another pair

    server["failing"] = False
    second = download_pairs("078A_07049_131313", [pair], GRID, tmp_path, FOOT, 0.8, workers=1)
    assert server["calls"] == 4
    assert second[pair]["coverage"] == 1.0 and "error" not in second[pair]
    assert (tmp_path / f"{pair}.npz").exists()


def test_accept_read_errors_caches_the_rejection(server, tmp_path):
    pair = "20190101_20190107"
    m = download_pairs(
        "078A_07049_131313", [pair], GRID, tmp_path, FOOT, 0.8, workers=1, accept_read_errors=True
    )
    assert "transient" not in m[pair] and (tmp_path / f"{pair}.npz").exists()
    assert coverage_rejections([pair], m, 0.8) == {pair}


def test_missing_products_cached_and_not_a_failure(server, tmp_path):
    pair = "20190101_20190113"
    server["failing"] = False
    server["links"] = {}
    m = download_pairs("078A_07049_131313", [pair], GRID, tmp_path, FOOT, 0.8, workers=1)
    assert m[pair]["error"] == "missing products" and (tmp_path / f"{pair}.npz").exists()
    assert transient_failures(m) == {}
    assert coverage_rejections([pair], m, 0.8) == {pair}
    calls = server["calls"]
    download_pairs("078A_07049_131313", [pair], GRID, tmp_path, FOOT, 0.8, workers=1)
    assert server["calls"] == calls  # permanent outcome: read from the cache
