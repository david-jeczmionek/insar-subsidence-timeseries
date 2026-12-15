"""A read that fails after the retries is not cached, so the next fetch tries it again."""

import urllib.error

import numpy as np
import pytest

from insar_ts import download, licsar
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


@pytest.fixture
def urlopen_errors(monkeypatch):
    """urlopen that raises the queued errors in turn, then answers b"ok"; sleeps are skipped."""
    state = {"errors": [], "calls": 0, "sleeps": 0}

    class Answer:
        def __enter__(self):
            return self

        def __exit__(self, *exc):
            return False

        def read(self):
            return b"ok"

    def urlopen(req, timeout):
        state["calls"] += 1
        if state["errors"]:
            raise state["errors"].pop(0)
        return Answer()

    def http_error(code):
        return urllib.error.HTTPError("https://example.invalid/x", code, "status", {}, None)

    monkeypatch.setattr(licsar.urllib.request, "urlopen", urlopen)
    monkeypatch.setattr(licsar.time, "sleep", lambda s: state.update(sleeps=state["sleeps"] + 1))
    state["http_error"] = http_error
    return state


def test_http_get_does_not_retry_a_missing_file(urlopen_errors):
    urlopen_errors["errors"] = [urlopen_errors["http_error"](404)]
    with pytest.raises(urllib.error.HTTPError) as err:
        licsar.http_get("https://example.invalid/x")
    assert err.value.code == 404
    assert urlopen_errors["calls"] == 1 and urlopen_errors["sleeps"] == 0


@pytest.mark.parametrize("first", ["timeout", "url_error", 503, 429])
def test_http_get_retries_transient_failures(urlopen_errors, first):
    errors = {"timeout": TimeoutError("slow"), "url_error": urllib.error.URLError("reset")}
    urlopen_errors["errors"] = [errors.get(first) or urlopen_errors["http_error"](first)]
    assert licsar.http_get("https://example.invalid/x") == b"ok"
    assert urlopen_errors["calls"] == 2 and urlopen_errors["sleeps"] == 1


def test_http_get_gives_up_after_the_retries(urlopen_errors):
    urlopen_errors["errors"] = [urlopen_errors["http_error"](503) for _ in range(4)]
    with pytest.raises(urllib.error.HTTPError):
        licsar.http_get("https://example.invalid/x", retries=4)
    assert urlopen_errors["calls"] == 4 and urlopen_errors["sleeps"] == 3
