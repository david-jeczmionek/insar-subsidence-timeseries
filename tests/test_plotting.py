"""The gap-hatched velocity map runs on synthetic arrays and leaves gap pixels uncoloured."""

import numpy as np

from insar_ts import plotting
from insar_ts.config import REPO, load


def test_velocity_gap_map_writes_a_figure(tmp_path, monkeypatch):
    cfg = load(REPO / "config" / "mexico_city.toml")
    w, s, e, n = cfg.bbox
    h, wd = 40, 50
    lon = np.linspace(w, e, wd)
    lat = np.linspace(n, s, h)
    v = np.full((h, wd), -50.0, np.float32)
    v[:5] = np.nan  # no velocity
    n_gap = np.zeros((h, wd), np.int32)
    n_gap[20:30, 10:20] = 3
    shown = {}
    real_overlay = plotting._overlay

    def spy(ax, cfg_, fm_, arr, **kw):
        shown["arr"] = np.array(arr)
        return real_overlay(ax, cfg_, fm_, arr, **kw)

    monkeypatch.setattr(plotting, "_overlay", spy)
    out = tmp_path / "gaps.png"
    fm = {"hgt": np.full((h, wd), 2240.0)}
    plotting.velocity_gap_map(
        cfg, fm, {"v_vert": v, "lon": lon, "lat": lat}, n_gap, cfg.primary_reference, out
    )
    assert out.stat().st_size > 10_000
    assert np.isnan(shown["arr"][20:30, 10:20]).all()  # gap pixels are hatched, not coloured
    assert np.isfinite(shown["arr"][5:20]).all()
