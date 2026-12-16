"""Figures for the README (matplotlib, colour-blind-safe blue/orange palette)."""

from __future__ import annotations

import csv
from datetime import datetime, timedelta

import matplotlib

matplotlib.use("Agg")
import matplotlib.patheffects as pe  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import LightSource, LinearSegmentedColormap, TwoSlopeNorm  # noqa: E402

from .config import Config  # noqa: E402
from .licsar import parse_baselines  # noqa: E402
from .network import parse_pair  # noqa: E402
from .pipeline import load_frame_meta  # noqa: E402

BLUE = "#257de0"
ORANGE = "#f47230"
GREY = "#8c8c8c"

# diverging map with the neutral colour exactly at the centre (0 mm/yr with TwoSlopeNorm)
CMAP_DIV = LinearSegmentedColormap.from_list(
    "sub",
    [
        (0.0, "#5c1f00"),
        (0.15, "#b8480f"),
        (0.3, ORANGE),
        (0.44, "#fbd2b6"),
        (0.5, "#f4f4f4"),
        (0.6, "#a9cbf3"),
        (0.8, BLUE),
        (1.0, "#0d3b73"),
    ],
)
CMAP_BLUE = LinearSegmentedColormap.from_list("seqb", ["#f4f4f4", "#a9cbf3", BLUE, "#0d3b73"])
CMAP_ORANGE = LinearSegmentedColormap.from_list("seqo", ["#f4f4f4", "#fbd2b6", ORANGE, "#5c1f00"])

LABEL_OFFSETS = {
    "nezahualcoyotl": (8, -14),
    "airport": (8, 6),
    "centro": (-8, 8),
    "guadalupe": (8, 4),
}
NETWORK_LABEL = {
    "short_only": "6-48 d pairs",
    "full": "6-48 d + 1-year pairs",
    "no_6day": "12-48 d + 1-year pairs",
    "short_only_no_6day": "12-48 d pairs",
}


def _network_label(cfg: Config) -> str:
    return NETWORK_LABEL[cfg.section("network")["primary"]]


def _style():
    plt.rcParams.update(
        {"font.size": 10, "axes.titlesize": 11, "figure.dpi": 110, "savefig.dpi": 150}
    )


def _hillshade(hgt: np.ndarray) -> np.ndarray:
    h = np.where(hgt > 0, hgt, np.nan)
    h = np.where(np.isfinite(h), h, np.nanmedian(h))
    ls = LightSource(azdeg=315, altdeg=40)
    return ls.hillshade(h, vert_exag=0.02, dx=100, dy=100)


def _map_axes(ax, cfg: Config, fm: dict):
    w, s, e, n = cfg.bbox
    ax.imshow(
        _hillshade(fm["hgt"]),
        cmap="gray",
        extent=(w, e, s, n),
        vmin=0,
        vmax=1,
        interpolation="bilinear",
    )
    ax.set_aspect(1 / np.cos(np.radians(0.5 * (s + n))))
    ax.set_xlabel("Longitude [deg E]")
    ax.set_ylabel("Latitude [deg N]")
    ax.set_xlim(w, e)
    ax.set_ylim(s, n)


def _overlay(ax, cfg: Config, fm: dict, arr, **kw):
    w, s, e, n = cfg.bbox
    return ax.imshow(np.ma.masked_invalid(arr), extent=(w, e, s, n), interpolation="nearest", **kw)


def _mark_sites(ax, cfg: Config, run_ref: str, labels: bool = True):
    halo = [pe.withStroke(linewidth=2.5, foreground="white")]
    for key, p in cfg.points.items():
        ax.plot(p.lon, p.lat, "o", ms=5, mfc="none", mec="black", mew=1.4)
        if labels:
            dx, dy = LABEL_OFFSETS.get(key, (6, 6))
            ax.annotate(
                p.label,
                (p.lon, p.lat),
                xytext=(dx, dy),
                textcoords="offset points",
                fontsize=8,
                ha="right" if dx < 0 else "left",
                path_effects=halo,
            )
    r = cfg.references[run_ref]
    h = r.half_size_deg
    ax.add_patch(
        plt.Rectangle((r.lon - h, r.lat - h), 2 * h, 2 * h, fill=False, ec="black", lw=1.4, ls="--")
    )
    if labels:
        ax.annotate(
            "reference",
            (r.lon + h, r.lat - h),
            xytext=(4, -10),
            textcoords="offset points",
            fontsize=8,
            path_effects=halo,
        )


def velocity_map(cfg, fm, maps, ref_key, out):
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.6), constrained_layout=True)
    norm = TwoSlopeNorm(vmin=-350, vcenter=0, vmax=50)
    for ax, key, title in (
        (axes[0], "v_los", "LOS velocity (positive = towards satellite)"),
        (axes[1], "v_vert", "Vertical velocity, approx. = LOS / cos(incidence)"),
    ):
        _map_axes(ax, cfg, fm)
        im = _overlay(ax, cfg, fm, maps[key], cmap=CMAP_DIV, norm=norm, alpha=0.95)
        _mark_sites(ax, cfg, ref_key, labels=(key == "v_vert"))
        ax.set_title(title)
        cb = fig.colorbar(im, ax=ax, shrink=0.85, extend="both")
        cb.set_label("Velocity [mm/yr]")
    fig.suptitle(
        f"Mexico City ground motion {cfg.start:%Y-%m}..{cfg.end:%Y-%m}, Sentinel-1 ascending track 78 "
        f"(LiCSAR {cfg.frame})\nprimary run: {_network_label(cfg)}, reference: {cfg.references[ref_key].label}"
    )
    fig.savefig(out)
    plt.close(fig)


def velocity_gap_map(cfg, fm, maps, n_gap, ref_key, out):
    """Vertical velocity of the pixels without network gaps; gap pixels hatched, not coloured.

    Gap pixels carry a free offset per gap and dominate the extreme tails of the map
    (`v_vert_tail` in results/runs/primary_fit.json), so this is the map to read
    extremes from.
    """
    w, s, e, n = cfg.bbox
    has_v = np.isfinite(maps["v_vert"])
    gap = has_v & (n_gap > 0)
    fig, ax = plt.subplots(figsize=(7.4, 6.2), constrained_layout=True)
    _map_axes(ax, cfg, fm)
    norm = TwoSlopeNorm(vmin=-350, vcenter=0, vmax=50)
    im = _overlay(
        ax, cfg, fm, np.where(gap, np.nan, maps["v_vert"]), cmap=CMAP_DIV, norm=norm, alpha=0.95
    )
    lon, lat = maps["lon"], maps["lat"]
    with plt.rc_context({"hatch.color": "#303030", "hatch.linewidth": 0.6}):
        ax.contourf(lon, lat, gap.astype(float), levels=[0.5, 1.5], colors="none", hatches=["////"])
    ax.add_patch(
        plt.Rectangle(
            (0, 0),
            0,
            0,
            fc="white",
            ec="#303030",
            hatch="////",
            lw=0.6,
            label="pixel with network gaps",
        )
    )
    ax.set_xlim(w, e)
    ax.set_ylim(s, n)
    _mark_sites(ax, cfg, ref_key, labels=True)
    ax.legend(loc="lower left", fontsize=8, framealpha=0.9)
    cb = fig.colorbar(im, ax=ax, shrink=0.85, extend="both")
    cb.set_label("Vertical velocity, approx. [mm/yr]")
    ax.set_title(
        f"Vertical velocity, pixels without network gaps ({int((has_v & ~gap).sum()):,})\n"
        f"hatched: {int(gap.sum()):,} pixels ({gap.sum() / has_v.sum():.0%}) whose own network has gaps"
    )
    fig.savefig(out)
    plt.close(fig)


def uncertainty_maps(cfg, fm, maps, ref_key, out):
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 10), constrained_layout=True)
    ratio_norm = TwoSlopeNorm(vmin=0.5, vcenter=1.0, vmax=2.0)
    specs = [
        (
            axes[0, 0],
            maps["v_los_sigma_boot"],
            dict(cmap=CMAP_BLUE, vmin=0, vmax=15),
            "max",
            "Velocity sigma, block bootstrap (white-noise calibrated) [mm/yr]",
            "sigma(v) LOS [mm/yr]",
        ),
        (
            axes[0, 1],
            maps["v_los_sigma_boot"] / maps["v_los_sigma_formal"],
            dict(cmap=CMAP_DIV, norm=ratio_norm),
            "both",
            "Calibrated bootstrap / formal sigma (blue: bootstrap larger)",
            "ratio [-]",
        ),
        (
            axes[1, 0],
            maps["seasonal_amp"],
            dict(cmap=CMAP_ORANGE, vmin=0, vmax=20),
            "max",
            "Seasonal amplitude sqrt(A^2+B^2) [mm]",
            "Amplitude LOS [mm]",
        ),
        (
            axes[1, 1],
            maps["r2"],
            dict(cmap=CMAP_BLUE, vmin=0, vmax=1),
            "neither",
            "Model R^2 (weighted)",
            "R^2 [-]",
        ),
    ]
    for ax, arr, style, extend, title, cl in specs:
        _map_axes(ax, cfg, fm)
        im = _overlay(ax, cfg, fm, arr, **style)
        _mark_sites(ax, cfg, ref_key, labels=False)
        ax.set_title(title)
        cb = fig.colorbar(im, ax=ax, shrink=0.85, extend=extend)
        cb.set_label(cl)
    fig.suptitle(
        f"Uncertainty and model diagnostics per pixel (LOS), primary run: {_network_label(cfg)}"
    )
    fig.savefig(out)
    plt.close(fig)


def _dec_to_dt(t):
    out = []
    for x in np.atleast_1d(t):
        y = int(x)
        start = datetime(y, 1, 1)
        out.append(start + timedelta(days=(x - y) * ((datetime(y + 1, 1, 1) - start).days)))
    return out


def point_series(cfg, out):
    with open(cfg.results_dir / "point_timeseries.csv") as fh:
        ts = list(csv.DictReader(fh))
    with open(cfg.results_dir / "point_fit_band.csv") as fh:
        band = list(csv.DictReader(fh))
    with open(cfg.results_dir / "points.csv") as fh:
        pts = {r["point"]: r for r in csv.DictReader(fh)}
    keys = [k for k in cfg.points if any(r["point"] == k for r in ts)]
    fig, axes = plt.subplots(
        len(keys), 1, figsize=(10, 2.6 * len(keys)), sharex=True, constrained_layout=True
    )
    any_gap = False
    for ax, k in zip(np.atleast_1d(axes), keys):
        s = [r for r in ts if r["point"] == k]
        b = [r for r in band if r["point"] == k]
        tb = _dec_to_dt([float(r["t"]) for r in b])
        ts_dates = _dec_to_dt([float(r["t"]) for r in s])
        for e in range(1, len(s)):
            if s[e].get("gap_before") == "1":
                ax.axvspan(
                    ts_dates[e - 1],
                    ts_dates[e],
                    color=GREY,
                    alpha=0.35,
                    lw=0,
                    label="interval no valid pair spans in some pixels (free offset)"
                    if not any_gap
                    else None,
                )
                any_gap = True
        ax.fill_between(
            tb,
            [float(r["pi95_lo"]) for r in b],
            [float(r["pi95_hi"]) for r in b],
            color=BLUE,
            alpha=0.12,
            lw=0,
            label="95 % prediction band",
        )
        ax.fill_between(
            tb,
            [float(r["ci95_lo"]) for r in b],
            [float(r["ci95_hi"]) for r in b],
            color=BLUE,
            alpha=0.35,
            lw=0,
            label="95 % band of fit (block bootstrap, calibrated)",
        )
        ax.plot(
            ts_dates,
            [float(r["disp_los_mm"]) for r in s],
            ".",
            color="black",
            ms=3.5,
            label="SBAS epochs",
        )
        ax.plot(
            tb, [float(r["fit_mm"]) for r in b], color=ORANGE, lw=1.6, label="linear + seasonal fit"
        )
        p = pts[k]
        sig = max(float(p["v_los_sigma_formal"]), float(p["v_los_sigma_boot"]))
        ax.set_title(
            f"{p['label']}: v_LOS = {float(p['v_los']):.1f} +/- {1.96 * sig:.1f} mm/yr (95 %, noise only), "
            f"vertical approx. {float(p['v_vert']):.0f} mm/yr",
            fontsize=10,
        )
        ax.set_ylabel("LOS disp. [mm]")
        ax.grid(alpha=0.3)
    handles, labels = [], []
    for ax in np.atleast_1d(axes):
        for hnd, lab in zip(*ax.get_legend_handles_labels()):
            if lab not in labels:
                handles.append(hnd)
                labels.append(lab)
    fig.legend(handles, labels, loc="outside lower center", fontsize=8, ncol=3, frameon=False)
    np.atleast_1d(axes)[-1].set_xlabel("Date")
    fig.suptitle(
        f"Displacement time series at named points (median of pixels within 250 m, relative to first epoch), "
        f"{_network_label(cfg)}"
    )
    fig.savefig(out)
    plt.close(fig)


def histogram(cfg, maps, out):
    v = maps["v_vert"][np.isfinite(maps["v_vert"])]
    fig, ax = plt.subplots(figsize=(8, 4.2), constrained_layout=True)
    ax.hist(
        v,
        bins=np.arange(np.floor(v.min() / 10) * 10, np.ceil(v.max() / 5) * 5 + 5.1, 5),
        color=BLUE,
        edgecolor="white",
        lw=0.3,
    )
    ax.set_yscale("log")
    for q, ls, name in ((1, "--", "1st percentile"), (50, ":", "median")):
        x = np.percentile(v, q)
        ax.axvline(x, color=ORANGE, ls=ls, lw=1.3, label=f"{name}: {x:.0f} mm/yr")
    ax.axvline(0, color="black", lw=0.8)
    ax.set_xlabel("Vertical velocity (approx.) [mm/yr]")
    ax.set_ylabel("Pixels (0.001 deg) [count, log]")
    ax.set_title(
        f"Distribution of vertical velocity, primary run ({_network_label(cfg)}), {v.size:,} pixels, "
        f"{cfg.start:%Y-%m}..{cfg.end:%Y-%m}"
    )
    ax.legend()
    fig.savefig(out)
    plt.close(fig)


def network_graph(cfg, ts, out):
    bl = parse_baselines((cfg.data_dir / "baselines").read_text())
    with open(cfg.results_dir / "network_pairs.csv") as fh:
        rows = list(csv.DictReader(fh))
    dropped = set(str(x) for x in ts["dropped_loop"])
    used = set(str(x) for x in ts["pairs"])
    fig, ax = plt.subplots(figsize=(11, 5.2), constrained_layout=True)

    def xy(p):
        a, b = parse_pair(p)
        return [a, b], [bl.get(f"{a:%Y%m%d}", np.nan), bl.get(f"{b:%Y%m%d}", np.nan)]

    n_s = n_l = n_x = n_d = n_c = 0
    unused_long = []
    for r in rows:
        p = r["pair"]
        x, y = xy(p)
        if r["selected"] != "1":
            if float(r["coverage"]) < cfg.section("network")["min_coverage"]:
                n_c += 1
            continue
        if p in dropped:
            ax.plot(x, y, color=ORANGE, lw=1.2, ls="--", zorder=3)
            n_d += 1
        elif p in used and r["kind"] == "long":
            ax.plot(x, y, color=BLUE, lw=0.6, alpha=0.7, zorder=2)
            n_l += 1
        elif p in used:
            ax.plot(x, y, color=GREY, lw=0.6, zorder=1)
            n_s += 1
        elif r["kind"] == "long":
            ax.plot(x, y, color=BLUE, lw=0.6, ls=":", alpha=0.6, zorder=2)
            unused_long.append(p)
            n_x += 1
    eps = sorted({d for p in used for d in parse_pair(p)})
    extra = sorted({d for p in unused_long for d in parse_pair(p)} - set(eps))
    ax.plot(eps, [bl.get(f"{e:%Y%m%d}", np.nan) for e in eps], "o", color="black", ms=3, zorder=4)
    if extra:
        ax.plot(
            extra,
            [bl.get(f"{e:%Y%m%d}", np.nan) for e in extra],
            "o",
            mfc="white",
            mec="black",
            ms=3.5,
            zorder=4,
        )
    ax.plot([], [], color=GREY, label=f"short pairs, 6-48 d ({n_s})")
    if n_l:
        ax.plot([], [], color=BLUE, label=f"~1-year pairs ({n_l})")
    if n_x:
        ax.plot([], [], color=BLUE, ls=":", label=f"~1-year pairs, sensitivity run only ({n_x})")
    ax.plot([], [], color=ORANGE, ls="--", label=f"dropped by loop closure ({n_d})")
    ax.plot([], [], "o", color="black", ms=3, label=f"epochs ({len(eps)})")
    if extra:
        ax.plot(
            [],
            [],
            "o",
            mfc="white",
            mec="black",
            ms=3.5,
            label=f"epochs only in 1-year pairs ({len(extra)})",
        )
    ax.set_xlabel("Acquisition date")
    ax.set_ylabel("Perpendicular baseline [m]")
    ax.set_title(
        f"Interferogram network of the primary run, {_network_label(cfg)} "
        f"({n_c} candidate pairs rejected for AOI coverage not shown)"
    )
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), fontsize=8, ncol=3, frameon=False)
    ax.grid(alpha=0.3)
    fig.savefig(out)
    plt.close(fig)


def loop_diagnostics(cfg, fm, run_ref, out):
    z = np.load(cfg.data_dir / "runs" / "primary" / "loops.npz")
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), constrained_layout=True)
    ax = axes[0]
    dt = z["loop_long_dt"]
    bias = z["loop_bias"]
    shown = [d for d in np.unique(dt) if (dt == d).sum() >= 5]
    for d in shown:
        sel = dt == d
        if sel.sum() >= 5:
            ax.plot(
                np.full(sel.sum(), d) + np.random.default_rng(0).uniform(-1, 1, sel.sum()),
                bias[sel],
                ".",
                color=BLUE,
                ms=3,
                alpha=0.6,
            )
            ax.plot(d, np.median(bias[sel]), "_", color=ORANGE, ms=18, mew=2.5)
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xscale("log")
    ax.set_xticks([float(d) for d in shown], [str(int(d)) for d in shown])
    ax.minorticks_off()
    ax.set_xlabel("Longest pair in loop [days, log scale]")
    ax.set_ylabel("Mean loop closure, |closure| < pi [rad]")
    ax.set_title(f"Loop closure phase per loop, primary run (orange = median, {len(bias)} loops)")
    ax.grid(alpha=0.3)
    ax = axes[1]
    _map_axes(ax, cfg, fm)
    frac = z["n_loop_err"] / np.maximum(z["n_loop_valid"], 1)
    frac = np.where(z["n_loop_valid"] > 0, frac, np.nan)
    im = _overlay(ax, cfg, fm, frac, cmap=CMAP_ORANGE, vmin=0, vmax=0.2)
    _mark_sites(ax, cfg, run_ref, labels=False)
    cb = fig.colorbar(im, ax=ax, shrink=0.85, extend="max")
    cb.set_label("Fraction of loops with |closure| > pi")
    ax.set_title("Unwrapping-error rate per pixel (after dropping bad pairs)")
    fig.savefig(out)
    plt.close(fig)


def sensitivity_plot(cfg, out):
    with open(cfg.results_dir / "sensitivity.csv") as fh:
        rows = list(csv.DictReader(fh))
    keys = list(cfg.points)
    fig, ax = plt.subplots(figsize=(10, 4.2), constrained_layout=True)
    width = 0.8 / len(rows)
    palette = {
        "primary": ORANGE,
        "short_only": BLUE,
        "with_annual": BLUE,
        "no_6day": "#0d3b73",
        "gacos_on": "black",
        "gacos_off": "black",
    }
    greys = iter(["#c8c8c8", "#9a9a9a", "#6e6e6e"])
    colors = [palette.get(r["run"]) or next(greys) for r in rows]
    for i, r in enumerate(rows):
        vals = [
            float(r[f"v_vert_{k}"]) if r[f"v_vert_{k}"] not in ("", "None") else np.nan
            for k in keys
        ]
        ax.bar(
            np.arange(len(keys)) + (i - (len(rows) - 1) / 2) * width,
            vals,
            width,
            color=colors[i],
            label=r["run"],
            edgecolor="white",
            lw=0.4,
        )
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xticks(np.arange(len(keys)), [cfg.points[k].label for k in keys])
    ax.set_ylabel("Vertical velocity [mm/yr]")
    ax.set_title("Velocity at named points under alternative reference, GACOS and network choices")
    ax.legend(fontsize=8, ncol=3)
    ax.grid(alpha=0.3, axis="y")
    fig.savefig(out)
    plt.close(fig)


def annual_residuals_plot(cfg, out):
    import json

    with open(cfg.results_dir / "annual_pair_residuals.csv") as fh:
        rows = list(csv.DictReader(fh))
    chk = json.loads((cfg.results_dir / "validation.json").read_text())["annual_pair_cycle_check"]
    lo = np.array([float(r["bin_lo_fringes"]) for r in rows])
    hi = np.array([float(r["bin_hi_fringes"]) for r in rows])
    fig, ax = plt.subplots(figsize=(10, 4.4), constrained_layout=True)
    styles = {
        "slow": (BLUE, "stable pixels, " + chk["slow_class"]),
        "fast": (ORANGE, "fast pixels, " + chk["fast_class"]),
    }
    for k, (col, lab) in styles.items():
        if f"fraction_{k}" not in rows[0]:
            continue
        f = np.array([float(r[f"fraction_{k}"]) for r in rows])
        c = chk["classes"][k]
        ax.stairs(
            np.where(f > 0, f, np.nan),
            np.append(lo, hi[-1]),
            color=col,
            lw=1.6,
            label=f"{lab}: {c['pixels']:,} pixels, {c['pixel_pair_values']:,} values",
        )
    for n in range(-2, 4):
        ax.axvline(n, color="black", lw=0.6, ls=":")
    ax.set_yscale("log")
    ax.set_ylim(1e-5, 1)
    ax.set_xlim(lo[0], hi[-1])
    ax.set_xlabel(
        f"1-year pair minus short-pair prediction [fringes, 1 fringe = {chk['fringe_mm']} mm LOS; "
        "positive = less subsidence in the 1-year pair]"
    )
    ax.set_ylabel("Fraction of values per 0.05-fringe bin")
    ax.set_title(
        f"Residuals of {chk['annual_pairs_compared']} one-year interferograms against the short-pair-only time series"
    )
    ax.legend(loc="upper right", fontsize=8)
    ax.grid(alpha=0.3, axis="y")
    fig.savefig(out)
    plt.close(fig)


def make_all(cfg: Config) -> None:
    _style()
    cfg.figures_dir.mkdir(parents=True, exist_ok=True)
    fm = load_frame_meta(cfg)
    maps = dict(np.load(cfg.data_dir / "runs" / "primary" / "maps.npz"))
    ts = np.load(cfg.data_dir / "runs" / "primary" / "timeseries.npz")
    ref = cfg.primary_reference
    velocity_map(cfg, fm, maps, ref, cfg.figures_dir / "velocity_map.png")
    velocity_gap_map(cfg, fm, maps, ts["n_gap"], ref, cfg.figures_dir / "velocity_map_gaps.png")
    uncertainty_maps(cfg, fm, maps, ref, cfg.figures_dir / "sigma_seasonal_r2_maps.png")
    point_series(cfg, cfg.figures_dir / "point_timeseries.png")
    histogram(cfg, maps, cfg.figures_dir / "velocity_histogram.png")
    network_graph(cfg, ts, cfg.figures_dir / "network.png")
    loop_diagnostics(cfg, fm, ref, cfg.figures_dir / "loop_closure.png")
    if (cfg.results_dir / "sensitivity.csv").exists():
        sensitivity_plot(cfg, cfg.figures_dir / "sensitivity.png")
    if (cfg.results_dir / "annual_pair_residuals.csv").exists():
        annual_residuals_plot(cfg, cfg.figures_dir / "annual_pair_residuals.png")
    print("figures written to", cfg.figures_dir)
