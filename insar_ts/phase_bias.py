"""How much could the measured loop closures bias the velocities? (short-pair phase bias)

Each of the 249 loops of the primary network (ij, jk, ik) has a mean closure
phi_ij + phi_jk - phi_ik over its pixels without unwrapping errors (`loop_bias`
in runs/<run>/loops.npz; the class medians are in results/runs/<run>_process.json).
A phase bias that depends on the pair's time span s, delta(s), closes to
delta(s_ij) + delta(s_jk) - delta(s_ik). This module

1. fits delta(s) for every span in the network (6 to 48 days) to the per-loop
   closures by least squares, and
2. pushes the fitted biases, as if every interferogram carried them, through the
   same NSBAS inversion and linear + seasonal fit as the data, which gives the
   velocity they would add at a pixel without network gaps.

What loop closures cannot see: a bias proportional to the span, delta(s) = k s,
closes to zero in every loop but adds k * 365.25 days * mm_per_rad to every
velocity. The fit therefore needs one extra condition, and two are reported:
`longest_span_unbiased` sets delta(48 d) = 0 (the fading-signal picture, in which
the bias decays as the span grows; Ansari, De Zan & Parizzi 2021) and
`minimum_norm` takes the smallest delta. The difference between the two is the
size of what this experiment cannot pin down.
"""

from __future__ import annotations

import numpy as np

from .inversion import invert_nsbas
from .model import fit_wls
from .network import Network


def loop_design(net: Network, triplets: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(A, spans): A[l, s] = how often span `spans[s]` enters loop l with sign (+1 ij,
    +1 jk, -1 ik), so A @ delta is the closure of a span-dependent bias delta."""
    dt = net.dt_days.astype(int)
    spans = np.unique(dt)
    col = {s: k for k, s in enumerate(spans)}
    A = np.zeros((len(triplets), len(spans)))
    for li, (a, b, c) in enumerate(triplets):
        A[li, col[dt[a]]] += 1
        A[li, col[dt[b]]] += 1
        A[li, col[dt[c]]] -= 1
    return A, spans


def fit_span_bias(
    A: np.ndarray, closure: np.ndarray, pin: int | None = None
) -> tuple[np.ndarray, dict]:
    """Least-squares delta (one value per span column of A) from loop closures [rad].

    `pin` is a column fixed to 0; without it the minimum-norm solution is taken.
    Loops with a non-finite closure are left out.
    """
    ok = np.isfinite(closure)
    A, y = A[ok], closure[ok]
    keep = np.ones(A.shape[1], bool)
    if pin is not None:
        keep[pin] = False
    sol, *_ = np.linalg.lstsq(A[:, keep], y, rcond=None)
    delta = np.zeros(A.shape[1])
    delta[keep] = sol
    resid = y - A @ delta
    info = {
        "loops": int(ok.sum()),
        "rank": int(np.linalg.matrix_rank(A)),
        "closure_rms_rad": float(np.sqrt(np.mean(y**2))),
        "closure_rms_after_fit_rad": float(np.sqrt(np.mean(resid**2))),
    }
    return delta, info


def velocity_effect(
    net: Network,
    pair_bias_rad: np.ndarray,
    mm_per_rad: float,
    gamma: float,
    weights: np.ndarray | None = None,
    step_time: float | None = None,
) -> tuple[float, np.ndarray]:
    """(LOS velocity [mm/yr], cumulative displacement [mm]) that a per-pair phase bias
    adds at a pixel where every pair of `net` is valid, through the data's own
    inversion (displacement = -phase * mm_per_rad) and trajectory fit."""
    disp = (-np.asarray(pair_bias_rad, float) * mm_per_rad)[:, None]
    inv = invert_nsbas(disp, net, gamma=gamma, min_ifg=1)
    fit = fit_wls(net.t, inv.cum, weights, step_time)
    return float(fit.get("velocity")[0]), inv.cum[:, 0]


def linear_span_velocity(k_rad_per_day: float, mm_per_rad: float) -> float:
    """LOS velocity [mm/yr] of the bias delta(s) = k s, which every loop closes to 0."""
    return -k_rad_per_day * 365.25 * mm_per_rad


def phase_bias_experiment(
    net: Network,
    triplets: np.ndarray,
    closure: np.ndarray,
    mm_per_rad: float,
    gamma: float,
    weights: np.ndarray | None = None,
    step_time: float | None = None,
    up_component: float | None = None,
) -> dict:
    """Both fits of delta(s) and the velocity each would add (see the module docstring)."""
    A, spans = loop_design(net, triplets)
    span_of_pair = np.searchsorted(spans, net.dt_days.astype(int))
    # the velocity is linear in delta: g[s] = velocity of a 1 rad bias on span s only
    g = np.array(
        [
            velocity_effect(
                net, (span_of_pair == k).astype(float), mm_per_rad, gamma, weights, step_time
            )[0]
            for k in range(len(spans))
        ]
    )
    out: dict = {
        "spans_days": spans.tolist(),
        "pairs_per_span": [int((span_of_pair == k).sum()) for k in range(len(spans))],
        "v_los_mm_yr_per_rad_by_span_days": {str(int(s)): float(v) for s, v in zip(spans, g)},
        "variants": {},
    }
    ok = np.isfinite(closure)
    for name, pin in (
        ("longest_span_unbiased", len(spans) - 1),
        ("minimum_norm", None),
    ):
        delta, info = fit_span_bias(A, closure, pin)
        v_los, _ = velocity_effect(net, delta[span_of_pair], mm_per_rad, gamma, weights, step_time)
        # formal sigma of g . delta, loops taken as independent (they share pairs, so
        # this is a lower bound)
        keep = np.arange(len(spans)) != (pin if pin is not None else -1)
        P = np.linalg.pinv(A[ok][:, keep])
        dof = max(int(ok.sum()) - info["rank"], 1)
        s2 = info["closure_rms_after_fit_rad"] ** 2 * ok.sum() / dof
        sigma = float(np.sqrt(s2 * g[keep] @ P @ P.T @ g[keep]))
        out["variants"][name] = {
            **info,
            "delta_rad_by_span_days": {str(int(s)): float(d) for s, d in zip(spans, delta)},
            "v_los_mm_yr": v_los,
            "v_los_sigma_mm_yr_loops_independent": sigma,
            "v_vert_mm_yr": None if up_component is None else v_los / up_component,
        }
    # what a bias of 0.01 rad per 6 days, growing linearly with the span, would add
    k = 0.01 / 6.0
    out["invisible_linear_bias_example"] = {
        "delta_rad_per_day": k,
        "v_los_mm_yr": linear_span_velocity(k, mm_per_rad),
        "closure_rad": 0.0,
    }
    return out


def run(cfg, run_name: str = "primary") -> dict:
    """Phase-bias experiment for one processed run; writes results/phase_bias.json."""
    from .pipeline import _write_json, load_frame_meta

    rdir = cfg.data_dir / "runs" / run_name
    z = np.load(rdir / "timeseries.npz")
    loops = np.load(rdir / "loops.npz")
    maps = np.load(rdir / "maps.npz")
    net = Network.from_names(list(z["pairs"]), list(z["kinds"]))
    tri = net.triplets()
    long_dt = net.dt_days[tri[:, 2]] if len(tri) else np.array([])
    if not np.array_equal(long_dt, loops["loop_long_dt"]):
        raise ValueError("loops.npz does not match the run's network; rerun `process`")
    fm = load_frame_meta(cfg)
    good = np.isfinite(maps["v_los"]) & (z["n_gap"] == 0)
    up = float(np.median(fm["U"][good]))
    out = {
        "run": run_name,
        "closure_source": f"loop_bias in runs/{run_name}/loops.npz (mean closure per loop, rad)",
        "applies_to": "pixels whose own network has no gaps (all pairs valid)",
        "up_component_median_no_gap_pixels": round(up, 4),
        "mm_per_rad": cfg.mm_per_rad,
        **phase_bias_experiment(
            net,
            tri,
            loops["loop_bias"],
            cfg.mm_per_rad,
            cfg.section("inversion")["gamma"],
            maps["weights"],
            cfg.section("model").get("step_time"),
            up,
        ),
    }
    _write_json(cfg.results_dir / "phase_bias.json", out)
    print({k: v["v_los_mm_yr"] for k, v in out["variants"].items()})
    return out
