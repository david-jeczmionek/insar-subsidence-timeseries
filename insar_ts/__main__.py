"""Command line: python -m insar_ts <stage> [--config config/mexico_city.toml]."""

from __future__ import annotations

import argparse
import os

os.environ.setdefault("OMP_NUM_THREADS", "3")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "3")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "3")

from . import config as config_mod  # noqa: E402
from . import pipeline  # noqa: E402
from .analysis import sensitivity, validate  # noqa: E402

STAGES = [
    "fetch",
    "process",
    "fit",
    "sensitivity",
    "validate",
    "phase-bias",
    "export",
    "figures",
    "all",
]


def primary_spec(cfg) -> pipeline.RunSpec:
    return pipeline.RunSpec(
        "primary",
        cfg.primary_reference,
        gacos=cfg.section("gacos").get("use", True),
        network=cfg.section("network")["primary"],
    )


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(prog="insar_ts")
    ap.add_argument("stage", choices=STAGES)
    ap.add_argument("--config", default=str(config_mod.REPO / "config" / "mexico_city.toml"))
    ap.add_argument("--workers", type=int, default=4, help="parallel HTTP downloads")
    ap.add_argument("--skip-gacos", action="store_true", help="fetch: interferograms only")
    ap.add_argument(
        "--accept-read-errors",
        action="store_true",
        help="fetch: cache pairs that still fail after retries as rejected "
        "(changes the network) instead of stopping",
    )
    args = ap.parse_args(argv)
    cfg = config_mod.load(args.config)
    cfg.results_dir.mkdir(parents=True, exist_ok=True)
    stages = STAGES[:-1] if args.stage == "all" else [args.stage]
    for st in stages:
        print(f"== {st}", flush=True)
        if st == "fetch":
            pipeline.fetch(cfg, args.workers, args.skip_gacos, args.accept_read_errors)
        elif st == "process":
            pipeline.process(cfg, primary_spec(cfg))
        elif st == "fit":
            pipeline.fit_run(cfg, primary_spec(cfg), save_points=True)
        elif st == "sensitivity":
            sensitivity(cfg, primary_spec(cfg))
        elif st == "validate":
            validate(cfg, primary_spec(cfg))
        elif st == "phase-bias":
            from .phase_bias import run

            run(cfg, primary_spec(cfg).name)
        elif st == "export":
            from .export import export_run

            export_run(cfg, primary_spec(cfg).name)
        elif st == "figures":
            from .plotting import make_all

            make_all(cfg)


if __name__ == "__main__":
    main()
