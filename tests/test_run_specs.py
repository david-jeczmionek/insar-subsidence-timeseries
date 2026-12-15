"""Network variants and the sensitivity design (each run changes one choice of the primary)."""

import pytest

from insar_ts.analysis import annual_pair_runs, sensitivity_specs
from insar_ts.pipeline import RunSpec, network_rows

ROWS = [
    {"pair": "20190101_20190107", "dt_days": "6", "kind": "short"},
    {"pair": "20190101_20190113", "dt_days": "12", "kind": "short"},
    {"pair": "20190101_20200102", "dt_days": "366", "kind": "long"},
]


@pytest.mark.parametrize(
    "variant, expected",
    [
        ("full", {6, 12, 366}),
        ("short_only", {6, 12}),
        ("no_6day", {12, 366}),
        ("short_only_no_6day", {12}),
    ],
)
def test_network_rows_variants(variant, expected):
    assert {int(r["dt_days"]) for r in network_rows(ROWS, variant)} == expected


def test_network_rows_rejects_unknown_variant():
    with pytest.raises(ValueError):
        network_rows(ROWS, "annual_only")


def _changes(spec: RunSpec, primary: RunSpec) -> int:
    return sum(getattr(spec, f) != getattr(primary, f) for f in ("reference", "gacos", "network"))


@pytest.mark.parametrize("network", ["short_only", "full"])
def test_sensitivity_runs_change_one_choice(network):
    primary = RunSpec("primary", "pedregal", gacos=False, network=network)
    runs = sensitivity_specs(["pedregal", "lomas", "guadalupe"], primary)
    assert runs[0] is primary
    names = [r.name for r in runs]
    assert len(set(names)) == len(names)
    assert all(_changes(r, primary) == 1 for r in runs[1:])
    # the 1-year pairs are toggled in exactly one run, and the cycle check pairs it with
    # the short-only run
    with_annual, short = annual_pair_runs(primary)
    by_name = {r.name: r for r in runs}
    assert by_name[with_annual].network == "full" and by_name[short].network == "short_only"
