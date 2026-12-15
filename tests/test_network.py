from datetime import date

import numpy as np

from insar_ts.network import Network, decimal_year, parse_pair, select_pairs
from insar_ts.synthetic import make_epochs


def test_decimal_year_calendar():
    assert decimal_year(date(2020, 1, 1)) == 2020.0
    assert abs(decimal_year(date(2020, 7, 2)) - (2020 + 183 / 366)) < 1e-12


def test_increment_matrix_rows_sum_to_span():
    net = Network.from_names(["20200101_20200107", "20200101_20200113", "20200107_20200119"])
    G = net.increment_matrix()
    assert G.shape == (3, 3)
    np.testing.assert_array_equal(G, [[1, 0, 0], [1, 1, 0], [0, 1, 1]])


def test_components_and_gaps():
    net = Network.from_names(["20200101_20200107", "20200107_20200113", "20200119_20200125"])
    assert len(net.components()) == 2
    np.testing.assert_array_equal(net.gaps(), [2])


def test_triplets_found():
    net = Network.from_names(
        ["20200101_20200107", "20200107_20200113", "20200101_20200113", "20200113_20200119"]
    )
    tri = net.triplets()
    assert tri.shape == (1, 3)
    names = net.names
    assert [names[k] for k in tri[0]] == [
        "20200101_20200107",
        "20200107_20200113",
        "20200101_20200113",
    ]


def test_select_pairs_short_and_long():
    eps = make_epochs(date(2019, 1, 1), 130)
    names = [
        f"{a:%Y%m%d}_{b:%Y%m%d}"
        for i, a in enumerate(eps)
        for b in eps[i + 1 :]
        if (b - a).days <= 400
    ]
    sel, kinds = select_pairs(names, n_short=3, long_every=4, long_per_epoch=2)
    dts = np.array([(b - a).days for a, b in map(parse_pair, sel)])
    kinds = np.array(kinds)
    assert set(dts[kinds == "short"]) == {6, 12, 18}
    assert np.all(np.abs(dts[kinds == "long"] - 365) <= 24)
    net = Network.from_names(sel, list(kinds))
    assert len(net.components()) == 1
    # long pairs are in loops (two per primary epoch to adjacent secondaries)
    tri = net.triplets()
    long_idx = set(np.flatnonzero(np.array(net.kind) == "long"))
    assert long_idx & set(tri.ravel())
