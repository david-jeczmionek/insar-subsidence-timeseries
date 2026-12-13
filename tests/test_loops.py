from datetime import date

import numpy as np

from insar_ts.loops import loop_closure
from insar_ts.synthetic import make_epochs, make_stack

MM_PER_RAD = 55.465763 / (4 * np.pi)


def _phase_stack(seed=0):
    s = make_stack(make_epochs(date(2019, 1, 1), 70), n_pix=600, noise_mm=0.5, seed=seed)
    return s, s.disp / MM_PER_RAD


def test_clean_stack_has_no_loop_errors():
    s, ph = _phase_stack()
    res = loop_closure(ph, s.net.triplets())
    assert not res.bad_loop.any()
    assert not res.bad_ifg.any()
    assert res.n_loop_err.sum() == 0
    assert not res.null_mask.any()


def test_injected_unwrapping_error_is_detected():
    s, ph = _phase_stack(seed=1)
    tri = s.net.triplets()
    # pick a short pair that lies in at least two loops
    counts = np.bincount(tri.ravel(), minlength=s.net.n_pairs)
    k = int(np.flatnonzero((counts >= 2) & (np.array(s.net.kind) == "short"))[5])
    region = np.arange(100, 250)
    ph = ph.copy()
    ph[k, region] += 2 * np.pi
    res = loop_closure(ph, tri)
    loops_k = np.flatnonzero((tri == k).any(axis=1))
    assert np.all(res.n_loop_err[region] == len(loops_k))
    assert np.all(res.n_loop_err[np.setdiff1d(np.arange(600), region)] == 0)
    # the pixel-wise null mask singles out exactly the corrupted pair in the region
    assert res.null_mask[k, region].all()
    others = np.delete(res.null_mask[:, region], k, axis=0)
    assert others.mean() < 0.05
    assert not res.null_mask[:, :100].any()


def test_whole_ifg_error_flags_bad_ifg():
    s, ph = _phase_stack(seed=2)
    tri = s.net.triplets()
    counts = np.bincount(tri.ravel(), minlength=s.net.n_pairs)
    k = int(np.flatnonzero(counts >= 2)[10])
    ph = ph.copy()
    ph[k] += 2 * np.pi * (np.arange(600) > 200)  # error over two thirds of the frame
    res = loop_closure(ph, tri)
    assert res.bad_ifg[k]
    assert res.bad_ifg.sum() == 1
