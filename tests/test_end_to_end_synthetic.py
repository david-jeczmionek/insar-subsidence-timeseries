"""Full chain on a synthetic stack: unwrapping error + gaps + noise -> loops -> NSBAS -> model."""

from datetime import date

import numpy as np

from insar_ts.inversion import invert_nsbas
from insar_ts.loops import loop_closure
from insar_ts.model import block_bootstrap_velocity, fit_wls
from insar_ts.synthetic import make_epochs, make_stack

MM_PER_RAD = 55.4658 / (4 * np.pi)


def test_chain_recovers_velocity_with_injected_errors():
    s = make_stack(
        make_epochs(date(2019, 1, 1), 150, gap=(70, 4)), n_pix=800, noise_mm=1.5, seed=11
    )
    ph = -s.disp / MM_PER_RAD
    rng = np.random.default_rng(0)
    # unwrapping errors: +-2 pi patches in 5 % of short pairs
    short = np.flatnonzero(np.array(s.net.kind) == "short")
    for k in rng.choice(short, size=max(1, len(short) // 20), replace=False):
        a = rng.integers(0, 600)
        ph[k, a : a + 150] += 2 * np.pi * rng.choice([-1, 1])
    res = loop_closure(ph, s.net.triplets())
    ph_clean = ph.copy()
    ph_clean[res.null_mask] = np.nan
    disp = -ph_clean * MM_PER_RAD
    inv = invert_nsbas(disp, s.net, min_ifg=s.net.n_epochs // 2)
    fit = fit_wls(s.net.t, inv.cum)
    err = fit.get("velocity") - s.velocity
    assert np.sqrt(np.mean(err**2)) < 1.0  # mm/yr, with 2 pi = 27.7 mm errors injected
    # within the first connected block (before the gap) the time series match the
    # truth up to the per-epoch noise; without nulling, 2 pi errors leak in
    inv_raw = invert_nsbas(-ph * MM_PER_RAD, s.net, min_ifg=s.net.n_epochs // 2)
    first = slice(0, 70)
    rms_clean = np.sqrt(np.mean((inv.cum[first] - s.cum_true[first]) ** 2))
    rms_raw = np.sqrt(np.mean((inv_raw.cum[first] - s.cum_true[first]) ** 2))
    noise_floor = np.sqrt(2) * 1.5  # cum is relative to the (noisy) first epoch
    assert rms_clean < 1.1 * noise_floor
    assert rms_raw > rms_clean + 0.3
    assert np.median(inv.resid_rms) < 0.1 * np.median(inv_raw.resid_rms[inv_raw.resid_rms > 0])
    boot = block_bootstrap_velocity(fit, inv.cum, block_len=10, n_boot=200)
    assert np.all(boot["std"] > 0)
