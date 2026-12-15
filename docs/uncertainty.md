# Uncertainty: formal and bootstrap sigmas

A block bootstrap of fit residuals
reads low by construction on a series this short: residuals are smaller than
the errors and orthogonal to the fitted terms, and 10-epoch blocks on 98
epochs leave only 10 blocks. For white noise on the same epochs and weights
the raw bootstrap gives 0.98 of the true sigma with 1-epoch blocks, 0.87
with the 10-epoch (60-day) blocks used here and 0.82 with 20-epoch blocks
(exact expectation, `white_noise_boot_over_true_by_block_epochs` in
`bootstrap_diagnostics` of `primary_fit.json`; checked by Monte Carlo in
`tests/test_model.py`). Every bootstrap sigma in the README and these notes is divided by
that ratio for the pixel's own design. Against this baseline the residuals
are close to white: on a 5,000-pixel sample the raw bootstrap / formal ratio
is 0.79 for 10-epoch blocks and 0.91 after calibration, and the residual
autocorrelation at lags of 1-3 epochs is -0.06, -0.10 and -0.07, of which
about -0.03 comes from the fit itself (`white_noise_residual_acf_by_lag_epochs`).
The small real anti-correlation makes the formal sigma the larger over most
of the AOI; the 95 % intervals use 1.96 x the larger of the two. At
Nezahualcoyotl the bootstrap is larger (2.4 against 2.1 mm/yr LOS), and with
the 1-year pairs it was 6.8 against 3.3, most likely because the whole-fringe errors
of the 1-year pairs ([annual_pairs.md](annual_pairs.md)) made the series depart from linear + seasonal. The noise is also
shared between places: residuals of the four point series, 6-19 km apart,
are correlated by 0.63-0.87 (`point_series.residual_correlation`), as
expected from noise in the reference window and long-wavelength atmosphere
common to all pixels. The velocity difference between two points therefore
has a formal sigma of 1.7-2.3 mm/yr, against 2.6-3.8 if the points were
independent (bootstrap 1.8-2.9, `point_series.differences`): relative rates
are better constrained than the per-pixel sigmas suggest, while an error
common to the whole map does not average out over pixels. All of these
sigmas describe temporal noise only. They are a few mm/yr, far below the
systematic effects in the Validation section, so they understate the real
error of the velocity.
