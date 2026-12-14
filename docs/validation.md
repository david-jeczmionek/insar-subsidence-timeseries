# Sensitivity runs and checks in detail

- *Reference.* On pixels whose network has no gaps, moving the reference
  changes velocities by about 1 mm/yr (95th pct., 0.4 formal sigma). On the
  13 % with gaps it changes them by 36-39 mm/yr (95th pct.), mostly in pixels
  with many gaps, but 95 % of these changes are within 1.5 of the pixel's own
  formal sigma: the noise of the reference windows enters the short connected
  pieces of these series and is not averaged out, and the sigma accounts for
  that. The airport point (all pixels with gaps) moves by 0.2 mm/yr with the
  Lomas window and by 7.1 mm/yr with the Guadalupe window, which equals the
  6.9 mm/yr shift of the whole field. That window is therefore probably not
  fully stable, or a spatial ramp is present.
- *Network.* Adding the 1-year pairs is the largest effect found (see "Why the
  1-year pairs are not in the primary run"). Dropping the 6-day pairs (the
  most prone to the short-pair phase bias of C-band) changes little (2.5 mm/yr,
  95th pct.; 21 mm/yr at the gap pixels), but it
  also removes most loops (36 left, 121 pairs in none), so that run is less
  well checked for unwrapping errors. The median loop closure is within
  +/-0.07 rad (0.3 mm) in every loop-length class
  (`loop_bias_median_rad_by_long_leg_days` in
  `results/runs/primary_process.json`).
- *Atmosphere.* GACOS (published by LiCSAR for all 108 epochs) lowered the
  phase scatter in only 55 % of interferograms (median std 3.68 to 3.60 rad,
  a metric dominated by deformation). Over the frame it raised the median
  residual std about the model from 11.7 to 13.2 mm and the median bootstrap
  sigma from 2.1 to 2.4 mm/yr, and lowered the median seasonal amplitude from
  7.8 to 6.4 mm. These medians describe the basin floor (87 % of the pixels
  are below 2400 m). Split by DEM height on stable pixels (|v_LOS| <
  15 mm/yr; `gacos_by_elevation` in `results/validation.json`) the effect is
  clearer. In the primary run the seasonal amplitude of the band-median series
  is 6.5-7.9 mm from 2200 to 2700 m and grows to 11.6 mm at 2700-3000 m and
  22.5 mm above 3000 m, with one phase across each band (peak mid-August to
  late September, phase resultant 0.96-1.00). GACOS lowers it to 0.8-2.4 mm
  above 2400 m, about the noise level, so in the primary run the seasonal
  amplitudes in the hills are mostly stratified troposphere, not motion. It
  also flattens the height-dependent velocity of stable pixels there (median
  v_LOS from -1.7 mm/yr at 2400-2500 m to -5.7 above 3000 m in the primary
  run, +0.4 to -1.4 with GACOS). Below 2400 m GACOS removes little (7.4 to
  7.1 mm at 2200-2300 m, 6.5 to 4.9 mm at 2300-2400 m). The basin floor lies
  below the reference (2285 m) and yet its seasonal term peaks in late summer
  like the hills, the opposite of what a stratified delay would do, so it is
  probably not stratification. GACOS raises the scatter about the model in
  every band below 2700 m (weighted residual std +0.8 to +1.9 mm, unweighted
  +1.0 to +1.8 mm; the weights differ between the runs) and lowers it only
  above 2700 m (weighted) or 3000 m (unweighted). The residual std cannot show
  a corrected seasonal delay, because the seasonal term absorbs it. So GACOS
  stays out of the primary run for the bowl rates, which it does not improve
  (the named points move 2.7-8.3 mm/yr vertical with it), and seasonal
  amplitudes and stability checks in the hill zone should be read from the
  `gacos_on` run. Whether to switch the primary run to GACOS, or to add a
  per-interferogram phase-height correction, is open. The per-epoch weights of
  the model fit are the other atmospheric measure: epochs with a large
  atmospheric screen are down-weighted.
- *Loop closure.* 250 loops; one had RMS closure above 1.5 rad or more than
  10 % of pixels off by a cycle, which dropped the two pairs in it that are in
  no other loop (20190112_20190124, 20190112_20190211). After that, 0.02 % of
  pixel-pair values were nulled as local unwrapping errors; the median RMS
  closure of the remaining 249 loops is 0.13 rad (95th pct. 0.44 rad). 8
  pairs are in no loop and could not be checked.
- *Synthetic tests* (`tests/`): known velocity and seasonal terms recovered
  with calibrated formal errors; the white-noise ratio of the block bootstrap
  matches Monte Carlo, and the calibrated bootstrap matches the true sigma
  for heteroscedastic white noise on an irregular 98-epoch grid; with a gap
  in the network, the free-offset fit is unbiased and its formal and
  bootstrap sigmas match the actual scatter (the bridged fit's do not);
  exact recovery with 10 % random holes wherever a pixel's network stays
  connected; a disconnected network bridged by the temporal constraint; an
  injected 2 pi error found in the right pair and pixels; the full chain with
  injected errors recovers velocity to < 1 mm/yr RMS; a download that fails
  after its retries is retried on the next fetch instead of being cached as a
  rejection; and each sensitivity run differs from the primary run in exactly
  one choice.

