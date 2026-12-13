# Mexico City subsidence from open Sentinel-1 InSAR (SBAS time series)

Ground-motion time series and velocities for Mexico City from open Sentinel-1
InSAR products: 270 COMET LiCSAR interferograms of 6-48 days (98 epochs,
January 2019 to December 2020, ascending track 78) inverted per pixel with a
small-baseline (SBAS/NSBAS) least-squares scheme written from scratch, after
coherence masking and loop-closure removal of unwrapping errors, then fitted
with a linear + seasonal model with formal and block-bootstrap uncertainties.
The subsidence bowl is recovered at up to about 35 cm/yr vertical (0.1 %
quantile of 153,099 pixels at about 100 m), 377 km2 of the area sinks faster
than 10 cm/yr, and the historic-centre rate (-89 mm/yr) agrees with the
published Sentinel-1 value for the Cathedral (up to -88 mm/yr in 2014-2020,
Cigna & Tapete 2021). Peaks in Nezahualcoyotl and Iztapalapa are 7 and 14 cm/yr
lower than published. Interferograms of about one year were tested and left
out of the primary run: in the fastest area they are one or two whole fringes
short, an error loop closure cannot see, and with them Nezahualcoyotl reads
-270 instead of -305 mm/yr. Without them the long-term rate rests on chains of
short pairs, which can carry a systematic phase bias ("fading signal"). See
"What the numbers say".

| Named point (median of pixels within 250 m) | v_LOS [mm/yr] | sigma formal / bootstrap [mm/yr] | v_vertical approx. [mm/yr] | seasonal amplitude LOS [mm] | R^2 |
|---|---|---|---|---|---|
| Cd. Nezahualcoyotl | -215.1 | 2.1 / 2.1 | -305 | 7.1 | 0.99 |
| Airport (AICM) | -191.5 | 2.0 / 1.8 | -270 | 6.8 | 0.99 |
| Historic centre (Cathedral) | -63.3 | 1.7 / 1.4 | -89 | 7.7 | 0.95 |
| Sierra de Guadalupe (hills, stability check) | -4.3 | 2.4 / 1.5 | -6 | 15.2 | 0.35 |

| Whole AOI (99.30-98.85 W, 19.20-19.65 N) | value |
|---|---|
| Pixels with a time series | 153,099 of 201,423 in the frame footprint (76 %) |
| Vertical velocity, 0.1 % / 1 % quantile | -352 / -307 mm/yr |
| Area sinking faster than 100 / 200 mm/yr (vertical) | 377 / 163 km2 |
| Median velocity sigma, formal / block bootstrap (LOS) | 2.2 / 1.8 mm/yr |
| Largest systematic effect found (1-year pairs added, 95th pct. of change) | 34 mm/yr |

Sources: `results/points.csv`, `results/runs/primary_fit.json`,
`results/sensitivity.csv`. Positive = towards the satellite / up; the reference
is the Pedregal lava field (Ciudad Universitaria). The sigmas are temporal
noise only; reference, network and unwrapping errors are larger (see
Validation). All 15 pixels of the airport point have gaps in their own
interferogram network that the NSBAS constraint bridges (see Method, step 7).

![Velocity map](docs/images/velocity_map.png)

![Point time series](docs/images/point_timeseries.png)

![Uncertainty and model diagnostics](docs/images/sigma_seasonal_r2_maps.png)

![Velocity histogram](docs/images/velocity_histogram.png)

![Network](docs/images/network.png)

![1-year pair residuals](docs/images/annual_pair_residuals.png)

![Loop closure](docs/images/loop_closure.png)

![Sensitivity](docs/images/sensitivity.png)

## What the numbers say

- **The bowl and its edges.** Subsidence above 10 cm/yr covers the eastern
  lacustrine plain: airport, Nezahualcoyotl, Iztapalapa, Ecatepec in the north
  and Xochimilco-Tlahuac-Chalco in the south. The western hills are stable to a
  few mm/yr, and small volcanic hills inside the bowl (e.g. Penon de los Banos,
  the stable spot just west of the airport) stand out as stable "islets", as
  described by Cigna & Tapete (2021). Time series at the fast points are
  close to linear (R^2 0.99): about 38-42 cm of motion away from the
  satellite in two years.
- **Historic centre.** -89 +/- 4.5 mm/yr vertical (95 %, 1.96 x the larger of
  the formal and bootstrap sigma, noise only), in line with the "up to
  -88 mm/yr" Cigna & Tapete (2021) report for the Metropolitan Cathedral. The
  quantities are not identical: theirs is a 2014-2020 maximum from an
  ascending + descending decomposition, ours a 2019-2020 median within 250 m
  from one ascending track divided by the up component of the line of sight.
- **Peaks are lower than published.** Peak (minimum of a 5 x 5 median-filtered
  map) inside 2.5-3.5 km discs: Nezahualcoyotl -320.5 mm/yr vs -387 published,
  airport / Venustiano Carranza -296.9 vs -320, Iztapalapa -247.1 vs -391. What
  was checked: inside the discs 96-99 % of pixels have a result, so the
  coherence mask is not the reason there; leaving out the pixels whose network
  has gaps moves the peaks by less than 4 mm/yr (`areas_no_gap_pixels` in
  `results/validation.json`); the 1-year pairs account for only 4-20 mm/yr of
  the gap (with them: -316.1 / -293.1 / -227.5); and for 2019-2020 alone Cigna &
  Tapete still report about -3.0 cm/month (-36 cm/yr) over most of
  Nezahualcoyotl, so the different period does not explain the gap either.
  Not checked: the discs only approximate the boroughs (part of eastern
  Iztapalapa, towards the Sierra de Santa Catarina, is outside its disc), and
  the published values are vertical components from two viewing geometries,
  while ours assume no horizontal motion (see Limitations).
- **Stable hill check.** Sierra de Guadalupe, which is not the reference,
  moves -6 +/- 7 mm/yr vertical (95 %) relative to the Pedregal reference. Its
  15 mm seasonal LOS amplitude is the largest of the four points and about the
  size of the single-epoch scatter of the point series (19 mm std about the
  fit, unweighted, `results/point_timeseries.csv`); GACOS lowers it only to
  13 mm (`results/runs/gacos_on_fit.json`), so it is either residual
  atmosphere or real seasonal motion of the hill relative to the lava field.
  The model explains little there (R^2 0.35), which is expected when there is
  no trend.
- **Uncertainty: formal vs bootstrap.** Residuals of the SBAS time series are
  close to white, slightly anti-correlated at short lags (autocorrelation
  -0.06, -0.10 and -0.07 at lags of 1-3 epochs), so the 60-day block bootstrap
  gives sigmas *below* the formal ones over most of the AOI (median ratio
  0.79; on a 5,000-pixel sample 0.97 for one-epoch blocks and 0.73 for 120-day
  blocks, `bootstrap_diagnostics` in `primary_fit.json`). At the
  Nezahualcoyotl point the two agree (2.1 mm/yr LOS); with the 1-year pairs
  the bootstrap sigma there was 5.9 against 3.3 formal, most likely because
  the cycle errors below made the series depart from linear + seasonal. Both
  sigmas describe temporal noise only. They are a few mm/yr, far below the
  systematic effects in the Validation section, so they understate the real
  error of the velocity.
- **Where it fails.** (1) Loss of coherence: 24 % of the frame footprint in the
  AOI, mostly the Texcoco lake-bed, farmland and forest, has no result.
  (2) Pixels whose own network has gaps (13 %, including the airport point):
  there the velocity changes by 18-47 mm/yr (95th pct.) when the
  reference window is moved, against about 1 mm/yr elsewhere (Validation).
  (3) The 1-year pairs could not be used (next point), so the long-term rate
  rests on short pairs, which may carry a phase bias (the point after).
  (4) Vertical numbers inherit the no-horizontal-motion assumption.
- **Why the 1-year pairs are not in the primary run.** One fringe (2 pi) is
  lambda / 2 = 27.7 mm of LOS motion. At -190 mm/yr LOS a 6-day pair spans 0.1
  fringe, a 1-year pair about 7. Unwrapping is spatial: the unwrapper counts
  fringes outwards from the reference, and where a 1-year pair is barely
  coherent across the steep bowl edge it can skip one, which leaves the whole
  area beyond it a whole number of fringes short. Loop closure cannot catch
  this: every loop through a 1-year pair has two 1-year legs and one short leg,
  e.g. (i, j1), (j1, j2), (i, j2), so an error shared by both 1-year legs
  closes to zero. In the run with these pairs (`with_annual`), loop closure
  dropped 10 of the 40 1-year pairs, and 13 of the remaining 30 are in no loop
  at all. A direct test: each 1-year pair compared with the displacement the
  short-pair primary run predicts for the same dates (19 pairs whose epochs are
  in the primary run, `annual_pair_cycle_check` in `results/validation.json`,
  figure above). On stable pixels (|v_LOS| < 20 mm/yr) 96 % of the
  differences round to 0 fringes. On the 11,328 pixels that subside faster
  than 150 mm/yr in LOS only 18 % round to 0, 43 % to +1, 34 % to +2 and 3 %
  to +3 fringes, 88 % lie within a quarter fringe of a whole number, and
  almost all non-zero ones mean less subsidence in the 1-year pair. A phase
  bias in the short pairs would not come in whole fringes, so these are
  unwrapping errors. Including the 1-year pairs makes the velocity in those
  pixels 18.5 mm/yr LOS less negative (median) and moves the Nezahualcoyotl
  point from -305 to -270 mm/yr vertical; on stable pixels the two runs agree
  (median difference 0.0 mm/yr). That is much more than any other effect
  found, so the project switched the primary run to the short pairs and kept
  the old network as the `with_annual` sensitivity run. The cost: 10 epochs
  that have only 1-year pairs drop out (98 instead of 108 selected epochs),
  pixels whose network has gaps go from 7 % to 13 %, and nothing in the
  network spans more than 48 days.
- **Phase bias of short pairs ("fading signal").** Multilooked interferograms
  contain a systematic phase component that is strongest at short temporal
  baselines and decays as the baseline grows; summed over many short pairs it
  biases deformation time series (Ansari, De Zan & Parizzi 2021). With
  Sentinel-1 daisy chains of short pairs spanning one year, Maghsoudi et al.
  (2022) found shorter pairs more affected and cropland and forest pixels
  significantly more biased than urban pixels (western Turkey). The primary
  network is built only from 6-48 day pairs, so it is exposed to this. What
  was measured here: (1) once whole fringes are removed, the 1-year pairs
  differ from the short-pair prediction by a median of +0.6 mm on stable
  pixels and -2.2 mm on the fast pixels over the span of a 1-year pair
  (positive = less subsidence in the 1-year pair,
  `median_residual_after_whole_fringes_removed_mm`); if the 1-year pairs are
  taken as less biased, the primary run under-reads the fast subsidence by
  about 2 mm/yr LOS (3 mm/yr vertical). (2) Dropping the 6-day pairs changes
  velocities by 3.5 mm/yr (95th pct.) and the named points by less than
  1 mm/yr (`no_6day` in the sensitivity table). (3) The median loop closure is
  within +/-0.07 rad (0.3 mm) in every loop class from 12 to 42 days. That is
  small per loop, but such closures add up along the 60 or so 6-day steps of
  a year (0.02 rad per step would be about 5 mm), so it does not exclude a
  bias of a few mm/yr. In the velocity map the coherent pixels lie mostly in
  the built-up city, while the farmland, lake-bed and forest are largely
  masked (see "Where it fails"), so these medians say little about vegetated
  pixels, which Maghsoudi et al. (2022) found more biased.

## Method

All processing after the download is written here with numpy; no
LiCSBAS or MintPy code is used. Where the approach follows LiCSBAS
(Morishita et al. 2020) this is said explicitly.

1. **Input.** COMET LiCSAR (Lazecky et al. 2020) geocoded, unwrapped
   interferograms (`*.geo.unw.tif`, radians) and coherence (`*.geo.cc.tif`)
   for Sentinel-1 frame `078A_07049_131313` (ascending track 78, incidence
   43.5-46.2 deg over the AOI). Each file is 2868 x 2730 pixels at 0.001 deg;
   only the 450 x 450 pixel AOI window (99.30-98.85 W, 19.20-19.65 N) is read,
   with GDAL `/vsicurl/` windowed reads. 243 of the downloaded unwrapped files
   carry a geotransform off by half a pixel; the arrays are on the same grid
   (checked on valid-data edges), so every file is cut by the pixel window of
   the frame grid and the geotransform is only checked to within one pixel.
2. **Network.** From the 757 pairs LiCSAR has processed in 2019-2020, each
   epoch is connected to its next three epochs (6/12/18 days while
   Sentinel-1A and 1B were both flying, up to 48 days across missing
   acquisitions). The selection also gives every epoch that has them the two
   available pairs closest to one year (+/- 24 days); these 40 pairs are
   downloaded but used only in the `with_annual` sensitivity run and the
   cycle check above. Pairs whose AOI is less than 80 % unwrapped (partial
   acquisitions) are rejected (28 pairs) and the selection is repeated without
   them, so replacements are picked up (`insar_ts/network.py`,
   `pipeline.fetch`). The primary network (`[network] primary = "short_only"`
   in the config) has 272 pairs (270 after loop closure, step 6) and 98 epochs
   from 2019-01-06 to 2020-12-26: one connected component, every interval
   between consecutive epochs spanned by at least 3 pairs, no interval longer
   than 24 days (`primary_network` in `results/validation.json`). The 10 other
   epochs of the full selection have only 1-year pairs.
3. **Masking.** Pixels with coherence < 0.25 in an interferogram are set to NaN
   in that interferogram. After loop closure a pixel is kept if it is valid in at
   least 70 % of the interferograms.
4. **Atmosphere.** LiCSAR publishes GACOS (Yu et al. 2018) slant delays for
   every epoch of this frame (`epochs/*/*.sltd.geo.tif`, radians). The
   correction subtracts `sltd(secondary) - sltd(primary)` from each
   interferogram (LiCSAR phase is proportional to the range change
   secondary - primary). Sign check: in the 142 pairs of 6-12 days, where
   deformation is small, the regression slope of the phase on that delay
   difference has median +0.56 and is positive in 82 % of pairs
   (`results/runs/gacos_on_process.json`); a wrong sign would make it
   negative. It is applied in the `gacos_on` sensitivity run, not
   in the primary run (see Limitations). The primary run handles atmosphere
   through per-epoch weights in the model fit (step 9).
5. **Reference.** Each interferogram is shifted so that the median over a
   1 x 1 km window is zero. The primary window is on the Xitle basalt
   (Pedregal de San Angel / Ciudad Universitaria, 99.185 W 19.325 N): young
   lava, no lacustrine clay, built up and therefore coherent. It was chosen from
   geology before looking at velocities. Two other hill-zone windows (western
   Lomas, Sierra de Guadalupe foothills) are used for the sensitivity test.
6. **Loop closure** (`insar_ts/loops.py`). For every triplet ij, jk, ik in the
   network the closure phi_ij + phi_jk - phi_ik is computed per pixel.
   A loop is bad if its RMS closure exceeds 1.5 rad (LiCSBAS default) or more
   than 10 % of its pixels close to a non-zero cycle; an interferogram whose
   every loop is bad is dropped. On the cleaned network, a pixel is set to NaN
   in an interferogram when every loop through that interferogram that is valid
   at that pixel has |closure| > pi. This removes local unwrapping errors across
   the steep gradients at the edge of the subsidence bowl without discarding
   whole interferograms.
7. **SBAS inversion** (`insar_ts/inversion.py`). Unknowns per pixel are the
   displacement increments between consecutive epochs (Berardino et al. 2002).
   Gaps in a pixel's network are bridged with NSBAS temporal-constraint rows
   `gamma (cum_i - v t_i - c) = 0`, gamma = 1e-4 (Lopez-Quiroz et al. 2009,
   Doin et al. 2011, as in LiCSBAS): across a gap the series follows a
   straight line fitted to the rest of it. In the primary run 13 % of the
   pixels (17 % of those faster than 150 mm/yr LOS) have at least one
   interval that none of their valid pairs spans, with a median of 48 days
   bridged in that way (36 days in the fast pixels); the counts and bridged
   days are saved per pixel. Pixels with the same pattern of valid
   interferograms share one normal matrix, so the solve is done once per
   pattern.
8. **LOS to vertical.** Phase is converted to LOS displacement with
   `d = -phase * lambda / (4 pi)`, lambda = 55.4658 mm (5.405 GHz), so
   4.41 mm per radian and 27.7 mm per fringe; positive = towards the
   satellite (LiCSBAS convention), so subsidence is negative. The vertical
   approximation is `d_LOS / U`, with U the up component of the LiCSAR LOS
   unit vector read per pixel from `metadata/*.geo.U.tif` (U = cos of the
   incidence angle, 0.69-0.73 in the AOI; the frame-average incidence of
   39.7 deg in `metadata.txt` is not used). This assumes no horizontal
   motion; see Limitations.
9. **Trajectory model** (`insar_ts/model.py`). Per pixel,
   `d(t) = a + v t + A sin(2 pi t) + B cos(2 pi t)` (optional step), fitted by
   weighted least squares. Epoch weights are 1/sigma_e^2, where sigma_e is the
   robust spatial spread of OLS residuals at that epoch (one atmospheric screen
   per epoch). Formal covariance is (X^T W X)^-1 scaled by the weighted residual
   variance (weights are known only up to a factor, so the residuals set the
   scale). Velocity uncertainty is also estimated with a block bootstrap of the
   residuals over epochs (the circular variant of the moving-block bootstrap,
   Kunsch 1989): residuals scaled by sqrt(weight) are resampled in blocks of
   60 days (10 epochs) wrapped around the end of the series, put back on the
   fitted trajectory with the weight of the target epoch, and refitted; 500
   replicates per pixel. This keeps temporal correlation shorter than a block.
   In the time-series figure the dark band is the 2.5-97.5 % range of the
   fitted curve over 2000 such replicates of the point series (uncertainty of
   the fit), and the light band adds the residual scatter of an epoch with
   average weight (where a single new epoch is expected to fall). Neither
   includes reference, network or unwrapping errors.

## Validation

Raw numbers: `results/validation.json`, `results/sensitivity.csv`,
`results/annual_pair_residuals.csv`, `results/runs/*.json`.

**Published rates.**

| Quantity (vertical, mm/yr) | Cigna & Tapete (2021), 2014-2020 | This repo, 2019-2020 | Difference | With 1-year pairs (`with_annual`) |
|---|---|---|---|---|
| Peak, Nezahualcoyotl | -387 | -320.5 | +66.5 | -316.1 |
| Peak, G.A. Madero / V. Carranza (airport disc) | -320 | -296.9 | +23.1 | -293.1 |
| Peak, Iztapalapa | -391 | -247.1 | +143.9 | -227.5 |
| Metropolitan Cathedral (historic centre) | up to -88 | -88.9 | -0.9 | -88.6 |

The comparison is not like-for-like. Cigna & Tapete (2021) used more than 300
Sentinel-1 IW scenes from 2014-2020 and parallel SBAS, and their vertical
rates come from a 3D deformation field with the east-west component
separated; ours is one ascending track, 2019-2020, with all LOS motion
assigned to the vertical. Their abstract reports vertical peaks of -38.7 cm/yr
(Nezahualcoyotl), -32.0 cm/yr (Gustavo A. Madero and Venustiano Carranza),
-39.1 cm/yr (Iztapalapa), up to -8.8 cm/yr at the Cathedral, east-west rates
up to +/-5 cm/yr inside the bowls, -3.0 cm/month vertical over most of
Nezahualcoyotl in 2019-2020, and GPS RMSE of 0.9 cm (MMX1, lacustrine) and
0.6 cm (TNGF, volcanic rock). Our peaks are the minimum of a 5 x 5 median
filter in a disc, theirs the borough maximum. Chaussard et al. (2014) found
linear vertical rates above 30 cm/yr in Mexico City from 2007-2011 ALOS
(L-band) data, converted with the same single-geometry approach
(dv = dLOS / cos(34.3 deg)) and about 1 cm/yr precision; our 0.1 % quantile
(-352 mm/yr) is in that range. No GNSS data were used here.

**Sensitivity** (each run changes one choice of the primary run; differences
are vertical velocity on common pixels relative to the primary run, 95th
percentile also split into pixels without / with gaps in their own network):

| Run | Change | Median offset | 95th pct. of change after offset (no gaps / gaps) | Nezahualcoyotl / Airport / Centre / Guadalupe |
|---|---|---|---|---|
| primary | Pedregal reference, no GACOS, 6-48 d pairs only (270) | 0 | 0 | -305.2 / -270.4 / -88.9 / -6.0 |
| ref_lomas | reference on western hills | -0.4 | 7.0 (1.3 / 18.1) | -305.6 / -267.1 / -89.3 / -6.5 |
| ref_guadalupe | reference on Sierra de Guadalupe foothills | +6.9 | 12.7 (1.1 / 46.8) | -298.3 / -253.3 / -82.0 / +0.8 |
| with_annual | 1-year pairs added (299 pairs; the earlier primary run) | +0.5 | 33.9 (34.3 / 20.4) | -270.4 / -269.4 / -88.6 / -5.7 |
| no_6day | 6-day pairs removed (199 pairs) | -0.3 | 3.5 (0.7 / 19.9) | -305.5 / -269.8 / -89.5 / -6.6 |
| gacos_on | GACOS correction applied to all 272 pairs | +5.2 | 9.3 (6.0 / 28.6) | -296.9 / -263.6 / -86.1 / +2.0 |

- *Reference.* On pixels whose network has no gaps, moving the reference
  changes velocities by about 1 mm/yr (95th pct.). On the 13 % with gaps it
  changes them by 18 mm/yr (Lomas) and 47 mm/yr (Sierra de Guadalupe),
  probably because the reference shift reaches a pixel only through the pairs
  valid there and the line takes over across a gap, so the noise of the
  reference windows at the epochs next to a gap is not averaged out. The
  airport point (all pixels with gaps) moves by 17 mm/yr with the Guadalupe
  window. That window also shifts the whole field by 7 mm/yr, so it is
  probably not fully stable or a spatial ramp is present.
- *Network.* Adding the 1-year pairs is the largest effect found (see "Why the
  1-year pairs are not in the primary run"). Dropping the 6-day pairs (the
  most prone to the short-pair phase bias of C-band) changes little, but it
  also removes most loops (36 left, 121 pairs in none), so that run is less
  well checked for unwrapping errors. The median loop closure is within
  +/-0.07 rad (0.3 mm) in every loop-length class
  (`loop_bias_median_rad_by_long_leg_days` in
  `results/runs/primary_process.json`).
- *Atmosphere.* GACOS (published by LiCSAR for all 108 epochs) lowered the
  phase scatter in only 55 % of interferograms (median std 3.68 to 3.60 rad,
  a metric dominated by deformation), raised the median time-series residual
  std from 11.8 to 13.3 mm and the median bootstrap sigma from 1.8 to
  2.0 mm/yr, and reduced the median seasonal amplitude from 7.5 to 6.1 mm.
  GACOS was left out of the primary run before these numbers existed (see
  Limitations), and they do not argue for putting it back. The per-epoch
  weights of the model fit are the other atmospheric measure: epochs with a
  large atmospheric screen are down-weighted.
- *Loop closure.* 250 loops; one had RMS closure above 1.5 rad or more than
  10 % of pixels off by a cycle, which dropped the two pairs in it that are in
  no other loop (20190112_20190124, 20190112_20190211). After that, 0.02 % of
  pixel-pair values were nulled as local unwrapping errors; the median RMS
  closure of the remaining 249 loops is 0.13 rad (95th pct. 0.44 rad). 8
  pairs are in no loop and could not be checked.
- *Synthetic tests* (`tests/`): known velocity and seasonal terms recovered
  with calibrated formal errors; exact recovery with 10 % random holes
  wherever a pixel's network stays connected; a
  disconnected network bridged by the temporal constraint; an injected 2 pi
  error found in the right pair and pixels; the full chain with injected
  errors recovers velocity to < 1 mm/yr RMS; and each sensitivity run differs
  from the primary run in exactly one choice.

## Quick start

```bash
git clone <this repo> && cd insar-subsidence-timeseries
make venv            # Python >= 3.11 venv with numpy, matplotlib, rasterio, pytest, ruff
make test            # synthetic-stack tests (no download)
make all             # fetch -> process -> fit -> sensitivity -> validate -> figures
```

`make venv` calls `python3.11`; pass `PYTHON=/path/to/python3.11` if it is
not on the PATH. `make all` reads about 1.1 GB of compressed TIFF blocks
(interferograms 0.82 GB, GACOS 0.27 GB, metadata 0.02 GB;
`results/download_summary.json`) from the public LiCSAR server and stores
0.34 GB of AOI crops in `~/data/insar-subsidence-timeseries/` (override with
`INSAR_TS_DATA`; `fetch` reuses crops that are already there). Here the
download took more than an hour because of the slow server; processing, fit,
the five sensitivity runs and figures take a few minutes on 3 CPU threads.
Every processing choice is in `config/mexico_city.toml`; setting
`[network] primary = "full"` reproduces the earlier primary run with the
1-year pairs. No account or token is needed.

## Repository layout

```
config/mexico_city.toml   frame, AOI, period, network, thresholds, reference windows, named points
insar_ts/
  licsar.py               LiCSAR directory listing and link resolution (JASMIN / CEDA)
  download.py             /vsicurl/ windowed reads on the frame grid, resumable
  network.py              pair selection, SBAS design matrix, loops, gaps, components
  loops.py                loop closure statistics and pixel-wise nulling
  inversion.py            NSBAS inversion, solved per validity pattern
  model.py                linear + seasonal WLS, formal and block-bootstrap uncertainty
  pipeline.py             fetch / process / fit stages, network variants
  analysis.py             sensitivity runs, network summary, 1-year-pair cycle check, published rates
  plotting.py             figures
  synthetic.py            synthetic interferogram stacks for tests
tests/                    pytest suite (synthetic stacks; `-m data` tests need the download)
results/                  committed JSON/CSV outputs behind every number in this README
docs/images/              figures
```

## Limitations

- **Period and GACOS cut for download speed.** The pipeline was set up for
  2019-2021. On the day it ran, the LiCSAR servers answered slowly (several
  seconds per range request and a few tens of kB/s per connection), so the
  period was cut to 2019-2020 (two years, the lower end of the intended 2-4)
  and the primary run was fixed to go without GACOS while the delay crops were
  still arriving. Both are in `config/mexico_city.toml`; `make all` with the end
  date set back to 2021-12-31 runs the longer period.
- **Short pairs only.** The primary network has no pair longer than 48 days,
  because the 1-year pairs are short by whole fringes in the fastest area (see
  "Why the 1-year pairs are not in the primary run"). Short multilooked pairs
  can carry a systematic phase bias (fading signal; Ansari et al. 2021,
  Maghsoudi et al. 2022) that accumulates in the long-term rate. The checks
  here put it at a few mm/yr in LOS at most for the median pixel, but they do
  not cover every land cover; vegetated pixels are expected to be more
  affected than built-up ones (Maghsoudi et al. 2022). No bias correction is
  applied. 10 epochs that have only 1-year pairs are not used.
- **Gaps bridged by a straight line.** 13 % of the pixels, including the
  airport point, have intervals that none of their valid pairs spans (median
  48 days). There the series follows the NSBAS line across the gap, and the
  velocity depends on the reference choice by tens of mm/yr (sensitivity
  table). The per-pixel counts are in `timeseries.npz` (`n_gap`,
  `gap_days`) but are not used to mask the maps.
- **Vertical is an approximation.** One viewing geometry cannot separate
  vertical from east-west motion. With the LOS unit vector (E, N, U) =
  (-0.69, -0.13, 0.71), `d_LOS / U = d_up - 0.98 d_east - 0.18 d_north`, so
  the +/-5 cm/yr east-west motion reported inside the bowls would bias the
  vertical estimate by up to about 5 cm/yr there (eastward motion reads as
  extra subsidence).
- **No GNSS comparison.** Station time series for Mexico City were not used,
  so absolute accuracy is not established; the comparison is with published
  InSAR only, mostly for a different period.
- **Coherence gaps.** No results over the Texcoco lake-bed and the farmland of
  the south-east, where subsidence is fast; peak rates are therefore
  underestimates of the true peak.
- **Bootstrap sigma is not a total error.** It captures temporal noise in the
  residuals, not reference, network or unwrapping errors (compare 1.8 mm/yr
  with the sensitivity table).
- **Resolution.** LiCSAR products are multilooked to about 100 m; building-
  scale motion and the narrow faulting zones are not resolved.

## Data sources, licences and citations

- **LiCSAR products** (interferograms, coherence, GACOS delays, LOS vectors,
  DEM heights, baselines), frame `078A_07049_131313`, read from
  <https://gws-access.jasmin.ac.uk/public/nceo_geohazards/LiCSAR_products/78/078A_07049_131313/>
  and the CEDA archive it links to (`dap.ceda.ac.uk/neodc/comet/data/licsar_products/`).
  Licence: UK Open Government Licence v3.0 (CEDA catalogue record
  <https://catalogue.ceda.ac.uk/uuid/52cda2e0e6c04272ae15ac836c1e8493>); the
  products are derived from Copernicus Sentinel data under the Copernicus
  terms. LiCSAR contains modified Copernicus Sentinel data 2019-2020 analysed
  by the Centre for the Observation and Modelling of Earthquakes, Volcanoes
  and Tectonics (COMET). LiCSAR uses JASMIN, the UK's collaborative data
  analysis environment (<https://jasmin.ac.uk>).
  Dataset: Lazecky, M. & Maghsoudi, Y. (2022). LiCSAR interferometry products.
  NERC EDS Centre for Environmental Data Analysis.
  Lazecky, M., Spaans, K., Gonzalez, P. J., Maghsoudi, Y., Morishita, Y.,
  Albino, F., Elliott, J., Greenall, N., Hatton, E., Hooper, A., Juncu, D.,
  McDougall, A., Walters, R. J., Watson, C. S., Weiss, J. R. & Wright, T. J.
  (2020). LiCSAR: An automatic InSAR tool for measuring and monitoring tectonic
  and volcanic activity. Remote Sensing 12(15), 2430. doi:10.3390/rs12152430
- **LiCSBAS** (approach followed for loop closure, NSBAS constraint and sign
  convention; no code used): Morishita, Y., Lazecky, M., Wright, T. J.,
  Weiss, J. R., Elliott, J. R. & Hooper, A. (2020). LiCSBAS: An open-source
  InSAR time series analysis package integrated with the LiCSAR automated
  Sentinel-1 InSAR processor. Remote Sensing 12(3), 424. doi:10.3390/rs12030424
- **GACOS**: Yu, C., Li, Z., Penna, N. T. & Crippa, P. (2018). Generic
  atmospheric correction model for Interferometric Synthetic Aperture Radar
  observations. JGR Solid Earth 123, 9202-9222. doi:10.1029/2017JB015305
- Berardino, P., Fornaro, G., Lanari, R. & Sansosti, E. (2002). A new algorithm
  for surface deformation monitoring based on small baseline differential SAR
  interferograms. IEEE TGRS 40(11), 2375-2383. doi:10.1109/TGRS.2002.803792
- Lopez-Quiroz, P., Doin, M.-P., Tupin, F., Briole, P. & Nicolas, J.-M. (2009).
  Time series analysis of Mexico City subsidence constrained by radar
  interferometry. Journal of Applied Geophysics 69(1), 1-15.
  doi:10.1016/j.jappgeo.2009.02.006
- Doin, M.-P., Guillaso, S., Jolivet, R., Lasserre, C., Lodge, F., Ducret, G. &
  Grandin, R. (2011). Presentation of the small baseline NSBAS processing chain
  on a case example: the Etna deformation monitoring from 2003 to 2010 using
  Envisat data. Proc. Fringe 2011, ESA SP-697.
- Ansari, H., De Zan, F. & Parizzi, A. (2021). Study of systematic bias in
  measuring surface deformation with SAR interferometry. IEEE TGRS 59(2),
  1285-1301. doi:10.1109/TGRS.2020.3003421
- Maghsoudi, Y., Hooper, A. J., Wright, T. J., Lazecky, M. & Ansari, H. (2022).
  Characterizing and correcting phase biases in short-term, multilooked
  interferograms. Remote Sensing of Environment 275, 113022.
  doi:10.1016/j.rse.2022.113022
- Kunsch, H. R. (1989). The jackknife and the bootstrap for general stationary
  observations. Annals of Statistics 17(3), 1217-1241.
- Cigna, F. & Tapete, D. (2021). Present-day land subsidence rates, surface
  faulting hazard and risk in Mexico City with 2014-2020 Sentinel-1 IW InSAR.
  Remote Sensing of Environment 253, 112161. doi:10.1016/j.rse.2020.112161
- Chaussard, E., Wdowinski, S., Cabral-Cano, E. & Amelung, F. (2014). Land
  subsidence in central Mexico detected by ALOS InSAR time-series. Remote
  Sensing of Environment 140, 94-106. doi:10.1016/j.rse.2013.08.038

## Licence

Code: MIT (see `LICENSE`). Figures and result tables derived from LiCSAR
products carry the LiCSAR acknowledgement above.
