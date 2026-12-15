# insar-subsidence-timeseries

[![CI](https://github.com/david-jeczmionek/insar-subsidence-timeseries/actions/workflows/ci.yml/badge.svg)](https://github.com/david-jeczmionek/insar-subsidence-timeseries/actions/workflows/ci.yml)

Mexico City subsidence from open Sentinel-1 interferometric SAR (InSAR) data. 270 COMET LiCSAR interferograms of
6-48 days (98 epochs, January 2019 to December 2020, ascending track 78) are inverted per pixel with a
small-baseline (SBAS/NSBAS) least-squares scheme written from scratch, after coherence masking and loop-closure
removal of unwrapping errors, then fitted with a linear + seasonal model (free offsets where a pixel's network has
gaps), with formal and calibrated block-bootstrap uncertainties.
The 0.1 % quantile of the vertical velocity is -351 mm/yr (153,099 pixels at about 100 m), 374 km2 sinks faster
than 100 mm/yr, and the historic-centre rate (-89 mm/yr) agrees with the published Sentinel-1 value for the
Cathedral (up to -88 mm/yr in 2014-2020, Cigna & Tapete 2021; a different quantity, see below).
Peaks in Nezahualcoyotl and Iztapalapa are 7 and 14 cm/yr lower than published.
Interferograms of about one year were tested and left out of the primary run: in the fastest area they are one or
two whole fringes short, an error loop closure cannot see, and with them Nezahualcoyotl reads -271 instead of
-305 mm/yr. Without them the long-term rate rests on chains of short pairs, which can carry a systematic phase
bias ("fading signal"). The extreme tail is mostly noise: 69.5 % of the pixels beyond the 0.1 % quantile have gaps in
their own network (13 % of all pixels), and without them the 0.1 % quantile is -334 mm/yr.

| Named point (median of pixels within 250 m) | v_LOS [mm/yr] | sigma LOS, formal / bootstrap [mm/yr] | v_vertical approx. [mm/yr] | seasonal amplitude LOS [mm] | R^2 |
|---|---|---|---|---|---|
| Cd. Nezahualcoyotl | -215.1 | 2.1 / 2.4 | -305 | 7.1 | 0.99 |
| Airport (AICM) | -186.9 | 2.8 / 2.4 | -264 | 8.8 | 0.99 |
| Historic centre (Cathedral) | -63.3 | 1.6 / 1.6 | -89 | 7.8 | 0.95 |
| Sierra de Guadalupe (hills, stability check) | -4.3 | 2.4 / 1.7 | -6 | 15.3 | 0.36 |

The seasonal column depends on the reference window: with the western-hills reference the AOI median amplitude falls
from 7.8 to 3.8 mm and Nezahualcoyotl from 7.1 to 2.9 mm (`results/runs/ref_lomas_fit.json`), so read it as
"relative to the Pedregal lava field", not as an absolute seasonal signal.

| Whole AOI (99.30-98.85 W, 19.20-19.65 N) | value |
|---|---|
| Pixels with a time series | 153,099 of 201,423 in the frame footprint (76 %) |
| Vertical velocity, 0.1 % / 1 % quantile | -351 / -307 mm/yr |
| Same, pixels without gaps in their network only | -334 / -305 mm/yr |
| Area sinking faster than 100 / 200 mm/yr (vertical) | 374 / 159 km2 |
| Median velocity sigma, formal / block bootstrap (LOS) | 2.2 / 2.1 mm/yr |
| Largest systematic effect found (1-year pairs added, 95th pct. of change) | 34 mm/yr |

Sources: `results/points.csv`, `results/runs/primary_fit.json` (`v_vert_tail`), `results/sensitivity.csv`.
Positive = towards the satellite / up; the reference is the Pedregal lava field (Ciudad Universitaria). The bootstrap
sigmas are calibrated for the bias of the block bootstrap on 98 epochs ([docs/uncertainty.md](docs/uncertainty.md)).
The sigmas are temporal noise only; reference, network and unwrapping errors are larger (see Validation).

![Line-of-sight and approximate vertical velocity of Mexico City, 2019-2020](docs/images/velocity_map.png)

*Left: line-of-sight (LOS) velocity; right: approximate vertical velocity (LOS / cos(incidence)).
Orange is motion away from the satellite, i.e. subsidence: the orange bowl in the east (airport,
Nezahualcoyotl, Iztapalapa) sinks fastest, while the western hills are stable.*

![Displacement time series at four named points with the linear plus seasonal fit](docs/images/point_timeseries.png)

*Displacement at four named points (median of the pixels within 250 m, relative to the first
epoch) with the linear plus seasonal fit and its 95% bands. Nezahualcoyotl and the airport sink
steadily, the historic centre more slowly, and Sierra de Guadalupe shows only a seasonal signal.*

## What the numbers say

- **The bowl and its edges.** Subsidence above 10 cm/yr covers the eastern lacustrine plain: airport,
  Nezahualcoyotl, Iztapalapa, Ecatepec in the north and Xochimilco-Tlahuac-Chalco in the south. The western hills
  are stable to a few mm/yr, and small volcanic hills inside the bowl (e.g. Penon de los Banos) stand out as stable
  "islets", as described by Cigna & Tapete (2021). The fast points moved about 37-42 cm away from the satellite in
  two years, with 17-18 mm RMS scatter about the linear + seasonal fit (`point_series.fits` in
  `results/runs/primary_fit.json`).
- **Nezahualcoyotl curvature.** An added quadratic term is significant only at Nezahualcoyotl: -21 +/- 6 mm/yr^2
  (formal, 3.2 sigma), so its linear rate is a two-year average. Fitting separate rates for 2019 and 2020 (a
  continuous two-segment trend, same seasonal terms and weights) gives -204.8 +/- 3.6 mm/yr LOS in 2019 and
  -225.7 +/- 3.8 mm/yr in 2020 (formal sigmas, a 21 +/- 6 mm/yr change; `v_los_first_year_mm_yr` and
  `v_los_second_year_mm_yr` in `point_series.fits`). At the airport, centre and Guadalupe the quadratic term is
  within 1.6 sigma of zero. R^2 is 0.99 at the fast points whatever the curvature, so it is not a linearity test.
- **The extreme tail is mostly gap pixels.** Of the 154 pixels at or beyond the 0.1 % quantile (-351 mm/yr),
  69.5 % have gaps in their own network, against 13 % of all pixels. Without them the 0.1 % quantile is -334 mm/yr
  and the 1 % quantile -305 mm/yr (headline: -351 / -307). Every one of the 1,114 pixels faster than +20 mm/yr
  (uplift, up to +141 mm/yr) is a gap pixel; without gap pixels the largest value is +9.8 mm/yr
  (`v_vert_tail` in `results/runs/primary_fit.json`). The velocity histogram shows all pixels, so its tails are
  largely noise; quote the no-gap values for extremes.
- **Historic centre.** -89 +/- 4.5 mm/yr vertical (95 %, 1.96 x the larger of the formal and bootstrap sigma, noise
  only), consistent with the "up to -88 mm/yr" Cigna & Tapete (2021) report for the Metropolitan Cathedral. The
  quantities differ: theirs is a 2014-2020 maximum from an ascending + descending decomposition, ours a 2019-2020
  median within 250 m from one ascending track divided by the up component of the line of sight.
- **Peaks are lower than published.** Peak (minimum of a 5 x 5 median-filtered map) inside 2.5-3.5 km discs:
  Nezahualcoyotl -320.4 mm/yr vs -387 published, airport / Venustiano Carranza -295.4 vs -320, Iztapalapa -248.3 vs
  -391. Leaving out gap pixels moves the peaks by less than 3 mm/yr and the 1st percentile of the discs by up to
  4.5 mm/yr (Iztapalapa, `areas_no_gap_pixels` in `results/validation.json`); the coherence mask is not the reason
  (96-99 % of disc pixels have a result). The 1-year pairs change the disc peaks by 4-21 mm/yr. The published values
  are vertical components from two viewing geometries, ours assume no horizontal motion, which alone can produce a
  gap of this size (5 cm/yr westward motion makes our vertical about 49 mm/yr less negative). Without a second
  viewing geometry or GNSS the comparison cannot separate network effects from horizontal motion. Details:
  [docs/published_comparison.md](docs/published_comparison.md).
- **Stable hill check.** Sierra de Guadalupe, which is not the reference, moves -6 +/- 6.5 mm/yr vertical (95 %)
  relative to the Pedregal reference. Its 15 mm seasonal LOS amplitude is about the size of the single-epoch
  scatter (19 mm RMS about the fit); GACOS lowers it only to 13 mm, and stratification does not explain it (the
  point is 68 m above the reference). It is either other atmosphere or real seasonal motion of the hill relative to
  the lava field. The model explains little there (R^2 0.36), as expected without a trend.
- **Seasonal amplitude.** Above about 2400 m (south-west hills, Sierra de Guadalupe) the primary-run seasonal
  amplitude is mostly stratified atmosphere: with GACOS it falls to about 2 mm there. It also depends on the
  reference window (table notes above), so only differences between nearby places are meaningful.
- **Uncertainty.** The sigmas are a few mm/yr and describe temporal noise only. The raw block bootstrap reads low on
  98 epochs (0.87 of the true sigma for white noise with the 10-epoch blocks used here) and is divided by that
  ratio per pixel design. Residuals of the four point series are correlated by 0.63-0.87, so relative rates are
  better constrained than per-pixel sigmas suggest, while an error common to the whole map does not average out.
  See [docs/uncertainty.md](docs/uncertainty.md).
- **Where it fails.** (1) Loss of coherence: 24 % of the frame footprint in the AOI, mostly the Texcoco lake-bed,
  farmland and forest, has no result. (2) Pixels whose own network has gaps (13 %, including the airport point):
  each interval that none of their valid pairs spans gets a free offset, so their velocity rests on the connected
  pieces of the series. The median formal sigma (LOS) is 2.2 mm/yr without gaps, 3.5 with one, 4.1 with 2-3, 7.8
  with 4-6 and 16.2 mm/yr with 7 or more (4 % of the pixels; `sigma_formal_median_by_gap_count`). (3) The 1-year
  pairs could not be used, so the long-term rate rests on short pairs, which may carry a phase bias. (4) Vertical
  numbers inherit the no-horizontal-motion assumption.
- **Why the 1-year pairs are not in the primary run.** One fringe (2 pi) is 27.7 mm of LOS motion. At -190 mm/yr a
  1-year pair spans about 7 fringes, and spatial unwrapping can skip one across the steep bowl edge. Loop closure
  cannot catch this, because both 1-year legs of a loop share the error. Against the short-pair prediction (19
  pairs, `annual_pair_cycle_check` in `results/validation.json`), 96 % of stable-pixel differences round to 0
  fringes, but on the 11,227 pixels faster than 150 mm/yr LOS only 18 % do. 43 % round to +1, 34 % to +2, 3 % to +3,
  0.9 % to +4 and 0.9 % to +5 to +7 (`fraction_by_nearest_whole_fringe`), almost all meaning less subsidence in the 1-year
  pair. A phase bias would not come in whole fringes, so these are unwrapping errors. Including the pairs makes the
  fast pixels 18.6 mm/yr LOS less negative (median) and moves Nezahualcoyotl from -305 to -271 mm/yr vertical;
  on stable pixels the runs agree (median difference -0.1 mm/yr). The cost: 10 epochs that have only 1-year pairs
  drop out and pixels with gaps go from 7 % to 13 %. See [docs/annual_pairs.md](docs/annual_pairs.md).
- **Phase bias of short pairs ("fading signal").** Short multilooked pairs can carry a systematic phase component
  that accumulates in the rate (Ansari et al. 2021; Maghsoudi et al. 2022). Measured here: the 1-year pairs differ
  from the short-pair prediction by a median of +0.6 mm on stable and -2.2 mm on fast pixels once whole fringes are
  removed, so the primary run may under-read fast subsidence by about 2 mm/yr LOS (3 mm/yr vertical); dropping
  the 6-day pairs changes velocities by 2.5 mm/yr (95th pct.); the median loop closure is within +/-0.07 rad. This
  does not exclude a bias of a few mm/yr, and coherent pixels are mostly built-up, so vegetated pixels (more
  biased in the literature) are not covered.
- **Stripes.** Faint 1-pixel N-S stripes appear in the bootstrap/formal ratio map west of 99.15 W and north of 19.33 N: 14 flagged columns (`north_stripe_check` in `results/validation.json`).
  In those columns the 42 interferograms whose geotransform matched the frame grid have 2.3 percentage points fewer
  valid pixels than the neighbouring columns, while the 228 files with a half-pixel-shifted geotransform show none
  (-0.06 points). The stripes therefore follow a column-dependent mask in the unshifted files, not the half-pixel
  handling of the crop. A burst boundary was not tested and the cause in the LiCSAR product was not identified. The
  flagged columns differ from their neighbours by a median of 1.1 mm/yr in v_LOS. They are not masked.

![Histogram of the approximate vertical velocity of all 153,099 pixels](docs/images/velocity_histogram.png)

*All 153,099 pixels, gap pixels included, out to the data maximum (log count axis).*
Further figures: [network](docs/images/network.png), [1-year pair residuals](docs/images/annual_pair_residuals.png),
[loop closure](docs/images/loop_closure.png), [sensitivity](docs/images/sensitivity.png) and
[uncertainty maps](docs/images/sigma_seasonal_r2_maps.png).

## Method

All processing after the download is written with numpy; no LiCSBAS or MintPy code is used. Where the approach
follows LiCSBAS (Morishita et al. 2020) this is said explicitly. Full detail: [docs/method.md](docs/method.md).

1. **Input.** LiCSAR geocoded, unwrapped interferograms and coherence for frame `078A_07049_131313` (ascending track
   78, incidence 43.5-46.2 deg), read as a 450 x 450 pixel window (0.001 deg) with GDAL `/vsicurl/`.
2. **Network.** Each epoch is connected to its next three epochs (6/12/18 days, up to 48 across missing
   acquisitions). The 40 pairs closest to one year are downloaded but used only in the `with_annual` run. The primary
   network has 272 pairs (270 after loop closure) and 98 epochs, one connected component, no interval longer than
   24 days.
3. **Masking.** Coherence < 0.25 is set to NaN; a pixel is kept if valid in at least 70 % of interferograms.
4. **Atmosphere.** GACOS delays are applied in the `gacos_on` run only; the primary run uses per-epoch weights.
5. **Reference.** Median over a 1 x 1 km window on the Xitle basalt (Pedregal / Ciudad Universitaria), chosen from
   geology before looking at velocities.
6. **Loop closure.** Loops with RMS closure above 1.5 rad are bad; pixels whose every loop closes beyond pi are
   nulled in that interferogram.
7. **SBAS inversion.** Increments between consecutive epochs (Berardino et al. 2002); gaps are bridged with NSBAS
   temporal-constraint rows (gamma = 1e-4). 13 % of pixels have at least one interval no valid pair spans.
8. **LOS to vertical.** 4.41 mm per radian, 27.7 mm per fringe; vertical = d_LOS / U with U the per-pixel up
   component of the LOS vector (0.69-0.73). Assumes no horizontal motion.
9. **Trajectory model.** `d(t) = a + v t + A sin(2 pi t) + B cos(2 pi t) + sum_k o_k H(t - t_k)`, weighted least
   squares with a free offset per uncovered interval and 1/sigma_e^2 epoch weights; circular block bootstrap
   (10-epoch blocks, 500 replicates) calibrated by its white-noise expectation.

## Validation

Raw numbers: `results/validation.json`, `results/sensitivity.csv`, `results/annual_pair_residuals.csv`,
`results/runs/*.json`. Published-rate comparison: [docs/published_comparison.md](docs/published_comparison.md).

**Sensitivity** (each run changes one choice of the primary run; differences are vertical velocity on common pixels
relative to the primary run, 95th percentile also split into pixels without / with gaps in their own network, and in
units of each pixel's formal sigma in the primary run):


| Run | Change | Median offset | 95th pct. of change after offset (no gaps / gaps) [mm/yr] | same in formal sigmas (no gaps / gaps) | Nezahualcoyotl / Airport / Centre / Guadalupe |
|---|---|---|---|---|---|
| primary | Pedregal reference, no GACOS, 6-48 d pairs only (270) | 0 | 0 | 0 | -305.2 / -263.9 / -88.9 / -6.1 |
| ref_lomas | reference on western hills | -0.3 | 5.8 (1.3 / 36.0) | 0.43 / 1.48 | -305.4 / -264.1 / -89.1 / -6.3 |
| ref_guadalupe | reference on Sierra de Guadalupe foothills | +6.9 | 4.2 (1.1 / 38.5) | 0.39 / 1.37 | -298.2 / -256.8 / -82.0 / +0.8 |
| with_annual | 1-year pairs added (299 pairs; the earlier primary run) | +0.4 | 33.6 (34.1 / 16.8) | 11.34 / 1.93 | -271.2 / -264.6 / -88.6 / -5.8 |
| no_6day | 6-day pairs removed (199 pairs) | -0.3 | 2.5 (0.7 / 21.2) | 0.22 / 2.58 | -305.4 / -263.2 / -89.4 / -6.6 |
| gacos_on | GACOS correction applied to all 272 pairs | +4.7 | 7.4 (6.4 / 20.2) | 2.47 / 1.55 | -296.9 / -258.0 / -86.2 / +1.8 |

- *Reference.* On pixels without gaps, moving the reference changes velocities by about 1 mm/yr (95th pct., 0.4
  formal sigma). On the 13 % with gaps it changes them by 36-39 mm/yr, but 95 % of these changes are within 1.5 of
  the pixel's own formal sigma. The airport point moves by 7.1 mm/yr with the Guadalupe window, which equals the
  6.9 mm/yr shift of the whole field, so that window is probably not fully stable.
- *Network.* Adding the 1-year pairs is the largest effect found. Dropping the 6-day pairs changes little (2.5
  mm/yr, 95th pct.) but also removes most loops (36 left), so that run is less well checked.
- *Atmosphere.* GACOS lowered the phase scatter in only 55 % of interferograms and raised the median residual std
  about the model from 11.7 to 13.2 mm. On stable pixels above 2400 m it lowers the seasonal amplitude to 0.8-2.4 mm,
  so hill-zone seasonal amplitudes in the primary run are mostly stratified troposphere. Below 2400 m it removes
  little. It stays out of the primary run because it does not improve the bowl rates (named points move 2.7-8.3
  mm/yr vertical); seasonal amplitudes and stability checks in the hill zone should be read from `gacos_on`. Whether
  to switch the primary run to GACOS is open. Details: [docs/validation.md](docs/validation.md).
- *Loop closure.* 250 loops; one dropped two pairs; 0.02 % of pixel-pair values were nulled; median RMS closure of
  the remaining 249 loops is 0.13 rad (95th pct. 0.44 rad). 8 pairs are in no loop.
- *Synthetic tests* (`tests/`): known velocity and seasonal terms recovered with calibrated formal errors; bootstrap
  ratio matches Monte Carlo; the free-offset fit is unbiased across gaps; an injected 2 pi error is found in the
  right pair; the full chain with injected errors recovers velocity to < 1 mm/yr RMS; each sensitivity run differs
  from the primary run in exactly one choice.

## Quick start

Prerequisites: Python 3.11 or newer (`python3.11` on the PATH, or pass `PYTHON=...`), `make`, git, about 1 GB of free
disk for `make all` (0.72 GB stored; nothing for `make test`), internet access to the public LiCSAR server for the data step.
No Docker, GPU, account or token. Tested on macOS (Apple M3 Pro, arm64) and in CI on Ubuntu with Python 3.11.

```bash
git clone https://github.com/david-jeczmionek/insar-subsidence-timeseries.git
cd insar-subsidence-timeseries
make venv PYTHON=python3.11   # venv in .venv with the pinned numpy, matplotlib, rasterio, pytest, ruff
make test                     # 48 synthetic-stack tests, no download, about 7 s
make lint                     # ruff check and format check
make all                      # fetch -> process -> fit -> sensitivity -> validate -> figures
```

`make venv` installs the versions in `requirements-lock.txt` (CI uses the same file). `make all` reads about 1.1 GB of
compressed TIFF blocks (`results/download_summary.json`) from the public LiCSAR server and stores 0.34 GB of AOI crops
plus about 0.38 GB of per-run arrays in `~/data/insar-subsidence-timeseries/` (override with `INSAR_TS_DATA`). The
download took more than an hour for the author and is the slow step, because the server delivers a few tens of kB/s per
connection. It is resumable: rerun `make fetch` after an interruption. On cached crops the other stages rewrite
`results/` and `docs/images/`.

### Reproducing the results

| Result | Command | Time (3 threads) | Needs |
|---|---|---|---|
| Unit and synthetic-chain tests | `make test` | 7 s | nothing |
| LiCSAR crops, `results/download_summary.json`, `network_pairs.csv` | `make fetch` | more than 1 h | 1.1 GB download, 0.34 GB disk |
| Named-point table, velocity map, AOI table (`results/points.csv`, `runs/primary_fit.json`) | `make process fit` | about 90 s | cached crops |
| Sensitivity table (`results/sensitivity.csv`, `runs/*.json`) | `make sensitivity` | about 90 s per short-pair run; `with_annual` and `gacos_on` take longer | cached crops |
| Validation numbers (`results/validation.json`, 1-year-pair check, loop closure) | `make validate` | a few minutes | cached crops |
| All figures in `docs/images/` | `make figures` | a few minutes | cached crops |

On cached crops `make process fit sensitivity validate figures` reproduced `results/` and `docs/images/` byte for byte
(`git status` clean afterwards) and used 6 min of CPU time in total. Wall time on an idle Apple M3 Pro is about 10 min;
on a heavily loaded machine the same run took much longer, mostly in `with_annual` (40 more pairs).
A different `python3` (for example 3.8) fails at `make venv` with a version error, because the package needs 3.11.

A pair that cannot be read after three attempts is not cached: `fetch` stops before writing to `results/`, and
rerunning it retries only the failed pairs. `--accept-read-errors` treats them as rejected instead. A GACOS epoch
that fails after retries also makes `fetch` exit non-zero (the interferogram table is already written, so
processing can proceed); until it is retried, the `gacos_on` run would correct fewer pairs. Every processing choice
is in `config/mexico_city.toml`; `[network] primary = "full"` reproduces the earlier primary run with the 1-year
pairs.

## Repository layout

```text
config/mexico_city.toml   frame, AOI, period, network, thresholds, reference windows, named points
insar_ts/
  licsar.py               LiCSAR directory listing and link resolution (JASMIN / CEDA)
  download.py             /vsicurl/ windowed reads on the frame grid, resumable
  network.py              pair selection, SBAS design matrix, loops, gaps, components
  loops.py                loop closure statistics and pixel-wise nulling
  inversion.py            NSBAS inversion, solved per validity pattern
  model.py                linear + seasonal WLS with offsets across gaps, formal and calibrated bootstrap sigma
  pipeline.py             fetch / process / fit stages, network variants
  analysis.py             sensitivity runs, network summary, 1-year-pair cycle check, published rates
  plotting.py             figures
  synthetic.py            synthetic interferogram stacks for tests
tests/                    pytest suite (synthetic stacks; `-m data` tests need the download)
results/                  committed JSON/CSV outputs behind every number in this README
docs/                     deep-dive notes (method, validation, uncertainty, 1-year pairs, references) and images/
requirements-lock.txt     package versions that produced results/ (pip constraints for make venv and CI)
```

## Limitations

- **Period and GACOS cut for download speed.** The pipeline was set up for 2019-2021, but the LiCSAR servers were
  slow (a few tens of kB/s per connection), so the period was cut to 2019-2020 and the primary run was fixed to go
  without GACOS while the delay crops were still arriving. `make all` with the end date set to 2021-12-31 runs the
  longer period.
- **Short pairs only.** No pair is longer than 48 days. Short multilooked pairs can carry a phase bias that
  accumulates in the long-term rate; the checks here put it at a few mm/yr LOS at most for the median pixel, not
  covering every land cover. No bias correction is applied. 10 epochs that have only 1-year pairs are not used.
- **Gaps in a pixel's network.** 13 % of the pixels, including the airport point, have intervals no valid pair
  spans (median 48 days); the 4 % with 7 or more gaps have a median formal sigma of 16 mm/yr LOS. They stay in the
  maps and AOI statistics, so the extreme tails of the velocity distribution are dominated by them (see "What the
  numbers say"). Per-pixel counts are in `timeseries.npz` (`n_gap`, `gap_days`, `uncovered`).
- **Vertical is an approximation.** With the LOS unit vector (E, N, U) = (-0.69, -0.13, 0.71),
  `d_LOS / U = d_up - 0.98 d_east - 0.18 d_north`, so the +/-5 cm/yr east-west motion reported inside the bowls
  would bias the vertical by up to about 5 cm/yr (eastward motion reads as extra subsidence).
- **No GNSS comparison.** Absolute accuracy is not established; the comparison is with published InSAR only, mostly
  for a different period.
- **Coherence gaps.** No results over the Texcoco lake-bed and the south-east farmland, where subsidence is fast;
  peak rates are therefore underestimates of the true peak.
- **Sigmas are not a total error.** They capture temporal noise, not reference, network or unwrapping errors (the
  median of the larger of the two sigmas is 2.3 mm/yr LOS, `sigma_conservative_median`). Because the noise is largely
  common to the map, combining two per-pixel sigmas as independent overstates the error of a difference.
- **Resolution.** LiCSAR products are multilooked to about 100 m; building-scale motion and narrow faulting zones are
  not resolved.

## Data sources and licences

- **LiCSAR products** (interferograms, coherence, GACOS delays, LOS vectors, DEM heights, baselines), frame
  `078A_07049_131313`, read from
  <https://gws-access.jasmin.ac.uk/public/nceo_geohazards/LiCSAR_products/78/078A_07049_131313/> and the CEDA archive
  it links to. Licence: UK Open Government Licence v3.0; derived from Copernicus Sentinel data under the Copernicus
  terms. LiCSAR contains modified Copernicus Sentinel data 2019-2020 analysed by the Centre for the Observation and
  Modelling of Earthquakes, Volcanoes and Tectonics (COMET), and uses JASMIN (<https://jasmin.ac.uk>).
  Lazecky, M. et al. (2020). LiCSAR: An automatic InSAR tool for measuring and monitoring tectonic and volcanic
  activity. Remote Sensing 12(15), 2430. doi:10.3390/rs12152430
- **Main references.** Morishita et al. (2020, LiCSBAS), Yu et al. (2018, GACOS), Berardino et al. (2002, SBAS),
  Ansari et al. (2021) and Maghsoudi et al. (2022, phase bias), Cigna & Tapete (2021) and Chaussard et al. (2014,
  published Mexico City rates). The full list with DOIs is in [docs/references.md](docs/references.md).

## Licence

MIT, see [LICENSE](LICENSE).
