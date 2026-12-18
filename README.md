# insar-subsidence-timeseries

[![CI](https://github.com/david-jeczmionek/insar-subsidence-timeseries/actions/workflows/ci.yml/badge.svg)](https://github.com/david-jeczmionek/insar-subsidence-timeseries/actions/workflows/ci.yml)

Mexico City subsidence from open Sentinel-1 interferometric SAR (InSAR) data, 2019-2020. 270 COMET LiCSAR
interferograms of 6-48 days (98 epochs, ascending track 78) are inverted per pixel with a small-baseline
(SBAS/NSBAS) least-squares scheme written from scratch, after coherence masking and loop-closure removal of
unwrapping errors. Each pixel's series is then fitted with a linear + seasonal model, with formal and calibrated
block-bootstrap uncertainties.

Subsidence is fastest in the eastern lake-bed plain: about -305 mm/yr vertical at Nezahualcoyotl and -264 mm/yr
at the airport, and 375 km2 sink faster than 100 mm/yr. The historic centre reads -89 mm/yr.

| Named point (median of pixels within 250 m) | v_LOS [mm/yr] | sigma LOS, formal / bootstrap [mm/yr] | v_vertical approx. [mm/yr] | seasonal amplitude LOS [mm] | R^2 |
|---|---|---|---|---|---|
| Cd. Nezahualcoyotl | -215.1 | 2.1 / 2.4 | -305 | 7.1 | 0.99 |
| Airport (AICM) | -186.9 | 2.8 / 2.4 | -264 | 8.8 | 0.99 |
| Historic centre (Cathedral) | -63.3 | 1.6 / 1.6 | -89 | 7.8 | 0.95 |
| Sierra de Guadalupe (hills, stability check) | -4.3 | 2.4 / 1.7 | -6 | 15.3 | 0.36 |

Caveats, each with its detail in docs/:

- Vertical rates assume no horizontal motion, which one viewing geometry cannot separate
  ([published comparison](docs/published_comparison.md)).
- Interferograms of about one year were left out: in the fastest area they are one or two whole fringes short. The
  long-term rate rests on chains of short pairs, which can carry a phase bias of a few mm/yr
  ([docs/annual_pairs.md](docs/annual_pairs.md)).
- The extreme tail of the map is mostly noise from pixels with gaps in their own network; without them the 0.1 %
  quantile is -334 instead of -351 mm/yr and the fastest pixel -432 mm/yr. All 15 airport pixels have such gaps
  ([checks on the named points](docs/validation.md#checks-on-the-named-points-and-the-map)).
- The seasonal column is relative to the Pedregal reference, not an absolute seasonal signal
  ([checks on the named points](docs/validation.md#checks-on-the-named-points-and-the-map)).
- Against Cigna & Tapete (2021), the centre is close to their "up to -88 mm/yr" at the Cathedral in 2014-2020,
  though the two are not the same quantity; the Nezahualcoyotl and Iztapalapa peaks here are 7 and 14 cm/yr less
  negative, and only part of that is explained ([published comparison](docs/published_comparison.md)).

| Whole AOI (99.30-98.85 W, 19.20-19.65 N) | value |
|---|---|
| Pixels with a time series | 153,099 of 201,423 in the frame footprint (76 %) |
| Vertical velocity, 0.1 % / 1 % quantile | -351 / -307 mm/yr |
| Same, pixels without gaps in their network only | -334 / -305 mm/yr |
| Area sinking faster than 100 / 200 mm/yr (vertical, WGS84 cell areas) | 375 / 159 km2 |
| Median velocity sigma, formal / block bootstrap (LOS) | 2.2 / 2.1 mm/yr |
| Largest systematic effect found (1-year pairs added, 95th pct. of change) | 34 mm/yr |

Sources: `results/points.csv`, `results/runs/primary_fit.json` (`v_vert_tail`), `results/sensitivity.csv`.
Positive = towards the satellite / up; the reference is the Pedregal lava field (Ciudad Universitaria). The bootstrap
sigmas are calibrated for the bias of the block bootstrap on 98 epochs ([docs/uncertainty.md](docs/uncertainty.md)).
The sigmas are temporal noise only; reference, network and unwrapping errors are larger (see [Validation](#validation)).

![Line-of-sight and approximate vertical velocity of Mexico City, 2019-2020](docs/images/velocity_map.png)

*Left: line-of-sight (LOS) velocity; right: approximate vertical velocity (LOS / cos(incidence)).
Orange is motion away from the satellite, i.e. subsidence: the orange bowl in the east (airport,
Nezahualcoyotl, Iztapalapa) sinks fastest, while the western hills are stable.*

![Displacement time series at four named points with the linear plus seasonal fit](docs/images/point_timeseries.png)

*Displacement at four named points (median of the pixels within 250 m, relative to the first
epoch) with the linear plus seasonal fit and its 95% bands. Nezahualcoyotl and the airport sink
steadily, the historic centre more slowly, and Sierra de Guadalupe shows only a seasonal signal.*

## What the numbers say

- **The bowl.** Subsidence above 10 cm/yr covers the eastern lacustrine plain: airport, Nezahualcoyotl,
  Iztapalapa, Ecatepec in the north and Xochimilco-Tlahuac-Chalco in the south. The western hills are stable to a
  few mm/yr, and small volcanic hills inside the bowl (e.g. Penon de los Banos) stand out as stable "islets", as
  described by Cigna & Tapete (2021). Nezahualcoyotl sank faster in 2020 than in 2019 (-225.7 against
  -204.8 mm/yr LOS, a 21 +/- 6 mm/yr change), so its linear rate is a two-year average
  ([details](docs/validation.md#checks-on-the-named-points-and-the-map)).
- **Historic centre.** -89 +/- 4.5 mm/yr vertical (95 %, 1.96 x the larger of the formal and bootstrap sigma, noise
  only). Cigna & Tapete's "up to -88 mm/yr" is a 2014-2020 maximum from an ascending + descending decomposition;
  ours is a 2019-2020 median within 250 m from one ascending track divided by the up component of the line of sight.
- **Peaks are lower than published.** Peak (minimum of a 5 x 5 median-filtered map) inside 2.5-3.5 km discs:
  Nezahualcoyotl -320.4 mm/yr vs -387 published, airport / Venustiano Carranza -295.4 vs -320, Iztapalapa -248.3 vs
  -391. Gap pixels and the coherence mask do not explain the gap, and the 1-year pairs change the disc peaks by
  only 4-21 mm/yr. 5 cm/yr of westward motion would make our vertical about 49 mm/yr less negative: about the
  Nezahualcoyotl gap (67 mm/yr) and more than the airport one (25 mm/yr), but a third of Iztapalapa's (143 mm/yr),
  which stays unexplained. Without a second viewing geometry or GNSS the comparison cannot separate network effects
  from horizontal motion ([details](docs/published_comparison.md)).
- **The extreme tail is mostly gap pixels.** Of the 154 pixels at or beyond the 0.1 % quantile, 69.5 % have gaps in
  their own network, against 13 % of all pixels. Every one of the 1,114 pixels faster than +20 mm/yr (uplift, up to
  +141 mm/yr) is a gap pixel; without gap pixels the map runs from -432 to +9.8 mm/yr (`v_vert_tail` in
  `results/runs/primary_fit.json`), so a few no-gap pixels are still well beyond the 0.1 % quantile. The histogram
  below shows all pixels, so quote the no-gap values for extremes; the map under it hatches the gap pixels.
- **1-year pairs and phase bias.** One fringe is 27.7 mm of LOS motion; at -190 mm/yr a 1-year pair spans about 7,
  and against the short-pair prediction only 18 % of the pixels faster than 150 mm/yr LOS round to 0 fringes (96 %
  of stable pixels do). Including these pairs moves Nezahualcoyotl from -305 to -271 mm/yr, so they are left out.
  The short pairs may instead under-read fast subsidence by about 2 mm/yr LOS. A bias per pair span fitted to the
  249 loop closures adds +1.5 to +2.4 mm/yr LOS at a pixel without gaps (formal sigma 1.1-2.2, `results/phase_bias.json`),
  but closures cannot see a bias that grows in proportion to the span, and vegetated pixels are not covered
  ([details](docs/annual_pairs.md)).
- **Seasonal terms and the stable hill.** Above about 2400 m the seasonal amplitude is mostly stratified atmosphere
  (about 2 mm with GACOS), and it depends on the reference window, so only differences between nearby places are
  meaningful. Sierra de Guadalupe, which is not the reference, moves -6 +/- 6.5 mm/yr vertical (95 %).
- **Uncertainty.** The sigmas are a few mm/yr and describe temporal noise only. The raw block bootstrap reads low on
  98 epochs (0.87 of the true sigma for white noise with 10-epoch blocks) and is divided by that ratio. Residuals of
  the four point series are correlated by 0.63-0.87, so relative rates are better constrained than per-pixel sigmas
  suggest, while an error common to the whole map does not average out ([details](docs/uncertainty.md)).

![Histogram of the approximate vertical velocity of all 153,099 pixels](docs/images/velocity_histogram.png)

*All 153,099 pixels, gap pixels included, out to the data maximum (log count axis).*

![Approximate vertical velocity of the pixels without network gaps, gap pixels hatched](docs/images/velocity_map_gaps.png)

*The map to read extremes from: only the 133,145 pixels whose own network has no gaps are coloured; the 19,954 gap
pixels (13 %, including the airport; `pixels_with_gaps` in `results/runs/primary_process.json`) are hatched.*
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
`results/runs/*.json`. Details of every check: [docs/validation.md](docs/validation.md).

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
  formal sigma); on the 13 % with gaps by 36-39 mm/yr, but 95 % of these changes are within 1.5 of the pixel's own
  formal sigma. The Guadalupe window shifts the whole field by 6.9 mm/yr, so it is probably not fully stable.
- *Network.* Adding the 1-year pairs is the largest effect found. Dropping the 6-day pairs changes little but also
  removes most loops (36 left), so that run is less well checked.
- *Atmosphere.* GACOS lowered the phase scatter in only 55 % of interferograms and raised the median residual std
  about the model from 11.7 to 13.2 mm; it removes stratified delay in the hills (above 2400 m) but does not improve
  the bowl rates, so it stays out of the primary run. Hill-zone seasonal amplitudes and stability checks should be
  read from `gacos_on`. Whether to switch the primary run to GACOS is open.
- *Loop closure.* 250 loops; one dropped two pairs; 0.02 % of pixel-pair values were nulled; median RMS closure of
  the remaining 249 loops is 0.13 rad (95th pct. 0.44 rad). 8 pairs are in no loop.
- *Tests* (`tests/`): on synthetic stacks, known velocity and seasonal terms are recovered with calibrated formal
  errors, the free-offset fit is unbiased across gaps, an injected 2 pi error is found in the right pair, and the
  full chain with injected errors recovers velocity to < 1 mm/yr RMS. Download retries, the pair selection and the
  run definitions are tested too.

## Quick start

Prerequisites: Python 3.11 or newer (`python3.11` on the PATH, or pass `PYTHON=...`), `make`, git, about 1 GB of free
disk for `make all` (0.72 GB stored; nothing for `make test`), internet access to the public LiCSAR server for the data step.
No Docker, GPU, account or token. Tested on macOS (Apple M3 Pro, arm64) and in CI on Ubuntu with Python 3.11.

```bash
git clone https://github.com/david-jeczmionek/insar-subsidence-timeseries.git
cd insar-subsidence-timeseries
make venv PYTHON=python3.11   # venv in .venv with the pinned numpy, matplotlib, rasterio, pytest, ruff
make test                     # synthetic stacks and committed results, no download, a few seconds (what CI runs)
make lint                     # ruff check and format check
make all                      # fetch -> process -> fit -> sensitivity -> validate -> figures
```

`make venv` installs the versions in `requirements-lock.txt`; CI installs the same versions and runs `make test`.
`make test-data` runs the tests marked `data`, which check the run outputs in the data folder after `make all`.
`make all` reads about 1.1 GB of
compressed TIFF blocks (`results/download_summary.json`) from the public LiCSAR server and stores 0.34 GB of AOI crops
plus about 0.38 GB of per-run arrays in `~/data/insar-subsidence-timeseries/` (override with `INSAR_TS_DATA`). The
download took more than an hour for the author and is the slow step, because the server delivers a few tens of kB/s per
connection (`make fetch` opens 4 in parallel). It is resumable: rerun `make fetch` after an interruption. On cached crops the other stages rewrite
`results/` and `docs/images/`.

### Reproducing the results

| Result | Command | Time (3 threads) | Needs |
|---|---|---|---|
| Unit and synthetic-chain tests | `make test` | a few seconds | nothing |
| LiCSAR crops, `results/download_summary.json`, `network_pairs.csv` | `make fetch` | more than 1 h | 1.1 GB download, 0.34 GB disk |
| Named-point table, velocity map, AOI table (`results/points.csv`, `runs/primary_fit.json`) | `make process fit` | about 90 s | cached crops |
| Sensitivity table (`results/sensitivity.csv`, `runs/*.json`) | `make sensitivity` | about 90 s per short-pair run; `with_annual` and `gacos_on` take longer | cached crops |
| Validation numbers (`results/validation.json`, 1-year-pair check, loop closure) | `make validate` | a few minutes | cached crops |
| GeoTIFFs (COG, EPSG:4326) of `v_los`, `v_vert`, both sigmas, `n_gap` and `mask` in `runs/primary/geotiff/` of the data folder | `make export` | seconds | `make process fit` |
| Phase-bias experiment (`results/phase_bias.json`) | `make phase-bias` | seconds | `make process fit` |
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
  common.py               JSON output, rounding, crop grid, site masks
  stage_fetch.py          fetch stage: crops, coverage checks, pair selection
  runs.py                 run specifications (network variant, reference, corrections), stack loading
  stage_process.py        process stage: loop closure and SBAS inversion per run
  stage_fit.py            fit stage: trajectory model, maps, AOI summary, point series
  sensitivity.py          sensitivity runs, one changed choice each
  validation.py           network summary, 1-year-pair cycle check, GACOS and stripe checks, published rates
  pipeline.py, analysis.py  re-export the stage modules under their earlier names
  phase_bias.py           velocity effect of a span-dependent phase bias fitted to the loop closures
  export.py               cloud-optimised GeoTIFF export (velocity, sigma, n_gap, mask)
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
  accumulates in the long-term rate; the checks here put the part that loop closures and the 1-year pairs can see
  at a few mm/yr LOS for the median pixel, not covering every land cover. A bias proportional to the pair span is
  invisible to loop closures. No bias correction is applied. 10 epochs that have only 1-year pairs are not used.
- **Gaps in a pixel's network.** 13 % of the pixels, including the airport point, have intervals no valid pair
  spans (median 48 days in total); each such interval gets a free offset, so their velocity rests on the connected
  pieces of the series. The median formal sigma (LOS) is 2.2 mm/yr without gaps, 3.5 with one, 4.1 with 2-3, 7.8
  with 4-6 and 16.2 mm/yr with 7 or more (4 % of the pixels; `sigma_formal_median_by_gap_count`). They stay in the
  maps and AOI statistics, so the extreme tails of the velocity distribution are dominated by them (see
  [What the numbers say](#what-the-numbers-say)). Per-pixel counts (`n_gap`, `gap_days`, `uncovered`) are in
  `timeseries.npz`, which `make process` writes to the data folder
  (`$INSAR_TS_DATA/078A_07049_131313/runs/<run>/`, default `~/data/insar-subsidence-timeseries/`), not to the
  repository.
- **Vertical is an approximation.** With the LOS unit vector (E, N, U) = (-0.69, -0.13, 0.71),
  `d_LOS / U = d_up - 0.98 d_east - 0.18 d_north`, so the +/-5 cm/yr east-west motion reported inside the bowls
  would bias the vertical by up to about 5 cm/yr (eastward motion reads as extra subsidence).
- **No GNSS comparison.** Absolute accuracy is not established; the comparison is with published InSAR only, mostly
  for a different period.
- **Coherence gaps.** 24 % of the frame footprint in the AOI has no result, mostly the Texcoco lake-bed, farmland
  and forest. Subsidence is fast on the lake-bed and the south-east farmland, so peak rates are underestimates of
  the true peak.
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
