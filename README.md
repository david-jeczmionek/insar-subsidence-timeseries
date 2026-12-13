# Mexico City subsidence from open Sentinel-1 InSAR (SBAS time series)

Ground-motion time series and velocities for Mexico City from open Sentinel-1
InSAR products: 299 COMET LiCSAR interferograms (106 epochs, January 2019 to
December 2020, ascending track 78) inverted per pixel with a small-baseline
(SBAS/NSBAS) least-squares scheme written from scratch, after coherence masking
and loop-closure removal of unwrapping errors, then fitted with a linear +
seasonal model with formal and block-bootstrap uncertainties. The subsidence
bowl is recovered at up to about 34 cm/yr vertical (0.1 % quantile of
145,202 pixels at about 100 m), 334 km2 of the area sinks faster than
10 cm/yr, and the historic-centre rate (-89 mm/yr) matches the published
Sentinel-1 value for the Cathedral (-88 mm/yr, Cigna & Tapete 2021). Peaks in
Nezahualcoyotl and Iztapalapa are 7 and 16 cm/yr lower than published (see
"What the numbers say").

| Named point (median of pixels within 250 m) | v_LOS [mm/yr] | sigma formal / bootstrap [mm/yr] | v_vertical approx. [mm/yr] | seasonal amplitude LOS [mm] | R^2 |
|---|---|---|---|---|---|
| Cd. Nezahualcoyotl | -190.6 | 3.3 / 5.9 | -270 | 6.2 | 0.98 |
| Airport (AICM) | -190.8 | 1.8 / 1.7 | -269 | 4.9 | 0.99 |
| Historic centre (Cathedral) | -63.1 | 1.5 / 1.3 | -89 | 7.0 | 0.95 |
| Sierra de Guadalupe (hills, stability check) | -4.1 | 2.3 / 1.6 | -6 | 13.5 | 0.34 |

| Whole AOI (99.30-98.85 W, 19.20-19.65 N) | value |
|---|---|
| Pixels with a time series | 145,202 of 201,423 in the frame footprint (72 %) |
| Vertical velocity, 0.1 % / 1 % quantile | -338 / -282 mm/yr |
| Area sinking faster than 100 / 200 mm/yr (vertical) | 334 / 128 km2 |
| Median velocity sigma, formal / block bootstrap (LOS) | 2.1 / 1.8 mm/yr |
| Largest systematic effect found (network choice, 95th pct. of change) | 34 mm/yr |

Sources: `results/points.csv`, `results/runs/primary_fit.json`,
`results/sensitivity.csv`. Positive = towards the satellite / up; the reference
is the Pedregal lava field (Ciudad Universitaria).

![Velocity map](docs/images/velocity_map.png)

![Point time series](docs/images/point_timeseries.png)

![Uncertainty and model diagnostics](docs/images/sigma_seasonal_r2_maps.png)

![Velocity histogram](docs/images/velocity_histogram.png)

![Network](docs/images/network.png)

![Loop closure](docs/images/loop_closure.png)

![Sensitivity](docs/images/sensitivity.png)

## What the numbers say

- **The bowl and its edges.** Subsidence above 10 cm/yr covers the eastern
  lacustrine plain: airport, Nezahualcoyotl, Iztapalapa, Ecatepec in the north
  and Xochimilco-Tlahuac-Chalco in the south. The western hills are stable to a
  few mm/yr, and small volcanic hills inside the bowl (e.g. Penon de los Banos,
  the stable spot just west of the airport) stand out as stable "islets", as
  described by Cigna & Tapete (2021). Time series at the fast points are
  close to linear (R^2 0.98-0.99): about 38 cm of motion away from the
  satellite in two years.
- **Historic centre.** -89 +/- 4 mm/yr vertical (95 %, 1.96 x the larger of the
  formal and bootstrap sigma), the
  same as the -88 mm/yr Cigna & Tapete (2021) report for the Metropolitan
  Cathedral for 2014-2020.
- **Peaks are lower than published.** Peak (minimum of a 5 x 5 median-filtered
  map) inside 3-3.5 km discs: Nezahualcoyotl -316 mm/yr vs -387 published,
  airport / Venustiano Carranza -293 vs -320, Iztapalapa -228 vs -391. Likely
  reasons, none tested here: the fastest pixels in former lake-bed and farmland
  fail the coherence mask (grey areas in the map) so the peak is not sampled;
  the discs only approximate the boroughs; the published values are 3D
  decompositions (ascending + descending), ours assume purely vertical motion;
  and the periods differ (2014-2020 vs 2019-2020). The network test below adds
  a further 35 mm/yr of doubt in Nezahualcoyotl.
- **Stable hill check.** Sierra de Guadalupe, which is not the reference,
  moves -6 +/- 6 mm/yr vertical (95 %) relative to the Pedregal reference. Its
  13 mm seasonal LOS amplitude is the largest of the four points and is at the
  noise level of a single epoch (residual std about 12 mm); GACOS lowers it
  only to 12 mm, so it is either residual atmosphere or real seasonal motion of
  the hill relative to the lava field. The model explains little there
  (R^2 0.34), which is expected when there is no trend.
- **Uncertainty: formal vs bootstrap.** Residuals of the SBAS time series are
  close to white (lag-1 autocorrelation 0.005, lags 2-3 about -0.07), so the
  60-day block bootstrap gives sigmas slightly *below* the formal ones over most
  of the AOI (median ratio 0.85; 1.0 for one-epoch blocks, 0.81 for 120-day
  blocks, `bootstrap_diagnostics` in `primary_fit.json`). In the fastest area
  the ratio rises above 1.5 (Nezahualcoyotl: 5.9 vs 3.3 mm/yr) because the
  motion there is not exactly linear + seasonal. Both sigmas are a few mm/yr,
  far below the systematic effects in the next point, so they understate the
  real error of the velocity.
- **Where it fails.** (1) Loss of coherence: 28 % of the frame footprint in the
  AOI, mostly the Texcoco lake-bed, farmland and forest, has no result. (2) The
  1-year pairs: 10 of the 40 annual pairs selected were dropped by loop closure
  and 13 of the remaining 30 sit in no loop, so their unwrapping cannot be
  checked; removing them changes vertical velocities by 34 mm/yr at the 95th
  percentile, almost all of it in the deforming area (in Nezahualcoyotl -305
  instead of -270 mm/yr), close to one 27.7 mm fringe per year in LOS, which
  points to cycle errors in the 1-year pairs that loop closure cannot see. (3) Vertical numbers inherit the no-horizontal-motion assumption.

## Method

All processing after the download is written here with numpy/scipy; no
LiCSBAS or MintPy code is used. Where the approach follows LiCSBAS
(Morishita et al. 2020) this is said explicitly.

1. **Input.** COMET LiCSAR (Lazecky et al. 2020) geocoded, unwrapped
   interferograms (`*.geo.unw.tif`, radians) and coherence (`*.geo.cc.tif`)
   for Sentinel-1 frame `078A_07049_131313` (ascending track 78, incidence
   about 45 deg over the city). Each file is 2868 x 2730 pixels at 0.001 deg;
   only the 450 x 450 pixel AOI window (99.30-98.85 W, 19.20-19.65 N) is read,
   with GDAL `/vsicurl/` windowed reads. 243 of the downloaded unwrapped files
   carry a geotransform off by half a pixel; the arrays are on the same grid
   (checked on valid-data edges), so every file is cut by the pixel window of
   the frame grid and the geotransform is only checked to within one pixel.
2. **Network.** From the 757 pairs LiCSAR has processed in 2019-2020, each
   epoch is connected to its next three epochs (6/12/18 days while
   Sentinel-1A and 1B were both flying) and every epoch that has them gets the
   two available pairs closest to one year (+/- 24 days). Pairs whose AOI is
   less than 80 % unwrapped (partial acquisitions) are rejected (28 pairs) and the selection is repeated without them, so
   replacements are picked up (`insar_ts/network.py`, `pipeline.fetch`).
   Result: 312 pairs, 108 epochs, one connected component.
3. **Masking.** Pixels with coherence < 0.25 in an interferogram are set to NaN
   in that interferogram. After loop closure a pixel is kept if it is valid in at
   least 70 % of the interferograms.
4. **Atmosphere.** LiCSAR publishes GACOS (Yu et al. 2018) slant delays for
   every epoch of this frame (`epochs/*/*.sltd.geo.tif`, radians). The
   correction subtracts `sltd(secondary) - sltd(primary)` from each
   interferogram (LiCSAR phase is proportional to the range change
   secondary - primary). It is applied in the `gacos_on` sensitivity run, not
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
   Doin et al. 2011, as in LiCSBAS); pixels with gaps are counted and reported.
   Pixels with the same pattern of valid interferograms share one normal matrix,
   so the solve is done once per pattern.
8. **LOS to vertical.** Phase is converted to LOS displacement with
   `d = -phase * lambda / (4 pi)` (positive = towards the satellite, LiCSBAS
   convention). The vertical approximation is `d_LOS / U`, with U the up
   component of the LiCSAR LOS unit vector (cos of the incidence angle,
   about 0.71 here). This assumes no horizontal motion; see Limitations.
9. **Trajectory model** (`insar_ts/model.py`). Per pixel,
   `d(t) = a + v t + A sin(2 pi t) + B cos(2 pi t)` (optional step), fitted by
   weighted least squares. Epoch weights are 1/sigma_e^2, where sigma_e is the
   robust spatial spread of OLS residuals at that epoch (one atmospheric screen
   per epoch). Formal covariance is (X^T W X)^-1 scaled by the weighted residual
   variance. Velocity uncertainty is also estimated with a moving-block
   bootstrap over epochs (Kunsch 1989): standardised residuals are resampled in
   circular blocks of 60 days, which keeps short-range temporal correlation.
   Time-series bands at the named points come from 2000 bootstrap replicates of
   the full parameter vector.

## Validation

Raw numbers: `results/validation.json`, `results/sensitivity.csv`,
`results/runs/*.json`.

**Published rates.**

| Quantity (vertical, mm/yr) | Cigna & Tapete (2021), 2014-2020 | This repo, 2019-2020 | Difference |
|---|---|---|---|
| Peak, Nezahualcoyotl | -387 | -316 | +71 |
| Peak, G.A. Madero / V. Carranza (airport disc) | -320 | -293 | +27 |
| Peak, Iztapalapa | -391 | -228 | +163 |
| Metropolitan Cathedral (historic centre) | up to -88 | -89 | -1 |

Cigna & Tapete (2021) used more than 300 Sentinel-1 IW scenes from 2014-2020,
parallel SBAS and ascending + descending decomposition; they report vertical
peaks of -38.7 cm/yr (Nezahualcoyotl), -32.0 cm/yr (Gustavo A. Madero and
Venustiano Carranza), -39.1 cm/yr (Iztapalapa), up to -8.8 cm/yr at the
Cathedral, east-west rates up to +/-5 cm/yr inside the bowls, and GPS RMSE of
0.9 cm (MMX1, lacustrine) and 0.6 cm (TNGF, volcanic rock). Chaussard et al.
(2014) found linear vertical rates above 30 cm/yr in Mexico City from 2007-2011
ALOS (L-band) data converted with dv = dLOS / cos(34.3 deg), with about 1 cm/yr
precision; our AOI maximum (0.1 % quantile -338 mm/yr) is in the same range.
No GNSS data were used here.

**Sensitivity** (each run changes one choice; differences are vertical
velocity on common pixels relative to the primary run):

| Run | Change | Median offset | 95th pct. of change after offset | Nezahualcoyotl / Airport / Centre / Guadalupe |
|---|---|---|---|---|
| primary | Pedregal reference, no GACOS, short + 1-year pairs (299) | 0 | 0 | -270 / -269 / -89 / -6 |
| ref_lomas | reference on western hills | -0.1 | 3.3 | -269 / -266 / -88 / -6 |
| ref_guadalupe | reference on Sierra de Guadalupe foothills | +5.1 | 4.5 | -266 / -254 / -84 / 0 |
| short_only | 1-year pairs removed (270 pairs) | -0.5 | 33.9 | -305 / -270 / -89 / -6 |
| no_6day | 6-day pairs removed (231 pairs) | +0.2 | 5.0 | -273 / -275 / -89 / -5 |
| gacos_on | GACOS correction applied to all 312 pairs | +4.1 | 7.4 | -265 / -263 / -86 / +2 |

- *Reference.* Moving the reference between the two western/southern hill
  sites changes velocities by less than 4 mm/yr; the Sierra de Guadalupe
  foothill window shifts the field by 5 mm/yr and the airport by 15 mm/yr,
  so that window is probably not fully stable or a spatial ramp is present.
- *Network.* Dropping the 6-day pairs (most prone to the short-pair phase bias
  of C-band) changes little, and the median loop closure is within
  +/-0.07 rad (0.3 mm) in every loop-length class (`loop_bias_median_rad_by_long_leg_days`
  in `results/runs/primary_process.json`). Dropping the 1-year
  pairs is the largest effect found (see "Where it fails").
- *Atmosphere.* GACOS (published by LiCSAR for all 108 epochs) lowered the
  phase scatter in only 55 % of interferograms (median std 3.89 to 3.82 rad,
  a metric dominated by deformation), raised the median time-series residual
  std from 11.8 to 13.2 mm and the median bootstrap sigma from 1.8 to
  2.1 mm/yr, and reduced the median seasonal amplitude from 6.8 to 5.8 mm.
  GACOS was left out of the primary run before these numbers existed (see
  Limitations), and they do not argue for putting it back. The per-epoch
  weights of the model fit are the other atmospheric measure: epochs with a
  large atmospheric screen are down-weighted.
- *Loop closure.* 270 loops; 10 had RMS closure above 1.5 rad or more than
  10 % of pixels off by a cycle, which dropped 13 pairs (10 of them 1-year
  pairs). After that, 0.1 % of pixel-pair values were nulled as local
  unwrapping errors. 19 pairs (13 of them 1-year pairs) are in no loop and
  could not be checked.
- *Synthetic tests* (`tests/`): known velocity and seasonal terms recovered
  with calibrated formal errors; exact recovery with 10 % random holes
  wherever a pixel's network stays connected; a
  disconnected network bridged by the temporal constraint; an injected 2 pi
  error found in the right pair and pixels; and the full chain with injected
  errors recovers velocity to < 1 mm/yr RMS.

## Quick start

```bash
git clone <this repo> && cd insar-subsidence-timeseries
make venv            # Python >= 3.11 venv with numpy, scipy, matplotlib, rasterio, pytest
make test            # synthetic-stack tests (no download)
make all             # fetch -> process -> fit -> sensitivity -> validate -> figures
```

`make all` reads about 1.1 GB of compressed TIFF blocks (interferograms
0.82 GB, GACOS 0.27 GB, metadata 0.02 GB; `results/download_summary.json`) from
the public LiCSAR server and stores 0.33 GB of AOI crops in
`~/data/insar-subsidence-timeseries/` (override with `INSAR_TS_DATA`). Here the
download took more than an hour because of the slow server; processing, fit,
six sensitivity runs and figures take a few minutes on 3 CPU threads.
Every processing choice is in `config/mexico_city.toml`. No account or token is
needed.

## Repository layout

```
config/mexico_city.toml   frame, AOI, period, thresholds, reference windows, named points
insar_ts/
  licsar.py               LiCSAR directory listing and link resolution (JASMIN / CEDA)
  download.py             /vsicurl/ windowed reads on the frame grid, resumable
  network.py              pair selection, SBAS design matrix, loops, gaps, components
  loops.py                loop closure statistics and pixel-wise nulling
  inversion.py            NSBAS inversion, solved per validity pattern
  model.py                linear + seasonal WLS, formal and block-bootstrap uncertainty
  pipeline.py             fetch / process / fit stages
  analysis.py             sensitivity runs, comparison with published rates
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
- **Vertical is an approximation.** One viewing geometry cannot separate
  vertical from east-west motion. `d_vert = d_LOS / cos(theta)` with
  theta about 45 deg; the LOS east component is -0.69, so the +/-5 cm/yr
  east-west motion reported inside the bowls would bias the vertical estimate
  by up to about 5 cm/yr there.
- **1-year pairs are only partly checked** (see above); the velocity in the
  fastest area depends on whether they are kept (35 mm/yr in Nezahualcoyotl).
- **No GNSS comparison.** Station time series for Mexico City were not used,
  so absolute accuracy is not established; the comparison is with published
  InSAR only, for a different period.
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
  Licence CC BY 4.0. LiCSAR contains modified Copernicus Sentinel data
  2019-2020 analysed by the Centre for the Observation and Modelling of
  Earthquakes, Volcanoes and Tectonics (COMET).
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
products carry the CC BY 4.0 attribution above.
