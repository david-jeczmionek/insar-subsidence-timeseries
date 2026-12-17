# Method in full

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
   1-year-pair cycle check ([annual_pairs.md](annual_pairs.md)). Pairs whose AOI is less than 80 % unwrapped (partial
   acquisitions) are rejected (28 pairs) and the selection is repeated without
   them, so replacements are picked up (`insar_ts/network.py`,
   `stage_fetch.fetch`). The primary network (`[network] primary = "short_only"`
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
   in the primary run (see [Limitations](../README.md#limitations)). The primary run handles atmosphere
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
   pixels (15 % of those faster than 150 mm/yr LOS) have at least one
   interval that none of their valid pairs spans, with a median of 48 days
   bridged in that way (36 days in the fast pixels). A bridged increment is
   not data, so the set of uncovered intervals is saved per pixel
   (`uncovered` in `timeseries.npz`, written to the data folder,
   `$INSAR_TS_DATA/078A_07049_131313/runs/<run>/`, not committed) and the
   trajectory fit gives each one a
   free offset (step 9). Pixels with the same pattern of valid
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
   motion; see [Limitations](../README.md#limitations).
9. **Trajectory model** (`insar_ts/model.py`). Per pixel,
   `d(t) = a + v t + A sin(2 pi t) + B cos(2 pi t) + sum_k o_k H(t - t_k)`,
   fitted by weighted least squares, with one free offset o_k for each
   interval the pixel's valid pairs leave uncovered (t_k = first epoch after
   it). The offsets make velocity and seasonal terms depend only on the
   connected pieces of the series, not on the NSBAS line; where the motion
   really is linear across a gap they cost precision. Two consecutive
   uncovered intervals leave an epoch with no pair at all, which the offsets
   fit exactly; the degrees of freedom are n - rank(X). Pixels are grouped by
   their set of uncovered intervals (9,474 designs in the primary run). Epoch
   weights are 1/sigma_e^2, where sigma_e is the outlier-resistant spatial spread of OLS
   residuals at that epoch over the pixels without gaps (one atmospheric
   screen per epoch). Formal covariance is (X^T W X)^-1 scaled by the weighted
   residual variance (weights are known only up to a factor, so the residuals
   set the scale). Velocity uncertainty is also estimated with the circular
   block bootstrap (Politis & Romano 1992), a variant of the moving-block
   bootstrap (Kunsch 1989): residuals scaled by sqrt(weight) are resampled in
   blocks of 60 days (10 epochs) wrapped around the end of the series, put
   back on the fitted trajectory with the weight of the target epoch, and
   refitted; 500 replicates per pixel. This keeps temporal correlation shorter
   than a block. The raw bootstrap reads low even for white noise (see
   [uncertainty.md](uncertainty.md)), so it is divided by its exact white-noise expectation
   for the same epochs, weights, design and block length (computed per design,
   no Monte Carlo). The calibrated value equals the true sigma for white noise
   and exceeds the formal one for noise positively correlated within a block;
   for correlation longer than a block it is still too low.
   In the time-series figure the dark band is the 2.5-97.5 % range of the
   fitted curve over 2000 such replicates of the point series, calibrated the
   same way at every time (uncertainty of the fit), and the light band adds
   the residual scatter of an epoch with average weight (where a single new
   epoch is expected to fall). For a point, every interval uncovered in any of
   its pixels gets an offset (grey in the figure). Neither band includes
   reference, network or unwrapping errors.

