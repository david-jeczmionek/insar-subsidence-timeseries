# The 1-year pairs and short-pair phase bias

**Why the 1-year pairs are not in the primary run.** One fringe (2 pi) is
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
[figure](images/annual_pair_residuals.png)). On stable pixels (|v_LOS| < 20 mm/yr) 96 % of the
differences round to 0 fringes. On the 11,227 pixels that subside faster
than 150 mm/yr in LOS only 18 % round to 0, 43 % to +1, 34 % to +2 and 3 %
to +3 fringes, 88 % lie within a quarter fringe of a whole number, and
almost all non-zero ones mean less subsidence in the 1-year pair. A phase
bias in the short pairs would not come in whole fringes, so these are
unwrapping errors. Including the 1-year pairs makes the velocity in those
pixels 18.6 mm/yr LOS less negative (median) and moves the Nezahualcoyotl
point from -305 to -271 mm/yr vertical; on stable pixels the two runs agree
(median difference -0.1 mm/yr). That is much more than any other effect
found, so the project switched the primary run to the short pairs and kept
the old network as the `with_annual` sensitivity run. The cost: 10 epochs
that have only 1-year pairs drop out (98 instead of 108 selected epochs),
pixels whose network has gaps go from 7 % to 13 %, and nothing in the
network spans more than 48 days.

**Phase bias of short pairs ("fading signal").** Multilooked interferograms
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
velocities by 2.5 mm/yr (95th pct.) and the named points by less than
1 mm/yr (`no_6day` in the sensitivity table). (3) The median loop closure is
within +/-0.07 rad (0.3 mm) in every loop class from 12 to 42 days. That is
small per loop, but such closures add up along the 60 or so 6-day steps of
a year (0.02 rad per step would be about 5 mm). (4) To put a number on it,
a phase bias per pair span (6 to 48 days) was fitted to the mean closures of
all 249 loops and pushed, as if every interferogram carried it, through the
same inversion and trajectory fit as the data (`results/phase_bias.json`,
`make phase-bias`, `insar_ts/phase_bias.py`). At a pixel without network gaps
it adds +2.4 mm/yr LOS (+3.4 mm/yr vertical) if the 48-day pairs are taken as
unbiased, as in the fading-signal picture, and +1.5 mm/yr LOS (+2.1 vertical)
for the smallest bias that fits; positive means the bias would make subsidence
read slower. The formal sigmas, 2.2 and 1.1 mm/yr, treat the loops as
independent and are a lower bound, so neither value is clearly different from
zero. The fit removes little of the closure scatter (RMS 0.116 to 0.112 rad).
The sign and size match (1), which was measured on the fast pixels only. What
loop closures cannot see at all is a bias that grows in proportion to the pair
span: it closes to zero in every loop but adds straight to the velocity (0.01
rad per 6 days of span would be 2.7 mm/yr). So the closures limit the part of
the bias that varies with span to a few mm/yr; they do not limit the rest. In
the velocity map the coherent pixels lie mostly in
the built-up city, while the farmland, lake-bed and forest are largely
masked ([Limitations](../README.md#limitations)), so these medians say little about vegetated
pixels, which Maghsoudi et al. (2022) found more biased.

