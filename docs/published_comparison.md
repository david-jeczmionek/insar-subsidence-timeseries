# Published-rate comparison and peaks

**Peaks are lower than published.** Peak (minimum of a 5 x 5 median-filtered
map) inside 2.5-3.5 km discs: Nezahualcoyotl -320.4 mm/yr vs -387 published,
airport / Venustiano Carranza -295.4 vs -320, Iztapalapa -248.3 vs -391. What
was checked: inside the discs 96-99 % of pixels have a result, so the
coherence mask is not the reason there; leaving out the pixels whose network
has gaps moves the peaks by less than 3 mm/yr (`areas_no_gap_pixels` in
`results/validation.json`); the 1-year pairs change the disc peaks by
4-21 mm/yr depending on the statistic (Nezahualcoyotl: 4 for the filtered
minimum, 20 for the 1st percentile; table below) and the
Nezahualcoyotl point by 34 mm/yr, because the disc minimum picks the pixels
the 1-year unwrapping errors happened to miss; and for 2019-2020 alone Cigna &
Tapete still report about -3.0 cm/month (-36 cm/yr) over most of
Nezahualcoyotl, so the different period does not explain the gap either.
Not checked: the discs only approximate the boroughs (part of eastern
Iztapalapa, towards the Sierra de Santa Catarina, is outside its disc), and
the published values are vertical components from two viewing geometries,
while ours assume no horizontal motion. That assumption alone can produce
the Nezahualcoyotl gap: with `d_LOS / U = d_up - 0.98 d_east - 0.18 d_north`
([Limitations](../README.md#limitations)), westward motion of 5 cm/yr, the
size of the east-west rates Cigna & Tapete report inside the bowls, makes our
vertical about 49 mm/yr less negative, against a Nezahualcoyotl gap of
55 mm/yr (point vs their 2019-2020 value) to 67 mm/yr (disc peak vs
2014-2020) and an airport-disc gap of 25 mm/yr. It does not produce the
Iztapalapa gap of 143 mm/yr (filtered minimum), about three times as large.
That gap is not explained here; the disc missing part of eastern Iztapalapa
is one candidate, not checked. Without a second viewing geometry or GNSS the
comparison cannot separate network effects from horizontal motion.


| Quantity (vertical, mm/yr) | Cigna & Tapete (2021), 2014-2020 | This repo, 2019-2020: filtered min. / 1st pct. | Difference (filtered min.) | With 1-year pairs (`with_annual`): filtered min. / 1st pct. |
|---|---|---|---|---|
| Peak, Nezahualcoyotl | -387 | -320.4 / -314.2 | +66.6 | -316.0 / -294.3 |
| Peak, G.A. Madero / V. Carranza (airport disc) | -320 | -295.4 / -290.2 | +24.6 | -290.8 / -286.3 |
| Peak, Iztapalapa | -391 | -248.3 / -235.0 | +142.7 | -227.7 / -224.4 |
| Metropolitan Cathedral (historic centre) | up to -88 | -88.85 (point) | -0.85 | -88.6 (point) |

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
filter in a disc (and, less sensitive to single pixels, the 1st percentile of
the disc), theirs the borough maximum. Chaussard et al. (2014) found
linear vertical rates above 30 cm/yr in Mexico City from 2007-2011 ALOS
(L-band) data, converted with the same single-geometry approach
(dv = dLOS / cos(34.3 deg)) and about 1 cm/yr precision; our 0.1 % quantile
(-351 mm/yr) is in that range. The paper calls 34.3 deg the ALOS incidence
angle (section 4.1); it is the off-nadir angle of PALSAR's fine-beam modes
(ESA Earth Online, "PALSAR Overview"), and the incidence angle at the ground
is larger because of Earth curvature, so their conversion gives somewhat
smaller vertical rates than one with the incidence angle would. No GNSS data
were used here.

Sources checked: the Cigna & Tapete (2021) values above are those of the
paper's abstract (also in CNR's publication record); the full text was not
available, so the borough boundaries behind their peaks were not checked.
The Chaussard et al. (2014) values are from the abstract and sections 4.1-4.2
of the paper.

