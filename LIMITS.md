# LIMITS: what this study does NOT show

Written by the Sceptic after the full run (2026-11-28). Most important first. "Tested" means
it is in results/; everything else is outside what the numbers support.

## 1. Surface temperature equals the air temperature (ASSUMPTION, PLAN Part C)
Every case in results/ uses Ts = the profile's lowest-level air temperature. The split window
is *trained* over Ts = Tair -5 to +15 K but *evaluated* only at Ts = Tair. With Ts = Tair the
surface and the warm lower atmosphere nearly cancel, so the water-vapour error of the
single-band physical methods comes out small. It is not the minimum: for a surface a few K
colder than the air (night) it is smaller still, and for a warmer (daytime) surface it is much
larger. The sensitivity run (results/sensitivity_surface_temperature*.{csv,json}) confirms
this. A spot check (Sceptic, on the stored
atmosphere nodes, soil loam) showed:
- **LWIR single band, tropical, w = 3 g/cm2:** the ±20 % water-vapour error is 0.7 K at
  Ts = Tair, 1.9 K at Tair + 10 K and 3.0 K at Tair + 20 K. At w = 5 it is 3.6, 6.8 and 9.7 K.
  At night (Tair - 5 K) it falls to 0.1 K at w = 3 and 1.9 K at w = 5. So the "about 3 g/cm2"
  threshold for LWIR holds only for Ts close to Tair. For a daytime surface 10 K warmer than
  the air, the threshold drops to about 2 g/cm2 or less.
- **MWIR by day:** reflected sunlight matters less when the surface is warmer, because B(Ts)
  is larger. The emissivity error per 0.01 falls from 1.1-1.5 K at Ts = Tair to 0.6-1.0 K at
  Tair + 10 K. Daytime surfaces are usually warmer than the air, so the result "MWIR by day
  never meets 1 K at ±0.01" belongs to the Ts = Tair case only. It is not a general statement.
- **MWIR at night:** robust in the same spot check. All terms stay ≤ 0.7 K for Ts from
  Tair - 5 K to Tair + 20 K.

## 2. The only atmospheric error is a ±20 % error in column water vapour
There is no error in the temperature profile, the water-vapour profile shape, aerosol, ozone
or other trace gases, and no uncertainty in the spectroscopy or the continuum. MWIR is the band
least sensitive to water vapour, so the one atmospheric error that *is* modelled flatters
MWIR. That band also has the most unsourced inputs:
- the MWIR transmittance has no external reference (notes/research.md §5a, §6);
- the 4 um self-continuum is poorly constrained (§3b);
- the 3.5-4.1 um band has CH4 near its short edge, the N2 collision-induced absorption, and
  the CO2 4.3 um wing near its long edge, all of which make it sensitive to temperature-profile
  errors that are not modelled.

"MWIR at night has the smallest error" therefore means smallest *under this error model*. It
is not a demonstrated property of MWIR retrievals.

## 3. Emissivity uncertainty is the same absolute ±0.01 or ±0.02 in every band (ASSUMPTION)
- **MWIR.** MWIR emissivity varies much more between surfaces (0.82-0.98 in this library,
  against 0.955-0.991 in LWIR1). It also changes strongly with soil moisture and viewing
  angle, so in practice it is harder to know than LWIR emissivity. MWIR at night costs
  0.18-0.27 K per 0.01. By linear scaling it stays under 1 K only up to roughly ±0.03-0.04;
  that larger uncertainty was not run.
- **Split window, band errors independent (main convention, ASSUMPTION).** Independent errors
  of 0.01 in each band give an error of 0.014 in the band difference Δε. The split window
  weights Δε heavily (about 1.0-1.3 K per 0.01 of Δε at low water vapour), so the emissivity
  term alone is 1.3-1.6 K at w ≤ 2 g/cm2, falling to 0.4 K at w = 5.4. In practice,
  emissivity errors in adjacent LWIR bands are usually strongly correlated, and published
  split-window budgets typically assume a Δε uncertainty of about 0.005. So the independent
  case is a pessimistic bound and the fully correlated case an optimistic bound. Neither is a
  measured error model.
- **Laboratory spectra only.** The emissivities are laboratory directional-hemispherical
  spectra of one sample per surface. Field effects are not included: mixed pixels, canopy
  cavity effects, soil moisture, angular dependence. Grass stands in for a crop canopy
  (ASSUMPTION).
- **Rectangular bands.** Band emissivities are Planck-weighted at 300 K over rectangular
  bands (ASSUMPTION), whatever the actual scene temperature.

## 4. Which atmospheres were actually tested
Points where the scaled water vapour supersaturates any layer below 10 km are computed but
flagged `unphysical`. They are excluded from every fraction, from the dominant-source counts
and from the "max w under 1 K" values. In practice this leaves:

| Profile | Physical points tested |
|---|---|
| Tropical | w = 0.5-5.4 g/cm2 |
| Mid-latitude summer | w = 0.5-3.8 g/cm2 |
| Mid-latitude winter | w = 0.5-1.1 g/cm2 only |
| Sub-arctic winter (257 K) | **none** |

The native sub-arctic winter column is 0.42 g/cm2 and the grid starts at 0.5. So no claim
covers all four profiles, and no claim reaches above 5.4 g/cm2. Above that, results come only
from water vapour scaled into supersaturated profiles.

Cold scenes were tested only for mid-latitude winter (272 K) at low water vapour. As an
indication only, at the unphysical sub-arctic winter point (w = 0.5), MWIR by day costs about
10 K per 0.01 of emissivity, and MWIR at night stays under 0.4 K.

The water-vapour scaling keeps the profile shape and temperature fixed. Real humid and dry
atmospheres differ in shape and in the temperature profile as well.

## 5. Split-window algorithm (fitted in this project)
- **How the coefficients are fitted.** The coefficients come from a locally weighted
  least-squares fit along water vapour (triangular kernel, half-width 0.75 g/cm2), re-fitted
  at any requested w.
- **What the water-vapour error measures.** It is the change in retrieved Ts when the
  coefficients are taken at 0.8w or 1.2w instead of w, so it reflects smooth drift of the
  coefficients. It does not reflect switching between discrete classes as in Wan & Dozier: an
  operational table with discrete classes could give zero error inside a class and a jump at a
  class boundary.
- **No external reference for that error.** At w = 1 g/cm2 the term is 0.02-0.12 K. That is
  larger than Rozenstein et al. (2014), who report < 0.02 K for a 0.2 g/cm2 error. No
  published value exists to check the term at w ≥ 4 g/cm2.
- **Fitted without noise, on these simulations only.** The fit is plain least squares on
  noise-free simulations. That raises the noise gain (2.5 at w = 0.5 up to 8.5 at w = 5.4) at
  high water vapour. A fit that included noise, or regularisation, would trade a larger fit
  residual for less noise gain. The noise-dominance result in humid air depends on this
  choice. The fit also has an RMS residual of 0.15-1.0 K and case biases up to 0.66 K
  (reported as the "algorithm" term). It is trained and tested on the same four profiles, so
  this is an in-sample residual.

## 6. Error combination and propagation
- **Combination.** The sources are combined in root-sum-square, assumed independent. Each
  emissivity and water-vapour term is the larger |ΔLST| of the two signs, so it is a
  worst-sign value rather than a standard deviation, and the total mixes worst-sign terms
  with 1-sigma noise.
- **Linear propagation.** Noise (NEdT at the scene brightness temperature, independent
  between bands) is propagated linearly.
- **No other sensor errors.** Calibration bias, stray light, spectral response errors,
  band-to-band registration and the actual detector noise are not modelled.
- **Reference noise level.** The figures and the "max w under 1 K" values use NEdT 0.2 K
  (ASSUMPTION). The maps cover 0.1-0.5 K.

## 7. Geometry and radiative transfer (ASSUMPTIONS and agreed scope)
- **Geometry.** Nadir view from the top of the atmosphere only. There are no off-nadir
  paths, topography or adjacency effects.
- **Radiative transfer.** Plane-parallel, non-scattering and in local thermodynamic
  equilibrium (LTE). There are no aerosols and no clouds, and solar radiation scattered along
  the path into the MWIR by day is ignored. Smoke or dust attenuates MWIR more than LWIR.
- **Layers.** Each layer is isothermal at the mean of its two bounding level temperatures.
- **Downwelling radiance.** The sky radiance is hemispheric and the surface is treated as
  Lambertian for both sky and sun (ASSUMPTION). Real surfaces reflect sunlight with a
  directional pattern (BRDF), and in the MWIR by day this can be a large term.
- **Solar geometry.** "30° sun angle" is taken as a solar zenith angle of 30° (ASSUMPTION).
  If it meant 30° elevation (60° zenith), the reflected-sun term would be about half as large
  (cos 60° against cos 30°, plus a longer path).
- **Trace gases (ASSUMPTION).** CO2, CH4 and N2O are scaled to 2023 surface values with a
  constant ratio with height. Only the main isotopologues are included.
- **Continuum and convergence.** The water-vapour continuum is MT_CKD 4.3, with no
  alternative tried. MT_CKD and RSB differ by 14-45 % in the window (notes/research.md §3b).
  Spectral-grid and line-threshold convergence was checked on mid-latitude summer only. The
  25 cm-1 line cutoff, the quadrature order and the layer thickness were not varied.

## 8. What the checks do and do not establish
All 76 checks pass (tests/checks, tests/test_units.py). What they establish:
- the reported terms reproduce from the stored atmosphere and the stated equations;
- the atmosphere obeys radiative-transfer bounds;
- LWIR transmittance agrees with the Rozenstein et al. (2014) MODTRAN fits to within 0.03;
- the results are numerically converged.

What they do not establish is that the error *model* (sections 1-3) is representative. MWIR
transmittance and MWIR sensitivities were checked only for plausibility and against the
analytic bound, not against a published value.
