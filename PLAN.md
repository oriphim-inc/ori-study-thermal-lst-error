# PLAN: LST error budget for a generic MWIR + LWIR small-satellite imager

Open study: no company or mission is named anywhere in the project.

## Question
Can a thermal-infrared imager with generic bands
- MWIR 3.5-4.1 um,
- LWIR-1 10.5-11.5 um,
- LWIR-2 11.5-12.5 um

measure land surface temperature (LST) to about 1 K? For which methods, surfaces, water-vapour amounts and sensor noise levels? Which error source dominates in humid air?

## What counts as the answer
1. LST error (total and per source) against column water vapour (0.5-6 g/cm2) for each method and surface: `results/fig_error_vs_wv_*.png` and `results/error_budget.csv`.
2. A map of where the total error stays under 1 K, over water vapour × NEdT, for each method and both emissivity uncertainties: `results/fig_pass_map_*.png` and `results/pass_map.csv`.
3. The dominant error source in humid air (water vapour ≥ 4 g/cm2): `results/summary.json` and the README.

## Part A: atmosphere (method)
- **Profiles.** AFGL tropical, mid-latitude summer, mid-latitude winter and sub-arctic winter (Anderson et al. 1986, AFGL-TR-86-0110). Machine-readable copy: Oxford RFM `.atm` files in `data/afgl_rfm/` (50 levels, 0-120 km; H2O, CO2, O3, N2O, CO, CH4 in ppmv).
- **Water vapour.** The H2O profile is scaled uniformly so the total column takes each value on a grid from 0.5 to 6 g/cm2 (and ±20 % around it). Profile shape and temperature stay fixed. Where scaling would supersaturate a layer (relative humidity > 100 % with respect to liquid water or ice, Magnus formula), the point is still computed but flagged `unphysical` in the outputs and hatched on the maps.
- **Trace gases (ASSUMPTION).** AFGL holds about 1980 amounts. CO2, CH4 and N2O are scaled to present-day surface values: 420 ppm, 1.92 ppm and 0.336 ppm (NOAA Global Monitoring Laboratory global means, 2023: https://gml.noaa.gov/ccgg/trends/).
- **Gas absorption.** Line-by-line from HITRAN line parameters (Gordon et al. 2022, JQSRT 277, 107949; fetched from hitran.org/lbl/api into `data/hitran/`) for H2O, CO2, O3, N2O, CO and CH4 (main isotopologues).
  - Voigt line shape; the HITRAN air- and self-broadening coefficients and their temperature exponents; the pressure shift.
  - The line intensity is scaled with temperature using the TIPS-2021 partition sums (Gamache et al. 2021, via the HITRAN Python interface HAPI, Kochanov et al. 2016).
  - Lines are cut at 25 cm-1 with the 25 cm-1 value subtracted, the convention MT_CKD assumes.
  - The user allowed a band model; line-by-line is used because the line data were available, and the result is band-averaged afterwards.
- **Continuum.**
  - Water vapour: MT_CKD 4.3 self and foreign continuum (Mlawer et al. 2012, 2023; `data/mtckd/`).
  - Nitrogen: N2-N2 collision-induced absorption from the HITRAN CIA file (Karman et al. 2019; Lafferty et al. 1996 data near 2400-2600 cm-1), with N2 = 78.1 % by volume.
- **Radiative transfer.** Plane-parallel, non-scattering, local thermodynamic equilibrium (LTE).
  - Layers are refined to 0.25 km below 10 km and 1 km to 25 km; above that the native AFGL levels are used, up to 70 km.
  - Each layer uses its log-mean pressure and the mean temperature of its two bounding levels, with its emission at that temperature (an isothermal layer).
  - The sensor views at nadir from the top of the atmosphere (ASSUMPTION).
  - Downwelling sky radiance is the hemispheric (flux/π) value, from 4-point Gauss quadrature in the cosine of the zenith angle.
- **Bands.** Rectangular spectral response over the stated limits (ASSUMPTION). Band-averaged transmittance, upwelling radiance and downwelling radiance are means over wavenumber on a 0.005 cm-1 grid, reported per wavelength in W m-2 sr-1 um-1.
- **Aerosols, clouds, and solar radiation scattered along the path** are ignored (LIMITS).

## Part B: surfaces
ECOSTRESS spectral library v1.0 (Meerdink et al. 2019; Baldridge et al. 2009), lab directional-hemispherical reflectance, with emissivity = 1 - R (Kirchhoff's law). Raw files are in `data/emissivity/`.

| Surface | ECOSTRESS sample |
|---|---|
| bare soil (main) | Inceptisol sandy loam, 88P4699 |
| bare soil (hard case) | Entisol quartz sand, 87P706 |
| crop canopy proxy | green grass, "grass" (ASSUMPTION: lab grass stands in for a crop canopy) |
| concrete | 0598UUUCNC |
| asphalt | 0095UUUASP |
| water | tap water |

Band emissivities are averaged over wavenumber, weighted by Planck radiance at 300 K inside the rectangular band.

## Part C: retrieval error
**Truth.** Surface temperature equals the profile's lowest-level air temperature (ASSUMPTION; LST range for split-window training: air temperature -5 to +15 K). The true at-sensor band radiance comes from the band-averaged terms:

L = τ [ε B(Ts) + (1-ε) L↓] + L↑ (+ the solar term for MWIR by day).

**Methods:**
1. **Single LWIR band (10.5-11.5 um).** Physical inversion of that equation with τ, L↑ and L↓ computed from the profile at the *assumed* water vapour, and the *assumed* emissivity.
2. **LWIR split window.** Generalised split-window form (Wan & Dozier 1996). Its coefficients are fitted in this project to the project's own simulations: all 4 profiles, LST from air temperature -5 to +15 K, emissivity 0.94-1.00 per band with |Δε| ≤ 0.025. The coefficients depend on water vapour, as Wan & Dozier's do: at any water-vapour value they come from a locally weighted least-squares fit to the training points within ±0.75 g/cm2 (triangular weights). This acts as a smooth version of Wan & Dozier's water-vapour classes. The fit residual is reported as "algorithm" error.
3. **MWIR at night.** Physical single-band inversion, as in method 1, in 3.5-4.1 um.
4. **MWIR by day.** As method 3, plus reflected sunlight: (1-ε) E_sun cos θ τ_sun / π, with a Lambertian surface (ASSUMPTION).
   - "30° sun angle" is taken as a **solar zenith angle of 30°** (ASSUMPTION; sun 60° above the horizon).
   - Top-of-atmosphere solar irradiance: Gueymard (2004), `data/solar/`. Sun-path transmittance is computed at 30° zenith.

**Error sources** (each perturbed in the retrieval, never in the truth):
- **Water vapour:** the assumed column is ±20 % off. The error is the larger |ΔLST| of the two signs.
- **Emissivity:** ±0.01 and ±0.02. Main convention: errors are independent in each band and combined in quadrature (ASSUMPTION). The fully correlated case (same sign in every band) is also reported.
- **Sensor noise:** NEdT from 0.1 to 0.5 K, defined at the scene brightness temperature and independent between bands. It is propagated linearly.
- **Split-window algorithm residual:** for method 2 only.

**Total** = root-sum-square of the sources (treated as independent).

**Dominant source in humid air:** the largest term at water vapour ≥ 4 g/cm2, using the tropical and mid-latitude summer profiles (and the others where they are physical).

## Grid and runtime
- Water vapour: 0.5-6 g/cm2 in 12 steps, plus the ±20 % neighbours, obtained by monotone interpolation in water vapour from a denser grid of 0.3-7.5 g/cm2 (20 nodes), computed line-by-line per profile.
- NEdT: 0.1-0.5 K in steps of 0.05.
- `python run.py --size {pilot,full}`: the pilot uses a 0.02 cm-1 grid and fewer water-vapour nodes.

## Checks
- **Spectral resolution:** band quantities at 0.005 cm-1 vs 0.0025 cm-1 should differ by < 0.002 in transmittance.
- **Line-intensity cutoff:** varying the cutoff should change transmittance by < 0.002.
- **Published values:** LWIR transmittance should be compared with Rozenstein et al. (2014) MODTRAN fits.
- **Retrieval:** a zero-perturbation retrieval should return the truth exactly.

The Sceptic sets the pass/fail checks in `tests/checks/`.

## Added after review (sensitivity only; the main budget is unchanged)
The error terms are recomputed with the surface 5 K colder and 10 K warmer than the air: `results/sensitivity_surface_temperature*.{csv,json}`. Reason: setting surface temperature equal to air temperature is a special case for the water-vapour and reflected-sunlight terms.

## Scope limits agreed
Nadir only, no aerosol, no clouds, no topography or adjacency effects, laboratory emissivities, and one surface temperature per profile. Everything is generic; no specific instrument design.
