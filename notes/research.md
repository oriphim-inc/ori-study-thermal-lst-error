# Research notes: inputs and reference values for the LST error budget

Instrument studied (generic): MWIR 3.5-4.1 um (2439-2857 cm-1), LWIR1 10.5-11.5 um
(870-952 cm-1), LWIR2 11.5-12.5 um (800-870 cm-1).

All downloads were fetched on **2026-11-28 (UTC ~13:28-13:31)** with curl and saved
byte-for-byte unchanged. They are treated as untrusted data and nothing in them was executed.
The SHA-256 of every file is listed in section 7.

Confidence labels: **High** means the value was read from the primary file or paper this
session. **Medium** means it came from a reputable secondary reproduction or was checked by my
own arithmetic. **Low/recall** means it is from memory, was not verified this session, and must
be checked before it is relied on.

Network note: `https://speclib.jpl.nasa.gov` fails TLS verification against macOS
`/etc/ssl/cert.pem` ("self signed certificate in certificate chain"). It verifies correctly
against the Homebrew CA bundle (`curl --cacert /opt/homebrew/etc/ca-certificates/cert.pem`).
Verification was **not** disabled.

---------------------------------------------------------------------------------------------

## 1. Emissivity spectra (ECOSTRESS spectral library v1.0)

**Source:** ECOSTRESS Spectral Library v1.0, NASA JPL. https://speclib.jpl.nasa.gov . The
library was searched through `https://speclib.jpl.nasa.gov/ecospeclib_list` (POST
`searchtype=soil|manmade|vegetation`) and the files were downloaded from
`https://speclib.jpl.nasa.gov/ecospeclibdata/<filename>`.

**Citations (required by the library):**
- Meerdink, S.K., Hook, S.J., Roberts, D.A., Abbott, E.A. (2019). The ECOSTRESS spectral
  library version 1.0. *Remote Sensing of Environment* 230, 111196.
  doi:10.1016/j.rse.2019.05.015
- Baldridge, A.M., Hook, S.J., Grove, C.I., Rivera, G. (2009). The ASTER spectral library
  version 2.0. *Remote Sensing of Environment* 113, 711-715. doi:10.1016/j.rse.2008.11.007
  (all the files below are Johns Hopkins University (JHU) spectra that were carried over from
  the ASTER library)
- The JHU measurements are by Salisbury and co-workers, e.g. Salisbury, J.W., D'Aria, D.M.
  (1992). Emissivity of terrestrial materials in the 8-14 um atmospheric window. *Remote Sens.
  Environ.* 42, 83-106. doi:10.1016/0034-4257(92)90092-X (Low/recall for the exact
  bibliographic details).

**File format (all files):** ASCII with CRLF line endings. There is a header of about 20
`Key: value` lines, then a blank line, then two whitespace-separated columns:
col 1 is wavelength in **um**, col 2 is **reflectance in percent**.
Most files are in **descending** wavelength order, so sort before interpolating.
**Measurement:** directional (10 deg) hemispherical reflectance R. By Kirchhoff,
**emissivity = 1 - R/100** (opaque sample assumed).

| Class | File (data/emissivity/) | Name / sample ID | Range (um), N points | Notes |
|---|---|---|---|---|
| (a) bare soil, sandy | `soil.entisol.quartzipsamment.none.all.87p706.jhu.becknic.spectrum.txt` | Brown to dark brown sand, 87P706 (Entisol, Quartzipsamment) | 0.40-14.01, 2844 | Quartz-rich: strong reststrahlen dip at 8-9.5 um, low MWIR emissivity. A "hard" case. |
| (a') bare soil, loam | `soil.inceptisol.haplumbrept.none.all.88p4699.jhu.becknic.spectrum.txt` | Brown sandy loam, 88P4699 (Inceptisol, Haplumbrept); 4.85% organic C, 9.9% clay | 0.40-14.01, 2844 | More typical agricultural soil. |
| (b) green vegetation | `vegetation.grass.unknown.unknown.all.grass.jhu.becknic.spectrum.txt` | "Grass", green rye grass (sod), sample "grass" | 0.30-14.0, 550 | VNIR/SWIR part is bidirectional. **MWIR/TIR part is directional-hemispherical** and is the part used here. Coarser sampling (about 0.02-0.1 um). |
| (c1) concrete | `manmade.concrete.constructionconcrete.solid.all.0598uuucnc.jhu.becknic.spectrum.txt` | Construction concrete, 0598UUUCNC (about 30-year-old runway concrete, granite aggregate, weathered) | 0.30-15.0, 561 | |
| (c2) asphalt | `manmade.road.pavingasphalt.solid.all.0095uuuasp.jhu.becknic.spectrum.txt` | Construction asphalt, 0095UUUASP (weathered, limestone and quartz aggregate) | 0.42-14.0, 491 | |
| (d1) water | `water.tapwater.none.liquid.all.tapwater.jhu.becknic.spectrum.txt` | Tap water, sample "tapwater" | 0.40-14.01, 2844 | Recommended water endmember. |
| (d2) water | `water.seawater.none.liquid.tir.seawater.jhu.becknic.spectrum.txt` | Sea water, sample "seawater" | 2.08-14.01, 2124 | First fetched from a GitHub copy (doddolisergio/Thermal-Assignment). It was identical apart from CR line endings, and was then replaced by the JPL original. |

Every file covers 3.4-13 um. **Quick check (my arithmetic, unweighted boxcar means of
1 - R/100 over each band; not the instrument response; for orientation only):**

| Material | 3.5-4.1 um | 10.5-11.5 um | 11.5-12.5 um |
|---|---|---|---|
| Quartz sand (Entisol) | 0.828 | 0.967 | 0.978 |
| Sandy loam (Inceptisol) | 0.881 | 0.966 | 0.976 |
| Green grass | 0.983 | 0.984 | 0.988 |
| Concrete | 0.884 | 0.955 | 0.968 |
| Asphalt | 0.920 | 0.966 | 0.976 |
| Tap water | 0.975 | 0.991 | 0.985 |
| Sea water | 0.975 | 0.991 | 0.986 |

These agree with the usual literature magnitudes: water about 0.99 at 11 um, vegetation 0.98-0.99,
soils 0.96-0.98 in 10-12 um, and soils 0.8-0.9 in the MWIR. That last point is why the MWIR
emissivity uncertainty is larger for bare surfaces.

Caveats:
- These are laboratory spectra of small samples. A **canopy** (multiple scattering, cavity
  effect) has a higher and flatter emissivity than a single leaf or a sod sample. The grass
  value is a reasonable proxy for a dense crop canopy, not an exact one.
- Water emissivity depends on view angle (it falls off beyond about 50 deg). These are
  near-nadir values.
- Soil emissivity rises with moisture content. These are dry lab samples.

---------------------------------------------------------------------------------------------

## 2. AFGL standard atmospheres

**Primary reference:** Anderson, G.P., Clough, S.A., Kneizys, F.X., Chetwynd, J.H.,
Shettle, E.P. (1986). *AFGL Atmospheric Constituent Profiles (0-120 km)*. AFGL-TR-86-0110,
Air Force Geophysics Laboratory, Hanscom AFB, MA. (DTIC ADA175173.)

### 2a. RFM / FASCODE copy: complete gas set (recommended)
`data/afgl_rfm/{tro,mls,mlw,saw,std}.atm`, from
`https://eodg.atm.ox.ac.uk/RFM/atm/<name>.atm` (Oxford RFM, A. Dudhia; page dated 12FEB26).
The page describes them as "FASCODE/ICRCCM Model Atmospheres (c.1980)", the same six AFGL
models.
- Format: `!` comment lines, then the number of levels (50), then blocks headed `*HGT [km]`,
  `*PRE [mb]`, `*TEM [K]`, `*H2O [ppmv]`, `*CO2 [ppmv]`, `*O3 [ppmv]`, `*N2O [ppmv]`,
  `*CO [ppmv]`, `*CH4 [ppmv]`, `*O2 [ppmv]`, `*END`. Values are comma-separated, 5 per line.
  The 50 levels run from 0 to 120 km (1 km steps up to 25 km, then 2.5 and 5 km).
- Contains every gas needed: H2O, CO2, O3, N2O, CO, CH4 (plus O2). (High)
- Surface values computed from the files (my arithmetic, column water vapour by
  trapezoidal integration of n_H2O = p*vmr/(kT) over z):

| Model | file | T0 (K) | W (g cm-2) | CO2 | N2O | CH4 | CO (ppmv, surface) |
|---|---|---|---|---|---|---|---|
| Tropical | tro.atm | 299.7 | 4.20 | 330 | 0.320 | 1.70 | 0.150 |
| Mid-lat summer | mls.atm | 294.2 | 2.98 | 330 | 0.320 | 1.70 | 0.150 |
| Mid-lat winter | mlw.atm | 272.2 | 0.86 | 330 | 0.320 | 1.70 | 0.150 |
| Sub-arctic winter | saw.atm | 257.2 | 0.42 | 330 | 0.320 | 1.70 | 0.150 |
| US Std 1976 | std.atm | 288.2 | 1.44 | 330 | 0.320 | 1.70 | 0.150 |

  These W values match the commonly quoted AFGL columns (about 4.1-4.2, 2.9, 0.85, 0.42,
  1.4 g cm-2). (Medium)
- **Assumption to flag:** the CO2, CH4 and N2O values date from about 1980 (330 / 1.70 /
  0.32 ppmv). Present-day values are about **420 ppmv CO2** (NOAA GML global mean 2023-2025),
  **1.92 ppmv CH4** and **0.337 ppmv N2O** (NOAA GML Global Monitoring Laboratory trends,
  https://gml.noaa.gov/ccgg/trends/; Low/recall, not fetched this session). The RFM page itself
  advises scaling CO2. CO2 matters for the MWIR band, through the 4.3 um band wing near 4.0-4.1 um.

### 2b. libRadtran copy
`data/afgl/afglt.dat` (tropical), `afglms.dat`, `afglmw.dat`, `afglsw.dat`, `afglus.dat`
(US Std), plus `afglus_ch4_vmr.dat`, `afglus_co_vmr.dat`, `afglus_n2o_vmr.dat`.
These came from the GitHub mirror of libRadtran 2.0.2:
`https://raw.githubusercontent.com/ashiklom/libradtran/master/data/atmmod/<file>`
(commit 208f5465d6edbbdcef9ad36540316958b0f5d00e, "Initial commit -- v2.0.2").
- Columns: `z(km) p(mb) T(K) air(cm-3) o3(cm-3) o2(cm-3) h2o(cm-3) co2(cm-3) no2(cm-3)`.
  These are **number densities**, so vmr = species/air. Order is top-down (120 km down to 0 km).
  There are 50 levels. (High)
- CH4, N2O and CO are **not** in the per-model files. Only US-Std VMR profiles are given
  (2 columns: z km, vmr, header "source: http://www.atm.ox.ac.uk/RFM/atm/"). Use the RFM
  files in 2a for per-model CH4/N2O/CO.
- Reference for libRadtran: Emde, C. et al. (2016). The libRadtran software package for
  radiative transfer calculations (version 2.0.1). *Geosci. Model Dev.* 9, 1647-1672.
  doi:10.5194/gmd-9-1647-2016.

---------------------------------------------------------------------------------------------

## 3. Continuum absorption

### 3a. Water-vapour continuum, 8-12 um window (800-1250 cm-1): Roberts, Selby & Biberman (1976)
Roberts, R.E., Selby, J.E.A., Biberman, L.M. (1976). Infrared continuum absorption by
atmospheric water vapor in the 8-12-um window. *Applied Optics* 15(9), 2085-2090.
doi:10.1364/AO.15.002085.

- Self-continuum coefficient at 296 K:
  `C_s(nu, 296) = a + b * exp(-beta * nu)`,
  a = 1.25e-22, b = 1.67e-19 (cm2 molecule-1 atm-1), beta = 7.87e-3 cm, nu in cm-1.
  The same in mass units is a = 4.2, b = 5588 cm2 g-1 atm-1 (multiply by N_A/18.015).
- Temperature dependence (stated in the Optica abstract, High):
  `C(nu, T) = C(nu, 296) * exp[T0 (1/T - 1/296)]`, **T0 = 1800 K**.
- Absorption coefficient: `k(nu) = C_s(nu,T) * (e + gamma (P - e))`, with e and P in atm.
  Optical depth = k * (H2O column in molecules cm-2).
  RSB **eliminated the foreign (N2-broadened) term**, as stated in the abstract.
  LOWTRAN 6 kept a small foreign term, **gamma = 0.002** (Kneizys, F.X. et al. 1983,
  *Atmospheric Transmittance/Radiance: Computer Code LOWTRAN 6*, AFGL-TR-83-0187).
- Confidence: the formula form and T0 are **High** (abstract). The a/b/beta values are
  **Medium**: they come from a secondary source (B.P. Levenson, "Absorption Coefficients",
  https://bartonlevenson.com/AbsorptionCoefficients.html, giving 4.2 and 5588 cm2 g-1, and
  6.33 cm2 g-1 at 1000 cm-1) plus my per-molecule conversion. gamma = 0.002 is **Low/recall**.
- Validity: RSB was fitted for about 8-12 um only. **Do not use it for 2400-2900 cm-1.**

### 3b. MT_CKD 4.3 water-vapour continuum (both windows; recommended for the 4 um band)
Files are in `data/mtckd/`, from GitHub AER-RC/MT_CKD_H2O (master, commit
3e043b491a996a9679c65a45a57a3ec4317e9e79, "release of mt4.3"):
`https://raw.githubusercontent.com/AER-RC/MT_CKD_H2O/master/data/absco-ref_wv-mt-ckd.nc`,
`.../docs/mt_ckd_h2o_user_guide.pdf`, `.../src/mt_ckd_h2o_module.f90` (kept as
documentation of the equations only; not compiled or run), and `.../README.md`
(saved as `MT_CKD_H2O_README.md`).

References: Mlawer, E.J., Payne, V.H., Moncet, J.-L., Delamere, J.S., Alvarado, M.J.,
Tobin, D.C. (2012). Development and recent evaluation of the MT_CKD model of continuum
absorption. *Phil. Trans. R. Soc. A* 370, 2520-2556. doi:10.1098/rsta.2011.0295.
Mlawer, E.J. et al. (2023). The inclusion of the MT_CKD water vapor continuum model in the
HITRAN molecular spectroscopic database. *JQSRT* 306, 108645.
doi:10.1016/j.jqsrt.2023.108645 (Low/recall for the volume and page).

- The netCDF file is **netCDF-3 classic** and can be read with `scipy.io.netcdf_file`.
  Variables: `wavenumbers` (2003 values, -20 to 20000 cm-1, step 10), `self_absco_ref`,
  `for_absco_ref`, `for_closure_absco_ref` (cm2 molecule-1 (cm-1)-1), `self_texp`
  (dimensionless), `ref_press` = 1013 mbar, `ref_temp` = 296 K.
- Equations (from `mt_ckd_h2o_module.f90`, High):
  ```
  rho_rat = (p/1013 mb) * (296 K / T)
  C_self(nu,T) = self_absco_ref(nu) * (296/T)**self_texp(nu) * h2o_vmr * rho_rat
  C_for (nu,T) = for_absco_ref(nu) * (1 - h2o_vmr) * rho_rat
  R(nu,T) = nu * tanh(c2 nu / (2T))           # radiation term, cm-1; c2 = 1.4387752 cm K
          = nu*(1-exp(-x))/(1+exp(-x)), x = c2 nu / T
  k(nu) [cm2/molecule of H2O] = (C_self + C_for) * R(nu,T)
  tau = k * (H2O column, molecules cm-2)
  ```
- Selected values read from the file this session (High):

| nu (cm-1) | self_absco_ref | for_absco_ref | self_texp |
|---|---|---|---|
| 800 | 4.617e-25 | 1.327e-27 | 5.06 |
| 850 | 3.434e-25 | 8.354e-28 | 4.95 |
| 900 | 2.597e-25 | 5.481e-28 | 5.28 |
| 950 | 1.847e-25 | 3.599e-28 | 5.36 |
| 1000 | 1.331e-25 | 2.451e-28 | 5.64 |
| 2400 | 4.293e-27 | 2.599e-30 | 6.06 |
| 2450 | 3.775e-27 | 1.273e-30 | 6.18 |
| 2500 | 3.411e-27 | 7.313e-31 | 6.21 |
| 2550 | 3.158e-27 | 1.174e-30 | 6.09 |
| 2600 | 3.003e-27 | 5.733e-30 | 5.93 |
| 2700 | 3.176e-27 | 1.852e-29 | 5.56 |
| 2800 | 2.851e-27 | 1.635e-29 | 4.94 |
| 2900 | 3.276e-27 | 1.179e-29 | 3.80 |

  Units: cm2 molecule-1 (cm-1)-1. Multiply by R(nu,T) to get cm2 molecule-1.
- Cross-check against RSB (my arithmetic, 296 K, 1 atm self). At 900 cm-1, RSB gives
  2.65e-22 and MT_CKD gives 2.60e-25 x 878 = 2.28e-22 cm2 molec-1 atm-1, which is 14% lower.
  At 1000 cm-1, RSB gives 1.89e-22 and MT_CKD gives 1.31e-22. MT_CKD is the modern standard;
  RSB is a usable few-line approximation for LWIR to within about 15-45%.
- In the 4 um window the self continuum per molecule is about 100x weaker than at 900 cm-1.
  The H2O **lines** and the CO2 4.3 um band wing (above about 2380 cm-1), together with N2 CIA,
  control MWIR transmittance more than the continuum does. The self continuum still matters
  in humid tropical atmospheres. Laboratory data (e.g. Baranov & Lafferty 2011,
  Mondelain et al.) suggest MT_CKD self continuum in 2400-2600 cm-1 may be underestimated by a
  factor of a few. Treat this as an uncertainty to flag (Low/recall; not verified this session).

### 3c. N2-N2 collision-induced absorption (fundamental band, about 2000-2700 cm-1)
`data/hitran_cia/N2-N2_2021.cia`, from `https://hitran.org/data/CIA/main/N2-N2_2021.cia`.
- Reference: Karman, T., Gordon, I.E., van der Avoird, A., Baranov, Y.I., Boulet, C.,
  Drouin, B.J., et al. (2019). Update of the HITRAN collision-induced absorption section.
  *Icarus* 328, 160-175. doi:10.1016/j.icarus.2019.02.034.
  The fundamental-band block (reference index 3 in the file: 1999.9-2697.9 cm-1,
  T = 228.2, 233.7, 243.2, 253.2, 272.1 K) is from **Lafferty, W.J., Solodov, A.M.,
  Weber, A., Olson, W.B., Hartmann, J.-M. (1996). Infrared collision-induced absorption by N2
  near 4.3 um for atmospheric applications: measurements and empirical modeling. *Applied
  Optics* 35(30), 5911-5917. doi:10.1364/AO.35.005911**. This attribution of index 3 is
  Medium: the temperatures match Lafferty's set. A second block (index 2,
  1850-3000 cm-1, 300.9-362.5 K) is also in the file.
- HITRAN CIA format: each block starts with a header line
  `N2-N2 numin numax npts T maxcia res comments ref`. Data lines are
  `nu (cm-1)  k (cm5 molecule-2)` with an uncertainty column for this block.
  Optical depth = integral of k * n_N2^2 dz, with n in molecules cm-3.
- Values at 272.1 K (High, read from the file): 2300: 1.63e-45; 2350: 2.11e-45;
  2400: 1.98e-45; 2450: 1.27e-45; 2500: 4.41e-46; 2550: 1.41e-46; 2600: 5.0e-47;
  2650: 1.8e-47 cm5 molec-2.
- Order of magnitude (my arithmetic): the vertical integral of n_N2^2 is about 1.5e44 cm-5,
  giving tau(2450) ~ 0.19, tau(2500) ~ 0.07 and tau(2600) ~ 0.008. So N2 CIA is **not
  negligible at the long-wave end of the 3.5-4.1 um band (2439-2500 cm-1)**.
- In air, O2 and H2O collision partners add to this. MT_CKD scales the N2 fundamental by an
  air-collision efficiency (O2 efficiency about 1.3 of N2 in Lafferty 1996; Low/recall).

---------------------------------------------------------------------------------------------

## 4. Top-of-atmosphere solar spectral irradiance (MWIR reflected-sunlight term)

`data/solar/NewGuey2003.dat`. This is the synthetic/composite extraterrestrial spectrum of
**Gueymard, C.A. (2004). The sun's total and spectral irradiance for solar energy
applications and solar radiation models. *Solar Energy* 76(4), 423-453.
doi:10.1016/j.solener.2003.08.039.** It was taken from libRadtran 2.0.2
(`https://raw.githubusercontent.com/ashiklom/libradtran/master/data/solar_flux/NewGuey2003.dat`).
- Columns: wavelength (nm; air above 280 nm), irradiance (**mW m-2 nm-1**) at 1 AU. 2460 rows,
  variable resolution, extending to 1e6 nm. 131 points lie in 3400-4200 nm.
- Integral check (my arithmetic, trapezoid): total = **1366.2 W m-2** (Gueymard's stated
  value is 1366.1 W m-2); 3.5-4.1 um = **6.32 W m-2**.

`data/solar/kurudz_1.0nm.dat` is a cross-check. Kurucz (1992) synthetic spectrum, 1-nm
averages, 250-10000 nm, mW m-2 nm-1 (Kurucz, R.L. 1992, Synthetic infrared spectra, in
*Infrared Solar Physics*, IAU Symp. 154, Rabin & Jefferies (eds.), Kluwer), also from
libRadtran. Over 3.5-4.1 um it gives **6.48 W m-2**, 2.5% above Gueymard. This 2.5% is a
reasonable spread to carry as the solar-irradiance uncertainty in the MWIR.

ASTM E-490 was not obtained: www.nrel.gov returned 502 through the proxy. It is not needed.

---------------------------------------------------------------------------------------------

## 5. Reference values for sanity checks

### 5a. Band transmittance vs column water vapour w (LWIR split-window bands)
The bands of the Landsat-8 TIRS instrument (B10: 10.6-11.19 um, B11: 11.5-12.51 um) are
almost identical to the study's LWIR bands. The following linear fits are for
w = 0.5-3 g cm-2, MODTRAN, nadir, from **Rozenstein, O., Qin, Z., Derimian, Y.,
Karnieli, A. (2014). Derivation of land surface temperature for Landsat-8 TIRS using a split
window algorithm. *Sensors* 14(4), 5768-5780. doi:10.3390/s140405768**, Table 2 (High;
read from the Europe PMC full text PMC4029672):

| Profile | tau(B10, ~10.9 um) | tau(B11, ~12.0 um) |
|---|---|---|
| US Std 1976 | -0.1146 w + 1.0286 (SEE 0.0094) | -0.1568 w + 1.0083 (SEE 0.0086) |
| Mid-lat summer | -0.1134 w + 1.0335 (SEE 0.0101) | -0.1546 w + 1.0078 (SEE 0.0073) |

So at w = 1 g cm-2, tau is about 0.92 and 0.85. At w = 3, it is about 0.69 and 0.54. The
fits are not valid above about 3 g cm-2, because the real transmittance curves are
nonlinear (roughly exponential).

**MWIR 3.5-4.1 um transmittance: no source was fetched this session (research budget
exhausted).** As an assumption to be verified by the model itself: typical nadir
transmittance is about 0.75-0.9 for mid-latitude atmospheres and lower in the tropics.
The MWIR window is less sensitive to water vapour than 12 um, but it is limited by
N2 CIA and the CO2 4.3 um wing at its long-wave edge, and by H2O and CH4 lines near
3.5-3.7 um. **Unsourced; mark as an assumption.**

### 5b. Split-window algorithms (formulae + coefficients)
1. **Generalized split-window (Wan & Dozier 1996).** Wan, Z., Dozier, J. (1996). A generalized
   split-window algorithm for retrieving land-surface temperature from space. *IEEE Trans.
   Geosci. Remote Sens.* 34(4), 892-905. doi:10.1109/36.508406.
   ```
   Ts = C + (A1 + A2 (1-e)/e + A3 de/e^2) (Ti+Tj)/2
          + (B1 + B2 (1-e)/e + B3 de/e^2) (Ti-Tj)/2
   e = (ei+ej)/2, de = ei - ej
   ```
   The original coefficients are a look-up table by view angle, column water vapour and
   air-temperature range. There is no single set. Form: High.
   **Coefficients for TIRS-like bands:** Du, C., Ren, H., Qin, Q., Meng, J., Zhao, S. (2015).
   A practical split-window algorithm for estimating land surface temperature from Landsat 8
   data. *Remote Sens.* 7(1), 647-665. doi:10.3390/rs70100647. This uses the same form plus a
   b7 (Ti-Tj)^2 term. Values are as reproduced in Sajib & Wang (2020), *Sensors* 20(6), 1778,
   doi:10.3390/s20061778, Table 4 (Medium, secondary reproduction read this session):

   | w (g cm-2) | b0 | b1 | b2 | b3 | b4 | b5 | b6 | b7 | RMSE (K) |
   |---|---|---|---|---|---|---|---|---|---|
   | 0.0-2.5 | -2.78009 | 1.01408 | 0.15833 | -0.34991 | 4.04487 | 3.55414 | -8.88394 | 0.09152 | 0.34 |
   | 2.0-3.5 | 11.00824 | 0.95995 | 0.17243 | -0.28852 | 7.11492 | 0.42684 | -6.62025 | -0.06381 | 0.60 |
   | 3.0-4.5 | 9.62610 | 0.96202 | 0.13834 | -0.17262 | 7.87883 | 5.17910 | -13.26611 | -0.07603 | 0.71 |
   | 4.0-5.5 | 0.61258 | 0.99124 | 0.10051 | -0.09664 | 7.85758 | 6.86626 | -15.00742 | -0.01185 | 0.86 |
   | 5.0-6.3 | -0.34808 | 0.98123 | 0.05599 | -0.03518 | 11.96444 | 9.06710 | -14.74085 | -0.20471 | (truncated in my extract) |

   `LST = b0 + (b1 + b2 (1-e)/e + b3 de/e^2)(Ti+Tj)/2 + (b4 + b5 (1-e)/e + b6 de/e^2)(Ti-Tj)/2 + b7 (Ti-Tj)^2`
2. **Sobrino-type split-window (Sobrino et al. 1996 structure)** with Landsat-8 TIRS coefficients:
   Jiménez-Muñoz, J.C., Sobrino, J.A., Skoković, D., Mattar, C., Cristóbal, J. (2014). Land
   surface temperature retrieval methods from Landsat-8 thermal infrared sensor data. *IEEE
   Geosci. Remote Sens. Lett.* 11(10), 1840-1843. doi:10.1109/LGRS.2014.2312032.
   ```
   Ts = Ti + c1 (Ti-Tj) + c2 (Ti-Tj)^2 + c0 + (c3 + c4 w)(1-e) + (c5 + c6 w) de
   ```
   c0 = -0.268, c1 = 1.378, c2 = 0.183, c3 = 54.30, c4 = -2.238, c5 = -129.20, c6 = 16.40
   (RMSE of the fit 0.98 K). Medium: reproduced in Sajib & Wang 2020, Table 3, read this
   session. The original paper reports SW RMSE typically < 1.5 K and more robustness than
   single-channel for w > 3 g cm-2.
   The structure is from Sobrino, J.A., Li, Z.-L., Stoll, M.P., Becker, F. (1996). Multi-channel
   and multi-angle algorithms for estimating sea and land surface temperature with ATSR data.
   *Int. J. Remote Sens.* 17(11), 2089-2114. doi:10.1080/01431169608948760 (Low/recall
   for the bibliographic details).
   Coll & Caselles was not fetched (not needed beyond the above).

### 5c. Published LST error sensitivities
- **Emissivity.** From Rozenstein et al. (2014), Table 3 (High; read this session), the LST
  error changes by about **0.55-0.65 K per 0.01 change in (band-common) emissivity** for the
  TIRS split-window at w = 1-3 g cm-2 and LST = 10-50 °C. For example, at w = 1 g cm-2 and
  LST = 20 °C the errors are 0.10 / 0.69 / 1.29 / 1.89 K for assumed LSE 0.98 / 0.97 / 0.96 / 0.95.
  The emissivity difference de enters with large weight (c5 is about -129 K per unit de in
  Jiménez-Muñoz 2014, i.e. **about 1.3 K per 0.01 in de** at low w).
- **Physical bound for checking the code** (Planck/Wien derivation, standard; ignores the
  reflected sky term, which reduces it): dT ~ (lambda T^2 / c2) * (de/e) * (1 - exp(-c2/(lambda T))),
  with c2 = 14388 um K. At T = 300 K this gives about **0.24 K per 0.01 at 3.8 um, 0.68 K per 0.01
  at 11 um, and 0.74 K per 0.01 at 12 um** (my arithmetic). This is why MWIR is less
  emissivity-sensitive per 0.01 even though MWIR emissivity uncertainty is larger.
- **Water vapour.** In Rozenstein et al. (2014), underestimating w by 0.2 g cm-2 changes LST
  by < 0.02 °C across 0-60 °C (for T10-T11 = -2.3 K, e10 = 0.967, e11 = 0.971). The
  sensitivity grows at low w and large T10-T11. For Du et al. (2015), the algorithm RMSE
  grows from 0.34 K (w < 2.5) to 0.86 K (w 4-5.5), as in the table above. For the TIRS
  algorithms, Sajib & Wang (2020) report a mean RMSE of 1.19 °C against reference data for
  Jiménez-Muñoz 2014.
- Single-channel algorithms degrade strongly for w > 3 g cm-2 (Jiménez-Muñoz et al. 2014).

---------------------------------------------------------------------------------------------

## 6. Contradictions / flags
- There is no user-supplied material in data/ to contradict.
- AFGL trace-gas amounts (about 1980) are below present-day values. Scale them, and record it
  as an assumption (§2a).
- MT_CKD vs RSB differ by 14-45% in the LWIR window (§3b). The 4 um self continuum is poorly
  constrained (§3b).
- MWIR transmittance and MWIR LST sensitivity reference values remain **unsourced** (§5a).

## 7. File inventory (SHA-256)
```
data/emissivity/manmade.concrete.constructionconcrete.solid.all.0598uuucnc.jhu.becknic.spectrum.txt  962b50822e5a4ab085b996063bc499a87d489c62be01e9ef084ba3a71caa7e9d
data/emissivity/manmade.road.pavingasphalt.solid.all.0095uuuasp.jhu.becknic.spectrum.txt            a079d7b480b6c1adb828798d43798ae3976096d307d83de8c920384300f28fe2
data/emissivity/soil.entisol.quartzipsamment.none.all.87p706.jhu.becknic.spectrum.txt               4fec5147b391eda510986882dc7f8abefb6d8650ef013f86aa60fd1dccc3bdcc
data/emissivity/soil.inceptisol.haplumbrept.none.all.88p4699.jhu.becknic.spectrum.txt               e452102ad9cd8d0fb6022bc51ae900880fa26a17536f5aa1249ca3223db61c07
data/emissivity/vegetation.grass.unknown.unknown.all.grass.jhu.becknic.spectrum.txt                 8bc0c6ebdb27e18d775f6e21bdf67d00fd72dafa797046ad4fe696b0057890c2
data/emissivity/water.seawater.none.liquid.tir.seawater.jhu.becknic.spectrum.txt                    79c081a1ff05522b8b259fa46998280c7b797c2e13ce8b31399ace9781b6d8f5
data/emissivity/water.tapwater.none.liquid.all.tapwater.jhu.becknic.spectrum.txt                    b67ba9f64931c9db0765a377b95e9e00bb3c3bda503a238bedc8c90c221337b5
data/afgl/afglt.dat   1721b46ecad0341b1f641372859792f056b4755a751d0a001c355cc15c981efe
data/afgl/afglms.dat  875ada621ca86fb24ed49bbca44e540e9bfe81e2a2af7760a8ce7de991652b14
data/afgl/afglmw.dat  4425063a390b9c19f286abb051fcc98fda5cdc014c9e701a6be226e9932e816c
data/afgl/afglsw.dat  fbc7d7aa56fc182e686c50bd68a99ce80ba09d8f8a7204194f5e40e84681ac6f
data/afgl/afglus.dat  dab26290ed81c762ed0c607e5dc2d53393c1462a0c3a528bc5e3f5935191cfb5
data/afgl/afglus_ch4_vmr.dat 97d5a5d553dad7e92bf4696f263f7a958f7c0a2778cd00e439b3555c89a1627f
data/afgl/afglus_co_vmr.dat  60c8eaf91f83559f8ea9c08944b06adfee6993e5c467c218b611223f21610223
data/afgl/afglus_n2o_vmr.dat 332f8dee00dfe8d714a883b5303b231e4b893b3d851915b22d008f88b456ac5d
data/afgl_rfm/tro.atm df8cc2ab8afea84ec8a5789744a9b5c5544b7778934050f736728f018a31bcb1
data/afgl_rfm/mls.atm 45244e3c78ee3fb05c841b1a9882e0551710f9450a4e4bfbf536e6bb1226dc5a
data/afgl_rfm/mlw.atm dc10b946ef94ffb7a5030bd95e128ed4d90e42e22a81faa34bcfd5a737eed308
data/afgl_rfm/saw.atm 77699f46a42354450a3e19dad76b234151a9ca79ee9848b507cbbebf3eaa57a2
data/afgl_rfm/std.atm 8c0d8006b4de711f04a437cdce3854edbff14abb1efcdac85138cf4b32de8701
data/mtckd/absco-ref_wv-mt-ckd.nc        69944eb8b045c268e2daeb2cddf536b99f9e9efe7e91c425067b46a5b287ddb3
data/mtckd/mt_ckd_h2o_module.f90         d95d01074c6b188d7c37efd775f955ed33b84a83fa61e262ef8e917571a89615
data/mtckd/mt_ckd_h2o_user_guide.pdf     b07870c7bbbdacee8a8d579f69586703cd8ed95a5e3e5b2aebea971f0a97a26d
data/mtckd/MT_CKD_H2O_README.md          64a1ea0685c255b20fba7941035fc57c148336444f1d8535f7a945d436599e7d
data/hitran_cia/N2-N2_2021.cia           f0525f75c667802e8dbbfd7054a0a7e07863d8a4ffdb449fe80666bc658c849d
data/solar/NewGuey2003.dat               ae74902b86df38ee9e3f8822453aa6ce84691c2d9c64a09a1aa77ad17f8ff65b
data/solar/kurudz_1.0nm.dat              c63518873a435d0de0a857687eb050ee0866ba3c39f9fbcc02590c27b3c3b494
```
