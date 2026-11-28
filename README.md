> **What 1 K means at the ground: land surface temperature error from orbit.** A study Ori built and ran from public data. Report: [report/report.pdf](report/report.pdf). The Sceptic's review is in [notes/review.md](notes/review.md); limits are in [LIMITS.md](LIMITS.md). [oriphim.com](https://oriphim.com)
>
> Built only from public sources. No company's internal data was used, and no company has reviewed it.
>
> How this repo was made: Ori built and ran the project and wrote the report. Its run reached its budget cap during the Sceptic's second review, after the first review's fixes were made; the Sceptic then reviewed the report drafts. Afterwards, Oriphim asked Ori to drop one check (C15), which had taken Oriphim's own name for the company the open-study rule meant, and rebuilt the report with Ori's own build step after that change (only the checks paragraph changed). notes/review.md is the Sceptic's dated log, so it still counts 77 checks. Oriphim added the licence and wrote this note, with help from Claude Code.

# Land-surface-temperature error budget for a generic MWIR + LWIR small-satellite imager

Open study. Bands: MWIR 3.5-4.1 um, LWIR1 10.5-11.5 um, LWIR2 11.5-12.5 um. Target: land surface temperature (LST) to about 1 K.

## Answer

Under the error model agreed in PLAN.md:
- emissivity known to ±0.01 or ±0.02,
- column water vapour known to ±20 %,
- sensor noise (NEdT) 0.1-0.5 K,
- no aerosol or temperature-profile error,

the four methods compare as follows.

| Method | Meets 1 K? (physical cases only) | Dominant error in humid air (water vapour ≥ 4 g/cm2) |
|---|---|---|
| **MWIR at night** | **Yes, everywhere tested**: total 0.22-0.84 K across all surfaces, water vapour, NEdT 0.1-0.5 K and both emissivity uncertainties | water vapour at NEdT ≤ 0.2 K; noise at NEdT ≥ 0.3 K (small either way: about 0.4 K total) |
| **Single LWIR band (10.5-11.5 um)** | Only in drier air: below about 3.3-3.5 g/cm2 (tropical, mid-latitude summer) at emissivity ±0.01 and NEdT 0.2 K. At ±0.02 only in a narrow window (mid-latitude summer, about 2.2-3.2 g/cm2), where reflected sky radiance partly cancels the emissivity error | **water vapour**: the ±20 % term is 1.6-2.0 K at 4 g/cm2 and 3.5-3.9 K at 5 g/cm2 (tropical) |
| **LWIR split window** | **Never**, if the emissivity errors in the two bands are independent (total ≥ 1.17 K). If they are fully correlated: 61 % of cases at NEdT 0.1 K, 37 % at 0.2 K, 7 % at 0.3 K | **sensor noise**: the split window amplifies NEdT 2.5-8.7×, the factor rising with water vapour. At NEdT 0.1 K, water vapour dominates instead |
| **MWIR by day** (sun at 30° zenith) | **Not** with the surface at air temperature (total ≥ 1.05 K). With the surface 10 K warmer than the air (typical by day), 46 % of cases at emissivity ±0.01 and NEdT 0.2 K | **emissivity** (reflected sunlight): 0.9-1.3 K per 0.01 for warm scenes, 3.7-4.7 K per 0.01 at 272 K. At ±0.01 it is a near tie with water vapour (47 vs 43 cases) |

**In plain terms:**
- **MWIR at night is the most robust in this budget.** Its emissivity sensitivity is about a third of LWIR's, and it barely responds to water-vapour errors. But the budget flatters MWIR: MWIR emissivity is harder to know than ±0.01, and aerosol and temperature-profile errors are not modelled (LIMITS.md §2-3).
- **A single LWIR band fails in humid air** because water-vapour errors take over.
- **The split window's verdict hinges on how correlated the band emissivity errors are,** and on NEdT ≤ 0.1-0.2 K.
- **MWIR by day is limited by reflected sunlight.**

## Evidence

**Part A: atmosphere.** The four AFGL profiles have the water-vapour profile scaled from 0.5 to 6 g/cm2.
- **Method:** line-by-line from HITRAN2020 lines (H2O, CO2, O3, N2O, CO, CH4), the MT_CKD 4.3 water-vapour continuum and N2 collision-induced absorption; non-scattering radiative transfer at nadir.
- **Outputs:** `results/atmosphere_table.csv` and `fig_atmosphere.png`.

| | Water vapour | Transmittance |
|---|---|---|
| **MWIR** | 3 g/cm2 | 0.81 |
| | 5 g/cm2 | 0.75 |
| **LWIR1 / LWIR2** | 3 g/cm2 | 0.68 / 0.56 |
| | 5 g/cm2 | 0.43 / 0.28 |

- **Check against published values:** within 0.03 of published MODTRAN fits for the same bands (Rozenstein et al. 2014).
- **Convergence:** halving the spectral grid changes transmittance by < 1e-5; lowering the line-strength threshold, by < 1e-5; interpolating in water vapour, by < 3e-4 (`results/convergence.json`).

**Part B: surfaces.** ECOSTRESS library spectra (Meerdink et al. 2019), emissivity = 1 − reflectance (`results/band_emissivity.csv`, `fig_emissivity.png`):

| Surface | MWIR | LWIR1 | LWIR2 |
|---|---|---|---|
| loam soil (88P4699) | 0.874 | 0.966 | 0.976 |
| quartz sand (87P706) | 0.821 | 0.967 | 0.978 |
| grass (crop proxy) | 0.983 | 0.984 | 0.989 |
| concrete (0598UUUCNC) | 0.882 | 0.955 | 0.968 |
| asphalt (0095UUUASP) | 0.918 | 0.965 | 0.976 |
| water (tap water) | 0.976 | 0.991 | 0.986 |

**Part C: retrieval errors.**
- **Per-source terms:** `results/error_budget.csv`.
- **Error vs water vapour:** `fig_error_vs_wv_<method>.png`.
- **Pass maps** (water vapour × NEdT): `fig_pass_map_<profile>.png` for independent band emissivity errors, `_corr_eps.png` for correlated ones; the full table is in `pass_map.csv`.
- **Surface-temperature sensitivity** (surface 5 K colder / 10 K warmer than the air): `sensitivity_surface_temperature*.{csv,json}`.
- **Summary numbers:** `summary.json`.
- **Split window:** a Wan & Dozier (1996) generalised form, with coefficients fitted to these simulations (`split_window_coefficients.json`).

**Checks.** 76 pass/fail checks set by an independent reviewer before the main run all pass (`tests/checks/`, `tests/test_units.py`). They include:
- radiative-transfer bounds;
- independent recomputation of every error term;
- the published transmittance check;
- convergence;
- a scan for hard-coded results.

## What this does not show
See **LIMITS.md**. The most important limits:
1. **One surface temperature in the main budget.** The surface is at air temperature; the sensitivity file shows the LWIR water-vapour threshold drops for warmer surfaces.
2. **Only water-vapour error in the atmosphere.**
3. **The same emissivity uncertainty in every band.**
4. **Physical cases only where the profile is not supersaturated:** tropical up to 5.4, mid-latitude summer to 3.8, mid-latitude winter to 1.1 g/cm2, sub-arctic winter none.
5. **Laboratory spectra, nadir only, no aerosol.**

## Re-run
```
uv venv .venv && uv pip install --python .venv/bin/python numpy scipy matplotlib hitran-api pytest
PYTHONPATH=src .venv/bin/python run.py --size full     # about 17 min; --size pilot about 3 min (results/pilot/)
PYTHONPATH=src .venv/bin/python -m pytest tests        # unit tests + reviewer checks
```
Inputs (unchanged, sources and hashes in `notes/research.md`):
- `data/hitran/` (hitran.org/lbl/api)
- `data/afgl_rfm/`
- `data/mtckd/`
- `data/hitran_cia/`
- `data/emissivity/`
- `data/solar/`

The plan and every assumption are in PLAN.md.

## Main sources
- Anderson et al. 1986, AFGL-TR-86-0110 (atmospheres)
- Gordon et al. 2022, JQSRT 277, 107949 (HITRAN2020)
- Kochanov et al. 2016, JQSRT 177, 15 (HAPI, TIPS partition sums)
- Mlawer et al. 2012, Phil. Trans. R. Soc. A 370, 2520 (MT_CKD)
- Karman et al. 2019, Icarus 328, 160 and Lafferty et al. 1996, Appl. Opt. 35, 5911 (N2 collision-induced absorption)
- Meerdink et al. 2019, Remote Sens. Environ. 230, 111196 and Baldridge et al. 2009, Remote Sens. Environ. 113, 711 (emissivity spectra)
- Gueymard 2004, Solar Energy 76, 423 (solar spectrum)
- Wan & Dozier 1996, IEEE TGRS 34, 892 (split window)
- Rozenstein et al. 2014, Sensors 14, 5768 (reference transmittance)
- Du et al. 2015, Remote Sens. 7, 647 (split-window coefficients)
- NOAA GML trends (present-day trace gases)
