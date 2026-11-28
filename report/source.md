---
title: "Can a small-satellite MWIR + LWIR imager measure land surface temperature to 1 K?"
subtitle: "Error budget for four retrieval methods — client report"
date: 2026-11-28
---

Research question: the client (open study; no company or mission is named). Computation, analysis and drafting: Ori, with an independent review.

# Summary

**Question.** A generic thermal-infrared imager has three bands: mid-wave infrared (MWIR, 3.5–4.1 µm) and two long-wave bands (LWIR1, 10.5–11.5 µm; LWIR2, 11.5–12.5 µm). Can it measure land surface temperature (LST) to about 1 K, and with which method? Where does that stop working, and which error dominates in humid air?

**Answer, under the error model agreed in PLAN.md** (emissivity known to ±0.01 or ±0.02; column water vapour known to ±20 %; sensor noise 0.1–0.5 K; no aerosol or temperature-profile error; surface at air temperature):

- **MWIR at night** stays under 1 K in every case we could test physically. It is the most robust method *in this budget*, but the budget favours it (see "How far to trust this").
- **A single LWIR band** meets 1 K in drier air only. In humid air the water-vapour error takes over and grows fast.
- **The LWIR split window** never meets 1 K if the emissivity errors in the two bands are independent. If they are fully correlated, it meets 1 K in some cases, mostly with a low-noise sensor ({{report/results_rekeyed.json:summary.fraction_physical_cases_under_1K_correlated_eps.LWIR_split_window__eps0p01__nedt0p1|.0%}} of cases at noise 0.1 K, {{report/results_rekeyed.json:summary.fraction_physical_cases_under_1K_correlated_eps.LWIR_split_window__eps0p01__nedt0p2|.0%}} at 0.2 K).
- **MWIR by day** misses 1 K when the surface is at air temperature, because reflected sunlight makes it very sensitive to emissivity. With a surface 10 K warmer than the air, the usual daytime case, it gets under 1 K in about half the cases.

![Total LST error against column water vapour for the four methods. Loam soil, tropical atmosphere, surface at air temperature, emissivity ±0.01, sensor noise (NEdT) 0.2 K; split window with independent emissivity errors in the two bands. Only points where the scaled atmosphere is not supersaturated are shown (up to 5.4 g/cm²). Dashed line: the 1 K target. Plotted from results/error_budget.csv by report/make_summary_figure.py.](fig_summary.png)

**The numbers that matter** (emissivity ±0.01, sensor noise 0.2 K unless stated):

| | Value |
|---|---|
| MWIR at night: share of physical cases under 1 K | {{report/results_rekeyed.json:summary.fraction_physical_cases_under_1K.MWIR_night__eps0p01__nedt0p2|.0%}} |
| MWIR at night: total error, loam soil, tropical, 5.4 g/cm² | {{report/results_rekeyed.json:error_budget.1178.total_eps0p01_nedt0p2|.2f}} K |
| Single LWIR band: highest water vapour still under 1 K (loam soil, tropical / mid-latitude summer) | {{report/results_rekeyed.json:summary.max_w_under_1K_at_nedt_ref.tropical__LWIR_single__soil_loam__eps0p01|.1f}} / {{report/results_rekeyed.json:summary.max_w_under_1K_at_nedt_ref.midlat_summer__LWIR_single__soil_loam__eps0p01|.1f}} g/cm² |
| Single LWIR band: water-vapour error alone at 5 g/cm² (loam soil, tropical) | {{report/results_rekeyed.json:error_budget.1080.wv|.1f}} K |
| Split window: share under 1 K with correlated emissivity errors, at noise 0.1 / 0.2 K | {{report/results_rekeyed.json:summary.fraction_physical_cases_under_1K_correlated_eps.LWIR_split_window__eps0p01__nedt0p1|.0%}} / {{report/results_rekeyed.json:summary.fraction_physical_cases_under_1K_correlated_eps.LWIR_split_window__eps0p01__nedt0p2|.0%}} |
| MWIR by day: share under 1 K, surface at air temperature / 10 K warmer | {{report/results_rekeyed.json:sensitivity_summary.MWIR_day__dT+0.fraction_under_1K_eps0p01_nedt0p2|.0%}} / {{report/results_rekeyed.json:sensitivity_summary.MWIR_day__dT+10.fraction_under_1K_eps0p01_nedt0p2|.0%}} |

**How far to trust this.** The arithmetic is solid: every error term was recomputed independently by the reviewer, the atmosphere model matches published LWIR transmittances, and the results are numerically converged. The weak point is the *error model*, not the arithmetic:

- The only atmospheric error included is water vapour, and MWIR is the band least sensitive to it. Temperature-profile and aerosol errors, which hit MWIR harder, are not included.
- The same emissivity uncertainty (±0.01 or ±0.02) is used in every band. MWIR emissivity is in practice harder to know than that.
- The surface is set at air temperature. Real daytime surfaces are usually warmer than the air; that makes the single-band LWIR water-vapour error larger and MWIR by day better than in the main budget.

**What to do next.**

1. Rerun MWIR at night with a larger MWIR emissivity uncertainty (±0.03–0.04) and add a temperature-profile error. These two decide whether its lead survives.
2. Replace the "independent vs correlated" bounds for the split window with a realistic uncertainty in the emissivity *difference* between the two bands (about 0.005 is typical in the literature).
3. Run the daytime methods with the surface warmer than the air as the main case, not as a sensitivity test.

# Findings

## 1. MWIR at night: under 1 K everywhere tested

At night there is no reflected sunlight, and the MWIR band is fairly transparent even in humid air. In the tropical atmosphere, MWIR transmittance falls only from {{results/atmosphere_table.csv:15.tau|.2f}} at 3 g/cm² to {{results/atmosphere_table.csv:27.tau|.2f}} at 5 g/cm² (LWIR1: {{results/atmosphere_table.csv:16.tau|.2f}} to {{results/atmosphere_table.csv:28.tau|.2f}}). Because MWIR radiance changes steeply with temperature, a given emissivity error costs fewer kelvin than in LWIR.

| Loam soil, tropical | 1 g/cm² | 3 g/cm² | 5 g/cm² |
|---|---|---|---|
| Water-vapour term (K) | {{report/results_rekeyed.json:error_budget.122.wv|.2f}} | {{report/results_rekeyed.json:error_budget.602.wv|.2f}} | {{report/results_rekeyed.json:error_budget.1082.wv|.2f}} |
| Emissivity term, ±0.01 (K) | {{report/results_rekeyed.json:error_budget.122.eps_0p01|.2f}} | {{report/results_rekeyed.json:error_budget.602.eps_0p01|.2f}} | {{report/results_rekeyed.json:error_budget.1082.eps_0p01|.2f}} |
| Total, noise 0.2 K (K) | {{report/results_rekeyed.json:error_budget.122.total_eps0p01_nedt0p2|.2f}} | {{report/results_rekeyed.json:error_budget.602.total_eps0p01_nedt0p2|.2f}} | {{report/results_rekeyed.json:error_budget.1082.total_eps0p01_nedt0p2|.2f}} |
| Total, emissivity ±0.02 (K) | {{report/results_rekeyed.json:error_budget.122.total_eps0p02_nedt0p2|.2f}} | {{report/results_rekeyed.json:error_budget.602.total_eps0p02_nedt0p2|.2f}} | {{report/results_rekeyed.json:error_budget.1082.total_eps0p02_nedt0p2|.2f}} |

The share of physical cases under 1 K is {{report/results_rekeyed.json:summary.fraction_physical_cases_under_1K.MWIR_night__eps0p02__nedt0p5|.0%}} even at emissivity ±0.02 and noise 0.5 K. It stays under 1 K when the surface is 5 K colder or 10 K warmer than the air (share {{report/results_rekeyed.json:sensitivity_summary.MWIR_night__dT+10.fraction_under_1K_eps0p01_nedt0p2|.0%}} at +10 K).

**Dominant error in humid air** (water vapour ≥ 4 g/cm², emissivity ±0.01): water vapour in {{report/results_rekeyed.json:summary.dominant_source_humid_vs_nedt.MWIR_night__eps0p01__nedt0p1.water_vapour}} of {{report/results_rekeyed.json:summary.dominant_source_humid_w_ge_4.MWIR_night__eps0p01.n_cases}} cases at noise 0.1 K; sensor noise in {{report/results_rekeyed.json:summary.dominant_source_humid_vs_nedt.MWIR_night__eps0p01__nedt0p3.noise}} cases at 0.3 K and all {{report/results_rekeyed.json:summary.dominant_source_humid_vs_nedt.MWIR_night__eps0p01__nedt0p5.noise}} at 0.5 K. Either way the total is small.

![MWIR at night: error terms against water vapour for each surface and profile.](../results/fig_error_vs_wv_MWIR_night.png)

## 2. Single LWIR band: fine in dry air, fails in humid air

The 10.5–11.5 µm band is where the surface emits most strongly, but water vapour absorbs and re-emits there. A 20 % error in the assumed water vapour therefore turns into a temperature error that grows quickly with humidity. For loam soil in the tropical atmosphere, the water-vapour term is {{report/results_rekeyed.json:error_budget.120.wv|.2f}} K at 1 g/cm², {{report/results_rekeyed.json:error_budget.600.wv|.2f}} K at 3 g/cm², {{report/results_rekeyed.json:error_budget.840.wv|.2f}} K at 4 g/cm² and {{report/results_rekeyed.json:error_budget.1080.wv|.2f}} K at 5 g/cm². The emissivity term actually *shrinks* with humidity (from {{report/results_rekeyed.json:error_budget.120.eps_0p01|.2f}} to {{report/results_rekeyed.json:error_budget.1080.eps_0p01|.2f}} K per 0.01), because the brighter sky reflected by the surface partly offsets the emissivity error.

- **Threshold.** At emissivity ±0.01 and noise 0.2 K the total stays under 1 K up to {{report/results_rekeyed.json:summary.max_w_under_1K_at_nedt_ref.tropical__LWIR_single__soil_loam__eps0p01|.1f}} g/cm² (tropical) and {{report/results_rekeyed.json:summary.max_w_under_1K_at_nedt_ref.midlat_summer__LWIR_single__soil_loam__eps0p01|.1f}} g/cm² (mid-latitude summer) for loam soil; across the other surfaces in these two atmospheres it lies between {{report/results_rekeyed.json:summary.max_w_under_1K_at_nedt_ref.tropical__LWIR_single__water__eps0p01|.1f}} and {{report/results_rekeyed.json:summary.max_w_under_1K_at_nedt_ref.midlat_summer__LWIR_single__concrete__eps0p01|.1f}} g/cm².
- **Share of physical cases under 1 K:** {{report/results_rekeyed.json:summary.fraction_physical_cases_under_1K.LWIR_single__eps0p01__nedt0p2|.0%}} at ±0.01; only {{report/results_rekeyed.json:summary.fraction_physical_cases_under_1K.LWIR_single__eps0p02__nedt0p2|.0%}} at ±0.02 (a narrow window in mid-latitude summer, where the reflected-sky offset is strongest).
- **Dominant error in humid air:** water vapour in all {{report/results_rekeyed.json:summary.dominant_source_humid_w_ge_4.LWIR_single__eps0p01.dominant_counts.water_vapour}} cases.
- **Warmer surfaces make it worse.** With the surface 10 K warmer than the air, the water-vapour term at 3 g/cm² rises from {{report/results_rekeyed.json:sensitivity.364.wv|.2f}} to {{report/results_rekeyed.json:sensitivity.368.wv|.2f}} K, and the share under 1 K falls from {{report/results_rekeyed.json:sensitivity_summary.LWIR_single__dT+0.fraction_under_1K_eps0p01_nedt0p2|.0%}} to {{report/results_rekeyed.json:sensitivity_summary.LWIR_single__dT+10.fraction_under_1K_eps0p01_nedt0p2|.0%}} (on the sensitivity grid). For a sunlit surface, the threshold is therefore about 2 g/cm² or less.

![Single LWIR band: error terms against water vapour.](../results/fig_error_vs_wv_LWIR_single.png)

## 3. LWIR split window: the verdict depends on how the band emissivity errors are related

The split window combines the two LWIR bands so that the water-vapour effect largely cancels. Its coefficients were fitted in this project to its own simulations (Wan & Dozier 1996 form). Two things limit it:

- **It amplifies sensor noise.** The noise in the final temperature is {{report/results_rekeyed.json:error_budget.121.noise_gain|.1f}}× the per-band noise at 1 g/cm² and {{report/results_rekeyed.json:error_budget.1081.noise_gain|.1f}}× at 5 g/cm² (loam soil, tropical).
- **It is very sensitive to the emissivity *difference* between the two bands.** If the two band errors are independent (the main convention here), a ±0.01 error costs {{report/results_rekeyed.json:error_budget.121.eps_0p01|.2f}} K at 1 g/cm²; if they are fully correlated it costs only {{report/results_rekeyed.json:error_budget.121.eps_0p01_corr|.2f}} K.

| Share of physical cases under 1 K, emissivity ±0.01 | noise 0.1 K | 0.2 K | 0.3 K |
|---|---|---|---|
| Band errors independent | {{report/results_rekeyed.json:summary.fraction_physical_cases_under_1K.LWIR_split_window__eps0p01__nedt0p1|.0%}} | {{report/results_rekeyed.json:summary.fraction_physical_cases_under_1K.LWIR_split_window__eps0p01__nedt0p2|.0%}} | {{report/results_rekeyed.json:summary.fraction_physical_cases_under_1K.LWIR_split_window__eps0p01__nedt0p3|.0%}} |
| Band errors fully correlated | {{report/results_rekeyed.json:summary.fraction_physical_cases_under_1K_correlated_eps.LWIR_split_window__eps0p01__nedt0p1|.0%}} | {{report/results_rekeyed.json:summary.fraction_physical_cases_under_1K_correlated_eps.LWIR_split_window__eps0p01__nedt0p2|.0%}} | {{report/results_rekeyed.json:summary.fraction_physical_cases_under_1K_correlated_eps.LWIR_split_window__eps0p01__nedt0p3|.0%}} |

**Dominant error in humid air:** sensor noise in {{report/results_rekeyed.json:summary.dominant_source_humid_w_ge_4.LWIR_split_window__eps0p01.dominant_counts.noise}} of {{report/results_rekeyed.json:summary.dominant_source_humid_w_ge_4.LWIR_split_window__eps0p01.n_cases}} cases at noise 0.2 K; at noise 0.1 K, water vapour instead ({{report/results_rekeyed.json:summary.dominant_source_humid_vs_nedt.LWIR_split_window__eps0p01__nedt0p1.water_vapour}} cases). Real adjacent-band emissivity errors are usually strongly correlated, so the truth lies between the two rows of the table, likely nearer the lower one; this was not modelled.

![Pass map for the tropical atmosphere, independent band emissivity errors: where the total error stays under 1 K, over water vapour and sensor noise. Hatched: supersaturated (unphysical) points.](../results/fig_pass_map_tropical.png)

![The same pass map with fully correlated band emissivity errors.](../results/fig_pass_map_tropical_corr_eps.png)

## 4. MWIR by day: limited by reflected sunlight

By day the surface reflects sunlight in the MWIR band. The reflected part is proportional to (1 − emissivity), so an emissivity error now also mis-estimates a large reflected signal. For loam soil in the tropical atmosphere the emissivity term is {{report/results_rekeyed.json:error_budget.123.eps_0p01|.2f}} K per 0.01 at 1 g/cm², against {{report/results_rekeyed.json:error_budget.122.eps_0p01|.2f}} K at night.

- **Surface at air temperature:** {{report/results_rekeyed.json:summary.fraction_physical_cases_under_1K.MWIR_day__eps0p01__nedt0p2|.0%}} of cases under 1 K.
- **Surface 10 K warmer than the air:** the larger emitted signal dilutes the reflected one. At 1 g/cm² the emissivity term falls to {{report/results_rekeyed.json:sensitivity.83.eps_0p01|.2f}} K and the total to {{report/results_rekeyed.json:sensitivity.83.total_eps0p01_nedt0p2|.2f}} K; overall {{report/results_rekeyed.json:sensitivity_summary.MWIR_day__dT+10.fraction_under_1K_eps0p01_nedt0p2|.0%}} of cases are under 1 K.
- **Dominant error in humid air:** at ±0.01 a near tie, emissivity in {{report/results_rekeyed.json:summary.dominant_source_humid_w_ge_4.MWIR_day__eps0p01.dominant_counts.emissivity}} cases and water vapour in {{report/results_rekeyed.json:summary.dominant_source_humid_w_ge_4.MWIR_day__eps0p01.dominant_counts.water_vapour}}; at ±0.02, emissivity in all {{report/results_rekeyed.json:summary.dominant_source_humid_w_ge_4.MWIR_day__eps0p02.dominant_counts.emissivity}}.
- The sun was placed 30° from the zenith. If the intended "30° sun angle" was 30° above the horizon, the reflected term would be roughly halved.

![MWIR by day: error terms against water vapour.](../results/fig_error_vs_wv_MWIR_day.png)

# Methods in brief

**Atmosphere.** Four standard atmospheres (AFGL tropical, mid-latitude summer and winter, sub-arctic winter; Anderson et al. 1986) with the water-vapour profile scaled to a column of 0.5–6 g/cm². Gas absorption is computed line by line from the HITRAN2020 database (Gordon et al. 2022) for water vapour, CO₂, ozone, N₂O, CO and methane, plus the MT_CKD 4.3 water-vapour continuum (Mlawer et al. 2012) and nitrogen collision-induced absorption. CO₂, methane and N₂O are set to present-day amounts. Radiative transfer is non-scattering, viewing straight down from space. Each band has a rectangular spectral response.

**Surfaces.** Laboratory emissivity spectra from the ECOSTRESS library (Meerdink et al. 2019), averaged over each band:

| Surface | MWIR | LWIR1 | LWIR2 |
|---|---|---|---|
| Loam soil | {{results/band_emissivity.csv:0.MWIR|.3f}} | {{results/band_emissivity.csv:0.LWIR1|.3f}} | {{results/band_emissivity.csv:0.LWIR2|.3f}} |
| Quartz sand | {{results/band_emissivity.csv:1.MWIR|.3f}} | {{results/band_emissivity.csv:1.LWIR1|.3f}} | {{results/band_emissivity.csv:1.LWIR2|.3f}} |
| Grass (crop proxy) | {{results/band_emissivity.csv:2.MWIR|.3f}} | {{results/band_emissivity.csv:2.LWIR1|.3f}} | {{results/band_emissivity.csv:2.LWIR2|.3f}} |
| Concrete | {{results/band_emissivity.csv:3.MWIR|.3f}} | {{results/band_emissivity.csv:3.LWIR1|.3f}} | {{results/band_emissivity.csv:3.LWIR2|.3f}} |
| Asphalt | {{results/band_emissivity.csv:4.MWIR|.3f}} | {{results/band_emissivity.csv:4.LWIR1|.3f}} | {{results/band_emissivity.csv:4.LWIR2|.3f}} |
| Water | {{results/band_emissivity.csv:5.MWIR|.3f}} | {{results/band_emissivity.csv:5.LWIR1|.3f}} | {{results/band_emissivity.csv:5.LWIR2|.3f}} |

MWIR emissivity varies far more between surfaces than LWIR emissivity does.

**Retrieval and error budget.** The true surface temperature is the air temperature at the ground. The at-sensor radiance is $L = \tau[\varepsilon B(T_s) + (1-\varepsilon)L_\downarrow] + L_\uparrow$ (plus reflected sunlight for MWIR by day), with $\tau$ the transmittance, $\varepsilon$ the emissivity, $B$ the Planck function and $L_\downarrow$, $L_\uparrow$ the sky and path radiances. Each method retrieves the surface temperature from that radiance with one input deliberately wrong:

- water vapour ±20 % (the larger error of the two signs);
- emissivity ±0.01 or ±0.02 (independent between bands, and fully correlated as a second case);
- sensor noise (NEdT) 0.1–0.5 K, propagated linearly;
- for the split window, its fit residual.

The terms are added in quadrature. Points where scaling the water vapour would supersaturate the air are computed but excluded from every count and from the summary figure. Full details are in PLAN.md.

# How it was checked

An independent reviewer set pass/fail checks before the main run (`tests/checks/`, plus unit tests; 76 in all). All 76 passed on the final results, re-run before this report was written. An earlier name check was dropped: it forbade naming Oriphim, the maker of Ori and publisher of this study, which the open-study rule allows (the rule concerns the client, who is not named). The report's footer and page header credit Ori (Oriphim). The checks include:

- **Independent recomputation** of every error term in the budget, with the reviewer's own Planck function and inversion.
- **Published reference** (mid-latitude summer). LWIR transmittance agrees within 0.03 with published MODTRAN fits (Rozenstein et al. 2014). For example, in the mid-latitude summer atmosphere at 3 g/cm² the model gives {{results/atmosphere_table.csv:52.tau|.3f}} for LWIR1 and {{results/atmosphere_table.csv:53.tau|.3f}} for LWIR2.
- **Convergence** (mid-latitude summer). Halving the spectral grid changes the LWIR1 transmittance by {{report/results_rekeyed.json:convergence.w3p0__LWIR1.dtau_grid|.1e}} at 3 g/cm² (tolerance 0.002).
- **Zero test.** With no input error, every physics-based retrieval (all but the split window, which has a fit residual) returns the true temperature.
- **No hard-coded answers** in the code, and the split-window noise amplification is within a factor 1.5 of published values (Du et al. 2015).

**No check on the results failed.** The reviewer did, however, flag several claims as overstated in an earlier draft of the conclusions; all were reworded, and the surface-temperature sensitivity run was added in response (notes/review.md).

**What the checks do not cover.** MWIR transmittance has no published reference to compare against; it was checked only for plausibility and against physical bounds.

# What this does not show

From LIMITS.md, most important first:

1. **One surface temperature.** The main budget sets the surface at air temperature. The sensitivity run shows the single-band LWIR water-vapour threshold drops for warmer surfaces, and MWIR by day improves.
2. **Water vapour is the only atmospheric error.** No temperature-profile, aerosol, ozone or spectroscopy error. This flatters MWIR, the band least sensitive to water vapour and the one with no external transmittance reference.
3. **The same emissivity uncertainty in every band.** MWIR emissivity is harder to know in practice. MWIR at night stays under 1 K only up to roughly ±0.03–0.04 by linear scaling; that was not run.
4. **Split window bounds, not an estimate.** Independent and fully correlated band errors bracket the answer; a realistic band-difference uncertainty was not modelled. The coefficients were fitted without noise on these same simulations, which inflates the noise amplification in humid air.
5. **Limited physical coverage.** Tropical up to 5.4 g/cm², mid-latitude summer to 3.8, mid-latitude winter only 0.5–1.1, sub-arctic winter none. Nothing is claimed above 5.4 g/cm².
6. **Error combination.** Worst-sign water-vapour and emissivity errors are combined with one-sigma noise as if independent.
7. **Scope.** Laboratory spectra, one sample per surface; nadir view; no clouds, aerosol, topography, calibration or band-registration errors; Lambertian reflection of the sun.

# How to reproduce

```
uv venv .venv && uv pip install --python .venv/bin/python numpy scipy matplotlib hitran-api pytest
PYTHONPATH=src .venv/bin/python run.py --size full      # about 17 min
PYTHONPATH=src .venv/bin/python -m pytest tests         # unit tests + reviewer checks
.venv/bin/python report/make_summary_figure.py          # the summary figure in this report
.venv/bin/python report/flatten_results.py              # copies results/ values for the report build
```

The numbers in this report are filled in automatically from `results/`. Because some result keys contain dots and bars, which the report builder cannot address, `report/flatten_results.py` first copies those values unchanged into `report/results_rekeyed.json` under renamed keys (no computation).

Inputs are in `data/` unchanged, with sources and checksums in `notes/research.md`. The plan and every assumption are in PLAN.md; all results are in `results/`.

# Main sources

- Anderson et al. 1986, AFGL-TR-86-0110 (standard atmospheres)
- Gordon et al. 2022, JQSRT 277, 107949 (HITRAN2020)
- Mlawer et al. 2012, Phil. Trans. R. Soc. A 370, 2520 (MT_CKD continuum)
- Meerdink et al. 2019, Remote Sens. Environ. 230, 111196 (ECOSTRESS spectral library)
- Gueymard 2004, Solar Energy 76, 423 (solar spectrum)
- Wan & Dozier 1996, IEEE TGRS 34, 892 (split window)
- Rozenstein et al. 2014, Sensors 14, 5768 (reference transmittance)
- Du et al. 2015, Remote Sens. 7, 647 (split-window coefficients and noise)
