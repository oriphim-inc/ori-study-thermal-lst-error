"""C3 Atmospheric physics limits and C4 agreement with independent references.

Rigorous bounds used (each follows from the non-scattering LTE equations, band-averaged):
  0 < tau < 1, 0 < tau_sun < 1
  tau decreases strictly with w; Lup and Ldn increase with w (more absorber, same T profile)
  tau^(1/mu0) <= tau_sun <= tau           (Jensen: mean(t^a) >= mean(t)^a for a = 1/mu0 > 1)
  min_nu B(Tmin) (1 - tau) <= Lup <= max_nu B(Tmax) (1 - tau)   (Tmin/Tmax of the profile, 0-70 km)
  0 < Ldn <= max_nu B(Tmax)
  Ldn > Lup                              (hemispheric path from the warm lower layers vs nadir)
"""
import numpy as np
import pytest

from conftest import (PROFILES, BANDS_UM, W_TABLE, C1, C2, band_cm, um_factor)

MU0 = np.cos(np.radians(30.0))   # PLAN: solar zenith 30 deg


def _profile_T_range(p):
    from lstbudget import profiles as pr
    f = {"tropical": "tro.atm", "midlat_summer": "mls.atm", "midlat_winter": "mlw.atm",
         "subarctic_winter": "saw.atm"}[p]
    prof = pr.load_profile(f)
    m = prof["z"] <= 70.0
    return float(prof["T"][m].min()), float(prof["T"][m].max())


def _planck_edges(band, T):
    lo, hi = band_cm(band)
    nu = np.linspace(lo, hi, 2001)
    b = C1 * nu ** 3 / np.expm1(C2 * nu / T)
    return b.min(), b.max()


def _rows(nodes, p):
    return sorted([r for r in nodes if r["profile"] == p], key=lambda r: r["w"])


def test_transmittance_in_unit_interval(nodes, atmtable):
    for r in nodes:
        for b in BANDS_UM:
            assert 0.0 < r[b]["tau"] < 1.0, (r["profile"], r["w"], b)
        assert 0.0 < r["MWIR"]["tau_sun"] < 1.0
    for r in atmtable:
        assert 0.0 < float(r["tau"]) < 1.0


def test_monotone_in_water_vapour(nodes, atmtable):
    for p in PROFILES:
        rows = _rows(nodes, p)
        for b in BANDS_UM:
            tau = np.array([r[b]["tau"] for r in rows])
            lup = np.array([r[b]["Lup"] for r in rows])
            ldn = np.array([r[b]["Ldn"] for r in rows])
            assert np.all(np.diff(tau) < 0), (p, b, "tau not strictly decreasing in w")
            assert np.all(np.diff(lup) > 0), (p, b, "Lup not increasing in w")
            assert np.all(np.diff(ldn) > 0), (p, b, "Ldn not increasing in w")
            t = [float(r["tau"]) for r in atmtable if r["profile"] == p and r["band"] == b]
            assert np.all(np.diff(t) <= 0), (p, b, "tabulated tau not decreasing")


def test_sun_path_transmittance_bounds(nodes):
    for r in nodes:
        t, ts = r["MWIR"]["tau"], r["MWIR"]["tau_sun"]
        assert t ** (1 / MU0) - 1e-6 <= ts <= t + 1e-6, (r["profile"], r["w"], t, ts)


def test_radiances_bounded_by_planck(nodes):
    for p in PROFILES:
        Tmin, Tmax = _profile_T_range(p)
        for r in _rows(nodes, p):
            for b in BANDS_UM:
                a = r[b]
                lo_min, _ = _planck_edges(b, Tmin)
                _, hi_max = _planck_edges(b, Tmax)
                assert lo_min * (1 - a["tau"]) <= a["Lup"] <= hi_max * (1 - a["tau"]), (p, r["w"], b, a)
                assert 0 < a["Ldn"] <= hi_max, (p, r["w"], b, a)
                assert a["Ldn"] > a["Lup"], (p, r["w"], b, a)


def test_solar_term_magnitude(nodes):
    """Ssun = mean(E mu0 tau_sun tau)/pi.  Independent: Gueymard (2004) gives 6.32 W m-2 over
    3.5-4.1 um (notes 4), i.e. a band-mean 6.32/418.1 W m-2 (cm-1)-1.  The band mean of a
    product of positively correlated transmittances is >= the product of means, so the ratio
    to E mu0 tau_sun tau / pi should be in [0.97, 1.15].  Catches mW/nm vs W/um vs per-cm-1 slips."""
    lo, hi = band_cm("MWIR")
    E = 6.32 / (hi - lo)
    for r in nodes:
        a = r["MWIR"]
        ref = E * MU0 * a["tau_sun"] * a["tau"] / np.pi
        assert 0.97 <= a["Ssun"] / ref <= 1.15, (r["profile"], r["w"], a["Ssun"] / ref)


def test_table_equals_interpolated_nodes(atmtable, atm):
    """atmosphere_table.csv (per um) is the PCHIP interpolation of the line-by-line nodes (per cm-1)
    times dnu/dlambda; tolerance = print rounding (4 decimals)."""
    for r in atmtable:
        p, b, w = r["profile"], r["band"], float(r["w_gcm2"])
        assert abs(float(r["tau"]) - float(atm[(p, b, "tau")](w))) <= 1.5e-4
        for col, k in (("Lup_W_m2_sr_um", "Lup"), ("Ldn_W_m2_sr_um", "Ldn")):
            v = float(atm[(p, b, k)](w)) * um_factor(b)
            assert abs(float(r[col]) - v) <= 1.5e-4 + 1e-4 * v, (p, b, w, col, r[col], v)


def test_native_profiles_match_afgl(nodes, budget):
    """Surface temperature and native water column vs notes 2a (T0: 0.05 K; W: 5 %, the
    difference allowed for layer refinement and integration scheme)."""
    ref = {"tropical": (299.7, 4.20), "midlat_summer": (294.2, 2.98),
           "midlat_winter": (272.2, 0.86), "subarctic_winter": (257.2, 0.42)}
    for p, (T0, W) in ref.items():
        r = next(r for r in nodes if r["profile"] == p)
        assert abs(r["T_surf"] - T0) < 0.05, (p, r["T_surf"])
        assert abs(r["w_native"] / W - 1) < 0.05, (p, r["w_native"])
        ts = {float(b["Ts_true"]) for b in budget if b["profile"] == p}
        assert all(abs(t - T0) < 0.05 for t in ts), (p, ts)


def test_rh_flag(nodes, budget):
    """RH scales exactly with w (T fixed): max_RH/w constant per profile (1 %); the native
    AFGL profile (w <= 0.95 w_native) must not be flagged; flag == (max_RH > 100)."""
    wn = {r["profile"]: r["w_native"] for r in nodes}
    for p in PROFILES:
        rr = [b for b in budget if b["profile"] == p and b["method"] == "LWIR_single"
              and b["surface"] == "soil_loam"]
        k = np.array([float(b["max_RH"]) / float(b["w"]) for b in rr])
        assert np.ptp(k) / k.mean() < 0.01, (p, k.min(), k.max())
        for b in rr:
            assert int(b["unphysical"]) == int(float(b["max_RH"]) > 100), b
            if float(b["w"]) <= 0.95 * wn[p]:
                assert int(b["unphysical"]) == 0, (p, b["w"], b["max_RH"])
    for b in budget:
        assert int(b["unphysical"]) == int(float(b["max_RH"]) > 100)


# ---------------------------------------------------------------- independent reference (C4)

ROZ = {"LWIR1": (-0.1134, 1.0335), "LWIR2": (-0.1546, 1.0078)}   # notes 5a, MLS, MODTRAN


@pytest.mark.parametrize("band", ["LWIR1", "LWIR2"])
def test_rozenstein_2014_midlat_summer(atmtable, band):
    """Rozenstein et al. (2014) Table 2 MODTRAN fits, mid-latitude summer, valid 0.5-3 g/cm2.
    Tolerance |dtau| <= 0.03 = 3x the fit SEE (~0.01), covering the band-edge difference
    (TIRS B10 10.6-11.19 um vs 10.5-11.5 um here) and MODTRAN band model / older continuum
    vs line-by-line + MT_CKD 4.3.  Slope between w = 1 and 3 within 20 % of the fitted slope."""
    a, c = ROZ[band]
    t = {float(r["w_gcm2"]): float(r["tau"]) for r in atmtable
         if r["profile"] == "midlat_summer" and r["band"] == band}
    for w in W_TABLE[W_TABLE <= 3.0]:
        ref = a * w + c
        assert abs(t[w] - ref) <= 0.03, (band, w, t[w], ref)
    slope = (t[3.0] - t[1.0]) / 2.0
    assert abs(slope / a - 1) <= 0.20, (band, slope, a)


def test_mwir_transmittance_plausible(atmtable):
    """Unsourced plausibility only (notes 5a): MWIR nadir tau for mid-latitude at w <= 3 in
    [0.6, 0.95]; MWIR less water-sensitive than LWIR2 (smaller drop from w=0.5 to 3)."""
    for p in ("midlat_summer", "midlat_winter"):
        t = {(float(r["w_gcm2"]), r["band"]): float(r["tau"]) for r in atmtable if r["profile"] == p}
        for w in W_TABLE[W_TABLE <= 3.0]:
            assert 0.6 <= t[(w, "MWIR")] <= 0.95, (p, w, t[(w, "MWIR")])
        assert t[(0.5, "MWIR")] - t[(3.0, "MWIR")] < t[(0.5, "LWIR2")] - t[(3.0, "LWIR2")]
