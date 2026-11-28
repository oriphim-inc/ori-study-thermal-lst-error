"""C6-C8 Single-band physical methods (LWIR_single, MWIR_night, MWIR_day).

C6 zero-perturbation bias |dT| < 1e-3 K (forward and inverse share the same model: PLAN says
   "exactly"; 1e-3 K allows only table-interpolation round-off).
C7 every error term reproduced independently: own band-Planck, own inversion, the PLAN
   equations, atmosphere = PCHIP of the line-by-line nodes.  Tolerance 1 % + 2e-3 K
   (CSV prints 5 significant figures; the project's Planck table is 0.01 K).
C8 emissivity sensitivity, night and LWIR, below the analytic physical bound of notes 5c
   dT <= (lambda T^2/c2)(d/(eps-d))(1 - exp(-c2/(lambda T))), lambda = long band edge (the
   bound grows with lambda), +2 % slack; and the d=0.02 term is 1.8-2.3x the d=0.01 term.
"""
import numpy as np
import pytest

from conftest import (Bband, dBband, Binv, atm_at, BANDS_UM, DEPS, WV_FRAC)

PHYS = {"LWIR_single": ("LWIR1", False), "MWIR_night": ("MWIR", False), "MWIR_day": ("MWIR", True)}


def _phys_rows(budget, method):
    return [r for r in budget if r["method"] == method]


def test_zero_perturbation_bias(budget, summary):
    b = [abs(float(r["bias_zero_perturbation"])) for r in budget if r["method"] in PHYS]
    assert max(b) < 1e-3, max(b)
    assert summary["max_abs_zero_perturbation_bias_physical_methods_K"] < 1e-3


def _forward(band, Ts, eps, a, day):
    L = a["tau"] * (eps * Bband(band, Ts) + (1 - eps) * a["Ldn"]) + a["Lup"]
    if day:
        L = L + (1 - eps) * a["Ssun"]
    return L


def _invert(band, L, eps, a, day):
    x = L - a["Lup"]
    if day:
        x = x - (1 - eps) * a["Ssun"]
    return Binv(band, (x / a["tau"] - (1 - eps) * a["Ldn"]) / eps)


def _close(got, want, rel=0.01, ab=2e-3):
    return abs(got - want) <= ab + rel * abs(want)


@pytest.mark.parametrize("method", list(PHYS))
def test_error_terms_reproduced(budget, emis, atm, method):
    band, day = PHYS[method]
    rows = _phys_rows(budget, method)
    bad = []
    for r in rows:
        p, w, Ts = r["profile"], float(r["w"]), float(r["Ts_true"])
        eps = emis[r["surface"]][band]
        a = atm_at(atm, p, band, w)
        L = _forward(band, Ts, eps, a, day)
        # water vapour +-20 %
        wv = max(abs(float(_invert(band, L, eps, atm_at(atm, p, band, w * (1 + s * WV_FRAC)), day)[0]) - Ts)
                 for s in (-1, 1))
        exp = {"wv": wv}
        for d in DEPS:
            exp[f"eps_{d:.2f}"] = max(abs(float(_invert(band, L, min(eps + s * d, 1.0), a, day)[0]) - Ts)
                                      for s in (-1, 1))
        Tb = Binv(band, L)[0]
        exp["noise_gain"] = float(dBband(band, Tb)[0] / (a["tau"] * eps * dBband(band, Ts)[0]))
        exp["tau"] = a["tau"]
        for k, v in exp.items():
            if not _close(float(r[k]), v):
                bad.append((p, w, r["surface"], k, float(r[k]), v))
    assert not bad, f"{len(bad)} mismatches, e.g. {bad[:8]}"


@pytest.mark.parametrize("method", ["LWIR_single", "MWIR_night"])
def test_emissivity_analytic_bound(budget, emis, method):
    band, _ = PHYS[method]
    lam = BANDS_UM[band][1]
    c2 = 14388.0
    bad = []
    for r in _phys_rows(budget, method):
        T = float(r["Ts_true"])
        eps = emis[r["surface"]][band]
        for d in DEPS:
            bound = (lam * T ** 2 / c2) * (d / (eps - d)) * (1 - np.exp(-c2 / (lam * T)))
            v = float(r[f"eps_{d:.2f}"])
            if not (0 < v <= 1.02 * bound):
                bad.append((r["profile"], r["w"], r["surface"], d, v, bound))
    assert not bad, bad[:8]


def test_emissivity_term_linear_in_d(budget):
    """Linear regime only (eps_0.02 < 2 K): beyond that the Planck inversion is legitimately
    nonlinear (e.g. MWIR by day over cold scenes, where reflected sun >> emitted radiance)."""
    bad = []
    for r in budget:
        e1, e2 = float(r["eps_0.01"]), float(r["eps_0.02"])
        if e1 > 1e-3 and e2 < 2.0 and not (1.8 <= e2 / e1 <= 2.3):
            bad.append((r["profile"], r["w"], r["surface"], r["method"], e1, e2))
    assert not bad, bad[:8]


def test_single_band_correlated_equals_independent(budget):
    for r in budget:
        if r["method"] in PHYS:
            for d in DEPS:
                assert float(r[f"eps_{d:.2f}"]) == float(r[f"eps_{d:.2f}_corr"])


def test_noise_gain_order_of_magnitude(budget, emis):
    """Night/LWIR single band: gain = B'(Tb)/(tau eps B'(Ts)) with Tb <~ Ts, so
    0 < gain <= 1.5/(tau eps).  (Day MWIR is excluded: reflected sun makes Tb > Ts; it is
    covered by the exact reproduction above.)"""
    for r in budget:
        if r["method"] in ("LWIR_single", "MWIR_night"):
            band = PHYS[r["method"]][0]
            g, t, e = float(r["noise_gain"]), float(r["tau"]), emis[r["surface"]][band]
            assert 0 < g <= 1.5 / (t * e), (r["profile"], r["w"], r["surface"], r["method"], g)
