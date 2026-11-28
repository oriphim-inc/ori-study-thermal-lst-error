"""C9-C11 LWIR split window (generalised Wan & Dozier form, coefficients fitted in-project).

C9  Reproduction from split_window_coefficients.json at the 12 table w values: brightness
    temperatures from the independent Planck, then the fitted form; zero-perturbation case
    bias, noise gain sqrt(g1^2+g2^2) with g1 = (A+B)/2, g2 = (A-B)/2, and both emissivity
    terms must match error_budget.csv to 1 % + 5e-3 K.
C10 Fit sanity: case bias |bias| <= max(5 x fit RMS, 0.05 K) for every physical case (all
    surfaces lie inside the training emissivity range); fit RMS <= 2x the Du et al. (2015)
    RMSE for the overlapping water-vapour class (only 4 profiles here, so it should be lower).
C11 Noise gain vs Du et al. (2015) TIRS coefficients (notes 5b): median gain in each class
    within [1/1.5, 1.5] x the Du envelope (Ti-Tj from -1 to 4 K).  Factor 1.5 allows for the
    band placement (10.5-11.5 vs 10.6-11.19 um), different training data and the b7 term.
    Common-mode emissivity sensitivity (eps_0.01_corr) at w = 1-3: median in [0.40, 0.85] K,
    around Rozenstein et al. (2014) Table 3 (0.55-0.65 K per 0.01).
"""
import numpy as np

from conftest import Bband, Binv, atm_at, W_TABLE, DEPS

DU = [  # (w_lo, w_hi, b0..b7, RMSE)
    (0.0, 2.5, [-2.78009, 1.01408, 0.15833, -0.34991, 4.04487, 3.55414, -8.88394, 0.09152], 0.34),
    (2.0, 3.5, [11.00824, 0.95995, 0.17243, -0.28852, 7.11492, 0.42684, -6.62025, -0.06381], 0.60),
    (3.0, 4.5, [9.62610, 0.96202, 0.13834, -0.17262, 7.87883, 5.17910, -13.26611, -0.07603], 0.71),
    (4.0, 5.5, [0.61258, 0.99124, 0.10051, -0.09664, 7.85758, 6.86626, -15.00742, -0.01185], 0.86),
    (5.0, 6.3, [-0.34808, 0.98123, 0.05599, -0.03518, 11.96444, 9.06710, -14.74085, -0.20471], None),
]


def _feat(T1, T2, e1, e2):
    e, de = 0.5 * (e1 + e2), e1 - e2
    S, D = 0.5 * (T1 + T2), 0.5 * (T1 - T2)
    a, b = (1 - e) / e, de / e ** 2
    return np.array([1, S, S * a, S * b, D, D * a, D * b]), a, b


def _sw(c, T1, T2, e1, e2):
    return float(_feat(T1, T2, e1, e2)[0] @ c)


def _bt(band, Ts, eps, a):
    L = a["tau"] * (eps * Bband(band, Ts) + (1 - eps) * a["Ldn"]) + a["Lup"]
    return float(Binv(band, L)[0])


def _sw_rows(budget):
    return [r for r in budget if r["method"] == "LWIR_split_window"]


def test_reproduce_from_coefficients(budget, emis, atm, swcoef):
    bad = []
    for r in _sw_rows(budget):
        w = round(float(r["w"]), 2)
        if w not in set(W_TABLE.tolist()):
            continue
        c = np.array(swcoef["by_w"][f"{w:.1f}"]["coeffs"])
        p, Ts = r["profile"], float(r["Ts_true"])
        e1, e2 = emis[r["surface"]]["LWIR1"], emis[r["surface"]]["LWIR2"]
        T1 = _bt("LWIR1", Ts, e1, atm_at(atm, p, "LWIR1", w))
        T2 = _bt("LWIR2", Ts, e2, atm_at(atm, p, "LWIR2", w))
        base = _sw(c, T1, T2, e1, e2)
        _, a, b = _feat(T1, T2, e1, e2)
        A = c[1] + c[2] * a + c[3] * b
        B = c[4] + c[5] * a + c[6] * b
        exp = {"bias_zero_perturbation": base - Ts, "noise_gain": float(np.hypot((A + B) / 2, (A - B) / 2)),
               "alg": swcoef["by_w"][f"{w:.1f}"]["rms_K"]}
        for d in DEPS:
            d1 = max(abs(_sw(c, T1, T2, min(e1 + s * d, 1), e2) - base) for s in (-1, 1))
            d2 = max(abs(_sw(c, T1, T2, e1, min(e2 + s * d, 1)) - base) for s in (-1, 1))
            exp[f"eps_{d:.2f}"] = float(np.hypot(d1, d2))
            exp[f"eps_{d:.2f}_corr"] = max(abs(_sw(c, T1, T2, min(e1 + s * d, 1), min(e2 + s * d, 1)) - base)
                                           for s in (-1, 1))
        for k, v in exp.items():
            if abs(float(r[k]) - v) > 5e-3 + 0.01 * abs(v):
                bad.append((p, w, r["surface"], k, float(r[k]), v))
    assert not bad, f"{len(bad)} mismatches, e.g. {bad[:8]}"


def test_case_bias_within_fit_rms(budget):
    bad = [(r["profile"], r["w"], r["surface"], r["bias_zero_perturbation"], r["alg"])
           for r in _sw_rows(budget) if not int(r["unphysical"])
           and abs(float(r["bias_zero_perturbation"])) > max(5 * float(r["alg"]), 0.05)]
    assert not bad, bad[:8]


def test_fit_rms_vs_du(budget):
    for lo, hi, _, rmse in DU:
        if rmse is None:
            continue
        a = [float(r["alg"]) for r in _sw_rows(budget) if lo <= float(r["w"]) <= hi]
        if a:
            assert np.median(a) <= 2 * rmse, (lo, hi, np.median(a), rmse)


def _du_gain(b, e1, e2, dT):
    e, de = 0.5 * (e1 + e2), e1 - e2
    A = b[1] + b[2] * (1 - e) / e + b[3] * de / e ** 2
    B = b[4] + b[5] * (1 - e) / e + b[6] * de / e ** 2
    g1 = A / 2 + B / 2 + 2 * b[7] * dT
    g2 = A / 2 - B / 2 - 2 * b[7] * dT
    return np.hypot(g1, g2)


def test_noise_gain_vs_du(budget, emis):
    out = []
    for lo, hi, b, _ in DU:
        rr = [r for r in _sw_rows(budget) if lo <= float(r["w"]) <= hi and not int(r["unphysical"])]
        if not rr:
            continue
        ours = np.median([float(r["noise_gain"]) for r in rr])
        env = [[_du_gain(b, emis[r["surface"]]["LWIR1"], emis[r["surface"]]["LWIR2"], dT)
                for dT in np.linspace(-1, 4, 11)] for r in rr]
        du_lo, du_hi = np.median([min(e) for e in env]), np.median([max(e) for e in env])
        out.append((lo, hi, ours, du_lo, du_hi))
        assert du_lo / 1.5 <= ours <= 1.5 * du_hi, out


def test_common_mode_emissivity_vs_rozenstein(budget):
    v = [float(r["eps_0.01_corr"]) for r in _sw_rows(budget)
         if 1.0 <= float(r["w"]) <= 3.0 and not int(r["unphysical"])]
    assert 0.40 <= np.median(v) <= 0.85, np.median(v)
