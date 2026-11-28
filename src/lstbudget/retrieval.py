"""Forward model, the four retrieval methods and the error budget.

Band radiance model (band-effective):
    L = tau [eps B(Ts) + (1 - eps) Ldn] + Lup + day * (1 - eps) Ssun
Ssun already contains both path transmittances (see rt.py). Lambertian surface.
"""
import numpy as np
from scipy.interpolate import PchipInterpolator

from .rt import band_planck

TGRID = np.arange(150.0, 400.0, 0.01)
_BTAB = {}


def B(band, T):
    if band not in _BTAB:
        _BTAB[band] = band_planck(band, TGRID)
    return np.interp(T, TGRID, _BTAB[band])


def Binv(band, L):
    if band not in _BTAB:
        _BTAB[band] = band_planck(band, TGRID)
    return np.interp(L, _BTAB[band], TGRID)


def dBdT(band, T, h=0.05):
    return (B(band, T + h) - B(band, T - h)) / (2 * h)


class AtmTable:
    """Atmospheric terms vs water vapour for one profile, PCHIP-interpolated in w."""

    def __init__(self, w_nodes, rows, T_surf):
        self.w = np.asarray(w_nodes)
        self.T_surf = T_surf
        self.f = {}
        self.rh = PchipInterpolator(self.w, [r["rh_max"] for r in rows])
        for b in ("MWIR", "LWIR1", "LWIR2"):
            for k in rows[0][b]:
                self.f[(b, k)] = PchipInterpolator(self.w, [r[b][k] for r in rows])

    def get(self, band, w):
        keys = ["tau", "Lup", "Ldn"] + (["Ssun"] if band == "MWIR" else [])
        return {k: float(self.f[(band, k)](w)) for k in keys}


def forward(band, Ts, eps, atm, day=False):
    L = atm["tau"] * (eps * B(band, Ts) + (1 - eps) * atm["Ldn"]) + atm["Lup"]
    if day:
        L += (1 - eps) * atm["Ssun"]
    return L


def invert_single(band, L, eps, atm, day=False):
    x = L - atm["Lup"]
    if day:
        x -= (1 - eps) * atm["Ssun"]
    Bs = (x / atm["tau"] - (1 - eps) * atm["Ldn"]) / eps
    return Binv(band, Bs)


# ----------------------------------------------------------------------------- split window

def sw_features(T1, T2, e1, e2):
    T1, T2, e1, e2 = map(np.atleast_1d, (T1, T2, e1, e2))
    e = 0.5 * (e1 + e2)
    de = e1 - e2
    S = 0.5 * (T1 + T2)
    D = 0.5 * (T1 - T2)
    a = (1 - e) / e
    b = de / e ** 2
    return np.stack([np.ones_like(S), S, S * a, S * b, D, D * a, D * b], axis=1)


class SplitWindow:
    """Generalised split window (Wan & Dozier 1996 form), coefficients fitted to this project's
    simulations by locally weighted least squares in water vapour (triangular kernel, half-width hw)."""

    TS_OFFSETS = (-5.0, 0.0, 5.0, 10.0, 15.0)
    E1 = (0.94, 0.955, 0.97, 0.985, 1.0)
    DE = (-0.025, -0.0125, 0.0, 0.0125, 0.025)

    def __init__(self, tables, w_train=np.arange(0.3, 7.5001, 0.05), hw=0.75):
        X, y, wv = [], [], []
        for tab in tables.values():
            for w in w_train:
                a1, a2 = tab.get("LWIR1", w), tab.get("LWIR2", w)
                for dT in self.TS_OFFSETS:
                    Ts = tab.T_surf + dT
                    for e1 in self.E1:
                        for de in self.DE:
                            e2 = e1 - de
                            if e2 > 1.0 or e2 < 0.9:
                                continue
                            T1 = Binv("LWIR1", forward("LWIR1", Ts, e1, a1))
                            T2 = Binv("LWIR2", forward("LWIR2", Ts, e2, a2))
                            X.append(sw_features(T1, T2, e1, e2)[0])
                            y.append(Ts)
                            wv.append(w)
        self.X, self.y, self.wv = np.array(X), np.array(y), np.array(wv)
        self.hw = hw
        self._cache = {}

    def coeffs(self, w):
        key = round(float(w), 6)
        if key not in self._cache:
            k = np.clip(1 - np.abs(self.wv - w) / self.hw, 0, None)
            m = k > 0
            sw = np.sqrt(k[m])
            c, *_ = np.linalg.lstsq(self.X[m] * sw[:, None], self.y[m] * sw, rcond=None)
            res = self.X[m] @ c - self.y[m]
            rms = float(np.sqrt(np.sum(k[m] * res ** 2) / np.sum(k[m])))
            self._cache[key] = (c, rms)
        return self._cache[key]

    def retrieve(self, T1, T2, e1, e2, w):
        c, _ = self.coeffs(w)
        return float((sw_features(T1, T2, e1, e2) @ c)[0])

    def gains(self, T1, T2, e1, e2, w, h=0.01):
        g1 = (self.retrieve(T1 + h, T2, e1, e2, w) - self.retrieve(T1 - h, T2, e1, e2, w)) / (2 * h)
        g2 = (self.retrieve(T1, T2 + h, e1, e2, w) - self.retrieve(T1, T2 - h, e1, e2, w)) / (2 * h)
        return g1, g2


# ----------------------------------------------------------------------------- error budget

METHODS = ("LWIR_single", "LWIR_split_window", "MWIR_night", "MWIR_day")


def budget_physical(band, tab, w, eps, Ts, deps_list, wv_frac=0.2, day=False):
    """Error terms (K) for a single-band physical inversion."""
    atm = tab.get(band, w)
    L = forward(band, Ts, eps, atm, day)
    out = {"Ts_true": Ts, "bias_zero_perturbation": float(invert_single(band, L, eps, atm, day) - Ts)}
    e_wv = [abs(invert_single(band, L, eps, tab.get(band, w * (1 + s * wv_frac)), day) - Ts) for s in (-1, 1)]
    out["wv"] = float(max(e_wv))
    for d in deps_list:
        e = [abs(invert_single(band, L, min(eps + s * d, 1.0), atm, day) - Ts) for s in (-1, 1)]
        out[f"eps_{d:.2f}"] = float(max(e))
        out[f"eps_{d:.2f}_corr"] = float(max(e))   # single band: same thing
    # noise: dTs/dL * dB/dT(Tb), per K of NEdT
    Tb = Binv(band, L)
    dL = 1e-3 * dBdT(band, Tb)
    dTs = (invert_single(band, L + dL, eps, atm, day) - invert_single(band, L - dL, eps, atm, day)) / (2 * dL)
    out["noise_gain"] = float(abs(dTs) * dBdT(band, Tb))
    out["alg"] = 0.0
    out["tau"] = atm["tau"]
    return out


def budget_split(sw, tab, w, e1, e2, Ts, deps_list, wv_frac=0.2):
    a1, a2 = tab.get("LWIR1", w), tab.get("LWIR2", w)
    T1 = float(Binv("LWIR1", forward("LWIR1", Ts, e1, a1)))
    T2 = float(Binv("LWIR2", forward("LWIR2", Ts, e2, a2)))
    base = sw.retrieve(T1, T2, e1, e2, w)
    out = {"Ts_true": Ts, "bias_zero_perturbation": float(base - Ts)}
    # water vapour error: coefficients chosen for the wrong w, relative to the correct-w retrieval
    out["wv"] = float(max(abs(sw.retrieve(T1, T2, e1, e2, w * (1 + s * wv_frac)) - base) for s in (-1, 1)))
    for d in deps_list:
        d1 = max(abs(sw.retrieve(T1, T2, min(e1 + s * d, 1.0), e2, w) - base) for s in (-1, 1))
        d2 = max(abs(sw.retrieve(T1, T2, e1, min(e2 + s * d, 1.0), w) - base) for s in (-1, 1))
        out[f"eps_{d:.2f}"] = float(np.hypot(d1, d2))
        out[f"eps_{d:.2f}_corr"] = float(max(abs(sw.retrieve(T1, T2, min(e1 + s * d, 1.0),
                                                             min(e2 + s * d, 1.0), w) - base) for s in (-1, 1)))
    g1, g2 = sw.gains(T1, T2, e1, e2, w)
    out["noise_gain"] = float(np.hypot(g1, g2))
    out["alg"] = sw.coeffs(w)[1]
    out["tau"] = 0.5 * (a1["tau"] + a2["tau"])
    return out


def total(terms, deps, nedt, corr=False):
    k = f"eps_{deps:.2f}" + ("_corr" if corr else "")
    return float(np.sqrt(terms["wv"] ** 2 + terms[k] ** 2 + (nedt * terms["noise_gain"]) ** 2 + terms["alg"] ** 2))
