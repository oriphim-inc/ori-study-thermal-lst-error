"""AFGL standard atmospheres (Anderson et al. 1986) read from the RFM .atm copies in data/afgl_rfm/.

Layers are built by interpolation, the H2O profile is scaled to a target total column, and
supersaturation is flagged with the Magnus formula (Alduchov & Eskridge 1996).
"""
import os
import re
import numpy as np

from .constants import DATA, G0, M_AIR, NA, KB, PRESENT_DAY_PPMV, N2_VMR

M_H2O = 18.01528e-3  # kg/mol


def read_atm(path):
    """Parse an RFM .atm file into a dict of numpy arrays (HGT km, PRE hPa, TEM K, gases ppmv)."""
    with open(path) as f:
        txt = f.read()
    out = {}
    blocks = re.split(r"^\*", txt, flags=re.M)[1:]
    for b in blocks:
        head, _, body = b.partition("\n")
        name = head.split()[0]
        if name == "END":
            break
        vals = np.array([float(v) for v in re.findall(r"[-+0-9.Ee]+", body.replace(",", " "))])
        out[name] = vals
    return out


def load_profile(name_file):
    p = read_atm(os.path.join(DATA, "afgl_rfm", name_file))
    prof = {"z": p["HGT"], "p": p["PRE"], "T": p["TEM"]}
    for g in ("H2O", "CO2", "O3", "N2O", "CO", "CH4"):
        prof[g] = p[g].copy()
    # ASSUMPTION: scale long-lived gases to present-day surface values (constant ratio with height)
    for g, v in PRESENT_DAY_PPMV.items():
        prof[g] = prof[g] * (v / prof[g][0])
    return prof


def make_layers(prof, top_km=70.0):
    """Refine levels: 0.25 km to 10 km, 1 km to 25 km, native levels above (to top_km)."""
    z_native = prof["z"]
    zl = np.concatenate([np.arange(0, 10, 0.25), np.arange(10, 25, 1.0),
                         z_native[(z_native >= 25) & (z_native <= top_km)]])
    zl = np.unique(zl)
    lev = {"z": zl,
           "p": np.exp(np.interp(zl, z_native, np.log(prof["p"]))),
           "T": np.interp(zl, z_native, prof["T"])}
    for g in ("H2O", "CO2", "O3", "N2O", "CO", "CH4"):
        lev[g] = np.exp(np.interp(zl, z_native, np.log(np.maximum(prof[g], 1e-12))))
    # layers between consecutive levels
    lay = {}
    dp = (lev["p"][:-1] - lev["p"][1:]) * 100.0          # Pa
    lay["p"] = (lev["p"][:-1] - lev["p"][1:]) / np.log(lev["p"][:-1] / lev["p"][1:])  # hPa, log-mean
    # Curtis-Godson-like: pressure-weighted temperature over the layer (linear in z)
    lay["T"] = 0.5 * (lev["T"][:-1] + lev["T"][1:])
    lay["dz_cm"] = (zl[1:] - zl[:-1]) * 1e5
    n_air_col = dp / (M_AIR * G0) * NA / 1e4           # molecules/cm^2 of (moist, approx) air
    lay["Nair"] = n_air_col
    for g in ("H2O", "CO2", "O3", "N2O", "CO", "CH4"):
        lay[g] = 0.5 * (lev[g][:-1] + lev[g][1:]) * 1e-6   # mole fraction
    lay["n_air"] = lay["p"] * 100.0 / (KB * lay["T"]) * 1e-6   # molecules/cm^3
    lay["z_mid"] = 0.5 * (zl[1:] + zl[:-1])
    return lev, lay


def h2o_column_gcm2(lay):
    """Total column water vapour in g/cm^2."""
    return float(np.sum(lay["H2O"] * lay["Nair"]) * M_H2O * 1e3 / NA)


def scale_h2o(lay, target_gcm2):
    out = dict(lay)
    f = target_gcm2 / h2o_column_gcm2(lay)
    out["H2O"] = lay["H2O"] * f
    return out


def sat_vapour_hpa(T):
    """Magnus formula (Alduchov & Eskridge 1996): over water for T >= 273.15 K, over ice below."""
    t = np.asarray(T) - 273.15
    ew = 6.1094 * np.exp(17.625 * t / (t + 243.04))
    ei = 6.1121 * np.exp(22.587 * t / (t + 273.86))
    return np.where(t >= 0, ew, ei)


def max_rh_below(lay, z_km=10.0):
    """Maximum relative humidity (%) in layers below z_km."""
    m = lay["z_mid"] < z_km
    e = lay["H2O"][m] * lay["p"][m]
    return float(np.max(100 * e / sat_vapour_hpa(lay["T"][m])))
