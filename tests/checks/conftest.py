"""Shared loaders and an INDEPENDENT band-Planck implementation for the Sceptic's checks.

These checks run against the FULL results in results/ (not results/pilot/). They skip until
results/error_budget.csv and results/convergence.json exist.

Band limits, physical constants and reference values here are typed in from PLAN.md and
notes/research.md on purpose: they do not import the project's constants, so a typo in
src/ is caught rather than inherited.
"""
import csv
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.interpolate import PchipInterpolator

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results"

# PLAN.md: bands in um
BANDS_UM = {"MWIR": (3.5, 4.1), "LWIR1": (10.5, 11.5), "LWIR2": (11.5, 12.5)}
PROFILES = ("tropical", "midlat_summer", "midlat_winter", "subarctic_winter")
SURFACES = ("soil_loam", "soil_quartz_sand", "grass_crop_proxy", "concrete", "asphalt", "water")
METHODS = ("LWIR_single", "LWIR_split_window", "MWIR_night", "MWIR_day")
W_MAP = np.round(np.arange(0.5, 6.0001, 0.1), 2)
W_TABLE = np.round(np.arange(0.5, 6.0001, 0.5), 2)
NEDT = np.round(np.arange(0.1, 0.5001, 0.05), 3)
DEPS = (0.01, 0.02)
NEDT_REF = 0.2
WV_FRAC = 0.2

# CODATA: 2hc^2 [W m-2 sr-1 (cm-1)^-4] and hc/k [cm K]
C1 = 1.191042972e-8
C2 = 1.438776877


def band_cm(band):
    lo_um, hi_um = BANDS_UM[band]
    return 1e4 / hi_um, 1e4 / lo_um


def um_factor(band):
    """dnu/dlambda over the band: per-cm-1 band mean -> per-um band mean."""
    lo, hi = BANDS_UM[band]
    return (1e4 / lo - 1e4 / hi) / (hi - lo)


_NU = {}


def _nu(band, dnu=0.1):
    if band not in _NU:
        lo, hi = band_cm(band)
        _NU[band] = np.linspace(lo, hi, int(round((hi - lo) / dnu)) + 1)
    return _NU[band]


def Bband(band, T):
    """Band-mean Planck radiance per wavenumber (rectangular response), vectorised in T."""
    nu = _nu(band)
    T = np.atleast_1d(np.asarray(T, float))
    x = C2 * nu[None, :] / T[:, None]
    b = C1 * nu[None, :] ** 3 / np.expm1(x)
    return np.trapezoid(b, nu, axis=1) / (nu[-1] - nu[0])


def dBband(band, T):
    nu = _nu(band)
    T = np.atleast_1d(np.asarray(T, float))
    x = C2 * nu[None, :] / T[:, None]
    b = C1 * nu[None, :] ** 3 / np.expm1(x)
    db = b * x * np.exp(x) / np.expm1(x) / T[:, None]
    return np.trapezoid(db, nu, axis=1) / (nu[-1] - nu[0])


def Binv(band, L, T0=280.0):
    """Newton inversion of Bband."""
    L = np.atleast_1d(np.asarray(L, float))
    T = np.full(L.shape, T0)
    for _ in range(60):
        T = np.clip(T - (Bband(band, T) - L) / dBband(band, T), 120.0, 450.0)
    return T


def _need(*names):
    missing = [n for n in names if not (RES / n).exists()]
    if missing:
        pytest.skip(f"full results not present yet: {missing}")


def read_csv(name):
    with open(RES / name, newline="") as f:
        return list(csv.DictReader(f))


@pytest.fixture(scope="session")
def budget():
    _need("error_budget.csv", "convergence.json")
    return read_csv("error_budget.csv")


@pytest.fixture(scope="session")
def passmap():
    _need("pass_map.csv", "convergence.json")
    return read_csv("pass_map.csv")


@pytest.fixture(scope="session")
def atmtable():
    _need("atmosphere_table.csv", "convergence.json")
    return read_csv("atmosphere_table.csv")


@pytest.fixture(scope="session")
def emis():
    _need("band_emissivity.csv", "convergence.json")
    return {r["surface"]: {b: float(r[b]) for b in BANDS_UM} for r in read_csv("band_emissivity.csv")}


@pytest.fixture(scope="session")
def nodes():
    _need("atmosphere_nodes.json", "convergence.json")
    return json.loads((RES / "atmosphere_nodes.json").read_text())


@pytest.fixture(scope="session")
def summary():
    _need("summary.json", "convergence.json")
    return json.loads((RES / "summary.json").read_text())


@pytest.fixture(scope="session")
def conv():
    _need("convergence.json")
    return json.loads((RES / "convergence.json").read_text())


@pytest.fixture(scope="session")
def swcoef():
    _need("split_window_coefficients.json", "convergence.json")
    return json.loads((RES / "split_window_coefficients.json").read_text())


@pytest.fixture(scope="session")
def atm(nodes):
    """PCHIP interpolators in w of the line-by-line node values (per cm-1), as PLAN specifies."""
    out = {}
    for p in PROFILES:
        rows = sorted([r for r in nodes if r["profile"] == p], key=lambda r: r["w"])
        w = np.array([r["w"] for r in rows])
        for b in BANDS_UM:
            for k in rows[0][b]:
                out[(p, b, k)] = PchipInterpolator(w, [r[b][k] for r in rows])
    return out


def atm_at(atm, p, band, w):
    keys = ["tau", "Lup", "Ldn"] + (["Ssun"] if band == "MWIR" else [])
    return {k: float(atm[(p, band, k)](w)) for k in keys}
