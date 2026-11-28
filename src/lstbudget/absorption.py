"""Gas optical depths: HITRAN lines (Voigt, 25 cm-1 cut with pedestal removed),
MT_CKD 4.3 water-vapour continuum, and HITRAN N2-N2 collision-induced absorption.

Sources (see notes/research.md and PLAN.md):
  HITRAN2020 line list (Gordon et al. 2022), fetched from hitran.org/lbl/api -> data/hitran/
  TIPS-2021 partition sums (Gamache et al. 2021) through HAPI (Kochanov et al. 2016)
  MT_CKD 4.3 (Mlawer et al. 2012; 2023) -> data/mtckd/absco-ref_wv-mt-ckd.nc
  N2-N2 CIA (Karman et al. 2019; Lafferty et al. 1996) -> data/hitran_cia/N2-N2_2021.cia
"""
import io
import os
import contextlib
import numpy as np
from scipy.special import voigt_profile
from scipy.io import netcdf_file

from .constants import DATA, C2_CM, T_REF, ATM_HPA, KB, C, AMU, LINE_CUTOFF_CM, N2_VMR, GASES

with contextlib.redirect_stdout(io.StringIO()):
    import hapi  # only for TIPS-2021 partition sums and isotopologue masses

# ----------------------------------------------------------------------------- lines

ISO_CHAR = {str(i): i for i in range(1, 10)}
ISO_CHAR.update({"0": 10, "A": 11, "B": 12})


def read_par(path):
    """Read a HITRAN 160-character .par file into a dict of arrays."""
    rows = {k: [] for k in ("M", "I", "nu", "S", "gair", "gself", "E", "nair", "dair")}
    with open(path) as f:
        for ln in f:
            if len(ln.rstrip("\n")) < 67:
                continue
            rows["M"].append(int(ln[0:2]))
            rows["I"].append(ISO_CHAR[ln[2]])
            rows["nu"].append(float(ln[3:15]))
            rows["S"].append(float(ln[15:25]))
            rows["gair"].append(float(ln[35:40]))
            rows["gself"].append(float(ln[40:45]))
            rows["E"].append(float(ln[45:55]))
            rows["nair"].append(float(ln[55:59]))
            rows["dair"].append(float(ln[59:67]))
    return {k: np.array(v) for k, v in rows.items()}


_LINES = {}


def load_lines(region):
    """region 'lw' or 'mw'."""
    if region not in _LINES:
        fn = {"lw": "hitran_lw_775-977.par", "mw": "hitran_mw_2414-2882.par"}[region]
        _LINES[region] = read_par(os.path.join(DATA, "hitran", fn))
    return _LINES[region]


def select_lines(lines, mol, s_min):
    m = (lines["M"] == mol) & (lines["S"] >= s_min)
    return {k: v[m] for k, v in lines.items()}


_Q = {}


def qratio(M, I, T):
    """Q(296)/Q(T) from TIPS-2021."""
    key = (M, I)
    T = np.atleast_1d(T).astype(float)
    with contextlib.redirect_stdout(io.StringIO()):
        q = np.array(hapi.partitionSum(M, I, list(T)))
        qr = float(hapi.partitionSum(M, I, [T_REF])[0]) if key not in _Q else _Q[key]
    _Q[key] = qr
    return qr / q


def iso_mass_kg(M, I):
    with contextlib.redirect_stdout(io.StringIO()):
        return hapi.molecularMass(M, I) * AMU


class Grid:
    """Uniform fine wavenumber grid with a coarse companion for line wings."""

    def __init__(self, nu_lo, nu_hi, dnu, dnu_coarse=0.1):
        self.dnu = dnu
        self.nu = np.arange(nu_lo, nu_hi + 0.5 * dnu, dnu)
        self.dnc = dnu_coarse
        self.nuc = np.arange(nu_lo - dnu_coarse, nu_hi + 2 * dnu_coarse, dnu_coarse)


def _lorentz(x, g):
    return g / np.pi / (x * x + g * g)


def line_tau(grid, lines, p_hpa, T, vmr, ncol, p_self_hpa=None, xc=1.0, chunk=3000):
    """Optical depth of one layer from a set of lines (all of one molecule).

    p_hpa: layer pressure, T: temperature, vmr: molecule mole fraction, ncol: molecule column
    (molecules/cm^2). p_self_hpa: partial pressure of the self-broadener (H2O only).
    Core |dnu| < xc on the fine grid with the exact Voigt; wings on the coarse grid as a
    smooth Lorentz-matched function W; total line cut at 25 cm-1 with the value there removed.
    """
    nu = grid.nu
    tau = np.zeros(nu.size)
    tauc = np.zeros(grid.nuc.size)
    if lines["nu"].size == 0 or ncol <= 0:
        return tau
    p_atm = p_hpa / ATM_HPA
    ps = 0.0 if p_self_hpa is None else p_self_hpa / ATM_HPA
    # temperature-scaled intensity per isotopologue
    S = np.empty(lines["nu"].size)
    mass = np.empty(lines["nu"].size)
    for (M, I) in set(zip(lines["M"].tolist(), lines["I"].tolist())):
        m = (lines["M"] == M) & (lines["I"] == I)
        nu0 = lines["nu"][m]
        S[m] = (lines["S"][m] * qratio(M, I, T)[0]
                * np.exp(-C2_CM * lines["E"][m] * (1 / T - 1 / T_REF))
                * (1 - np.exp(-C2_CM * nu0 / T)) / (1 - np.exp(-C2_CM * nu0 / T_REF)))
        mass[m] = iso_mass_kg(M, I)
    c0 = lines["nu"] + lines["dair"] * p_atm
    gam = (T_REF / T) ** lines["nair"] * (lines["gair"] * (p_atm - ps) + lines["gself"] * ps)
    sig = lines["nu"] / C * np.sqrt(KB * T / mass)
    A = S * ncol
    ped = _lorentz(LINE_CUTOFF_CM, gam)  # Voigt == Lorentz at 25 cm-1
    wc = _lorentz(xc, gam)
    # ---- fine core
    nfine = int(np.ceil(2 * xc / grid.dnu)) + 2
    off = np.arange(nfine)
    for s in range(0, c0.size, chunk):
        sl = slice(s, s + chunk)
        i0 = np.ceil((c0[sl] - xc - nu[0]) / grid.dnu).astype(int)
        idx = i0[:, None] + off[None, :]
        x = nu[0] + idx * grid.dnu - c0[sl, None]
        ok = (idx >= 0) & (idx < nu.size) & (np.abs(x) < xc)
        if not ok.any():
            continue
        xs = x[ok]
        rows = np.nonzero(ok)[0]
        g = gam[sl][rows]
        v = voigt_profile(xs, sig[sl][rows], g)
        w = wc[sl][rows] * (2 - (xs / xc) ** 2)
        tau += np.bincount(idx[ok], weights=A[sl][rows] * (v - w), minlength=nu.size)
    # ---- coarse wings (smooth W minus pedestal), |x| < 25
    nuc = grid.nuc
    ncoarse = int(np.ceil(2 * LINE_CUTOFF_CM / grid.dnc)) + 2
    offc = np.arange(ncoarse)
    for s in range(0, c0.size, chunk):
        sl = slice(s, s + chunk)
        i0 = np.ceil((c0[sl] - LINE_CUTOFF_CM - nuc[0]) / grid.dnc).astype(int)
        idx = i0[:, None] + offc[None, :]
        x = nuc[0] + idx * grid.dnc - c0[sl, None]
        ok = (idx >= 0) & (idx < nuc.size) & (np.abs(x) < LINE_CUTOFF_CM)
        if not ok.any():
            continue
        xs = x[ok]
        rows = np.nonzero(ok)[0]
        g = gam[sl][rows]
        ax = np.abs(xs)
        w = np.where(ax >= xc, _lorentz(xs, g), wc[sl][rows] * (2 - (xs / xc) ** 2))
        tauc += np.bincount(idx[ok], weights=A[sl][rows] * (w - ped[sl][rows]), minlength=nuc.size)
    tau += np.interp(nu, nuc, tauc)
    return tau


# ----------------------------------------------------------------------------- MT_CKD

_MTCKD = None


def _mtckd():
    global _MTCKD
    if _MTCKD is None:
        f = netcdf_file(os.path.join(DATA, "mtckd", "absco-ref_wv-mt-ckd.nc"), "r", mmap=False)
        _MTCKD = {k: np.array(f.variables[k].data, dtype=float) for k in
                  ("wavenumbers", "self_absco_ref", "for_absco_ref", "self_texp")}
        _MTCKD["ref_press"] = float(f.variables["ref_press"].data)
        _MTCKD["ref_temp"] = float(f.variables["ref_temp"].data)
        f.close()
    return _MTCKD


def h2o_continuum_tau(nu, p_hpa, T, vmr, ncol_h2o):
    """MT_CKD 4.3 self + foreign continuum optical depth (same equations as mt_ckd_h2o_module.f90)."""
    d = _mtckd()
    rho_rat = (p_hpa / d["ref_press"]) * (d["ref_temp"] / T)
    cs = np.interp(nu, d["wavenumbers"], d["self_absco_ref"]) * \
        (d["ref_temp"] / T) ** np.interp(nu, d["wavenumbers"], d["self_texp"])
    cf = np.interp(nu, d["wavenumbers"], d["for_absco_ref"])
    x = C2_CM * nu / T
    rad = nu * (1 - np.exp(-x)) / (1 + np.exp(-x))
    k = (cs * vmr + cf * (1 - vmr)) * rho_rat * rad
    return k * ncol_h2o


# ----------------------------------------------------------------------------- N2 CIA

_CIA = None


def _cia_blocks():
    """Blocks from the HITRAN N2-N2 CIA file that cover 1850-3000 cm-1 (fundamental band)."""
    global _CIA
    if _CIA is None:
        blocks = []
        with open(os.path.join(DATA, "hitran_cia", "N2-N2_2021.cia")) as f:
            lines = f.readlines()
        i = 0
        while i < len(lines):
            h = lines[i].split()
            numin, numax, n, T = float(h[1]), float(h[2]), int(h[3]), float(h[4])
            if 1800 < numin < 2100:
                arr = np.loadtxt(lines[i + 1:i + 1 + n])
                blocks.append((T, arr[:, 0], arr[:, 1]))
            i += n + 1
        # prefer the Lafferty block (1999.9-2697.9) where it exists, else the 1850-3000 set
        _CIA = sorted(blocks, key=lambda b: b[0])
    return _CIA


def n2_cia_coeff(nu, T):
    """N2-N2 binary absorption coefficient (cm^5 molecule^-2), linear in T between blocks, clamped."""
    bl = _cia_blocks()
    Ts = np.array([b[0] for b in bl])
    vals = np.array([np.interp(nu, b[1], b[2], left=0.0, right=0.0) for b in bl])
    if T <= Ts[0]:
        return vals[0]
    if T >= Ts[-1]:
        return vals[-1]
    j = np.searchsorted(Ts, T)
    w = (T - Ts[j - 1]) / (Ts[j] - Ts[j - 1])
    return (1 - w) * vals[j - 1] + w * vals[j]


def n2_cia_tau(nu, T, n_air, h2o_vmr, dz_cm):
    n_n2 = N2_VMR * (1 - h2o_vmr) * n_air
    return n2_cia_coeff(nu, T) * n_n2 ** 2 * dz_cm
