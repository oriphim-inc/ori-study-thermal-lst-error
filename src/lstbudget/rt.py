"""Non-scattering plane-parallel radiative transfer and band averaging.

Outputs per profile, water-vapour amount and band:
  tau      nadir surface-to-space transmittance (band mean over wavenumber)
  Lup      upwelling (path) radiance at the top of the atmosphere, nadir
  Ldn      downwelling hemispheric sky radiance at the surface (flux/pi)
  Ssun     two-way solar term mean[E_sun mu0 tau_sun tau]/pi  (MWIR only; used x (1-eps))
  tau_sun  sun-to-surface transmittance at the solar zenith angle
All radiances are band-mean spectral radiances per wavenumber, W m-2 sr-1 (cm-1)-1.
"""
import os
import numpy as np

from .constants import DATA, BANDS, GASES, SOLAR_ZENITH_DEG
from . import absorption as ab
from . import profiles as pr

C1_CM = 1.191042972e-8   # 2hc^2 in W m-2 sr-1 (cm-1)^-4
C2_CM = 1.438776877      # cm K


def planck_nu(nu, T):
    """Spectral radiance per wavenumber, W m-2 sr-1 (cm-1)^-1."""
    return C1_CM * nu ** 3 / np.expm1(C2_CM * nu / T)


def band_limits_cm(band):
    lo_um, hi_um = BANDS[band]
    return 1e4 / hi_um, 1e4 / lo_um


REGIONS = {"lw": ("LWIR1", "LWIR2"), "mw": ("MWIR",)}


def region_grid(region, dnu):
    lims = [band_limits_cm(b) for b in REGIONS[region]]
    return ab.Grid(min(l[0] for l in lims), max(l[1] for l in lims), dnu)


def band_mask(nu, band):
    lo, hi = band_limits_cm(band)
    return (nu >= lo) & (nu <= hi)


def band_planck(band, T, dnu=0.01):
    """Band-mean Planck radiance (rectangular response in wavenumber), vectorised in T."""
    lo, hi = band_limits_cm(band)
    nu = np.arange(lo, hi + dnu / 2, dnu)
    T = np.atleast_1d(T)
    return planck_nu(nu[None, :], T[:, None]).mean(axis=1)


# ----------------------------------------------------------------------------- solar

def solar_irradiance_nu(nu):
    """Gueymard (2004) TOA spectral irradiance converted to W m-2 (cm-1)^-1 (mean Sun-Earth distance)."""
    d = np.loadtxt(os.path.join(DATA, "solar", "NewGuey2003.dat"), comments="#")
    lam_um = d[:, 0] * 1e-3
    E_um = d[:, 1]          # mW m-2 nm-1 == W m-2 um-1
    lam = 1e4 / nu
    E = np.interp(lam, lam_um, E_um)
    return E * lam ** 2 * 1e-4


# ----------------------------------------------------------------------------- RT core

GAUSS_MU, GAUSS_W = np.polynomial.legendre.leggauss(4)
GAUSS_MU = 0.5 * (GAUSS_MU + 1)
GAUSS_W = 0.5 * GAUSS_W


def radiative_terms(nu, tau_lay, T_lay, mu0=None):
    """tau_lay: (nlay, nnu) nadir layer optical depths, index 0 = bottom layer."""
    B = planck_nu(nu[None, :], T_lay[:, None])
    t = np.exp(-tau_lay)
    # transmittance from top of each layer to space, nadir
    cum_above = np.exp(-np.concatenate([np.cumsum(tau_lay[::-1], axis=0)[::-1][1:],
                                        np.zeros((1, nu.size))], axis=0))
    Lup = np.sum(B * (1 - t) * cum_above, axis=0)
    tau_tot = np.exp(-tau_lay.sum(axis=0))
    # downwelling: transmittance from bottom of each layer to surface
    below = np.concatenate([np.zeros((1, nu.size)), np.cumsum(tau_lay, axis=0)[:-1]], axis=0)
    Ldn = np.zeros(nu.size)
    for mu, w in zip(GAUSS_MU, GAUSS_W):
        Ldn += 2 * w * mu * np.sum(B * (1 - np.exp(-tau_lay / mu)) * np.exp(-below / mu), axis=0)
    out = {"tau": tau_tot, "Lup": Lup, "Ldn": Ldn}
    if mu0 is not None:
        out["tau_sun"] = np.exp(-tau_lay.sum(axis=0) / mu0)
    return out


class ProfileModel:
    """Line-by-line optical depths for one AFGL profile; H2O part recomputed per water-vapour amount."""

    def __init__(self, prof_file, dnu=0.005, s_rel=1e-6):
        prof = pr.load_profile(prof_file)
        self.lev, self.lay = pr.make_layers(prof)
        self.T_surf = float(self.lev["T"][0])
        self.w0 = pr.h2o_column_gcm2(self.lay)
        self.dnu = dnu
        self.s_rel = s_rel
        self.grids = {r: region_grid(r, dnu) for r in REGIONS}
        self.tau_fixed = {}
        self.discarded = {}
        for r, g in self.grids.items():
            self.tau_fixed[r] = self._fixed_tau(r, g)
        self.mu0 = np.cos(np.radians(SOLAR_ZENITH_DEG))
        self.Esun = solar_irradiance_nu(self.grids["mw"].nu)

    def _select(self, region, mol, ncol_max):
        """Keep lines with S * (max column) >= s_rel cm-1 (optically thin integrated optical depth).
        Returns lines and the band-mean optical-depth bound of what was discarded."""
        L = ab.load_lines(region)
        m = L["M"] == mol
        smin = self.s_rel / ncol_max
        keep = m & (L["S"] >= smin)
        drop = m & (L["S"] < smin)
        g = self.grids[region]
        span = g.nu[-1] - g.nu[0] + 2 * 25.0
        self.discarded[(region, mol)] = float(L["S"][drop].sum() * ncol_max / span)
        return {k: v[keep] for k, v in L.items()}

    def _fixed_tau(self, region, g):
        lay = self.lay
        nl = lay["p"].size
        tau = np.zeros((nl, g.nu.size))
        for mol, name in GASES.items():
            if mol == 1:
                continue
            ncol = lay[name] * lay["Nair"]
            lines = self._select(region, mol, ncol.sum())
            for i in range(nl):
                tau[i] += ab.line_tau(g, lines, lay["p"][i], lay["T"][i], lay[name][i], ncol[i])
        if region == "mw":
            for i in range(nl):
                tau[i] += ab.n2_cia_tau(g.nu, lay["T"][i], lay["n_air"][i], lay["H2O"][i], lay["dz_cm"][i])
        return tau

    def h2o_tau(self, region, lay):
        g = self.grids[region]
        nl = lay["p"].size
        ncol = lay["H2O"] * lay["Nair"]
        # line selection uses a 7.5 g/cm2 column so the set does not change with w
        lines = self._select(region, 1, ncol.sum() * 7.5 / pr.h2o_column_gcm2(lay))
        tau = np.zeros((nl, g.nu.size))
        for i in range(nl):
            tau[i] = ab.line_tau(g, lines, lay["p"][i], lay["T"][i], lay["H2O"][i], ncol[i],
                                 p_self_hpa=lay["H2O"][i] * lay["p"][i])
            tau[i] += ab.h2o_continuum_tau(g.nu, lay["p"][i], lay["T"][i], lay["H2O"][i], ncol[i])
        return tau

    def terms(self, w_gcm2, return_spectra=False):
        lay = pr.scale_h2o(self.lay, w_gcm2)
        res = {"rh_max": pr.max_rh_below(lay)}
        spectra = {}
        for r, g in self.grids.items():
            tau_lay = self.tau_fixed[r] + self.h2o_tau(r, lay)
            mu0 = self.mu0 if r == "mw" else None
            sp = radiative_terms(g.nu, tau_lay, lay["T"], mu0)
            if r == "mw":
                sp["Ssun"] = self.Esun * self.mu0 * sp["tau_sun"] * sp["tau"] / np.pi
            for b in REGIONS[r]:
                m = band_mask(g.nu, b)
                res[b] = {k: float(v[m].mean()) for k, v in sp.items()}
            spectra[r] = (g.nu, sp)
        if return_spectra:
            return res, spectra
        return res
