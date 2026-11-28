"""Band emissivities from ECOSTRESS spectral library v1.0 (Meerdink et al. 2019; Baldridge et al. 2009).

Files in data/emissivity/ give directional-hemispherical reflectance (%) vs wavelength (um);
emissivity = 1 - R/100 (Kirchhoff's law). Band means are Planck(300 K)-weighted over wavenumber
inside the rectangular band.
"""
import os
import numpy as np

from .constants import DATA, BANDS
from .rt import planck_nu, band_limits_cm

SURFACES = {
    "soil_loam": "soil.inceptisol.haplumbrept.none.all.88p4699.jhu.becknic.spectrum.txt",
    "soil_quartz_sand": "soil.entisol.quartzipsamment.none.all.87p706.jhu.becknic.spectrum.txt",
    "grass_crop_proxy": "vegetation.grass.unknown.unknown.all.grass.jhu.becknic.spectrum.txt",
    "concrete": "manmade.concrete.constructionconcrete.solid.all.0598uuucnc.jhu.becknic.spectrum.txt",
    "asphalt": "manmade.road.pavingasphalt.solid.all.0095uuuasp.jhu.becknic.spectrum.txt",
    "water": "water.tapwater.none.liquid.all.tapwater.jhu.becknic.spectrum.txt",
}


def read_spectrum(fname):
    lam, R = [], []
    with open(os.path.join(DATA, "emissivity", fname), errors="replace") as f:
        for ln in f:
            parts = ln.split()
            if len(parts) == 2:
                try:
                    a, b = float(parts[0]), float(parts[1])
                except ValueError:
                    continue
                lam.append(a)
                R.append(b)
    lam, R = np.array(lam), np.array(R)
    o = np.argsort(lam)
    return lam[o], 1.0 - R[o] / 100.0


def band_emissivity(lam, eps, band, T=300.0, dnu=0.5):
    lo, hi = band_limits_cm(band)
    nu = np.arange(lo, hi + dnu / 2, dnu)
    e = np.interp(1e4 / nu, lam, eps)
    w = planck_nu(nu, T)
    return float(np.sum(e * w) / np.sum(w))


def all_band_emissivities():
    out = {}
    for s, f in SURFACES.items():
        lam, e = read_spectrum(f)
        for b in BANDS:
            lo_um, hi_um = BANDS[b]
            if lam.min() > lo_um or lam.max() < hi_um:
                raise ValueError(f"{s} spectrum does not cover {b}")
        out[s] = {b: band_emissivity(lam, e, b) for b in BANDS}
    return out
