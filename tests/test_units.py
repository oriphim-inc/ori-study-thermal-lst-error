import numpy as np
from scipy.integrate import quad

from lstbudget import rt, absorption as ab, profiles as pr, retrieval as rv, surfaces


def test_planck_stefan_boltzmann():
    # integral of pi*B over wavenumber = sigma T^4
    T = 300.0
    val, _ = quad(lambda n: rt.planck_nu(n, T), 1, 20000, limit=400)
    assert abs(np.pi * val / (5.670374419e-8 * T ** 4) - 1) < 1e-4


def test_band_planck_inverse_roundtrip():
    for b in ("MWIR", "LWIR1", "LWIR2"):
        for T in (250.0, 300.0, 330.0):
            assert abs(rv.Binv(b, rv.B(b, T)) - T) < 0.01


def test_line_area_conserved():
    # one isolated line at 900 cm-1: integrated tau = S*N minus the pedestal area (2*25*L(25))
    g = ab.Grid(870, 930, 0.002)
    L = {"M": np.array([2]), "I": np.array([1]), "nu": np.array([900.0]), "S": np.array([1e-22]),
         "gair": np.array([0.07]), "gself": np.array([0.09]), "E": np.array([0.0]),
         "nair": np.array([0.75]), "dair": np.array([0.0])}
    tau = ab.line_tau(g, L, 1013.25, 296.0, 4e-4, 1e18)
    ped = 0.07 / np.pi / (25 ** 2 + 0.07 ** 2) * 50
    area = tau.sum() * g.dnu / 1e-4
    assert abs(area - (1 - ped)) < 3e-3


def test_h2o_scaling_and_rh():
    prof = pr.load_profile("mls.atm")
    lev, lay = pr.make_layers(prof)
    w0 = pr.h2o_column_gcm2(lay)
    assert 2.7 < w0 < 3.1          # AFGL MLS is ~2.9-3.0 g/cm2
    assert abs(pr.h2o_column_gcm2(pr.scale_h2o(lay, 1.5)) - 1.5) < 1e-9
    assert pr.max_rh_below(lay) < 100


def test_present_day_gases():
    prof = pr.load_profile("tro.atm")
    assert abs(prof["CO2"][0] - 420.0) < 1e-6


def test_retrieval_zero_perturbation_exact():
    atm = {"tau": 0.7, "Lup": 0.03, "Ldn": 0.05, "Ssun": 0.003}
    for b in ("LWIR1", "MWIR"):
        for day in (False, True):
            L = rv.forward(b, 300.0, 0.95, atm, day=day and b == "MWIR")
            assert abs(rv.invert_single(b, L, 0.95, atm, day=day and b == "MWIR") - 300.0) < 0.01


def test_emissivity_physical():
    em = surfaces.all_band_emissivities()
    for s, d in em.items():
        for b, v in d.items():
            assert 0.6 < v <= 1.0, (s, b, v)
    assert em["water"]["LWIR1"] > 0.97
