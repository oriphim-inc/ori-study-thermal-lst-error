"""C5 Numerical convergence (results/convergence.json, mid-latitude summer, w = 1, 3, 6).

Pass thresholds (set before the full run):
  spectral grid 0.005 -> 0.0025 cm-1:      |dtau| < 0.002 (PLAN), |dLup|/Lup, |dLdn|/Ldn < 1 %
  line-intensity threshold 1e-6 -> 1e-7:   |dtau| < 0.002 (PLAN)
  w interpolation (PCHIP, 20 nodes) vs direct line-by-line at 0.5, 2.25, 4.75 and at the
  table points 1, 3, 6:                    |dtau| < 0.002, |dLup|/Lup < 1 %
Why: 0.002 in tau is ~0.1-0.2 K in LST at 11 um (dT ~ dtau/tau x (B - Lup-ish)/dB/dT), well below
the 1 K target and below every error term being compared.  1 % of the path radiance is of the
same order.
"""
import pytest

from conftest import BANDS_UM


@pytest.mark.parametrize("w", [1.0, 3.0, 6.0])
@pytest.mark.parametrize("band", list(BANDS_UM))
def test_spectral_grid_and_cutoff(conv, w, band):
    c = conv[f"w{w}|{band}"]
    assert abs(c["dtau_grid"]) < 0.002, c
    assert abs(c["dtau_cutoff"]) < 0.002, c
    assert abs(c["dLup_rel_grid"]) < 0.01, c
    assert abs(c["dLdn_rel_grid"]) < 0.01, c
    # the reported differences must be the differences of the reported values
    assert abs(c["tau_0.0025"] - c["tau_0.005"] - c["dtau_grid"]) < 1e-9
    assert abs(c["tau_srel1e-7"] - c["tau_0.005"] - c["dtau_cutoff"]) < 1e-9


@pytest.mark.parametrize("w", [0.5, 2.25, 4.75])
@pytest.mark.parametrize("band", list(BANDS_UM))
def test_w_interpolation(conv, w, band):
    c = conv[f"interp_w{w}|{band}"]
    assert abs(c["dtau"]) < 0.002, c
    assert abs(c["dLup_rel"]) < 0.01, c


@pytest.mark.parametrize("w", [1.0, 3.0, 6.0])
@pytest.mark.parametrize("band", list(BANDS_UM))
def test_table_vs_direct(conv, atmtable, w, band):
    """The interpolated production table at w = 1, 3, 6 against the direct 0.005 cm-1 run."""
    t = next(float(r["tau"]) for r in atmtable if r["profile"] == "midlat_summer"
             and r["band"] == band and abs(float(r["w_gcm2"]) - w) < 1e-9)
    assert abs(t - conv[f"w{w}|{band}"]["tau_0.005"]) < 0.002
