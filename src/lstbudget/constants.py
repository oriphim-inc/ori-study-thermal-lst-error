"""Physical constants and study-wide settings. Every assumed value is marked ASSUMPTION."""
import os

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
DATA = os.path.join(ROOT, "data")
RESULTS = os.path.join(ROOT, "results")

# CODATA 2018 exact / recommended values
H = 6.62607015e-34       # J s
C = 2.99792458e8         # m/s
KB = 1.380649e-23        # J/K
NA = 6.02214076e23       # 1/mol
C1 = 2 * H * C**2        # W m^2 / sr  (for radiance per m^-1 wavenumber)
C2_CM = 1.438776877      # cm K, second radiation constant hc/k
AMU = 1.66053906660e-27  # kg
G0 = 9.80665             # m/s^2
M_AIR = 28.9647e-3       # kg/mol, dry air (US Standard Atmosphere 1976)
T_REF = 296.0            # K, HITRAN reference temperature
P_REF_ATM = 1.0          # atm, HITRAN reference pressure
ATM_HPA = 1013.25

# Generic bands (from the user's request), wavelength limits in micrometres
BANDS = {
    "MWIR": (3.5, 4.1),
    "LWIR1": (10.5, 11.5),
    "LWIR2": (11.5, 12.5),
}

# HITRAN molecule numbers used and the AFGL column names
GASES = {1: "H2O", 2: "CO2", 3: "O3", 4: "N2O", 5: "CO", 6: "CH4"}

# ASSUMPTION: present-day surface mole fractions (NOAA GML global means, 2023,
# https://gml.noaa.gov/ccgg/trends/). AFGL (1986) profiles are scaled by ratio to these.
PRESENT_DAY_PPMV = {"CO2": 420.0, "CH4": 1.92, "N2O": 0.336}

N2_VMR = 0.7808   # dry-air nitrogen mole fraction (US Standard Atmosphere 1976)
O2_VMR = 0.2095

LINE_CUTOFF_CM = 25.0   # cm-1, MT_CKD convention (lines cut at 25 cm-1, pedestal removed)

# ASSUMPTION: solar zenith angle for "30 degree sun angle"
SOLAR_ZENITH_DEG = 30.0

PROFILES = {
    "tropical": "tro.atm",
    "midlat_summer": "mls.atm",
    "midlat_winter": "mlw.atm",
    "subarctic_winter": "saw.atm",
}
