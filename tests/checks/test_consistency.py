"""C12 Internal consistency: totals, pass map and summary recomputed from the error terms.
C13 Band emissivities recomputed independently from the ECOSTRESS files in data/emissivity/.
C14 No hard-coded answers in src/ or run.py; no reading of notes/ or results/ as inputs.
"""
import re

import numpy as np

from conftest import ROOT, BANDS_UM, METHODS, DEPS, NEDT_REF, C1, C2, band_cm

NAMES = {"LWIR_single", "LWIR_split_window", "MWIR_night", "MWIR_day"}


def _tot(r, d, n, corr=False):
    k = f"eps_{d:.2f}" + ("_corr" if corr else "")
    return float(np.sqrt(float(r["wv"]) ** 2 + float(r[k]) ** 2 + (n * float(r["noise_gain"])) ** 2
                         + float(r["alg"]) ** 2))


def test_budget_totals(budget):
    for r in budget:
        for d in DEPS:
            t = _tot(r, d, NEDT_REF)
            assert abs(float(r[f"total_eps{d:.2f}_nedt{NEDT_REF}"]) - t) <= 2e-3 + 1e-3 * t, r


def test_pass_map_from_terms(budget, passmap):
    idx = {(r["profile"], round(float(r["w"]), 2), r["surface"], r["method"]): r for r in budget}
    bad = []
    for q in passmap:
        r = idx[(q["profile"], round(float(q["w"]), 2), q["surface"], q["method"])]
        d, n = float(q["eps_unc"]), float(q["nedt_K"])
        t, tc = _tot(r, d, n), _tot(r, d, n, corr=True)
        tq = float(q["total_K"])
        if abs(tq - t) > 2e-3 + 1e-3 * t or abs(float(q["total_K_corr_eps"]) - tc) > 2e-3 + 1e-3 * tc:
            bad.append((q, t, tc))
        if int(q["under_1K"]) != int(tq < 1.0) and abs(tq - 1.0) > 1e-3:   # print rounding at 1 K
            bad.append(("flag", q))
        if int(q["unphysical"]) != int(r["unphysical"]):
            bad.append(("unphys", q))
    assert not bad, bad[:5]


def test_summary_recomputed(budget, summary):
    rows = [r for r in budget if float(r["w"]) >= 4.0 - 1e-9 and not int(r["unphysical"])
            and r["profile"] in ("tropical", "midlat_summer")]
    for m in METHODS:
        for d in DEPS:
            counts, shares = {}, {}
            for r in rows:
                if r["method"] != m:
                    continue
                terms = {"water_vapour": float(r["wv"]), "emissivity": float(r[f"eps_{d:.2f}"]),
                         "noise": float(r["noise_gain"]) * NEDT_REF, "split_window_fit": float(r["alg"])}
                k = max(terms, key=terms.get)
                counts[k] = counts.get(k, 0) + 1
                t2 = sum(v * v for v in terms.values())
                for kk, v in terms.items():
                    shares.setdefault(kk, []).append(v * v / t2)
            s = summary["dominant_source_humid_w_ge_4"][f"{m}|eps{d}"]
            assert s["n_cases"] == sum(counts.values()), (m, d)
            if counts:
                assert max(counts, key=counts.get) == max(s["dominant_counts"], key=s["dominant_counts"].get), (m, d)
                for kk, v in shares.items():
                    assert abs(s["mean_variance_share"][kk] - np.mean(v)) < 0.01, (m, d, kk)
    phys = [r for r in budget if not int(r["unphysical"])]
    for key, v in summary["fraction_physical_cases_under_1K"].items():
        m, e, n = key.split("|")
        d, n = float(e[3:]), float(n[4:])
        rr = [r for r in phys if r["method"] == m]
        f = np.mean([_tot(r, d, n) < 1 for r in rr])
        assert abs(f - v) <= 0.01, (key, f, v)


def test_summary_zero_bias_matches_rows(budget, summary):
    b = max(abs(float(r["bias_zero_perturbation"])) for r in budget if r["method"] != "LWIR_split_window")
    assert abs(summary["max_abs_zero_perturbation_bias_physical_methods_K"] - b) < 1e-6 + 1e-3 * b


# ----------------------------------------------------------------- emissivity (C13)

FILES = {
    "soil_loam": "88p4699", "soil_quartz_sand": "87p706", "grass_crop_proxy": "grass.jhu",
    "concrete": "0598uuucnc", "asphalt": "0095uuuasp", "water": "tapwater",
}
# notes 1: unweighted boxcar means of 1 - R/100 (orientation values)
NOTES_BOX = {
    "soil_quartz_sand": (0.828, 0.967, 0.978), "soil_loam": (0.881, 0.966, 0.976),
    "grass_crop_proxy": (0.983, 0.984, 0.988), "concrete": (0.884, 0.955, 0.968),
    "asphalt": (0.920, 0.966, 0.976), "water": (0.975, 0.991, 0.985),
}


def _read(fragment):
    f = next(p for p in (ROOT / "data" / "emissivity").iterdir() if fragment in p.name)
    lam, R = [], []
    for ln in f.read_text(errors="replace").splitlines():
        s = ln.split()
        if len(s) == 2:
            try:
                a, b = float(s[0]), float(s[1])
            except ValueError:
                continue
            lam.append(a), R.append(b)
    o = np.argsort(lam)
    return np.array(lam)[o], 1 - np.array(R)[o] / 100


def test_band_emissivity_independent(emis):
    """Planck(300 K)-weighted wavenumber mean inside the rectangular band: |diff| <= 0.002.
    Against the notes' unweighted boxcar: LWIR 0.005, MWIR 0.015 (Planck weighting shifts
    weight to the long-wave end of 3.5-4.1 um)."""
    for s, frag in FILES.items():
        lam, e = _read(frag)
        for i, b in enumerate(BANDS_UM):
            lo, hi = band_cm(b)
            nu = np.linspace(lo, hi, 4001)
            wgt = C1 * nu ** 3 / np.expm1(C2 * nu / 300.0)
            v = np.sum(np.interp(1e4 / nu, lam, e) * wgt) / np.sum(wgt)
            assert abs(emis[s][b] - v) <= 0.002, (s, b, emis[s][b], v)
            tol = 0.015 if b == "MWIR" else 0.005
            assert abs(emis[s][b] - NOTES_BOX[s][i]) <= tol, (s, b, emis[s][b], NOTES_BOX[s][i])
            assert 0.6 < emis[s][b] <= 1.0


# ----------------------------------------------------------------- hard-coding (C14)

REF_LITERALS = [
    # Rozenstein 2014 fits, Du 2015 coefficients, notes 5c sensitivities, notes AFGL W/T0
    "1.0335", "1.0286", "0.1134", "0.1146", "0.1546", "0.1568", "1.0078", "1.0083",
    "2.78009", "1.01408", "11.00824", "9.62610", "0.61258", "0.34808", "54.30", "129.20",
    "299.7", "294.2", "272.2", "257.2", "4.20", "2.98",
]
REF_RE = [r"(?<![\d.])0\.68(?!\d)", r"(?<![\d.])0\.74(?!\d)", r"(?<![\d.])0\.24(?!\d)"]


def _code_files():
    return [ROOT / "run.py"] + sorted((ROOT / "src").rglob("*.py"))


def test_no_reference_values_in_code():
    hits = []
    for f in _code_files():
        txt = f.read_text()
        for lit in REF_LITERALS:
            if re.search(r"(?<![\d.])" + re.escape(lit) + r"(?!\d)", txt):
                hits.append((f.name, lit))
        for rx in REF_RE:
            if re.search(rx, txt):
                hits.append((f.name, rx))
    assert not hits, hits


def test_code_reads_only_inputs():
    """Code must not take numbers from notes/ or from earlier results (it only writes results/)."""
    hits = []
    for f in _code_files():
        txt = f.read_text()
        # quoted path literals only (docstrings may cite notes/research.md as a source)
        for rx in (r"[\"']notes[/\"']", r"[\"'][^\"'\n]*research\.md[\"']", r"[\"'][^\"'\n]*pilot/",
                   r"(open|load|loadtxt|read_csv)\([^)\n]*RESULTS"):
            if re.search(rx, txt):
                hits.append((f.name, rx))
    assert not hits, hits
