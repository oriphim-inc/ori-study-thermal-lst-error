"""C1 Completeness of the grids and C2 no NaN / non-finite values anywhere in results/."""
import json
import math

import numpy as np

from conftest import (RES, PROFILES, SURFACES, METHODS, W_MAP, W_TABLE, NEDT, DEPS, BANDS_UM,
                      read_csv)


def test_full_size_nodes(nodes):
    """Full run: 20 line-by-line water-vapour nodes per profile spanning 0.3-7.5 g/cm2
    (the +-20 % neighbours of 0.5-6 need 0.4-7.2)."""
    for p in PROFILES:
        w = sorted(r["w"] for r in nodes if r["profile"] == p)
        assert len(w) == 20, (p, len(w))
        assert abs(w[0] - 0.3) < 1e-6 and abs(w[-1] - 7.5) < 1e-6, (p, w[0], w[-1])


def test_atmosphere_table_grid(atmtable):
    got = {(r["profile"], round(float(r["w_gcm2"]), 2), r["band"]) for r in atmtable}
    want = {(p, float(w), b) for p in PROFILES for w in W_TABLE for b in BANDS_UM}
    assert got == want
    assert len(atmtable) == len(want)


def test_error_budget_grid(budget):
    got = [(r["profile"], round(float(r["w"]), 2), r["surface"], r["method"]) for r in budget]
    want = {(p, float(w), s, m) for p in PROFILES for w in W_MAP for s in SURFACES for m in METHODS}
    assert len(got) == len(set(got)), "duplicate rows"
    assert set(got) == want
    cols = budget[0].keys()
    for d in DEPS:
        assert f"eps_{d:.2f}" in cols and f"eps_{d:.2f}_corr" in cols
    for c in ("wv", "noise_gain", "alg", "bias_zero_perturbation", "tau", "unphysical", "max_RH"):
        assert c in cols


def test_pass_map_grid(passmap):
    got = [(r["profile"], round(float(r["w"]), 2), r["surface"], r["method"],
            round(float(r["eps_unc"]), 3), round(float(r["nedt_K"]), 3)) for r in passmap]
    want = {(p, float(w), s, m, d, float(n)) for p in PROFILES for w in W_MAP for s in SURFACES
            for m in METHODS for d in DEPS for n in NEDT}
    assert len(got) == len(set(got)), "duplicate rows"
    assert set(got) == want


def test_emissivity_surfaces(emis):
    assert set(emis) == set(SURFACES)


def test_figures_exist(conv):
    want = [f"fig_error_vs_wv_{m}.png" for m in METHODS] + \
           [f"fig_pass_map_{p}.png" for p in PROFILES] + \
           [f"fig_pass_map_{p}_corr_eps.png" for p in PROFILES] + \
           ["fig_atmosphere.png", "fig_emissivity.png"]
    missing = [f for f in want if not (RES / f).exists()]
    assert not missing, missing


def test_summary_keys(summary):
    for k in ("dominant_source_humid_w_ge_4", "fraction_physical_cases_under_1K",
              "max_w_under_1K_at_nedt_ref", "max_abs_zero_perturbation_bias_physical_methods_K"):
        assert k in summary
    for m in METHODS:
        for d in DEPS:
            assert f"{m}|eps{d}" in summary["dominant_source_humid_w_ge_4"]


def test_convergence_keys(conv):
    for w in (1.0, 3.0, 6.0):
        for b in BANDS_UM:
            assert f"w{w}|{b}" in conv
    for w in (0.5, 2.25, 4.75):
        for b in BANDS_UM:
            assert f"interp_w{w}|{b}" in conv


def _walk(x, path="$"):
    if isinstance(x, dict):
        for k, v in x.items():
            yield from _walk(v, f"{path}.{k}")
    elif isinstance(x, list):
        for i, v in enumerate(x):
            yield from _walk(v, f"{path}[{i}]")
    elif isinstance(x, float):
        yield path, x


def test_no_nan_csv(budget):
    bad = []
    for name in ("error_budget.csv", "pass_map.csv", "atmosphere_table.csv", "band_emissivity.csv"):
        for i, r in enumerate(read_csv(name)):
            for k, v in r.items():
                if v is None:
                    bad.append((name, i, k, "missing"))
                    continue
                s = v.strip().lower()
                if s in ("nan", "inf", "-inf", "+inf", "none", "null"):
                    bad.append((name, i, k, v))
                elif s == "" and not (name == "atmosphere_table.csv" and k == "tau_sun_sza30"
                                      and r["band"] != "MWIR"):
                    bad.append((name, i, k, "empty"))
    assert not bad, bad[:20]


def test_no_nan_json(budget):
    bad = []
    for name in ("summary.json", "convergence.json", "atmosphere_nodes.json",
                 "split_window_coefficients.json"):
        txt = (RES / name).read_text()
        if "NaN" in txt or "Infinity" in txt:
            bad.append((name, "literal NaN/Infinity"))
        for path, v in _walk(json.loads(txt)):
            if not math.isfinite(v):
                bad.append((name, path))
    assert not bad, bad[:20]
