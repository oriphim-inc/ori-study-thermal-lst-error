"""Reproduce every result: python run.py [--size pilot|full]

Steps: (A) atmosphere terms per AFGL profile and water vapour, (B) band emissivities,
(C) error budget for four retrieval methods, figures, pass maps and summary; plus numerical
convergence checks (spectral grid, line cutoff, w interpolation).
"""
import argparse
import csv
import json
import os
import time

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from lstbudget.constants import RESULTS, PROFILES, BANDS, SOLAR_ZENITH_DEG
from lstbudget import rt, surfaces, retrieval as rv

SIZES = {
    "pilot": dict(dnu=0.02, nodes=np.linspace(0.3, 7.5, 7), conv=False),
    "full": dict(dnu=0.005, nodes=np.linspace(0.3, 7.5, 20), conv=True),
}
W_MAP = np.round(np.arange(0.5, 6.0001, 0.1), 2)
W_TABLE = np.round(np.arange(0.5, 6.0001, 0.5), 2)
NEDT = np.round(np.arange(0.1, 0.5001, 0.05), 3)
DEPS = (0.01, 0.02)
NEDT_REF = 0.2   # ASSUMPTION: reference noise for the error-vs-w curves (maps cover 0.1-0.5 K)
UM_FACTOR = {}   # cm-1 -> um conversion of band-mean radiance (dnu/dlambda)
for b, (lo, hi) in BANDS.items():
    UM_FACTOR[b] = (1e4 / lo - 1e4 / hi) / (hi - lo)


def step_atmosphere(cfg, outdir):
    tables, rows_all = {}, []
    for pname, pfile in PROFILES.items():
        t0 = time.time()
        m = rt.ProfileModel(pfile, dnu=cfg["dnu"])
        rows = [m.terms(w) for w in cfg["nodes"]]
        tables[pname] = rv.AtmTable(cfg["nodes"], rows, m.T_surf)
        for w, r in zip(cfg["nodes"], rows):
            rows_all.append({"profile": pname, "w": float(w), "T_surf": m.T_surf, "w_native": m.w0, **r})
        print(f"  {pname}: native w={m.w0:.2f} g/cm2, Ts={m.T_surf:.1f} K, {time.time()-t0:.0f} s; "
              f"discarded-line tau bound max {max(m.discarded.values()):.1e}", flush=True)
    with open(os.path.join(outdir, "atmosphere_nodes.json"), "w") as f:
        json.dump(rows_all, f, indent=1)
    # tabulated (interpolated) at the 12 requested water-vapour values
    with open(os.path.join(outdir, "atmosphere_table.csv"), "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["profile", "w_gcm2", "band", "tau", "Lup_W_m2_sr_um", "Ldn_W_m2_sr_um",
                     "tau_sun_sza30", "max_RH_pct_below_10km", "unphysical_RH_gt_100"])
        for p, tab in tables.items():
            for w in W_TABLE:
                rh = float(tab.rh(w))
                for b in BANDS:
                    a = tab.get(b, w)
                    ts = float(tab.f[(b, "tau_sun")](w)) if b == "MWIR" else ""
                    wr.writerow([p, w, b, f"{a['tau']:.4f}", f"{a['Lup']*UM_FACTOR[b]:.4f}",
                                 f"{a['Ldn']*UM_FACTOR[b]:.4f}", ts if ts == "" else f"{ts:.4f}",
                                 f"{rh:.0f}", int(rh > 100)])
    # figure
    fig, ax = plt.subplots(1, 3, figsize=(14, 4))
    for p, tab in tables.items():
        for b, ls in zip(BANDS, ("-", "--", ":")):
            ax[0].plot(W_MAP, [tab.get(b, w)["tau"] for w in W_MAP], ls, label=f"{p} {b}")
            ax[1].plot(W_MAP, [tab.get(b, w)["Lup"] * UM_FACTOR[b] for w in W_MAP], ls)
            ax[2].plot(W_MAP, [tab.get(b, w)["Ldn"] * UM_FACTOR[b] for w in W_MAP], ls)
    for a, t in zip(ax, ("transmittance (nadir)", "upwelling radiance [W m-2 sr-1 um-1]",
                         "downwelling radiance [W m-2 sr-1 um-1]")):
        a.set_xlabel("total column water vapour [g/cm2]"); a.set_title(t); a.grid(alpha=.3)
    ax[0].legend(fontsize=6, ncol=2)
    fig.tight_layout(); fig.savefig(os.path.join(outdir, "fig_atmosphere.png"), dpi=130); plt.close(fig)
    return tables


def step_emissivity(outdir):
    em = surfaces.all_band_emissivities()
    with open(os.path.join(outdir, "band_emissivity.csv"), "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["surface", "ecostress_file"] + list(BANDS))
        for s, d in em.items():
            wr.writerow([s, surfaces.SURFACES[s]] + [f"{d[b]:.4f}" for b in BANDS])
    fig, ax = plt.subplots(1, 2, figsize=(12, 4), sharey=True)
    for s, fn in surfaces.SURFACES.items():
        lam, e = surfaces.read_spectrum(fn)
        for a, (lo, hi) in zip(ax, ((3.2, 4.4), (10, 13))):
            m = (lam >= lo) & (lam <= hi)
            a.plot(lam[m], e[m], label=s)
    for a, bs in zip(ax, (("MWIR",), ("LWIR1", "LWIR2"))):
        for b in bs:
            a.axvspan(*BANDS[b], alpha=.1, color="k")
        a.set_xlabel("wavelength [um]"); a.grid(alpha=.3)
    ax[0].set_ylabel("emissivity (1 - hemispherical reflectance)"); ax[1].legend(fontsize=7)
    fig.suptitle("ECOSTRESS library spectra (Meerdink et al. 2019); shaded = bands")
    fig.tight_layout(); fig.savefig(os.path.join(outdir, "fig_emissivity.png"), dpi=130); plt.close(fig)
    return em


def step_budget(tables, em, outdir):
    print("  fitting split-window coefficients ...", flush=True)
    sw = rv.SplitWindow(tables)
    rows = []
    for p, tab in tables.items():
        Ts = tab.T_surf
        for w in W_MAP:
            rh = float(tab.rh(w))
            for s, e in em.items():
                res = {
                    "LWIR_single": rv.budget_physical("LWIR1", tab, w, e["LWIR1"], Ts, DEPS),
                    "LWIR_split_window": rv.budget_split(sw, tab, w, e["LWIR1"], e["LWIR2"], Ts, DEPS),
                    "MWIR_night": rv.budget_physical("MWIR", tab, w, e["MWIR"], Ts, DEPS),
                    "MWIR_day": rv.budget_physical("MWIR", tab, w, e["MWIR"], Ts, DEPS, day=True),
                }
                for mth, t in res.items():
                    rows.append({"profile": p, "w": float(w), "surface": s, "method": mth,
                                 "max_RH": rh, "unphysical": int(rh > 100), **t})
    keys = list(rows[0].keys())
    with open(os.path.join(outdir, "error_budget.csv"), "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=keys + [f"total_eps{d:.2f}_nedt{NEDT_REF}" for d in DEPS])
        wr.writeheader()
        for r in rows:
            rr = {k: (f"{v:.5g}" if isinstance(v, float) else v) for k, v in r.items()}
            for d in DEPS:
                rr[f"total_eps{d:.2f}_nedt{NEDT_REF}"] = f"{rv.total(r, d, NEDT_REF):.4f}"
            wr.writerow(rr)
    with open(os.path.join(outdir, "pass_map.csv"), "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["profile", "w", "surface", "method", "eps_unc", "nedt_K", "total_K",
                     "total_K_corr_eps", "under_1K", "unphysical"])
        for r in rows:
            for d in DEPS:
                for n in NEDT:
                    t = rv.total(r, d, n)
                    wr.writerow([r["profile"], r["w"], r["surface"], r["method"], d, n, f"{t:.4f}",
                                 f"{rv.total(r, d, n, corr=True):.4f}", int(t < 1.0), r["unphysical"]])
    sw_info = {f"{w:.1f}": {"coeffs": sw.coeffs(w)[0].tolist(), "rms_K": sw.coeffs(w)[1]} for w in W_TABLE}
    with open(os.path.join(outdir, "split_window_coefficients.json"), "w") as f:
        json.dump({"form": "Ts = C + (A1 + A2(1-e)/e + A3 de/e^2) S + (B1 + B2(1-e)/e + B3 de/e^2) D; "
                   "S=(T11+T12)/2, D=(T11-T12)/2, order [C,A1,A2,A3,B1,B2,B3]", "by_w": sw_info}, f, indent=1)
    step_ts_sensitivity(tables, em, sw, outdir)
    return rows


TS_OFFSETS = (-5.0, 0.0, 10.0)   # sensitivity: surface colder (night) / equal / warmer (day) than air


def step_ts_sensitivity(tables, em, sw, outdir):
    """Error terms with the surface temperature offset from the lowest-level air temperature."""
    rows = []
    for p, tab in tables.items():
        for w in W_TABLE:
            un = int(float(tab.rh(w)) > 100)
            for s, e in em.items():
                for dT in TS_OFFSETS:
                    Ts = tab.T_surf + dT
                    res = {
                        "LWIR_single": rv.budget_physical("LWIR1", tab, w, e["LWIR1"], Ts, DEPS),
                        "LWIR_split_window": rv.budget_split(sw, tab, w, e["LWIR1"], e["LWIR2"], Ts, DEPS),
                        "MWIR_night": rv.budget_physical("MWIR", tab, w, e["MWIR"], Ts, DEPS),
                        "MWIR_day": rv.budget_physical("MWIR", tab, w, e["MWIR"], Ts, DEPS, day=True),
                    }
                    for mth, t in res.items():
                        rows.append({"profile": p, "w": float(w), "surface": s, "method": mth, "Ts_minus_Tair": dT,
                                     "unphysical": un, "wv": t["wv"], "eps_0.01": t["eps_0.01"],
                                     "eps_0.02": t["eps_0.02"], "noise_gain": t["noise_gain"], "alg": t["alg"],
                                     "total_eps0.01_nedt0.2": rv.total(t, 0.01, NEDT_REF),
                                     "total_eps0.02_nedt0.2": rv.total(t, 0.02, NEDT_REF)})
    with open(os.path.join(outdir, "sensitivity_surface_temperature.csv"), "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0]))
        wr.writeheader()
        for r in rows:
            wr.writerow({k: (f"{v:.5g}" if isinstance(v, float) else v) for k, v in r.items()})
    summ = {}
    for mth in rv.METHODS:
        for dT in TS_OFFSETS:
            rr = [r for r in rows if r["method"] == mth and r["Ts_minus_Tair"] == dT and not r["unphysical"]]
            summ[f"{mth}|dT{dT:+.0f}"] = {
                "fraction_under_1K_eps0.01_nedt0.2": float(np.mean([r["total_eps0.01_nedt0.2"] < 1 for r in rr])),
                "median_total_eps0.01_nedt0.2": float(np.median([r["total_eps0.01_nedt0.2"] for r in rr])),
                "median_wv_term": float(np.median([r["wv"] for r in rr])),
                "median_eps0.01_term": float(np.median([r["eps_0.01"] for r in rr])),
                "n_cases": len(rr)}
    with open(os.path.join(outdir, "sensitivity_surface_temperature_summary.json"), "w") as f:
        json.dump(summ, f, indent=1)


COLORS = {"tropical": "C3", "midlat_summer": "C1", "midlat_winter": "C0", "subarctic_winter": "C4"}
TERM_STYLE = {"wv": ("water vapour ±20%", "C0"), "eps_0.01": ("emissivity ±0.01", "C2"),
              "eps_0.02": ("emissivity ±0.02", "C8"), "noise": (f"noise (NEdT {NEDT_REF} K)", "C1"),
              "alg": ("split-window fit", "C7")}


def _sel(rows, **kw):
    return [r for r in rows if all(r[k] == v for k, v in kw.items())]


def figures(rows, em, outdir):
    surfs = list(em)
    for mth in rv.METHODS:
        fig, axs = plt.subplots(2, 3, figsize=(15, 8), sharex=True)
        for ax, s in zip(axs.flat, surfs):
            for p, col in COLORS.items():
                rr = _sel(rows, method=mth, surface=s, profile=p)
                w = np.array([r["w"] for r in rr]); un = np.array([r["unphysical"] for r in rr], bool)
                for d, ls in zip(DEPS, ("-", "--")):
                    t = np.array([rv.total(r, d, NEDT_REF) for r in rr])
                    tt = np.where(un, np.nan, t)
                    ax.plot(w, tt, ls, color=col, lw=2 if d == 0.01 else 1.2,
                            label=f"{p} total, eps ±{d}" if s == surfs[0] else None)
                    ax.plot(w, np.where(un, t, np.nan), ls, color=col, lw=.6, alpha=.5)
            rr = _sel(rows, method=mth, surface=s, profile="tropical")
            w = [r["w"] for r in rr]
            for k in ("wv", "eps_0.01", "noise") + (("alg",) if mth == "LWIR_split_window" else ()):
                v = [r["noise_gain"] * NEDT_REF if k == "noise" else r[k] for r in rr]
                ax.plot(w, v, ":", color=TERM_STYLE[k][1], lw=1.2,
                        label=f"tropical: {TERM_STYLE[k][0]}" if s == surfs[0] else None)
            ax.axhline(1.0, color="k", lw=.8)
            ax.set_title(f"{s}  (eps M/L1/L2 = {em[s]['MWIR']:.3f}/{em[s]['LWIR1']:.3f}/{em[s]['LWIR2']:.3f})", fontsize=9)
            ax.set_yscale("log"); ax.set_ylim(0.01, 20); ax.grid(alpha=.3, which="both")
        for ax in axs[-1]:
            ax.set_xlabel("total column water vapour [g/cm2]")
        for ax in axs[:, 0]:
            ax.set_ylabel("LST error [K]")
        fig.legend(*axs.flat[0].get_legend_handles_labels(), loc="lower center", ncol=5, fontsize=7)
        fig.suptitle(f"{mth}: LST error vs water vapour (NEdT {NEDT_REF} K; thin faded = supersaturated profile)")
        fig.tight_layout(rect=(0, 0.08, 1, 0.97))
        fig.savefig(os.path.join(outdir, f"fig_error_vs_wv_{mth}.png"), dpi=120); plt.close(fig)
    # pass maps (main convention: independent band emissivity errors; also fully correlated)
    for p in PROFILES:
      for corr in (False, True):
          fig, axs = plt.subplots(len(rv.METHODS), 2, figsize=(10, 13), sharex=True, sharey=True)
          for i, mth in enumerate(rv.METHODS):
              for j, d in enumerate(DEPS):
                  ax = axs[i, j]
                  cnt = np.zeros((NEDT.size, W_MAP.size))
                  loam = np.zeros_like(cnt)
                  for s in surfs:
                      rr = _sel(rows, method=mth, surface=s, profile=p)
                      for k, r in enumerate(rr):
                          for n_i, n in enumerate(NEDT):
                              t = rv.total(r, d, n, corr=corr)
                              cnt[n_i, k] += t < 1.0
                              if s == "soil_loam":
                                  loam[n_i, k] = t
                  im = ax.pcolormesh(W_MAP, NEDT, cnt, vmin=0, vmax=len(surfs), cmap="viridis", shading="nearest")
                  cs = ax.contour(W_MAP, NEDT, loam, levels=[1.0], colors="w", linewidths=1.5)
                  un = np.array([r["unphysical"] for r in _sel(rows, method=mth, surface=surfs[0], profile=p)], bool)
                  if un.any():
                      ax.axvspan(W_MAP[un].min() - 0.05, W_MAP.max() + 0.05, facecolor="none", hatch="//", edgecolor="r", lw=0)
                  ax.set_title(f"{mth}, eps ±{d}", fontsize=9)
          for ax in axs[-1]:
              ax.set_xlabel("water vapour [g/cm2]")
          for ax in axs[:, 0]:
              ax.set_ylabel("NEdT [K]")
          fig.colorbar(im, ax=axs, shrink=.5, label=f"number of surfaces (of {len(surfs)}) with LST error < 1 K")
          fig.suptitle(f"{p}{' (correlated band emissivity errors)' if corr else ''}: where LST error < 1 K (white line: loam soil 1-K contour; red hatch: supersaturated)")
          fig.savefig(os.path.join(outdir, f"fig_pass_map_{p}{'_corr_eps' if corr else ''}.png"), dpi=110); plt.close(fig)


def summary(rows, em, outdir):
    out = {"settings": {"nedt_ref_K": NEDT_REF, "solar_zenith_deg": SOLAR_ZENITH_DEG,
                        "wv_error_frac": 0.2, "eps_unc": list(DEPS)}}
    # dominant source in humid air: w >= 4, tropical + midlat_summer, physical points only
    dom = {}
    for mth in rv.METHODS:
        for d in DEPS:
            counts = {}
            shares = {}
            for r in rows:
                if r["method"] != mth or r["w"] < 4.0 or r["unphysical"] or \
                        r["profile"] not in ("tropical", "midlat_summer"):
                    continue
                terms = {"water_vapour": r["wv"], "emissivity": r[f"eps_{d:.2f}"],
                         "noise": r["noise_gain"] * NEDT_REF, "split_window_fit": r["alg"]}
                k = max(terms, key=terms.get)
                counts[k] = counts.get(k, 0) + 1
                tot2 = sum(v * v for v in terms.values())
                for kk, v in terms.items():
                    shares.setdefault(kk, []).append(v * v / tot2)
            dom[f"{mth}|eps{d}"] = {"dominant_counts": counts,
                                    "mean_variance_share": {k: float(np.mean(v)) for k, v in shares.items()},
                                    "n_cases": sum(counts.values())}
    out["dominant_source_humid_w_ge_4"] = dom
    # fraction of physical (profile, w, surface) cases under 1 K
    frac = {}
    for mth in rv.METHODS:
        for d in DEPS:
            for n in (0.1, 0.2, 0.3, 0.5):
                rr = [r for r in rows if r["method"] == mth and not r["unphysical"]]
                ok = [rv.total(r, d, n) < 1 for r in rr]
                frac[f"{mth}|eps{d}|nedt{n}"] = float(np.mean(ok))
    out["fraction_physical_cases_under_1K"] = frac
    fracc = {}
    for mth in rv.METHODS:
        for d in DEPS:
            for n in (0.1, 0.2, 0.3, 0.5):
                rr = [r for r in rows if r["method"] == mth and not r["unphysical"]]
                fracc[f"{mth}|eps{d}|nedt{n}"] = float(np.mean([rv.total(r, d, n, corr=True) < 1 for r in rr]))
    out["fraction_physical_cases_under_1K_correlated_eps"] = fracc
    # sensitivity of the humid-air dominant source to the noise level (emissivity +-0.01, independent)
    domn = {}
    for n in (0.1, 0.3, 0.5):
        for mth in rv.METHODS:
            counts = {}
            for r in rows:
                if r["method"] != mth or r["w"] < 4.0 or r["unphysical"] or \
                        r["profile"] not in ("tropical", "midlat_summer"):
                    continue
                terms = {"water_vapour": r["wv"], "emissivity": r["eps_0.01"],
                         "noise": r["noise_gain"] * n, "split_window_fit": r["alg"]}
                k = max(terms, key=terms.get)
                counts[k] = counts.get(k, 0) + 1
            domn[f"{mth}|eps0.01|nedt{n}"] = counts
    out["dominant_source_humid_vs_nedt"] = domn
    # max w still under 1 K per profile/method/surface at NEdT_REF
    mx = {}
    for r in rows:
        for d in DEPS:
            key = f"{r['profile']}|{r['method']}|{r['surface']}|eps{d}"
            if rv.total(r, d, NEDT_REF) < 1 and not r["unphysical"]:
                mx[key] = max(mx.get(key, 0.0), r["w"])
            else:
                mx.setdefault(key, 0.0)
    out["max_w_under_1K_at_nedt_ref"] = mx
    out["max_abs_zero_perturbation_bias_physical_methods_K"] = float(max(
        abs(r["bias_zero_perturbation"]) for r in rows if r["method"] != "LWIR_split_window"))
    sw_b = [abs(r["bias_zero_perturbation"]) for r in rows if r["method"] == "LWIR_split_window" and not r["unphysical"]]
    out["split_window_case_bias_K"] = {"median": float(np.median(sw_b)), "max": float(np.max(sw_b))}
    out["band_emissivity"] = em
    with open(os.path.join(outdir, "summary.json"), "w") as f:
        json.dump(out, f, indent=1)
    return out


def step_convergence(outdir):
    """Spectral grid, line-intensity cutoff and w-interpolation checks on mid-latitude summer."""
    res = {}
    base = rt.ProfileModel(PROFILES["midlat_summer"], dnu=0.005)
    fine = rt.ProfileModel(PROFILES["midlat_summer"], dnu=0.0025)
    cut = rt.ProfileModel(PROFILES["midlat_summer"], dnu=0.005, s_rel=1e-7)
    for w in (1.0, 3.0, 6.0):
        a, b, c = base.terms(w), fine.terms(w), cut.terms(w)
        for band in BANDS:
            res[f"w{w}|{band}"] = {
                "tau_0.005": a[band]["tau"], "tau_0.0025": b[band]["tau"], "tau_srel1e-7": c[band]["tau"],
                "dtau_grid": b[band]["tau"] - a[band]["tau"], "dtau_cutoff": c[band]["tau"] - a[band]["tau"],
                "dLup_rel_grid": (b[band]["Lup"] - a[band]["Lup"]) / a[band]["Lup"],
                "dLdn_rel_grid": (b[band]["Ldn"] - a[band]["Ldn"]) / a[band]["Ldn"]}
    # interpolation in w: direct vs PCHIP from the 20 full-size nodes
    nodes = SIZES["full"]["nodes"]
    tab = rv.AtmTable(nodes, [base.terms(w) for w in nodes], base.T_surf)
    for w in (0.5, 2.25, 4.75):
        d = base.terms(w)
        for band in BANDS:
            res[f"interp_w{w}|{band}"] = {"dtau": tab.get(band, w)["tau"] - d[band]["tau"],
                                          "dLup_rel": tab.get(band, w)["Lup"] / d[band]["Lup"] - 1}
    with open(os.path.join(outdir, "convergence.json"), "w") as f:
        json.dump(res, f, indent=1)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--size", choices=SIZES, default="full")
    ap.add_argument("--skip-convergence", action="store_true")
    args = ap.parse_args()
    cfg = SIZES[args.size]
    outdir = RESULTS if args.size == "full" else os.path.join(RESULTS, "pilot")
    os.makedirs(outdir, exist_ok=True)
    t0 = time.time()
    print("Part A: atmosphere", flush=True)
    tables = step_atmosphere(cfg, outdir)
    print("Part B: emissivity", flush=True)
    em = step_emissivity(outdir)
    print("Part C: error budget", flush=True)
    rows = step_budget(tables, em, outdir)
    figures(rows, em, outdir)
    s = summary(rows, em, outdir)
    print(json.dumps(s["dominant_source_humid_w_ge_4"], indent=1))
    if cfg["conv"] and not args.skip_convergence:
        print("Convergence checks", flush=True)
        step_convergence(outdir)
    print(f"done in {time.time()-t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
