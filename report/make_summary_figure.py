"""Summary figure for the client report (phone-readable, one panel).

Plots total LST error (emissivity +-0.01, NEdT 0.2 K) against column water vapour
for the four methods, loam soil, tropical profile, physical (non-supersaturated)
points only. Reads results/error_budget.csv; no new computation.
Run from the project root:  .venv/bin/python report/make_summary_figure.py
"""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT / "results" / "error_budget.csv"
OUT = ROOT / "report" / "fig_summary.png"
COL = "total_eps0.01_nedt0.2"

METHODS = [  # (key in csv, label, colour, marker)
    ("MWIR_night", "MWIR, night", "#1b7837", "o"),
    ("LWIR_single", "LWIR single band", "#2166ac", "s"),
    ("LWIR_split_window", "LWIR split window\n(band emissivity errors independent)", "#b2182b", "^"),
    ("MWIR_day", "MWIR, day (sun 30° zenith)", "#e08214", "D"),
]

rows = [r for r in csv.DictReader(open(SRC))
        if r["profile"] == "tropical" and r["surface"] == "soil_loam"
        and r["unphysical"] == "0"]

plt.rcParams.update({"font.size": 20})
fig, ax = plt.subplots(figsize=(8, 9), dpi=150)
for key, label, colour, marker in METHODS:
    pts = sorted((float(r["w"]), float(r[COL])) for r in rows if r["method"] == key)
    w, e = zip(*pts)
    ax.plot(w, e, color=colour, lw=3.5, marker=marker, markersize=8,
            markevery=5, label=label)
ax.axhline(1.0, color="black", ls="--", lw=2.5)
ax.text(5.4, 0.95, "1 K target", fontsize=20, va="top", ha="right")
ax.set_xlabel("Column water vapour (g/cm²)", fontsize=22)
ax.set_ylabel("Total LST error (K)", fontsize=22)
ax.set_title("Loam soil, tropical air, surface = air temp.\nemissivity ±0.01, sensor noise 0.2 K",
             fontsize=20)
ax.set_xlim(0.4, max(float(r["w"]) for r in rows) + 0.1)
ax.set_ylim(0, None)
ax.grid(alpha=0.3)
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=1,
          fontsize=19, frameon=False)
fig.tight_layout()
fig.savefig(OUT, bbox_inches="tight")
print("wrote", OUT, "from", len(rows), "rows")
