"""Re-key result values so the report builder can address them. No computation.

The report's placeholder syntax splits keys on '.' and '|', which several keys and
column names in results/ contain (e.g. 'LWIR_single|eps0.01|nedt0.2',
'total_eps0.01_nedt0.2'). This script copies the values verbatim into
report/results_rekeyed.json, replacing '.' with 'p' and '|' with '__' in keys only.
Run from the project root:  .venv/bin/python report/flatten_results.py
"""
import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"


def key(k):
    return k.replace(".", "p").replace("|", "__")


def rekey(obj):
    if isinstance(obj, dict):
        return {key(k): rekey(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [rekey(v) for v in obj]
    return obj


def csv_rows(name):
    # values kept as in the file (strings parsed to float only where numeric)
    out = []
    for r in csv.DictReader(open(RES / name)):
        row = {}
        for k, v in r.items():
            try:
                row[key(k)] = float(v)
            except ValueError:
                row[key(k)] = v
        out.append(row)
    return out


out = {
    "summary": rekey(json.load(open(RES / "summary.json"))),
    "sensitivity_summary": rekey(json.load(open(RES / "sensitivity_surface_temperature_summary.json"))),
    "convergence": rekey(json.load(open(RES / "convergence.json"))),
    "error_budget": csv_rows("error_budget.csv"),
    "sensitivity": csv_rows("sensitivity_surface_temperature.csv"),
}
dst = ROOT / "report" / "results_rekeyed.json"
json.dump(out, open(dst, "w"), indent=0)
print("wrote", dst)
