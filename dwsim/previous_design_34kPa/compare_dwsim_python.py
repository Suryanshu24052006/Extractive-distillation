"""Cross-validation: DWSIM results (from the user's PC) vs the independent Python model.

Usage:  python compare_dwsim_python.py   (expects dwsim_results_C.json next to design_for_dwsim.json)
Writes  ../results/dwsim_vs_python.csv
"""
import json
from pathlib import Path

import pandas as pd

import sys
HERE = Path(__file__).resolve().parent
TAG = sys.argv[1] if len(sys.argv) > 1 else ""          # "" or "_HI"
ref = json.load(open(HERE / ("design_for_dwsim.json" if not TAG else "design_for_dwsim_heat_integrated.json")))["python_model_reference"]
f = HERE / f"dwsim_results_C{TAG}.json"
if not f.exists():
    raise SystemExit("dwsim_results_C.json not found - run build_dwsim_flowsheet.py on the DWSIM PC first.")
dw = json.load(open(f))
if dw.get("errors"):
    print("WARNING: DWSIM reported errors:", dw["errors"])
rows = [
    ("Product x(ethanol)", ref["product_mole_frac"][0], dw["product"]["mole_frac"]["Ethanol"]),
    ("Product EG mass ppm", ref["EG_ppm"], dw["product"]["mass_frac"]["Ethylene glycol"] * 1e6),
    ("C-101 condenser duty kW", ref["C101_Qc_kW"], dw["C101"]["Qc_kW"]),
    ("C-101 reboiler duty kW", ref["C101_Qr_kW"], dw["C101"]["Qr_kW"]),
    ("C-101 top T degC", ref["C101_T_top_C"], dw["C101"]["T_stage_C"][0]),
    ("C-101 bottom T degC", ref["C101_T_bot_C"], dw["C101"]["T_stage_C"][-1]),
    ("C-102 condenser duty kW", ref["C102_Qc_kW"], dw["C102"]["Qc_kW"]),
    ("C-102 reboiler duty kW", ref["C102_Qr_kW"], dw["C102"]["Qr_kW"]),
    ("C-102 top T degC", ref["C102_T_top_C"], dw["C102"]["T_stage_C"][0]),
    ("C-102 bottom T degC", ref["C102_T_bot_C"], dw["C102"]["T_stage_C"][-1]),
]
df = pd.DataFrame(rows, columns=["quantity", "python_model", "dwsim"])
df["difference"] = df.dwsim - df.python_model
df["rel_diff_pct"] = 100 * df.difference / df.python_model.abs().clip(lower=1e-12)
df.to_csv(HERE.parent / "results" / f"dwsim_vs_python{TAG}.csv", index=False)
big = df[df.quantity.str.contains("duty") & (df.rel_diff_pct.abs() > 2)]
if len(big):
    print("\nDuties differing by more than 2 % - explain in the report:")
    print(big.round(2).to_string(index=False))
print(df.round(4).to_string(index=False))
print("recycle converged in DWSIM:", dw.get("recycle_converged"))
