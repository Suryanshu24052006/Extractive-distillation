"""DWSIM 10.2 vs the Python model, closed loop (step C), for:
  * the FINAL design (results/opt_best.json; DWSIM run in dwsim/run_selected/)            -> results/dwsim_vs_python.csv,
                                                                                            results/dwsim_selected_summary.json
  * the optimiser's design before the A22 reflux margin (results/opt_best_optimizer.json;
    run in dwsim/run_selected/optimizer_reflux_0495/)                                     -> *_optimizer_reflux.*
  * the heat-integrated design (results/level3_heat_integration.json; run in
    dwsim/run_heat_integrated/, if present)                                               -> *_heat_integrated.*
Python values come from simulating the same design here; DWSIM values from the run files."""
import csv
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from flowsheet import Design  # noqa: E402
from robust import robust_simulate  # noqa: E402

RES = ROOT / "results"
DW = ROOT / "dwsim"


def eg_kg(s):
    return s["mass_flow_kg_h"] * s["mass_frac"]["Ethylene glycol"]


def compare(design: Design, run: Path, tag: str):
    f = run / "dwsim_results_C.json"
    if not f.exists():
        print("no DWSIM closed-loop run in", run)
        return None
    D = json.load(open(f))
    gb = run / "dwsim_results_C_glycol_balance.json"
    if "C_glycol_balance" not in D and gb.exists():
        D["C_glycol_balance"] = json.load(open(gb))
    import robust
    robust._LAST.clear(); robust._ANCHOR = None
    o = robust_simulate(design)
    rows = [
        ("Product x(ethanol)", o["product_x_etoh_free"], D["product"]["mole_frac"]["Ethanol"]),
        ("Product EG mass ppm", o["product_EG_ppm"], D["product"]["mass_frac"]["Ethylene glycol"] * 1e6),
        ("C-101 condenser duty kW", o["C101"]["Qc_kW"], abs(D["C101"]["Qc_kW"])),
        ("C-101 reboiler duty kW", o["C101"]["Qr_kW"], D["C101"]["Qr_kW"]),
        ("C-101 top T degC", o["C101"]["T_top_C"], D["C101"]["T_stage_C"][0]),
        ("C-101 bottom T degC", o["C101"]["T_bot_C"], D["C101"]["T_stage_C"][-1]),
        ("C-102 condenser duty kW", o["C102"]["Qc_kW"], abs(D["C102"]["Qc_kW"])),
        ("C-102 reboiler duty kW", o["C102"]["Qr_kW"], D["C102"]["Qr_kW"]),
        ("C-102 top T degC", o["C102"]["T_top_C"], D["C102"]["T_stage_C"][0]),
        ("C-102 bottom T degC", o["C102"]["T_bot_C"], D["C102"]["T_stage_C"][-1]),
        ("EG in water distillate, kg/h", o["EG_loss_D2_kg_h"], eg_kg(D["water"])),
    ]
    if D.get("E102_kW") is not None and o.get("E102_duty_kW"):
        rows.append(("E-102 duty kW", o["E102_duty_kW"], abs(D["E102_kW"])))
    with open(RES / f"dwsim_vs_python{tag}.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["quantity", "python_model", "dwsim", "difference", "rel_diff_pct"])
        for q, p, d in rows:
            w.writerow([q, p, d, d - p, 100 * (d - p) / p if p else ""])
    eg_out = eg_kg(D["product"]) + eg_kg(D["water"])
    summ = dict(basis_step="C", run_dir=str(run.relative_to(ROOT)), design_P1_top_kPa=D["product"]["P_kPa"], RR2=design.RR2, T_feed_C=design.T_feed_C,
                errors=D.get("errors", []), recycle_converged=D.get("recycle_converged"),
                glycol_balance=D.get("C_glycol_balance"),
                dwsim_EG_loss_kg_h=eg_out, dwsim_EG_loss_t_yr=eg_out * 7920 / 1000,
                python_EG_loss_kg_h=o["makeup_EG_kg_h"], python_EG_D2_kg_h=o["EG_loss_D2_kg_h"],
                dwsim_EG_D2_kg_h=eg_kg(D["water"]))
    name = "dwsim_selected_summary" if tag == "" else f"dwsim_summary{tag}"
    json.dump(summ, open(RES / f"{name}.json", "w"), indent=1)
    print(f"--- {tag or 'final design'}")
    for q, p, d in rows:
        print(f"{q:32s} {p:12.5g} {d:12.5g} {100*(d-p)/p:+7.2f} %")
    return summ


compare(Design(**json.load(open(RES / "opt_best.json"))["design"]), DW / "run_selected", "")
compare(Design(**json.load(open(RES / "opt_best_optimizer.json"))["design"]), DW / "run_selected" / "optimizer_reflux_0495",
        "_optimizer_reflux")
compare(Design(**json.load(open(RES / "level3_heat_integration.json"))["integrated_design"]), DW / "run_heat_integrated",
        "_heat_integrated")
