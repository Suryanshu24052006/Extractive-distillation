"""Two extra DWSIM checks (Windows + DWSIM 10.2):

1. Binary ethanol/water bubble-point envelope at 101.325 kPa computed BY DWSIM with the selected NRTL package
   (glycol at trace level), to locate DWSIM's own azeotrope (minimum bubble temperature; and y = x where the vapour
   composition is available) and compare it with the Python model and the Kamihama data.
2. "Unaided" open-and-solve: each final .dwxmz is opened and solved WITHOUT restoring the NRTL pairs - what a user
   gets by pressing Solve - and the result is recorded. Nothing is saved.
Output: dwsim_extra_checks.json in --out.   Run:  py -3.12 dwsim_extra_checks.py [--dwsim <DWSIM folder>]
"""
import argparse
import importlib
import json
import os
import sys
import traceback

HERE = os.path.dirname(os.path.abspath(__file__))
SUB = os.path.normpath(os.path.join(HERE, "..", "submission"))
ap = argparse.ArgumentParser()
ap.add_argument("--files", nargs="+", default=[os.path.join(SUB, "P1_final_closed_loop.dwxmz"),
                                               os.path.join(SUB, "P1_final_closed_loop_HI.dwxmz")])
ap.add_argument("--out", default=HERE)
ap.add_argument("--build-module", default=os.environ.get("P1_DWSIM_BUILD_MODULE", "build_dwsim_flowsheet"))
ap.add_argument("--dwsim", default=os.environ.get("P1_DWSIM_DIR"))
ap.add_argument("--envelope-only", action="store_true")
args = ap.parse_args()
args.files = [os.path.abspath(f) for f in args.files]
args.out = os.path.abspath(args.out)
sys.argv = [sys.argv[0]] + (["--dwsim", args.dwsim] if args.dwsim else [])
sys.path.insert(0, HERE)
B = importlib.import_module(args.build_module)
from DWSIM.Interfaces.Enums.GraphicObjects import ObjectType  # noqa: E402


def envelope():
    out = dict(P_Pa=101325.0, points=[], method=None, notes=[])
    mgr = B.Automation3()
    sim = mgr.CreateFlowsheet()
    for c in B.CMP:
        sim.AddCompound(c)
    pp = B.PropertyPackages.NRTLPropertyPackage()
    sim.AddPropertyPackage(pp)
    B.set_nrtl_pairs(pp)
    B.verify_nrtl_pairs(pp)
    ms = B.add(sim, ObjectType.MaterialStream, 0, 0, "BUBBLE")
    try:
        from DWSIM.Interfaces.Enums import StreamSpec
        spec = StreamSpec.Pressure_and_VaporFraction
    except Exception as e:  # noqa: BLE001
        spec = None; out["notes"].append(f"StreamSpec not importable: {e}")
    xs = [round(0.80 + 0.01 * i, 2) for i in range(17)]
    for x in xs:
        try:
            B.set_stream(ms, 351.0, 101325.0, [x, 1 - x, 0.0])
            done = False
            if spec is not None:
                ms.SpecType = spec
                ms.Phases[2].Properties.molarfraction = 0.0
                out["method"] = "StreamSpec.Pressure_and_VaporFraction, VF = 0"; done = True
            if not done:
                ms.SetFlashSpec("PVF"); ms.Phases[2].Properties.molarfraction = 0.0
                out["method"] = "SetFlashSpec('PVF'), VF = 0"
            errs = mgr.CalculateFlowsheet4(sim)
            errs = [str(e.Message) for e in errs] if errs is not None else []
            T = ms.GetTemperature()
            try:
                y = float(B.gv(ms.Phases[2].Compounds["Ethanol"].MoleFraction))
            except Exception:  # noqa: BLE001
                y = None
            vf = float(B.gv(ms.Phases[2].Properties.molarfraction))
            out["points"].append(dict(x=x, T_K=float(T), y=y, vapour_fraction=vf, errors=errs))
        except Exception as e:  # noqa: BLE001
            out["points"].append(dict(x=x, error=str(e).splitlines()[0]))
    good = [p for p in out["points"] if "T_K" in p and not p["errors"] and abs(p["vapour_fraction"]) < 1e-3]
    if good:
        i = min(range(len(good)), key=lambda k: good[k]["T_K"])
        out["min_bubble_T_K"] = good[i]["T_K"]; out["x_at_min_T_grid"] = good[i]["x"]
        if 0 < i < len(good) - 1:                       # parabola through the three points around the minimum
            (x0, t0), (x1, t1), (x2, t2) = [(good[k]["x"], good[k]["T_K"]) for k in (i - 1, i, i + 1)]
            den = (x0 - x1) * (x0 - x2) * (x1 - x2)
            a = (x2 * (t1 - t0) + x1 * (t0 - t2) + x0 * (t2 - t1)) / den
            b = (x2 ** 2 * (t0 - t1) + x1 ** 2 * (t2 - t0) + x0 ** 2 * (t1 - t2)) / den
            if a > 0:
                out["x_az_parabola"] = -b / (2 * a)
        yx = [(p["x"], p["y"] - p["x"]) for p in good if p["y"] is not None]
        for (xa, da), (xb, db) in zip(yx, yx[1:]):
            if da > 0 >= db:
                out["x_az_y_equals_x"] = xa + (xb - xa) * da / (da - db)
    return out


def unaided(mgr, path):
    sim = mgr.LoadFlowsheet(path)
    pp = B.concrete_pp(list(sim.PropertyPackages.Values)[0])
    rec = dict(file=os.path.basename(path), pairs_used=B.read_nrtl_pairs(pp))
    errs = mgr.CalculateFlowsheet4(sim)                  # deliberately NOT restoring the pairs
    rec["solver_messages"] = [str(e.Message) for e in errs] if errs is not None else []
    get = lambda t: sim.GetFlowsheetSimulationObject(t).GetAsObject()
    try:
        rec["REC-1_converged"] = bool(get("REC-1").Converged)
    except Exception:  # noqa: BLE001
        rec["REC-1_converged"] = None
    try:
        p = B.stream_data(get("PRODUCT"))
        rec["product_x_EtOH_EG_free"] = p["mole_frac"]["Ethanol"] / (p["mole_frac"]["Ethanol"] + p["mole_frac"]["Water"])
        rec["product_EG_mg_kg"] = p["mass_frac"]["Ethylene glycol"] * 1e6
        rec["product_mass_frac_EtOH_EG_free"] = p["mass_frac"]["Ethanol"] / (p["mass_frac"]["Ethanol"] + p["mass_frac"]["Water"])
    except Exception as e:  # noqa: BLE001
        rec["product_error"] = str(e).splitlines()[0]
    return rec


res = dict()
try:
    res["binary_envelope"] = envelope()
except Exception:  # noqa: BLE001
    res["binary_envelope"] = dict(error=traceback.format_exc())
mgr = B.Automation3()
res["unaided_open_and_solve"] = []
for f in ([] if args.envelope_only else args.files):
    try:
        res["unaided_open_and_solve"].append(unaided(mgr, f))
    except Exception:  # noqa: BLE001
        res["unaided_open_and_solve"].append(dict(file=f, error=traceback.format_exc()))
json.dump(res, open(os.path.join(args.out, "dwsim_extra_checks.json"), "w"), indent=1, default=str)
env = res["binary_envelope"]
B.log("envelope:", env.get("method"), "min T", env.get("min_bubble_T_K"), "x_az(parabola)", env.get("x_az_parabola"),
      "x_az(y=x)", env.get("x_az_y_equals_x"))
for r in res["unaided_open_and_solve"]:
    B.log("unaided:", r.get("file"), r.get("solver_messages"), r.get("REC-1_converged"), r.get("product_x_EtOH_EG_free"))
