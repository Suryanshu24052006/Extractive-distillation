"""Reopen the submitted DWSIM files, re-apply and VERIFY the regressed NRTL pairs, re-solve, and archive the evidence.

For each file: NRTL pairs as found on opening; pairs after re-application (verified against the design file, run
aborts on any mismatch); DWSIM's own NRTL activity coefficients vs the Python model (ordering / convention / units);
solver messages; recycle status; external component and energy balances. The re-solved flowsheet is saved under a
new name (the submitted file is not overwritten). Output: reproduce_dwsim.json (+ *_resolved.dwxmz) in --out.

Run from the dwsim folder of the extracted package (Windows, DWSIM 10.2, Python 3.11/3.12 + pythonnet):
    py -3.12 reproduce_dwsim.py
    py -3.12 reproduce_dwsim.py --files ..\\submission\\P1_final_closed_loop.dwxmz --out results_check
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
ap.add_argument("--no-restore", action="store_true",
                help="do NOT re-apply the pairs: only verify that the file itself kept them (persistence test)")
ap.add_argument("--dwsim", default=os.environ.get("P1_DWSIM_DIR"), help="DWSIM install folder (default %LOCALAPPDATA%\\DWSIM)")
args = ap.parse_args()
# resolve paths NOW: importing the build module changes the working directory to the DWSIM install folder
args.files = [os.path.abspath(f) for f in args.files]
args.out = os.path.abspath(args.out)
sys.argv = [sys.argv[0]] + (["--dwsim", args.dwsim] if args.dwsim else [])   # the build module parses its own args
sys.path.insert(0, HERE)
B = importlib.import_module(args.build_module)  # loads DWSIM; builds nothing
GCHK = json.load(open(os.path.join(HERE, "nrtl_gamma_check.json")))
MW = {"Ethanol": 46.069, "Water": 18.015, "Ethylene glycol": 62.068}


def obj(sim, tag):
    o = sim.GetFlowsheetSimulationObject(tag)
    return None if o is None else o.GetAsObject()


def h_kW(ms):
    """Stream enthalpy flow, kW (DWSIM mixture mass enthalpy kJ/kg x kg/s)."""
    try:
        return float(B.gv(ms.Phases[0].Properties.enthalpy)) * ms.GetMassFlow()
    except Exception:  # noqa: BLE001
        return None


def energy(tag, sim):
    o = obj(sim, tag)
    return None if o is None else float(B.gv(o.EnergyFlow))


def recycle_info(r):
    out = {}
    for a in ("Converged", "IterationsTaken", "MaximumIterations"):
        try:
            v = getattr(r, a)
            out[a] = v if isinstance(v, (bool, int, float)) else str(v)
        except Exception:  # noqa: BLE001
            pass
    for a in ("ConvergenceHistory", "ConvergenceParameters"):
        try:
            v = getattr(r, a)
            out[a] = {k: str(getattr(v, k)) for k in dir(v) if not k.startswith("_") and k[0].isupper()
                      and not callable(getattr(v, k))} if v is not None else None
        except Exception:  # noqa: BLE001
            pass
    return out


def check_file(mgr, path):
    rec = dict(file=os.path.abspath(path))
    sim = mgr.LoadFlowsheet(path)
    pp = B.concrete_pp(list(sim.PropertyPackages.Values)[0])
    rec["pairs_on_open"] = B.read_nrtl_pairs(pp)
    cn = pp.GetType().GetProperty("ComponentName")      # pp may arrive as an interface: use .NET reflection
    rec["component_name_on_open"] = str(cn.GetValue(pp))
    cn.SetValue(pp, "NRTL")          # so that the re-saved file keeps the parameters (DWSIM SaveData keys on it)
    if not args.no_restore:
        B.set_nrtl_pairs(pp)
    rec["restored_by_script"] = not args.no_restore
    rec["pairs_applied_and_verified"] = B.verify_nrtl_pairs(pp)          # raises ParameterMismatch
    gam = []
    for p in GCHK["points"]:
        g, why = B.dwsim_gammas(pp, p["T_K"], p["x"])
        gam.append(dict(T_K=p["T_K"], x=p["x"], python=p["gamma"], dwsim=g, note=why,
                        max_rel_diff=(max(abs(a / b - 1) for a, b in zip(g, p["gamma"])) if g else None)))
    rec["gamma_check"] = gam
    rec["solver_messages"] = B.calculate(mgr, sim, os.path.basename(path))  # verifies the pairs again first
    rec["pairs_after_solve"] = B.verify_nrtl_pairs(pp)
    rec["recycles"] = {t: recycle_info(obj(sim, t)) for t in ("REC-1", "REC-2") if obj(sim, t) is not None}
    feeds = [t for t in ("RS-FEED", "MAKEUP-EG") if obj(sim, t) is not None]
    prods = ["PRODUCT", "WATER"]
    S = {t: B.stream_data(obj(sim, t)) for t in feeds + prods}
    comp = {}
    for c in B.CMP:
        fin = sum(S[t]["mass_flow_kg_h"] * S[t]["mass_frac"][c] for t in feeds)
        fout = sum(S[t]["mass_flow_kg_h"] * S[t]["mass_frac"][c] for t in prods)
        comp[c] = dict(in_kg_h=fin, out_kg_h=fout, closure_kg_h=fin - fout,
                       closure_rel=(fin - fout) / fout if fout > 1e-12 else None)
    rec["component_balance"] = comp
    # energy: sum(H in) + reboilers + pump work - condensers - E-101 = sum(H out); sign of each duty taken as positive
    H = {t: h_kW(obj(sim, t)) for t in feeds + prods}
    Q = {t: energy(t, sim) for t in ("Q-C101-REB", "Q-C102-REB", "W-P102", "Q-C101-COND", "Q-C102-COND", "Q-E101")}
    if all(v is not None for v in list(H.values()) + list(Q.values())):
        q_in = abs(Q["Q-C101-REB"]) + abs(Q["Q-C102-REB"]) + abs(Q["W-P102"])
        q_out = abs(Q["Q-C101-COND"]) + abs(Q["Q-C102-COND"]) + abs(Q["Q-E101"])
        lhs = sum(H[t] for t in feeds) + q_in - q_out
        rhs = sum(H[t] for t in prods)
        rec["energy_balance"] = dict(H_in_kW=sum(H[t] for t in feeds), H_out_kW=rhs, heat_in_kW=q_in, heat_out_kW=q_out,
                                     closure_kW=lhs - rhs, closure_rel_to_reboilers=(lhs - rhs) / q_in, duties_kW=Q)
    else:
        rec["energy_balance"] = dict(note="enthalpy or duty not readable in this DWSIM build", H=H, Q=Q)
    rec["streams"] = S
    out_name = os.path.splitext(os.path.basename(path))[0] + "_resolved.dwxmz"
    mgr.SaveFlowsheet(sim, os.path.join(args.out, out_name), True)
    rec["saved_as"] = out_name
    import acceptance
    rec["acceptance"] = acceptance.evaluate(rec)
    rec["status"] = "PASSED" if rec["acceptance"]["passed"] else "FAILED: " + "; ".join(rec["acceptance"]["failures"])
    return rec


mgr = B.Automation3()
results, ok = [], True
for f in args.files:
    try:
        r = check_file(mgr, f)
    except B.ParameterMismatch as e:
        r = dict(file=f, status="ABORTED: " + str(e))
    except Exception as e:  # noqa: BLE001
        r = dict(file=f, status="FAILED: " + str(e), traceback=traceback.format_exc())
    ok &= r.get("status") == "PASSED"
    results.append(r)
    B.log(f"{os.path.basename(f)}: {r['status']}")
json.dump(dict(all_passed=ok, restored_by_script=not args.no_restore, runs=results), open(os.path.join(args.out, "reproduce_dwsim_no_restore.json" if args.no_restore else "reproduce_dwsim.json"), "w"), indent=1,
          default=str)
B.log("ALL PASSED" if ok else "NOT ALL PASSED - see reproduce_dwsim.json")
sys.exit(0 if ok else 1)
