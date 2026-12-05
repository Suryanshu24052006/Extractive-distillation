"""Open the saved closed-loop file WITHOUT re-solving and read what it contains: the converged stream results,
the glycol balance, the recycle status, which NRTL pairs DWSIM keeps when the file is opened, and DWSIM's own
vapour pressures. Writes reopen_read.json.   Run:  python reopen_read.py"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.argv = [sys.argv[0]]
sys.path.insert(0, HERE)
import build_dwsim_flowsheet as B  # noqa: E402
from System import Array, Object  # noqa: E402

mgr = B.Automation3()
sim = mgr.LoadFlowsheet(os.path.join(HERE, "P1_final_closed_loop.dwxmz"))
get = lambda t: sim.GetFlowsheetSimulationObject(t).GetAsObject()   # interface -> concrete stream
S = {t: B.stream_data(get(t)) for t in ("PRODUCT", "WATER", "MAKEUP-EG", "SOLVENT", "LEAN-EG")}
eg = lambda d: d["mass_flow_kg_h"] * d["mass_frac"]["Ethylene glycol"]
rec = sim.GetFlowsheetSimulationObject("REC-1").GetAsObject()
try:
    rec_conv = bool(rec.Converged)
except Exception:  # noqa: BLE001
    rec_conv = None
pp = list(sim.PropertyPackages.Values)[0]
_m = [m for m in pp.GetType().GetMethods() if m.Name == "AUX_PVAPi" and
      m.GetParameters().Length == 2 and m.GetParameters()[0].ParameterType.Name == "String"]
pvap = lambda c, T: float(_m[0].Invoke(pp, Array[Object]([c, float(T)])))
psat = {}
for c in B.CMP:
    psat[c] = {}
    for T in (350.0, 380.0, 410.0, 440.0):
        try:
            psat[c][str(T)] = pvap(c, T)
        except Exception as e:  # noqa: BLE001
            psat[c][str(T)] = f"n/a: {e}"
out = dict(pairs_on_open=B.read_nrtl_pairs(pp), recycle_converged=rec_conv, streams=S,
           makeup_g_h=eg(S["MAKEUP-EG"]) * 1000, eg_out_g_h=(eg(S["PRODUCT"]) + eg(S["WATER"])) * 1000,
           dwsim_psat_Pa=psat)
out["imbalance_g_h"] = out["makeup_g_h"] - out["eg_out_g_h"]
json.dump(out, open(os.path.join(HERE, "reopen_read.json"), "w"), indent=1, default=str)
print("READ OK | EG in %.2f g/h, out %.2f g/h | pairs on open: %s" % (out["makeup_g_h"], out["eg_out_g_h"],
      list(out["pairs_on_open"].keys())))
