"""Why does DWSIM predict ~4x more glycol slip into the C-102 water distillate than the Python model?

Equipment and operating point frozen at the optimiser's design (results/opt_best_optimizer.json, C-102 reflux before
the A22 margin; the DWSIM comparison that showed the 4x gap was run for this design); only the property inputs
change. Cases:
  * nominal Python model;
  * EG/water NRTL pair at the ends of its 2-sigma main axis (regression covariance);
  * EG vapour pressure scaled by a factor k (all temperatures), to find the k that reproduces DWSIM's slip;
  * the pairs DWSIM itself uses when the saved file is reopened without re-entering parameters
    (dwsim/run_selected/reopen_read.json: DWSIM databank EtOH/EG, and the EG/water set DWSIM estimates).
Output: results/glycol_slip_check.json
"""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import flowsheet  # noqa: E402
import robust  # noqa: E402
import thermo_models as tm  # noqa: E402
from flowsheet import Design  # noqa: E402
from robust import robust_simulate  # noqa: E402

RES = ROOT / "results"
# DWSIM's own estimate for Water/EG, printed by DWSIM on reload ("Estimated NRTL IP set for Water/Ethylene
# glycol: -670.72/669.14/0.2", dwsim/run_selected/reopen2_log.txt); Water first -> EG first swaps A12/A21.
DWSIM_EST_WATER_EG = (-670.72, 669.14, 0.2)


def reset():
    robust._LAST.clear()
    robust._ANCHOR = None


def run(d):
    reset()
    o = robust_simulate(d)
    if not o.get("ok"):
        return dict(ok=False)
    return dict(ok=True, EG_D2_g_h=1000 * float(o["EG_loss_D2_kg_h"]), EG_D1_g_h=1000 * float(o["EG_loss_D1_kg_h"]),
                makeup_g_h=1000 * float(o["makeup_EG_kg_h"]), vv=float(o["product_vv"]),
                recycle_converged=bool(o.get("recycle_converged")),
                feasible=bool(o.get("feasible")), Rs_per_L=(o.get("cost") or {}).get("Rs_per_L"))


def main():
    flowsheet.EG_SLIP_MAX_KG_H = float("inf")   # this study varies the slip itself; judge feasibility without the A22 rule
    d = Design(**json.load(open(RES / "opt_best_optimizer.json"))["design"])   # optimiser reflux (before A22)
    dw = json.load(open(RES / "dwsim_summary_optimizer_reflux.json"))
    dw_D2 = None
    for r in __import__("csv").DictReader(open(RES / "dwsim_vs_python_optimizer_reflux.csv")):
        if r["quantity"].startswith("EG in water distillate"):
            dw_D2 = 1000 * float(r["dwsim"])
    base_w = list(flowsheet.EG_FIT["params"][:2]); base_a = flowsheet.EG_FIT["alpha"]
    base_e = list(flowsheet.ETOH_EG_FIT)
    psat0 = tm.PSAT[2, 0].copy()
    rows = []
    rows.append(dict(case="nominal Python model", **run(d)))
    w, v = np.linalg.eigh(np.array(flowsheet.EG_FIT["covariance_A12_A21"]))
    main_ax = v[:, -1] * np.sqrt(w[-1])
    for k in (-2, 2):
        flowsheet.EG_FIT["params"][:2] = [base_w[0] + k * main_ax[0], base_w[1] + k * main_ax[1]]
        rows.append(dict(case=f"EG/W pair main axis {k:+d} sigma", **run(d)))
    flowsheet.EG_FIT["params"][:2] = base_w
    for f in (1.005, 1.01, 1.02, 1.03, 1.05, 1.1, 1.2):
        tm.PSAT[2, 0] = psat0 + np.log(f)
        rows.append(dict(case=f"EG vapour pressure x{f:g}", psat_factor=f, **run(d)))
    tm.PSAT[2, 0] = psat0
    # pairs DWSIM falls back to on reopening the saved file without re-entering them
    flowsheet.ETOH_EG_FIT[:] = list(tm.DWSIM_NRTL[(0, 2)])
    flowsheet.EG_FIT["params"][:2] = [DWSIM_EST_WATER_EG[1], DWSIM_EST_WATER_EG[0]]
    flowsheet.EG_FIT["alpha"] = DWSIM_EST_WATER_EG[2]
    rows.append(dict(case="DWSIM fall-back pairs on reopen (databank EtOH/EG + estimated EG/W)", **run(d)))
    flowsheet.ETOH_EG_FIT[:] = base_e
    flowsheet.EG_FIT["params"][:2] = base_w
    flowsheet.EG_FIT["alpha"] = base_a

    # mitigation: can C-102 operation/rectifying stages hold the slip down if EG is 2 % more volatile?
    from dataclasses import replace
    mit = []
    for f in (1.0, 1.02):
        tm.PSAT[2, 0] = psat0 + np.log(f)
        opts = [("selected", d)] + [(f"RR2 x{k:g}", replace(d, RR2=d.RR2 * k)) for k in (1.05, 1.1, 1.2, 1.3, 1.5)]
        opts += [("+2 rectifying stages", replace(d, N2=d.N2 + 2, NF2=d.NF2 + 2))]
        opts += [(f"+2 stages, RR2 x{k:g}", replace(d, N2=d.N2 + 2, NF2=d.NF2 + 2, RR2=d.RR2 * k)) for k in (1.05, 1.1, 1.2)]
        for lab, dd in opts:
            mit.append(dict(psat_factor=f, change=lab, **run(dd)))
    tm.PSAT[2, 0] = psat0
    ps = [(r["psat_factor"], r["EG_D2_g_h"]) for r in rows if "psat_factor" in r and r["ok"]]
    ps = [(1.0, rows[0]["EG_D2_g_h"])] + ps
    k_match = None
    if dw_D2 is not None and ps[-1][1] >= dw_D2 >= ps[0][1]:
        xs, ys = zip(*ps)
        k_match = float(np.interp(dw_D2, ys, xs))
    out = dict(dwsim_EG_in_water_distillate_g_h=dw_D2, dwsim_EG_loss_total_g_h=1000 * dw["dwsim_EG_loss_kg_h"],
               cases=rows, mitigation=mit, psat_factor_reproducing_dwsim=k_match,
               note="Equipment fixed at the selected design; only property inputs changed.")
    json.dump(out, open(RES / "glycol_slip_check.json", "w"), indent=1)
    for r in rows:
        print(f"{r['case']:70s} D2 EG {r.get('EG_D2_g_h', float('nan')):8.2f} g/h  vv {r.get('vv', float('nan')):.3f}")
    for r in mit:
        print(f"Psat x{r['psat_factor']:<5} {r['change']:22s} D2 EG {r.get('EG_D2_g_h', float('nan')):8.2f} g/h  Rs/L {r.get('Rs_per_L')}  feas {r.get('feasible')}")
    print("DWSIM D2 EG g/h:", dw_D2, " Psat factor reproducing it:", k_match)


if __name__ == "__main__":
    main()
