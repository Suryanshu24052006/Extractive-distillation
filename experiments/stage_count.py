"""Running cost vs C-101 stage count (continuous variables re-optimised at each N; feed stage kept at the same
fraction of the column). Shows how flat the optimum is, so the stage choice rests on capital/robustness."""
import json
import sys
from dataclasses import asdict, replace
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "optimization")]
from flowsheet import Design             # noqa: E402
from optimize import local_opt           # noqa: E402
from robust import robust_simulate       # noqa: E402

RES, FIG = ROOT / "results", ROOT / "figures"
d0 = Design(**json.load(open(RES / "opt_best.json"))["design"])
rows = []
for N in (31, 33, 35, 37, 39, 41, 43, 47):
    NF = int(round(d0.NF1 * (N - 1) / (d0.N1 - 1)))
    # keep the reboiler pressure (hence its temperature vs the LP-steam limit) unchanged as stages are added:
    # shift the top pressure by the extra/fewer stages x dP; otherwise the local search starts on MP steam
    P_top = d0.P1_top_kPa - (N - d0.N1) * d0.dP1_kPa
    d, f = local_opt(replace(d0, N1=N, NF1=NF, P1_top_kPa=P_top), [], maxfev=110)
    o = robust_simulate(d)
    rows.append(dict(N1=N, NF1=NF, feasible=bool(o.get("feasible")), Rs_per_L=(o.get("cost") or {}).get("Rs_per_L"),
                     RR1=d.RR1, S=d.S, C101_Qr_kW=o["C101"]["Qr_kW"] if o.get("ok") else None))
    print(rows[-1])
json.dump(rows, open(RES / "stage_count.json", "w"), indent=1)
ok = [r for r in rows if r["feasible"]]
fig, ax = plt.subplots(figsize=(5.5, 3.5))
ax.plot([r["N1"] for r in ok], [r["Rs_per_L"] for r in ok], "o-")
ax.set(xlabel="C-101 theoretical stages (incl. condenser and reboiler)", ylabel="running cost, ₹/L",
       title="Cost vs stage count (re-optimised)")
a2 = ax.twinx()
a2.plot([r["N1"] for r in ok], [r["RR1"] for r in ok], "s:", color="C3")
a2.set_ylabel("reflux ratio", color="C3")
fig.tight_layout()
fig.savefig(FIG / "fig_stage_count.png", dpi=170)
