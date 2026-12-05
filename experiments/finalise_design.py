"""Final design = cost optimum from optimize.py with the C-102 reflux raised 5 % (P1-A22).

At the optimiser's minimum-cost C-102 reflux the glycol slip into the water distillate sits on a steep part of its
curve (1 % more EG volatility -> 5x the slip; experiments/glycol_slip_check.py, DWSIM 4x). +5 % reflux brings the slip
under the 1 g/h design rule (A22) and is confirmed in DWSIM. The optimiser's raw result is kept as
results/opt_best_optimizer.json; results/opt_best.json becomes the final design used by every later step.
"""
import json
import sys
from dataclasses import asdict, replace
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from flowsheet import Design, public  # noqa: E402
from robust import robust_simulate  # noqa: E402

RES = ROOT / "results"
RR2_FACTOR = 1.05

cur = json.load(open(RES / "opt_best.json"))
if not cur.get("finalised"):          # fresh optimiser output -> keep it
    json.dump(cur, open(RES / "opt_best_optimizer.json", "w"), indent=1, default=float)
opt = json.load(open(RES / "opt_best_optimizer.json"))
d0 = Design(**opt["design"])
d = replace(d0, RR2=d0.RR2 * RR2_FACTOR)
o = robust_simulate(d)
assert o["ok"] and o["feasible"], "final design infeasible"
json.dump(dict(design=asdict(d), result=public(o), finalised=True, RR2_factor=RR2_FACTOR,
               optimizer_RR2=d0.RR2, optimizer_Rs_per_L=opt["result"]["cost"]["Rs_per_L"]),
          open(RES / "opt_best.json", "w"), indent=1, default=float)
print(f"final design: RR2 {d0.RR2:.4f} -> {d.RR2:.4f}; Rs/L {opt['result']['cost']['Rs_per_L']:.4f} -> "
      f"{o['cost']['Rs_per_L']:.4f}; C-102 slip {o['EG_loss_D2_kg_h'] * 1000:.2f} g/h")
