"""Temperature feasibility of the Level-3 exchanger E-102 (hot lean EG preheats the rectified spirit).
Counter-current: hot C-102 bottoms -> E-102 -> E-101; cold spirit 35 degC -> T_feed at the 3 kg/cm2(g) supply
pressure (before the letdown valve). Checks both terminal approaches (>= 10 degC, PS rule applied to
process-process exchange, A11), that the cold side stays liquid (bubble point at supply pressure above its outlet),
and that no internal temperature cross occurs (single-phase on both sides -> linear-in-enthalpy profiles).
Output: results/e102_check.json"""
import json, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import flowsheet as fs  # noqa: E402
import thermo_models as tm  # noqa: E402
from flowsheet import Design, simulate  # noqa: E402

d = Design(**json.load(open(ROOT / "results" / "level3_heat_integration.json"))["integrated_design"])
o = simulate(d)
Th_in, Th_out = o["C102"]["T_bot_C"], o["E102_lean_EG_out_C"]
Tc_in, Tc_out = 35.0, d.T_feed_C
P_supply = 3.0 * 0.981e5 + 101325.0
z = np.array([fs.F_ETOH, fs.F_WATER, 0.0]); z = z / z.sum()
Tb, _ = tm.System(fs.default_model(d.model)).bubble_T(z, P_supply, 370.0)
# internal check: hot side cools linearly in duty, cold side heats linearly in duty (single phase, ~constant cp)
f = np.linspace(0, 1, 21)
hot = Th_in - (Th_in - Th_out) * f           # along the hot path from its inlet
cold = Tc_out - (Tc_out - Tc_in) * f          # counter-current: cold outlet faces hot inlet
dT_min = float((hot - cold).min())
res = dict(design=d.__dict__, E102_kW=o["E102_duty_kW"], hot_in_C=Th_in, hot_out_C=Th_out, cold_in_C=Tc_in,
           cold_out_C=Tc_out, approach_hot_end_C=Th_in - Tc_out, approach_cold_end_C=Th_out - Tc_in,
           min_internal_dT_C=dT_min, feed_bubble_T_at_supply_C=float(Tb - 273.15),
           cold_side_liquid=bool(Tb - 273.15 > Tc_out),
           LMTD_C=float(((Th_in - Tc_out) - (Th_out - Tc_in)) / np.log((Th_in - Tc_out) / (Th_out - Tc_in))),
           feasible=bool(o["feasible"]), steam_C101=o["steam_C101"], steam_C102=o["steam_C102"])
res["UA_kW_per_K"] = res["E102_kW"] / res["LMTD_C"]
res["ok"] = bool(res["approach_hot_end_C"] >= 10 and res["approach_cold_end_C"] >= 10 and dT_min >= 10
                 and res["cold_side_liquid"] and res["feasible"])
json.dump(res, open(ROOT / "results" / "e102_check.json", "w"), indent=1, default=float)
print({k: (round(v, 2) if isinstance(v, float) else v) for k, v in res.items() if k not in ("design", "steam_C101", "steam_C102")})
print("steam:", res["steam_C101"]["level"], round(res["steam_C101"]["approach_C"], 2), res["steam_C102"]["level"], round(res["steam_C102"]["approach_C"], 2))
