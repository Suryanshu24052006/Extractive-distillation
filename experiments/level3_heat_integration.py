"""P1 Level 3: heat-integrate the two columns and show what it saves.

(a) Direct column-to-column coupling (one column's condenser driving the other's reboiler):
    check temperature feasibility with the 10 degC process-process approach, using the selected design's
    temperatures and the limits that bound each column pressure.
(b) Feasible integration through the solvent loop: hot lean EG leaving C-102 preheats the rectified
    spirit in a new exchanger E-102 before it enters C-101 (heat that E-101 otherwise rejects to CW).
    The feed preheat temperature is swept, the continuous design variables are re-optimised at the best
    point, and savings are reported against the non-integrated optimum.
"""
import json
import sys
from dataclasses import asdict, replace
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "optimization")]
import thermo_models as tm                         # noqa: E402
import utilities as ut                             # noqa: E402
from flowsheet import Design, F_ETOH, F_WATER     # noqa: E402
from robust import robust_simulate                 # noqa: E402

RES, FIG = ROOT / "results", ROOT / "figures"


def direct_coupling_check(o):
    T1t, T1b = o["C101"]["T_top_C"], o["C101"]["T_bot_C"]
    T2t, T2b = o["C102"]["T_top_C"], o["C102"]["T_bot_C"]
    # C-101 condenser -> C-102 reboiler: needs T1_top >= T2_bot + 10.
    # Highest C-101 top T allowed: its bottom must stay <= 150 degC; bottom-top difference is fixed by the
    # composition change across the column, so T1_top_max = 150 - (T1b - T1t).
    T1_top_max = 150.0 - (T1b - T1t)
    # C-102 condenser -> C-101 reboiler: needs T2_top >= T1_bot + 10. C-102 bottom <= 150 degC caps its
    # top temperature at 150 - (T2b - T2t).
    T2_top_max = 150.0 - (T2b - T2t)
    return dict(
        C101_cond_to_C102_reb=dict(required_C101_top_C=T2b + 10, max_possible_C101_top_C=T1_top_max,
                                   feasible=T1_top_max >= T2b + 10),
        C102_cond_to_C101_reb=dict(required_C102_top_C=T1b + 10, max_possible_C102_top_C=T2_top_max,
                                   feasible=T2_top_max >= T1b + 10),
        temperatures=dict(C101_top=T1t, C101_bot=T1b, C102_top=T2t, C102_bot=T2b))


def main():
    best = json.load(open(RES / "opt_best.json"))
    d0 = Design(**best["design"])
    o0 = robust_simulate(d0)
    base_cost = o0["cost"]["Rs_per_L"]
    out = dict(base_design=asdict(d0), base_Rs_per_L=base_cost, direct=direct_coupling_check(o0))

    # (b) sweep feed preheat with the base design held fixed
    T_hot = o0["C102"]["T_bot_C"]
    Ts = np.arange(35.0, min(T_hot - 10.0, 115.0) + 0.1, 5.0)
    sweep = []
    for T in Ts:
        o = robust_simulate(replace(d0, T_feed_C=float(T)))
        if not o.get("ok"):
            continue
        sweep.append(dict(T_feed_C=float(T), feasible=o["feasible"], Rs_per_L=(o["cost"] or {}).get("Rs_per_L"),
                          C101_Qr=o["C101"]["Qr_kW"], E102_kW=o["E102_duty_kW"], E101_kW=o["E101_duty_kW"],
                          product_vv=o["product_vv"], lean_EG_out_C=o["E102_lean_EG_out_C"],
                          hi_ok=o["constraints"]["heat_integration"] >= 0))
    out["preheat_sweep_fixed_design"] = sweep
    # re-optimise the continuous variables at each preheat temperature that is thermally possible
    # (with the design fixed, the base sits on the 99.6 % v/v margin, so preheat alone tips it off-spec)
    from optimize import local_opt  # noqa: E402
    cands = [s["T_feed_C"] for s in sweep if s["hi_ok"] and s["T_feed_C"] > 35.0]
    reopt = []
    for T in cands[::2] + ([cands[-1]] if cands and cands[-1] not in cands[::2] else []):
        log = []
        dT, f = local_opt(replace(d0, T_feed_C=T), log, maxfev=140)
        oT = robust_simulate(dT)
        if oT.get("ok") and oT["feasible"]:
            reopt.append(dict(T_feed_C=T, Rs_per_L=oT["cost"]["Rs_per_L"], design=asdict(dT),
                              E102_kW=oT["E102_duty_kW"], E101_kW=oT["E101_duty_kW"],
                              C101_Qr=oT["C101"]["Qr_kW"], C102_Qr=oT["C102"]["Qr_kW"],
                              steam_kg_h=oT["steam_C101"]["kg_h"] + oT["steam_C102"]["kg_h"],
                              product_vv=oT["product_vv"], lean_EG_out_C=oT["E102_lean_EG_out_C"]))
        print(f"  preheat {T:.0f} C -> {reopt[-1]['Rs_per_L'] if reopt and reopt[-1]['T_feed_C'] == T else 'infeasible'}")
    out["preheat_reoptimised"] = reopt
    if reopt:
        b = min(reopt, key=lambda r: r["Rs_per_L"])
        out["integrated_design"] = b["design"]
        out["integrated"] = {k: v for k, v in b.items() if k != "design"}
        out["saving_Rs_per_L"] = base_cost - b["Rs_per_L"]
        out["saving_lakh_per_yr"] = out["saving_Rs_per_L"] * o0["product_L_h"] * ut.HOURS / 1e5
        out["steam_saving_kg_h"] = (o0["steam_C101"]["kg_h"] + o0["steam_C102"]["kg_h"]) - b["steam_kg_h"]
    json.dump(out, open(RES / "level3_heat_integration.json", "w"), indent=1, default=float)
    print(json.dumps({k: v for k, v in out.items() if k != "preheat_sweep_fixed_design"}, indent=1, default=float))

    if sweep:
        fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
        T = [s["T_feed_C"] for s in sweep]
        ax[0].plot(T, [s["C101_Qr"] for s in sweep], "o-", label="C-101 reboiler")
        ax[0].plot(T, [s["E102_kW"] for s in sweep], "s-", label="E-102 recovered")
        ax[0].plot(T, [s["E101_kW"] for s in sweep], "^-", label="E-101 to CW")
        ax[0].set(xlabel="rectified-spirit feed temperature / °C", ylabel="duty / kW",
                  title="Lean-EG → feed preheat (design fixed)")
        ax[0].legend(fontsize=8)
        ax[1].plot(T, [s["Rs_per_L"] for s in sweep], "o:", color="0.6", label="design fixed")
        if out.get("preheat_reoptimised"):
            ax[1].plot([r["T_feed_C"] for r in out["preheat_reoptimised"]],
                       [r["Rs_per_L"] for r in out["preheat_reoptimised"]], "s-", color="C2", label="re-optimised, feasible")
        ax[1].axhline(1.2603, color="C3", ls="--", lw=0.8, label="sieve quote")
        ax[1].legend(fontsize=7)
        ax[1].set(xlabel="feed temperature / °C", ylabel="running cost ₹/L", title="Cost")
        for s in sweep:
            if not s["feasible"]:
                ax[1].plot(s["T_feed_C"], s["Rs_per_L"], "rx")
        fig.tight_layout()
        fig.savefig(FIG / "fig_level3_heat_integration.png", dpi=170)


if __name__ == "__main__":
    main()
