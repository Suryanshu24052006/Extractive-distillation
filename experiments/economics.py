"""P1 Level 2 economics + Q6/Q7: running cost of the selected design vs the molecular-sieve quote,
glycol balance, break-even values and the single number that flips the decision.

Reads results/opt_best.json (selected design), re-simulates it, writes results/economics.json and
figures/fig_cost_vs_sieve.png, figures/fig_breakeven.png.
"""
import json
import sys
from dataclasses import asdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import utilities as ut                                       # noqa: E402
from flowsheet import EG_PRICE, Design, public, sieve_cost   # noqa: E402
from robust import robust_simulate                           # noqa: E402

RES, FIG = ROOT / "results", ROOT / "figures"


def ed_cost_parts(o, lp=1600.0, mp=2200.0, cw=4.0, eg=EG_PRICE, eg_extra_kg_h=0.0):
    L = o["product_L_h"]
    s1, s2 = o["steam_C101"], o["steam_C102"]
    price = {"LP": lp, "MP": mp}
    steam = s1["kg_h"] / 1000 * price[s1["level"]] + s2["kg_h"] / 1000 * price[s2["level"]]
    cwv = (o["cw_C101"]["m3_h"] + o["cw_C102"]["m3_h"] + o["cw_E101"]["m3_h"]) * cw
    egc = (o["makeup_EG_kg_h"] + eg_extra_kg_h) * eg
    return dict(steam=steam / L, cw=cwv / L, eg=egc / L, total=(steam + cwv + egc) / L)


def sieve_parts(L, lp=1600.0, steam_kg_L=0.60, kwh_L=0.03, elec=8.0, ads_lakh=12.0):
    return dict(steam=steam_kg_L * lp / 1000, elec=kwh_L * elec, ads=ads_lakh * 1e5 / (L * ut.HOURS),
                total=steam_kg_L * lp / 1000 + kwh_L * elec + ads_lakh * 1e5 / (L * ut.HOURS))


def breakeven(o):
    """Value of each single input at which ED and sieve cost the same (others at base)."""
    L = o["product_L_h"]
    base_ed, base_sv = ed_cost_parts(o)["total"], sieve_parts(L)["total"]
    out = {}

    def solve(fun, lo, hi):
        from scipy.optimize import brentq
        try:
            return brentq(fun, lo, hi)
        except ValueError:
            return None
    # LP and MP price move together with the boiler fuel: common multiplier on both steam prices
    out["steam_price_multiplier"] = solve(lambda m: ed_cost_parts(o, 1600 * m, 2200 * m)["total"]
                                          - sieve_parts(L, 1600 * m)["total"], 0.01, 100)
    out["MP_price_Rs_t"] = solve(lambda p: ed_cost_parts(o, mp=p)["total"] - base_sv, 0, 1e5)
    out["sieve_steam_kg_per_L"] = solve(lambda s: base_ed - sieve_parts(L, steam_kg_L=s)["total"], 0, 10)
    out["sieve_adsorbent_lakh_per_yr"] = solve(lambda a: base_ed - sieve_parts(L, ads_lakh=a)["total"], 0, 1e4)
    out["sieve_kWh_per_L"] = solve(lambda k: base_ed - sieve_parts(L, kwh_L=k)["total"], 0, 50)
    out["EG_extra_loss_kg_h"] = solve(lambda x: ed_cost_parts(o, eg_extra_kg_h=x)["total"] - base_sv, 0, 1e4)
    return out


def main():
    best = json.load(open(RES / "opt_best.json"))
    d = Design(**best["design"])
    o = robust_simulate(d)
    assert o["ok"] and o["feasible"], "selected design must be feasible"
    L = o["product_L_h"]
    ed, sv = ed_cost_parts(o), sieve_parts(L)
    be = breakeven(o)
    # relative change needed to flip, for the ranking in Q7
    base_vals = dict(steam_price_multiplier=1.0, MP_price_Rs_t=2200.0, sieve_steam_kg_per_L=0.60,
                     sieve_adsorbent_lakh_per_yr=12.0, sieve_kWh_per_L=0.03, EG_extra_loss_kg_h=0.0)
    flip = {k: (None if v is None else (v - base_vals[k]) / base_vals[k] if base_vals[k] else None)
            for k, v in be.items()}
    makeup_t_yr = o["makeup_EG_kg_h"] * ut.HOURS / 1000
    out = dict(design=asdict(d), product_L_h=L, product_ML_yr=L * ut.HOURS / 1e6,
               utilities=o["cost"], ed_cost_Rs_per_L=ed, sieve_cost_Rs_per_L=sv,
               ed_annual_lakh=ed["total"] * L * ut.HOURS / 1e5, sieve_annual_lakh=sv["total"] * L * ut.HOURS / 1e5,
               decision="extractive distillation" if ed["total"] < sv["total"] else "molecular sieves",
               breakeven=be, relative_change_to_flip=flip,
               glycol=dict(loss_in_product_kg_h=o["EG_loss_D1_kg_h"], loss_in_water_kg_h=o["EG_loss_D2_kg_h"],
                           makeup_kg_h=o["makeup_EG_kg_h"], makeup_t_per_yr=makeup_t_yr,
                           makeup_Rs_lakh_per_yr=makeup_t_yr * 1000 * EG_PRICE / 1e5,
                           inventory_circulating_kg_h=o["solvent_feed"][2] * 62.06784),
               steam=dict(C101=o["steam_C101"], C102=o["steam_C102"]),
               cw=dict(C101=o["cw_C101"], C102=o["cw_C102"], E101=o["cw_E101"]))
    json.dump(out, open(RES / "economics.json", "w"), indent=1, default=float)
    print(json.dumps({k: out[k] for k in ("ed_cost_Rs_per_L", "sieve_cost_Rs_per_L", "decision", "breakeven",
                                          "relative_change_to_flip", "glycol")}, indent=1, default=float))

    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    parts_ed = [("steam", ed["steam"]), ("cooling water", ed["cw"]), ("EG make-up", ed["eg"])]
    parts_sv = [("steam", sv["steam"]), ("electricity", sv["elec"]), ("adsorbent", sv["ads"])]
    cols = dict(steam="#c0504d", **{"cooling water": "#4f81bd", "EG make-up": "#9bbb59", "electricity": "#8064a2",
                                    "adsorbent": "#f79646"})
    for y, parts in ((1, parts_ed), (0, parts_sv)):
        left = 0
        for name, v in parts:
            ax.barh(y, v, left=left, color=cols[name], label=name if y == 1 or name not in dict(parts_ed) else None)
            if v > 0.04:
                ax.text(left + v / 2, y, f"{v:.2f}", ha="center", va="center", color="white", fontsize=8)
            left += v
        ax.text(left + 0.02, y, f"₹{left:.2f}/L", va="center", fontsize=9)
    ax.set_yticks([0, 1], ["Molecular sieve (quote)", "EG extractive distillation"])
    ax.set_xlabel("running cost, ₹ per litre of product at 15.6 °C")
    h, lab = ax.get_legend_handles_labels()
    ax.legend(h, lab, fontsize=7, loc="lower right", ncol=2)
    ax.set_xlim(0, max(ed["total"], sv["total"]) * 1.25)
    fig.tight_layout()
    fig.savefig(FIG / "fig_cost_vs_sieve.png", dpi=170)


if __name__ == "__main__":
    main()
