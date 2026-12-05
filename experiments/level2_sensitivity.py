"""P1 Level 2 sensitivities around the selected design (Q1 and Q4 are 'Predict first':
this script must only be run after the participant's predictions are in the work log).

  1. purity vs reflux ratio at FIXED glycol flow (Q1)
  2. purity vs glycol-to-feed ratio at fixed reflux
  3. purity vs glycol feed temperature
  4. C-101 top pressure: purity, bottom T vs 150 degC, steam level, cost
  5. C-102 top pressure: bottom T vs 150 degC, condensing T vs cooling water, cost (Q4)
All other design variables are held at the selected optimum. Results: results/level2_sensitivity.json,
figures/fig_sens_*.png.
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
sys.path.insert(0, str(ROOT / "src"))
from flowsheet import F_ETOH, F_WATER, Design   # noqa: E402
from robust import robust_simulate              # noqa: E402

RES, FIG = ROOT / "results", ROOT / "figures"
F_TOT = F_ETOH + F_WATER


def sweep(d0, var, values):
    rows = []
    for v in values:
        o = robust_simulate(replace(d0, **{var: float(v)}))
        if not o.get("ok"):
            rows.append(dict(value=float(v), ok=False))
            continue
        rows.append(dict(value=float(v), ok=True, vv=o["product_vv"], x=o["product_x_etoh_free"],
                         EG_ppm=o["product_EG_ppm"], feasible=o["feasible"],
                         Rs_per_L=(o["cost"] or {}).get("Rs_per_L"),
                         T1_bot=o["C101"]["T_bot_C"], T2_bot=o["C102"]["T_bot_C"],
                         T1_top=o["C101"]["T_top_C"], T2_top=o["C102"]["T_top_C"],
                         Qr1=o["C101"]["Qr_kW"], Qr2=o["C102"]["Qr_kW"],
                         steam1=(o["steam_C101"] or {}).get("level"), steam2=(o["steam_C102"] or {}).get("level"),
                         cw1=o["cw_C101"] is not None, cw2=o["cw_C102"] is not None,
                         glycol_T_margin=o["constraints"]["glycol_T_max_C"]))
    return rows


def _purity_panel(a, rows, xl, key=None):
    r = [x for x in rows if x["ok"]]
    xs = [x["value"] for x in r]
    a.plot(xs, [x["vv"] for x in r], "o-", ms=3.5)
    a.axhline(99.5, color="k", ls="--", lw=0.8)
    a.set(xlabel=xl, ylabel="product % v/v at 15.6 °C")
    if key == "S":
        sec = a.secondary_xaxis("top", functions=(lambda s: s / F_TOT, lambda r: r * F_TOT))
        sec.set_xlabel("glycol / feed (mol/mol)")
    a2 = a.twinx()
    a2.plot(xs, [x["Qr1"] for x in r], "s:", color="C3", ms=3)
    a2.set_ylabel("C-101 reboiler kW", color="C3")


def _pressure_panel(a, rows, col):
    r = [x for x in rows if x["ok"]]
    P = [x["value"] for x in r]
    tb, tt = ("T1_bot", "T1_top") if col == "C-101" else ("T2_bot", "T2_top")
    a.plot(P, [x[tb] for x in r], "o-", ms=3.5, label="bottom T")
    a.plot(P, [x[tt] for x in r], "s-", ms=3.5, label="top (condensing) T")
    a.axhline(150, color="r", ls="--", lw=0.8); a.text(P[0], 151, "glycol limit 150 °C", fontsize=7, color="r")
    a.axhline(137.5, color="C1", ls=":", lw=0.8); a.text(P[0], 132.5, "LP steam, 10 °C approach: 137.5 °C", fontsize=7, color="C1")
    a.axhline(135.5, color="C1", ls="-.", lw=0.6); a.text(P[0], 128, "with 2 K design margin: 135.5 °C", fontsize=7, color="C1")
    a.axhline(37, color="C0", ls=":", lw=0.8); a.text(P[0], 39, "cooling water can condense ≥ 37 °C", fontsize=7, color="C0")
    a.set(xlabel=f"{col} top pressure, kPa", ylabel="°C", title=col)
    a.legend(fontsize=7, loc="center right")


def main(part="open"):
    best = json.load(open(RES / "opt_best.json"))
    d0 = Design(**best["design"])
    FIG.mkdir(exist_ok=True)
    REP = ROOT / "report"
    if part in ("open", "all"):
        # NOT predict-first: glycol/feed ratio, glycol temperature, C-101 pressure
        out = dict(base=asdict(d0))
        out["S"] = sweep(d0, "S", np.linspace(10, 80, 15))
        out["T_solv_C"] = sweep(d0, "T_solv_C", np.linspace(40, 110, 15))
        out["P1_top_kPa"] = sweep(d0, "P1_top_kPa", np.linspace(20, 80, 13))
        json.dump(out, open(RES / "level2_open.json", "w"), indent=1, default=float)
        fig, ax = plt.subplots(1, 3, figsize=(13, 3.6))
        _purity_panel(ax[0], out["S"], "glycol feed, kmol/h", "S")
        _purity_panel(ax[1], out["T_solv_C"], "glycol feed temperature, °C")
        _pressure_panel(ax[2], out["P1_top_kPa"], "C-101")
        fig.tight_layout(); fig.savefig(REP / "fig_sens_open.png", dpi=160, bbox_inches="tight"); plt.close(fig)
    if part in ("predict", "all"):
        # PREDICT-FIRST (Q1, Q4): run only after the participant's entries are in work_log.md
        out = dict(base=asdict(d0))
        out["RR1_fixed_glycol"] = sweep(d0, "RR1", np.r_[np.linspace(0.15, 1.0, 12), np.linspace(1.2, 4.0, 8)])
        out["P2_top_kPa"] = sweep(d0, "P2_top_kPa", np.r_[np.linspace(4, 20, 9), np.linspace(25, 60, 8)])
        json.dump(out, open(RES / "level2_predict.json", "w"), indent=1, default=float)
        fig, a = plt.subplots(figsize=(6, 3.6))
        _purity_panel(a, out["RR1_fixed_glycol"], "C-101 reflux ratio (glycol flow fixed)")
        fig.tight_layout(); fig.savefig(REP / "fig_q1_reflux.png", dpi=160, bbox_inches="tight"); plt.close(fig)
        fig, a = plt.subplots(figsize=(6, 3.6))
        _pressure_panel(a, out["P2_top_kPa"], "C-102")
        fig.tight_layout(); fig.savefig(REP / "fig_q4_pressure.png", dpi=160, bbox_inches="tight"); plt.close(fig)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "open")
