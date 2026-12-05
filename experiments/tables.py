"""Stream table, column-specification table and column profiles for the selected design
(and the heat-integrated variant), generated from the converged Python model.

Outputs: results/stream_table_<case>.csv, results/column_table_<case>.csv, figures/fig_profiles.png
V-101 outlet (C-102 feed) is an isenthalpic flash at the C-102 feed-stage pressure.
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import spec_conversion as sc                                     # noqa: E402
import thermo_models as tm                                       # noqa: E402
import utilities as ut                                           # noqa: E402
from flowsheet import F_ETOH, F_WATER, Design, default_model    # noqa: E402
from robust import robust_simulate                               # noqa: E402

RES, FIG = ROOT / "results", ROOT / "figures"
C3 = (0, 1, 2)
MW = tm.MW[:3]


def h_liq(T, n):
    return float(n @ (tm.h_ig_vec(np.array([T]), C3)[0] - tm.dhvap_vec(np.array([T]), C3)[0]))


def ph_flash(n, H, P, model):
    """Isenthalpic flash of total flows n (kmol/h) with enthalpy H (J/h) at P (Pa)."""
    sysm = tm.System(model, C3)
    z = n / n.sum()

    def split(T):
        K = sysm.K(T, z, P)
        if (K * z).sum() <= 1.0:
            return 0.0, z, z
        if (z / K).sum() <= 1.0:
            return 1.0, z, z
        f = lambda b: float((z * (K - 1) / (1 + b * (K - 1))).sum())
        b = brentq(f, 1e-12, 1 - 1e-12)
        x = z / (1 + b * (K - 1))
        return b, x / x.sum(), K * x / (K * x).sum()

    def resid(T):
        b, x, y = split(T)
        hv = tm.h_ig_vec(np.array([T]), C3)[0]
        hl = hv - tm.dhvap_vec(np.array([T]), C3)[0]
        Ft = n.sum()
        return Ft * ((1 - b) * (x @ hl) + b * (y @ hv)) - H

    T = brentq(resid, 250.0, 500.0)
    return T, split(T)[0]


def stream(name, n, T_K, P_Pa, vf=0.0, note=""):
    m = n * MW
    d = dict(stream=name, T_C=T_K - 273.15, P_kPa=P_Pa / 1e3, vapour_fraction=vf,
             EtOH_kmol_h=n[0], water_kmol_h=n[1], EG_kmol_h=n[2], total_kmol_h=n.sum(), total_kg_h=m.sum(),
             w_EtOH=m[0] / m.sum(), w_water=m[1] / m.sum(), w_EG=m[2] / m.sum(), note=note)
    return d


def tables(d: Design, tag: str):
    o = robust_simulate(d)
    assert o.get("ok"), o
    r1, r2 = o["_c1"].result, o["_c2"].result
    model = default_model(d.model)
    feed = np.array([F_ETOH, F_WATER, 0.0])
    P_feed = 3.0 * 0.981e5 + 101325.0
    rows = [stream("1 RS-FEED", feed, 308.15, P_feed, 0, "rectified spirit, 2650 L/h @15.6 °C")]
    if d.T_feed_C > 35.0:
        rows.append(stream("1a RS-FEED hot (E-102 out)", feed, d.T_feed_C + 273.15, P_feed, 0, "preheated by lean EG"))
    solv = np.array(o["solvent_feed"])
    rows.append(stream("2 SOLVENT to C-101", solv, d.T_solv_C + 273.15, d.P1_top_kPa * 1e3 + 50e3, 0, "recycle + make-up"))
    D1 = r1["D"]
    rows.append(stream("3 PRODUCT", D1, r1["T"][0], r1["P"][0], 0,
                       f"{o['product_vv']:.2f} % v/v, {o['product_EG_ppm']:.1f} mg/kg EG, {o['product_L_h']:.0f} L/h @15.6 °C"))
    B1 = r1["B"]
    rows.append(stream("4 C-101 BOTTOMS", B1, r1["T"][-1], r1["P"][-1], 0))
    P_f2 = r2["P"][d.NF2]
    Tf2, vf2 = ph_flash(B1, h_liq(r1["T"][-1], B1), P_f2, model)
    rows.append(stream("5 C-102 FEED (V-101 out)", B1, Tf2, P_f2, vf2, "isenthalpic flash"))
    rows.append(stream("6 WATER", r2["D"], r2["T"][0], r2["P"][0], 0, "to effluent treatment"))
    B2 = r2["B"]
    rows.append(stream("7 LEAN EG (C-102 bottoms)", B2, r2["T"][-1], r2["P"][-1], 0))
    if d.T_feed_C > 35.0:
        rows.append(stream("7a LEAN EG after E-102", B2, o["E102_lean_EG_out_C"] + 273.15, d.P1_top_kPa * 1e3 + 50e3, 0))
    rows.append(stream("8 COOLED EG (E-101 out)", B2, d.T_solv_C + 273.15, d.P1_top_kPa * 1e3 + 50e3, 0))
    mk = np.array([0.0, 0.0, o["makeup_EG_kg_h"] / tm.MW[2]])
    rows.append(stream("9 MAKE-UP EG", mk, 308.15, d.P1_top_kPa * 1e3 + 50e3, 0, f"{o['makeup_EG_kg_h']*1000:.1f} g/h"))
    st = pd.DataFrame(rows)
    st.to_csv(RES / f"stream_table_{tag}.csv", index=False)
    # overall balance check (EtOH, water): feed = product + water
    bal = feed - D1 - r2["D"]
    cols = []
    for name, r, n_st, feeds, s_key, cw_key in (
            ("C-101 extractive", r1, d.N1, f"EG {d.NS1}, spirit {d.NF1}", "steam_C101", "cw_C101"),
            ("C-102 recovery", r2, d.N2, f"{d.NF2}", "steam_C102", "cw_C102")):
        Vb = r["V"][-1]
        s, cw = o[s_key], o[cw_key]
        cols.append(dict(column=name, theoretical_stages_incl_cond_reb=n_st, feed_stages=feeds,
                         P_top_kPa=r["P"][0] / 1e3, P_bottom_kPa=r["P"][-1] / 1e3,
                         dP_per_stage_kPa=(d.dP1_kPa if "101" in name else d.dP2_kPa),
                         reflux_ratio=(d.RR1 if "101" in name else d.RR2), boilup_ratio=Vb / r["B"].sum(),
                         distillate_kmol_h=r["D"].sum(), bottoms_kmol_h=r["B"].sum(),
                         T_top_C=r["T"][0] - 273.15, T_bottom_C=r["T"][-1] - 273.15,
                         condenser_kW=r["Qc_kW"], reboiler_kW=r["Qr_kW"], steam=s["level"], steam_kg_h=s["kg_h"],
                         steam_approach_C=s["approach_C"], CW_m3_h=cw["m3_h"], CW_return_C=cw["T_return_C"],
                         CW_hot_end_approach_C=cw["approach_hot_end"]))
    cols.append(dict(column="E-101 solvent cooler", condenser_kW=o["E101_duty_kW"], CW_m3_h=o["cw_E101"]["m3_h"],
                     CW_return_C=o["cw_E101"]["T_return_C"]))
    if d.T_feed_C > 35.0:
        cols.append(dict(column="E-102 lean EG / feed interchanger", reboiler_kW=o["E102_duty_kW"]))
    ct = pd.DataFrame(cols)
    ct.to_csv(RES / f"column_table_{tag}.csv", index=False)
    return o, st, ct, bal


def main():
    base = Design(**json.load(open(RES / "opt_best.json"))["design"])
    hi = Design(**json.load(open(RES / "level3_heat_integration.json"))["integrated_design"])
    out = {}
    for tag, d in (("selected", base), ("heat_integrated", hi)):
        o, st, ct, bal = tables(d, tag)
        out[tag] = dict(overall_EtOH_water_balance_kmol_h=bal[:2].tolist())
        pd.set_option("display.width", 250)
        print(f"== {tag}")
        print(st.drop(columns=["note"]).round(4).to_string(index=False))
        print(ct.round(3).to_string(index=False))
        if tag == "selected":
            r1, r2 = o["_c1"].result, o["_c2"].result
            fig, ax = plt.subplots(1, 2, figsize=(11, 5), sharey=False)
            for a, r, ttl, dd in ((ax[0], r1, "C-101 extractive", d), (ax[1], r2, "C-102 recovery", d)):
                st_no = np.arange(len(r["T"]))
                a.plot(r["x"][:, 0], st_no, "-o", ms=3, label="x ethanol")
                a.plot(r["x"][:, 1], st_no, "-s", ms=3, label="x water")
                a.plot(r["x"][:, 2], st_no, "-^", ms=3, label="x EG")
                a.invert_yaxis()
                a.set(xlabel="liquid mole fraction", ylabel="stage (0 = condenser)", title=ttl)
                a2 = a.twiny()
                a2.plot(r["T"] - 273.15, st_no, "k--", lw=1)
                a2.set_xlabel("T, °C (dashed)")
                a.legend(fontsize=7, loc="lower left")
            ax[0].axhline(d.NS1, color="0.6", lw=0.6)
            ax[0].axhline(d.NF1, color="0.6", lw=0.6)
            ax[1].axhline(d.NF2, color="0.6", lw=0.6)
            fig.tight_layout()
            fig.savefig(FIG / "fig_profiles.png", dpi=170)
    json.dump(out, open(RES / "tables_check.json", "w"), indent=1)


if __name__ == "__main__":
    main()
