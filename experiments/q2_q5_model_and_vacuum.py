"""Q2 (what happens with an ideal model) and Q5 (why not vacuum distillation without glycol).

Q2: the same flowsheet (fixed design) is simulated with four property models.
Q5: azeotrope composition and temperature of ethanol-water as a function of pressure (NRTL,
    DWSIM DECHEMA parameters), compared with the cooling-water limit for the condenser.
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import spec_conversion as sc                  # noqa: E402
import thermo_models as tm                     # noqa: E402
import utilities as ut                         # noqa: E402
from flowsheet import Design, public, simulate  # noqa: E402

RES, FIG = ROOT / "results", ROOT / "figures"


def azeotrope_vs_pressure(kind="NRTL"):
    m = {"NRTL": lambda: tm.make_nrtl({(0, 1): tm.DWSIM_NRTL[(0, 1)]}, n=2),
         "UNIQUAC": lambda: tm.make_uniquac({(0, 1): tm.DWSIM_UNIQUAC[(0, 1)]}, n=2, comps=(0, 1)),
         "UNIFAC": lambda: tm.UNIFACModel((0, 1))}[kind]()
    s = tm.System(m, comps=(0, 1))
    rows = []
    for PkPa in np.geomspace(2, 101.325, 60):
        P = PkPa * 1e3
        f = lambda x: s.bubble_T(np.array([x, 1 - x]), P, 330)[1][0] - x
        if f(0.99999) < 0:
            xa = brentq(f, 0.5, 0.99999, xtol=1e-9)
            Ta = s.bubble_T(np.array([xa, 1 - xa]), P, 330)[0]
        else:
            xa, Ta = np.nan, s.bubble_T(np.array([0.99999, 1e-5]), P, 330)[0]
        rows.append(dict(P_kPa=PkPa, x_az=xa, T_az_C=Ta - 273.15,
                         wt_az=(sc.mass_from_mole(xa) if np.isfinite(xa) else np.nan)))
    return rows


def main():
    out = {}
    # ---------------- Q2: model swap on a fixed design
    # model swap on the OPTIMISED, feasible design (results/opt_best.json)
    d = Design(**json.load(open(RES / "opt_best.json"))["design"])
    q2 = {}
    for k in ("NRTL", "NRTL_DWSIM_default", "UNIQUAC_DWSIM_default", "UNIFAC", "Ideal"):
        d.model = k
        o = simulate(d)
        if not o["ok"]:
            q2[k] = dict(ok=False, reason=o["reason"])
            continue
        q2[k] = dict(product_x_etoh_free=o["product_x_etoh_free"], product_vv=o["product_vv"],
                     EG_ppm=o["product_EG_ppm"], C101_Qr_kW=o["C101"]["Qr_kW"],
                     C101_T_bot_C=o["C101"]["T_bot_C"], C102_T_bot_C=o["C102"]["T_bot_C"])
    out["Q2_model_swap_fixed_design"] = q2
    # what each model says if the glycol is removed: C-101 alone, same stages/pressure/reflux, no solvent
    import numpy as np
    from column import Column, ColumnSpec, Feed
    from flowsheet import F_ETOH, F_WATER, default_model
    q2b = {}
    for k in ("NRTL", "Ideal"):
        sp = ColumnSpec(n_stages=d.N1, P_top=d.P1_top_kPa * 1e3, dP_stage=d.dP1_kPa * 1e3, RR=d.RR1,
                        feeds=[Feed(stage=d.NF1, flows=np.array([F_ETOH, F_WATER, 1e-6]), T=308.15)],
                        distillate_comp=(0, F_ETOH * d.etoh_rec_D1), model=default_model(k))
        c = Column(sp)
        x_top = np.array([0.999, 0.001, 1e-9]) if k == "Ideal" else np.array([0.9, 0.1, 1e-9])
        x_bot = np.array([0.1, 0.9, 1e-7]) if k == "Ideal" else np.array([0.02, 0.98, 1e-7])
        c.solve(z0=c.initial_guess(x_top, x_bot))
        if c.converged:
            r = c.result
            xs = r["xD"][0] / (r["xD"][0] + r["xD"][1])
            ms = r["D"][0] * 46.07 / (r["D"][0] * 46.07 + r["D"][1] * 18.015)
            q2b[k] = dict(product_x_etoh_free=float(xs), product_vv=float(sc.vv_from_mass(ms)),
                          Qr_kW=r["Qr_kW"])
        else:
            q2b[k] = dict(ok=False)
    # and the ideal model's minimum reflux for the same separation without glycol is low: it sees alpha ~2.25
    out["Q2_same_columns_without_glycol"] = q2b
    # ideal binary: what an ideal model says about ordinary distillation of the feed
    s_id = tm.System(tm.Ideal(2), comps=(0, 1))
    a_rel = []
    for x in (0.815, 0.894, 0.98):
        T, y = s_id.bubble_T(np.array([x, 1 - x]), 101325, 350)
        a_rel.append(dict(x=x, T_C=T - 273.15, alpha_EtOH_water=(y[0] / x) / (y[1] / (1 - x))))
    out["Q2_ideal_binary_relative_volatility"] = a_rel
    s_nr = tm.System(tm.make_nrtl({(0, 1): tm.DWSIM_NRTL[(0, 1)]}, n=2), comps=(0, 1))
    out["Q2_nrtl_binary_relative_volatility"] = []
    for x in (0.815, 0.894, 0.98):
        T, y = s_nr.bubble_T(np.array([x, 1 - x]), 101325, 350)
        out["Q2_nrtl_binary_relative_volatility"].append(
            dict(x=x, T_C=T - 273.15, alpha_EtOH_water=(y[0] / x) / (y[1] / (1 - x))))

    # ---------------- Q5: vacuum
    x_need = sc.convert(99.5)["mole_frac"]
    T_cond_min = ut.CW["T_in"] + ut.DT_CW            # 37 degC even with a vanishing CW temperature rise
    allrows = {}
    out["Q5_summary"] = dict(product_mole_frac_needed=x_need, min_condensing_T_with_CW_C=T_cond_min,
                             psat_EtOH_at_37C_kPa=float(tm.psat(310.15, 0) / 1e3),
                             psat_EtOH_at_47C_kPa=float(tm.psat(320.15, 0) / 1e3),
                             literature_vanishing_P_kPa=9.33,
                             EtOH_boiling_T_at_9_33kPa_C=float(brentq(lambda T: tm.psat(T, 0) - 9330.0, 250, 350) - 273.15),
                             note="no model reproduces the literature vanishing pressure; constant-parameter NRTL/UNIQUAC "
                                  "under-predict the shift -> at sub-atmospheric C-101/C-102 the real separation is easier "
                                  "than modelled (design conservative)")
    for kind in ("NRTL", "UNIQUAC", "UNIFAC"):
        rows = azeotrope_vs_pressure(kind)
        allrows[kind] = rows
        ok = [r for r in rows if not np.isfinite(r["x_az"]) or r["x_az"] >= x_need]
        P_need = max(r["P_kPa"] for r in ok) if ok else None
        T_at = [r["T_az_C"] for r in rows if r["P_kPa"] == P_need][0] if ok else None
        van = [r["P_kPa"] for r in rows if not np.isfinite(r["x_az"])]
        out["Q5_summary"][kind] = dict(highest_P_where_x_az_ge_spec_kPa=P_need, condensing_T_C=T_at,
                                       azeotrope_vanishes_below_kPa=(max(van) if van else None))
    out["Q5_azeotrope_vs_P"] = allrows
    json.dump(out, open(RES / "q2_q5.json", "w"), indent=1, default=float)

    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    for kind, rows in allrows.items():
        P = np.array([r["P_kPa"] for r in rows])
        xa = np.array([r["x_az"] for r in rows])
        Ta = np.array([r["T_az_C"] for r in rows])
        ax[0].semilogx(P, xa, "o-", ms=2.5, label=kind + (" (DWSIM DECHEMA, T-independent)" if kind != "UNIFAC" else ""))
    ax[1].semilogx(P, Ta, "-", color="C3", label="EtOH-rich top temperature")
    # literature (PreFEED Corp. technical note 1001E, 2009, citing a distillation text): 89.4 mol % at
    # 1 atm, 78.15 degC; azeotrope disappears at about 70 mmHg (9.33 kPa)
    ax[0].plot([101.325], [0.894], "k*", ms=10, label="literature, 1 atm")
    ax[0].plot([9.33], [1.0], "kv", ms=8, label="literature: vanishes ≈ 9.3 kPa")
    ax[0].legend(fontsize=7)
    ax[0].axhline(x_need, color="k", ls="--", lw=0.8)
    ax[0].text(4.2, x_need + 0.002, "product spec 99.5 % v/v", fontsize=8)
    ax[0].set(xlabel="pressure / kPa", ylabel="azeotrope x(ethanol)", title="Azeotrope vs pressure (NRTL)")
    ax[1].axhline(T_cond_min, color="C0", ls="--", lw=0.8)
    ax[1].text(4.2, T_cond_min + 1, "lowest CW-condensable T (32 + 5 °C)", fontsize=8)
    ax[1].axhline(47, color="C0", ls=":", lw=0.8)
    ax[1].text(4.2, 48, "with full 10 °C CW rise (42 + 5 °C)", fontsize=8)
    ax[1].set(xlabel="pressure / kPa", ylabel="azeotrope / top T, °C", title="Condensing temperature")
    fig.tight_layout()
    fig.savefig(FIG / "fig_q5_vacuum.png", dpi=170)
    print(json.dumps({k: v for k, v in out.items() if k != "Q5_azeotrope_vs_P"}, indent=1, default=float))



if __name__ == "__main__":
    main()
