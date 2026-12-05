"""Validate candidate property packages on the actual extractive system:
EtOH-EG binary and the EtOH-water-EG ternary (Kamihama et al. 2012, 101.3 kPa).

The decisive design quantity is the solvent-free ethanol/water relative volatility
alpha_EW = (y_E/x_E)/(y_W/x_W) in the presence of EG, so it is compared point by point.
Ternary points are pure predictions from binary parameters (none fitted to ternary data).
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(HERE))
import thermo_models as tm                                   # noqa: E402
from experimental_data import ETOH_EG, P_KPA, TERNARY        # noqa: E402

P = P_KPA * 1e3
RES, FIG = ROOT / "results", ROOT / "figures"
EGW = json.load(open(RES / "eg_water_fit.json"))
EGW_PAIR = (EGW["params"][0], EGW["params"][1], EGW["alpha"])     # (EG, water)


def fit_etoh_eg(alpha=0.3):
    def model(p):
        return tm.make_nrtl({(0, 1): (p[0], p[1], alpha)}, n=2)

    def resid(p):
        s = tm.System(model(p), comps=(0, 2))
        r = []
        for x, T, y in ETOH_EG:
            t, yy = s.bubble_T(np.array([x, 1 - x]), P, T)
            r += [(t - T) / 0.3, (yy[0] - y) / 0.003]
        return np.array(r)
    sol = least_squares(resid, [500.0, 0.0], bounds=([-3000, -3000], [5000, 5000]))
    J = sol.jac
    s2 = (sol.fun @ sol.fun) / (len(sol.fun) - 2)
    fit_etoh_eg.cov = (np.linalg.pinv(J.T @ J) * s2).tolist()
    return (float(sol.x[0]), float(sol.x[1]), alpha)


def candidate_models(etoh_eg_fit):
    return {
        "NRTL-1 (rejected): DWSIM EtOH/W, DWSIM EtOH/EG, fitted EG/W": tm.make_nrtl(
            {(0, 1): tm.DWSIM_NRTL[(0, 1)], (0, 2): tm.DWSIM_NRTL[(0, 2)], (2, 1): EGW_PAIR}),
        "NRTL-0 (rejected): DWSIM defaults, EG/W empty": tm.make_nrtl(
            {(0, 1): tm.DWSIM_NRTL[(0, 1)], (0, 2): tm.DWSIM_NRTL[(0, 2)]}),
        "NRTL-2 (SELECTED): DWSIM EtOH/W, fitted EtOH/EG, fitted EG/W": tm.make_nrtl(
            {(0, 1): tm.DWSIM_NRTL[(0, 1)], (0, 2): etoh_eg_fit, (2, 1): EGW_PAIR}),
        "UNIQUAC: DWSIM defaults (EG/W pair empty)": tm.make_uniquac(
            {(0, 1): tm.DWSIM_UNIQUAC[(0, 1)], (0, 2): tm.DWSIM_UNIQUAC[(0, 2)]}),
        "UNIFAC (original)": tm.UNIFACModel((0, 1, 2)),
        "Ideal": tm.Ideal(3),
    }


def evaluate(models):
    rows, pts = [], []
    xe, Te, ye = ETOH_EG.T
    for name, m in models.items():
        s = tm.System(m)
        # binary EtOH-EG
        bT, by = [], []
        for x, T in zip(xe, Te):
            t, y = s.bubble_T(np.array([x, 0.0, 1 - x]) + np.array([0, 1e-12, 0]), P, T)
            bT.append(t)
            by.append(y[0])
        bT, by = np.array(bT), np.array(by)
        # ternary
        tT, ty, aE, aC = [], [], [], []
        for T, x1, xw, yw, y1 in TERNARY:
            x = np.array([x1, xw, 1 - x1 - xw])
            t, y = s.bubble_T(x, P, T)
            tT.append(t)
            ty.append(y[0])
            a_exp = (y1 / x1) / (yw / xw)
            a_calc = (y[0] / x1) / (y[1] / xw)
            aE.append(a_exp)
            aC.append(a_calc)
            pts.append(dict(model=name, T_exp=T, x_EtOH=x1, x_water=xw, x_EG=1 - x1 - xw,
                            T_calc=t, y_EtOH_exp=y1, y_EtOH_calc=y[0], alpha_exp=a_exp, alpha_calc=a_calc))
        tT, ty, aE, aC = map(np.array, (tT, ty, aE, aC))
        rows.append(dict(model=name,
                         EtOH_EG_AAD_T_K=float(np.abs(bT - Te).mean()), EtOH_EG_AAD_y=float(np.abs(by - ye).mean()),
                         tern_AAD_T_K=float(np.abs(tT - TERNARY[:, 0]).mean()),
                         tern_AAD_yEtOH=float(np.abs(ty - TERNARY[:, 4]).mean()),
                         tern_bias_T_K=float((tT - TERNARY[:, 0]).mean()),
                         alpha_AARD_pct=float(100 * np.abs(aC / aE - 1).mean()),
                         alpha_bias_pct=float(100 * (aC / aE - 1).mean())))
    return pd.DataFrame(rows), pd.DataFrame(pts)


def main():
    fit = fit_etoh_eg()
    models = candidate_models(fit)
    summ, pts = evaluate(models)
    summ.to_csv(RES / "ternary_validation_summary.csv", index=False)
    pts.to_csv(RES / "ternary_validation_points.csv", index=False)
    json.dump(dict(etoh_eg_nrtl_regressed=fit, covariance_A12_A21=fit_etoh_eg.cov,
                   note="(EtOH, EG) A12, A21 cal/mol, alpha"),
              open(RES / "etoh_eg_fit.json", "w"), indent=1)
    pd.set_option("display.width", 250)
    print(summ.round(3).to_string(index=False))
    print("EtOH/EG regressed:", fit)

    fig, ax = plt.subplots(1, 2, figsize=(11, 4.4))
    show = ["NRTL-2 (SELECTED): DWSIM EtOH/W, fitted EtOH/EG, fitted EG/W", "NRTL-0 (rejected): DWSIM defaults, EG/W empty", "UNIQUAC: DWSIM defaults (EG/W pair empty)",
            "UNIFAC (original)", "Ideal"]
    mk = dict(zip(show, ["o", "D", "s", "^", "x"]))
    for name in show:
        d = pts[pts.model == name]
        ax[0].plot(d.alpha_exp, d.alpha_calc, mk[name], mfc="none", label=name, ms=5)
        ax[1].plot(d.T_exp - 273.15, d.T_calc - 273.15, mk[name], mfc="none", ms=5)
    lim = [0.5, max(pts.alpha_exp.max(), pts.alpha_calc.max()) * 1.05]
    ax[0].plot(lim, lim, "k-", lw=0.8)
    ax[0].plot(lim, [l * 1.1 for l in lim], "k:", lw=0.6)
    ax[0].plot(lim, [l * 0.9 for l in lim], "k:", lw=0.6)
    ax[0].set(xlabel="α(EtOH/water), experiment", ylabel="α(EtOH/water), model",
              title="Ternary EtOH–water–EG, 101.3 kPa (33 pts)")
    ax[0].legend(fontsize=7)
    tl = [79, 101]
    ax[1].plot(tl, tl, "k-", lw=0.8)
    ax[1].set(xlabel="T exp / °C", ylabel="T model / °C", title="Bubble temperature")
    fig.tight_layout()
    fig.savefig(FIG / "fig_ternary_validation.png", dpi=170)


if __name__ == "__main__":
    main()
