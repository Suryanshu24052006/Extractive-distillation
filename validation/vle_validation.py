"""P1 Level 1 / Q2: property-model tournament against published VLE data at 101.3 kPa.

Outputs (results/ and figures/):
  vle_binary_EtOH_water.csv      per-point deviations for each model
  azeotrope_table.csv             model vs experiment azeotrope
  eg_water_fit.json               NRTL parameters regressed for EG/water (missing from DWSIM databank)
  fig_vle_etoh_water.png, fig_vle_eg_water.png, fig_psat_check.png
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import brentq, least_squares

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(HERE))

import thermo_models as tm                       # noqa: E402
from experimental_data import (ETOH_WATER, EG_WATER, P_KPA, PSAT_EG, PSAT_ETOH,  # noqa: E402
                               PSAT_WATER, U_T_K)

RES = ROOT / "results"
FIG = ROOT / "figures"
RES.mkdir(exist_ok=True)
FIG.mkdir(exist_ok=True)
P = P_KPA * 1e3


def binary_models_etoh_water():
    return {
        "NRTL (DWSIM DECHEMA)": tm.make_nrtl({(0, 1): tm.DWSIM_NRTL[(0, 1)]}, n=2),
        "UNIQUAC (DWSIM DECHEMA)": tm.make_uniquac({(0, 1): tm.DWSIM_UNIQUAC[(0, 1)]}, n=2, comps=(0, 1)),
        "UNIFAC (original)": tm.UNIFACModel((0, 1)),
        "Ideal (Raoult)": tm.Ideal(2),
    }


def txy(system, xs, T0=355.0):
    T, Y = [], []
    for x in xs:
        t, y = system.bubble_T(np.array([x, 1 - x]), P, T0)
        T.append(t)
        Y.append(y[0])
        T0 = t
    return np.array(T), np.array(Y)


def azeotrope(system):
    f = lambda x: system.bubble_T(np.array([x, 1 - x]), P, 351.0)[1][0] - x
    a, b = 0.5, 0.9999
    if f(a) * f(b) > 0:
        return None
    xa = brentq(f, a, b, xtol=1e-8)
    T = system.bubble_T(np.array([xa, 1 - xa]), P, 351.0)[0]
    return xa, T


def experimental_azeotrope():
    x, T, y = ETOH_WATER.T
    d = y - x
    i = np.where((d[:-1] > 0) & (d[1:] <= 0))[0][0]
    xa = x[i] + (x[i + 1] - x[i]) * d[i] / (d[i] - d[i + 1])   # linear crossing of y - x
    # uncertainty: shift y by +/- 0.02 (stated expanded unc.) and repeat crossing
    rng = []
    for s in (-0.019, 0.019):
        dd = d + s
        j = np.where((dd[:-1] > 0) & (dd[1:] <= 0))[0]
        if len(j):
            j = j[0]
            rng.append(x[j] + (x[j + 1] - x[j]) * dd[j] / (dd[j] - dd[j + 1]))
    Tmin = T.min()
    return dict(x_az=xa, x_az_range=rng, T_min_K=Tmin)


def fit_eg_water(alpha=0.3, free_alpha=False):
    xw, T, yw = EG_WATER.T
    comps = (2, 1)          # EG, water ordering for this binary

    def model(p):
        a12, a21 = p[0], p[1]
        al = p[2] if free_alpha else alpha
        return tm.make_nrtl({(0, 1): (a12, a21, al)}, n=2)

    def resid(p):
        sysm = tm.System(model(p), comps=comps)
        r = []
        for xi, Ti, yi in zip(xw, T, yw):
            t, y = sysm.bubble_T(np.array([1 - xi, xi]), P, Ti)
            r += [(t - Ti) / 0.3, (y[1] - yi) / 0.005]
        return np.array(r)

    p0 = [0.0, 0.0] + ([0.3] if free_alpha else [])
    lb = [-3000, -3000] + ([0.1] if free_alpha else [])
    ub = [5000, 5000] + ([0.6] if free_alpha else [])
    sol = least_squares(resid, p0, bounds=(lb, ub))
    J = sol.jac
    dof = len(sol.fun) - len(sol.x)
    s2 = (sol.fun ** 2).sum() / dof
    cov = np.linalg.pinv(J.T @ J) * s2
    sysm = tm.System(model(sol.x), comps=comps)
    Tc, yc = [], []
    for xi, Ti in zip(xw, T):
        t, y = sysm.bubble_T(np.array([1 - xi, xi]), P, Ti)
        Tc.append(t)
        yc.append(y[1])
    Tc, yc = np.array(Tc), np.array(yc)
    return dict(params=sol.x.tolist(), stderr=np.sqrt(np.diag(cov)).tolist(),
                covariance_A12_A21=cov[:2, :2].tolist(),
                alpha=(sol.x[2] if free_alpha else alpha),
                AAD_T_K=float(np.abs(Tc - T).mean()), max_dT_K=float(np.abs(Tc - T).max()),
                AAD_y=float(np.abs(yc - yw).mean()), ordering="i=EG, j=water; A_ij, A_ji in cal/mol",
                note="tau_ij = A_ij/(R T); in DWSIM enter as Ethylene glycol/Water pair")


def eg_water_curves(fit):
    a12, a21 = fit["params"][:2]
    models = {
        "NRTL, EG/water regressed (this work)": tm.make_nrtl({(0, 1): (a12, a21, fit["alpha"])}, n=2),
        "NRTL, DWSIM default (pair missing => ideal)": tm.make_nrtl({}, n=2),
        "UNIFAC (original)": tm.UNIFACModel((2, 1)),
    }
    out = {}
    xs = np.linspace(0.005, 0.995, 120)
    for name, m in models.items():
        sysm = tm.System(m, comps=(2, 1))
        T, Y = [], []
        T0 = 470
        for xw in xs:
            t, y = sysm.bubble_T(np.array([1 - xw, xw]), P, T0)
            T.append(t)
            Y.append(y[1])
            T0 = t
        Tm, Ym = [], []
        for xw, Te in EG_WATER[:, :2]:
            t, y = sysm.bubble_T(np.array([1 - xw, xw]), P, Te)
            Tm.append(t)
            Ym.append(y[1])
        out[name] = dict(x=xs, T=np.array(T), y=np.array(Y),
                         AAD_T=float(np.abs(np.array(Tm) - EG_WATER[:, 1]).mean()),
                         AAD_y=float(np.abs(np.array(Ym) - EG_WATER[:, 2]).mean()))
    return out


def psat_check():
    rows = []
    for name, i, data in (("ethanol", 0, PSAT_ETOH), ("water", 1, PSAT_WATER), ("EG", 2, PSAT_EG)):
        calc = tm.psat(data[:, 0], i) / 1e3
        dev = 100 * (calc - data[:, 1]) / data[:, 1]
        rows.append(dict(component=name, n=len(data), AAD_pct=float(np.abs(dev).mean()),
                         max_abs_pct=float(np.abs(dev).max())))
    return pd.DataFrame(rows)


def main():
    exp_az = experimental_azeotrope()
    xe, Te, ye = ETOH_WATER.T
    models = binary_models_etoh_water()
    xs = np.linspace(0.001, 0.999, 300)
    rows, az_rows, curves = [], [], {}
    for name, m in models.items():
        s = tm.System(m, comps=(0, 1))
        Tc, yc = txy(s, xe)
        rows.append(pd.DataFrame(dict(model=name, x_exp=xe, T_exp=Te, y_exp=ye, T_calc=Tc,
                                      y_calc=yc, dT=Tc - Te, dy=yc - ye)))
        az = azeotrope(s)
        az_rows.append(dict(model=name,
                            x_az=(az[0] if az else np.nan), T_az_K=(az[1] if az else np.nan),
                            T_az_C=(az[1] - 273.15 if az else np.nan),
                            dx_vs_exp=(az[0] - exp_az["x_az"] if az else np.nan),
                            dT_vs_exp_K=(az[1] - exp_az["T_min_K"] if az else np.nan),
                            AAD_T_K=float(np.abs(Tc - Te).mean()), max_dT_K=float(np.abs(Tc - Te).max()),
                            AAD_y=float(np.abs(yc - ye).mean()),
                            gamma_inf_EtOH=float(m.gammas(351.3, [1e-9, 1])[0]),
                            gamma_inf_water=float(m.gammas(351.3, [1, 1e-9])[1])))
        curves[name] = txy(s, xs)
    az_rows.insert(0, dict(model="Experiment (Kamihama et al. 2012)", x_az=exp_az["x_az"],
                           T_az_K=exp_az["T_min_K"], T_az_C=exp_az["T_min_K"] - 273.15))
    pts = pd.concat(rows)
    pts.to_csv(RES / "vle_binary_EtOH_water.csv", index=False)
    aztab = pd.DataFrame(az_rows)
    aztab.to_csv(RES / "azeotrope_table.csv", index=False)

    # -- figure: ethanol-water
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
    sty = {"NRTL (DWSIM DECHEMA)": "-", "UNIQUAC (DWSIM DECHEMA)": "--", "UNIFAC (original)": "-.",
           "Ideal (Raoult)": ":"}
    for name, (T, Y) in curves.items():
        ax[0].plot(xs, T - 273.15, sty[name], color="C0", lw=1.2)
        ax[0].plot(Y, T - 273.15, sty[name], color="C3", lw=1.2)
        ax[1].plot(xs, Y, sty[name], lw=1.4, label=name)
        ax[2].plot(xs, Y - xs, sty[name], lw=1.4, label=name)
    ax[0].plot(xe, Te - 273.15, "o", mfc="none", color="C0", label="x (exp.)")
    ax[0].plot(ye, Te - 273.15, "s", mfc="none", color="C3", label="y (exp.)")
    ax[0].set(xlabel="mole fraction ethanol", ylabel="T / °C", title="T–x–y, 101.3 kPa")
    ax[0].legend(fontsize=8)
    ax[1].plot(xe, ye, "ko", mfc="none", label="Kamihama et al. 2012")
    ax[1].plot([0, 1], [0, 1], color="0.6", lw=0.8)
    ax[1].set(xlabel="x ethanol", ylabel="y ethanol", title="y–x")
    ax[1].legend(fontsize=7)
    ax[2].errorbar(xe, ye - xe, yerr=0.02, fmt="ko", mfc="none", ms=4, lw=0.6, label="exp. ±U(y)")
    ax[2].axhline(0, color="0.5", lw=0.8)
    ax[2].set(xlim=(0.7, 1.0), ylim=(-0.04, 0.08), xlabel="x ethanol", ylabel="y − x",
              title="azeotrope region (y − x = 0)")
    fig.tight_layout()
    fig.savefig(FIG / "fig_vle_etoh_water.png", dpi=170)
    plt.close(fig)

    # -- EG / water
    fit = fit_eg_water()
    fit_free = fit_eg_water(free_alpha=True)
    curves_eg = eg_water_curves(fit)
    fit["comparison"] = {k: dict(AAD_T_K=v["AAD_T"], AAD_y=v["AAD_y"]) for k, v in curves_eg.items()}
    fit["free_alpha_fit"] = {k: fit_free[k] for k in ("params", "stderr", "alpha", "AAD_T_K", "AAD_y")}
    json.dump(fit, open(RES / "eg_water_fit.json", "w"), indent=1)
    fig, ax = plt.subplots(1, 2, figsize=(10, 4.4))
    for (name, c), ls in zip(curves_eg.items(), ["-", ":", "-."]):
        ax[0].plot(c["x"], c["T"] - 273.15, ls, color="C0", lw=1.2)
        ax[0].plot(c["y"], c["T"] - 273.15, ls, color="C3", lw=1.2)
        ax[1].plot(c["x"], c["y"], ls, lw=1.4, label=f"{name}  (AAD T {c['AAD_T']:.2f} K)")
    ax[0].plot(EG_WATER[:, 0], EG_WATER[:, 1] - 273.15, "o", mfc="none", color="C0")
    ax[0].plot(EG_WATER[:, 2], EG_WATER[:, 1] - 273.15, "s", mfc="none", color="C3")
    ax[0].axhline(150, color="k", lw=0.8, ls="--")
    ax[0].text(0.02, 151, "150 °C glycol limit", fontsize=8)
    ax[0].set(xlabel="mole fraction water", ylabel="T / °C", title="EG–water, 101.3 kPa")
    ax[1].plot(EG_WATER[:, 0], EG_WATER[:, 2], "ko", mfc="none", label="Kamihama et al. 2012")
    ax[1].set(xlabel="x water", ylabel="y water", title="y–x")
    ax[1].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(FIG / "fig_vle_eg_water.png", dpi=170)
    plt.close(fig)

    ps = psat_check()
    ps.to_csv(RES / "psat_check.csv", index=False)
    pd.set_option("display.width", 200)
    print(aztab.round(4).to_string(index=False))
    print("exp. azeotrope x range from ±U(y):", exp_az["x_az_range"])
    print(json.dumps({k: v for k, v in fit.items()}, indent=1))
    print(ps.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
