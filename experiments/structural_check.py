"""Structural model-error check: how much does the EtOH/water azeotrope miss matter for the design?

The selected NRTL uses DWSIM's EtOH/water pair, which places the 1-atm azeotrope at x = 0.868 (measured 0.895).
Here the EtOH/water pair is re-regressed to the Kamihama et al. (2012) binary T-x-y data (alpha kept at DWSIM's
0.2937), and the alternative model is judged on (1) the binary azeotrope, (2) the 33 ternary points, and
(3) the SELECTED design re-simulated with equipment and set-points fixed, under the PS operating rules
(99.5 % v/v, 10 degC steam approach). If the spec is lost, the reflux needed to recover it is found.
Output: results/structural_check.json
"""
import json
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, least_squares

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "validation"))
import thermo_models as tm  # noqa: E402
import flowsheet  # noqa: E402
import robust  # noqa: E402
import utilities  # noqa: E402
from experimental_data import ETOH_WATER, TERNARY  # noqa: E402
from flowsheet import Design  # noqa: E402

P = 101325.0
ALPHA = tm.DWSIM_NRTL[(0, 1)][2]


def binary(pair):
    return tm.System(tm.make_nrtl({(0, 1): pair}, n=2), comps=(0, 1))


def azeotrope(pair):
    s = binary(pair)
    f = lambda x: s.bubble_T(np.array([x, 1 - x]), P, 351.0)[1][0] - x
    xs = np.linspace(0.70, 0.99, 59)
    v = [f(x) for x in xs]
    for a, b, fa, fb in zip(xs, xs[1:], v, v[1:]):
        if fa * fb < 0:
            xa = brentq(f, a, b)
            return float(xa), float(s.bubble_T(np.array([xa, 1 - xa]), P, 351.0)[0] - 273.15)
    return None, None


def fit_pair(force_az=False):
    x, T, y = ETOH_WATER.T
    def resid(p):
        s = binary((p[0], p[1], ALPHA))
        r = []
        for xi, Ti, yi in zip(x, T, y):
            t, yy = s.bubble_T(np.array([xi, 1 - xi]), P, Ti)
            r += [(t - Ti) / 0.3, (yy[0] - yi) / 0.005]
        if force_az:   # make the measured azeotrope (x = 0.8946, 351.26 K) an azeotrope of the model
            t, yy = s.bubble_T(np.array([0.8946, 0.1054]), P, 351.26)
            r += [(yy[0] - 0.8946) / 1e-4, (t - 351.26) / 0.05]
        return np.array(r)
    p0 = list(tm.DWSIM_NRTL[(0, 1)][:2])
    sol = least_squares(resid, p0)
    return (float(sol.x[0]), float(sol.x[1]), ALPHA), float(np.sqrt(np.mean(sol.fun ** 2)))


def ternary_aad(etoh_water_pair):
    a12, a21 = flowsheet.EG_FIT["params"][:2]
    m = tm.make_nrtl({(0, 1): etoh_water_pair, (0, 2): tuple(flowsheet.ETOH_EG_FIT), (2, 1): (a12, a21, flowsheet.EG_FIT["alpha"])})
    s = tm.System(m)
    d = []
    for row in TERNARY:
        T, xe, xw = row[0], row[1], row[2]          # columns: T/K, x_EtOH, x_water, y_water, y_EtOH
        t, _ = s.bubble_T(np.array([xe, xw, 1 - xe - xw]), P, T)
        d.append(abs(t - T))
    return float(np.mean(d))


def run_design(pair):
    keep_pair, keep_m = tm.DWSIM_NRTL[(0, 1)], utilities.STEAM_MARGIN_K
    tm.DWSIM_NRTL[(0, 1)] = pair
    utilities.STEAM_MARGIN_K = 0.0
    keep_slip, flowsheet.EG_SLIP_MAX_KG_H = flowsheet.EG_SLIP_MAX_KG_H, float("inf")   # A22 is a design rule, not a PS rule
    robust._LAST.clear(); robust._ANCHOR = None
    d = replace(Design(**json.load(open(ROOT / "results" / "opt_best.json"))["design"]), vv_margin=0.0)
    o = robust.robust_simulate(d)
    out = dict(vv=float(o["product_vv"]), EG_ppm=float(o["product_EG_ppm"]), feasible=bool(o["feasible"]),
               T1_bot_C=float(o["C101"]["T_bot_C"]), approach_C101_C=float(147.5 - o["C101"]["T_bot_C"]),
               C101_Qr_kW=float(o["C101"]["Qr_kW"]), RR1=d.RR1, EG_D2_g_h=1000 * float(o["EG_loss_D2_kg_h"]))
    if not o["feasible"]:
        for rr in np.arange(d.RR1, d.RR1 + 1.0, 0.01):
            robust._LAST.clear(); robust._ANCHOR = None
            u = robust.robust_simulate(replace(d, RR1=float(rr)))
            if u.get("ok") and u["feasible"]:
                out["recovery_RR1"] = float(rr); out["recovery_vv"] = float(u["product_vv"])
                out["recovery_Qr_kW"] = float(u["C101"]["Qr_kW"]); break
    tm.DWSIM_NRTL[(0, 1)] = keep_pair; utilities.STEAM_MARGIN_K = keep_m; flowsheet.EG_SLIP_MAX_KG_H = keep_slip
    robust._LAST.clear(); robust._ANCHOR = None
    return out


def main():
    base = tm.DWSIM_NRTL[(0, 1)]
    fit, rms = fit_pair()
    fit_az, rms_az = fit_pair(force_az=True)
    res = dict(
        selected_pair=dict(params=list(base), azeotrope=azeotrope(base), ternary_AAD_T_K=ternary_aad(base),
                           design=run_design(base)),
        refit_pair=dict(params=list(fit), fit_rms_scaled=rms, azeotrope=azeotrope(fit),
                        ternary_AAD_T_K=ternary_aad(fit), design=run_design(fit)),
        azeotrope_matched_pair=dict(params=list(fit_az), fit_rms_scaled=rms_az, azeotrope=azeotrope(fit_az),
                                    ternary_AAD_T_K=ternary_aad(fit_az), design=run_design(fit_az)),
        measured_azeotrope_x=0.8946,
        note="Same equipment and set-points; PS operating rules. Shows the design effect of the azeotrope bias.")
    json.dump(res, open(ROOT / "results" / "structural_check.json", "w"), indent=1)
    for k in ("selected_pair", "refit_pair", "azeotrope_matched_pair"):
        r = res[k]
        print(k, "az x=%s T=%s" % r["azeotrope"], "| ternary AAD %.2f K" % r["ternary_AAD_T_K"], "|", r["design"])


if __name__ == "__main__":
    main()
