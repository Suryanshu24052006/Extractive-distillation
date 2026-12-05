"""Preliminary equipment feasibility for the final and heat-integrated designs (screening level only; mechanical design
is outside the PS scope).

Columns: sieve trays, 0.6 m spacing; flooding velocity from the Souders-Brown relation u_f = C (rho_L - rho_V)^0.5 /
rho_V^0.5 with C = 0.08 m/s (Fair chart, 0.6 m spacing, surface-tension correction (sigma/20)^0.2 with sigma from a
mole-fraction mix of pure-component values) on EVERY stage, design at 80 % of flood, 10 % downcomer area -> diameter.
Vapour density ideal gas; liquid density a mole-fraction-weighted mix of pure liquids. Assumed stage efficiency 0.65
gives the real tray count and height (0.6 m spacing + 4 m for sump/disengagement).
Exchangers: area = Q / (U * LMTD) with typical overall coefficients (assumptions in the output). All values are
screening estimates with stated assumptions, not a design.
Output: results/equipment_check.json
"""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import thermo_models as tm  # noqa: E402
import utilities as ut  # noqa: E402
from flowsheet import Design  # noqa: E402
from robust import robust_simulate  # noqa: E402

RES = ROOT / "results"
RHO_L = np.array([757.0, 960.0, 1080.0])      # kg/m3, ethanol / water / EG near their column temperatures
SIGMA = np.array([18.0, 60.0, 40.0])          # mN/m, idem
C_SB, FLOOD, DC, EFF, SPACING = 0.08, 0.80, 0.10, 0.65, 0.6
U = {"reboiler (condensing LP steam)": 1.0, "condenser (cooling water)": 0.8, "E-102 liquid-liquid": 0.45,
     "E-101 glycol cooler": 0.4}                # kW/m2K, typical values (assumed)
R = 8.314


def column(res, name):
    T, P, x, y, V = res["T"], res["P"], res["x"], res["y"], res["V"]
    MW = tm.MW[:3]
    D_req = []
    for j in range(1, len(T) - 1):              # trays (exclude condenser and reboiler)
        mwv = float(y[j] @ MW)
        rho_v = P[j] * mwv / (R * T[j]) / 1000.0     # P in Pa, MW in kg/kmol -> kg/m3
        rho_l = float(x[j] @ RHO_L)
        sig = float(x[j] @ SIGMA)
        uf = C_SB * (sig / 20) ** 0.2 * np.sqrt((rho_l - rho_v) / rho_v)
        q = V[j] * mwv / 3600 / rho_v           # m3/s (V in kmol/h -> kg/h -> m3/s)
        A = q / (FLOOD * uf) / (1 - DC)
        D_req.append(np.sqrt(4 * A / np.pi))
    n_trays = int(np.ceil((len(T) - 2) / EFF))
    return dict(column=name, theoretical_trays=len(T) - 2, real_trays_at_eff=n_trays, efficiency_assumed=EFF,
                height_m=round(n_trays * SPACING + 4.0, 1), diameter_m=float(max(D_req)),
                controlling_stage=int(np.argmax(D_req)) + 1, diameter_range_m=[float(min(D_req)), float(max(D_req))])


def lmtd(dt1, dt2):
    return (dt1 - dt2) / np.log(dt1 / dt2) if abs(dt1 - dt2) > 1e-6 else dt1


def exchangers(o, d):
    Ts = ut.LP["T_sat_C"]
    out = []
    for k, c in (("C101", o["_c1"].result), ("C102", o["_c2"].result)):
        Qr, Tb = c["Qr_kW"], c["T_bot"] - 273.15
        out.append(dict(item=f"{k} reboiler", Q_kW=Qr, U=U["reboiler (condensing LP steam)"], dT=Ts - Tb,
                        area_m2=Qr / (U["reboiler (condensing LP steam)"] * (Ts - Tb))))
        Qc, Tt = abs(c["Qc_kW"]), c["T"][0] - 273.15
        cw = o["cw_" + k]
        dt = lmtd(Tt - ut.CW["T_in"], Tt - cw["T_return_C"])
        out.append(dict(item=f"{k} condenser", Q_kW=Qc, U=U["condenser (cooling water)"], dT=dt,
                        area_m2=Qc / (U["condenser (cooling water)"] * dt)))
    if o.get("E102_duty_kW"):
        Th_in, Th_out = o["C102"]["T_bot_C"], o["E102_lean_EG_out_C"]
        dt = lmtd(Th_in - d.T_feed_C, Th_out - 35.0)
        out.append(dict(item="E-102 feed/lean-EG", Q_kW=o["E102_duty_kW"], U=U["E-102 liquid-liquid"], dT=dt,
                        area_m2=o["E102_duty_kW"] / (U["E-102 liquid-liquid"] * dt)))
    cw = o["cw_E101"]
    Th_in = o.get("E102_lean_EG_out_C") or o["C102"]["T_bot_C"]
    if o.get("E101_duty_kW", 0) > 1e-6:
        dt = lmtd(Th_in - cw["T_return_C"], d.T_solv_C - ut.CW["T_in"])
        out.append(dict(item="E-101 glycol cooler", Q_kW=o["E101_duty_kW"], U=U["E-101 glycol cooler"], dT=dt,
                        area_m2=o["E101_duty_kW"] / (U["E-101 glycol cooler"] * dt)))
    return out


def main():
    out = dict(assumptions=dict(C_SB_m_s=C_SB, flood_fraction=FLOOD, downcomer_fraction=DC, tray_efficiency=EFF,
                                tray_spacing_m=SPACING, U_kW_m2K=U, rho_L=RHO_L.tolist(), sigma_mN_m=SIGMA.tolist()))
    for name, d in (("final", Design(**json.load(open(RES / "opt_best.json"))["design"])),
                    ("heat_integrated", Design(**json.load(open(RES / "level3_heat_integration.json"))["integrated_design"]))):
        import robust
        robust._LAST.clear(); robust._ANCHOR = None
        o = robust_simulate(d)
        out[name] = dict(columns=[column(o["_c1"].result, "C-101"), column(o["_c2"].result, "C-102")],
                         exchangers=exchangers(o, d))
    json.dump(out, open(RES / "equipment_check.json", "w"), indent=1, default=float)
    for name in ("final", "heat_integrated"):
        for c in out[name]["columns"]:
            print(name, c["column"], round(c["diameter_m"], 2), c["real_trays_at_eff"], c["height_m"])
        for e in out[name]["exchangers"]:
            print(name, e["item"], round(e["Q_kW"]), round(e["dT"], 1), round(e["area_m2"], 1))


if __name__ == "__main__":
    main()
