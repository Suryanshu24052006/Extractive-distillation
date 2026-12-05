"""P1 economics on two bases, glycol-loss sensitivity, model-uncertainty band and the flip number (Q6, Q7).

(a) PS basis (p.6): steam + cooling water + EG make-up; pumps/vacuum neglected.
(b) Extended basis: (a) + an ENGINEERING ESTIMATE of electricity for ED pumps and vacuum systems,
    because the sieve quote is charged 0.03 kWh/L. Estimate method (assumptions in the output):
      pumps: hydraulic power Q*dP / 0.6 for lean-EG recycle, C-101 bottoms transfer, product + reflux;
      vacuum: air in-leakage W[lb/h] = k V^0.66 (V in ft3; k = 0.194 above 90 torr, 0.146 for 21-90 torr;
      Ryans & Croll 1981 as quoted in vacuum-system design guides), compressed isothermally to 1 atm,
      liquid-ring efficiency 0.3; 'high' case = 7.5 kW installed per vacuum system (typical small
      liquid-ring motor) - a deliberately pessimistic bracket.
(c) EG losses: the model's vapour losses are a lower bound; extra losses (degradation, entrainment, leaks)
    swept 0-10 t/yr.
(d) Thermodynamic-model uncertainty: the regressed EtOH/EG pair perturbed by +/-2 sigma along its main
    uncertainty direction (A12-A21 correlation -0.996), the design re-optimised each time.
"""
import json
import sys
from dataclasses import asdict, replace
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "optimization")]
import flowsheet                                     # noqa: E402
import utilities as ut                               # noqa: E402
from flowsheet import Design                         # noqa: E402
from robust import robust_simulate                   # noqa: E402

RES = ROOT / "results"
SIEVE = dict(steam_kg_L=0.60, kWh_L=0.03, ads_lakh=12.0)


def sieve_cost(L_h, steam_kg_L=0.60):
    return steam_kg_L * ut.LP["price_per_t"] / 1000 + SIEVE["kWh_L"] * ut.ELEC + SIEVE["ads_lakh"] * 1e5 / (L_h * ut.HOURS)


def column_volume_m3(Vkmol_h, MWv, T_K, P_Pa, n_stages, spacing_m, F_factor=2.0):
    rho = P_Pa * MWv / (8.314 * T_K) / 1000          # kg/m3
    u = F_factor / np.sqrt(rho)
    Q = Vkmol_h * MWv / 3600 / rho
    D = np.sqrt(4 * Q / u / np.pi) * 1.1
    H = (n_stages - 2) * spacing_m + 4.0
    return np.pi * D ** 2 / 4 * H + 3.0, D, H        # + 3 m3 condenser / drum


def leak_kg_h(V_m3, P_kPa):
    torr = P_kPa * 7.50062
    k = 0.194 if torr > 90 else (0.146 if torr > 21 else 0.098)
    return k * (V_m3 * 35.3147) ** 0.66 * 0.4536


def vacuum_kW(leak, P_kPa, T_K=313.15, eta=0.3):
    n = leak / 28.96 / 3600                           # kmol/s air
    return n * 8314 * T_K * np.log(101.325 / P_kPa) / eta / 1000


def extended(o, d):
    r1, r2 = o["_c1"].result, o["_c2"].result
    rho_eg, rho_et = 1110.0, 790.0
    pumps = {
        "lean EG recycle (C-102 -> C-101)": (o["C102"]["B"][2] * 62.07 / rho_eg, (d.P1_top_kPa + 50 - r2["P"][-1] / 1e3) * 1e3 + 25 * rho_eg * 9.81),
        "C-101 bottoms transfer": (r1["B"].sum() * 55 / rho_eg, 15 * rho_eg * 9.81),
        "C-101 reflux + product": ((r1["L_reflux"] + r1["D"].sum()) * 46 / rho_et, (101.325 - d.P1_top_kPa) * 1e3 + 25 * rho_et * 9.81),
        "C-102 reflux + water": ((r2["L_reflux"] + r2["D"].sum()) * 18.2 / 1000, (101.325 - d.P2_top_kPa) * 1e3 + 25 * 1000 * 9.81),
    }
    pump_kW = {k: q / 3600 * dp / 0.6 / 1000 for k, (q, dp) in pumps.items()}
    V1, D1, H1 = column_volume_m3(r1["V"][1], 46.07, r1["T"][1], r1["P"][1], d.N1, 0.6)
    V2, D2, H2 = column_volume_m3(r2["V"][1], 18.02, r2["T"][1], r2["P"][1], d.N2, 0.5)
    l1, l2 = leak_kg_h(V1, d.P1_top_kPa), leak_kg_h(V2, d.P2_top_kPa)
    vac_low = vacuum_kW(l1, d.P1_top_kPa) + vacuum_kW(l2, d.P2_top_kPa)
    vac_high = 2 * 7.5
    L = o["product_L_h"]
    tot_low, tot_high = sum(pump_kW.values()) + vac_low, sum(pump_kW.values()) + vac_high
    return dict(pump_kW=pump_kW, column_estimates=dict(C101_D_m=D1, C101_H_m=H1, C102_D_m=D2, C102_H_m=H2),
                air_leak_kg_h=dict(C101=l1, C102=l2), vacuum_kW_low=vac_low, vacuum_kW_high=vac_high,
                total_kW=[tot_low, tot_high], kWh_per_L=[tot_low / L, tot_high / L],
                Rs_per_L=[tot_low / L * ut.ELEC, tot_high / L * ut.ELEC])


def flip_sieve_steam(ed_Rs_L, L_h):
    # sieve steam kg/L at which sieve cost == ED cost
    return (ed_Rs_L - SIEVE["kWh_L"] * ut.ELEC - SIEVE["ads_lakh"] * 1e5 / (L_h * ut.HOURS)) / (ut.LP["price_per_t"] / 1000)


def model_band(d_hi):
    from optimize import local_opt
    base = list(flowsheet.ETOH_EG_FIT)
    cov = np.array(json.load(open(RES / "etoh_eg_fit.json"))["covariance_A12_A21"])
    w, v = np.linalg.eigh(cov)
    direction = v[:, -1] * np.sqrt(w[-1])               # 1 sigma along the main axis
    out = []
    for k in (-2.0, 2.0):
        flowsheet.ETOH_EG_FIT[:2] = [base[0] + k * direction[0], base[1] + k * direction[1]]
        import robust
        robust._LAST.clear()
        robust._ANCHOR = None
        log = []
        dk, f = local_opt(d_hi, log, maxfev=120)
        o = robust_simulate(dk)
        out.append(dict(sigma_shift=k, A12=flowsheet.ETOH_EG_FIT[0], A21=flowsheet.ETOH_EG_FIT[1],
                        feasible=bool(o.get("feasible")), Rs_per_L=(o.get("cost") or {}).get("Rs_per_L"),
                        RR1=dk.RR1, S=dk.S))
    flowsheet.ETOH_EG_FIT[:2] = base[:2]
    import robust
    robust._LAST.clear()
    robust._ANCHOR = None
    return out


def main():
    d_base = Design(**json.load(open(RES / "opt_best.json"))["design"])
    d_hi = Design(**json.load(open(RES / "level3_heat_integration.json"))["integrated_design"])
    out = {}
    for tag, d in (("selected", d_base), ("heat_integrated", d_hi)):
        o = robust_simulate(d)
        c = o["cost"]
        L = o["product_L_h"]
        ext = extended(o, d)
        sv = sieve_cost(L)
        eg_sweep = [dict(extra_EG_t_yr=t, ED_Rs_L=c["Rs_per_L"] + t * 1000 * flowsheet.EG_PRICE / (L * ut.HOURS))
                    for t in (0, 0.5, 1, 2, 5, 10)]
        out[tag] = dict(
            PS_basis=dict(steam=c["steam_Rs_h"] / L, cw=c["cw_Rs_h"] / L, eg=c["eg_Rs_h"] / L, total=c["Rs_per_L"]),
            extended_basis=dict(total_low=c["Rs_per_L"] + ext["Rs_per_L"][0], total_high=c["Rs_per_L"] + ext["Rs_per_L"][1]),
            extended_detail=ext, sieve_Rs_L=sv, gap_PS_basis=c["Rs_per_L"] - sv,
            gap_extended=[c["Rs_per_L"] + ext["Rs_per_L"][0] - sv, c["Rs_per_L"] + ext["Rs_per_L"][1] - sv],
            flip_sieve_steam_kg_L=flip_sieve_steam(c["Rs_per_L"], L),
            flip_sieve_steam_kg_L_extended=[flip_sieve_steam(c["Rs_per_L"] + e, L) for e in ext["Rs_per_L"]],
            EG_loss_sweep=eg_sweep, product_L_h=L, annual_lakh_ED=c["annual_Rs_lakh"],
            annual_lakh_sieve=sv * L * ut.HOURS / 1e5)
    out["model_uncertainty_heat_integrated"] = model_band(d_hi)
    costs = [x["Rs_per_L"] for x in out["model_uncertainty_heat_integrated"] if x["Rs_per_L"]]
    hi = out["heat_integrated"]
    out["verdict"] = dict(
        ED_heat_integrated_Rs_L=hi["PS_basis"]["total"], sieve_Rs_L=hi["sieve_Rs_L"], gap=hi["gap_PS_basis"],
        gap_pct=100 * hi["gap_PS_basis"] / hi["sieve_Rs_L"],
        ED_range_from_model_uncertainty=[min(costs + [hi["PS_basis"]["total"]]), max(costs + [hi["PS_basis"]["total"]])],
        flip_number="sieve steam consumption, kg LP per litre", flip_value=hi["flip_sieve_steam_kg_L"])
    json.dump(out, open(RES / "cost_bases.json", "w"), indent=1, default=float)
    print(json.dumps({k: out[k] for k in ("verdict", "model_uncertainty_heat_integrated")}, indent=1, default=float))
    for tag in ("selected", "heat_integrated"):
        o = out[tag]
        print(tag, "PS", round(o["PS_basis"]["total"], 4), "ext", [round(v, 4) for v in (o["extended_basis"]["total_low"], o["extended_basis"]["total_high"])],
              "sieve", round(o["sieve_Rs_L"], 4), "flip steam", round(o["flip_sieve_steam_kg_L"], 4),
              "pumps kW", round(sum(o["extended_detail"]["pump_kW"].values()), 2), "vac kW", round(o["extended_detail"]["vacuum_kW_low"], 2),
              o["extended_detail"]["column_estimates"])


if __name__ == "__main__":
    main()
