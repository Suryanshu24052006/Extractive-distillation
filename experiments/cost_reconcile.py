"""Running cost on ONE basis from both models, plus glycol-loss and electricity sensitivities.

For the final and the heat-integrated designs the PS running cost (steam + cooling water + glycol make-up, PS prices,
7,920 h/yr) is computed twice with the SAME utility functions (src/utilities.py) and the same product-volume
conversion (OIML, 15.6 degC): once from the Python model, once from the DWSIM closed-loop duties, temperatures,
product streams and glycol balance. The sieve is costed from the vendor quote at the same product rate.
Sensitivities (added on top of each basis): glycol losses beyond the vaporisation model (0.5, 1, 2, 5 t/yr) and
ED pump + vacuum electricity (outside the PS cost scope; range from cost_bases.json).
Output: results/cost_reconcile.json
"""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import flowsheet  # noqa: E402
import spec_conversion as sc  # noqa: E402
import utilities as ut  # noqa: E402
from flowsheet import Design  # noqa: E402
from robust import robust_simulate  # noqa: E402

RES, DW = ROOT / "results", ROOT / "dwsim"
SIEVE = dict(steam_kg_L=0.60, kWh_L=0.03, ads_lakh_yr=12.0)


def sieve_cost(L_h):
    return SIEVE["steam_kg_L"] * ut.LP["price_per_t"] / 1000 + SIEVE["kWh_L"] * ut.ELEC + SIEVE["ads_lakh_yr"] * 1e5 / (L_h * ut.HOURS)


def python_basis(d):
    import robust
    robust._LAST.clear(); robust._ANCHOR = None
    o = robust_simulate(d)
    c = o["cost"]; L = o["product_L_h"]
    return dict(L_h=L, steam_kg_h=o["steam_C101"]["kg_h"] + o["steam_C102"]["kg_h"], CW_m3_h=c["CW_m3_h"],
                EG_kg_h=o["makeup_EG_kg_h"], steam=c["steam_Rs_h"] / L, cw=c["cw_Rs_h"] / L, eg=c["eg_Rs_h"] / L,
                total=c["Rs_per_L"], T_E101_in_C=float(o.get("E102_lean_EG_out_C") or o["C102"]["T_bot_C"]),
                T_solv_C=d.T_solv_C)


def dwsim_basis(run_dir, py):
    D = json.load(open(run_dir / "dwsim_results_C.json"))
    g = json.load(open(run_dir / "dwsim_results_C_glycol_balance.json"))
    p = D["product"]
    m_e, m_w = p["mass_flow_kg_h"] * p["mass_frac"]["Ethanol"], p["mass_flow_kg_h"] * p["mass_frac"]["Water"]
    L = sc.litres_at_t(m_e, m_w, 15.6)
    # steam level judged by the PS operating rule (10 degC approach); the 2 K design margin (A20) exists to absorb exactly
    # this kind of model-to-model temperature difference, so it is not re-applied to the DWSIM temperatures
    keep, ut.STEAM_MARGIN_K = ut.STEAM_MARGIN_K, 0.0
    try:
        st = [ut.steam_for(D[c]["T_stage_C"][-1], D[c]["Qr_kW"]) for c in ("C101", "C102")]
    finally:
        ut.STEAM_MARGIN_K = keep
    approach = [ut.LP["T_sat_C"] - D[c]["T_stage_C"][-1] for c in ("C101", "C102")]
    cw = [ut.cw_for(abs(D[c]["Qc_kW"]), D[c]["T_stage_C"][1], D[c]["T_stage_C"][0]) for c in ("C101", "C102")]
    cw.append(ut.cw_for(abs(D["E101_kW"]), py["T_E101_in_C"], py["T_solv_C"]))   # E-101 inlet T from the Python loop
    if any(s is None for s in st) or any(c is None for c in cw):
        return dict(note="a utility rule is not met with the DWSIM temperatures", steam_levels=[s and s["level"] for s in st])
    eg_kg_h = g["makeup_g_h"] / 1000
    c_st = sum(s["cost_h"] for s in st); c_cw = sum(c["cost_h"] for c in cw); c_eg = eg_kg_h * flowsheet.EG_PRICE
    return dict(L_h=L, steam_kg_h=sum(s["kg_h"] for s in st), steam_levels=[s["level"] for s in st], LP_approach_C=approach,
                CW_m3_h=sum(c["m3_h"] for c in cw), EG_kg_h=eg_kg_h,
                steam=c_st / L, cw=c_cw / L, eg=c_eg / L, total=(c_st + c_cw + c_eg) / L)


def main():
    cb = json.load(open(RES / "cost_bases.json"))
    designs = {"final": (Design(**json.load(open(RES / "opt_best.json"))["design"]), DW / "run_selected", "selected"),
               "heat_integrated": (Design(**json.load(open(RES / "level3_heat_integration.json"))["integrated_design"]),
                                   DW / "run_heat_integrated", "heat_integrated")}
    out = {}
    for name, (d, run, cbk) in designs.items():
        py = python_basis(d)
        dw = dwsim_basis(run, py) if (run / "dwsim_results_C.json").exists() else None
        sv = sieve_cost(py["L_h"])
        ext = cb[cbk]["extended_basis"]; ext_add = [ext["total_low"] - cb[cbk]["PS_basis"]["total"],
                                                    ext["total_high"] - cb[cbk]["PS_basis"]["total"]]
        sens = {}
        for basis, b in (("python", py), ("dwsim", dw)):
            if not b or "total" not in b:
                continue
            sens[basis] = dict(
                extra_glycol_t_yr={str(t): b["total"] + t * 1000 * flowsheet.EG_PRICE / (b["L_h"] * ut.HOURS) for t in (0.5, 1, 2, 5)},
                plus_electricity=[b["total"] + e for e in ext_add],
                glycol_t_yr_to_reach_sieve=(sv - b["total"]) * b["L_h"] * ut.HOURS / (1000 * flowsheet.EG_PRICE))
        out[name] = dict(python=py, dwsim=dw, sieve_Rs_L=sv, electricity_add_Rs_L=ext_add, sensitivities=sens,
                         dwsim_minus_python_Rs_L=(dw["total"] - py["total"]) if dw and "total" in dw else None)
    out["basis"] = dict(hours_per_yr=ut.HOURS, LP_Rs_t=ut.LP["price_per_t"], CW_Rs_m3=ut.CW["price_per_m3"],
                        EG_Rs_kg=flowsheet.EG_PRICE, elec_Rs_kWh=ut.ELEC, product_volume="OIML R22 at 15.6 degC",
                        scope="PS running cost = steam + cooling water + glycol; electricity is a supplementary sensitivity")
    json.dump(out, open(RES / "cost_reconcile.json", "w"), indent=1, default=float)
    for k in ("final", "heat_integrated"):
        o = out[k]
        print(k, "python", round(o["python"]["total"], 4), "dwsim", o["dwsim"] and round(o["dwsim"].get("total", float("nan")), 4),
              "sieve", round(o["sieve_Rs_L"], 4))


if __name__ == "__main__":
    main()
