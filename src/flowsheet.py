"""Full EG extractive-distillation loop (independent Python model of the DWSIM flowsheet).

C-101 extractive column  : rectified spirit + recycled EG -> fuel ethanol (top), water + EG (bottom)
C-102 recovery column    : C-101 bottoms -> water (top), lean EG (bottom)
E-101 solvent cooler     : C-102 bottoms -> solvent temperature (cooling water)
Make-up                  : pure EG at 35 degC, equal to EG lost in the two distillates
Recycle                  : solved by successive substitution on the solvent stream (tear stream).

Component order: 0 ethanol, 1 water, 2 ethylene glycol.  Flows kmol/h, T in K, P in Pa.
"""
from __future__ import annotations

import json
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np

import spec_conversion as sc
import thermo_models as tm
import utilities as ut
from column import Column, ColumnSpec, Feed

ROOT = Path(__file__).resolve().parents[1]
EG_FIT = json.load(open(ROOT / "results" / "eg_water_fit.json"))
ETOH_EG_FIT = json.load(open(ROOT / "results" / "etoh_eg_fit.json"))["etoh_eg_nrtl_regressed"]

FEED = sc.volumetric_flow_to_molar(2650.0, 94.6, 15.6)
F_ETOH, F_WATER = FEED["etoh_kmol_h"], FEED["water_kmol_h"]
X_PRODUCT_MIN = sc.convert(99.5)["mole_frac"]          # ethanol mole fraction, EtOH-water basis
EG_PPM_MAX = 50.0
RECOVERY_MIN = 0.995
# P1-A22: glycol slip into the C-102 water distillate kept <= 1 g/h (design rule; keeps the slip on the flat part of
# its curve, where a ~1-2 % error in EG volatility cannot multiply it - see experiments/glycol_slip_check.py)
EG_SLIP_MAX_KG_H = float(__import__('os').environ.get('P1_EG_SLIP_MAX_G_H', '1.0')) / 1000
T_GLYCOL_MAX = 150.0
EG_PRICE = 60.0


def default_model(kind="NRTL"):
    a12, a21 = EG_FIT["params"][:2]
    eg_w = (a12, a21, EG_FIT["alpha"])          # i = EG(2), j = water(1)
    if kind == "NRTL":   # selected package: DWSIM EtOH/water + EtOH/EG and EG/water regressed (Kamihama 2012)
        return tm.make_nrtl({(0, 1): tm.DWSIM_NRTL[(0, 1)], (0, 2): tuple(ETOH_EG_FIT), (2, 1): eg_w})
    if kind == "NRTL_DWSIM_default":   # DWSIM databank as shipped: EtOH/EG DECHEMA, EG/water pair empty
        return tm.make_nrtl({(0, 1): tm.DWSIM_NRTL[(0, 1)], (0, 2): tm.DWSIM_NRTL[(0, 2)]})
    if kind == "UNIQUAC_DWSIM_default":
        return tm.make_uniquac({(0, 1): tm.DWSIM_UNIQUAC[(0, 1)], (0, 2): tm.DWSIM_UNIQUAC[(0, 2)]})
    if kind == "UNIFAC":
        return tm.UNIFACModel((0, 1, 2))
    if kind == "Ideal":
        return tm.Ideal(3)
    raise ValueError(kind)


@dataclass
class Design:
    # C-101
    N1: int = 30                 # total stages incl. condenser (0) and reboiler (N1-1)
    NS1: int = 4                 # solvent feed stage
    NF1: int = 18                # rectified-spirit feed stage
    P1_top_kPa: float = 101.325
    RR1: float = 0.5
    S: float = 40.0              # EG in solvent feed, kmol/h
    T_solv_C: float = 80.0
    etoh_rec_D1: float = 0.999   # fraction of feed ethanol taken overhead in C-101 (spec)
    # C-102
    N2: int = 12
    NF2: int = 6
    P2_top_kPa: float = 20.0
    RR2: float = 0.5
    xw_recycle: float = 0.01     # water mole fraction in lean EG (spec)
    # pressure drop per theoretical stage (below the condenser)
    dP1_kPa: float = 0.7         # trays
    dP2_kPa: float = 0.1         # structured packing under vacuum
    model: str = "NRTL"
    # heat integration (Level 3): lean EG preheats the rectified-spirit feed in E-102
    T_feed_C: float = 35.0       # rectified-spirit temperature entering C-101 (35 = no preheat)
    vv_margin: float = 0.1       # design margin on product strength, % v/v


def solve_column(spec, x_top, x_bot, z0=None):
    c = Column(spec)
    if z0 is not None and z0.size == c.N * (2 * c.C + 1):
        c.solve(z0=z0)
        if c.converged:
            return c
    c.solve(z0=c.initial_guess(np.asarray(x_top, float), np.asarray(x_bot, float)))
    return c


RECYCLE_TOL = 1e-7     # kmol/h, max change of any component in the solvent tear stream


def simulate(d: Design, warm: dict | None = None, max_recycle_iter=40, verbose=False):
    model = default_model(d.model)
    warm = warm or {}
    feed = Feed(stage=d.NF1, flows=np.array([F_ETOH, F_WATER, 0.0]), T=d.T_feed_C + 273.15)
    xw = d.xw_recycle
    solv = np.array([0.0, d.S * xw / (1 - xw), d.S])
    c1 = c2 = None
    hist = []
    for it in range(max_recycle_iter):
        sf = Feed(stage=d.NS1, flows=solv.copy(), T=d.T_solv_C + 273.15)
        sp1 = ColumnSpec(n_stages=d.N1, P_top=d.P1_top_kPa * 1e3, dP_stage=d.dP1_kPa * 1e3, RR=d.RR1,
                         feeds=[feed, sf], distillate_comp=(0, F_ETOH * d.etoh_rec_D1), model=model)
        xb_guess = np.array([1e-5, F_WATER + solv[1], solv[2]])
        c1 = solve_column(sp1, [0.985, 0.015, 1e-5], xb_guess, (c1.z if c1 is not None and c1.converged
                                                               else warm.get("c1")))
        if not c1.converged:
            return dict(ok=False, reason="C-101 did not converge", design=asdict(d))
        r1 = c1.result
        B1 = r1["B"]
        feed2 = Feed(stage=d.NF2, flows=B1.copy(), T=r1["T_bot"])
        # distillate spec: everything except the water left in the lean EG and the EG
        w_left = B1[2] * xw / (1 - xw)
        D2 = B1[0] + B1[1] - w_left
        sp2 = ColumnSpec(n_stages=d.N2, P_top=d.P2_top_kPa * 1e3, dP_stage=d.dP2_kPa * 1e3, RR=d.RR2,
                         feeds=[feed2], distillate=D2, model=model)
        c2 = solve_column(sp2, [1e-3, 0.999, 1e-5], [1e-7, xw, 1 - xw],
                          (c2.z if c2 is not None and c2.converged else warm.get("c2")))
        if not c2.converged:
            return dict(ok=False, reason="C-102 did not converge", design=asdict(d))
        r2 = c2.result
        B2 = r2["B"]
        eg_loss = r1["D"][2] + r2["D"][2]
        new = B2.copy()
        new[2] += eg_loss                       # make-up EG (pure) restores the EG inventory
        err = np.abs(new - solv).max()
        hist.append(err)
        if verbose:
            print(f"recycle it {it}: max change {err:.2e} kmol/h")
        solv = new
        if err < RECYCLE_TOL:
            break
    return evaluate(d, c1, c2, solv, eg_loss, hist)


def evaluate(d, c1, c2, solv, eg_loss, hist):
    r1, r2 = c1.result, c2.result
    MWv = tm.MW[:3]
    D1 = r1["D"]
    m_D1 = D1 * MWv                                             # kg/h
    x_etoh_free = D1[0] / (D1[0] + D1[1])
    eg_ppm = m_D1[2] / m_D1.sum() * 1e6
    L_prod = sc.litres_at_t(m_D1[0], m_D1[1], 15.6)            # L/h at 15.6 degC
    vv_prod = sc.vv_from_mass(m_D1[0] / (m_D1[0] + m_D1[1]))
    recovery = D1[0] / F_ETOH
    # cooler E-101: lean EG from C-102 bottoms to solvent temperature
    B2 = r2["B"]
    Th = r2["T_bot"]
    Tc = d.T_solv_C + 273.15
    hl = lambda T, n: float(n @ (tm.h_ig_vec(np.array([T]), (0, 1, 2))[0] - tm.dhvap_vec(np.array([T]), (0, 1, 2))[0]))
    q_hi = 0.0
    T_after_hi = Th
    hi_ok = True
    if d.T_feed_C > 35.0 + 1e-9:            # E-102: lean EG (hot) -> rectified spirit (cold), counter-current
        fd = np.array([F_ETOH, F_WATER, 0.0])
        q_hi = (hl(d.T_feed_C + 273.15, fd) - hl(308.15, fd)) / 3.6e6
        # lean-EG outlet temperature from its enthalpy balance
        from scipy.optimize import brentq
        target = hl(Th, B2) - q_hi * 3.6e6
        try:
            T_after_hi = brentq(lambda T: hl(T, B2) - target, 250.0, Th)
        except ValueError:
            T_after_hi, hi_ok = 250.0, False
        # 10 degC minimum approach at both ends (process-process, assumed same as steam rule)
        hi_ok &= (Th - (d.T_feed_C + 273.15) >= 10 - 1e-9) and (T_after_hi - 308.15 >= 10 - 1e-9)
        hi_ok &= T_after_hi >= Tc - 1e-9          # cannot cool below the solvent temperature
    q_cool = (hl(T_after_hi, B2) - hl(Tc, B2)) / 3.6e6
    # utilities
    s1 = ut.steam_for(r1["T_bot"] - 273.15, r1["Qr_kW"])
    s2 = ut.steam_for(r2["T_bot"] - 273.15, r2["Qr_kW"])
    cw1 = ut.cw_for(r1["Qc_kW"], r1["T"][1] - 273.15, r1["T"][0] - 273.15)
    cw2 = ut.cw_for(r2["Qc_kW"], r2["T"][1] - 273.15, r2["T"][0] - 273.15)
    cw3 = ut.cw_for(q_cool, T_after_hi - 273.15, d.T_solv_C) if q_cool > 1e-6 else dict(
        m3_h=0.0, T_return_C=None, cost_h=0.0, approach_hot_end=None, approach_cold_end=None)
    makeup_kg_h = eg_loss * tm.MW[2]
    # constraints
    T_glycol_streams = {"C-101 bottoms": r1["T_bot"] - 273.15, "C-102 bottoms / E-101 inlet": Th - 273.15,
                        "C-101 hottest stage": float(r1["T"].max() - 273.15),
                        "C-102 hottest stage": float(r2["T"].max() - 273.15)}
    cons = {
        "purity_mole_EtOH_free": x_etoh_free - X_PRODUCT_MIN,
        "purity_vv": vv_prod - 99.5 - d.vv_margin,
        "heat_integration": 0.0 if hi_ok else -1.0,
        "EG_ppm_mass": EG_PPM_MAX - eg_ppm,
        "recovery": recovery - RECOVERY_MIN,
        "glycol_slip_D2": EG_SLIP_MAX_KG_H - float(r2["D"][2] * tm.MW[2]),
        "glycol_T_max_C": T_GLYCOL_MAX - max(T_glycol_streams.values()),
        "steam_C101": 0.0 if s1 else -1.0, "steam_C102": 0.0 if s2 else -1.0,
        "cw_C101": 0.0 if cw1 else -1.0, "cw_C102": 0.0 if cw2 else -1.0, "cw_E101": 0.0 if cw3 else -1.0,
    }
    # a solution is accepted only if the recycle tear actually met its tolerance: running out of iterations
    # is reported as non-convergence, never as a feasible design
    recycle_converged = bool(hist) and hist[-1] < RECYCLE_TOL
    feasible = (all(v >= -1e-12 for v in cons.values()) and c1.converged and c2.converged and recycle_converged)
    out = dict(ok=True, feasible=feasible, recycle_converged=recycle_converged, design=asdict(d), constraints=cons,
               recycle_iterations=len(hist), recycle_final_change=hist[-1] if hist else None,
               product_L_h=L_prod, product_vv=vv_prod, product_x_etoh_free=x_etoh_free,
               product_EG_ppm=eg_ppm, recovery=recovery, product_kg_h=float(m_D1.sum()),
               T_glycol_streams=T_glycol_streams, makeup_EG_kg_h=makeup_kg_h,
               EG_loss_D1_kg_h=float(m_D1[2]), EG_loss_D2_kg_h=float(r2["D"][2] * tm.MW[2]),
               ethanol_loss_D2_kg_h=float(r2["D"][0] * tm.MW[0]),
               C101=summ(r1), C102=summ(r2), E101_duty_kW=q_cool, E102_duty_kW=q_hi,
               E102_lean_EG_out_C=T_after_hi - 273.15,
               steam_C101=s1, steam_C102=s2, cw_C101=cw1, cw_C102=cw2, cw_E101=cw3,
               solvent_feed=solv.tolist())
    out["cost"] = costs(out) if feasible or (s1 and s2 and cw1 and cw2 and cw3) else None
    out["_c1"], out["_c2"] = c1, c2
    return out


def summ(r):
    return dict(T_top_C=r["T_top"] - 273.15, T_bot_C=r["T_bot"] - 273.15, P_top_kPa=r["P"][0] / 1e3,
                P_bot_kPa=r["P"][-1] / 1e3, Qc_kW=r["Qc_kW"], Qr_kW=r["Qr_kW"], D=r["D"].tolist(),
                B=r["B"].tolist(), reflux_kmol_h=r["L_reflux"], energy_balance_error_kW=r["energy_balance_error_kW"],
                mass_balance_error=np.abs(r["mass_balance_error"]).max(), residual=r["residual"],
                iterations=r["iterations"])


def costs(o):
    L = o["product_L_h"]
    steam = {}
    for k in ("steam_C101", "steam_C102"):
        s = o[k]
        steam[s["level"]] = steam.get(s["level"], 0.0) + s["kg_h"]
    cw = sum(o[k]["m3_h"] for k in ("cw_C101", "cw_C102", "cw_E101"))
    c_steam = o["steam_C101"]["cost_h"] + o["steam_C102"]["cost_h"]
    c_cw = cw * ut.CW["price_per_m3"]
    c_eg = o["makeup_EG_kg_h"] * EG_PRICE
    total_h = c_steam + c_cw + c_eg
    return dict(LP_kg_per_L=steam.get("LP", 0.0) / L, MP_kg_per_L=steam.get("MP", 0.0) / L,
                CW_m3_per_L=cw / L, CW_m3_h=cw, EG_makeup_kg_per_L=o["makeup_EG_kg_h"] / L,
                EG_makeup_t_per_yr=o["makeup_EG_kg_h"] * ut.HOURS / 1000,
                steam_Rs_h=c_steam, cw_Rs_h=c_cw, eg_Rs_h=c_eg, total_Rs_h=total_h,
                Rs_per_L=total_h / L, annual_Rs_lakh=total_h * ut.HOURS / 1e5,
                product_ML_per_yr=L * ut.HOURS / 1e6)


def sieve_cost(L_h):
    steam = 0.60 * ut.LP["price_per_t"] / 1000
    elec = 0.03 * ut.ELEC
    ads = 12e5 / (L_h * ut.HOURS)
    return dict(steam_Rs_L=steam, elec_Rs_L=elec, adsorbent_Rs_L=ads, Rs_per_L=steam + elec + ads,
                annual_Rs_lakh=(steam + elec + ads) * L_h * ut.HOURS / 1e5)


def public(o):
    return {k: v for k, v in o.items() if not k.startswith("_")}


def export_for_dwsim(o: dict, path):
    """Write the design + converged Python-model values that build_dwsim_flowsheet.py needs."""
    d = o["design"]
    r1, r2 = o["_c1"].result, o["_c2"].result
    a12, a21 = EG_FIT["params"][:2]
    pairs = [
        dict(i="Ethanol", j="Water", A_ij=tm.DWSIM_NRTL[(0, 1)][0], A_ji=tm.DWSIM_NRTL[(0, 1)][1],
             alpha=tm.DWSIM_NRTL[(0, 1)][2], source="DWSIM databank (DECHEMA)"),
        dict(i="Ethanol", j="Ethylene glycol", A_ij=ETOH_EG_FIT[0], A_ji=ETOH_EG_FIT[1], alpha=ETOH_EG_FIT[2],
             source="regressed to Kamihama et al. 2012 EtOH/EG binary"),
        dict(i="Ethylene glycol", j="Water", A_ij=a12, A_ji=a21, alpha=EG_FIT["alpha"],
             source="regressed to Kamihama et al. 2012 EG/water binary"),
    ]
    out = dict(
        nrtl_pairs=pairs,
        feed_kmol_h=[F_ETOH, F_WATER, 0.0],
        C101=dict(n_stages=d["N1"], solvent_stage=d["NS1"], feed_stage=d["NF1"], reflux_ratio=d["RR1"],
                  bottoms_kmol_h=float(r1["B"].sum()), P_top_kPa=d["P1_top_kPa"], dP_stage_kPa=d["dP1_kPa"]),
        C102=dict(n_stages=d["N2"], feed_stage=d["NF2"], reflux_ratio=d["RR2"],
                  bottoms_kmol_h=float(r2["B"].sum()), P_top_kPa=d["P2_top_kPa"], dP_stage_kPa=d["dP2_kPa"]),
        loop=dict(T_solvent_C=d["T_solv_C"], T_feed_C=d.get("T_feed_C", 35.0),
                  solvent_kmol_h=list(map(float, o["solvent_feed"])),
                  makeup_kmol_h=o["makeup_EG_kg_h"] / tm.MW[2]),
        python_model_reference=dict(
            product_mole_frac=list(map(float, r1["xD"])), product_vv=o["product_vv"], EG_ppm=o["product_EG_ppm"],
            C101_Qc_kW=r1["Qc_kW"], C101_Qr_kW=r1["Qr_kW"], C101_T_top_C=r1["T_top"] - 273.15,
            C101_T_bot_C=r1["T_bot"] - 273.15, C102_Qc_kW=r2["Qc_kW"], C102_Qr_kW=r2["Qr_kW"],
            C102_T_top_C=r2["T_top"] - 273.15, C102_T_bot_C=r2["T_bot"] - 273.15,
            C101_T_profile_C=(r1["T"] - 273.15).tolist(), C102_T_profile_C=(r2["T"] - 273.15).tolist()),
        stage_numbering="DWSIM convention: 0 = condenser, n_stages-1 = reboiler (same as the Python model)",
    )
    json.dump(out, open(path, "w"), indent=1)
    return out
