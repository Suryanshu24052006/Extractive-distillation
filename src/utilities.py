"""Site utilities (PS p.5) and the rules for using them.

Steam: saturated; latent heat from IAPWS-IF97. Condensate assumed to leave as saturated
liquid (no subcooling credit). 1 kg/cm2 = 0.981 bar (PS p.7); atmosphere = 1.01325 bar.
Cooling water: 32 degC supply, return <= 42 degC, Cp 4.18 kJ/kg K, density 995 kg/m3.
Minimum approach: 10 degC against steam, 5 degC against cooling water.
"""
from __future__ import annotations

from dataclasses import dataclass

from iapws import IAPWS97

KGCM2_TO_BAR = 0.981
P_ATM_BAR = 1.01325
DAYS = 330
HOURS = DAYS * 24


def _sat(p_gauge_kgcm2):
    P_bar = p_gauge_kgcm2 * KGCM2_TO_BAR + P_ATM_BAR
    v, l = IAPWS97(P=P_bar / 10, x=1), IAPWS97(P=P_bar / 10, x=0)
    return dict(P_bar_abs=P_bar, T_sat_C=v.T - 273.15, latent_kJ_kg=v.h - l.h)


LP = dict(name="LP", price_per_t=1600.0, **_sat(3.5))
MP = dict(name="MP", price_per_t=2200.0, **_sat(10.0))
CW = dict(T_in=32.0, T_out_max=42.0, cp=4.18, rho=995.0, price_per_m3=4.0)
ELEC = 8.0
DT_STEAM = 10.0
DT_CW = 5.0
# Design margin on the steam approach (assumption P1-A20): the PS minimum is 10 degC; the design is
# required to keep 2 K in hand so property-model error cannot push the reboiler off LP steam.
# Set P1_STEAM_MARGIN_K=0 to reproduce the PS-minimum design.
import os as _os
STEAM_MARGIN_K = float(_os.environ.get("P1_STEAM_MARGIN_K", "2.0"))


def steam_for(T_process_max_C: float, duty_kW: float):
    """Cheapest steam level that respects the 10 degC approach plus the design margin.
    Returns dict or None if infeasible."""
    for s in (LP, MP):
        if s["T_sat_C"] - T_process_max_C >= DT_STEAM + STEAM_MARGIN_K - 1e-9:
            kg_h = duty_kW * 3600 / s["latent_kJ_kg"]
            return dict(level=s["name"], kg_h=kg_h, cost_h=kg_h / 1000 * s["price_per_t"],
                        approach_C=s["T_sat_C"] - T_process_max_C)
    return None


def cw_for(duty_kW: float, T_hot_in_C: float, T_hot_out_C: float):
    """Counter-current CW exchanger. For a condenser T_hot_in = T_hot_out = condensing T.
    Return temperature chosen as high as allowed (<= 42, and T_hot_in - T_out >= 5).
    Returns None if the cold-end approach (T_hot_out - 32 >= 5) cannot be met."""
    if T_hot_out_C - CW["T_in"] < DT_CW - 1e-9:
        return None
    T_out = min(CW["T_out_max"], T_hot_in_C - DT_CW)
    dT = T_out - CW["T_in"]
    if dT <= 0.5:
        return None
    m3_h = duty_kW * 3600 / (CW["cp"] * dT) / CW["rho"]
    return dict(m3_h=m3_h, T_return_C=T_out, cost_h=m3_h * CW["price_per_m3"],
                approach_hot_end=T_hot_in_C - T_out, approach_cold_end=T_hot_out_C - CW["T_in"])
