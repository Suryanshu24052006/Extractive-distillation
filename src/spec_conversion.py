"""Convert % v/v ethanol (at a reference temperature) to mass and mole fractions.

Method: OIML R 22 (1975) International Alcoholometric Tables density formula
rho(p, t) for ethanol-water mixtures, p = ethanol mass fraction, t in degC,
valid -20..40 degC. Coefficients as tabulated (Wagenbreth & Blanke / OIML model) in
IMEKO XVIII World Congress 2006, paper TC8-011 (Table 1).

Definition used for strength (PS p.7 'Terms'): % v/v at T = volume of pure ethanol
contained in the mixture, both measured at T, per 100 volumes of mixture:
    phi = p * rho_mix(p, T) / rho_EtOH(T)
which accounts for the volume contraction on mixing (non-ideal mixing volume).
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import brentq

A = [9.982012300e2, -1.929769495e2, 3.891238958e2, -1.668103923e3, 1.352215441e4,
     -8.829278388e4, 3.062874042e5, -6.138381234e5, 7.470172998e5, -5.478461354e5,
     2.234460334e5, -3.903285426e4]
B = [-2.0618513e-1, -5.2682542e-3, 3.6130013e-5, -3.8957702e-7, 7.1693540e-9, -9.9739231e-11]
C = [
    [1.693443461530087e-1, -1.046914743455169e1, 7.196353469546523e1, -7.047478054272792e2,
     3.924090430035045e3, -1.210164659068747e4, 2.248646550400788e4, -2.605562982188164e4,
     1.852373922069467e4, -7.420201433430137e3, 1.285617841998974e3],
    [-1.193013005057010e-2, 2.517399633803461e-1, -2.170575700536993e0, 1.353034988843029e1,
     -5.029988758547014e1, 1.096355666577570e2, -1.422753946421155e2, 1.080435942856230e2,
     -4.414153236817392e1, 7.442971530188783e0],
    [-6.802995733503803e-4, 1.876837790289664e-2, -2.002561813734156e-1, 1.022992966719220e0,
     -2.895696483903638e0, 4.810060584300675e0, -4.672147440794683e0, 2.458043105903461e0,
     -5.411227621436812e-1],
    [4.075376675622027e-6, -8.763058573471110e-6, 6.515031360099368e-6, -1.515784836987210e-6],
    [-2.788074354782409e-8, 1.345612883493354e-8],
]

MW_ETOH = 46.06844   # kg/kmol (same values as DWSIM/ChemSep database)
MW_WATER = 18.01528


def rho_oiml(p: float, t: float) -> float:
    """Density of ethanol-water mixture, kg/m3. p = mass fraction ethanol, t = degC."""
    dt = t - 20.0
    rho = A[0] + sum(A[k] * p ** k for k in range(1, 12))
    rho += sum(B[k - 1] * dt ** k for k in range(1, 7))
    for i, row in enumerate(C, start=1):
        rho += sum(c * p ** k for k, c in enumerate(row, start=1)) * dt ** i
    return rho


def vv_from_mass(p: float, t: float = 15.6) -> float:
    """% v/v at t from ethanol mass fraction p."""
    return 100.0 * p * rho_oiml(p, t) / rho_oiml(1.0, t)


def mass_from_vv(vv: float, t: float = 15.6) -> float:
    """Ethanol mass fraction from % v/v at t (inverse of vv_from_mass)."""
    return brentq(lambda p: vv_from_mass(p, t) - vv, 0.0, 1.0, xtol=1e-14)


def mole_from_mass(p: float) -> float:
    n_e, n_w = p / MW_ETOH, (1 - p) / MW_WATER
    return n_e / (n_e + n_w)


def mass_from_mole(x: float) -> float:
    m_e, m_w = x * MW_ETOH, (1 - x) * MW_WATER
    return m_e / (m_e + m_w)


def convert(vv: float, t: float = 15.6) -> dict:
    p = mass_from_vv(vv, t)
    return dict(vv=vv, t_ref_C=t, mass_frac=p, mole_frac=mole_from_mass(p),
                rho_mix=rho_oiml(p, t), rho_etoh=rho_oiml(1.0, t))


def volumetric_flow_to_molar(Lph: float, vv: float, t: float = 15.6) -> dict:
    """Litres/h of mixture measured at t -> kg/h and kmol/h of each component."""
    c = convert(vv, t)
    m = Lph / 1000.0 * c["rho_mix"]          # kg/h
    me, mw = m * c["mass_frac"], m * (1 - c["mass_frac"])
    return dict(mass_kg_h=m, etoh_kg_h=me, water_kg_h=mw,
                etoh_kmol_h=me / MW_ETOH, water_kmol_h=mw / MW_WATER,
                total_kmol_h=me / MW_ETOH + mw / MW_WATER, **c)


def litres_at_t(etoh_kg: float, water_kg: float, t: float = 15.6) -> float:
    """Volume (L) at t of a binary mixture with given component masses."""
    m = etoh_kg + water_kg
    return m / rho_oiml(etoh_kg / m, t) * 1000.0


if __name__ == "__main__":
    import json
    out = {
        "check_water_20C": rho_oiml(0, 20), "check_ethanol_20C": rho_oiml(1, 20),
        "check_ethanol_15.6C": rho_oiml(1, 15.6), "check_water_15.6C": rho_oiml(0, 15.6),
        "feed_94.6": convert(94.6), "product_99.5": convert(99.5),
        "feed_flow": volumetric_flow_to_molar(2650.0, 94.6),
        "water_0.3wt_as_vv": vv_from_mass(0.997),
    }
    print(json.dumps(out, indent=1))
