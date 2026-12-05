"""Thermodynamic models for ethanol(0) / water(1) / ethylene glycol(2) [/ glycerol(3)].

Pure-component correlations and binary parameters are taken from the same databases
DWSIM ships (ChemSep v8.3 pure-component file chemsep1.xml; DECHEMA NRTL/UNIQUAC files
nrtl.dat / uniquac.dat, DWSIM GitHub commit 1abf72d, Jul 2026), so this independent model
mirrors what DWSIM computes and can be used to cross-check the DWSIM flowsheet.

Vapour: ideal gas (columns run at <= ~1.3 bar). Liquid: activity-coefficient model.
Enthalpy reference: ideal gas at 298.15 K; H_L = H_ig(T) - dHvap(T) (excess enthalpy neglected,
as in DWSIM's default activity-coefficient property packages).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

R_CAL = 1.98721   # cal/mol/K   (DECHEMA parameters in cal/mol)
R_J = 8.314462618  # J/mol/K

COMPONENTS = ["ethanol", "water", "EG", "glycerol"]
MW = np.array([46.06844, 18.01528, 62.06784, 92.09382])          # kg/kmol
TC = np.array([513.92, 647.14, 719.0, 850.0])                      # K

# DIPPR eq 101: ln P[Pa] = A + B/T + C ln T + D T^E
PSAT = np.array([
    [88.0754, -7652.06, -9.471507, 5.928087e-06, 2],
    [74.55502, -7295.586, -7.442448, 4.2881e-06, 2],
    [68.11797, -9617.267, -5.83171, -1.13705e-06, 2],
    [99.57469, -13673.87, -10.07, 1.227718e-11, 2],
])
# DIPPR eq 106: dHvap [J/kmol] = A (1-Tr)^(B + C Tr + D Tr^2 + E Tr^3)
HVAP = np.array([
    [6.3899e07, 1.2782, -2.673, 2.7973, -1.0209],
    [5.964e07, 0.86515, -1.1134, 0.67764, -0.026925],
    [7.414e07, 0.16807, -0.19694, 1.0417, -0.61488],
    [1.123245e08, 1.032674, -2.401706, 3.408528, -1.535068],
])
# ChemSep eq 16: Cp [J/kmol/K] = A + exp(B/T + C + D T + E T^2)
CPIG = np.array([
    [44530, -660.89, 12.153, 1.9532e-05, -1.5636e-08],
    [33200, -878.9001, 8.436956, 0.00207627, -6.467085e-07],
    [52948, -604.61, 12.115, 0.00010607, -4.9352e-08],
    [31366.31, -311.2541, 12.31511, 0.000195602, 1.752076e-09],
])
CPL = np.array([
    [76684, 675.72, -0.093875, 0.037153, -3.1214e-05],
    [75539, -22297, 136.02, -0.25622, 0.00018273],
    [86990, -72.326, 9.7466, 0.0065456, -4.7e-06],
    [115.6361, -33.33621, 11.80006, 0.00238285, -1.0098e-06],
])
UNIQUAC_R = np.array([2.11, 0.92, 2.41, 3.385629])
UNIQUAC_Q = np.array([1.97, 1.40, 2.25, 3.06])
# UNIFAC (original, Hansen 1991) subgroups, ids as in thermo.unifac.UFSG
UNIFAC_GROUPS = [{1: 1, 2: 1, 14: 1}, {16: 1}, {62: 1}, {2: 2, 3: 1, 14: 3}]
#   glycerol: 2 CH2 + 1 CH + 3 OH


def psat(T, i=None):
    c = PSAT if i is None else PSAT[i]
    return np.exp(c[..., 0] + c[..., 1] / T + c[..., 2] * np.log(T) + c[..., 3] * T ** c[..., 4])


def dhvap(T):
    """J/kmol, vector over components."""
    Tr = np.minimum(T / TC, 0.999)
    c = HVAP
    return c[:, 0] * (1 - Tr) ** (c[:, 1] + c[:, 2] * Tr + c[:, 3] * Tr ** 2 + c[:, 4] * Tr ** 3)


def _cp16_integral(c, T1, T2, n=24):
    # Gauss-Legendre integral of eq-16 Cp from T1 to T2 (J/kmol)
    xg, wg = np.polynomial.legendre.leggauss(n)
    Tm, Th = 0.5 * (T2 + T1), 0.5 * (T2 - T1)
    Ts = Tm + Th * xg
    vals = c[:, [0]] + np.exp(c[:, [1]] / Ts + c[:, [2]] + c[:, [3]] * Ts + c[:, [4]] * Ts ** 2)
    return Th * (vals * wg).sum(axis=1)


T_REF = 298.15


def h_ig(T):
    return _cp16_integral(CPIG, T_REF, T)


def h_vap_comp(T):
    """Ideal-gas molar enthalpy of each component, J/kmol."""
    return h_ig(T)


def h_liq_comp(T):
    """Liquid molar enthalpy of each component, J/kmol (H_ig - dHvap)."""
    return h_ig(T) - dhvap(T)


# --------------------------------------------------------------------------------------
# Activity-coefficient models
# --------------------------------------------------------------------------------------
@dataclass
class NRTL:
    """tau_ij = A_ij / (R T) with A in cal/mol (DECHEMA / DWSIM convention); G_ij = exp(-alpha_ij tau_ij)."""
    n: int
    A: np.ndarray = None       # A[i, j]
    alpha: np.ndarray = None
    name: str = "NRTL"

    def gammas(self, T, x):
        x = np.asarray(x, float)
        tau = self.A / (R_CAL * T)
        G = np.exp(-self.alpha * tau)
        xG = x @ G                       # sum_k x_k G_kj  -> vector j
        xtG = x @ (tau * G)              # sum_k x_k tau_kj G_kj
        term = xtG / xG
        corr = (G * (tau - term[None, :])) @ (x / xG)    # sum_j x_j G_ij/(xG_j) (tau_ij - term_j)
        return np.exp(term + corr)


@dataclass
class UNIQUAC:
    """tau_ij = exp(-A_ij / (R T)), A in cal/mol (DWSIM uniquac.dat convention)."""
    n: int
    A: np.ndarray = None
    r: np.ndarray = None
    q: np.ndarray = None
    name: str = "UNIQUAC"

    def gammas(self, T, x):
        x = np.asarray(x, float)
        z = 10.0
        r, q = self.r, self.q
        tau = np.exp(-self.A / (R_CAL * T))
        phi = r * x / (r @ x)
        th = q * x / (q @ x)
        l = z / 2 * (r - q) - (r - 1)
        lnC = np.log(phi / x) + z / 2 * q * np.log(th / phi) + l - phi / x * (x @ l)
        s = th @ tau                         # sum_j th_j tau_ji
        lnR = q * (1 - np.log(s) - tau @ (th / s))
        return np.exp(lnC + lnR)


class UNIFACModel:
    name = "UNIFAC"

    def __init__(self, comps):
        from thermo.unifac import UNIFAC, UFIP, UFSG
        self._groups = [UNIFAC_GROUPS[i] for i in comps]
        self._base = UNIFAC.from_subgroups(T=350.0, xs=[1.0 / len(comps)] * len(comps),
                                           chemgroups=self._groups, version=0,
                                           interaction_data=UFIP, subgroups=UFSG)

    def gammas(self, T, x):
        x = np.clip(np.asarray(x, float), 1e-12, None)
        x = x / x.sum()
        return np.array(self._base.to_T_xs(T=float(T), xs=list(x)).gammas())


class Ideal:
    name = "Ideal"

    def __init__(self, n):
        self.n = n

    def gammas(self, T, x):
        return np.ones(len(x))


# ---- DWSIM default DECHEMA parameters (cal/mol) --------------------------------------
# nrtl.dat:  1102;1921;-57.9601;1241.7396;0.2937  Ethanol/Water
#            1102;1201;1644.0484;-203.7691;0.3704  Ethanol/1,2-Ethanediol
#            (no water / ethylene glycol pair in the DWSIM NRTL databank)
# uniquac.dat: 1102;1921;173.801;109.8687 ; 1102;1201;818.093;-200.1567 ; no water/EG pair
DWSIM_NRTL = {(0, 1): (-57.9601, 1241.7396, 0.2937), (0, 2): (1644.0484, -203.7691, 0.3704)}
DWSIM_UNIQUAC = {(0, 1): (173.801, 109.8687), (0, 2): (818.093, -200.1567)}


def make_nrtl(pairs: dict, n=3):
    A = np.zeros((n, n))
    al = np.full((n, n), 0.3)
    for (i, j), (aij, aji, a) in pairs.items():
        A[i, j], A[j, i] = aij, aji
        al[i, j] = al[j, i] = a
    np.fill_diagonal(al, 0.0)
    return NRTL(n=n, A=A, alpha=al)


def make_uniquac(pairs: dict, n=3, comps=(0, 1, 2)):
    A = np.zeros((n, n))
    for (i, j), (aij, aji) in pairs.items():
        A[i, j], A[j, i] = aij, aji
    idx = list(comps)
    return UNIQUAC(n=n, A=A, r=UNIQUAC_R[idx], q=UNIQUAC_Q[idx])


# --------------------------------------------------------------------------------------
# Equilibrium helpers (modified Raoult's law)
# --------------------------------------------------------------------------------------
@dataclass
class System:
    model: object
    comps: tuple = (0, 1, 2)

    def K(self, T, x, P):
        return self.model.gammas(T, x) * psat(T)[list(self.comps)] / P

    def bubble_T(self, x, P, T0=360.0):
        x = np.asarray(x, float)
        T = T0
        for _ in range(100):
            K = self.K(T, x, P)
            s = K @ x
            f = math.log(s)
            if abs(f) < 1e-11:
                break
            dT = 0.01
            f2 = math.log(self.K(T + dT, x, P) @ x)
            step = -f / ((f2 - f) / dT)
            T += max(min(step, 25.0), -25.0)
        y = self.K(T, x, P) * x
        return T, y / y.sum()

    def h_liq(self, T, x):
        return float(np.asarray(x) @ h_liq_comp(T)[list(self.comps)])

    def h_vap(self, T, y):
        return float(np.asarray(y) @ h_vap_comp(T)[list(self.comps)])

    def mw(self, z):
        return float(np.asarray(z) @ MW[list(self.comps)])


# --------------------------------------------------------------------------------------
# Vectorised versions (all stages at once) used by the column solver
# --------------------------------------------------------------------------------------
_GL_X, _GL_W = np.polynomial.legendre.leggauss(10)


def h_ig_vec(T, comps):
    """Ideal-gas enthalpy, J/kmol, shape (N, C), T shape (N,)."""
    c = CPIG[list(comps)]                                   # (C, 5)
    T = np.atleast_1d(T)
    Tm, Th = 0.5 * (T + T_REF), 0.5 * (T - T_REF)
    Ts = Tm[:, None] + Th[:, None] * _GL_X[None, :]          # (N, ng)
    v = c[None, :, 0, None] + np.exp(c[None, :, 1, None] / Ts[:, None, :] + c[None, :, 2, None]
                                     + c[None, :, 3, None] * Ts[:, None, :]
                                     + c[None, :, 4, None] * Ts[:, None, :] ** 2)
    return Th[:, None] * (v * _GL_W).sum(axis=2)


def dhvap_vec(T, comps):
    c = HVAP[list(comps)]
    Tr = np.minimum(np.atleast_1d(T)[:, None] / TC[list(comps)][None, :], 0.999)
    return c[:, 0] * (1 - Tr) ** (c[:, 1] + c[:, 2] * Tr + c[:, 3] * Tr ** 2 + c[:, 4] * Tr ** 3)


def psat_vec(T, comps):
    c = PSAT[list(comps)]
    T = np.atleast_1d(T)[:, None]
    return np.exp(c[:, 0] + c[:, 1] / T + c[:, 2] * np.log(T) + c[:, 3] * T ** c[:, 4])


def nrtl_gammas_vec(model: NRTL, T, X):
    """X shape (N, C), T shape (N,)."""
    tau = model.A[None] / (R_CAL * np.atleast_1d(T)[:, None, None])
    G = np.exp(-model.alpha[None] * tau)
    xG = np.einsum("nk,nkj->nj", X, G)
    xtG = np.einsum("nk,nkj->nj", X, tau * G)
    term = xtG / xG
    corr = np.einsum("nij,nj->ni", G * (tau - term[:, None, :]), X / xG)
    return np.exp(term + corr)


def uniquac_gammas_vec(model: UNIQUAC, T, X):
    z = 10.0
    r, q = model.r, model.q
    tau = np.exp(-model.A[None] / (R_CAL * np.atleast_1d(T)[:, None, None]))
    phi = r * X / (X @ r)[:, None]
    th = q * X / (X @ q)[:, None]
    l = z / 2 * (r - q) - (r - 1)
    lnC = np.log(phi / X) + z / 2 * q * np.log(th / phi) + l - phi / X * (X @ l)[:, None]
    s = np.einsum("nj,nji->ni", th, tau)
    lnR = q * (1 - np.log(s) - np.einsum("nij,nj->ni", tau, th / s))
    return np.exp(lnC + lnR)


def gammas_vec(model, T, X):
    X = np.clip(X, 1e-14, None)
    X = X / X.sum(axis=1, keepdims=True)
    if isinstance(model, NRTL):
        return nrtl_gammas_vec(model, T, X)
    if isinstance(model, UNIQUAC):
        return uniquac_gammas_vec(model, T, X)
    if isinstance(model, Ideal):
        return np.ones_like(X)
    return np.array([model.gammas(t, x) for t, x in zip(np.atleast_1d(T), X)])
