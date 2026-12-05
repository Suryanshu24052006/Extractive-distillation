"""Rigorous equilibrium-stage column (MESH equations, Naphtali-Sandholm Newton solver).

Stage numbering: 0 = total condenser, 1..N-2 = trays/theoretical stages, N-1 = partial reboiler
(this matches DWSIM's convention where condenser and reboiler are counted as stages).

Unknowns per stage: liquid component flows l (C), vapour component flows v (C), T  -> 2C+1.
Equations per stage:
  condenser : C component balances, v_0 = 0 (C eqs), bubble point of reflux (saturated liquid)
  inner     : C component balances, C equilibrium relations, energy balance (adiabatic)
  reboiler  : C component balances, C equilibrium relations, product spec (B or D)
Reflux ratio enters as a fixed split of the condenser liquid.  Duties are computed afterwards.
Flows in kmol/h, T in K, P in Pa, enthalpies J/kmol, duties kW.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

import thermo_models as tm


@dataclass
class Feed:
    stage: int
    flows: np.ndarray          # kmol/h per component
    T: float                   # K
    vapour_fraction: float = 0.0   # 0 = liquid at T (enthalpy of liquid), 1 = vapour

    def enthalpy(self, comps):            # J/h
        h = (tm.h_ig_vec(np.array([self.T]), comps)[0]
             - (1 - self.vapour_fraction) * tm.dhvap_vec(np.array([self.T]), comps)[0])
        return float(self.flows @ h)


@dataclass
class ColumnSpec:
    n_stages: int                      # total incl. condenser & reboiler
    P_top: float                       # Pa (condenser)
    dP_stage: float                    # Pa per theoretical stage below the condenser
    RR: float                          # molar reflux ratio L/D
    feeds: list
    bottoms: float = None              # kmol/h  (spec option 1)
    distillate: float = None           # kmol/h  (spec option 2)
    distillate_comp: tuple = None      # (component index, kmol/h) in distillate (spec option 3)
    model: object = None
    comps: tuple = (0, 1, 2)

    def pressures(self):
        P = self.P_top + self.dP_stage * np.arange(self.n_stages)
        P[0] = self.P_top
        return P


class Column:
    def __init__(self, spec: ColumnSpec):
        self.s = spec
        self.N = spec.n_stages
        self.C = len(spec.comps)
        self.P = spec.pressures()
        self.F = np.zeros((self.N, self.C))
        self.HF = np.zeros(self.N)
        for f in spec.feeds:
            self.F[f.stage] += f.flows
            self.HF[f.stage] += f.enthalpy(spec.comps)
        self.r = spec.RR / (1.0 + spec.RR)
        self.result = None

    # ---------------------------------------------------------------- properties
    def _props(self, l, v, T):
        L = l.sum(1)
        V = v.sum(1)
        x = l / np.maximum(L, 1e-30)[:, None]
        y = v / np.maximum(V, 1e-30)[:, None]
        x = np.clip(x, 1e-15, None)
        g = tm.gammas_vec(self.s.model, T, x)
        K = g * tm.psat_vec(T, self.s.comps) / self.P[:, None]
        hig = tm.h_ig_vec(T, self.s.comps)
        hl = hig - tm.dhvap_vec(T, self.s.comps)
        return L, V, x, y, K, hig, hl

    def residuals(self, z):
        N, C = self.N, self.C
        Z = z.reshape(N, 2 * C + 1)
        l, v, T = Z[:, :C], Z[:, C:2 * C], Z[:, 2 * C]
        L, V, x, y, K, hv, hl = self._props(l, v, T)
        res = np.zeros_like(Z)
        # liquid arriving at stage j from above (condenser liquid split by reflux fraction)
        lin = np.zeros((N, C))
        lin[1] = self.r * l[0]
        lin[2:] = l[1:-1]
        vin = np.zeros((N, C))
        vin[:-1] = v[1:]
        res[:, :C] = l + v - lin - vin - self.F
        # condenser: reflux liquid out counts (1-r) as distillate -> l[0] is total condensate
        # equilibrium
        res[1:, C:2 * C] = v[1:] - K[1:] * x[1:] * V[1:, None]
        res[0, C:2 * C] = v[0]
        # energy (scaled to MW-ish)
        HL = (l * hl).sum(1)
        HV = (v * hv).sum(1)
        HLin = np.zeros(N)
        HLin[1] = self.r * HL[0]
        HLin[2:] = HL[1:-1]
        HVin = np.zeros(N)
        HVin[:-1] = HV[1:]
        en = (HL + HV - HLin - HVin - self.HF) / 3.6e9   # J/h -> MW
        res[1:-1, 2 * C] = en[1:-1] * 10.0
        res[0, 2 * C] = np.log((K[0] * x[0]).sum())
        if self.s.bottoms is not None:
            res[-1, 2 * C] = (L[-1] - self.s.bottoms) / max(self.s.bottoms, 1.0)
        elif self.s.distillate is not None:
            res[-1, 2 * C] = ((1 - self.r) * L[0] - self.s.distillate) / max(self.s.distillate, 1.0)
        else:
            i, val = self.s.distillate_comp
            res[-1, 2 * C] = ((1 - self.r) * l[0, i] - val) / max(val, 1.0)
        return res.ravel()

    # ---------------------------------------------------------------- jacobian (block tridiagonal, coloured FD)
    def jacobian(self, z, f0):
        n = z.size
        nv = 2 * self.C + 1
        J = np.zeros((n, n))
        for colour in range(3):
            for k in range(nv):
                dz = np.zeros(n)
                idx = [j * nv + k for j in range(colour, self.N, 3)]
                h = 1e-6 * np.maximum(np.abs(z[idx]), 1e-3)
                if k == nv - 1:
                    h = np.full(len(idx), 1e-4)
                dz[idx] = h
                with np.errstate(all="ignore"):
                    f1 = self.residuals(z + dz)
                df = f1 - f0
                for jj, hh in zip(range(colour, self.N, 3), h):
                    col = jj * nv + k
                    rows = slice(max(0, (jj - 1) * nv), min(n, (jj + 2) * nv))
                    J[rows, col] = df[rows] / hh
                    if jj == 0 and self.s.bottoms is None:
                        J[n - 1, col] = df[n - 1] / hh      # D-spec row depends on condenser flows
        if self.s.bottoms is None:
            # the D-type spec row depends only on condenser variables; remove spurious entries that
            # colouring attributes to stages sharing colour 0 (e.g. stage N-2 when (N-2) % 3 == 0)
            J[n - 1, nv:] = 0.0
        return J

    # ---------------------------------------------------------------- initial guess
    def initial_guess(self, x_top=None, x_bot=None):
        s, N, C = self.s, self.N, self.C
        Ftot = self.F.sum()
        if s.bottoms is not None:
            B = s.bottoms
            D = Ftot - B
        elif s.distillate is not None:
            D = s.distillate
            B = Ftot - D
        else:
            D = s.distillate_comp[1] / 0.98
            B = Ftot - D
        zF = self.F.sum(0) / Ftot
        if x_top is None:
            x_top = np.full(C, 1e-4)
            x_top[0] = 1.0
        if x_bot is None:
            x_bot = (self.F.sum(0) - D * x_top)
            x_bot = np.clip(x_bot, 1e-6, None)
        x_top = x_top / x_top.sum()
        x_bot = x_bot / x_bot.sum()
        sysm = tm.System(s.model, s.comps)
        Tt = sysm.bubble_T(x_top, self.P[0], 350)[0]
        Tb = sysm.bubble_T(x_bot, self.P[-1], 380)[0]
        T = np.linspace(Tt, Tb, N)
        x = np.array([x_top + (x_bot - x_top) * j / (N - 1) for j in range(N)])
        Lr = s.RR * D
        Lsec = np.zeros(N)
        Vsec = np.zeros(N)
        cumF = np.cumsum(self.F.sum(1))
        for j in range(N):
            Lsec[j] = Lr + cumF[j] - 0.0
            Vsec[j] = Lr + D
        Lsec[0] = Lr + D
        Lsec[-1] = B
        Vsec[0] = 0.0
        # re-balance vapour so that V_j = L_{j-1} + D - (feeds above j)
        for j in range(1, N):
            Vsec[j] = (Lr + D) + (cumF[j - 1] - self.F[0].sum()) * 0  # constant molar overflow approx
        g = tm.gammas_vec(s.model, T, x)
        K = g * tm.psat_vec(T, s.comps) / self.P[:, None]
        y = K * x
        y = y / y.sum(1, keepdims=True)
        y[0] = 0.0
        l = x * Lsec[:, None]
        v = y * Vsec[:, None]
        return np.hstack([l, v, T[:, None]]).ravel()

    # ---------------------------------------------------------------- Newton
    def solve(self, z0=None, tol=1e-9, maxit=80, verbose=False):
        z = self.initial_guess() if z0 is None else z0.copy()
        nv = 2 * self.C + 1
        with np.errstate(all="ignore"):
            f = self.residuals(z)
        nrm = np.linalg.norm(f)
        hist = [nrm]
        uphill = 0
        for it in range(maxit):
            if nrm < tol:
                break
            J = self.jacobian(z, f)
            try:
                dz = np.linalg.solve(J, -f)
            except np.linalg.LinAlgError:
                dz = np.linalg.lstsq(J, -f, rcond=None)[0]
            Z, DZ = z.reshape(self.N, nv), dz.reshape(self.N, nv)
            # step limits: T change <= 15 K; flows stay positive (fraction to boundary)
            a = 1.0
            dT = np.abs(DZ[:, -1]).max()
            if dT > 15:
                a = min(a, 15 / dT)
            a = max(a, 1e-4)
            # line search: monotone backtracking, with a non-monotone 'watchdog' that allows a
            # limited number of uphill full steps (Newton on MESH often needs them early on)
            accepted = False
            a0 = a
            for _ in range(14):
                zn = z + a * dz
                Zn = zn.reshape(self.N, nv)
                Zn[:, :-1] = np.maximum(Zn[:, :-1], 0.05 * Z[:, :-1] + 1e-14)
                Zn[0, self.C:2 * self.C] = 0.0
                Zn[:, -1] = np.clip(Zn[:, -1], 220.0, 650.0)
                with np.errstate(all="ignore"):
                    fn = self.residuals(zn)
                nn = np.linalg.norm(fn)
                if np.isfinite(nn) and nn < nrm * (1 - 1e-4 * a):
                    accepted = True
                    break
                if a == a0 and np.isfinite(nn) and nn < 5 * nrm and uphill < 4:
                    accepted = True
                    uphill += 1
                    break
                a *= 0.5
            if not accepted:
                if not np.isfinite(nn):
                    break
            elif nn < nrm:
                uphill = 0
            z, f, nrm = zn, fn, nn
            hist.append(nrm)
            if len(hist) > 25 and min(hist[-10:]) > 0.9 * min(hist[:-10]):
                break                                     # stalled
            if verbose:
                print(f"it {it:3d}  |F| = {nrm:.3e}  step {a:.3f}")
        self.z = z
        self.converged = bool(nrm < tol * 100 and np.isfinite(nrm))
        self.history = hist
        self._post()
        return self

    # ---------------------------------------------------------------- results
    def _post(self):
        N, C, nv = self.N, self.C, 2 * self.C + 1
        Z = self.z.reshape(N, nv)
        l, v, T = Z[:, :C], Z[:, C:2 * C], Z[:, -1]
        L, V, x, y, K, hv, hl = self._props(l, v, T)
        HL = (l * hl).sum(1)
        HV = (v * hv).sum(1)
        D = (1 - self.r) * l[0]
        Bf = l[-1]
        Qc = (HV[1] - HL[0]) / 3.6e6                      # kW removed
        HLin_reb = HL[-2]
        Qr = (HL[-1] + HV[-1] - HLin_reb - self.HF[-1]) / 3.6e6   # kW added
        Hin = self.HF.sum()
        Hout = (D @ hl[0]) + (Bf @ hl[-1])
        ebal = (Hin + Qr * 3.6e6 - Qc * 3.6e6 - Hout) / 3.6e6
        mbal = self.F.sum(0) - D - Bf
        self.result = dict(
            converged=self.converged, residual=float(self.history[-1]), iterations=len(self.history) - 1,
            T=T, P=self.P, x=x, y=y, L=L, V=V, D=D, B=Bf, Qc_kW=float(Qc), Qr_kW=float(Qr),
            energy_balance_error_kW=float(ebal), mass_balance_error=mbal,
            T_top=float(T[0]), T_bot=float(T[-1]), xD=D / D.sum(), xB=Bf / Bf.sum(),
            L_reflux=float(self.r * L[0]),
        )
        return self.result
