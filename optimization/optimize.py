"""P1 constrained running-cost minimisation (Level 2).

Stage 1  coarse screening : Latin-hypercube sample of the whole design space (columns, feed
                            locations, pressures, reflux, solvent rate/temperature, recycle purity).
Stage 2  focused search   : from the best feasible screening points, constrained local optimisation of
                            the continuous variables (SLSQP-free: penalty + Nelder-Mead, because the
                            simulator is a black box) with integer neighbourhood moves.
Every evaluated design is appended to results/opt_evaluations.csv with parameters, convergence status,
all constraint margins, duties, utilities and cost (infeasible ones included).

Objective: running cost Rs per litre of product at 15.6 degC (steam + cooling water + EG make-up,
pumps/vacuum neglected per PS p.6).
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from dataclasses import asdict, replace
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.stats import qmc

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from flowsheet import Design, public, simulate  # noqa: E402
from robust import robust_simulate  # noqa: E402

RES = ROOT / "results"
CONT = ["P1_top_kPa", "RR1", "S", "T_solv_C", "xw_recycle", "etoh_rec_D1", "P2_top_kPa", "RR2"]
# Bounds (pilot of 40 random designs showed RR1 < 0.3, xw_recycle > 0.02 never reach 99.5 % v/v)
LB = dict(P1_top_kPa=30.0, RR1=0.30, S=20.0, T_solv_C=40.0, xw_recycle=0.001, etoh_rec_D1=0.9965,
          P2_top_kPa=8.0, RR2=0.05)
UB = dict(P1_top_kPa=101.325, RR1=1.5, S=70.0, T_solv_C=100.0, xw_recycle=0.02, etoh_rec_D1=0.9995,
          P2_top_kPa=40.0, RR2=1.0)


def flat(o, d: Design, t):
    row = asdict(d)
    row["eval_s"] = t
    if not o.get("ok"):
        row.update(converged=False, feasible=False, reason=o.get("reason"), Rs_per_L=np.nan)
        return row
    row.update(converged=True, feasible=o["feasible"], reason="")
    for k, v in o["constraints"].items():
        row["g_" + k] = v
    row.update(product_vv=o["product_vv"], EG_ppm=o["product_EG_ppm"], recovery=o["recovery"],
               L_h=o["product_L_h"], C101_Qr=o["C101"]["Qr_kW"], C101_Qc=o["C101"]["Qc_kW"],
               C102_Qr=o["C102"]["Qr_kW"], C102_Qc=o["C102"]["Qc_kW"], E101=o["E101_duty_kW"],
               T1_bot=o["C101"]["T_bot_C"], T2_bot=o["C102"]["T_bot_C"], T1_top=o["C101"]["T_top_C"],
               T2_top=o["C102"]["T_top_C"],
               steam1=(o["steam_C101"] or {}).get("level"), steam2=(o["steam_C102"] or {}).get("level"),
               makeup_kg_h=o["makeup_EG_kg_h"])
    c = o.get("cost")
    if c:
        row.update(Rs_per_L=c["Rs_per_L"], LP_kg_L=c["LP_kg_per_L"], MP_kg_L=c["MP_kg_per_L"],
                   CW_m3_L=c["CW_m3_per_L"], annual_lakh=c["annual_Rs_lakh"])
    else:
        row["Rs_per_L"] = np.nan
    return row


def run_one(d: Design):
    t = time.time()
    try:
        o = robust_simulate(d)
    except Exception as e:  # numerical failure of a trial point -> recorded as non-converged
        o = dict(ok=False, reason=f"exception: {e!r}"[:200])
    return flat(o, d, time.time() - t)


def penalty_cost(row):
    if not row.get("converged"):
        return 1e3
    pen = 0.0
    scale = dict(g_purity_vv=0.1, g_EG_ppm_mass=5.0, g_recovery=0.001, g_glycol_T_max_C=1.0)
    for k, v in row.items():
        if k.startswith("g_"):
            s = scale.get(k, 0.05)
            pen += max(0.0, -v / s)
    base = row["Rs_per_L"] if np.isfinite(row.get("Rs_per_L", np.nan)) else 5.0
    return base + 2.0 * pen


def sample_designs(n, seed=1):
    rng = np.random.default_rng(seed)
    s = qmc.LatinHypercube(d=len(CONT) + 5, seed=seed).random(n)
    out = []
    for u in s:
        kw = {k: LB[k] + u[i] * (UB[k] - LB[k]) for i, k in enumerate(CONT)}
        N1 = int(round(25 + u[8] * 35))
        NS1 = int(round(3 + u[9] * 3))
        NF1 = int(round(NS1 + 6 + u[10] * (N1 - 3 - NS1 - 6)))
        N2 = int(round(5 + u[11] * 11))
        NF2 = int(round(2 + u[12] * (N2 - 4)))
        out.append(Design(N1=N1, NS1=NS1, NF1=NF1, N2=N2, NF2=NF2, **kw))
    return out


def screening(n, procs):
    designs = sample_designs(n)
    t = time.time()
    with Pool(procs) as p:
        rows = p.map(run_one, designs, chunksize=4)
    df = pd.DataFrame(rows)
    df["stage"] = "screening"
    print(f"screening: {n} designs in {time.time() - t:.0f} s; converged {df.converged.sum()}, "
          f"feasible {df.feasible.sum()}")
    return df


def local_opt(d0: Design, log: list, maxfev=250):
    x0 = np.array([getattr(d0, k) for k in CONT])
    lo, hi = np.array([LB[k] for k in CONT]), np.array([UB[k] for k in CONT])

    def to_design(z):
        x = lo + np.clip(z, 0, 1) * (hi - lo)
        return replace(d0, **{k: float(v) for k, v in zip(CONT, x)})

    def f(z):
        row = run_one(to_design(z))
        row["stage"] = "focused"
        log.append(row)
        return penalty_cost(row) + 50 * (np.clip(z, None, 0) ** 2 + np.clip(z - 1, 0, None) ** 2).sum()

    z0 = (x0 - lo) / (hi - lo)
    r = minimize(f, z0, method="Nelder-Mead",
                 options=dict(maxfev=maxfev, xatol=1e-3, fatol=1e-4, initial_simplex=None, adaptive=True))
    return to_design(r.x), r.fun


def integer_neighbours(d: Design):
    out = []
    for dn in (-4, -2, 2, 4):
        if 15 <= d.N1 + dn <= 60 and d.NF1 < d.N1 + dn - 2:
            out.append(replace(d, N1=d.N1 + dn))
    for k, lo_, hi_ in (("NS1", 2, d.NF1 - 4), ("NF1", d.NS1 + 4, d.N1 - 3), ("NF2", 2, d.N2 - 2)):
        for dv in (-2, -1, 1, 2):
            v = getattr(d, k) + dv
            if lo_ <= v <= hi_:
                out.append(replace(d, **{k: v}))
    for dn in (-2, 2):
        if 5 <= d.N2 + dn <= 25 and d.NF2 < d.N2 + dn - 1:
            out.append(replace(d, N2=d.N2 + dn))
    return out


def focused(df, k=4, rounds=2):
    feas = df[df.feasible & df.Rs_per_L.notna()].sort_values("Rs_per_L")
    starts = []
    for _, r in feas.head(k).iterrows():
        starts.append(Design(**{f: r[f] for f in Design.__dataclass_fields__}))
    log, best = [], []
    for d in starts:
        cur, fcur = local_opt(d, log)
        for _ in range(rounds):
            nb = integer_neighbours(cur)
            rows = [run_one(x) for x in nb]
            for x in rows:
                x["stage"] = "focused-int"
            log.extend(rows)
            costs = [penalty_cost(x) for x in rows]
            j = int(np.argmin(costs))
            if costs[j] < fcur - 1e-4:
                cur, fcur = local_opt(nb[j], log, maxfev=150)
            else:
                break
        best.append((fcur, cur))
        print(f"  start {d.N1}/{d.NS1}/{d.NF1}  ->  {fcur:.4f} Rs/L-equiv")
    return pd.DataFrame(log), sorted(best, key=lambda t: t[0])


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=1500)
    ap.add_argument("--procs", type=int, default=2)
    ap.add_argument("--k", type=int, default=4)
    ap.add_argument("--refine", action="store_true",
                    help="skip the 1,500-design screening: re-evaluate the 40 cheapest screened designs and the "
                         "previous optimum under the current rules (e.g. steam margin), then run the focused stage")
    a = ap.parse_args()
    if a.refine:
        import shutil
        prev = RES / "opt_best.json"
        if prev.exists():
            shutil.copy(prev, RES / "opt_best_previous_rule.json")
        scr = pd.read_csv(RES / "opt_screening.csv")
        top = scr[scr.Rs_per_L.notna()].sort_values("Rs_per_L").head(40)
        cands = [Design(**{f: r[f] for f in Design.__dataclass_fields__}) for _, r in top.iterrows()]
        if prev.exists():
            d_prev = Design(**json.load(open(prev))["design"])
            cands.insert(0, d_prev)
            # the reboiler temperature (hence the steam approach) is set mainly by C-101 pressure: add the
            # previous optimum shifted down in pressure so the search can start inside the LP-steam region
            for dp in (1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0):
                cands.insert(1, replace(d_prev, P1_top_kPa=d_prev.P1_top_kPa - dp))
        df = pd.DataFrame([run_one(d) for d in cands])
        df["stage"] = "refine-reeval"
        print(f"refine: {int(df.feasible.sum())}/{len(df)} candidates feasible under current rules")
    else:
        df = screening(a.n, a.procs)
        df.to_csv(RES / "opt_evaluations.csv", index=False)
    log, best = focused(df, k=a.k)
    allrows = pd.concat([df, log], ignore_index=True)
    allrows.to_csv(RES / ("opt_evaluations_refine.csv" if a.refine else "opt_evaluations.csv"), index=False)
    fbest, dbest = best[0]
    o = simulate(dbest)
    json.dump(dict(design=asdict(dbest), result=public(o)), open(RES / "opt_best.json", "w"), indent=1,
              default=lambda v: v.tolist() if hasattr(v, "tolist") else float(v))
    print("best:", asdict(dbest))
    print("feasible:", o["feasible"], "Rs/L:", o["cost"]["Rs_per_L"] if o.get("cost") else None)
