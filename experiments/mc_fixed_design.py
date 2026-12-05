"""Joint Monte-Carlo sampling of the regressed NRTL parameters with the FINAL design frozen (equipment and operating
settings fixed - no re-optimisation; that is a separate study in cost_bases.py).

* EtOH/EG (A12, A21) ~ N(fit, cov) and EG/water (A12, A21) ~ N(fit, cov), each from its own regression covariance
  (results/etoh_eg_fit.json, results/eg_water_fit.json). The two pairs were fitted to different binary data sets, so
  they are sampled independently (assumption P1-A23). alpha and the EtOH/water pair are held at their values.
* Each sample is judged by the PS operating rules (99.5 % v/v, 10 degC steam approach, all other flowsheet checks);
  the 2 K design margin (A20), the 0.1 % v/v design margin and the A22 slip rule are design rules and are relaxed.
* Reported: convergence failures, feasible fraction, constraint margins and cost range. The feasible fraction is a
  sample statistic for this parameter model, not a guaranteed confidence bound.
Output: results/mc_fixed_design.json.   Run: python experiments/mc_fixed_design.py [--n 300] [--seed 2026]
"""
import argparse
import json
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import flowsheet  # noqa: E402
import robust  # noqa: E402
import utilities  # noqa: E402
from flowsheet import Design  # noqa: E402

RES = ROOT / "results"
LP_SAT = 147.5


def sample_pairs(n, seed):
    rng = np.random.default_rng(seed)
    e = json.load(open(RES / "etoh_eg_fit.json"))
    w = flowsheet.EG_FIT
    m1, c1 = np.array(flowsheet.ETOH_EG_FIT[:2], float), np.array(e["covariance_A12_A21"], float)
    m2, c2 = np.array(w["params"][:2], float), np.array(w["covariance_A12_A21"], float)
    return m1, m2, rng.multivariate_normal(m1, c1, size=n), rng.multivariate_normal(m2, c2, size=n)


def run(n=300, seed=2026, out_path=None):
    d = replace(Design(**json.load(open(RES / "opt_best.json"))["design"]), vv_margin=0.0)
    keep = (utilities.STEAM_MARGIN_K, flowsheet.EG_SLIP_MAX_KG_H, list(flowsheet.ETOH_EG_FIT), list(flowsheet.EG_FIT["params"]))
    utilities.STEAM_MARGIN_K, flowsheet.EG_SLIP_MAX_KG_H = 0.0, float("inf")
    m1, m2, s1, s2 = sample_pairs(n, seed)
    rows = []
    try:
        for k in range(n):
            flowsheet.ETOH_EG_FIT[:2] = [float(s1[k, 0]), float(s1[k, 1])]
            flowsheet.EG_FIT["params"][:2] = [float(s2[k, 0]), float(s2[k, 1])]
            robust._LAST.clear(); robust._ANCHOR = None
            try:
                o = robust.robust_simulate(d)
            except Exception as ex:  # noqa: BLE001
                o = dict(ok=False, error=str(ex))
            if not o.get("ok"):
                rows.append(dict(k=k, converged=False)); continue
            c = o["constraints"]
            rows.append(dict(k=k, converged=bool(o.get("recycle_converged")), feasible=bool(o.get("feasible")),
                             vv=float(o["product_vv"]), vv_margin=float(o["product_vv"] - 99.5),
                             approach_C101_C=float(LP_SAT - o["C101"]["T_bot_C"]),
                             approach_C102_C=float(LP_SAT - o["C102"]["T_bot_C"]),
                             EG_ppm=float(o["product_EG_ppm"]), recovery_margin=float(c["recovery"]),
                             slip_g_h=1000 * float(o["EG_loss_D2_kg_h"]),
                             Rs_per_L=(o.get("cost") or {}).get("Rs_per_L")))
    finally:
        utilities.STEAM_MARGIN_K, flowsheet.EG_SLIP_MAX_KG_H = keep[0], keep[1]
        flowsheet.ETOH_EG_FIT[:] = keep[2]; flowsheet.EG_FIT["params"][:] = keep[3]
        robust._LAST.clear(); robust._ANCHOR = None
    conv = [r for r in rows if r["converged"]]
    feas = [r for r in conv if r["feasible"]]
    q = lambda key, rs=conv: [float(np.min([r[key] for r in rs])), float(np.percentile([r[key] for r in rs], 5)),
                              float(np.median([r[key] for r in rs])), float(np.percentile([r[key] for r in rs], 95)),
                              float(np.max([r[key] for r in rs]))] if rs else None
    out = dict(n=n, seed=seed, design_RR2=d.RR2, sampling="independent bivariate normals per pair (A23)",
               n_converged=len(conv), n_failed=n - len(conv), n_feasible_PS_rules=len(feas),
               feasible_fraction=len(feas) / n,
               stats_min_p5_median_p95_max=dict(vv=q("vv"), approach_C101_C=q("approach_C101_C"),
                                                approach_C102_C=q("approach_C102_C"), EG_ppm=q("EG_ppm"),
                                                slip_g_h=q("slip_g_h"), Rs_per_L=q("Rs_per_L")),
               n_below_spec=sum(r["vv"] < 99.5 for r in conv),
               n_steam_approach_below_10C=sum(min(r["approach_C101_C"], r["approach_C102_C"]) < 10 for r in conv),
               note="Fixed design, PS operating rules. A sample statistic for the assumed parameter distribution, "
                    "not a guaranteed confidence bound.", samples=rows)
    json.dump(out, open(out_path or (RES / "mc_fixed_design.json"), "w"), indent=1)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--n", type=int, default=300); ap.add_argument("--seed", type=int, default=2026)
    a = ap.parse_args()
    o = run(a.n, a.seed)
    print({k: v for k, v in o.items() if k != "samples"})
