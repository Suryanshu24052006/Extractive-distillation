"""Operating robustness of the SELECTED design (equipment fixed) under property-model uncertainty.

Unlike cost_bases.model_band (which re-optimises the design for each perturbed parameter set), here the
equipment and operating point are frozen at the selected design and only the thermodynamics change:
  * EtOH/EG NRTL pair: +-1 and +-2 sigma along the main axis of its regression covariance;
  * EG/water NRTL pair: the four +-2 sigma corners (stderr only, correlation unknown -> conservative).
For each case: product % v/v vs the 99.5 spec, EG mg/kg, recovery, C-101 bottom T and LP-steam approach.
If a case breaks a limit, the smallest OPERATING correction is found (no new equipment):
  purity  -> raise C-101 reflux ratio;  steam approach -> lower C-101 top pressure.
Finally the cost of the 2 K steam-approach design margin (P1-A20) is reported against the optimum at
the PS 10 degC minimum (results/opt_best_previous_rule.json).
Output: results/robustness.json
"""
import json
import sys
from dataclasses import asdict, replace
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import flowsheet  # noqa: E402
import robust  # noqa: E402
from flowsheet import Design  # noqa: E402
from robust import robust_simulate  # noqa: E402

RES = ROOT / "results"
LP_SAT = 147.5
SPEC_VV = 99.5


def reset_cache():
    robust._LAST.clear()
    robust._ANCHOR = None


def summarise(o):
    if not o.get("ok"):
        return dict(ok=False)
    c = o["constraints"]
    T1 = o["C101"]["T_bot_C"]
    return dict(ok=True, vv=float(o["product_vv"]), EG_ppm=float(o["product_EG_ppm"]),
                recovery_pct=float(100 * (c["recovery"] + flowsheet.RECOVERY_MIN)),
                T1_bot_C=float(T1), T2_bot_C=float(o["C102"]["T_bot_C"]),
                approach_C101_C=float(LP_SAT - T1), feasible_all=bool(o.get("feasible")),
                recycle_converged=bool(o.get("recycle_converged")),
                cw_ok=all(o.get(k) is not None for k in ("cw_C101", "cw_C102")),
                steam1=(o["steam_C101"] or {}).get("level"), steam2=(o["steam_C102"] or {}).get("level"),
                Rs_per_L=(o["cost"] or {}).get("Rs_per_L"), EG_D2_g_h=1000 * float(o["EG_loss_D2_kg_h"]))


def ok_spec(s, approach_min=10.0):
    """Accept only if the full flowsheet check passes under the PS operating rules (every constraint the model
    knows: purity, EG, recovery, glycol <= 150 degC, steam level and approach, cooling-water approaches, recycle
    converged) and both reboilers stay on LP steam."""
    return (s["ok"] and s["feasible_all"] and s["recycle_converged"] and s["cw_ok"] and s["steam1"] == "LP"
            and s["steam2"] == "LP" and s["vv"] >= SPEC_VV and s["approach_C101_C"] >= approach_min - 1e-9)


def correct(d, s):
    """Smallest operating correction restoring the spec at fixed equipment."""
    moves = {}
    dd = d
    if s["ok"] and s["approach_C101_C"] < 10.0:
        for P in np.arange(d.P1_top_kPa, d.P1_top_kPa - 8.01, -0.2):
            reset_cache()
            t = summarise(robust_simulate(replace(dd, P1_top_kPa=float(P))))
            if t["ok"] and t["approach_C101_C"] >= 10.0:
                dd = replace(dd, P1_top_kPa=float(P)); s = t
                moves["P1_top_kPa"] = float(P)
                break
    if s["ok"] and s["vv"] < SPEC_VV:
        for RR in np.arange(dd.RR1, dd.RR1 + 1.5, 0.01):
            reset_cache()
            t = summarise(robust_simulate(replace(dd, RR1=float(RR))))
            if t["ok"] and t["vv"] >= SPEC_VV:
                dd = replace(dd, RR1=float(RR)); s = t
                moves["RR1"] = float(RR)
                break
    return moves, s


def main():
    import utilities
    d_sel = Design(**json.load(open(RES / "opt_best.json"))["design"])
    # scenarios are judged by the PS OPERATING rules: 99.5 % v/v spec (no design margin) and 10 degC steam
    # approach (the 2 K margin is a design rule, A20, and is what the scenarios are testing)
    d0 = replace(d_sel, vv_margin=0.0)
    keep_margin = utilities.STEAM_MARGIN_K
    utilities.STEAM_MARGIN_K = 0.0
    keep_slip = flowsheet.EG_SLIP_MAX_KG_H          # the A22 glycol-slip limit is a design rule, not a PS rule
    flowsheet.EG_SLIP_MAX_KG_H = float("inf")
    base_eg = list(flowsheet.ETOH_EG_FIT)
    base_w = list(flowsheet.EG_FIT["params"])
    def axes(cov):
        w, v = np.linalg.eigh(np.array(cov))
        return v[:, -1] * np.sqrt(w[-1]), v[:, 0] * np.sqrt(max(w[0], 0.0))   # main, minor (1 sigma)
    eg_main, eg_minor = axes(json.load(open(RES / "etoh_eg_fit.json"))["covariance_A12_A21"])
    w_main, w_minor = axes(flowsheet.EG_FIT["covariance_A12_A21"])
    Z = np.zeros(2)

    # Each pair is moved to the ends of its own 2-sigma confidence ellipse (main and minor axes), using the
    # regression covariance (correlations -0.996 EtOH/EG, -0.9999 EG/W), plus the two joint worst cases.
    cases = [("nominal", Z, Z)]
    cases += [(f"EtOH/EG main {k:+g} sigma", k * eg_main, Z) for k in (-2, -1, 1, 2)]
    cases += [(f"EtOH/EG minor {k:+g} sigma", k * eg_minor, Z) for k in (-2, 2)]
    cases += [(f"EG/W main {k:+g} sigma", Z, k * w_main) for k in (-2, -1, 1, 2)]
    cases += [(f"EG/W minor {k:+g} sigma", Z, k * w_minor) for k in (-2, 2)]
    cases += [(f"both main {k:+g},{j:+g} sigma", k * eg_main, j * w_main) for k in (-2, 2) for j in (-2, 2)]

    rows = []
    for name, deg, dw in cases:
        flowsheet.ETOH_EG_FIT[:2] = [base_eg[0] + deg[0], base_eg[1] + deg[1]]
        flowsheet.EG_FIT["params"][:2] = [base_w[0] + dw[0], base_w[1] + dw[1]]
        reset_cache()
        s = summarise(robust_simulate(d0))
        row = dict(case=name, **s, meets_spec=ok_spec(s) if s["ok"] else False)
        if s["ok"] and not row["meets_spec"]:
            moves, s2 = correct(d0, s)
            row["correction"] = moves
            row["after_correction"] = s2
            row["restored"] = ok_spec(s2)
        rows.append(row)
        print(f"{name:24s} vv={s.get('vv', float('nan')):.3f} EG={s.get('EG_ppm', float('nan')):.1f} "
              f"T1bot={s.get('T1_bot_C', float('nan')):.2f} appr={s.get('approach_C101_C', float('nan')):.2f} "
              f"spec={'OK' if row['meets_spec'] else 'NO'} {row.get('correction', '')}")
    flowsheet.ETOH_EG_FIT[:2] = base_eg[:2]
    flowsheet.EG_FIT["params"][:2] = base_w[:2]
    utilities.STEAM_MARGIN_K = keep_margin
    flowsheet.EG_SLIP_MAX_KG_H = keep_slip
    d0 = d_sel

    # ---- what the 2 K steam-approach design margin costs vs the design at the PS 10 degC minimum
    reset_cache()
    nom = summarise(robust_simulate(d0))
    prev = RES / "opt_best_previous_rule.json"
    margin = None
    if prev.exists():
        import utilities
        keep = utilities.STEAM_MARGIN_K
        utilities.STEAM_MARGIN_K = 0.0
        reset_cache()
        p0 = summarise(robust_simulate(Design(**json.load(open(prev))["design"])))
        # the 2 K margin is compared on the optimiser's design (before the A22 reflux margin)
        reset_cache()
        p1 = summarise(robust_simulate(Design(**json.load(open(RES / "opt_best_optimizer.json"))["design"])))
        utilities.STEAM_MARGIN_K = keep
        margin = dict(previous_design_at_PS_minimum=p0, selected_with_margin=p1,
                      cost_of_margin_Rs_per_L=(p1["Rs_per_L"] or 0) - (p0["Rs_per_L"] or 0))
    reset_cache()
    out = dict(design=asdict(d0), nominal=nom, cases=rows,
               all_cases_meet_spec_without_correction=all(r["meets_spec"] for r in rows),
               all_cases_restorable=all(r["meets_spec"] or r.get("restored") for r in rows),
               steam_margin=margin,
               note="Equipment and set-points fixed; only the regressed NRTL parameters move, to the ends of the "
                    "principal axes of their 2-sigma ellipses (one pair and both pairs). This samples parameter "
                    "uncertainty; it is not a full confidence bound and does not cover structural model error "
                    "(e.g. the EtOH/water azeotrope composition bias). Acceptance uses the full flowsheet check "
                    "under the PS operating rules (10 degC steam approach, 99.5 % v/v).")
    json.dump(out, open(RES / "robustness.json", "w"), indent=1, default=float)
    print("cost of 2 K margin, Rs/L:", (margin or {}).get("cost_of_margin_Rs_per_L"))


if __name__ == "__main__":
    main()
