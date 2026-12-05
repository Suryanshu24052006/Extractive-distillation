"""Q2 confirmatory study: C-101 WITHOUT glycol (same stages, pressure, feed stage and ethanol recovery as the final
design), reflux swept, under the ideal model and the selected NRTL. Shows what each model says ordinary distillation
can reach. A prospective prediction for this study was logged before it was run (work_log.md).
Output: results/q2_ideal_reflux.json
"""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import spec_conversion as sc  # noqa: E402
from column import Column, ColumnSpec, Feed  # noqa: E402
from flowsheet import F_ETOH, F_WATER, Design, default_model  # noqa: E402

RR = [0.68, 1.0, 1.5, 2.0, 3.0, 5.0]


def run_one(d, kind, rr):
    sp = ColumnSpec(n_stages=d.N1, P_top=d.P1_top_kPa * 1e3, dP_stage=d.dP1_kPa * 1e3, RR=rr,
                    feeds=[Feed(stage=d.NF1, flows=np.array([F_ETOH, F_WATER, 1e-6]), T=308.15)],
                    distillate_comp=(0, F_ETOH * d.etoh_rec_D1), model=default_model(kind))
    c = Column(sp)
    x_top = np.array([0.999, 0.001, 1e-9]) if kind == "Ideal" else np.array([0.9, 0.1, 1e-9])
    x_bot = np.array([0.1, 0.9, 1e-7]) if kind == "Ideal" else np.array([0.02, 0.98, 1e-7])
    c.solve(z0=c.initial_guess(x_top, x_bot))
    if not c.converged:
        return dict(RR=rr, converged=False)
    r = c.result
    ms = r["D"][0] * 46.07 / (r["D"][0] * 46.07 + r["D"][1] * 18.015)
    return dict(RR=rr, converged=True, product_vv=float(sc.vv_from_mass(ms)), Qr_kW=float(r["Qr_kW"]))


def main():
    d = Design(**json.load(open(ROOT / "results" / "opt_best.json"))["design"])
    out = {k: [run_one(d, k, rr) for rr in RR] for k in ("Ideal", "NRTL")}
    ok = [r for r in out["Ideal"] if r.get("converged") and r["product_vv"] >= 99.5]
    out["ideal_min_RR_meeting_spec_in_sweep"] = min((r["RR"] for r in ok), default=None)
    out["nrtl_max_vv_in_sweep"] = max((r["product_vv"] for r in out["NRTL"] if r.get("converged")), default=None)
    json.dump(out, open(ROOT / "results" / "q2_ideal_reflux.json", "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
