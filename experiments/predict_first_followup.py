"""Predict-first FOLLOW-UP studies (P1 Q1 and Q4). These are new, confirmatory studies; they do NOT replace the
missing original Q1/Q4 predictions, which stay disclosed.

Guard: the script refuses to run unless the participant's own prediction is already in the work log under a heading
starting "## [SGC] Predict-first follow-up" (written by the participant, before this script is run).

  Q1-F: purity vs C-101 reflux with the glycol flow FIXED at 40 kmol/h (design 50.6) - where is the peak, how high?
  Q4-F: lowest allowed C-102 top pressure if cooling water were supplied at 28 degC instead of 32 degC.
Output: results/predict_first_followup.json (+ report/fig_q1_followup.png)
Run:    python experiments/predict_first_followup.py
"""
import json
import re
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "experiments"))
HEAD = re.compile(r"^##\s*\[SGC\]\s*Predict-first follow-up", re.M)


def prediction_logged():
    for p in (ROOT.parent / "shared" / "work_log.md", ROOT / "work_log.md"):
        if p.exists() and HEAD.search(p.read_text(encoding="utf-8")):
            return str(p)
    return None


def main():
    src = prediction_logged()
    if not src:
        sys.exit("No participant entry '## [SGC] Predict-first follow-up ...' in the work log - write the prediction first.")
    import utilities as ut
    from flowsheet import Design
    from level2_sensitivity import sweep
    d0 = Design(**json.load(open(ROOT / "results" / "opt_best.json"))["design"])
    out = dict(prediction_source=src)
    rr = np.r_[np.linspace(0.3, 1.0, 8), np.linspace(1.2, 4.0, 8)]
    out["Q1F_RR_at_S40"] = sweep(replace(d0, S=40.0), "RR1", rr)
    ok = [r for r in out["Q1F_RR_at_S40"] if r.get("ok")]
    if ok:
        pk = max(ok, key=lambda r: r["vv"])
        out["Q1F_peak"] = dict(RR=pk["value"], vv=pk["vv"])
    keep = ut.CW["T_in"]
    ut.CW["T_in"] = 28.0
    try:
        p = sweep(d0, "P2_top_kPa", np.linspace(3.0, 12.0, 19))
    finally:
        ut.CW["T_in"] = keep
    out["Q4F_P2_sweep_CW28"] = p
    lim = 28.0 + ut.DT_CW
    r = sorted([x for x in p if x.get("ok")], key=lambda x: x["value"])
    for a, b in zip(r, r[1:]):
        if (a["T2_top"] - lim) * (b["T2_top"] - lim) <= 0:
            out["Q4F_lowest_P_kPa"] = a["value"] + (b["value"] - a["value"]) * (lim - a["T2_top"]) / (b["T2_top"] - a["T2_top"])
            break
    json.dump(out, open(ROOT / "results" / "predict_first_followup.json", "w"), indent=1, default=float)
    print({k: v for k, v in out.items() if not isinstance(v, list)})


if __name__ == "__main__":
    main()
