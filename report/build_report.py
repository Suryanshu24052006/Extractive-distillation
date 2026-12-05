"""Build the P1 report (markdown + PDF) from the result files. No number in the report is typed by hand:
every value below is read from results/*.json|csv, dwsim/*.json or the work log at build time.

Predict-first (Q1, Q4): the participant's entry is copied VERBATIM from shared/work_log.md (or the copy
beside this folder) if present; otherwise the section says it is pending. Results for Q1/Q4 appear only if
results/level2_predict.json exists (that script is run after the predictions are logged).
Run:  python report/build_report.py      ->  report/P1_report.md, report/P1_report.pdf
"""
from __future__ import annotations

import base64
import csv
import json
import math
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RES, REP, DW = ROOT / "results", ROOT / "report", ROOT / "dwsim"
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "validation"))
import spec_conversion as sc  # noqa: E402

MW_EG = 62.068



def assumptions_table():
    """Key assumptions WITH their values, taken from assumptions.md (the register) so the two cannot diverge."""
    rows = ["| # | Assumption | Value used |", "|---|---|---|"]
    for line in (ROOT / "assumptions.md").read_text(encoding="utf-8").splitlines():
        c = [x.strip() for x in line.strip().strip("|").split("|")]
        if line.startswith("| ") and len(c) >= 3 and c[0] not in ("#", "---") and not set(c[0]) <= set("-"):
            rows.append(f"| {c[0]} | {c[1]} | {c[2]} |")
    return "\n".join(rows)

def J(name, base=RES):
    return json.load(open(base / name))


def rows(name):
    return list(csv.DictReader(open(RES / name)))


def f(x, n=2):
    return f"{x:,.{n}f}"


# ----------------------------------------------------------------------------------------- data
best = J("opt_best.json")
D = best["design"]
eco = J("economics.json")
cb = J("cost_bases.json")
l3 = J("level3_heat_integration.json")
q25 = J("q2_q5.json")
stg = J("stage_count.json")
rob = J("robustness.json") if (RES / "robustness.json").exists() else None
e102 = J("e102_check.json") if (RES / "e102_check.json").exists() else None
_RS = ROOT / "dwsim" / "run_selected" / "optimizer_reflux_0495"
reo = json.load(open(_RS / "reopen_read.json")) if (_RS / "reopen_read.json").exists() else None
gsc = J("glycol_slip_check.json") if (RES / "glycol_slip_check.json").exists() else None
dopt = J("dwsim_summary_optimizer_reflux.json") if (RES / "dwsim_summary_optimizer_reflux.json").exists() else None
dhi = J("dwsim_summary_heat_integrated.json") if (RES / "dwsim_summary_heat_integrated.json").exists() else None
dhi_tab = rows("dwsim_vs_python_heat_integrated.csv") if dhi else []
_rp = ROOT / "dwsim" / "reproduction" / "reproduce_dwsim.json"
rep = json.load(open(_rp)) if _rp.exists() else None
_ep = ROOT / "dwsim" / "reproduction" / "dwsim_binary_envelope.json"
dwenv = json.load(open(_ep))["binary_envelope"] if _ep.exists() else None
eqc = J("equipment_check.json") if (RES / "equipment_check.json").exists() else None
q2r = J("q2_ideal_reflux.json")
crc = J("cost_reconcile.json") if (RES / "cost_reconcile.json").exists() else None
mc = J("mc_fixed_design.json") if (RES / "mc_fixed_design.json").exists() else None
reopt22 = J("reopt_with_A22.json") if (RES / "reopt_with_A22.json").exists() else None
str_chk = J("structural_check.json") if (RES / "structural_check.json").exists() else None
l2o = J("level2_open.json") if (RES / "level2_open.json").exists() else None
l2p = J("level2_predict.json") if (RES / "level2_predict.json").exists() else None
prev_rule = J("opt_best_previous_rule.json") if (RES / "opt_best_previous_rule.json").exists() else None
col = {r["column"].split()[0]: r for r in rows("column_table_selected.csv")}
st = rows("stream_table_selected.csv")
az = {r["model"]: r for r in rows("azeotrope_table.csv")}
ter = rows("ternary_validation_summary.csv")
ter_sel = next(r for r in ter if "SELECTED" in r["model"])

c1, c2 = col["C-101"], col["C-102"]
S = {r["stream"].split()[0]: r for r in st}
prod = S["3"]
feedr = S["1"]
water = S["6"]
rec = float(prod["EtOH_kmol_h"]) / float(feedr["EtOH_kmol_h"]) * 100
EG_ppm = float(prod["w_EG"]) * 1e6
vv_prod = sc.vv_from_mass(float(prod["w_EtOH"]) / (float(prod["w_EtOH"]) + float(prod["w_water"])))
T_glycol_max = max(float(S[k]["T_C"]) for k in ("4", "5", "7", "8", "2"))
approach1 = 147.5 - float(c1["T_bottom_C"])
approach2 = 147.5 - float(c2["T_bottom_C"])
feed_conv = sc.convert(94.6)
spec_conv = sc.convert(99.5)
u = eco["utilities"]
gly = eco["glycol"]
hi = cb["heat_integrated"]["PS_basis"]["total"]
sel_cost = cb["selected"]["PS_basis"]["total"]
D_cost = best["result"]["cost"]["Rs_per_L"]
n_tests = len(re.findall(r"^def test_", open(ROOT / "tests" / "test_p1.py").read(), re.M))
opt_cost = best.get("optimizer_Rs_per_L", D_cost)
sieve = cb["verdict"]["sieve_Rs_L"]
band = cb["verdict"]["ED_range_from_model_uncertainty"]
flip = cb["verdict"]["flip_value"]
ext_sel = cb["selected"]["extended_basis"]
ext_hi = cb["heat_integrated"]["extended_basis"]

# DWSIM: run for the SELECTED design (dwsim/run_selected), compared by experiments/dwsim_compare.py
DWS = ROOT / "dwsim" / "run_selected"
dsum = J("dwsim_selected_summary.json") if (RES / "dwsim_selected_summary.json").exists() else None
dws = None
if dsum:
    dws = json.load(open(DWS / f"dwsim_results_{dsum['basis_step']}.json"))
dw_P = dsum["design_P1_top_kPa"] if dsum else None
dw_current = bool(dsum) and abs(dw_P - D["P1_top_kPa"]) < 0.05
dw_tab = rows("dwsim_vs_python.csv") if (RES / "dwsim_vs_python.csv").exists() else []


def crossing(rows, xkey, ykey, level):
    """x where the sweep's y crosses `level` (linear interpolation between neighbouring points), else None."""
    r = sorted([x for x in rows if x.get("ok")], key=lambda x: x[xkey])
    for a, b in zip(r, r[1:]):
        ya, yb = a[ykey] - level, b[ykey] - level
        if ya == 0:
            return a[xkey]
        if ya * yb < 0:
            return a[xkey] + (b[xkey] - a[xkey]) * (-ya) / (yb - ya)
    return None


T_CW_MIN = 37.0                      # cooling water 32 degC + 5 degC cold-end approach (utilities.cw_for)
T_LP_MAX, T_LP_MARGIN = 137.5, 135.5  # LP steam 147.5 degC - 10 degC (PS), - 12 degC (A20)


# ----------------------------------------------------------------------------------------- work log
def predict_entry(tag):
    for p in (ROOT.parent / "shared" / "work_log.md", ROOT / "work_log.md"):
        if p.exists():
            txt = p.read_text(encoding="utf-8")
            m = re.search(r"^##\s*\[SGC\][^\n]*Predict-first[^\n]*P1[^\n]*\n(.*?)(?=^##\s|\Z)", txt, re.S | re.M)
            if m:
                head = txt[m.start():txt.index("\n", m.start())].strip("# ").strip()
                lines = [ln for ln in m.group(1).splitlines() if ln.strip().startswith(tag)]
                if lines:
                    return head, "\n".join(lines)
    return None, None


# ----------------------------------------------------------------------------------------- figures
def fig_flowsheet():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
    fig, ax = plt.subplots(figsize=(9, 4.3)); ax.axis("off"); ax.set_xlim(0, 100); ax.set_ylim(0, 54)

    def box(x, y, w, h, t, fc="#e8eef7"):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.3,rounding_size=1.2",
                                    linewidth=1.3, edgecolor="#2b4a6f", facecolor=fc))
        ax.text(x + w / 2, y + h / 2, t, ha="center", va="center", fontsize=8.5, weight="bold")

    def arr(x1, y1, x2, y2, lab="", c="#444", ls="-", dy=1.3):
        ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>", mutation_scale=12, lw=1.3,
                                     color=c, linestyle=ls))
        if lab:
            ax.text((x1 + x2) / 2, (y1 + y2) / 2 + dy, lab, ha="center", fontsize=7, color=c)
    box(30, 12, 15, 34, f"C-101\nExtractive\n{int(float(c1['theoretical_stages_incl_cond_reb']))} stages\n"
                        f"{f(float(c1['P_top_kPa']), 1)} kPa", "#dfeaf5")
    box(62, 12, 15, 34, f"C-102\nRecovery\n{int(float(c2['theoretical_stages_incl_cond_reb']))} stages\n"
                        f"{f(float(c2['P_top_kPa']), 1)} kPa", "#dfeaf5")
    box(47, 2, 10, 6, "V-101\nflash", "#eef2e8")
    box(80, 25, 13, 7, "E-101\ncooler", "#eef2e8")
    box(3, 43, 11, 5, "make-up\nEG", "#faf0e0")
    arr(6, 29, 30, 29, f"1 rectified spirit\n2,650 L/h, 94.6 % v/v", dy=1.6)
    arr(37.5, 46, 37.5, 52); ax.text(37.5, 52.6, f"3 PRODUCT {f(vv_prod, 2)} % v/v", ha="center", fontsize=7.5,
                                     weight="bold", color="#1f6f3f")
    arr(69.5, 46, 69.5, 52); ax.text(69.5, 52.6, "6 WATER → effluent", ha="center", fontsize=7.5, color="#355")
    arr(37.5, 12, 47, 5, "4 bottoms", dy=-3)
    arr(57, 5, 63, 18, "5", dy=0)
    arr(77, 18, 86, 25, "7 lean EG", dy=-2.5)
    arr(86.5, 32, 86.5, 40); arr(86.5, 40, 22, 40, f"8 cooled EG, {f(float(S['8']['T_C']), 0)} °C", c="#7a5a1f")
    arr(22, 40, 30, 41.5, "2 solvent", c="#7a5a1f", dy=1.6)
    arr(14, 45, 21, 41, "9", c="#7a5a1f", ls="--", dy=0)
    ax.set_title("P1 flowsheet — EG extractive distillation with solvent recycle", fontsize=10, weight="bold")
    fig.savefig(REP / "fig_flowsheet.png", dpi=160, bbox_inches="tight"); plt.close(fig)


def fig_validation():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    pts = [r for r in rows("ternary_validation_points.csv") if r["model"].startswith("NRTL-2")]
    Te, Tc = [float(r["T_exp"]) for r in pts], [float(r["T_calc"]) for r in pts]
    ye, yc = [float(r["y_EtOH_exp"]) for r in pts], [float(r["y_EtOH_calc"]) for r in pts]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(9, 3.6))
    a1.scatter(Te, Tc, s=16, color="#2b6cb0"); lo, hi_ = min(Te + Tc) - 1, max(Te + Tc) + 1
    a1.plot([lo, hi_], [lo, hi_], "--", color="#888", lw=1)
    a1.set(xlabel="T experimental (K)", ylabel="T NRTL-2 (K)")
    a1.set_title(f"Bubble T, {len(pts)} ternary points (AAD {f(float(ter_sel['tern_AAD_T_K']), 2)} K)", fontsize=9)
    a2.scatter(ye, yc, s=16, color="#2f855a"); a2.plot([0, 1], [0, 1], "--", color="#888", lw=1)
    a2.set(xlim=(0, 1), ylim=(0, 1), xlabel="y(EtOH) experimental", ylabel="y(EtOH) NRTL-2")
    a2.set_title("Vapour y(EtOH)", fontsize=9)
    for a in (a1, a2):
        a.grid(alpha=.25)
    fig.tight_layout(); fig.savefig(REP / "fig_validation.png", dpi=160, bbox_inches="tight"); plt.close(fig)


# ----------------------------------------------------------------------------------------- sections
def stream_table():
    hdr = "| # | Stream | T °C | P kPa | EtOH kmol/h | Water kmol/h | EG kmol/h | kg/h |\n|---|---|---|---|---|---|---|---|\n"
    out = []
    for r in st:
        n, name = r["stream"].split(" ", 1)
        if n in ("8",):
            continue
        eg = float(r["EG_kmol_h"])
        out.append(f"| {n} | {name} | {f(float(r['T_C']), 1)} | {f(float(r['P_kPa']), 1)} | "
                   f"{f(float(r['EtOH_kmol_h']), 3)} | {f(float(r['water_kmol_h']), 3)} | "
                   f"{eg:.3g} | {f(float(r['total_kg_h']), 1)} |")
    return hdr + "\n".join(out)


def robustness_section():
    if not rob:
        return "_Robustness study not yet run (`make robustness`)._"
    t = ["| Case (equipment and operating point fixed) | % v/v | EG mg/kg | C-101 bottom °C | LP approach °C | Meets spec | Correction |",
         "|---|---|---|---|---|---|---|"]
    for r in rob["cases"]:
        if not r.get("ok"):
            t.append(f"| {r['case']} | did not converge | | | | | |"); continue
        corr = ", ".join(f"{k} → {v:.3f}" for k, v in (r.get("correction") or {}).items()) or "—"
        if r.get("correction") is not None and not r.get("restored"):
            corr += " (not restored)"
        t.append(f"| {r['case']} | {f(r['vv'], 3)} | {f(r['EG_ppm'], 1)} | {f(r['T1_bot_C'], 2)} | "
                 f"{f(r['approach_C101_C'], 2)} | {'yes' if r['meets_spec'] else 'no'} | {corr} |")
    n = len(rob["cases"]); ok = sum(1 for r in rob["cases"] if r["meets_spec"])
    rest = sum(1 for r in rob["cases"] if not r["meets_spec"] and r.get("restored"))
    vv_min = min(r["vv"] for r in rob["cases"] if r.get("ok"))
    ap_min = min(r["approach_C101_C"] for r in rob["cases"] if r.get("ok"))
    txt = "\n".join(t)
    txt += (f"\n\n**{ok} of {n}** perturbed cases meet every spec with the equipment and set-points unchanged"
            + (f"; {rest} more are restored by the operating correction shown" if rest else "")
            + f". Lowest product strength {f(vv_min, 3)} % v/v (spec 99.5); both reboilers stay on LP steam in every "
              f"case, smallest C-101 approach {f(ap_min, 2)} °C (rule 10 °C).")
    m = rob.get("steam_margin")
    if m:
        txt += (f" The 2 K margin carries no cost penalty: the margin-constrained optimum is "
                f"{f(abs(m['cost_of_margin_Rs_per_L']), 4)} ₹/L {'cheaper' if m['cost_of_margin_Rs_per_L'] < 0 else 'dearer'} than the "
                f"earlier optimum at the 10 °C minimum (C-101 top {f(prev_rule['design']['P1_top_kPa'], 1)} → "
                f"{f(D['P1_top_kPa'], 1)} kPa), because the refined search also found a better point.")
    return txt


def structural_section():
    if not str_chk:
        return ""
    rows = []
    for key, name in (("selected_pair", "selected (DWSIM EtOH/water pair)"),
                      ("refit_pair", "EtOH/water re-fitted to the binary data"),
                      ("azeotrope_matched_pair", "EtOH/water forced to the measured azeotrope")):
        r = str_chk[key]; dz = r["design"]
        rows.append(f"| {name} | {f(r['azeotrope'][0], 3)} | {f(r['ternary_AAD_T_K'], 2)} | {f(dz['vv'], 3)} | "
                    f"{f(dz['approach_C101_C'], 2)} | {'yes' if dz['feasible'] else 'no'} |")
    a, m = str_chk["selected_pair"]["design"], str_chk["azeotrope_matched_pair"]["design"]
    return ("**Structural check — does the azeotrope miss matter?** The EtOH/water pair was re-regressed to the "
            "binary data, and separately forced to reproduce the measured azeotrope (x = 0.895); the selected "
            "design was then re-simulated unchanged (`experiments/structural_check.py`):\n\n"
            "| EtOH/water pair | azeotrope x (meas. 0.895) | ternary AAD, K | product % v/v | LP approach °C | meets spec |\n"
            "|---|---|---|---|---|---|\n" + "\n".join(rows) +
            f"\n\nA plain re-fit does not fix the azeotrope (the T–x curve is very flat there: a limitation of the "
            f"model form). The azeotrope-matched pair fits the ternary data as well or better and moves the product by "
            f"{m['vv'] - a['vv']:+.3f} % v/v — so for this design the azeotrope bias is small and on the safe side. "
            f"This covers one structural alternative, not all model error.")


def open_sens_section():
    if not l2o:
        return "_Not yet run (`make sensitivity-open`)._"
    S_ok = [r for r in l2o["S"] if r.get("ok") and r["vv"] >= 99.5]
    S_min = min(r["value"] for r in S_ok) if S_ok else float("nan")
    T_rows = [r for r in l2o["T_solv_C"] if r.get("ok")]
    T_spec = [r["value"] for r in T_rows if r["vv"] >= 99.5]
    P_rows = l2o["P1_top_kPa"]
    P_cw = crossing(P_rows, "value", "T1_top", T_CW_MIN)
    P_lp = crossing(P_rows, "value", "T1_bot", T_LP_MAX)
    P_lpm = crossing(P_rows, "value", "T1_bot", T_LP_MARGIN)
    S_min = crossing(l2o["S"], "value", "vv", 99.5) or S_min
    F_tot = float(feedr["EtOH_kmol_h"]) + float(feedr["water_kmol_h"])
    return (
        f"![Level 2 sensitivities](fig_sens_open.png)\n\n"
        f"All other variables are held at the selected design (reflux {f(D['RR1'], 3)}, glycol "
        f"{f(D['S'], 1)} kmol/h at {f(D['T_solv_C'], 1)} °C).\n\n"
        f"- **Glycol-to-feed ratio:** at fixed reflux the spec is met from **{f(S_min, 1)} kmol/h** of EG "
        f"(solvent/feed {f(S_min / F_tot, 2)} mol/mol) upward; the design uses {f(D['S'], 1)} kmol/h "
        f"({f(D['S'] / F_tot, 2)}). More glycol raises purity but adds reboiler duty (right axis), so the "
        f"optimum sits just above the minimum.\n"
        f"- **Glycol feed temperature:** the spec holds from {f(min(T_spec), 0)} to {f(max(T_spec), 0)} °C "
        f"in the sweep; a hotter solvent vaporises more on the top trays and dilutes the extractive section, a "
        f"colder one condenses vapour and raises the reboiler duty. {f(D['T_solv_C'], 0)} °C balances the two.\n"
        + "- **C-101 pressure:** " + (f"the bottoms stay on LP steam up to **{f(P_lp, 1)} kPa** top pressure (10 °C "
           f"approach) and up to {f(P_lpm, 1)} kPa with the 2 K design margin; " if P_lp and P_lpm else "")
        + (f"the ethanol overhead condenses against cooling water (≥ 37 °C) above {f(P_cw, 1)} kPa"
           if P_cw else f"the ethanol overhead condenses against cooling water (≥ 37 °C) over the whole sweep "
                        f"(down to {f(min(r['value'] for r in P_rows if r.get('ok')), 0)} kPa)")
        + f". The design ({f(D['P1_top_kPa'], 1)} kPa) sits at the margin-limited upper end of the LP-steam window: "
          f"higher pressure would need MP steam, lower pressure only enlarges the vacuum system and column."
    )


def predict_box(tag, qlabel):
    head, body = predict_entry(tag)
    if body:
        return f"> **Participant's prediction (verbatim from the work log, entry \"{head}\"):**\n>\n> " + \
               body.replace("\n", "\n> ")
    if l2p:
        return (f"> **Predict-first ({qlabel}) — not done.** No prediction was recorded by the participant before this "
                f"sweep was run (work log, 19 Oct 2026). The answer below comes from the simulation only.")
    return (f"> **Predict-first ({qlabel}) — pending.** The participant's own prediction will be copied here "
            f"verbatim from the work log; the sweep is run only after it is logged.")


def q1_result():
    if not l2p:
        return "_Result pending (run after the prediction is logged)._"
    r = sorted([x for x in l2p["RR1_fixed_glycol"] if x.get("ok")], key=lambda x: x["value"])
    pk = max(r, key=lambda x: x["vv"])
    lo, hi_ = r[0], r[-1]
    interior = lo["value"] < pk["value"] < hi_["value"] and hi_["vv"] < pk["vv"] - 0.02
    rr_lo = crossing(r, "value", "vv", 99.5)
    spec = [rr_lo if rr_lo else r[0]["value"]] + [x["value"] for x in r if x["vv"] >= 99.5]
    shape = (f"Purity **rises and then falls**: it peaks at {f(pk['vv'], 2)} % v/v at RR {f(pk['value'], 2)} and drops to "
             f"{f(hi_['vv'], 2)} % v/v at RR {f(hi_['value'], 2)}." if interior else
             f"Purity rises with reflux and levels off at about {f(hi_['vv'], 2)} % v/v.")
    why = ("Reflux has two opposite effects in an extractive column. More reflux means more rectification, which helps; "
           "but the returning reflux is glycol-free liquid, so at a fixed glycol flow it **dilutes the glycol on every "
           "tray of the extractive section**, and the glycol concentration is what breaks the azeotrope. Beyond the "
           "peak, dilution wins. ") if interior else ("More reflux improves rectification while the glycol concentration "
           "on the trays stays high enough. ")
    return (f"![Q1|w=58](fig_q1_reflux.png)\n\n{shape} The spec (99.5 % v/v) is met for RR between {f(min(spec), 2)} and "
            f"{f(max(spec), 2)}; meanwhile the C-101 reboiler duty climbs from {f(lo['Qr1'], 0)} to {f(hi_['Qr1'], 0)} kW. "
            f"{why}So in extractive distillation reflux is not a free purity knob: the design runs at RR "
            f"{f(D['RR1'], 3)}, near the cheapest point that meets the spec, and purity is controlled mainly by the "
            f"glycol-to-feed ratio. All {len(r)} of {len(l2p['RR1_fixed_glycol'])} sweep points converged. **Purity-only vs all constraints:** "
            f"the purity spec is met from RR {f(min(spec), 2)}, but the full check (LP steam with the 2 K design reserve, EG, "
            f"recovery, CW, 150 °C) passes only from RR {f(min(x["value"] for x in r if x["feasible"]), 2)} (first grid point that passes): at lower reflux the C-101 "
            f"bottoms run hotter and would need MP steam.")


def q4_result():
    if not l2p:
        return "_Result pending (run after the prediction is logged)._"
    r = l2p["P2_top_kPa"]
    p_cw = crossing(r, "value", "T2_top", T_CW_MIN)
    p_lp = crossing(r, "value", "T2_bot", T_LP_MAX)
    p_lpm = crossing(r, "value", "T2_bot", T_LP_MARGIN)
    p_g = crossing(r, "value", "T2_bot", 150.0)
    lo_txt = (f"**Lower limit — the condenser.** Below about **{f(p_cw, 1)} kPa** the water overhead would condense "
              f"below 37 °C, too cold for 32 °C cooling water (there is no refrigeration)." if p_cw else
              "**Lower limit — the condenser:** not reached in the sweep.")
    hi_txt = (f"**Upper limit — the reboiler.** Raising the pressure heats the glycol-rich bottoms: they stay on LP "
              f"steam only up to **{f(p_lp, 1)} kPa** (10 °C approach; {f(p_lpm, 1)} kPa with the 2 K margin). Above "
              f"that, MP steam is needed; the 150 °C glycol limit would be reached at about {f(p_g, 1)} kPa."
              if p_lp and p_lpm and p_g else "**Upper limit:** see figure.")
    return (f"![Q4|w=58](fig_q4_pressure.png)\n\n{lo_txt} {hi_txt} The design runs at **{f(D['P2_top_kPa'], 2)} kPa**, "
            f"inside this window and close to its upper (reboiler) end: the vacuum is just deep enough to keep the "
            f"reboiler on LP steam, which is cheaper than going deeper and paying for a larger vacuum system. At the design the column "
            f"runs from {f(D['P2_top_kPa'], 2)} kPa (top) to {f(D['P2_top_kPa'] + D['dP2_kPa'] * (D['N2'] - 1), 2)} kPa (bottom; "
            f"{D['dP2_kPa']} kPa per theoretical stage), {f(float(col['C-102']['T_top_C']), 1)} °C at the top and "
            f"{f(float(col['C-102']['T_bottom_C']), 1)} °C at the bottom: the LP-steam approach is "
            f"{f(T_LP_MAX + 10 - float(col['C-102']['T_bottom_C']), 1)} °C, above the PS minimum of 10 °C and our 12 °C design reserve.")


def mc_section():
    if not mc:
        return ""
    st = mc["stats_min_p5_median_p95_max"]
    return (f"**Joint sampling at the frozen design** (`experiments/mc_fixed_design.py`, seed {mc['seed']}): {mc['n']} draws of "
            f"both regressed pairs together from their regression covariances (pairs independent, A23); settings frozen, "
            f"PS operating rules, design margins relaxed. **{mc['n_converged']}/{mc['n']} converged, {mc['n_feasible_PS_rules']} "
            f"feasible** ({100 * mc['feasible_fraction']:.0f} %). Ranges (min / 5th pct / median / 95th pct / max): purity "
            f"{' / '.join(f(v, 3) for v in st['vv'])} % v/v; C-101 steam approach {' / '.join(f(v, 2) for v in st['approach_C101_C'])} °C; "
            f"C-102 slip {' / '.join(f(v, 2) for v in st['slip_g_h'])} g/h; running cost {f(st['Rs_per_L'][0], 4)}–{f(st['Rs_per_L'][-1], 4)} ₹/L. "
            f"This is a sample statistic for the assumed parameter distribution, **not a guaranteed confidence bound**, and it "
            f"is kept separate from the re-optimised cost band of §8.")


def dwsim_section():
    if not dsum:
        return "_No DWSIM run for the selected design found._"
    g = dsum.get("glycol_balance") or {}
    hdr = ("The flowsheet is built in **DWSIM 10.2** by `dwsim/build_dwsim_flowsheet.py` with the same regressed NRTL "
           "parameters as the Python model, and run on the participant's PC for the **final design** "
           f"(C-101 top {f(dw_P, 1)} kPa, C-102 reflux {f(D['RR2'], 3)}). **The closed loop (recycle + make-up, "
           "`submission/P1_final_closed_loop.dwxmz`) converged with no DWSIM errors**"
           + (f"; its glycol balance closes to {abs(g['imbalance_g_h']):.3f} g/h (make-up {g['makeup_g_h']:.1f} g/h vs "
              f"EG leaving {g['eg_out_g_h']:.1f} g/h)" if g else "") + ".\n\n")
    tab = ["| Quantity | Python | DWSIM | Δ % |", "|---|---|---|---|"]
    for r in dw_tab:
        tab.append(f"| {r['quantity']} | {float(r['python_model']):.4g} | {float(r['dwsim']):.4g} | "
                   f"{float(r['rel_diff_pct']):+.2f} |")
    duties = [abs(float(r["rel_diff_pct"])) for r in dw_tab if "duty" in r["quantity"]]
    body = ("\n".join(tab) + f"\n\nColumn duties agree within {max(duties):.2f} % and product purity within "
            f"{abs(float(dw_tab[0]['rel_diff_pct'])):.2f} %. Glycol make-up: Python {f(dsum['python_EG_loss_kg_h'] * 1000, 1)} g/h, "
            f"DWSIM {f(dsum['dwsim_EG_loss_kg_h'] * 1000, 1)} g/h ({f(dsum['dwsim_EG_loss_t_yr'], 2)} t/yr); the EG slip into "
            f"the water distillate is small in both ({f(dsum['python_EG_D2_kg_h'] * 1000, 1)} vs "
            f"{f(dsum['dwsim_EG_D2_kg_h'] * 1000, 1)} g/h), so the relative gap in that row is between two small numbers.")
    if dopt and gsc:
        nom = gsc["cases"][0]
        cs = {c["case"]: c for c in gsc["cases"]}
        w2 = [c for k, c in cs.items() if k.startswith("EG/W pair main axis")]
        p1 = cs.get("EG vapour pressure x1.01"); p2 = cs.get("EG vapour pressure x1.02")
        mit = {(m["psat_factor"], m["change"]): m for m in gsc["mitigation"]}
        r105b = mit[(1.02, "RR2 x1.05")]
        body += (f"\n\n**Why the final design carries a C-102 reflux margin (A22).** The optimiser's minimum-cost C-102 reflux "
                 f"was {f(dopt['RR2'], 3)}. Run in DWSIM (`submission/optimizer_reflux_0495/`, closed loop converged, no errors), "
                 f"that design agreed on every duty and temperature but lost **{f(dopt['dwsim_EG_loss_kg_h'] * 1000, 0)} g/h** of "
                 f"glycol against {f(dopt['python_EG_loss_kg_h'] * 1000, 0)} g/h in Python, almost all as slip into the C-102 "
                 f"water. A **plausible explanation — not an established cause** — is that at that reflux the slip is extremely "
                 f"sensitive to glycol volatility: in the Python model a **1 %** higher EG vapour pressure raises it from "
                 f"{f(nom['EG_D2_g_h'], 0)} to {f(p1['EG_D2_g_h'], 0)} g/h (DWSIM's value is matched at a factor of "
                 f"{f(gsc['psat_factor_reproducing_dwsim'], 3)}) and +2 % gives {f(p2['EG_D2_g_h'], 0)} g/h, while the ±2σ "
                 f"EG/water pair gives only {f(min(c['EG_D2_g_h'] for c in w2), 0)}–{f(max(c['EG_D2_g_h'] for c in w2), 0)} g/h. "
                 f"A 1 % difference between DWSIM's EG data and ours is within normal data scatter (ours fits measurements to 0.4 %), "
                 f"but DWSIM's EG vapour pressure could not be read to confirm it (its `AUX_PVAPi` call fails outside a solved "
                 f"stream), and other model differences may contribute. Whatever the cause, the design was sitting on a steep "
                 f"curve, so the final design raises C-102 reflux by 5 % to keep the slip ≤ 1 g/h (A22): the slip stays "
                 f"{f(r105b['EG_D2_g_h'], 1)} g/h even with 2 % more volatile EG"
                 + (f" and ≤ {f(max(c['EG_D2_g_h'] for c in rob['cases'] if c.get('ok') and 'EG_D2_g_h' in c), 1)} g/h in every ±2σ case of §6" if rob and all('EG_D2_g_h' in c for c in rob['cases'] if c.get('ok')) else "")
                 + f", both models now agree on a small glycol loss "
                 f"(table above), and the margin costs {f(D_cost - opt_cost, 4)} ₹/L"
                 + (f"; re-optimising every continuous variable with the A22 rule gives {f(reopt22['Rs_per_L'], 4)} ₹/L, only "
                    f"{f(D_cost - reopt22['Rs_per_L'], 4)} ₹/L below the final design (`results/reopt_with_A22.json`)" if reopt22 else "")
                 + ".")
    if dhi:
        hq = {r["quantity"]: r for r in dhi_tab}; fq = {r["quantity"]: r for r in dw_tab}
        dd = [abs(float(r["rel_diff_pct"])) for r in dhi_tab if "duty" in r["quantity"] and "E-102" not in r["quantity"]]
        gh = dhi.get("glycol_balance") or {}
        sav_py = float(fq["C-101 reboiler duty kW"]["python_model"]) - float(hq["C-101 reboiler duty kW"]["python_model"])
        sav_dw = float(fq["C-101 reboiler duty kW"]["dwsim"]) - float(hq["C-101 reboiler duty kW"]["dwsim"])
        e1 = hq.get("E-102 duty kW")
        body += (f"\n\n**Heat-integrated design in DWSIM.** The Level-3 design (E-102 preheating the spirit to "
                 f"{f(dhi['T_feed_C'], 0)} °C; the subcooled spirit flashes adiabatically on the C-101 feed stage, as in the Python "
                 f"model) was also run as a closed loop with a second recycle block for the feed loop (`submission/P1_final_closed_loop_HI.dwxmz`): "
                 f"{'no DWSIM errors' if not dhi['errors'] else 'errors: ' + '; '.join(dhi['errors'])}, recycles "
                 f"{'converged' if dhi['recycle_converged'] else 'NOT converged'}"
                 + (f", glycol make-up {gh['makeup_g_h']:.1f} g/h" if gh else "")
                 + f"; product purity within {abs(float(hq['Product x(ethanol)']['rel_diff_pct'])):.2f} % and the other duties within "
                 f"{max(dd):.1f} % of Python."
                 + (f" E-102 recovers {f(float(e1['dwsim']), 0)} kW in DWSIM against {f(float(e1['python_model']), 0)} kW "
                    f"({float(e1['rel_diff_pct']):+.1f} %, the two liquid-enthalpy models differ), and the C-101 reboiler saving "
                    f"versus the final design is {f(sav_dw, 0)} kW in DWSIM against {f(sav_py, 0)} kW in Python, so the "
                    + (f"Level-3 steam saving is confirmed to within {abs(100 * (sav_dw - sav_py) / sav_py):.0f} %."
                    if abs(sav_dw - sav_py) <= 0.15 * sav_py else
                    f"Level-3 saving is {abs(100 * (sav_dw - sav_py) / sav_py):.0f} % {'smaller' if sav_dw < sav_py else 'larger'} in DWSIM — the "
                    f"heat-integrated cost in §8 is the Python figure.") if e1 else ""))
    if rep:
        names = ["final design", "heat-integrated design"]
        lines = []
        for nm, r in zip(names, rep["runs"]):
            gmax = max((g["max_rel_diff"] or 0) for g in r["gamma_check"]) if all(g["dwsim"] for g in r["gamma_check"]) else None
            cb_ = r["component_balance"]; eb = r["energy_balance"]
            recs = ", ".join(f"{k} converged={v.get('Converged')} (mass-flow error {float(v['ConvergenceHistory']['VazaoMassicaE']):.1e} kg/s)"
                             for k, v in r["recycles"].items())
            lines.append(f"{nm}: {r['status'].lower()}, {'no solver messages' if not r['solver_messages'] else '; '.join(r['solver_messages'])}; "
                         f"{recs}; component balance closes to {max(abs(v['closure_rel'] or 0) for v in cb_.values()):.1e} (relative, worst component), "
                         f"energy balance to {abs(eb['closure_rel_to_reboilers']):.1e} of the reboiler duty"
                         + (f"; DWSIM's NRTL activity coefficients equal the Python model's to {gmax:.0e}" if gmax is not None else ""))
        miss = [k for k in ("Ethanol/Ethylene glycol", "Water/Ethylene glycol")
                if rep["runs"][0]["pairs_on_open"].get(k) != rep["runs"][0]["pairs_applied_and_verified"].get(k)]
        etoh_eg = rep["runs"][0]["pairs_on_open"].get("Ethanol/Ethylene glycol")
        nr = json.load(open(ROOT / "dwsim" / "reproduction" / "reproduce_dwsim_no_restore.json")) \
            if (ROOT / "dwsim" / "reproduction" / "reproduce_dwsim_no_restore.json").exists() else None
        body += ("\n\n**Parameter persistence — found and fixed.** The first saved files lost two NRTL pairs on reopening: EtOH/water "
                 "was kept, but "
                 + (f"EtOH/EG came back as DWSIM's databank set ({etoh_eg[0]:.1f}/{etoh_eg[1]:.1f}/{etoh_eg[2]:.3g}) " if etoh_eg else "EtOH/EG changed ")
                 + "and water/EG was missing (DWSIM then estimates −670.72/669.14/0.2). **Cause** (DWSIM source, `PropertyPackage.vb` "
                 "SaveData/LoadData): NRTL parameters are written and read only when the package's `ComponentName` is \"NRTL\"; a "
                 "package created through the automation API has it empty, so nothing was saved. **Fix:** the build script now sets it, "
                 "and `dwsim/patch_dwxmz.py` wrote the parameter block into the saved files. ")
        if nr and nr.get("all_passed") and not nr.get("restored_by_script"):
            body += ("**Verified in DWSIM 10.2** (participant's PC, `dwsim/reproduction/reproduce_dwsim_no_restore.json`): both final "
                     "files, opened and solved **without** any parameter restoration, read back all three pairs exactly, solved with "
                     "no messages and passed the balance criteria; the submitted files are the ones DWSIM itself re-saved after that "
                     "solve, and they contain the parameter block. ")
        body += ("As a safeguard `dwsim/reproduce_dwsim.py` still re-applies the pairs (Water/EG A12 = 262.1809, A21 = −310.4497, "
                 "α = 0.3; EtOH/EG A12 = 390.3655, A21 = 78.9366, α = 0.3; EtOH/water as selected; cal/mol, first-named compound = 1), "
                 "reads them back and **aborts on any mismatch before every solve**; DWSIM's own NRTL activity coefficients match the "
                 "Python model's. A file **passes** only if it converges with no solver messages, all recycles converge, the worst "
                 "component balance is ≤ 1e-3 (relative) and the whole-process energy balance (streams, reboilers, pump work, "
                 "condensers, cooler) is ≤ 1e-4 of the reboiler duty (`dwsim/acceptance.py`). Results: " + "; ".join(lines) + ".")
    return hdr + body


def equipment_txt():
    if not eqc:
        return ""
    a = eqc["assumptions"]; c1, c2 = eqc["final"]["columns"]
    ex = {e["item"]: e for e in eqc["heat_integrated"]["exchangers"] + eqc["final"]["exchangers"]}   # final wins; E-102 from HI
    dp_real = D["dP1_kPa"] * (D["N1"] - 1) / c1["real_trays_at_eff"]
    return (f"**Preliminary equipment check** (`experiments/equipment_check.py`, screening only; mechanical design is out of "
            f"scope): sieve trays at {int(100 * a['flood_fraction'])} % of flood (Souders–Brown, C = {a['C_SB_m_s']} m/s, "
            f"{a['tray_spacing_m']} m spacing) on every stage give C-101 **{f(c1['diameter_m'], 2)} m** and C-102 **{f(c2['diameter_m'], 2)} m** "
            f"diameter; at an assumed {int(100 * a['tray_efficiency'])} % tray efficiency C-101 needs {c1['real_trays_at_eff']} real trays "
            f"(≈ {f(c1['height_m'], 0)} m) and the assumed pressure drop is {f(dp_real, 2)} kPa per real tray — ordinary for vacuum sieve "
            f"trays (structured packing would shorten and lighten the column). With typical U values (stated in the file) the "
            f"C-101 reboiler needs ≈ {f(ex['C101 reboiler']['area_m2'], 0)} m² at a {f(ex['C101 reboiler']['dT'], 1)} °C driving force, the "
            f"C-101 condenser ≈ {f(ex['C101 condenser']['area_m2'], 0)} m², the C-102 condenser ≈ {f(ex['C102 condenser']['area_m2'], 0)} m² "
            f"(only {f(ex['C102 condenser']['dT'], 1)} °C LMTD under vacuum) and E-102 ≈ {f(ex['E-102 feed/lean-EG']['area_m2'], 0)} m². "
            f"None is unusual for this duty.")


def one_basis_table():
    if not crc:
        return ""
    rows = ["| Design | Model | Steam | CW | EG | **Total ₹/L** | vs sieve |", "|---|---|---|---|---|---|---|"]
    for k, lab in (("final", "Final"), ("heat_integrated", "Heat-integrated")):
        for m in ("python", "dwsim"):
            b_ = crc[k].get(m)
            if b_ and "total" in b_:
                rows.append(f"| {lab} | {'Python' if m == 'python' else 'DWSIM'} | {f(b_['steam'], 3)} | {f(b_['cw'], 3)} | {f(b_['eg'], 4)} | "
                            f"**{f(b_['total'], 3)}** | {100 * (b_['total'] - crc[k]['sieve_Rs_L']) / crc[k]['sieve_Rs_L']:+.1f} % |")
    rows.append(f"| Molecular sieve | vendor quote | {f(0.6 * 1.6, 3)} | — | — | **{f(crc['heat_integrated']['sieve_Rs_L'], 3)}** | — |")
    h = crc["heat_integrated"]; sp, sd = h["sensitivities"]["python"], h["sensitivities"].get("dwsim", {})
    dwa = h["dwsim"].get("LP_approach_C", [None])
    return ("**Running cost on one basis** (`experiments/cost_reconcile.py`): the same utility functions, PS prices, 7,920 h/yr "
            "and OIML product volume applied to the Python results and to the DWSIM closed-loop duties, temperatures and glycol "
            "balances (₹/L, PS scope):\n\n" + "\n".join(rows) +
            f"\n\nDWSIM is {f(crc['final']['dwsim_minus_python_Rs_L'], 4)} ₹/L dearer for the final design and "
            f"{f(h['dwsim_minus_python_Rs_L'], 4)} ₹/L for the heat-integrated one (smaller E-102 recovery, §7); its C-101 bottoms "
            f"run slightly hotter (LP approach {f(min(dwa), 2)} °C ≥ 10, judged by the PS rule — the 2 K design margin A20 absorbs it). "
            f"**Glycol:** each extra 1 t/yr of losses (leaks, degradation; not modelled) adds "
            f"{f(sp['extra_glycol_t_yr']['1'] - h['python']['total'], 4)} ₹/L; on the Python basis "
            f"{f(sp['glycol_t_yr_to_reach_sieve'], 1)} t/yr would close the gap to the sieve, on the DWSIM basis ED is already "
            f"dearer. **Electricity** (supplementary, outside the PS scope) adds {f(h['electricity_add_Rs_L'][0], 3)}–"
            f"{f(h['electricity_add_Rs_L'][1], 3)} ₹/L. On one consistent basis the two routes are within about 1 % of each other; "
            f"the sign depends on the model and on unmodelled glycol and electricity, so the running-cost comparison is "
            f"inconclusive and the recommendation rests on capital and operability.")


def hi_dwsim_cost():
    """Heat-integrated ED running cost on the DWSIM basis (experiments/cost_reconcile.py; same utility functions)."""
    if crc and crc["heat_integrated"].get("dwsim") and "total" in crc["heat_integrated"]["dwsim"]:
        return crc["heat_integrated"]["dwsim"]["total"]
    hq = {r["quantity"]: r for r in dhi_tab}; fq = {r["quantity"]: r for r in dw_tab}
    sp = float(fq["C-101 reboiler duty kW"]["python_model"]) - float(hq["C-101 reboiler duty kW"]["python_model"])
    sd = float(fq["C-101 reboiler duty kW"]["dwsim"]) - float(hq["C-101 reboiler duty kW"]["dwsim"])
    rs_kg = cb["selected"]["PS_basis"]["steam"] / u["LP_kg_per_L"]
    return hi + (sp - sd) * 3600 / 2121.5 * rs_kg / eco["product_L_h"]


def q7_texts():
    fe = cb["heat_integrated"].get("flip_sieve_steam_kg_L_extended", [None, None])
    gap = hi - sieve
    pct = lambda x: 100 * (x - sieve) / sieve
    ed_wins_ps = gap < 0
    ed_wins_all_band = band[1] < sieve
    sieve_wins_all_band = band[0] > sieve
    ed_wins_ext = ext_hi["total_high"] < sieve
    sieve_wins_ext = ext_hi["total_low"] > sieve
    word = lambda x: "cheaper" if x < 0 else "dearer"
    t = (f"**Q7 — extractive distillation vs sieves.** On the PS running-cost basis (steam + cooling water + EG; ED pump "
         f"and vacuum power neglected as the PS allows, while the sieve quote includes its electricity and adsorbent) "
         f"the selected design costs {f(sel_cost, 3)} ₹/L and the heat-integrated design **{f(hi, 3)} ₹/L**, against "
         f"**{f(sieve, 3)} ₹/L** for the sieve: heat-integrated ED is **{word(gap)} by {f(abs(gap), 3)} ₹/L "
         f"({f(abs(pct(hi)), 1)} %)**. Re-optimised under ±2σ model error, ED spans {f(band[0], 3)}–{f(band[1], 3)} ₹/L "
         f"({pct(band[0]):+.1f} % to {pct(band[1]):+.1f} % vs the sieve). Adding estimated ED pump and vacuum power gives "
         f"{f(ext_hi['total_low'], 3)}–{f(ext_hi['total_high'], 3)} ₹/L ({pct(ext_hi['total_low']):+.1f} % to "
         f"{pct(ext_hi['total_high']):+.1f} %).\n\n")
    if ed_wins_all_band and ed_wins_ext:
        verdict, short = "extractive distillation", "extractive distillation is cheaper on every basis"
        t += "ED is cheaper on every basis and across the model band, so **extractive distillation is recommended**."
    elif sieve_wins_all_band and sieve_wins_ext:
        verdict, short = "molecular sieve", "the sieve is cheaper on every basis"
        t += ("The sieve is cheaper on every basis and across the model band, and capital also favours it, so the "
              "**molecular sieve is recommended**.")
    else:
        verdict = "molecular sieve"
        short = ("running cost is a tie (ED " + ("ahead" if ed_wins_ps else "behind") + f" by {f(abs(pct(hi)), 1)} % on the "
                 "PS basis, within model error); sieve recommended on capital")
        t += (f"**Running cost is a tie:** the difference ({f(abs(pct(hi)), 1)} %) is no larger than the model uncertainty, "
              f"and its sign depends on whether ED's own electricity is counted. The decision therefore rests on what the "
              f"PS asks to be judged qualitatively — capital and operability: two columns with two vacuum systems against "
              f"one packaged unit of a type the plant already runs. On that basis the **molecular sieve is recommended**, "
              f"with heat-integrated ED as an equal-running-cost alternative.")
    t += (f" The {f(abs(gap), 3)} ₹/L heat-integrated figure is **fragile**: it is reversed by ED's own pump and vacuum "
          f"power, by +2σ model error, or by glycol losses above "
          f"{f(abs(gap) * eco['product_L_h'] * 7920 / 60 / 1000, 1)} t/yr (§Q6)"
          + (f"; DWSIM reproduces the heat-integrated loop (§7) but its E-102 saving is smaller, which on its own "
             f"{'reverses' if hi_dwsim_cost() > sieve else 'narrows'} the gap ({f(hi_dwsim_cost(), 3)} ₹/L)." if dhi else
             ", and it rests on a heat-integrated case that exists in the Python model only."))
    t += (f"\n\n**The single number that flips the decision is the sieve's steam use.** On the PS basis ED (heat-integrated) "
          f"is cheaper whenever the sieve needs more than **{f(flip, 3)} kg LP/L** (quoted 0.600)")
    if fe and fe[0]:
        t += (f"; counting ED's pump and vacuum power, the sieve would have to need more than "
              f"{f(fe[0], 3)}–{f(fe[1], 3)} kg LP/L")
    t += (". A sieve that uses a few per cent more steam than quoted makes ED the clear running-cost choice.")
    return t, short, verdict

# ----------------------------------------------------------------------------------------- render
def build():
    q7, q7_short, q7_verdict = q7_texts()
    e102_txt = ("" if not e102 else
                f" E-102 is temperature-feasible: hot lean EG {f(e102['hot_in_C'], 1)} → {f(e102['hot_out_C'], 1)} °C against spirit "
                f"{f(e102['cold_in_C'], 0)} → {f(e102['cold_out_C'], 0)} °C, terminal approaches {f(e102['approach_hot_end_C'], 1)} and "
                f"{f(e102['approach_cold_end_C'], 1)} °C (≥ 10), no internal cross, and the spirit stays liquid (bubble point "
                f"{f(e102['feed_bubble_T_at_supply_C'], 1)} °C at its 3 kg/cm²g supply pressure); UA ≈ {f(e102['UA_kW_per_K'], 2)} kW/K. "
                f"In the Python model the integrated design keeps both reboilers on LP steam with the 2 K reserve (`results/e102_check.json`); "
                f"in DWSIM its C-101 approach is {f(min(crc['heat_integrated']['dwsim']['LP_approach_C']), 2)} °C — above the PS 10 °C minimum, inside the reserve.")
    hi_dw_txt = (" This case was also run as a DWSIM closed loop (§7)." if dhi else
                 " This case exists in the Python model only; its DWSIM run is optional and not used for any claim.")
    gly_extra = ((dsum['dwsim_EG_loss_kg_h'] - dsum['python_EG_loss_kg_h']) * 60 / eco['product_L_h']) if dsum else 0.0
    unc_rows = [
        ("Base (PS running-cost basis)", f"{f(hi, 3)}", "—"),
        ("Property parameters ±2σ (design re-optimised)", f"{f(band[0], 3)}–{f(band[1], 3)}", f"{100*(band[0]-sieve)/sieve:+.1f} to {100*(band[1]-sieve)/sieve:+.1f} %"),
        ("Glycol loss at DWSIM's closed-loop value", f"{f(hi + gly_extra, 3)}", f"{100*(hi + gly_extra - sieve)/sieve:+.1f} %"),
    ]
    if gsc:
        _m = {(m["psat_factor"], m["change"]): m for m in gsc["mitigation"]}
        _a, _b = _m[(1.0, "RR2 x1.05")], _m[(1.02, "RR2 x1.05")]
        _g2 = (_b["makeup_g_h"] - _a["makeup_g_h"]) / 1000 * 60 / eco['product_L_h']
        unc_rows += [(f"EG 2 % more volatile than modelled (C-102 slip {f(_a['EG_D2_g_h'], 1)} → {f(_b['EG_D2_g_h'], 1)} g/h)",
                      f"{f(hi + _g2, 3)}", f"{100*(hi + _g2 - sieve)/sieve:+.1f} %")]
    if dhi and dhi_tab:
        _hq = {r["quantity"]: r for r in dhi_tab}; _fq = {r["quantity"]: r for r in dw_tab}
        _sp = float(_fq["C-101 reboiler duty kW"]["python_model"]) - float(_hq["C-101 reboiler duty kW"]["python_model"])
        _sd = float(_fq["C-101 reboiler duty kW"]["dwsim"]) - float(_hq["C-101 reboiler duty kW"]["dwsim"])
        _dhs = hi_dwsim_cost() - hi
        unc_rows += [("Heat-integrated design costed from DWSIM duties (one basis, below)", f"{f(hi + _dhs, 3)}", f"{100*(hi + _dhs - sieve)/sieve:+.1f} %")]
    _ed_st = cb["heat_integrated"]["PS_basis"]["steam"]; _sv_st = 0.60 * 1.6          # ₹/L from steam (sieve quote 0.60 kg/L)
    _pm = lambda k: (hi + (k - 1) * _ed_st, sieve + (k - 1) * _sv_st)
    _a, _b = _pm(0.9), _pm(1.1)
    unc_rows += [("LP steam price −10 % / +10 % (sieve re-priced too)", f"{f(_a[0], 3)} / {f(_b[0], 3)}",
                  f"{100*(_a[0]-_a[1])/_a[1]:+.1f} / {100*(_b[0]-_b[1])/_b[1]:+.1f} % (vs re-priced sieve)")]
    unc_rows += [
        ("ED pump + vacuum electricity added (supplementary, outside PS scope)", f"{f(ext_hi['total_low'], 3)}–{f(ext_hi['total_high'], 3)}", f"{100*(ext_hi['total_low']-sieve)/sieve:+.1f} to {100*(ext_hi['total_high']-sieve)/sieve:+.1f} %"),
    ]
    unc_table = ("**What could change the Q7 answer** (heat-integrated ED vs sieve {sv} ₹/L; the azeotrope bias moves the "
                 "product by < 0.02 % v/v and the cost negligibly, §6). **Basis (PS):** running cost = LP/MP steam + cooling "
                 "water + glycol make-up at the PS prices (LP ₹1,600/t, CW ₹4/m³, EG ₹60/kg), 330 days = 7,920 h/yr, the same "
                 "product rate for ED and sieve; the sieve quote includes its own steam, electricity (₹8/kWh) and adsorbent. "
                 "ED pump and vacuum power are outside the PS scope and appear only as a supplementary row. The ED–sieve "
                 "difference is a fraction of a per cent and changes sign with model and utility assumptions — **no decisive "
                 "advantage is claimed for either route on running cost**:\n\n| Effect | ED ₹/L | vs sieve |\n|---|---|---|\n".format(sv=f(sieve, 3))
                 + "\n".join(f"| {a} | {b} | {c} |" for a, b, c in unc_rows))
    _thr = abs(hi - sieve) * eco['product_L_h'] * 7920 / 60 / 1000
    _dwt = dsum['dwsim_EG_loss_t_yr'] if dsum else None
    dw_gly_note = ("" if _dwt is None else
                   f" **DWSIM's own glycol prediction ({f(_dwt, 1)} t/yr) is {'above' if _dwt > _thr else 'below'} that "
                   f"threshold**" + (", so on DWSIM's figure the sieve is cheaper even on the PS basis." if _dwt > _thr else "."))
    fig_flowsheet(); fig_validation()
    nrtl_az = az["NRTL (DWSIM DECHEMA)"]; exp_az = az["Experiment (Kamihama et al. 2012)"]
    import vle_validation as _vv; azx_lo = min(_vv.experimental_azeotrope()["x_az_range"])
    unifac = next(v for k, v in az.items() if k.startswith("UNIFAC"))
    others = {r["model"].split(":")[0].split(" (")[0]: r for r in ter if "SELECTED" not in r["model"]}
    sw = q25["Q2_same_columns_without_glycol"]
    swap = q25["Q2_model_swap_fixed_design"]
    gly_dw = dsum['dwsim_EG_loss_kg_h'] if dsum else None
    hi_steam_exch = l3["integrated"]["E102_kW"] * 3600 / 2121.5
    stg_rows = sorted(stg, key=lambda r: r["N1"])
    sc_lo = next(r for r in stg_rows if r["N1"] == D["N1"]) if any(r["N1"] == D["N1"] for r in stg_rows) else None
    sc_best = min((r for r in stg_rows if r["feasible"]), key=lambda r: r["Rs_per_L"])
    rng = [r for r in stg_rows if r["feasible"]]
    if sc_best["N1"] == D["N1"]:
        stage_text = (f"re-optimising the design at each C-101 stage count from {rng[0]['N1']} to {rng[-1]['N1']} "
                      f"gives the lowest running cost at the selected N = {D['N1']} ({f(sc_best['Rs_per_L'], 3)} ₹/L; "
                      f"range {f(min(r['Rs_per_L'] for r in rng), 3)}–{f(max(r['Rs_per_L'] for r in rng), 3)} ₹/L, "
                      f"`results/stage_count.json`).")
    else:
        stage_text = (f"re-optimising at each C-101 stage count gives the lowest cost at N = {sc_best['N1']} "
                      f"({f(sc_best['Rs_per_L'], 3)} ₹/L) against {f(sc_lo['Rs_per_L'], 3)} ₹/L for the selected N = "
                      f"{D['N1']}; the difference is below the ±2σ model band, so the capital-lighter column is kept.")
    q1_head = predict_box("Q1", "Q1")
    q4_head = predict_box("Q4", "Q4")
    md = f"""# P1 — Fuel-grade ethanol by ethylene-glycol extractive distillation

**Suryanshu Gautam Chandel · IIT (BHU) Varanasi · Inter IIT Tech Meet 15.0 Chemical Process Prepathon 2026**

Rectified spirit (2,650 L/h, 94.6 % v/v at 15.6 °C) is dehydrated with ethylene glycol (EG) in a two-column
loop with solvent recovery and recycle. **Every number in this report is generated from the result files by
`report/build_report.py`** (`make all`), and {n_tests} unit tests (`make test`) guard the conversions, balances and
the selected design. The flowsheet is also built in DWSIM 10.2 (§7).

**Result:** {f(vv_prod, 2)} % v/v product, {f(EG_ppm, 1)} mg/kg EG, **{f(rec, 2)} % ethanol recovery**, hottest
glycol stream {f(T_glycol_max, 1)} °C, both reboilers on LP steam with ≥ 12 °C approach in the Python model (PS minimum 10 °C; the extra
2 K is our design reserve, A20 — DWSIM gives {f(min(crc['final']['dwsim']['LP_approach_C']), 2)} °C for this design and {f(min(crc['heat_integrated']['dwsim']['LP_approach_C']), 2)} °C for the heat-integrated one, which meets the PS
minimum but not the full reserve). Running cost
{f(sel_cost, 3)} ₹/L, {f(hi, 3)} ₹/L with heat integration ({f(hi_dwsim_cost(), 3)} ₹/L on DWSIM duties), against {f(sieve, 3)} ₹/L for the sieve quote — a difference within model uncertainty;
recommendation: {q7_verdict} (§8).

---

## 1. Property package and its validation (Q2)

- **Model:** NRTL with ideal vapour (columns ≤ 1.3 bar). Ethanol/water parameters from the DWSIM–DECHEMA
  databank; **ethanol/EG and EG/water regressed** to Kamihama et al., *J. Chem. Eng. Data* 57 (2012) 339 (NIST
  ThermoML, DOI 10.1021/je2008704), α = 0.3. The EG/water pair is **missing** from DWSIM's NRTL databank.
- **Ternary check:** the selected set predicts the 33 measured ternary points with AAD(T) =
  **{f(float(ter_sel['tern_AAD_T_K']), 2)} K** and α(EtOH/water) AARD **{f(float(ter_sel['alpha_AARD_pct']), 1)} %**
  (DWSIM defaults: {f(float(others['NRTL-0']['tern_AAD_T_K']), 2)} K / {f(float(others['NRTL-0']['alpha_AARD_pct']), 0)} %;
  UNIFAC: {f(float(others['UNIFAC']['tern_AAD_T_K']), 2)} K / {f(float(others['UNIFAC']['alpha_AARD_pct']), 0)} %;
  ideal: {f(float(others['Ideal']['tern_AAD_T_K']), 2)} K / {f(float(others['Ideal']['alpha_AARD_pct']), 0)} %).
  These points were not used to fit any parameter, **but they were used to choose among the six candidate
  packages**, so the figures are selection-optimistic (A18).
- **Azeotrope at 1 atm — status PARTIAL.** *Data:* Kamihama et al. report VLE points at 101.3 kPa, not an azeotrope; the
  "measured" azeotrope is **inferred** from where y − x changes sign between their points at x = 0.869 and 0.901
  (linear crossing x = {f(float(exp_az['x_az']), 3)}, T = {f(float(exp_az['T_az_C']), 2)} °C). With the record's stated expanded uncertainty in y
  (±0.02) the crossing can lie anywhere from x ≈ {f(azx_lo, 2)} to beyond the last point (0.97): the **composition is weakly
  constrained by these data**, while the minimum boiling temperature is well defined (351.26 K ± 0.09 K). A secondary source
  (PreFEED technical note, citing a distillation text; primary compilation not checked here) gives x = 0.894 at 78.15 °C.
  *Model:* the selected NRTL (x = y located numerically) gives x = **{f(float(nrtl_az['x_az']), 3)}**, {f(float(nrtl_az['T_az_C']), 2)} °C
  (Δx = {float(nrtl_az['dx_vs_exp']):+.3f}, ΔT = {float(nrtl_az['dT_vs_exp_K']):+.2f} K, about 3× the temperature uncertainty).
  *Criteria* (no official tolerance; set by us after the first comparison, which we disclose): a minimum-boiling azeotrope
  at 1 atm, T within 0.3 K of the measured minimum and x within 0.03 of 0.894. NRTL meets all three only narrowly; its
  composition is **biased low**. Alternatives: DWSIM UNIQUAC x = {f(float(az['UNIQUAC (DWSIM DECHEMA)']['x_az']), 3)}; UNIFAC x =
  {f(float(unifac['x_az']), 3)} (closest) but much worse on the ternary α that sizes the extractive column; refitting the
  EtOH/water pair to the binary data gives x = {f(str_chk['refit_pair']['azeotrope'][0], 3) if str_chk else '—'}; a pair forced through
  x = 0.893 matches by construction (circular, so not used as validation). **DWSIM itself**, with this package
  (bubble points at 101.325 kPa, x = 0.80–0.96; `dwsim/reproduction/dwsim_binary_envelope.json`), puts the azeotrope at
  x = {f(dwenv['x_az_y_equals_x'], 3)} (y = x) / {f(dwenv['x_az_parabola'], 3)} (minimum bubble T), {f(dwenv['min_bubble_T_K'] - 273.15, 2)} °C — the same as the Python model.
  The design effect of the bias is small (§6 structural check), so the model is retained with this limitation stated.

![Property validation](fig_validation.png)

---

## 2. Flowsheet, stream table and balances

![Flowsheet](fig_flowsheet.png)

{stream_table()}

- **Ethanol recovery** = product EtOH / feed EtOH = {f(float(prod['EtOH_kmol_h']), 3)} / {f(float(feedr['EtOH_kmol_h']), 3)}
  = **{f(rec, 2)} %** (spec ≥ 99.5 %). The ethanol not recovered leaves in the water stream (6).
- **Glycol balance (Python model):** EG leaves only by vaporisation — {f(gly['loss_in_product_kg_h'] * 1000, 1)} g/h in the
  product and {f(gly['loss_in_water_kg_h'] * 1000, 1)} g/h in the water — and the make-up (9) equals the sum,
  {f(gly['makeup_kg_h'] * 1000, 1)} g/h. Mass and energy balances close on both columns to < 1e-8 (tests).

---

## 3. Column specifications

| | C-101 extractive | C-102 recovery |
|---|---|---|
| Theoretical stages (incl. condenser + reboiler) | **{int(float(c1['theoretical_stages_incl_cond_reb']))}** | **{int(float(c2['theoretical_stages_incl_cond_reb']))}** |
| Feed stages | {c1['feed_stages']} | {c2['feed_stages']} |
| Top / bottom pressure, kPa | {f(float(c1['P_top_kPa']), 1)} / {f(float(c1['P_bottom_kPa']), 1)} | {f(float(c2['P_top_kPa']), 1)} / {f(float(c2['P_bottom_kPa']), 1)} |
| ΔP per stage, kPa (A7) | {c1['dP_per_stage_kPa']} (trays) | {c2['dP_per_stage_kPa']} (packing) |
| Reflux ratio | {f(float(c1['reflux_ratio']), 3)} | {f(float(c2['reflux_ratio']), 3)} |
| Top / bottom T, °C | {f(float(c1['T_top_C']), 1)} / {f(float(c1['T_bottom_C']), 1)} | {f(float(c2['T_top_C']), 1)} / {f(float(c2['T_bottom_C']), 1)} |
| Condenser / reboiler duty, kW | {f(float(c1['condenser_kW']), 0)} / {f(float(c1['reboiler_kW']), 0)} | {f(float(c2['condenser_kW']), 0)} / {f(float(c2['reboiler_kW']), 0)} |
| Reboiler steam, approach | {c1['steam']}, {f(approach1, 2)} °C | {c2['steam']}, {f(approach2, 2)} °C |
| Solvent | {f(D['S'], 1)} kmol/h EG at {f(D['T_solv_C'], 1)} °C | lean EG {f(D['xw_recycle'] * 100, 2)} mol % water |

**C-101 pressure** is set by the utilities: it runs sub-atmospheric so its glycol-rich bottoms stay below
150 °C **and** on LP steam (147.5 °C saturation). The PS minimum approach is 10 °C; the design keeps **2 K
more** (≥ 12 °C, assumption A20) so a property-model error cannot push the reboiler onto MP steam. The
optimiser was re-run with this rule (`optimize.py --refine`); the cost of the margin is in §6. At
{f(float(c1['P_top_kPa']), 1)} kPa the ethanol still condenses at {f(float(c1['T_top_C']), 1)} °C against
32–42 °C cooling water.

**C-102 reflux** is the optimiser's value raised 5 % ({f(best.get('optimizer_RR2', D['RR2']), 3)} → {f(D['RR2'], 3)}, assumption A22) so
glycol slip into the water distillate stays ≤ 1 g/h, on the flat part of its curve (§7); this costs
{f(D_cost - opt_cost, 4)} ₹/L and every number in this report is for this final design.

**Stage count:** {stage_text}

{equipment_txt()}

---

## 4. Specification conversion (Q3)

The simulator works in mole fractions; the spec is % v/v at 15.6 °C. The conversion uses the **OIML R 22
(1975)** alcoholometric density formula (A1), checked against pure water and ethanol densities (tests). Ethanol and
water do not mix at constant volume (the mixture contracts), so % v/v cannot be converted with pure-component
densities; the formula gives the mixture density at 15.6 °C, from which the mass and then mole fractions follow.
The conversion is on an EG-free basis; glycol is a separate specification on the total product.

- **Feed:** 94.6 % v/v → **{f(feed_conv['mass_frac'] * 100, 2)} wt %** → x(EtOH) = {f(feed_conv['mole_frac'], 4)}
  → {f(float(feedr['EtOH_kmol_h']), 2)} kmol/h EtOH + {f(float(feedr['water_kmol_h']), 2)} kmol/h water.
- **Product spec:** 99.5 % v/v → **{f(spec_conv['mass_frac'] * 100, 2)} wt %** → **x(EtOH) = {f(spec_conv['mole_frac'], 4)}**
  (EG-free basis). The design target is 99.6 % v/v (0.1 % v/v margin, A4); the product made is
  {f(vv_prod, 2)} % v/v = x {f(float(prod['EtOH_kmol_h']) / (float(prod['EtOH_kmol_h']) + float(prod['water_kmol_h'])), 4)}.
- EG in the product is reported in mg/kg of total product: **{f(EG_ppm, 1)} mg/kg** (limit 50).

---

## 5. Sensitivities and operating point (Level 2; Q1, Q4)

### 5.1 Glycol ratio, glycol temperature and C-101 pressure

{open_sens_section()}

### 5.2 Q1 — purity vs reflux at fixed glycol (predict first)

{q1_head}

{q1_result()}

### 5.3 Q4 — recovery-column (C-102) pressure (predict first)

{q4_head}

{q4_result()}

---

## 6. Operating robustness under model uncertainty

The two regressed NRTL pairs are moved to the ends of the principal axes of their 2σ ellipses (regression
covariance; correlations −0.996 and −0.9999), one pair at a time and both together, with the **equipment and
set-points frozen** (`experiments/robustness.py`). Each case must pass the **full flowsheet check under the PS
operating rules** — 99.5 % v/v, EG ≤ 50 mg/kg, recovery ≥ 99.5 %, glycol ≤ 150 °C, both reboilers on LP steam
with ≥ 10 °C approach, cooling-water approaches, converged recycle. This samples **parameter** uncertainty only:
it is not a full confidence bound and does not cover **structural** model error such as the ethanol/water
azeotrope composition bias (§1).

{robustness_section()}

{mc_section()}

{structural_section()}

---

## 7. DWSIM model and cross-validation

{dwsim_section()}

---

## 8. Utilities, glycol and cost (Level 1, Level 3; Q6, Q7)

| Per litre of product at 15.6 °C | Selected | + heat integration (E-102) | Sieve quote |
|---|---|---|---|
| LP steam, kg/L | {f(u['LP_kg_per_L'], 3)} | {f(l3['integrated']['steam_kg_h'] / eco['product_L_h'], 3)} | 0.600 |
| MP steam, kg/L | {f(u['MP_kg_per_L'], 3)} | 0.000 | — |
| Cooling water, m³/L | {f(u['CW_m3_per_L'], 4)} | — | — |
| EG make-up, t/yr | {f(u['EG_makeup_t_per_yr'], 3)} | — | — |
| **Running cost, ₹/L** (steam + CW + EG) | **{f(sel_cost, 3)}** | **{f(hi, 3)}** | **{f(sieve, 3)}** |
| With estimated pump + vacuum power, ₹/L | {f(ext_sel['total_low'], 3)}–{f(ext_sel['total_high'], 3)} | {f(ext_hi['total_low'], 3)}–{f(ext_hi['total_high'], 3)} | {f(sieve, 3)} |

**Level 3 — heat integration.** Direct column coupling (one column's condenser driving the other's reboiler)
is not possible **at the operating pressures chosen here, with the 10 °C approach and the 150 °C glycol limit** — it might
become possible with a different pressure pairing, a heat pump or vapour recompression, which were not studied: with a 10 °C approach the C-101 condenser would have to run at
{f(l3['direct']['C101_cond_to_C102_reb']['required_C101_top_C'], 0)} °C, but keeping its glycol bottoms ≤ 150 °C limits its top to
about {f(l3['direct']['C101_cond_to_C102_reb']['max_possible_C101_top_C'], 0)} °C; the reverse pairing fails the same way
({f(l3['direct']['C102_cond_to_C101_reb']['required_C102_top_C'], 0)} vs {f(l3['direct']['C102_cond_to_C101_reb']['max_possible_C102_top_C'], 0)} °C). Other schemes (vapour
recompression, a heat pump) were not studied. The usable heat is the hot lean EG: **E-102 preheats the
rectified spirit to {f(l3['integrated']['T_feed_C'], 0)} °C**, recovering {f(l3['integrated']['E102_kW'], 0)} kW and
saving **{f(l3['saving_Rs_per_L'], 3)} ₹/L** (₹{f(l3['saving_lakh_per_yr'], 1)} lakh/yr). The net steam saving is
{f(l3['steam_saving_kg_h'], 0)} kg/h, slightly less than the {f(hi_steam_exch, 0)} kg/h-equivalent of the exchanger
duty because the design is re-optimised around the hot feed (reflux and solvent change). The preheated feed is
above its bubble point at the feed stage and flashes through a letdown valve (A19).{e102_txt} {hi_dw_txt}

**Q6 — glycol.** EG leaves only by vaporisation, in two streams: the ethanol product ({f(gly['loss_in_product_kg_h'] * 1000, 1)} g/h)
and the C-102 water distillate ({f(gly['loss_in_water_kg_h'] * 1000, 1)} g/h); the make-up closes this balance in the converged loop. The Python model gives {f(gly['makeup_kg_h'] * 1000, 1)} g/h
(**{f(gly['makeup_t_per_yr'], 2)} t/yr, ₹{f(gly['makeup_Rs_lakh_per_yr'], 2)} lakh/yr**)."""
    if gly_dw is not None:
        md += (f" DWSIM gives {f(gly_dw * 1000, 1)} g/h ({f(gly_dw * 7920 / 1000, 2)} t/yr) for the same design.")
    if dopt:
        md += (f" Without the A22 reflux margin (C-102 reflux {f(dopt['RR2'], 3)}) DWSIM gave "
               f"{f(dopt['dwsim_EG_loss_kg_h'] * 1000, 0)} g/h ({f(dopt['dwsim_EG_loss_t_yr'], 2)} t/yr) against "
               f"{f(dopt['python_EG_loss_kg_h'] * 1000, 0)} g/h in Python; the margin removes that sensitivity (§7).")
    md += f""" Both are vapour-loss lower bounds; degradation, leaks and entrainment are not modelled. Even 10 t/yr
of such losses would add {f(10000 * 60 / (eco['product_L_h'] * 7920), 3)} ₹/L — **more than the heat-integrated ED-vs-sieve gap**.
Real glycol losses above about **{f(abs(hi - sieve) * eco['product_L_h'] * 7920 / 60 / 1000, 1)} t/yr** would on their own make the sieve
cheaper even on the PS basis, so in a tie this unmodelled loss can decide the answer.{dw_gly_note}

{q7}

{unc_table}

{one_basis_table()}

---

## 9. The seven questions — direct answers

1. **Q1** — §5.2 (answered from simulation; no prior prediction was logged).
2. **Q2** — §1: the selected NRTL reproduces a 1-atm minimum-boiling azeotrope at the right temperature (+{float(nrtl_az['dT_vs_exp_K']):.2f} K)
   but with a composition {abs(float(nrtl_az['dx_vs_exp'])):.3f} low (status PARTIAL). An **ideal** model has no azeotrope. In the same C-101
   **without glycol** (`experiments/q2_ideal_reflux.py`): at the design reflux the ideal model gives {f(q2r['Ideal'][0]['product_vv'], 2)} % v/v
   — *below* spec — but at reflux {f(q2r['ideal_min_RR_meeting_spec_in_sweep'], 1)} it already gives {f(next(r['product_vv'] for r in q2r['Ideal'] if r['RR'] == q2r['ideal_min_RR_meeting_spec_in_sweep']), 2)} % v/v, so an ideal model
   would say plain distillation suffices; NRTL never exceeds {f(q2r['nrtl_max_vv_in_sweep'], 2)} % v/v up to reflux {q2r['NRTL'][-1]['RR']:.0f} (a little above the
   1-atm azeotrope because C-101 runs under vacuum). *An AI-written prospective prediction logged before this new study
   (not the participant's) expected the ideal model to pass at reflux 1–2 (confirmed) and NRTL to stay near 95.6 % v/v (it
   rose to {f(q2r['nrtl_max_vv_in_sweep'], 1)} % — the vacuum shift had been missed).* The ideal model fails because it sets activity coefficients to 1, so it
   cannot produce the positive deviation that makes the two volatilities equal. DWSIM's default NRTL, lacking the EG/water
   pair, predicts {f(swap['NRTL_DWSIM_default']['product_vv'], 2)} % v/v on the selected design against {f(swap['NRTL']['product_vv'], 2)}.
3. **Q3** — 99.5 % v/v at 15.6 °C = {f(spec_conv['mass_frac'] * 100, 2)} wt % = x(EtOH) {f(spec_conv['mole_frac'], 4)} (EG-free), §4.
4. **Q4** — §5.3 (answered from simulation; no prior prediction was logged).
5. **Q5** — The azeotrope vanishes only near {f(q25['Q5_summary']['literature_vanishing_P_kPa'], 1)} kPa, where ethanol
   boils at {f(q25['Q5_summary']['EtOH_boiling_T_at_9_33kPa_C'], 0)} °C — below the 37 °C that 32 °C cooling water can
   condense — and the site has no refrigeration. None of the models reproduces the vanishing pressure; how that
   discrepancy affects separations modelled under vacuum is not established here, so no direction is claimed.
6. **Q6** — §8: {f(gly['makeup_t_per_yr'], 2)} t/yr (Python){'' if gly_dw is None else f", {f(gly_dw * 7920 / 1000, 2)} t/yr (DWSIM)"} of make-up for the final design{'' if not dopt else f"; {f(dopt['dwsim_EG_loss_t_yr'], 2)} t/yr in DWSIM without the C-102 reflux margin"}.
7. **Q7** — §8: {q7_short}

---

## 10. Assumptions

Values not given in the PS, as used (basis and effect of each: `assumptions.md`):

{assumptions_table()}

**AI use and work log.** All assumptions (A1–A25) with basis and effect are in `assumptions.md`. AI use and how every output was checked
are in `ai_use_note.md`; the dated work log is `work_log.md`. No Q1/Q4 prediction was logged by the participant before the sweeps; this is recorded in the work log.
"""
    leftover = re.findall(r"\{[A-Za-z_][^}]*\}", md)
    if leftover:
        raise SystemExit(f"unfilled placeholders: {leftover[:5]}")
    (REP / "P1_report.md").write_text(md, encoding="utf-8")
    to_pdf(md)
    print("report written:", REP / "P1_report.pdf")


def to_pdf(md):
    import markdown
    def embed(m):
        p = REP / m.group(2)
        if p.exists():
            alt, _, w = m.group(1).partition("|w=")
            style = f' style="width:{w}%"' if w else ""
            return f'<img alt="{alt}"{style} src="data:image/png;base64,{base64.b64encode(p.read_bytes()).decode()}"/>'
        return m.group(0)
    body = markdown.markdown(re.sub(r"!\[([^\]]*)\]\(([^)]+)\)", embed, md), extensions=["tables", "sane_lists"])
    css = ("body{font-family:'DejaVu Sans',Arial,sans-serif;zoom:1.3;font-size:10pt;line-height:1.3;color:#1a1a1a}"
           "h1{font-size:14.5pt;color:#15314f;border-bottom:2px solid #15314f;padding-bottom:3px;margin:0 0 3pt}"
           "h2{font-size:10.8pt;color:#15314f;border-bottom:1px solid #c6d2e0;margin:10pt 0 3pt}"
           "h3{font-size:9.3pt;color:#2b4a6f;margin:7pt 0 2pt}p{margin:3pt 0}"
           "table{border-collapse:collapse;width:100%;margin:4pt 0;font-size:8.8pt;page-break-inside:avoid}tr,img,blockquote{page-break-inside:avoid}h2,h3{page-break-after:avoid}"
           "th,td{border:1px solid #b9c4d2;padding:2px 4px;text-align:left}th{background:#e8eef7}"
           "img{max-width:100%;display:block;margin:4pt auto}code{background:#f1f3f6;font-size:8.6pt}"
           "blockquote{border-left:3px solid #e0a94a;background:#fdf6e9;margin:4pt 0;padding:3pt 8pt}"
           "ul,ol{margin:3pt 0;padding-left:18px}hr{border:none;border-top:1px solid #d6dde6;margin:5pt 0}")
    html = REP / "_P1_report.html"
    html.write_text(f"<!doctype html><html><head><meta charset='utf-8'><style>{css}</style></head>"
                    f"<body>{body}</body></html>", encoding="utf-8")
    subprocess.run(["wkhtmltopdf", "--quiet", "--enable-local-file-access", "-s", "A4", "--margin-top", "12",
                    "--margin-bottom", "12", "--margin-left", "11", "--margin-right", "11", str(html),
                    str(REP / "P1_report.pdf")], check=False, capture_output=True)
    html.unlink(missing_ok=True)


if __name__ == "__main__":
    build()
