"""Executable checks for P1 (run: python -m pytest -q tests)."""
import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "validation")]

import spec_conversion as sc        # noqa: E402
import thermo_models as tm          # noqa: E402
import utilities as ut              # noqa: E402


# ---------------------------------------------------------------- unit conversions
def test_oiml_pure_component_densities():
    assert sc.rho_oiml(0.0, 20.0) == pytest.approx(998.2012, abs=1e-3)
    assert sc.rho_oiml(1.0, 20.0) == pytest.approx(789.24, abs=0.01)


def test_vv_roundtrip_and_nonideal_volume():
    for vv in (90.0, 94.6, 99.5, 99.9):
        p = sc.mass_from_vv(vv)
        assert sc.vv_from_mass(p) == pytest.approx(vv, abs=1e-9)
    # volume fraction is not mole fraction (the PS trap)
    assert sc.convert(94.6)["mole_frac"] < 0.82


def test_feed_conversion_values():
    f = sc.volumetric_flow_to_molar(2650.0, 94.6)
    assert f["mass_frac"] == pytest.approx(0.9186, abs=2e-4)
    assert f["total_kmol_h"] == pytest.approx(52.94, abs=0.02)
    assert sc.convert(99.5)["mole_frac"] == pytest.approx(0.9793, abs=2e-4)


def test_steam_levels():
    assert ut.LP["P_bar_abs"] == pytest.approx(3.5 * 0.981 + 1.01325)
    assert ut.LP["T_sat_C"] == pytest.approx(147.5, abs=0.2)
    assert ut.MP["T_sat_C"] == pytest.approx(183.3, abs=0.2)
    # PS rule (10 degC approach) with the design margin switched off ...
    keep = ut.STEAM_MARGIN_K
    try:
        ut.STEAM_MARGIN_K = 0.0
        assert ut.steam_for(137.0, 100)["level"] == "LP"
        assert ut.steam_for(140.0, 100)["level"] == "MP"
        assert ut.steam_for(175.0, 100) is None
        # ... and with the 2 K design margin (A20): LP only up to 135.5 degC
        ut.STEAM_MARGIN_K = 2.0
        assert ut.steam_for(135.4, 100)["level"] == "LP"
        assert ut.steam_for(136.0, 100)["level"] == "MP"
    finally:
        ut.STEAM_MARGIN_K = keep


def test_cw_rules():
    c = ut.cw_for(1000.0, 78.0, 78.0)
    assert c["T_return_C"] == 42.0
    assert c["m3_h"] == pytest.approx(1000 * 3600 / (4.18 * 10) / 995, rel=1e-9)
    assert ut.cw_for(100.0, 36.0, 36.0) is None          # cannot condense below 37 degC with 32 degC CW


def test_annualisation():
    assert ut.HOURS == 7920


# ---------------------------------------------------------------- thermodynamics
def test_nrtl_matches_symmetric_limit():
    m = tm.make_nrtl({(0, 1): (0.0, 0.0, 0.3)}, n=2)
    assert np.allclose(m.gammas(350.0, [0.4, 0.6]), 1.0)


def test_vectorised_models_agree_with_scalar():
    m = tm.make_nrtl({(0, 1): tm.DWSIM_NRTL[(0, 1)], (0, 2): tm.DWSIM_NRTL[(0, 2)], (2, 1): (-310.0, 262.0, 0.3)})
    X = np.array([[0.2, 0.3, 0.5], [0.8, 0.15, 0.05]])
    T = np.array([360.0, 352.0])
    g = tm.gammas_vec(m, T, X)
    for i in range(2):
        assert np.allclose(g[i], m.gammas(T[i], X[i]), rtol=1e-12)
    u = tm.make_uniquac({(0, 1): tm.DWSIM_UNIQUAC[(0, 1)]}, n=3)
    gu = tm.gammas_vec(u, T, X)
    for i in range(2):
        assert np.allclose(gu[i], u.gammas(T[i], X[i]), rtol=1e-12)


def test_azeotrope_values_documented():
    # Pin the azeotrope results, including the SELECTED NRTL's known composition miss, so the README
    # numbers cannot silently drift. The minimum-boiling T is matched well (< 0.5 K); the composition
    # is off by ~0.026 mole fraction (documented limitation, not hidden behind a loose band).
    import pandas as pd
    t = pd.read_csv(ROOT / "results" / "azeotrope_table.csv")
    nrtl = t[t.model.str.startswith("NRTL")].iloc[0]
    assert abs(nrtl.dT_vs_exp_K) < 0.5
    assert -0.04 < nrtl.dx_vs_exp < -0.015            # the real EtOH/water azeotrope miss, pinned
    unifac = t[t.model.str.startswith("UNIFAC")].iloc[0]
    assert abs(unifac.dx_vs_exp) < abs(nrtl.dx_vs_exp)   # UNIFAC is closer on the BINARY azeotrope
    assert np.isnan(t[t.model.str.startswith("Ideal")].iloc[0].x_az)   # ideal model: no azeotrope


def test_oiml_density_anchor_and_margin():
    # Density is the OIML R22 international standard (uncertainty ~1e-6 rho), so it is not the binding
    # uncertainty on the product spec. Anchor the formula at 15.6 degC and show the 0.1 % v/v design
    # margin exists for the THERMODYNAMIC-MODEL error, not density: a 0.13 % error in rho_EtOH would move
    # the product only ~0.13 % v/v, whereas the +/-2sigma model band keeps every re-optimised design on spec.
    assert sc.rho_oiml(1.0, 15.6) == pytest.approx(792.99, abs=0.1)     # ethanol, 15.6 degC
    assert sc.rho_oiml(0.0, 15.6) == pytest.approx(999.00, abs=0.1)     # water, 15.6 degC
    vv0 = sc.vv_from_mass(0.9917)
    vv1 = 100 * 0.9917 * sc.rho_oiml(0.9917, 15.6) / (sc.rho_oiml(1.0, 15.6) * 1.0013)
    assert abs(vv0 - vv1) < 0.2                                          # density sensitivity is small


def test_ternary_prediction_quality():
    import pandas as pd
    t = pd.read_csv(ROOT / "results" / "ternary_validation_summary.csv")
    sel = t[t.model.str.contains("SELECTED")].iloc[0]
    assert sel.tern_AAD_T_K < 0.5 and sel.alpha_AARD_pct < 6


# ---------------------------------------------------------------- column & flowsheet
@pytest.fixture(scope="module")
def best():
    p = ROOT / "results" / "opt_best.json"
    if not p.exists():
        pytest.skip("optimisation not run yet")
    from flowsheet import Design, simulate
    d = json.load(open(p))["design"]
    return simulate(Design(**d))


def test_flowsheet_converged_and_balances(best):
    assert best["ok"]
    for c in ("C101", "C102"):
        assert best[c]["mass_balance_error"] < 1e-8
        assert abs(best[c]["energy_balance_error_kW"]) < 1e-6
        assert best[c]["residual"] < 1e-6
    assert best["recycle_final_change"] < 1e-6


def test_best_design_meets_every_constraint(best):
    assert best["feasible"]
    assert best["product_vv"] >= 99.5
    assert best["product_EG_ppm"] <= 50
    assert best["recovery"] >= 0.995
    assert max(best["T_glycol_streams"].values()) <= 150.0 + 1e-9
    # both reboilers on LP steam with the 2 K design margin over the 10 degC rule
    assert best["steam_C101"]["level"] == "LP" and best["steam_C101"]["approach_C"] >= 12.0 - 1e-9
    assert best["steam_C102"]["level"] == "LP" and best["steam_C102"]["approach_C"] >= 12.0 - 1e-9


def test_glycol_makeup_equals_losses():
    # steady state: make-up EG = EG leaving in product (3) + water distillate (6), from the stream table
    import csv
    p = ROOT / "results" / "stream_table_selected.csv"
    if not p.exists():
        pytest.skip("tables not built yet")
    st = {r["stream"].split()[0]: r for r in csv.DictReader(open(p))}
    out = float(st["3"]["EG_kmol_h"]) + float(st["6"]["EG_kmol_h"])
    assert float(st["9"]["EG_kmol_h"]) == pytest.approx(out, rel=1e-6)


def test_robustness_study():
    p = ROOT / "results" / "robustness.json"
    if not p.exists():
        pytest.skip("robustness study not run yet")
    r = json.load(open(p))
    for c in r["cases"]:
        if c["case"].startswith("nominal"):
            assert c["meets_spec"]
        assert c.get("ok", False)
        assert c["vv"] >= 99.0 and c["EG_ppm"] <= 50


def test_overall_component_balance(best):
    from flowsheet import F_ETOH, F_WATER
    c1, c2 = best["_c1"].result, best["_c2"].result
    out = c1["D"] + c2["D"]
    # ethanol and water in = out (EG loop closed by make-up)
    assert out[0] == pytest.approx(F_ETOH, rel=1e-7)
    assert out[1] == pytest.approx(F_WATER, rel=1e-6)


def test_deterministic(best):
    from flowsheet import Design, simulate
    d = json.load(open(ROOT / "results" / "opt_best.json"))["design"]
    again = simulate(Design(**d))
    assert again["cost"]["Rs_per_L"] == pytest.approx(best["cost"]["Rs_per_L"], rel=1e-9)


def test_recycle_exhaustion_is_rejected():
    # regression: a run that stops on the iteration limit must not be accepted as feasible
    p = ROOT / "results" / "opt_best.json"
    if not p.exists():
        pytest.skip("optimisation not run yet")
    from flowsheet import Design, simulate
    o = simulate(Design(**json.load(open(p))["design"]), max_recycle_iter=1)
    assert o["recycle_final_change"] > 1e-7
    assert not o["recycle_converged"] and not o["feasible"]
    o = simulate(Design(**json.load(open(p))["design"]))
    assert o["recycle_converged"] and o["feasible"]


def test_structural_alternatives_keep_spec():
    p = ROOT / "results" / "structural_check.json"
    if not p.exists():
        pytest.skip("structural check not run")
    r = json.load(open(p))
    assert abs(r["azeotrope_matched_pair"]["azeotrope"][0] - 0.8946) < 0.005
    for k in ("selected_pair", "refit_pair", "azeotrope_matched_pair"):
        assert r[k]["design"]["feasible"] and r[k]["design"]["vv"] >= 99.5


def test_dwsim_closed_loop_matches_python():
    import csv
    p = ROOT / "results" / "dwsim_selected_summary.json"
    if not p.exists():
        pytest.skip("no DWSIM run for the selected design")
    s = json.load(open(p))
    assert s["basis_step"] == "C" and s["recycle_converged"] and not s["errors"]
    assert abs(s["glycol_balance"]["imbalance_g_h"]) < 0.05 * s["glycol_balance"]["eg_out_g_h"]
    rows = {r["quantity"]: float(r["rel_diff_pct"]) for r in csv.DictReader(open(ROOT / "results" / "dwsim_vs_python.csv"))}
    assert all(abs(v) < 1.0 for k, v in rows.items() if "duty" in k)
    assert abs(rows["Product x(ethanol)"]) < 0.1


def test_glycol_slip_explained_and_fixed():
    p = ROOT / "results" / "glycol_slip_check.json"
    if not p.exists():
        pytest.skip("glycol slip check not run")
    r = json.load(open(p))
    assert 1.0 < r["psat_factor_reproducing_dwsim"] < 1.03          # a ~1 % EG volatility shift reproduces DWSIM
    m = {(x["psat_factor"], x["change"]): x for x in r["mitigation"]}
    for f in (1.0, 1.02):                                              # +5 % C-102 reflux holds the slip down
        assert m[(f, "RR2 x1.05")]["feasible"] and m[(f, "RR2 x1.05")]["EG_D2_g_h"] < 5.0


def test_final_design_carries_reflux_margin():
    b = json.load(open(ROOT / "results" / "opt_best.json"))
    if not b.get("finalised"):
        pytest.skip("finalise_design.py not run")
    o = json.load(open(ROOT / "results" / "opt_best_optimizer.json"))
    assert abs(b["design"]["RR2"] / o["design"]["RR2"] - 1.05) < 1e-9
    assert b["result"]["feasible"] and b["result"]["EG_loss_D2_kg_h"] <= 1e-3      # A22: slip <= 1 g/h
    assert b["result"]["cost"]["Rs_per_L"] - o["result"]["cost"]["Rs_per_L"] < 0.01


def test_dwsim_nrtl_targets_rekeyed_and_mismatch_detected():
    sys.path.insert(0, str(ROOT / "dwsim"))
    import nrtl_params as NP
    d = json.load(open(ROOT / "dwsim" / "design_for_dwsim.json"))
    t = NP.target_pairs(d["nrtl_pairs"])
    assert t["Water/Ethylene glycol"] == pytest.approx([262.1809, -310.4497, 0.3], abs=1e-4)   # EG/W re-keyed, swapped
    assert t["Ethanol/Ethylene glycol"] == pytest.approx([390.3655, 78.9366, 0.3], abs=1e-4)
    assert t["Ethanol/Water"] == pytest.approx([-57.9601, 1241.7396, 0.2937], abs=1e-4)
    assert NP.mismatches(dict(t), t) == []
    bad = dict(t); bad["Ethanol/Ethylene glycol"] = [1644.0484, -203.7691, 0.3704]             # DWSIM databank fall-back
    assert NP.mismatches(bad, t)
    rev = dict(t); rev["Ethylene glycol/Water"] = [-310.4497, 262.1809, 0.3]
    assert any("reverse-keyed" in m for m in NP.mismatches(rev, t))
    assert NP.mismatches({k: v for k, v in t.items() if k != "Water/Ethylene glycol"}, t)       # missing pair


def test_joint_sampling_reproducible_and_frozen_design(tmp_path):
    sys.path.insert(0, str(ROOT / "experiments"))
    import mc_fixed_design as mc
    a = mc.sample_pairs(5, 7); b = mc.sample_pairs(5, 7)
    assert np.allclose(a[2], b[2]) and np.allclose(a[3], b[3])
    big = mc.sample_pairs(4000, 1)
    cov = np.cov(big[2].T)
    ref = np.array(json.load(open(ROOT / "results" / "etoh_eg_fit.json"))["covariance_A12_A21"])
    assert np.allclose(cov, ref, rtol=0.15)                       # samples follow the regression covariance
    import flowsheet, utilities
    keep = (list(flowsheet.ETOH_EG_FIT), utilities.STEAM_MARGIN_K)
    r = mc.run(n=2, seed=3, out_path=tmp_path / "mc.json")
    assert r["n"] == 2 and r["design_RR2"] == json.load(open(ROOT / "results" / "opt_best.json"))["design"]["RR2"]
    assert list(flowsheet.ETOH_EG_FIT) == keep[0] and utilities.STEAM_MARGIN_K == keep[1]   # globals restored


def test_dwsim_reproduction_evidence_matches_targets():
    """Archived DWSIM run of reproduce_dwsim.py: every pair read back after re-application equals the targets computed
    here from the design file, DWSIM's NRTL gammas match the Python model, and both files solved."""
    p = ROOT / "dwsim" / "reproduction" / "reproduce_dwsim.json"
    if not p.exists():
        pytest.skip("DWSIM reproduction not run (needs Windows + DWSIM)")
    sys.path.insert(0, str(ROOT / "dwsim"))
    import nrtl_params as NP
    t = NP.target_pairs(json.load(open(ROOT / "dwsim" / "design_for_dwsim.json"))["nrtl_pairs"])
    r = json.load(open(p))
    assert r.get("all_passed", r.get("all_solved")) and len(r["runs"]) == 2
    for run in r["runs"]:
        assert NP.mismatches(run["pairs_applied_and_verified"], t) == [] and not run["solver_messages"]
        assert all(g["dwsim"] and g["max_rel_diff"] < 1e-9 for g in run["gamma_check"])
        assert all(v["Converged"] for v in run["recycles"].values())


def test_cost_reconcile_one_basis():
    """DWSIM duties costed with the same utility functions as the Python model: same scope, both reboilers on LP under
    the PS rule, and the Python basis reproduces the cost_bases numbers."""
    sys.path.insert(0, str(ROOT / "experiments"))
    import cost_reconcile as cr
    from flowsheet import Design
    d = Design(**json.load(open(ROOT / "results" / "opt_best.json"))["design"])
    py = cr.python_basis(d)
    cb = json.load(open(ROOT / "results" / "cost_bases.json"))
    assert py["total"] == pytest.approx(cb["selected"]["PS_basis"]["total"], rel=1e-9)
    if (ROOT / "dwsim" / "run_selected" / "dwsim_results_C.json").exists():
        dw = cr.dwsim_basis(ROOT / "dwsim" / "run_selected", py)
        assert dw["steam_levels"] == ["LP", "LP"] and min(dw["LP_approach_C"]) >= 10.0
        assert abs(dw["total"] - py["total"]) < 0.02 * py["total"]
        assert py["steam"] + py["cw"] + py["eg"] == pytest.approx(py["total"], rel=1e-9)
    assert cr.sieve_cost(py["L_h"]) == pytest.approx(cb["selected"]["sieve_Rs_L"], rel=1e-6)


def test_dwsim_acceptance_criteria_and_bad_parameters():
    """A re-solve passes only on convergence AND balance tolerances; non-finite or truncated pairs are rejected."""
    sys.path.insert(0, str(ROOT / "dwsim"))
    import acceptance, nrtl_params as NP
    good = dict(solver_messages=[], recycles={"REC-1": {"Converged": True}}, pairs_applied_and_verified={"x": 1},
                component_balance={"EG": {"closure_rel": 1e-4}}, energy_balance={"closure_rel_to_reboilers": 1e-8})
    assert acceptance.evaluate(good)["passed"]
    for k, v in (("solver_messages", ["error"]), ("recycles", {"REC-1": {"Converged": False}}),
                 ("component_balance", {"EG": {"closure_rel": 5e-3}}), ("energy_balance", {"closure_rel_to_reboilers": 1e-3}),
                 ("energy_balance", {})):
        assert not acceptance.evaluate(dict(good, **{k: v}))["passed"]
    t = {"Water/Ethylene glycol": [262.1809, -310.4497, 0.3]}
    assert NP.mismatches({"Water/Ethylene glycol": [262.1809, float("nan"), 0.3]}, t)
    assert NP.mismatches({"Water/Ethylene glycol": [262.1809, -310.4497]}, t)
    p = ROOT / "dwsim" / "reproduction" / "reproduce_dwsim.json"
    if p.exists():
        assert all(acceptance.evaluate(r)["passed"] for r in json.load(open(p))["runs"])


def test_patch_dwxmz_writes_loadable_nrtl_block():
    """The patch sets ComponentName=NRTL and writes InteractionParameters_PR (empty) + _NRTL in DWSIM's LoadData format."""
    sys.path.insert(0, str(ROOT / "dwsim"))
    import patch_dwxmz as P, nrtl_params as NP, re as _re
    t = NP.target_pairs(json.load(open(ROOT / "dwsim" / "design_for_dwsim.json"))["nrtl_pairs"])
    xml = ("<X><PropertyPackages>\n    <PropertyPackage>\n      <Type>DWSIM.Thermodynamics.PropertyPackages.NRTLPropertyPackage"
           "</Type>\n      <ComponentName />\n    </PropertyPackage>\n  </PropertyPackages></X>")
    out = P.patch_xml(xml, t)
    assert "<ComponentName>NRTL</ComponentName>" in out and "<InteractionParameters_PR />" in out
    got = {f"{a}/{b}": [float(x), float(y), float(z)] for a, b, x, y, z in _re.findall(
        r'Compound1="([^"]+)" Compound2="([^"]+)".*?A12="([^"]+)" A21="([^"]+)".*?alpha12="([^"]+)"', out)}
    assert NP.mismatches(got, t) == []
    assert P.patch_xml(out, t).count("<InteractionParameters_NRTL>") == 1      # idempotent
    p = ROOT / "dwsim" / "reproduction" / "reproduce_dwsim_no_restore.json"
    if p.exists():                                                              # DWSIM evidence: kept WITHOUT restore
        r = json.load(open(p))
        assert r["all_passed"] and r["restored_by_script"] is False
        assert all(NP.mismatches(x["pairs_on_open"], t) == [] for x in r["runs"])
