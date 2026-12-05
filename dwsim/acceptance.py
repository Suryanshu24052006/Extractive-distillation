"""Pass/fail of a DWSIM re-solve from its archived evidence (pure Python, unit-tested). A run passes only if:
no solver messages, every recycle converged, worst relative component balance <= COMP_TOL (EG make-up vs EG leaving
included), whole-process energy balance (streams + reboilers + pump work - condensers - coolers; heat integration is
internal) <= ENERGY_TOL of the reboiler duty, and the NRTL read-back verified (mismatch would have aborted earlier)."""
COMP_TOL = 1e-3
ENERGY_TOL = 1e-4


def evaluate(run, comp_tol=COMP_TOL, energy_tol=ENERGY_TOL):
    fails = []
    if run.get("solver_messages"):
        fails.append("solver messages: " + "; ".join(run["solver_messages"]))
    rec = run.get("recycles") or {}
    if not rec or not all(v.get("Converged") is True for v in rec.values()):
        fails.append("recycle not converged or not readable")
    cb = run.get("component_balance") or {}
    worst = max((abs(v["closure_rel"]) for v in cb.values() if v.get("closure_rel") is not None), default=None)
    if worst is None or worst > comp_tol:
        fails.append(f"component balance {worst}")
    eb = run.get("energy_balance") or {}
    e = eb.get("closure_rel_to_reboilers")
    if e is None or abs(e) > energy_tol:
        fails.append(f"energy balance {e}")
    if not run.get("pairs_applied_and_verified"):
        fails.append("NRTL read-back missing")
    return dict(passed=not fails, failures=fails, worst_component_rel=worst, energy_rel=e,
                tolerances=dict(component_rel=comp_tol, energy_rel_to_reboilers=energy_tol))
