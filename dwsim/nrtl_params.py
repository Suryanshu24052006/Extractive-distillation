"""Pure-Python NRTL parameter bookkeeping for the DWSIM scripts (no DWSIM needed, so it is unit-tested).
DWSIM convention (Models/NRTL.vb): tau_ij = A_ij / (R T), A in cal/mol, R = 1.98721 cal/mol K; a pair is stored under
the compound that comes FIRST in the flowsheet's compound order, with A12 belonging to that first compound."""
CMP = ["Ethanol", "Water", "Ethylene glycol"]


def target_pairs(nrtl_pairs, cmp=CMP):
    """design-file pairs -> {"c1/c2": [A12, A21, alpha]} keyed in compound order (A12/A21 swapped when re-keyed)."""
    t = {}
    for p in nrtl_pairs:
        c1, c2, a12, a21, al = p["i"], p["j"], p["A_ij"], p["A_ji"], p["alpha"]
        if cmp.index(c1) > cmp.index(c2):
            c1, c2, a12, a21 = c2, c1, a21, a12
        t[f"{c1}/{c2}"] = [float(a12), float(a21), float(al)]
    return t


def mismatches(got, want, tol=1e-6):
    """List of problems (empty if the read-back pairs equal the targets and no reverse-keyed copy exists)."""
    import math
    bad = []
    for k, v in want.items():
        g = got.get(k)
        if g is not None and (len(g) != len(v) or not all(isinstance(a, (int, float)) and math.isfinite(a) for a in g)):
            bad.append(f"{k}: truncated or non-finite {g}")
            continue
        if g is None or any(abs(a - b) > tol * max(1.0, abs(b)) for a, b in zip(g, v)):
            bad.append(f"{k}: want {v}, got {g}")
        rk = "/".join(k.split("/")[::-1])
        if rk in got:
            bad.append(f"{rk}: reverse-keyed entry present {got[rk]}")
    return bad
