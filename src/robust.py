"""Robust evaluation of a design: warm starts, profile mapping and parameter continuation.

1. warm start from the last converged design with the same stage structure (if any);
2. otherwise map a converged anchor profile onto the new stage structure section by section
   (rectifying / extractive / stripping) and solve directly;
3. otherwise continuation: converge the anchor's continuous parameters on the new structure, then
   march the continuous parameters to the target in adaptive steps.
A design that still fails is reported as not converged (never silently accepted).
"""
from __future__ import annotations

from dataclasses import fields, replace

import numpy as np

from flowsheet import Design, simulate

NV = 7
CONT = ["P1_top_kPa", "RR1", "S", "T_solv_C", "xw_recycle", "etoh_rec_D1", "P2_top_kPa", "RR2", "T_feed_C"]
INTS = ["N1", "NS1", "NF1", "N2", "NF2"]
_ANCHOR = None
_LAST = {}


def _keys1(d):
    return [0, d.NS1, d.NF1, d.N1 - 1]


def _keys2(d):
    return [0, d.NF2, d.N2 - 1]


def map_profile(z, keys_src, keys_tgt):
    Z = z.reshape(keys_src[-1] + 1, NV)
    Nt = keys_tgt[-1] + 1
    out = np.zeros((Nt, NV))
    for j in range(Nt):
        k = max(i for i in range(len(keys_tgt) - 1) if keys_tgt[i] <= j)
        a, b = keys_tgt[k], keys_tgt[k + 1]
        fr = 0.0 if b == a else (j - a) / (b - a)
        s = keys_src[k] + fr * (keys_src[k + 1] - keys_src[k])
        i0 = int(np.floor(s))
        i1 = min(i0 + 1, keys_src[-1])
        w = s - i0
        out[j] = (1 - w) * Z[i0] + w * Z[i1]
    out[0, 3:6] = 0.0
    return out.ravel()


def _anchor():
    global _ANCHOR
    if _ANCHOR is None:
        d = Design()
        o = simulate(d)
        _ANCHOR = (d, o["_c1"].z.copy(), o["_c2"].z.copy())
    return _ANCHOR


def _struct(d):
    return tuple(getattr(d, k) for k in INTS)


def _remember(d, o):
    if o.get("ok"):
        _LAST[_struct(d)] = (d, o["_c1"].z.copy(), o["_c2"].z.copy())


def robust_simulate(d: Design, max_halvings=5):
    # 1. warm start from last converged design with same structure
    key = _struct(d)
    if key in _LAST:
        dl, z1, z2 = _LAST[key]
        o = simulate(d, warm=dict(c1=z1, c2=z2))
        if o.get("ok"):
            _remember(d, o)
            return o
    # 2. mapped anchor profile
    da, z1a, z2a = _anchor()
    w = dict(c1=map_profile(z1a, _keys1(da), _keys1(d)), c2=map_profile(z2a, _keys2(da), _keys2(d)))
    o = simulate(d, warm=w)
    if o.get("ok"):
        _remember(d, o)
        return o
    # 3. continuation from the anchor's continuous parameters on the target structure
    start = (_LAST[key][0] if key in _LAST else
             replace(da, **{k: getattr(d, k) for k in INTS}))
    if key not in _LAST:
        o0 = simulate(start, warm=w)
        if not o0.get("ok"):
            return dict(ok=False, reason="continuation start failed: " + o0.get("reason", ""))
        _remember(start, o0)
    _, z1, z2 = _LAST[key]
    lam, step, cur = 0.0, 0.25, start
    while lam < 1.0 - 1e-12:
        nl = min(1.0, lam + step)
        trial = replace(d, **{k: getattr(start, k) + nl * (getattr(d, k) - getattr(start, k)) for k in CONT})
        o = simulate(trial, warm=dict(c1=z1, c2=z2))
        if o.get("ok"):
            lam, cur = nl, trial
            z1, z2 = o["_c1"].z.copy(), o["_c2"].z.copy()
            step = min(step * 1.5, 0.5)
        else:
            step /= 2
            if step < 0.25 / 2 ** max_halvings:
                return dict(ok=False, reason=f"continuation stalled at lambda={lam:.3f}: " + o.get("reason", ""))
    _remember(d, o)
    o["continuation"] = True
    return o
