"""Build, converge and save the P1 DWSIM flowsheet (.dwxmz) through DWSIM's automation API.

Run on the Windows PC where DWSIM is installed:

    py -3 -m pip install pythonnet
    py -3 build_dwsim_flowsheet.py --design design_for_dwsim.json --dwsim "%LOCALAPPDATA%\\DWSIM"

The script follows the PS route (p.6, step 4):
    A. C-101 alone with a fresh-solvent feed           -> P1_stepA_C101_fresh_solvent.dwxmz
    B. + valve + C-102 recovery column                 -> P1_stepB_two_columns.dwxmz
    C. close the loop: pump, cooler, make-up mixer,
       recycle block feeding C-101                      -> P1_final_closed_loop.dwxmz
After each step it calculates the flowsheet, prints DWSIM's own error list and key results, and writes
dwsim_results_<step>.json so they can be compared with the independent Python model.
A step is reported CONVERGED only if DWSIM returns no calculation errors (and, for step C, the recycle
block reports Converged = True).

Property package: NRTL with three binary pairs set explicitly (A in cal/mol, tau_ij = A_ij/(R T)):
    Ethanol / Water            : DWSIM databank (DECHEMA)     -57.9601, 1241.7396, alpha 0.2937
    Ethanol / Ethylene glycol  : regressed to Kamihama et al. (2012), replaces the DECHEMA default
    Ethylene glycol / Water    : regressed to Kamihama et al. (2012), pair missing from the databank
Values are read from the design file so the DWSIM case and the Python model use the same numbers.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import traceback
from pathlib import Path

ap = argparse.ArgumentParser()
ap.add_argument("--design", default=str(Path(__file__).with_name("design_for_dwsim.json")))
ap.add_argument("--dwsim", default=os.path.join(os.getenv("LOCALAPPDATA", ""), "DWSIM"))
ap.add_argument("--out", default=str(Path(__file__).resolve().parent))
ap.add_argument("--steps", default="ABC", help="which build steps to run, e.g. A, AB or ABC")
ap.add_argument("--solver", default="Napthali-Sandholm (Simultaneous Correction)")
ap.add_argument("--rec-tol", type=float, default=0.0,
                help="recycle mass-flow tolerance, kg/s (0 = keep DWSIM's default, which converges reliably)")
ap.add_argument("--tag", default="", help="suffix for output files, e.g. _HI for the heat-integrated design")
args = ap.parse_args()

DW = args.dwsim.rstrip("\\/") + os.sep
if not os.path.exists(DW + "DWSIM.Automation.dll"):
    sys.exit(f"DWSIM.Automation.dll not found in {DW}. Pass --dwsim <DWSIM install folder>.")

import pythoncom  # noqa: E402  (comes with pywin32; needed by some DWSIM components)
pythoncom.CoInitialize()
import clr  # noqa: E402

for dll in ("CapeOpen.dll", "DWSIM.Automation.dll", "DWSIM.Interfaces.dll", "DWSIM.GlobalSettings.dll",
            "DWSIM.SharedClasses.dll", "DWSIM.Thermodynamics.dll", "DWSIM.UnitOperations.dll",
            "DWSIM.Inspector.dll", "System.Buffers.dll"):
    if os.path.exists(DW + dll):
        clr.AddReference(DW + dll)

from System.IO import Directory                               # noqa: E402
from System import String                                     # noqa: E402
from System.Collections.Generic import Dictionary             # noqa: E402
from DWSIM.Interfaces.Enums.GraphicObjects import ObjectType  # noqa: E402
from DWSIM.Thermodynamics import PropertyPackages            # noqa: E402
from DWSIM.Thermodynamics.PropertyPackages.Auxiliary import NRTL_IPData  # noqa: E402
from DWSIM.UnitOperations import UnitOperations              # noqa: E402
from DWSIM.Automation import Automation3                      # noqa: E402

Directory.SetCurrentDirectory(DW)

# resolve the design file: as given, else next to this script (robust to OneDrive cwd quirks)
_dp = args.design
if not os.path.exists(_dp):
    _alt = os.path.join(os.path.dirname(os.path.abspath(__file__)), os.path.basename(_dp))
    if os.path.exists(_alt):
        _dp = _alt
    else:
        sys.exit(f"Design file not found: {args.design!r} (also tried {_alt!r}). "
                 f"Put design_for_dwsim*.json next to this script.")
print("using design file:", _dp)
D = json.load(open(_dp))
OUT = Path(args.out)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nrtl_params as NP                                      # noqa: E402
CMP = NP.CMP
KMOLH = 1000.0 / 3600.0          # kmol/h -> mol/s
KGCM2G = lambda p: p * 0.981e5 + 101325.0


def gv(x):
    """DWSIM Nullable(Of Double) -> float. Depending on the DWSIM/pythonnet version the property
    is surfaced either as a .NET Nullable (needs .GetValueOrDefault()) or already as a Python float."""
    try:
        return x.GetValueOrDefault()
    except AttributeError:
        return float(x) if x is not None else 0.0


def log(*a):
    print(*a, flush=True)


# ----------------------------------------------------------------------------- helpers
def add(sim, otype, x, y, name):
    return sim.AddObject(otype, x, y, name).GetAsObject()


def set_stream(ms, T_K, P_Pa, flows_kmol_h):
    tot = sum(flows_kmol_h)
    ms.SetTemperature(T_K)
    ms.SetPressure(P_Pa)
    ms.SetMolarFlow(tot * KMOLH)
    for c, f in zip(CMP, flows_kmol_h):
        ms.SetOverallCompoundMolarFlow(c, max(f, 1e-12) * KMOLH)


def stream_data(ms):
    out = dict(T_C=ms.GetTemperature() - 273.15, P_kPa=ms.GetPressure() / 1e3,
               molar_flow_kmol_h=ms.GetMolarFlow() / KMOLH, mass_flow_kg_h=ms.GetMassFlow() * 3600.0)
    ph = ms.Phases[0]
    out["mole_frac"] = {c: gv(ph.Compounds[c].MoleFraction) for c in CMP}
    out["mass_frac"] = {c: gv(ph.Compounds[c].MassFraction) for c in CMP}
    return out


def concrete_pp(pp):
    """A property package read back from a loaded file arrives as the IPropertyPackage interface; cast it."""
    if hasattr(pp, "m_uni"):
        return pp
    try:
        return clr.Convert(pp, PropertyPackages.NRTLPropertyPackage)
    except Exception:  # noqa: BLE001
        return pp


def uni(pp):
    pp = concrete_pp(pp)
    try:
        return pp.m_uni
    except AttributeError:
        t = pp.GetType()
        f = t.GetField("m_uni")
        return f.GetValue(pp) if f is not None else t.GetProperty("m_uni").GetValue(pp)


def set_nrtl_pairs(pp):
    """Store each pair under the compound that comes FIRST in the flowsheet's compound order (Ethanol, Water,
    Ethylene glycol), swapping A12/A21 when needed. DWSIM looks pairs up in that order when a saved file is
    reopened; a pair stored the other way round is not found and DWSIM silently ESTIMATES its own set."""
    ip = uni(pp).InteractionParameters
    for c in CMP:
        if not ip.ContainsKey(c):
            ip.Add(c, Dictionary[String, NRTL_IPData]())
    for pair in D["nrtl_pairs"]:
        c1, c2, a12, a21, al = pair["i"], pair["j"], pair["A_ij"], pair["A_ji"], pair["alpha"]
        if CMP.index(c1) > CMP.index(c2):           # re-key as (c2, c1): tau_21 <-> tau_12
            c1, c2, a12, a21 = c2, c1, a21, a12
        for x, y in ((c1, c2), (c2, c1)):          # remove any existing entry in either order
            if ip[x].ContainsKey(y):
                ip[x].Remove(y)
        d = NRTL_IPData()
        d.ID1, d.ID2, d.A12, d.A21, d.alpha12 = c1, c2, a12, a21, al
        d.comment = pair.get("source", "")
        ip[c1].Add(c2, d)
        log(f"  NRTL {c1}/{c2}: A12={a12:.4f} A21={a21:.4f} alpha={al}")


def read_nrtl_pairs(pp):
    ip = uni(pp).InteractionParameters
    out = {}
    for c1 in CMP:
        if ip.ContainsKey(c1):
            for c2 in CMP:
                if c2 != c1 and ip[c1].ContainsKey(c2):
                    d = ip[c1][c2]
                    out[f"{c1}/{c2}"] = [float(d.A12), float(d.A21), float(d.alpha12)]
    return out


def target_pairs():
    """The NRTL pairs that must be in effect, keyed in DWSIM's compound order (first-named compound = 1)."""
    return NP.target_pairs(D["nrtl_pairs"], CMP)


class ParameterMismatch(RuntimeError):
    pass


def verify_nrtl_pairs(pp, tol=1e-6):
    """Read every pair back from the property package and abort on any difference from the targets
    (also aborts if a pair is stored under the reverse key, which DWSIM would not use)."""
    got = read_nrtl_pairs(pp)
    bad = NP.mismatches(got, target_pairs(), tol)
    if bad:
        raise ParameterMismatch("NRTL PARAMETER MISMATCH - " + "; ".join(bad))
    return got


def dwsim_gammas(pp, T, x):
    """DWSIM's own NRTL activity coefficients (Ethanol, Water, EG) at T, x - checks ordering, convention and units
    against the Python model. Returns None (with the reason) if this DWSIM build does not expose the call."""
    from System import Array, Double, Object
    u = uni(pp)
    errs = []
    for m in u.GetType().GetMethods():
        if m.Name != "GAMMA_MR" or m.GetParameters().Length != 3:
            continue
        for third in (Array[String](CMP), Array[Object](list(CMP))):
            try:
                r = m.Invoke(u, Array[Object]([float(T), Array[Double]([float(v) for v in x]), third]))
                return [float(r[i]) for i in range(len(CMP))], None
            except Exception as e:  # noqa: BLE001
                errs.append(str(e).splitlines()[0])
    return None, "; ".join(errs) or "GAMMA_MR not found"


def make_column(sim, name, x, y, col, feeds):
    c = add(sim, ObjectType.DistillationColumn, x, y, name)
    c.SetNumberOfStages(col["n_stages"])
    for ms, stage in feeds:
        c.ConnectFeed(ms, stage)
    return c


def finish_column(sim, c, col, dist, bot, qc, qr):
    c.ConnectDistillate(dist)
    c.ConnectBottoms(bot)
    c.ConnectCondenserDuty(qc)
    c.ConnectReboilerDuty(qr)
    c.SetCondenserSpec("Reflux Ratio", col["reflux_ratio"], "")
    c.SetReboilerSpec("Product Molar Flow Rate", col["bottoms_kmol_h"] * KMOLH, "mol/s")
    c.SetTopPressure(col["P_top_kPa"] * 1e3)
    c.ColumnPressureDrop = col["dP_stage_kPa"] * 1e3 * (col["n_stages"] - 1)
    c.CondenserDeltaP = 0.0
    c.MaxIterations = 200
    c.SolvingMethodName = args.solver


def column_data(c, qc, qr):
    st = c.Stages
    return dict(n_stages=st.Count,
                T_stage_C=[st[i].T - 273.15 for i in range(st.Count)],
                P_stage_kPa=[st[i].P / 1e3 for i in range(st.Count)],
                Qc_kW=gv(qc.EnergyFlow), Qr_kW=gv(qr.EnergyFlow))


def calculate(mgr, sim, tag):
    log(f"\n=== calculating step {tag} ...")
    verify_nrtl_pairs(list(sim.PropertyPackages.Values)[0])      # abort before ANY solve on a parameter mismatch
    log("  NRTL pairs verified before solve")
    errs = mgr.CalculateFlowsheet4(sim)
    errs = [str(e.Message) for e in errs] if errs is not None else []
    for e in errs:
        log("  DWSIM error:", e)
    return errs


def save(mgr, sim, fname):
    p = str(OUT / fname)
    mgr.SaveFlowsheet(sim, p, True)
    log("  saved", p)
    return p


# ----------------------------------------------------------------------------- build
def build():
    mgr = Automation3()
    sim = mgr.CreateFlowsheet()
    for c in CMP:
        sim.AddCompound(c)
    pp = PropertyPackages.NRTLPropertyPackage()
    pp.ComponentName = "NRTL"          # DWSIM saves/loads NRTL parameters only when ComponentName == "NRTL" (see patch_dwxmz.py)
    pp.ComponentDescription = "NRTL with regressed EtOH/EG and EG/water pairs"
    sim.AddPropertyPackage(pp)
    set_nrtl_pairs(pp)

    c1d, c2d, lp = D["C101"], D["C102"], D["loop"]
    P_feed = KGCM2G(3.0)
    # ---- streams for C-101
    T_feed = lp.get("T_feed_C", 35.0)
    HI = T_feed > 35.0 + 1e-6
    # heat-integrated design: until E-102 exists (step C) the column feed is specified at the design
    # preheat temperature; in step C it becomes the calculated cold outlet of E-102
    feed = add(sim, ObjectType.MaterialStream, 0, 300, "RS-HOT" if HI else "RS-FEED")
    set_stream(feed, 273.15 + T_feed, P_feed, D["feed_kmol_h"])
    solv = add(sim, ObjectType.MaterialStream, 0, 100, "SOLVENT")
    set_stream(solv, 273.15 + lp["T_solvent_C"], c1d["P_top_kPa"] * 1e3 + 50e3, lp["solvent_kmol_h"])
    prod = add(sim, ObjectType.MaterialStream, 300, 50, "PRODUCT")
    b1 = add(sim, ObjectType.MaterialStream, 300, 450, "C101-BTM")
    qc1 = add(sim, ObjectType.EnergyStream, 300, 0, "Q-C101-COND")
    qr1 = add(sim, ObjectType.EnergyStream, 300, 500, "Q-C101-REB")
    C101 = make_column(sim, "C-101", 150, 150, c1d, [(solv, c1d["solvent_stage"]), (feed, c1d["feed_stage"])])
    finish_column(sim, C101, c1d, prod, b1, qc1, qr1)

    results = {}
    ok_all = True
    if "A" in args.steps:
        errs = calculate(mgr, sim, "A (C-101, fresh solvent)")
        results["A"] = dict(errors=errs, product=stream_data(prod), bottoms=stream_data(b1),
                            C101=column_data(C101, qc1, qr1))
        save(mgr, sim, f"P1_stepA_C101_fresh_solvent{args.tag}.dwxmz")
        ok_all &= not errs
        log("  product:", results["A"]["product"]["mole_frac"])
    if "B" not in args.steps:
        return results, ok_all

    # ---- valve + C-102
    v1o = add(sim, ObjectType.MaterialStream, 450, 450, "C102-FEED")
    V101 = add(sim, ObjectType.Valve, 380, 450, "V-101")
    sim.ConnectObjects(b1.GraphicObject, V101.GraphicObject, -1, -1)
    sim.ConnectObjects(V101.GraphicObject, v1o.GraphicObject, -1, -1)
    V101.CalcMode = UnitOperations.Valve.CalculationMode.OutletPressure
    V101.OutletPressure = (c2d["P_top_kPa"] + c2d["dP_stage_kPa"] * c2d["feed_stage"]) * 1e3
    water = add(sim, ObjectType.MaterialStream, 750, 300, "WATER")
    b2 = add(sim, ObjectType.MaterialStream, 750, 600, "LEAN-EG")
    qc2 = add(sim, ObjectType.EnergyStream, 750, 250, "Q-C102-COND")
    qr2 = add(sim, ObjectType.EnergyStream, 750, 650, "Q-C102-REB")
    C102 = make_column(sim, "C-102", 600, 400, c2d, [(v1o, c2d["feed_stage"])])
    finish_column(sim, C102, c2d, water, b2, qc2, qr2)
    errs = calculate(mgr, sim, "B (two columns, open loop)")
    results["B"] = dict(errors=errs, product=stream_data(prod), water=stream_data(water),
                        lean_eg=stream_data(b2), C101=column_data(C101, qc1, qr1), C102=column_data(C102, qc2, qr2))
    save(mgr, sim, f"P1_stepB_two_columns{args.tag}.dwxmz")
    ok_all &= not errs
    if "C" not in args.steps:
        return results, ok_all

    # ---- close the loop: pump -> cooler -> mixer(+make-up) -> recycle -> SOLVENT
    p_out = add(sim, ObjectType.MaterialStream, 850, 600, "LEAN-EG-P")
    P102 = add(sim, ObjectType.Pump, 800, 600, "P-102")
    wp = add(sim, ObjectType.EnergyStream, 800, 650, "W-P102")
    sim.ConnectObjects(b2.GraphicObject, P102.GraphicObject, -1, -1)
    sim.ConnectObjects(P102.GraphicObject, p_out.GraphicObject, -1, -1)
    sim.ConnectObjects(wp.GraphicObject, P102.GraphicObject, -1, -1)
    P102.CalcMode = UnitOperations.Pump.CalculationMode.OutletPressure
    P102.Pout = c1d["P_top_kPa"] * 1e3 + 50e3
    to_cooler = p_out
    E102 = R102 = None
    if HI:
        # E-102: lean EG (hot) preheats rectified spirit (cold); spec = cold outlet temperature
        rs_cold = add(sim, ObjectType.MaterialStream, -150, 300, "RS-FEED")
        set_stream(rs_cold, 273.15 + 35.0, P_feed, D["feed_kmol_h"])
        lean2 = add(sim, ObjectType.MaterialStream, 900, 700, "LEAN-EG-E102")
        E102 = add(sim, ObjectType.HeatExchanger, -75, 450, "E-102")
        sim.ConnectObjects(rs_cold.GraphicObject, E102.GraphicObject, 0, 0)  # cold in
        sim.ConnectObjects(p_out.GraphicObject, E102.GraphicObject, 0, 1)
        # The preheated spirit (subcooled liquid at 3 kg/cm2 g; bubble point ~118 degC) goes straight to the C-101 feed
        # stage, which flashes it adiabatically - the same treatment as the Python model and as steps A/B here. (A separate
        # letdown valve was tried: with it the C-101 reboiler duty rose ~66 kW above the direct-feed case (outlet is a near-azeotropic two-phase stream), so the
        # valve is left out of the simulation; in the plant it is a control valve at the column inlet.)
        # Second tear: E-102 couples the feed to the lean-EG return, a loop REC-1 alone does not break.
        hp_calc = add(sim, ObjectType.MaterialStream, -60, 350, "RS-HOT-CALC")
        R102 = add(sim, ObjectType.OT_Recycle, -50, 330, "REC-2")
        sim.ConnectObjects(E102.GraphicObject, hp_calc.GraphicObject, 0, 0)
        sim.ConnectObjects(hp_calc.GraphicObject, R102.GraphicObject, -1, -1)
        sim.ConnectObjects(R102.GraphicObject, feed.GraphicObject, -1, -1)
        sim.ConnectObjects(E102.GraphicObject, lean2.GraphicObject, 1, 0)
        E102.CalculationMode = UnitOperations.HeatExchangerCalcMode.CalcTempHotOut
        E102.ColdSideOutletTemperature = 273.15 + T_feed
        E102.HotSidePressureDrop = 0.0
        E102.ColdSidePressureDrop = 0.0
        to_cooler = lean2
    cool_o = add(sim, ObjectType.MaterialStream, 950, 600, "COOLED-EG")
    E101 = add(sim, ObjectType.Cooler, 900, 600, "E-101")
    qe = add(sim, ObjectType.EnergyStream, 900, 650, "Q-E101")
    sim.ConnectObjects(to_cooler.GraphicObject, E101.GraphicObject, -1, -1)
    sim.ConnectObjects(E101.GraphicObject, cool_o.GraphicObject, -1, -1)
    sim.ConnectObjects(E101.GraphicObject, qe.GraphicObject, -1, -1)
    E101.CalcMode = UnitOperations.Cooler.CalculationMode.OutletTemperature
    E101.OutletTemperature = 273.15 + lp["T_solvent_C"]
    E101.DeltaP = 0.0
    mk = add(sim, ObjectType.MaterialStream, 950, 750, "MAKEUP-EG")
    set_stream(mk, 273.15 + 35.0, c1d["P_top_kPa"] * 1e3 + 50e3, [0.0, 0.0, max(lp["makeup_kmol_h"], 1e-9)])
    mix_o = add(sim, ObjectType.MaterialStream, 1100, 600, "SOLVENT-CALC")
    M101 = add(sim, ObjectType.Mixer, 1050, 650, "M-101")
    sim.ConnectObjects(cool_o.GraphicObject, M101.GraphicObject, -1, -1)
    sim.ConnectObjects(mk.GraphicObject, M101.GraphicObject, -1, -1)
    sim.ConnectObjects(M101.GraphicObject, mix_o.GraphicObject, -1, -1)
    R101 = add(sim, ObjectType.OT_Recycle, 1150, 300, "REC-1")
    sim.ConnectObjects(mix_o.GraphicObject, R101.GraphicObject, -1, -1)
    sim.ConnectObjects(R101.GraphicObject, solv.GraphicObject, -1, -1)
    # Tight recycle tolerances: the default mass-flow tolerance on a ~3.1 t/h solvent loop is larger than
    # the ~15 g/h glycol make-up, so the glycol balance would not close. Names differ between DWSIM builds,
    # so each is set defensively and logged.
    cp = getattr(R101, "ConvergenceParameters", None)
    if args.rec_tol > 0:
        for obj, attr, val in ((cp, "VazaoMassica", args.rec_tol), (R101, "MaximumIterations", 60)):
            try:
                setattr(obj, attr, val); log(f"  REC-1 {attr} = {val}")
            except Exception as e:  # noqa: BLE001
                log(f"  REC-1 could not set {attr}: {e}")
    else:
        log("  REC-1 tolerances: DWSIM defaults (closure of the glycol balance is reported below)")
    errs = calculate(mgr, sim, "C (closed recycle loop)")

    # Outer make-up loop: make-up EG := EG leaving in product + water (true steady state), re-solve.
    def eg_out_kmol_h():
        s = 0.0
        for ms in (prod, water):
            d = stream_data(ms)
            s += d["molar_flow_kmol_h"] * d["mole_frac"]["Ethylene glycol"]
        return s
    mk_hist = []
    for it in range(4):
        eg_out = eg_out_kmol_h()
        mk_now = stream_data(mk)["molar_flow_kmol_h"]
        mk_hist.append(dict(iter=it, makeup_kmol_h=mk_now, eg_out_kmol_h=eg_out))
        log(f"  make-up loop {it}: make-up {mk_now*62.068e3:.2f} g/h, EG out {eg_out*62.068e3:.2f} g/h")
        if abs(eg_out - mk_now) < 0.02 * max(eg_out, 1e-9):
            break
        set_stream(mk, 273.15 + 35.0, c1d["P_top_kPa"] * 1e3 + 50e3, [0.0, 0.0, max(eg_out, 1e-9)])
        errs = calculate(mgr, sim, f"C (make-up loop {it + 1})")
    rec_conv = bool(getattr(R101, "Converged", False))
    if HI:
        rec_conv = rec_conv and bool(getattr(R102, "Converged", False))
    eg_in, eg_o = stream_data(mk)["molar_flow_kmol_h"], eg_out_kmol_h()
    results["C_glycol_balance"] = dict(makeup_g_h=eg_in * 62.068e3, eg_out_g_h=eg_o * 62.068e3,
                                       imbalance_g_h=(eg_in - eg_o) * 62.068e3, history=mk_hist)
    log(f"  glycol balance: in {eg_in*62.068e3:.2f} g/h, out {eg_o*62.068e3:.2f} g/h")
    results["C"] = dict(errors=errs, recycle_converged=rec_conv,
                        product=stream_data(prod), water=stream_data(water), lean_eg=stream_data(b2),
                        solvent=stream_data(solv), makeup=stream_data(mk), C101_bottoms=stream_data(b1),
                        C101=column_data(C101, qc1, qr1), C102=column_data(C102, qc2, qr2),
                        E101_kW=gv(qe.EnergyFlow), P102_kW=gv(wp.EnergyFlow),
                        E102_kW=(gv(E102.Q) if E102 is not None else 0.0),
                        rs_to_column=stream_data(feed))
    save(mgr, sim, f"P1_final_closed_loop{args.tag}.dwxmz")
    ok_all &= (not errs) and rec_conv
    log(f"  recycle converged: {rec_conv}")
    return results, ok_all


if __name__ == "__main__":
    try:
        res, ok = build()
    except Exception:
        traceback.print_exc()
        sys.exit(2)
    for k, v in res.items():
        json.dump(v, open(OUT / f"dwsim_results_{k}{args.tag}.json", "w"), indent=1)
    log("\nSTATUS:", "CONVERGED (no DWSIM errors)" if ok else "NOT CONVERGED - see errors above")
    sys.exit(0 if ok else 1)
