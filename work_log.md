# Work log — Chemical Process Prepathon 2026 (P1)

Participant: Suryanshu Gautam Chandel. Append-only: entries are never edited after they are written.

---

**2026-10-18 22:30 ** Read the full PS (22 pp.). Extracted every requirement into shared/requirements_checklist.md.
Environment: cloud Linux, Python 3.13, NumPy/SciPy/pandas/matplotlib; DWSIM cannot run here (no .NET runtime
reachable). Participant's PC is Windows → DWSIM will be built and converged there via an automation script.
P2_dataset.zip not yet available (Drive folder not accessible from the session) — requested from participant.
Predict-first questions (P1 Q1, P1 Q4, P2 Q1) requested from participant; no sweep that answers them will be
run until his entries are logged below.

**2026-10-18 * P1 groundwork (no predict-first case run yet).
- Spec conversion with OIML R22 density formula (checks: water 998.20 / ethanol 789.24 kg/m³ at 20 °C).
  Feed 94.6 % v/v @15.6 °C = 91.86 wt % = x 0.8152; 2650 L/h = 2164 kg/h = 52.94 kmol/h.
  Product 99.5 % v/v = 99.18 wt % = x 0.9793 (EtOH–water basis).
- Found published VLE for exactly this system: Kamihama et al., J. Chem. Eng. Data 57 (2012) 339 — EtOH/water,
  EG/water, EtOH/EG binaries and 33 ternary points at 101.3 kPa (NIST ThermoML record).
- DWSIM databank check (source, commit 1abf72d): NRTL has EtOH/water and EtOH/EG (DECHEMA) but **no EG/water
  pair** → DWSIM silently treats EG/water as ideal. UNIQUAC same.
- Azeotrope: exp. x 0.895, 78.11 °C; NRTL-DECHEMA x 0.868, +0.27 K; UNIQUAC 0.862; UNIFAC 0.886; ideal: none.
- Regressed EG/water NRTL (α 0.3): AAD T 0.11 K. DWSIM default EtOH/EG pair gives 5.8 K AAD on the EtOH/EG
  binary and over-predicts ternary α(EtOH/water) by ~30 %; refitted EtOH/EG → ternary prediction AAD T 0.22 K,
  α AARD 3.4 %. Selected package: NRTL with these two user pairs.
- Consequence: a trial design that DWSIM-default NRTL says gives 99.77 % v/v gives only 98.6 % v/v with the
  validated set → defaults would have produced an off-spec design.
- Wrote own MESH (Naphtali–Sandholm) column solver + recycle loop in Python as an independent cross-check
  of DWSIM; converges in ~8 Newton steps, mass/energy balances close to 1e-11.


**2026-10-18 23:20 ** P1 optimisation.
- Column solver bug found and fixed: with stage colouring, the distillate-spec row of the Jacobian picked
  up a spurious entry when (N−2) % 3 = 0 → Newton stalled. After the fix 37/40 random designs converge.
- Screening: 1,500 Latin-hypercube designs (854 s): 1,446 converged, 25 feasible. Focused Nelder–Mead +
  integer moves from the best 4. Steam-level switching (LP↔MP at 137.5 °C bottoms) is a cost cliff the
  local search can miss; restarting from the LP side lowered cost 1.537 → 1.407 ₹/L.
- Optimum (no heat integration): C-101 39 stages, solvent stage 3, feed 24, 34.8 kPa top, RR 0.73,
  EG 47.3 kmol/h at 86 °C; C-102 11 stages, feed 6, 10.5 kPa, RR 0.50; both reboilers on LP.
  Product 99.60 % v/v, EG 3 mg/kg, recovery 99.91 %. 1.407 ₹/L vs sieve 1.260 ₹/L.
- Level 3: direct column-to-column coupling infeasible (needs ~145 °C condensing; 150 °C glycol limit
  caps tops at ~61–66 °C). Lean-EG → rectified-spirit preheat (E-102, to 85 °C) re-optimised:
  1.292 ₹/L (−0.115 ₹/L, ≈ ₹22.9 lakh/yr, −160 kg/h steam). Still 2.5 % above the sieve quote.
- Not yet run (participant's predict-first entries pending): reflux-at-fixed-glycol sweep (Q1) and
  recovery-column pressure sweep (Q4).



**2026-10-19 00:25 **
- Ternary-validation figure now plots the SELECTED NRTL (labels renamed NRTL-0/1/2 to avoid confusion).
- Q2 model swap re-run on the optimised (feasible) design: DWSIM-default NRTL predicts 99.96 % v/v where the
  validated set gives 99.60; ideal model 99.29. Same C-101 without glycol: ideal model 99.52 % v/v (would call
  the glycol unnecessary), validated NRTL 95.30 % v/v (azeotrope-limited).
- Vacuum check vs literature (PreFEED note 1001E: azeotrope vanishes ≈ 9.3 kPa): NRTL/UNIQUAC never lose the
  azeotrope, UNIFAC only below 2.4 kPa → all models under-predict the shift → sub-atmospheric C-101/C-102
  designs are conservative. Ethanol boils at 27.9 °C at 9.33 kPa (< 37 °C CW limit).
- Stream table, column specification table, column profiles generated from code (experiments/tables.py).
- Two cost bases (experiments/cost_bases.py): PS basis ED(heat-integrated) 1.292 vs sieve 1.260 ₹/L
  (gap 2.6 %); extended basis (estimated pump + vacuum electricity) 1.299–1.344 ₹/L. EtOH/EG parameters
  ±2σ re-optimised: 1.288–1.299 ₹/L. Extra EG losses up to 10 t/yr add ≤ 0.03 ₹/L.
  Flip number: sieve LP steam 0.62 kg/L (quote 0.60).
- DWSIM script: E-102 (HeatExchanger, CalcTempHotOut) added for the heat-integrated case; README rewritten
  with Windows steps and a GUI fallback for the NRTL pairs.



**2026-10-19 10:25 ** Reconciliation — the files superseded the numbers in the 23:20 and 00:25 entries.
Those entries quote the FIRST optimum (C-101 39 stages, 34.8 kPa, RR1 0.73, 1.407 ₹/L; heat-integrated 1.292
₹/L at 85 °C preheat, gap 2.6 %; ±2σ 1.288–1.299). They are kept unedited (append-only). The current result
files are from a later re-run (stage-count study `results/stage_count.json`), which are the numbers to use:
- C-101 **37 stages** (running cost within 0.0021 ₹/L of 39 stages — a flat optimum — so fewer trays chosen),
  top 34.6 kPa, RR1 0.685, EG 49.9 kmol/h at 82 °C; C-102 11 stages, 10.4 kPa, RR2 0.54.
- Selected design **1.402 ₹/L**; heat-integrated **1.265 ₹/L** (feed preheat to **95 °C**, E-102 117 kW);
  sieve 1.260 ₹/L; PS-basis gap **0.4 %**; ±2σ EtOH/EG 1.261–1.271 ₹/L; flip sieve steam 0.603 kg/L.
`opt_best.json` was overwritten when the 37-stage design was selected (previous 39-stage copy kept as
`results/opt_best_39stage_previous.json`); `cost_bases.json`/`economics.json` were regenerated from it.
Correction to the 00:25 entry: the "ideal model without glycol" figure is **99.38 % v/v** (not 99.52), now
in `results/q2_q5.json`; the ideal-with-glycol figure on the optimised design is 99.17 % v/v (not 99.29).

**2026-10-19 10:40  ** Acted on the independent review's remaining findings 
- Azeotrope miss now stated explicitly in README and PINNED by a test (`test_azeotrope_values_documented`):
  selected NRTL Δx −0.026 vs measured 0.895; UNIFAC closer on the binary but worse on the ternary (which
  sizes the column). Model kept, selected for ternary accuracy; bias makes the design conservative.
- Cost decision reworked: PS basis is asymmetric *by the PS's instruction* (ED pumps/vacuum neglected, sieve
  power quoted) — stated plainly; extended basis (ED 1.272–1.317) and ±2σ band (1.261–1.271) both shown; on
  every basis the two are within model uncertainty → tie; capital favours the sieve; flip = sieve steam 0.603.
- Stage count: note and README corrected — 37→43 stages saves 0.007 ₹/L ≈ ₹1.4 lakh/yr for ~6 trays
  (4–8 yr payback), band < ±2σ model cost band; 37 kept as the capital-light choice (honest, priced).
- C-102 pressure bounds (Q4) added qualitatively to README (condenser floor below, glycol/LP-steam ceiling
  above); the quantitative sweep stays held for predict-first.
- Margin justified: OIML density is the standard (≈1e-6 ρ), so the 0.1 % v/v margin covers MODEL error, not
  density; anchored by `test_oiml_density_anchor_and_margin`.
- Feed flash: at 95 °C the HI feed is above its bubble point (61.8 °C) at the feed-stage pressure; enthalpy
  conserved, flash handled by the stage equations. Added an explicit letdown valve V-100 to the DWSIM HI build
  and an assumptions row (P1-A18 selection bias, P1-A19 feed flash).
- Vacuum vanishing pressure given a second checkable source (chemeurope/Wikipedia ~70 torr) and framed as
  literature-dependent (~6–9 kPa); conclusion holds across the range.

**2026-10-19 13:30 ** DWSIM run on the participant's Windows PC (DWSIM 10.2, Python 3.13, pythonnet 3.2.1).
Base case: steps A, B, C all built and the recycle block converged (recycle converged: True, STATUS CONVERGED,
no DWSIM errors). Saved P1_stepA/B and P1_final_closed_loop.dwxmz. One version quirk fixed on the day
(nullable properties surface as float in this build → dropped .GetValueOrDefault()); feed-value parity confirms
the fix is cosmetic. Cross-validation DWSIM vs independent Python MESH model (results/dwsim_vs_python.csv):
product x(EtOH) 0.9836 vs 0.9833 (0.03 %); EG 3.52 vs 3.58 mg/kg (1.4 %); all column duties within 0.3 %;
all top/bottom temperatures within 0.8 %. Independent simulator and hand-written model agree — strong check.
Heat-integrated case: steps A, B converge; the closed loop needs a SECOND recycle block because E-102
(lean-EG → feed interchanger) adds a tear coupling the feed to the downstream lean EG. 



## Second round of independent AI reviews and resulting changes 
- Reviewers: Claude Sonnet 5.5 and Claude Haiku 5.5 sub-agents (PS text, report sources, checklists, page counts only). Internal assessments (not official): P1 7/10 (Sonnet), 6/10 (Haiku); P2 8/10 (Sonnet), 7/10 (Haiku).
- Accepted on evidence: MP steam per litre (0.000) now shown in the utility table; P2 onset wording softened ("at, or within about a day after, the meter change"); held-out steam-model test described as out-of-time, not out-of-regime; lab-data interpolation justified as a different data type from DCS gaps; P2 checklist: L1-2, Q2 and L2-1 set to PARTIAL.
- Not changed: P1-D1 stays PARTIAL (opens, converges with the verified-restore wrapper; unaided solve not verified); Q1/Q4 and P2-Q1 stay PARTIAL with the predict-first failure recorded once under GEN-1 FAIL.

##  Q1/Q4 answers completed; predict-first follow-up prepared
- Q1 answer now states convergence (20/20 points) and separates purity-only acceptance (spec met from RR 0.63) from all-constraint feasibility (from RR 0.69, first grid point; below it C-101 needs MP steam). Q4 answer now gives top/bottom pressure (10.40/11.40 kPa, 0.1 kPa per stage), top/bottom temperatures (45.8/134.5 degC) and the LP approach (13.0 degC) against the PS 10 degC minimum and the 12 degC design reserve.

