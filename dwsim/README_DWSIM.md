# Building the P1 DWSIM case on your Windows PC

**Status (20 Oct 2026):** the final design (optimiser's design with C-102 reflux ×1.05, assumption A22) was built
and run in DWSIM 10.2 on the participant's PC: closed loop converged, no DWSIM errors, glycol balance 8.1 g/h in vs
8.1 g/h out (`submission/P1_final_closed_loop.dwxmz`, run files in `run_selected/`). The optimiser's design before the
reflux margin (C-102 reflux 0.495) is kept in `run_selected/optimizer_reflux_0495/` (also converged; it showed the
4x glycol-slip gap that led to A22). The heat-integrated design is in `run_heat_integrated/`. Comparisons:
`experiments/dwsim_compare.py` -> `results/dwsim_vs_python*.csv`. Files from the earlier 34.6 kPa design are kept in
`previous_design_34kPa/` for the record only.

**Parameter persistence — fixed (20 Oct 2026).** The first saved files lost two of the three NRTL pairs on reopening
(EtOH/EG reverted to the databank set, water/EG missing). Cause, from DWSIM's source (`PropertyPackage.vb`, SaveData/LoadData):
NRTL parameters are saved and loaded only when the property package's `ComponentName` is "NRTL"; a package created through
the automation API has it empty. The build script now sets it, and `patch_dwxmz.py` wrote the parameter block into the saved
files. The submitted final files were opened and solved in DWSIM 10.2 **without** restoration and kept all pairs
(`reproduction/reproduce_dwsim_no_restore.json`; files re-saved by DWSIM after that solve). Reproduce, as a safeguard, with:
```
cd dwsim
py -3.12 reproduce_dwsim.py            # re-solves ../submission/P1_final_closed_loop.dwxmz and ..._HI.dwxmz
```
It writes `reproduce_dwsim.json` (pairs on open / applied, DWSIM-vs-Python NRTL activity coefficients, solver
messages, recycle status and residuals, component and energy balances) and `*_resolved.dwxmz`; the submitted files
are not overwritten. The archived run (20 Oct 2026, participant's PC) is in `reproduction/`; it was run on byte-identical
copies of the two submitted files (named `..._RR2.dwxmz` / `..._HI.dwxmz` on the PC). `nrtl_params.py` (pure Python,
unit-tested) holds the target pairs and the mismatch check; it was factored out of the build script after that run.

## A. One-time setup (≈15 min)
1. Install DWSIM for Windows from https://dwsim.org (Downloads → Windows installer). Default folder:
   `C:\Users\<you>\AppData\Local\DWSIM`. Open DWSIM once and close it (this lets it finish first-run setup).
2. Install Python 3.11 or 3.12 for Windows from python.org, ticking **"Add python.exe to PATH"**.
   (pythonnet does not yet support every newest Python release; 3.11/3.12 are safe.)
3. Open **Command Prompt** (Win + R → `cmd`) and run:
   ```
   py -3.12 -m pip install pythonnet pywin32
   ```
4. Copy this `dwsim` folder somewhere simple, e.g. `C:\P1\dwsim`.

## B. Build and converge (≈2–5 min per case)
```
cd C:\P1\dwsim
py -3.12 build_dwsim_flowsheet.py --design design_for_dwsim.json                       # final design
py -3.12 build_dwsim_flowsheet.py --design design_for_dwsim_heat_integrated.json --tag _HI
```
If DWSIM is not in the default folder, add `--dwsim "C:\path\to\DWSIM"`.

Each run goes through the PS route and saves after every step:

| Step | Flowsheet | File |
|---|---|---|
| A | C-101 alone, fresh-solvent feed | `P1_stepA_C101_fresh_solvent[_HI].dwxmz` |
| B | + V-101 valve + C-102 (open loop) | `P1_stepB_two_columns[_HI].dwxmz` |
| C | + P-102 pump, (E-102 interchanger for _HI), E-101 cooler, make-up + M-101 mixer, REC-1 recycle | `P1_final_closed_loop[_HI].dwxmz` |

It also writes `dwsim_results_A/B/C[_HI].json`. Keep the console text.

**If a column does not converge**
- Rerun with another solver, either `--solver "Modified Wang-Henke (Bubble Point)"` or `--solver "Wang-Henke (Bubble Point)"`.
- Or build step by step with `--steps A`, then `--steps AB`.
- If C-101 still fails, open `P1_stepA...dwxmz` in the GUI:
  1. Column → *Initial Estimates* → tick *Use temperature estimates*.
  2. Paste the stage temperatures from `python_model_reference.C101_T_profile_C` in the design file.
  3. Solve.

## C. Check that it really converged
The submitted final files keep their NRTL pairs (fixed 20 Oct). The wrapper re-applies and verifies them anyway:
```
py -3.12 reproduce_dwsim.py                      # both final files in ../submission/
py -3.12 reproduce_dwsim.py --dwsim "D:\DWSIM"   # if DWSIM is not in %LOCALAPPDATA%\DWSIM (or set P1_DWSIM_DIR)
```
A file passes only if (`acceptance.py`): no solver messages, every recycle converged, worst relative component balance
<= 1e-3, whole-process energy balance <= 1e-4 of the reboiler duty, and the NRTL read-back matched (a mismatch, a
missing, reversed, truncated or non-finite pair aborts before any solve). Then compare with the Python model:
`python experiments/dwsim_compare.py` (from the package root; writes `results/dwsim_vs_python*.csv`).
The submitted final files keep their parameters; for any older file, re-enter the pairs of section E/F before pressing Solve.

## D. What the script sets (so the GUI case can be audited)
- **Compounds:** Ethanol, Water, Ethylene glycol (ChemSep database).
- **Property package:** NRTL, with three binary pairs entered explicitly:

| Pair (i / j) | A12 (cal/mol) | A21 (cal/mol) | α12 | Source |
|---|---|---|---|---|
| Ethanol / Water | −57.9601 | 1241.7396 | 0.2937 | DWSIM databank (DECHEMA), kept |
| Ethanol / Ethylene glycol | 390.366 | 78.937 | 0.30 | regressed to Kamihama et al. 2012 (replaces DWSIM default 1644.05 / −203.77) |
| Ethylene glycol / Water | −310.450 | 262.181 | 0.30 | regressed to Kamihama et al. 2012 (pair absent from DWSIM databank) |

  τij = Aij/(R·T) with R = 1.98721 cal/mol K. This is DWSIM's own NRTL convention, checked in `Models/NRTL.vb`. The exact values are in `design_for_dwsim*.json → nrtl_pairs`.
- **Columns:**
  - Stage count includes the condenser (first stage) and the reboiler (last stage). Feed stages are counted from the top, with the condenser as stage 0, as in the Python model.
  - Top pressure is set directly.
  - `ColumnPressureDrop` = ΔP per stage × (N − 1).
  - Condenser spec is the reflux ratio; reboiler spec is the bottoms molar flow; solver is Naphtali–Sandholm.
- **Rectified spirit:** 35 °C, 3 kg/cm²(g), flows from the OIML conversion. For the `_HI` case, E-102 (CalcTempHotOut) heats it to 95 °C with the hot lean EG.
- **Make-up EG:** pure, 35 °C, flow = losses predicted by the Python model.

## E. GUI fallback for the custom NRTL pairs (if the API step fails)
1. Simulation → **Property Packages** → select *NRTL* → **Configure** (or double-click the package).
2. Open the **Interaction Parameters** tab. The grid lists compound pairs with columns
   A12, A21, alpha12 (cal/mol, and B/C columns that stay 0).
3. For **Ethanol / Ethylene glycol** overwrite A12 = 390.366, A21 = 78.937, alpha12 = 0.3.
   Check the row order: if the row reads *Ethylene glycol / Ethanol*, enter A12 = 78.937 and A21 = 390.366,
   because A12 always belongs to the first-named compound.
4. For **Ethylene glycol / Water** (shown blank or estimated): A12 = −310.450, A21 = 262.181, alpha12 = 0.3.
   For a row reading *Water / Ethylene glycol*, enter A12 = 262.181 and A21 = −310.450.
5. Leave Ethanol / Water at the databank values. Click **OK**, re-solve, and save.
6. Verify the package by plotting a binary T-x-y for EtOH–EG at 1 atm (Utilities → Binary Envelope).
   It should pass through 0.177 / 116.6 °C and 0.810 / 83.2 °C (Kamihama et al., bubble points).

## F. Reopening and re-solving a saved file (history: files saved BEFORE the 20 Oct fix)
What was checked (files in `run_selected/`):
- (Checked on the optimiser-reflux file in `run_selected/optimizer_reflux_0495/`; the behaviour is a property of DWSIM, not of the design.)
- An earlier script (`reopen_check.py`, now superseded by `reproduce_dwsim.py`) loaded `P1_final_closed_loop.dwxmz`, re-applies the regressed pairs, solves (no errors), saves.
  Log: `reopen2_log.txt`.
- `run_selected/optimizer_reflux_0495/reopen_read.py` opens the saved file **without solving** and reads the stored results -> `reopen_read.json`:
  recycle converged; glycol make-up 166.6 g/h vs EG leaving 167.9 g/h; same solution as the original run.
- Pairs present on open (`pairs_on_open`): Ethanol/Water (databank, unchanged) and Ethanol/Ethylene glycol **with
  DWSIM's databank values (1644.05 / −203.77 / 0.37), not the regressed ones**; Water/Ethylene glycol is missing and
  DWSIM estimates −670.72 / 669.14 / 0.2 at the next solve (`reopen2_log.txt`).
- With those fall-back pairs the Python model gives a different answer (99.98 % v/v, almost no glycol slip), so a
  re-solve without re-entering the pairs is **not** the validated model.

To re-solve in the GUI: open the file, then enter both regressed pairs as in section E (Water / Ethylene glycol:
A12 = 262.1809, A21 = −310.4497, α = 0.3; Ethanol / Ethylene glycol: A12 = 390.3655, A21 = 78.9366, α = 0.3), then
press Solve. Or run `py -3.12 reproduce_dwsim.py`, which does the same by script and aborts on any parameter mismatch.

## G. C-102 reflux margin (A22)
At the optimiser's C-102 reflux (0.495) the EG slip into the C-102 water distillate is very sensitive to EG
volatility; DWSIM gave 169 g/h of glycol loss against 39 g/h in Python. The final design raises the reflux 5 %
(0.520): DWSIM then gives 8.1 g/h against 7.0 g/h in Python. `design_for_dwsim.json` is the final design.

## H. Heat-integrated design (`run_heat_integrated/`, `submission/*_HI.dwxmz`)
Closed loop with E-102 and a second recycle block (REC-2) on the preheated spirit: converged, no DWSIM errors
(20 Oct 2026). The preheated spirit is fed straight to the C-101 feed stage (adiabatic flash there, as in the Python
model). A first version with a separate letdown valve converged too but raised the C-101 reboiler duty by ~66 kW over
the direct-feed case, so the valve is not simulated; it is a control valve at the column inlet in the plant.

## I. Extra checks (`dwsim_extra_checks.py`)
Computes DWSIM's own ethanol/water bubble-point envelope at 101.325 kPa (to locate DWSIM's azeotrope directly) and
opens/solves each final file WITHOUT restoring the NRTL pairs (what a user gets by pressing Solve). It was launched on the
participant's PC on 20 Oct 2026; the log showed DWSIM estimating the missing water/EG pair during the unaided solve, but
the link to the PC dropped before the results could be retrieved, so no result from it is used or claimed.
Update 20 Oct 2026, 12:31: the envelope part was re-run (`--envelope-only`) and completed: DWSIM's own azeotrope with this
package is x = 0.868 at 351.53 K (`reproduction/dwsim_binary_envelope.json`), identical to the Python model. The unaided
open-and-solve of the OLD files is superseded by the persistence fix (the new files were solved without restoration).
