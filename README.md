
# Fuel-Grade Ethanol by Ethylene-Glycol Extractive Distillation

Inter IIT Tech Meet 15.0 Prepathon, Chemical Process PS (P1). Author: Suryanshu Gautam Chandel, IIT (BHU) Varanasi.

## Screenshots

| Flowsheet | Thermodynamic validation |
|---|---|
| ![Flowsheet](report/fig_flowsheet.png) | ![VLE validation](report/fig_validation.png) |
| **Reflux sensitivity (Q1)** | **Pressure sensitivity (Q4)** |
| ![Reflux](report/fig_q1_reflux.png) | ![Pressure](report/fig_q4_pressure.png) |


**Read first:** `report/P1_report.pdf` (report-only editorial edition; page count in `editorial_verification.json`). Read `EDITORIAL_NOTES.md` before regenerating the report: the unchanged original builder can overwrite the edited wording.

## Reproduce
```
pip install -r requirements.txt          # plus the wkhtmltopdf binary for the PDF
make all                                 # validation -> optimisation -> economics -> Level 3 -> robustness -> report -> tests
make test                                # 28 checks
```
`make optimise` runs the 1,500-design screening at the PS 10 °C steam rule, then `--refine` with the 2 K design
margin (A20), then `finalise_design.py` (C-102 reflux margin, A22). `make sensitivity` runs the Q1/Q4 sweeps.

DWSIM reproduction (Windows, DWSIM 10.2, Python 3.11/3.12 + pythonnet), from the extracted package:
```
cd dwsim && py -3.12 reproduce_dwsim.py   # reopens both final .dwxmz, re-applies + verifies NRTL pairs, re-solves, balances
```

## Layout
| Path | What |
|---|---|
| `requirements_checklist.json` | official PS requirements (page, status PASS/PARTIAL/FAIL/NOT VERIFIED, evidence) |
| `src/` | % v/v conversion (OIML R22), property models, MESH column solver, flowsheet + recycle, utilities |
| `validation/` | azeotrope and binary VLE, 33-point ternary validation, EG/water and EtOH/EG regressions |
| `optimization/optimize.py` | screening + focused optimiser (`--refine` for the design-margin rule) |
| `experiments/` | economics, Q2/Q5, Level 3 heat integration, cost bases + flip number, stage count, robustness, Level-2 sweeps, tables |
| `dwsim/` | DWSIM 10.2 automation script, design export, runs on file, `RERUN_STEPS.txt` |
| `submission/` | the DWSIM `.dwxmz` files |
| `results/` | every computed number (json/csv) |
| `report/` | report source (generated md), figures, PDF |
| `work_log.md`, `assumptions.md`, `ai_use_note.md` | dated log, assumptions A1–A25, AI-use note |

## Status
- The design and supplied numerical studies are documented. Mandatory experimental azeotrope validation remains PARTIAL and the original Q1/Q4 predictions are missing; this is not a claim of full compliance.
- **Final design** = optimiser's design with C-102 reflux +5 % (A22, `experiments/finalise_design.py`); the optimiser's raw
  result is `results/opt_best_optimizer.json`.
- **DWSIM:** final design run in DWSIM 10.2 — closed loop converged (`submission/P1_final_closed_loop.dwxmz`); comparison in
  `results/dwsim_vs_python.csv` (`experiments/dwsim_compare.py`). The optimiser-reflux run (`submission/optimizer_reflux_0495/`)
  showed a 4x glycol-slip gap; a plausible (not established) explanation is in `experiments/glycol_slip_check.py`.
  Heat-integrated design: `submission/*_HI.dwxmz`. **Parameter persistence fixed** (20 Oct): the submitted files keep all three
  NRTL pairs and were opened and solved in DWSIM 10.2 without any restoration (`dwsim/reproduction/reproduce_dwsim_no_restore.json`);
  `dwsim/reproduce_dwsim.py` still restores and verifies them as a safeguard. Earlier-design files kept in `submission/previous_design_34kPa/`.