PY ?= python3 -W ignore
.PHONY: all validate optimise economics level3 sensitivity dwsim-export test

all: validate optimise economics level3 tables costs stages robustness glycol-slip sensitivity-open dwsim-export dwsim-compare report test

validate:
	$(PY) validation/vle_validation.py
	$(PY) validation/ternary_validation.py

optimise:
	cd optimization && P1_STEAM_MARGIN_K=0 $(PY) optimize.py --n 1500 --procs 2 --k 4 && $(PY) optimize.py --refine --k 4
	$(PY) experiments/finalise_design.py

economics:
	$(PY) experiments/economics.py
	$(PY) experiments/q2_q5_model_and_vacuum.py

level3:
	$(PY) experiments/level3_heat_integration.py

tables:
	$(PY) experiments/tables.py

costs:
	$(PY) experiments/cost_bases.py

stages:
	$(PY) experiments/stage_count.py

# Q1 / Q4 are 'Predict first' - run only after the predictions are in work_log.md (shared/ at the repo root; copied beside this folder for the zip)
sensitivity-open:
	$(PY) experiments/level2_sensitivity.py open

sensitivity:
	$(PY) experiments/level2_sensitivity.py predict

glycol-slip:
	$(PY) experiments/glycol_slip_check.py

robustness:
	$(PY) experiments/robustness.py
	$(PY) experiments/structural_check.py
	$(PY) experiments/mc_fixed_design.py

dwsim-compare:
	$(PY) experiments/dwsim_compare.py
	$(PY) experiments/cost_reconcile.py
	$(PY) experiments/equipment_check.py

report:
	$(PY) report/build_report.py

dwsim-export:
	$(PY) -c "import sys,json; sys.path.insert(0,'src'); from flowsheet import *; from robust import robust_simulate; d=Design(**json.load(open('results/opt_best.json'))['design']); export_for_dwsim(robust_simulate(d),'dwsim/design_for_dwsim.json'); h=Design(**json.load(open('results/level3_heat_integration.json'))['integrated_design']); export_for_dwsim(robust_simulate(h),'dwsim/design_for_dwsim_heat_integrated.json')"

test:
	$(PY) -m pytest -q tests
