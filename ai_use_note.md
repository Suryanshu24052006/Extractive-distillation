# AI-use note (P1)

**Tool:** Claude (Anthropic), in a cloud Python workspace, under the participant's direction.


**What it was used for**
- Drafting the report text.
- Finding published data: the OIML R22 density formula; Kamihama et al. (2012) VLE data read from the
  NIST ThermoML record; a vacuum-azeotrope reference; DWSIM's parameter files and automation API read
  from its public source code.

**How the output was checked**

- `pytest` (`tests/test_p1.py`, 28 checks, incl. a regression test that an unconverged recycle is rejected, a check of the glycol-slip analysis and of the final design's reflux margin) verifies the unit conversions against pure-component densities,
  the steam/cooling-water rules, the vectorised vs scalar models, mass and energy balance closure of both
  columns, the azeotrope values (including the known composition miss), the OIML density anchor, and that
  the selected design meets every constraint and is deterministic.
- The property model was accepted only after predicting 33 ternary VLE points not used to fit any parameter (they
  were, however, used to choose among six candidate packages, which the report states).


- **DWSIM cross-check:** For the final design theclosed loop converged with no DWSIM errors; purity, duties and temperatures agree with the Python model and both
  predict a small glycol loss (`results/dwsim_vs_python.csv`). At the optimiser's lower C-102 reflux DWSIM predicted
  about 4x more glycol loss; `experiments/glycol_slip_check.py` shows a ~1 % change in EG vapour pressure reproduces
  this — a plausible explanation, not an established cause — and the final design carries a 5 % C-102 reflux margin
  (A22) because of it.
- The ThermoML data are kept with their DOI in `validation/experimental_data.py` so they can be re-checked
  against the source; the OIML density formula is checked against pure-component densities by tests.


