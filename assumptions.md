# Assumptions register

Every value used that is not given in the PS. "Basis" says why it is reasonable; "Effect" says what it
changes if wrong. Values given in the PS are not repeated here.

## Shared conventions
| # | Assumption | Value | Basis | Effect |
|---|---|---|---|---|
| S1 | kg/cm² → bar | 0.981 bar per kg/cm² (PS p.7); atmosphere 1.01325 bar | PS definition | LP 4.447 bar a / 147.5 °C, MP 10.82 bar a / 183.3 °C |
| S2 | Steam properties | IAPWS-IF97 (python `iapws`), saturated steam, condensate leaves saturated (no subcooling credit) | standard | latent heat LP 2121.5, MP 2002.1 kJ/kg |
| S3 | Year | 330 operating days × 24 h = 7,920 h | PS p.5 | annual figures |

## P1
| # | Assumption | Value | Basis | Effect |
|---|---|---|---|---|
| P1-A1 | % v/v ↔ mass fraction | OIML R 22 (1975) density formula, ρ(p, t) | international alcoholometric standard; checked: water 998.20, ethanol 789.24 kg/m³ at 20 °C | feed 91.86 wt %, product 99.18 wt % |
| P1-A2 | Reference temperature | 15.6 °C taken literally (60 °F = 15.56 °C) | PS wording | < 0.002 % v/v |
| P1-A3 | Product litres | litres of the ethanol–water mixture at 15.6 °C (OIML density); trace EG ignored in volume | PS "litre of product at 15.6 °C" | — |
| P1-A4 | Design margin on strength | product designed for ≥ 99.6 % v/v (spec 99.5) | covers the thermodynamic-**model** error: the ±2σ EtOH/EG parameter band keeps every re-optimised design ≥ 99.5 %. The OIML density is the international standard (uncertainty ~1e-6 ρ), so density is **not** the binding uncertainty — a 0.13 % error in ρ_EtOH shifts the product only ~0.13 % v/v (test `test_oiml_density_anchor_and_margin`). | small extra reflux/solvent |
| P1-A5 | Vapour phase | ideal gas | columns run ≤ 1.3 bar | — |
| P1-A6 | Liquid enthalpy | H_L = H_ig − ΔH_vap (ChemSep correlations); excess enthalpy neglected | DWSIM's default for activity-coefficient packages | duties within a few % |
| P1-A7 | Column ΔP | C-101 (trays): 0.7 kPa per theoretical stage; C-102 (vacuum, structured packing): 0.1 kPa per theoretical stage; condensers 0 | typical sieve-tray and packing values; applied consistently in Python and DWSIM | sets bottom pressure, hence bottom T vs the 150 °C limit |
| P1-A8 | Stages | theoretical (Murphree efficiency 1) | PS asks for theoretical design | real trays ≈ stages / 0.6–0.7 (capital only) |
| P1-A9 | Condensers | total, saturated reflux | standard | — |
| P1-A10 | CW use | return temperature set as high as allowed: min(42 °C, T_condensing − 5 °C); ρ 995 kg/m³, c_p 4.18 kJ/kg K | PS limits | CW volume |
| P1-A11 | Process–process exchanger approach | 10 °C (same as the steam rule) | conservative | heat-integration duty |
| P1-A12 | Glycol losses | only the vapour losses predicted by the model (product + water distillate); degradation, leaks and entrainment not modelled — treated as a sensitivity | no data given | make-up cost (see sensitivity) |
| P1-A13 | Make-up | pure EG, 35 °C, equal to the losses | PS p.5 | — |
| P1-A14 | Pumps / vacuum running cost | neglected | PS scope p.6 | — |
| P1-A15 | Sieve comparison basis | same product litres at 15.6 °C and same 7,920 h/yr | consistency | — |
| P1-A16 | Feed pressure | 3 kg/cm²(g) is enough to deliver the feed; no feed pump duty | PS feed condition | — |
| P1-A17 | Thermodynamic model | NRTL: EtOH/water DWSIM-DECHEMA; EtOH/EG and EG/water regressed to Kamihama et al. (2012), α = 0.3 | validated on 33 ternary points (parameters predicted, not fitted, to the ternary) | see validation |
| P1-A18 | Model selection | the 33 ternary points were used to **choose** among 6 candidate packages, so the quoted ternary AAD (0.22 K) and α AARD (3.4 %) are selection-optimistic; the EtOH/water azeotrope (not used in selection) is reproduced at Δx −0.026 — a stated limitation | — | report §validation |
| P1-A19 | Preheated feed (heat-integrated case) | at 95 °C the rectified spirit is above its bubble point (61.8 °C) at the C-101 feed-stage pressure (50.7 kPa). It enters through a letdown valve and flashes on the feed stage; enthalpy is conserved, so the duties are unchanged. Modelled as a feed at 95 °C with its liquid enthalpy; the stage equations do the flash. | an explicit letdown valve is implied, not a separate unit | stream table note |
| P1-A20 | Steam-approach design margin | LP steam used only if T_sat − T_process ≥ 12 °C (PS minimum 10 °C + 2 K) | keeps the reboiler on LP steam if the property model is off by the size of its 2σ uncertainty (§6 robustness) | optimum re-run with the rule (`optimize.py --refine`); set P1_STEAM_MARGIN_K=0 to reproduce the 10 °C design |
| P1-A21 | Robustness parameter set | each regressed NRTL pair moved to its 2σ confidence ellipse (main/minor axes of the regression covariance) | the parameters are almost perfectly correlated (−0.996, −0.9999), so independent ±2σ corners would be unphysical | §6 |
| P1-A22 | C-102 reflux margin | final design = optimiser's design with C-102 reflux ×1.05; design rule: EG slip into the C-102 water distillate ≤ 1 g/h | at the optimiser's reflux the slip is very steep in EG volatility (+1 % EG vapour pressure → 5× slip); DWSIM gave 4× Python's glycol loss there | `experiments/finalise_design.py`, `glycol_slip_check.py`, DWSIM run of both refluxes (§7); costs +0.003 ₹/L |
| P1-A23 | Joint parameter sampling | EtOH/EG and EG/water pairs sampled together, each from its own bivariate normal (regression covariance), independently of each other; EtOH/water pair and α fixed | the two pairs were regressed separately on different binary data sets, so no cross-covariance exists | `experiments/mc_fixed_design.py` (§6); a sample statistic, not a confidence bound |
| P1-A24 | Equipment screening | sieve trays 0.6 m spacing, 80 % flood (Souders–Brown C = 0.08 m/s), 10 % downcomer, 65 % tray efficiency; U = 1.0 (reboilers), 0.8 (condensers), 0.45 (E-102), 0.4 (E-101) kW/m²K | typical textbook screening values; mechanical design is out of PS scope | `experiments/equipment_check.py`; screening estimates, not a design |
| P1-A25 | Cost on DWSIM duties | DWSIM duties, temperatures and glycol balance costed with the same utility functions and prices; steam level judged by the PS 10 °C rule; E-101 inlet temperature from the Python loop | one consistent basis for both models | `experiments/cost_reconcile.py` |
