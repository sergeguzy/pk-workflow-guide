# Case 36 · PK-driven continuous-time Markov model of adverse-event severity (states 0/1/2, neighbour moves, linear drug effect on worsening, exp(Beta*C) on recovery), 4 dose levels Q3W; folder also holds the fit outputs (GOF, VPCs, estimates) and the scripts that simulate, fit and plot

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A
- **Estimation method:** Laplacian

## Files

| File | What it is |
|---|---|
| `36_ctmc_pk_severity_q3w_test_steps.pptx` | **the PowerPoint to follow**: every click, and what you should see after it |
| `A_ctmc_q3w.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_ctmc_q3w.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `A_ctmc_q3w_SIMULATION.pml` | expected PML of the simulation (button 'PML of the simulation') |
| `data.csv` | the dataset to load in the app (simulated, known true values) |
| `fit_results_and_scripts` | **the complete analysis**: fit outputs (estimates, GOF, VPCs, tables) and the R scripts that simulate the data, fit the model and draw every figure (see below) |
| `pictures` |  |
| `README.md` | this file |
| `reference_fit.csv` | the fit your run should reach: each expected model fitted from starting values away from or near the truth (-2LL, estimates, SE) |
| `steps.txt` | what to click, in order (short form) |
| `true_parameters.csv` | the true parameter values of the simulation |
| `WALKTHROUGH.docx` |  |
| `WALKTHROUGH.html` |  |
| `WALKTHROUGH.md` |  |

## How to test

**Open `36_ctmc_pk_severity_q3w_test_steps.pptx` and follow it slide by slide.** Each step says where to click and what you should see.
The short version is below.

1. Start the app (`PK_workflow_app.R`) and open the ready test project of this case (window "Which project?", search `test_` + the case number, "Open the selected project"); it holds a copy of this folder in `case_files`.
2. Do the steps of `steps.txt`:

```
36_ctmc_pk_severity_q3w  (data.csv = data_nonmem/sim_ctmc_q3w_rsnlme.csv)

1. Open the ready project test_36_ctmc (Which project?). Model builder: Library: PK model 'PK - 1 compartment, oral', PD 'No PD' -> 'Build the PK/PD model'. Data: data.csv -> Load; Aa = AMT, CObs = CONC.
2. Model builder, 'Kind of model' (top): Both (a standard model that drives a Markov process) - after opening the PK model.
3. Responses > Markov: column STATE; 'Create the state compartments' (S0, S1, S2 with all 6 transitions).
4. Flows table: remove (x) S0 -> S2 and S2 -> S0 (moves only between neighbouring states: 0 <-> 1 <-> 2); then 'Add / update the Markov response' (start state 0, initial rates from the observed transitions).
5. 'Drug effect and random effects on the rates': S0 -> S1, drug factor 'Linear: 1 + Slope*X', X = C, 'Set the drug effect'; the same for S1 -> S2; S2 -> S1, drug factor 'Exponential: exp(Beta*X)', X = C, 'Set the drug effect' (Beta starts at 0; a negative estimate = slower recovery from the severe state).
6.   tick kS0S1 and kS1S2, 'Set the random effects' -> Laplacian.
7. Compare the PML with A_ctmc_q3w.mdl (identical before the initial estimates).
8. 3 Initial estimates: A. Pre-fit the PK, write the values. Run tab: Laplacian -> Run (about 5 min). Step 3: standard errors Yes, VPC stratified by DOSE: the share of patients in states 1 and 2 rises with the dose level. Compare with reference_fit.csv and fit_results_and_scripts/figures.
9. Truth (true_parameters.csv): Ka 4/day, V 50 L, Cl 8 L/day; kS0S1 0.02, kS1S0 0.25, kS1S2 0.02, kS2S1 0.25 per day; SlopeS0S1 = SlopeS1S2 = 1 L/mg; BetaS2S1 -0.15 L/mg; omega2 0.2 on kS0S1 and kS1S2.
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_ctmc_q3w.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
```

5. In the saved `.mmdl`, `##MAP`, `##COLDEF`, `##MODEL` and `##TABLES` must match the expected `.mmdl`.
   `##Author`, `##Description` and the extra `##ESTARGS` options (ODE solver, standard errors, fast optimization, sort) may differ.
6. Then the initial estimates, the fit and the VPC; compare with the results below.

The project folder is `Documents\PK_workflow\projects\<project name>` (names are cut to 15 characters).

## The dataset, the true model and the expected results

Not in the testing guide: `steps.txt` above and the files of this folder (`true_parameters.csv` when present) describe the case.

True parameters (`true_parameters.csv`):

| parameter | value |
|---|---|
| Ka | 4.00 |
| V | 50.00 |
| Cl | 8.00 |
| omega2_Ka | 0.10 |
| omega2_V | 0.10 |
| omega2_Cl | 0.10 |
| add_SD | 0.05 |
| prop_SD | 0.15 |
| kS0S1 | 0.02 |
| kS1S0 | 0.25 |
| kS1S2 | 0.02 |
| kS2S1 | 0.25 |
| SlopeS0S1 | 1.00 |
| SlopeS1S2 | 1.00 |
| BetaS2S1 | -0.15 |
| omega2_kS0S1 | 0.20 |
| omega2_kS1S2 | 0.20 |

Reference fit (`reference_fit.csv`): Laplacian fit of the expected model (`testing_shiny/reference_fits.R`, or the scripts below for case 36). 
Your fit in the app should end at about the same -2LL; a clearly higher -2LL means a local minimum (try other starting values).

| Variant | Parameter | Estimate | SE | Initial | True |
|---|---|---|---|---|---|
| A_ctmc_q3w | tvV | 52.04000 | 1.71 | 35 | 50 |
| A_ctmc_q3w | tvKa | 3.83100 | 0.151 | 6 | 4 |
| A_ctmc_q3w | tvCl | 7.95400 | 0.239 | 12 | 8 |
| A_ctmc_q3w | tvkS1S0 | 0.21880 | 0.0198 | 0.35 | 0.25 |
| A_ctmc_q3w | tvkS0S1 | 0.01963 | 0.00469 | 0.03 | 0.02 |
| A_ctmc_q3w | tvSlopeS0S1 | 0.99590 | 0.322 | 0.5 | 1 |
| A_ctmc_q3w | tvkS1S2 | 0.02373 | 0.017 | 0.03 | 0.02 |
| A_ctmc_q3w | tvSlopeS1S2 | 0.95160 | 0.855 | 0.5 | 1 |
| A_ctmc_q3w | tvkS2S1 | 0.25450 | 0.0557 | 0.15 | 0.25 |
| A_ctmc_q3w | tvBetaS2S1 | -0.09734 | 0.0458 | -0.05 | -0.15 |
| A_ctmc_q3w | tvCMultStdev | 0.14700 | 0.00537 | 0.25 | 0.15 |
| A_ctmc_q3w | CEps | 0.07359 | 0.02 | 0.1 | 0.05 |
| A_ctmc_q3w | omega2_nV | 0.09918 |  | 0.1 | 0.1 |
| A_ctmc_q3w | omega2_nKa | 0.10350 |  | 0.1 | 0.1 |
| A_ctmc_q3w | omega2_nCl | 0.08454 |  | 0.1 | 0.1 |
| A_ctmc_q3w | omega2_nkS0S1 | 0.30680 |  | 0.1 | 0.2 |
| A_ctmc_q3w | omega2_nkS1S2 | 0.25280 |  | 0.1 | 0.2 |
| A_ctmc_q3w | -2LL | 5347.57000 |  |  | 5353.4 |
| A_ctmc_q3w | RetCode | 3.00000 |  |  |  |

## Complete analysis: results and how to reproduce them

`fit_results_and_scripts/` holds the full analysis of this case, run outside the app with RsNLME:

| Folder | Content |
|---|---|
| `data/` | `data/ctmc_q3w_data.csv`, `data/trial.rds`, `data/true_parameters.csv`, `data/true_paths_summary.csv` |
| `model/` | `model/A_ctmc_q3w.mdl`, `model/A_ctmc_q3w.mmdl`, `model/A_ctmc_q3w_SIMULATION.pml` |
| `fit/` | `fit/A_ctmc_q3w_fit.mmdl`, `fit/ctmc_q3w_data.csv`, `fit/estimates.csv`, `fit/fit.rds`, `fit/fit_log.txt`, `fit/fitmodel_A_ctmc_q3w_fit_02`, `fit/se`, `fit/se_log.txt` |
| `figures/` | `figures/fig0_state_diagram.png`, `figures/fig1_pk_by_dose.png`, `figures/fig10_regimen_simulation.png`, `figures/fig2_algorithm_one_patient.png`, `figures/fig3_state_occupancy_by_dose.png`, `figures/fig4_transition_shares_by_dose.png`, `figures/fig5_time_in_states_by_dose.png`, `figures/fig6_vpc_state_shares.png`, `figures/fig7_vpc_transitions.png`, `figures/fig8_gof_pk.png`, `figures/fig9_vpc_pk.png` |
| `tables/` | `tables/fitted_parameters_used_for_simulation.csv`, `tables/observed_transition_shares.csv`, `tables/pk_residuals.csv`, `tables/regimen_simulation_q3w.csv`, `tables/time_in_states_by_dose.csv` |
| scripts | `ctmc_functions.R`, `fit_ctmc_q3w.R`, `make_figures.R`, `make_state_diagram.R`, `se_ctmc_q3w.R`, `simulate_ctmc_q3w.R` |

To reproduce everything (R with Certara.RsNLME, ggplot2, patchwork), from `fit_results_and_scripts` in PowerShell:

```powershell
Rscript simulate_ctmc_q3w.R   # the dataset (seed 2026) and the true paths
Rscript fit_ctmc_q3w.R        # Laplacian fit of model/A_ctmc_q3w.mmdl (about 5 min)
Rscript se_ctmc_q3w.R         # standard errors at the estimates (Fisher score)
Rscript make_figures.R        # all figures and tables (GOF, VPCs, regimen simulation)
```

Figures to compare with your run in the app: `figures/fig8_gof_pk.png` (PK GOF), `figures/fig9_vpc_pk.png` (PK VPC), `figures/fig6_vpc_state_shares.png`
(state VPC) and `figures/fig7_vpc_transitions.png` (transition VPC). The same example is section 6.6 of the DITTO analysis plan v0.2.

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-17.
