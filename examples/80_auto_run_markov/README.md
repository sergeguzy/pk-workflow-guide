# Case 80 · Automatic, Everything in one run: a continuous-time Markov process with 3 states, drug effect none / linear / Emax

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A_expected
- **Estimation method:** Laplacian

## Files

| File | What it is |
|---|---|
| `A_expected.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_expected.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `A_expected_SIMULATION.pml` | expected PML of the simulation (button 'PML of the simulation') |
| `data.csv` | the dataset to load in the app (simulated, known true values) |
| `pictures` |  |
| `README.md` | this file |
| `steps.txt` | what to click, in order (short form) |
| `true_parameters.csv` | the true parameter values of the simulation |
| `WALKTHROUGH.docx` |  |
| `WALKTHROUGH.html` |  |
| `WALKTHROUGH.md` |  |

## How to test

No PowerPoint yet for this case: follow `steps.txt` (below).

1. Start the app (`PK_workflow_app.R`) and create a new project for this case.
2. Do the steps of `steps.txt`:

```
80_auto_run_markov  (data.csv = data_nonmem/sim_auto_run_pk_markov_rsnlme.csv)

1. Guided tab: describe each model by answering the questions, and 'Add to my list of models' after each one: a continuous-time Markov process STATE with 3 states (0, 1, 2), transitions between neighbours, and as drug effect on the way up (1) none, (2) linear, (3) Emax.
2. Build and show the diagram (the last model): it comes into the builder.
3. Data tab: data.csv -> Load. id = ID, time = TIME, Aa1 = AMT, CObs = CONC, STATE = STATE, ADDL, II.
4. Automatic tab > 'What do you want the app to do automatically?': 'Everything in one run'. PK models to test: 1 compartment, 2 compartments; covariates WT, AGE, SEX; strata DOSE.
5. Cores 4 (optional). 'Run everything in one run'. No question on the way; about 8 min.
6. Tab 3, expected: PK: 1 compartment kept (2 compartments p = 0.94), WT on V and on Cl (-2LL -102.8), SEX rejected. Responses: the drug effect is needed (linear: -2LL -61.6) and Emax beats linear (AIC -15.3). No covariate search on the states (no random effect on the rates). Final: V 21.0, Cl 2.02, Ka 1.04, WT on V 0.97, WT on Cl 0.78; kS0S1 0.0090, kS1S2 0.0079, kS1S0 0.0207, kS2S1 0.0147, EmaxUp 3.7, EC50Up 1.8 (truth 20, 2, 1, 1, 0.75; 0.008, 0.006, 0.02, 0.015, 5, 2). The search alone gives almost the same values: auto_search_vs_nlme.csv.
7. Expected VPC (FINAL_MODEL folder): CObs by DOSE inside the bands, the proportion of subjects in each state by DOSE mostly inside (30 subjects per dose).
8. Compare FINAL_MODEL with A_expected.mdl (the true model at the true values); auto_search_vs_nlme.csv = the starting values found by the search next to the NLME estimates.
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_expected.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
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
| Ka | 1.000 |
| V | 20.000 |
| Cl | 2.000 |
| WT_on_V | 1.000 |
| WT_on_Cl | 0.750 |
| omega2_V | 0.040 |
| omega2_Cl | 0.060 |
| omega2_Ka | 0.040 |
| prop_SD | 0.100 |
| k01 | 0.008 |
| k12 | 0.006 |
| k10 | 0.020 |
| k21 | 0.015 |
| Emax | 5.000 |
| EC50 | 2.000 |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-24.
