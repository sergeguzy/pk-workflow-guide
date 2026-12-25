# Case 79 · Automatic, Everything in one run: a biomarker (indirect response) + a time to event; the search must choose the mechanism of the biomarker

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A_expected
- **Estimation method:** Laplacian

## Files

| File | What it is |
|---|---|
| `A_expected.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_expected.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `data.csv` | the dataset to load in the app (simulated, known true values) |
| `README.md` | this file |
| `steps.txt` | what to click, in order (short form) |
| `true_parameters.csv` | the true parameter values of the simulation |

## How to test

No PowerPoint yet for this case: follow `steps.txt` (below).

1. Start the app (`PK_workflow_app.R`) and create a new project for this case.
2. Do the steps of `steps.txt`:

```
79_auto_run_biomarker_event  (data.csv = data_nonmem/sim_auto_run_pk_biomarker_event_rsnlme.csv)

1. Guided tab: describe each model by answering the questions, and 'Add to my list of models' after each one: (1) an indirect response 4 (stimulation of the loss) + a time to event EVENT with an Emax drug effect; (2) an indirect response 1 (inhibition of the production) + EVENT without drug effect; (3) an indirect response 1 + EVENT with Emax.
2. Build and show the diagram (the last model): it comes into the builder.
3. Data tab: data.csv -> Load. id = ID, time = TIME, Aa1 = AMT, CObs = CONC, EVENT = EVENT, ADDL, II; RObs (the biomarker) = EFFECT, chosen by hand.
4. Automatic tab > 'What do you want the app to do automatically?': 'Everything in one run'. PK models to test: 1 compartment, 2 compartments; covariates WT, AGE, SEX; strata DOSE.
5. Cores 4 (optional). 'Run everything in one run'. No question on the way; about 30 min.
6. Tab 3, expected: PK: 1 compartment kept (2 compartments p = 0.056), WT on V and on Cl (-2LL -110.6). Responses: indirect response 1 beats 4 (AIC -227); the drug effect on the event is needed (-2LL -38.3, p = 5e-9). Covariates of the responses: SEX on the baseline of the biomarker (-2LL -111), WT rejected. Final: V 20.0, Cl 2.11, Ka 1.00, R0 99.3 and SEX = 1 x 1.32, Kout 0.079, IC50 0.98, Imax 0.85, SD 3.9 (truth 20, 2, 1, 100, x 1.3, 0.08, 1, 0.85, 4). Event: h0 0.0009, Emax 12.1, EC50 8.9 (truth 0.0007, 8, 2): with ONE event per subject the maximum and the EC50 are not known separately, but the hazard at the average concentration of each dose is within 20 % of the truth. No standard errors in this run.
7. Expected VPC (FINAL_MODEL folder): CObs and the biomarker by DOSE inside the bands, the Kaplan-Meier curve of the event by DOSE mostly inside.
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
| Ka | 1.0e+00 |
| V | 2.0e+01 |
| Cl | 2.0e+00 |
| WT_on_V | 1.0e+00 |
| WT_on_Cl | 7.5e-01 |
| omega2_V | 4.0e-02 |
| omega2_Cl | 6.0e-02 |
| omega2_Ka | 4.0e-02 |
| prop_SD | 1.0e-01 |
| R0 | 1.0e+02 |
| Kout | 8.0e-02 |
| Imax | 8.5e-01 |
| IC50 | 1.0e+00 |
| R0_SEX1_factor | 1.3e+00 |
| omega2_R0 | 2.0e-02 |
| omega2_Kout | 3.0e-02 |
| omega2_IC50 | 6.0e-02 |
| EFFECT_SD | 4.0e+00 |
| h0 | 7.0e-04 |
| Emax | 8.0e+00 |
| EC50 | 2.0e+00 |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-24.
