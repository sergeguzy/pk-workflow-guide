# Case 78 · Automatic, Everything in one run: the PK and its covariates, then a count + a score on that PK, then their covariates

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A_expected
- **Estimation method:** Laplacian

## Files

| File | What it is |
|---|---|
| `A_expected.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_expected.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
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
78_auto_run_count_score  (data.csv = data_nonmem/sim_auto_chain_pk_count_score_rsnlme.csv)

1. Guided tab: describe each model by answering the questions, and 'Add to my list of models' after each one: (1) a count COUNT with a linear drug effect + a score SCORE (3 levels); (2) the same with an Emax drug effect on the count.
2. Build and show the diagram (the last model): it comes into the builder.
3. Data tab: data.csv -> Load. id = ID, time = TIME, Aa1 = AMT, CObs = CONC, COUNT = COUNT, SCORE = SCORE, ADDL, II.
4. Automatic tab > 'What do you want the app to do automatically?': 'Everything in one run'. PK models to test: 1 compartment, 2 compartments; covariates WT, AGE, SEX; strata DOSE.
5. Cores 4 (optional). 'Run everything in one run'. No question on the way; about 7 min.
6. Tab 3, expected: PK: 1 compartment kept (2 compartments p = 0.53), WT on V and on Cl (-2LL -43.8). Responses: the Emax model wins (AIC -17). Covariates of the responses: SEX on h0 (-2LL -78), WT rejected. Final: V 20.9, Cl 2.14, Ka 0.97, WT on V 0.99, WT on Cl 0.88, h0 0.077 and SEX = 1 x 2.0, Emax 2.4, EC50 0.83, a -2.96, b 4.22, ec50 1.40, d 2.21 (truth 20, 2, 1, 1, 0.75, 0.08, x 2, 3, 2, -3, 4, 1, 2).
7. Expected VPC (FINAL_MODEL folder): CObs, the mean count and the fraction of each score level by DOSE inside the bands.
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
| Ka | 1.00 |
| V | 20.00 |
| Cl | 2.00 |
| WT_on_V | 1.00 |
| WT_on_Cl | 0.75 |
| omega2_V | 0.04 |
| omega2_Cl | 0.06 |
| omega2_Ka | 0.04 |
| prop_SD | 0.10 |
| CNT_h0 | 0.08 |
| CNT_Emax | 3.00 |
| CNT_EC50 | 2.00 |
| CNT_h0_SEX1_factor | 2.00 |
| omega2_h0 | 0.05 |
| SC_a | -3.00 |
| SC_b | 4.00 |
| SC_ec50 | 1.00 |
| SC_d | 2.00 |
| omega2_a | 0.40 |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-24.
