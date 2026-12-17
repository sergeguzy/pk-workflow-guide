# Case 47 · Automatic categorical: PK + score 1/2/3 (recoded), sigmoid Emax (Hill), actual times (binned)

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A_expected
- **Estimation method:** Laplacian

## Files

| File | What it is |
|---|---|
| `A_expected.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_expected.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `data.csv` | the dataset to load in the app (simulated, known true values) |
| `data_recoded.csv` | results of the check script (for reference) |
| `pictures` |  |
| `README.md` | this file |
| `steps.txt` | what to click, in order (short form) |
| `true_parameters.csv` | the true parameter values of the simulation |
| `WALKTHROUGH.docx` |  |
| `WALKTHROUGH.html` |  |
| `WALKTHROUGH.md` |  |

## How to test

No PowerPoint yet for this case: follow `steps.txt` (below).

1. Start the app (`PK_workflow_app.R`) and open the ready test project of this case (window "Which project?", search `test_` + the case number, "Open the selected project"); it holds a copy of this folder in `case_files`.
2. Do the steps of `steps.txt`:

```
47_auto_cat_pk_hill  (data.csv = data_nonmem/sim_auto_cat_pk_hill_rsnlme.csv)

1. Library: PK - 1 compartment, oral; Responses tab: CObs error 'proportional' (the data have a proportional error only; the expected model uses it).
2. Data tab: data.csv -> Load. id = ID, time = TIME, Aa = AMT, CObs = CONC.
3. Model builder > tab Automatic > 'What do you want the app to do automatically?': A categorical score. Score column SCORE (levels 1, 2, 3: recoded 0, 1, 2 for the fit, CATEGORY_MAP.csv); driven by C; shape 'Sigmoid Emax (Hill): raises the score'; strata DOSE; random effect on a ticked.
4. Run tab: Cores 4 (optional). Automatic tab: 'Run the categorical score automatically'.
5. Tab 3: step 2 shows the fit of the empirical logits (LOGIT_FIT/logit_fit.png: points = empirical logits per stratum x time, line = fitted); step 3 fits multi() from those values.
6. When asked: VPC 'VPC', stratify by DOSE, 200 replicates.
7. Expected: times binned (25 bins per dose, 150 logit points). Logit fit a -2.11, b 2.97, gam 2.59, ec50 3.13, d 1.33 (PK pre-fit V 9.95, Ka 1.10, Cl 1.08); categorical model a -3.10, b 6.58, gam 2.10, ec50 4.76, d 1.97, omega(a) 0.50 (truth -3, 5, 3, 4, 2, 0.5); VPC 98 % inside. No standard errors: the additive error CEps of the PK goes to ~0 (the data have a proportional error only) - remove it (proportional error) to get them.
8. Compare FINAL_MODEL with A_expected.mdl (same model, true values) and auto_logit_vs_categorical.csv (logit fit vs categorical estimates).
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
| tvKa | 1.00 |
| tvV | 10.00 |
| tvCl | 1.00 |
| a | -3.00 |
| b | 5.00 |
| ec50 | 4.00 |
| gam | 3.00 |
| d | 2.00 |
| omega_a | 0.50 |
| omega_PK | 0.10 |
| prop_err | 0.15 |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-17.
