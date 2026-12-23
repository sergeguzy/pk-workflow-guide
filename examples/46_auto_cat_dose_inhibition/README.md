# Case 46 · Automatic categorical: no PK, score 0-3 driven by DOSE, Emax lowering (inhibition)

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

1. Start the app (`PK_workflow_app.R`) and open the ready test project of this case (window "Which project?", search `test_` + the case number, "Open the selected project"); it holds a copy of this folder in `case_files`.
2. Do the steps of `steps.txt`:

```
46_auto_cat_dose_inhibition  (data.csv = data_nonmem/sim_auto_cat_dose_inhib_rsnlme.csv)

1. Start empty: no PK model.
2. Data tab: data.csv -> Load. id = ID, time = TIME.
3. Model builder > tab Automatic > 'What do you want the app to do automatically?': A categorical score. Score column SCORE; 'What drives the score?' a column of the dataset: DOSE; shape 'Emax: the drug lowers the score (inhibition)'; strata DOSE; random effect on a ticked.
4. Run tab: Cores 4 (optional). Automatic tab: 'Run the categorical score automatically'.
5. Tab 3: step 2 shows the fit of the empirical logits (LOGIT_FIT/logit_fit.png: points = empirical logits per stratum x time, line = fitted); step 3 fits multi() from those values.
6. When asked: VPC 'VPC', stratify by DOSE, 200 replicates.
7. Expected: the model gets a clock state Tclock (deriv = 1) so that the engine keeps the time course in the VPC. Logit fit a 0.60, b 2.56, ec50 66.7, d 0.91, e 1.20; categorical model a 0.82, b 3.28, ec50 59.0, d 1.19, e 1.59, omega(a) 0.79 (truth 1, 3, 40, 1.2, 1.5, 0.8).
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
| a | 1.0 |
| b | 3.0 |
| ec50 | 40.0 |
| d | 1.2 |
| e | 1.5 |
| omega_a | 0.8 |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-23.
