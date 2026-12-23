# Case 45 · Automatic categorical: PK + score 0/1/2, Emax raising, 4 doses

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
45_auto_cat_pk_emax  (data.csv = data_nonmem/sim_auto_cat_pk_emax_rsnlme.csv)

1. Library: PK - 1 compartment, oral (or the final model of the PK automatic route).
2. Data tab: data.csv -> Load. id = ID, time = TIME, Aa = AMT, CObs = CONC.
3. Model builder > tab Automatic > 'What do you want the app to do automatically?': A categorical score. Score column SCORE; 'What drives the score?' the concentration of the PK model (C); shape 'Emax: the drug raises the score'; strata DOSE; random effect on a ticked.
4. Run tab: Cores 4 (optional). Automatic tab: 'Run the categorical score automatically'.
5. Tab 3: step 2 shows the fit of the empirical logits (LOGIT_FIT/logit_fit.png: points = empirical logits per stratum x time, line = fitted); step 3 fits multi() from those values.
6. When asked: VPC 'VPC', stratify by DOSE, 200 replicates.
7. Expected: logits flat at dose 0, rising and falling with C at 25 / 50 / 100. Logit fit a -1.66, b 4.50, ec50 7.28, d 1.14 (PK pre-fit V 10.5, Ka 1.01, Cl 1.14); categorical model (Laplacian) a -2.33, b 4.84, ec50 4.62, d 1.52, omega(a) 0.98 (truth -2.5, 4, 3, 1.5, 1); VPC 94 % of bins x levels inside.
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
| a | -2.50 |
| b | 4.00 |
| ec50 | 3.00 |
| d | 1.50 |
| omega_a | 1.00 |
| omega_PK | 0.10 |
| prop_err | 0.15 |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-23.
