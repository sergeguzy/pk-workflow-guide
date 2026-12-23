# Case 50 · Automatic count: PK + zero-inflated Poisson, Emax with baseline, actual times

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
50_auto_count_pk_zip  (data.csv = data_nonmem/sim_auto_cnt_pk_zip_rsnlme.csv)

1. Library: PK - 1 compartment, oral; Responses tab: CObs error 'proportional' (the data have a proportional error only).
2. Data tab: data.csv -> Load. id = ID, time = TIME, Aa = AMT, CObs = CONC.
3. Model builder > tab Automatic > 'What do you want the app to do automatically?': Count data. Count column COUNT; driven by C; drug effect 'Emax with baseline'; time None; distribution 'Let the app decide'; strata DOSE.
4. Run tab: Cores 4 (optional). Automatic tab: 'Run the count data automatically'.
5. Tab 3, step 1: variance / mean 6.1, zeros 43.5 % observed vs 17.6 % Poisson; each subject counts at its own times -> binned midpoints.
6. Step 2: RATE_FIT/rate_fit.png (points = pooled rates per stratum x time at the interval midpoints, line = fitted hazard). Step 3: the count models compared (auto_structural_models.csv).
7. When asked: VPC 'VPC', stratify by DOSE, 200 replicates.
8. Expected: rate fit h0 0.459, Emax 2.28, EC50 6.1. Zero-inflated Poisson kept (NB beats Poisson p = 2e-63, ZIP better on AIC, ZINB p = 0.09). Estimates h0 0.511, Emax 2.78, EC50 5.5, logitZ -1.091 = 25 % extra zeros (truth 0.5, 2, 3, -1.099); PK V 9.69, Ka 1.01, Cl 1.00. VPC: mean count 90 %, zeros 100 % inside.
9. Compare FINAL_MODEL with A_expected.mdl (true model and values) and auto_rate_vs_count.csv (rate fit vs count estimates).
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
| tvKa | 1.000000 |
| tvV | 10.000000 |
| tvCl | 1.000000 |
| h0 | 0.500000 |
| Emax | 2.000000 |
| EC50 | 3.000000 |
| logitZ | -1.098612 |
| omega_h0 | 0.200000 |
| omega_PK | 0.100000 |
| prop_err | 0.150000 |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-23.
