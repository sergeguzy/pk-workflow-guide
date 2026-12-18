# Case 49 · Automatic count: no PK, weekly counts, inhibition by DOSE, negative binomial chosen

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
49_auto_count_dose_nb  (data.csv = data_nonmem/sim_auto_cnt_dose_nb_rsnlme.csv)

1. Start empty: no PK model.
2. Data tab: data.csv -> Load. id = ID, time = TIME.
3. Model builder > tab Automatic > 'What do you want the app to do automatically?': Count data. Count column COUNT; driven by a column of the dataset: DOSE; drug effect 'Inhibition'; time None; distribution 'Let the app decide'; strata DOSE.
4. Run tab: Cores 4 (optional). Automatic tab: 'Run the count data automatically'.
5. Tab 3, step 1: variance / mean 2.79, zeros 29.7 % observed vs 18.4 % Poisson -> the four distributions are fitted.
6. Step 2: RATE_FIT/rate_fit.png (points = pooled rates per stratum x time at the interval midpoints, line = fitted hazard). Step 3: the count models compared (auto_structural_models.csv).
7. When asked: VPC 'VPC', stratify by DOSE, 200 replicates.
8. Expected: negative binomial kept (vs Poisson p = 4e-45; zero-inflated Poisson worse on AIC; zero-inflated NB p = 0.98). Rate fit h0 0.523, Imax 0.734, IC50 35.4; NB model h0 0.453, Imax 0.777, IC50 57.8, beta -0.635 (truth 0.5, 0.8, 50, -0.69). VPC: mean count and zeros 86 % of the bins inside.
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
| h0 | 0.5000000 |
| Imax | 0.8000000 |
| IC50 | 50.0000000 |
| beta | -0.6931472 |
| omega_h0 | 0.2000000 |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-18.
