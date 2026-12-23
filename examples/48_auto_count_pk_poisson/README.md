# Case 48 · Automatic count: PK + Poisson counts, 14 daily doses, Emax without baseline, time factor exp(-k*t) tested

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
48_auto_count_pk_poisson  (data.csv = data_nonmem/sim_1cmt_oral_count_time_emax_md_rsnlme.csv)

1. Library: PK - 1 compartment, oral.
2. Data tab: data.csv -> Load. id = ID, time = TIME, Aa = AMT, ADDL = ADDL, II = II, CObs = CONC.
3. Model builder > tab Automatic > 'What do you want the app to do automatically?': Count data. Count column COUNT; driven by C; drug effect 'Emax, no baseline: X/(X + EC50)'; time 'Exponential: exp(-k*t)', test the time factor ticked; distribution 'Let the app decide'; strata DOSE.
4. Run tab: Cores 4 (optional). Automatic tab: 'Run the count data automatically'.
5. Tab 3, step 1: variance / mean 1.42, zeros 46 % vs 44 % Poisson -> Poisson and negative binomial fitted.
6. Step 2: RATE_FIT/rate_fit.png (points = pooled rates per stratum x time at the interval midpoints, line = fitted hazard). Step 3: the count models compared (auto_structural_models.csv).
7. When asked: VPC 'VPC', stratify by DOSE, 200 replicates.
8. Expected: rate fit h0 0.355, EC50 1.38, k 0.0027. Poisson kept (negative binomial p = 1); the time factor is needed (-2LL + 264 without it, p = 2e-59). Estimates h0 0.399, k 0.0030, EC50 2.09; PK V 52, Cl 5.00, Ka 1.03 (truth 0.4, 0.003, 2; 50, 5, 1). VPC: mean count 92 %, zeros 95 % of the bins inside.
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
| CL | 5.000 |
| V | 50.000 |
| Ka | 1.000 |
| h0 | 0.400 |
| k | 0.003 |
| EC50 | 2.000 |
| CV_CL | 0.300 |
| CV_V | 0.250 |
| CV_Ka | 0.300 |
| CV_h0 | 0.300 |
| CV_EC50 | 0.300 |
| PK_prop_SD | 0.100 |
| PK_add_SD | 0.010 |
| II | 24.000 |
| ADDL | 13.000 |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-23.
