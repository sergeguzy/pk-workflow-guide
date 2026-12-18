# Case 40 · Automatic: IV infusion (duration column), strata DOSE

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A_selected (2 compartments)
- **Estimation method:** FOCE-ELS

## Files

| File | What it is |
|---|---|
| `A_selected.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_selected.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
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
40_auto_iv_infusion  (data.csv = data_nonmem/sim_2cmt_iv_infusion_rsnlme.csv)

1. Model builder > tab Automatic. 'The PK model': Let the app find the best PK model.
2. 'How is the drug given?': IV infusion -> 'Use this route: start from the 1-compartment model' (the builder now holds that model).
3. Data tab: data.csv -> Load. A1 = A1, Dur = DUR (infusion duration), CObs = CObs.
4. Run tab: Cores 4 (optional). Automatic tab: 'Run everything automatically'.
5.   The window 'Initial estimates found for you (quick NCA of the data)' shows the descriptive statistics: strata DOSE (50 / 100 / 200), nominal times, CL about 3. Try the Strata box: remove / add a stratum -> 'Recompute with these strata'. Then 'Use these values and run'.
6. Tab 3 runs the structural models, then covariates, final run (GOF, VPC) and the Word + HTML report. Expected: 2 compartments (3 compartments rejected, p = 0.078): V 20.7, V2 40.3, Cl 2.99, Cl2 5.08 (truth 20, 40, 3, 5).
7. Compare the final model (FINAL_MODEL folder) with A_selected.mdl: same structure; estimates near the truth (true_parameters.csv).
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_selected.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
```

5. In the saved `.mmdl`, `##MAP`, `##COLDEF`, `##MODEL` and `##TABLES` must match the expected `.mmdl`.
   `##Author`, `##Description` and the extra `##ESTARGS` options (ODE solver, standard errors, fast optimization, sort) may differ.
6. Then the initial estimates, the fit and the VPC; compare with the results below.

The project folder is `Documents\PK_workflow\projects\<project name>` (names are cut to 15 characters).

## The dataset, the true model and the expected results

Not in the testing guide: `steps.txt` above and the files of this folder (`true_parameters.csv` when present) describe the case.

True parameters (`true_parameters.csv`):

| Parameter | Value |
|---|---|
| V | 20.00 |
| CL | 3.00 |
| V2 | 40.00 |
| Q | 5.00 |
| CV_V | 0.25 |
| CV_CL | 0.25 |
| prop_SD | 0.10 |
| add_SD | 0.01 |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-18.
