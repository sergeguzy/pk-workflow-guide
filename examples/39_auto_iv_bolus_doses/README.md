# Case 39 · Automatic tab, "Let the app find the best PK model": IV bolus, 3 dose levels (strata DOSE), nominal times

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
39_auto_iv_bolus_doses  (data.csv = data_nonmem/sim_auto_iv_bolus_doses_rsnlme.csv)

1. Model builder > tab Automatic. 'The PK model': Let the app find the best PK model.
2. 'How is the drug given?': IV bolus -> 'Use this route: start from the 1-compartment model' (the builder now holds that model).
3. Data tab: data.csv -> Load. A1 = A1, CObs = CObs (same names).
4. Run tab: Cores 4 (optional). Automatic tab: 'Run everything automatically'.
5.   The window 'Initial estimates found for you (quick NCA of the data)' shows the descriptive statistics: strata DOSE proposed (3 dose levels), nominal times (12), first dose, CL about 2. Try the Strata box: remove / add a stratum -> 'Recompute with these strata'. Then 'Use these values and run'.
6. Tab 3 runs the structural models, then covariates, final run (GOF, VPC) and the Word + HTML report. Expected: 2 compartments. With the LRT alone a 3rd compartment is also accepted (p = 0.0099) although V3 / Cl3 are poorly estimated. Run again with 'Also check the precision' ticked (RSE limit 50 %): the 3rd compartment is REJECTED (V3 RSE 180 %, Cl3 RSE 122 %) and 2 compartments are kept. Tab 3 then asks: GOF 'Standard GOF plots + by stratum' -> DOSE; VPC 'VPC and pcVPC' -> DOSE; y axis Both; replicates 100: the run folder gets GOF_by_DOSE_panel.png, VPC_CObs*.png and pcVPC_CObs*.png (one panel per dose).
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
| V | 10.00 |
| Cl | 2.00 |
| V2 | 30.00 |
| Q | 4.00 |
| CV_V | 0.20 |
| CV_Cl | 0.30 |
| prop_SD | 0.10 |
| add_SD | 0.01 |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-24.
