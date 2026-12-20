# Case 58 · Automatic PK/PD: IV bolus + direct Emax through an effect compartment (ke0); no PD value before the dose

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A_expected
- **Estimation method:** FOCE-ELS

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
58_auto_pkpd_effect_cmt  (data.csv = data_nonmem/sim_pkpd_effect_cmt_emax_rsnlme.csv)

1. Library: 'PK - 1 compartment, IV bolus' (PD 'No PD') -> Build.
2. Data tab: data.csv -> Load. id = ID, time = TIME, A1 = A1, CObs = CObs.
3. Model builder > tab Automatic > 'What do you want the app to do automatically?': PK/PD. PD column EObs, driving concentration C; Direct effect; Enhance; tick 'Through an effect compartment'; shape 'Emax without the Hill coefficient'; strata DOSE.
4. Run tab: Cores 4 (optional). Automatic tab: 'Run the PK/PD automatically'.
5. Tab 3: no PD value before the dose (the log says so: the first value already carries some effect, E0 starts at 16.4); AVERAGE PK: NCA Cl 1.95, V 21.1 -> V 19.5, Cl 2.16; PD starting values E0 16.4, EC50 0.70, Emax 24.1, ke0 0.17.
6. PD_FIT/pd_fit.png (grey = data, red = the average PK and the PD with the searched values) and the line GOOD REGION FOUND / NO GOOD REGION FOUND (r2 of the stratum x time means >= 0.6).
7. When asked: VPC 'VPC', stratification as proposed, 200 replicates.
8. Expected: PD search r2 0.71 -> 0.99, GOOD REGION (E0 11.7, Emax 44.4, EC50 1.88, ke0 0.48). NLME: V 19.3, Cl 2.03, ke0 0.47, E0 9.9, Emax 48.6, EC50 1.85 (truth 20, 2, 0.5, 10, 50, 2).
9. Compare FINAL_MODEL with A_expected.mdl (true model and values) and auto_pd_search_vs_nlme.csv (starting values vs NLME estimates).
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

| Parameter | Value |
|---|---|
| V | 20.00 |
| CL | 2.00 |
| ke0 | 0.50 |
| E0 | 10.00 |
| Emax | 50.00 |
| EC50 | 2.00 |
| CV_V | 0.25 |
| CV_CL | 0.25 |
| CV_ke0 | 0.30 |
| CV_E0 | 0.20 |
| CV_EC50 | 0.30 |
| PK_prop_SD | 0.10 |
| PK_add_SD | 0.01 |
| PD_add_SD | 2.00 |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-19.
