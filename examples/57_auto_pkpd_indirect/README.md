# Case 57 · Automatic PK/PD: oral multiple doses + indirect response I (inhibition of Kin); average PK, PD starting values from the data, PD search, NLME, VPC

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
57_auto_pkpd_indirect  (data.csv = data_nonmem/sim_1cmt_oral_irm1_md_rsnlme.csv)

1. Library: 'PK - 1 compartment, oral' (PD 'No PD') -> Build.
2. Data tab: data.csv -> Load. id = ID, time = TIME, Aa = Aa, ADDL = ADDL, II = II, CObs = CObs.
3. Model builder > tab Automatic > 'What do you want the app to do automatically?': PK/PD. PD column RObs, driving concentration C; Indirect response; Inhibit; on the production Kin; shape 'Emax without the Hill coefficient'; strata DOSE; ask me for help ticked.
4. Run tab: Cores 4 (optional). Automatic tab: 'Run the PK/PD automatically'.
5. Tab 3: baseline R0 = 96.4 (median first value); AVERAGE PK: quick NCA (oral, by DOSE) Cl 4.55, V 47.3, Ka 0.83 -> typical curves V 49.5, Ka 0.96, Cl 4.99 (fixed); PD starting values R0 96.4, IC50 1.67 (median concentration), Imax 0.675 (logitImax 0.73), Kout 0.013 (ln 2 / delay).
6. PD_FIT/pd_fit.png (grey = data, red = the average PK and the PD with the searched values) and the line GOOD REGION FOUND / NO GOOD REGION FOUND (r2 of the stratum x time means >= 0.6).
7. When asked: VPC 'VPC', stratification as proposed, 200 replicates.
8. Expected: PD search r2 0.41 -> 0.99, GOOD REGION (IC50 3.63, Kout 0.093, R0 99.6, logitImax 1.57). NLME: V 48.6, Ka 0.92, Cl 4.78, IC50 3.16, Kout 0.105, logitImax 1.385 (Imax 0.80), R0 99.7 (truth 50, 1, 5, 3, 0.1, 0.8, 100). VPC of CObs and RObs by DOSE inside the bands.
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

| parameter | value |
|---|---|
| CL | 5.00 |
| V | 50.00 |
| Ka | 1.00 |
| R0 | 100.00 |
| Kout | 0.10 |
| Imax | 0.80 |
| IC50 | 3.00 |
| Kin | 10.00 |
| CV_CL | 0.30 |
| CV_V | 0.25 |
| CV_Ka | 0.30 |
| CV_R0 | 0.15 |
| CV_Kout | 0.20 |
| CV_IC50 | 0.30 |
| PK_prop_SD | 0.10 |
| PK_add_SD | 0.01 |
| PD_add_SD | 4.00 |
| II | 12.00 |
| ADDL | 10.00 |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-17.
