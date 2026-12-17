# Case 59 · Automatic PK/PD: 2-compartment IV bolus + direct inhibitory sigmoid Imax; Hill coefficient tested (LRT) after a second PD search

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
59_auto_pkpd_2cmt_sigmoid  (data.csv = data_nonmem/sim_auto_pkpd_2cmt_iv_sigimax_rsnlme.csv)

1. Library: 'PK - 2 compartments, IV bolus' (PD 'No PD') -> Build; Responses tab: CObs error 'proportional' (the data have a proportional error only).
2. Data tab: data.csv -> Load. id = ID, time = TIME, A1 = AMT, CObs = CONC. (Baseline sample at time 0, the dose at 0.5 h: a sample at the dose time would be seen after the bolus.)
3. Model builder > tab Automatic > 'What do you want the app to do automatically?': PK/PD. PD column EFFECT, driving concentration C; Direct effect; Inhibit; no effect compartment; shape 'Let the app decide' (Emax first, then the Hill coefficient tested); strata DOSE.
4. Run tab: Cores 4 (optional). Automatic tab: 'Run the PK/PD automatically'.
5. Tab 3: baseline E0 78.5 (all measured before the dose); AVERAGE PK: quick NCA Cl 3.4, V 91.7 (the terminal volume) -> typical curves V 9.9, V2 30.5, Cl 3.35, Cl2 2.15; PD starting values E0 78.5, IC50 1.97 (the average-PK concentration at half the maximum effect), Imax 0.90 (logitImax 2.18).
6. PD_FIT/pd_fit.png (grey = data, red = the average PK and the PD with the searched values) and the line GOOD REGION FOUND / NO GOOD REGION FOUND (r2 of the stratum x time means >= 0.6).
7. When asked: VPC 'VPC', stratification as proposed, 200 replicates.
8. Expected: Emax model: PD search r2 0.91 -> 0.95, GOOD REGION, -2LL 3836.7. Hill model: PD searched again (Gam free) r2 0.95 -> 0.996; -2LL 2657.6, Hill coefficient needed (p = 2e-258). NLME: V 9.90, V2 29.5, Cl 3.27, Cl2 2.02, E0 78.7, logitImax 2.13 (Imax 0.89), IC50 1.92, Gam 2.56, PD SD 2.96 (truth 10, 30, 3, 2, 80, 0.9, 2, 2.5, 3), RSE 1 - 3.5 %. VPC of EObs by DOSE inside the bands.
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
| CL | 3.00 |
| V | 10.00 |
| Q | 2.00 |
| V2 | 30.00 |
| E0 | 80.00 |
| Imax | 0.90 |
| IC50 | 2.00 |
| Gam | 2.50 |
| CV_CL | 0.25 |
| CV_V | 0.20 |
| CV_E0 | 0.15 |
| CV_IC50 | 0.30 |
| PK_prop_SD | 0.10 |
| PD_add_SD | 3.00 |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-17.
