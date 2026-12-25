# Case 72 · Time mapped to TAFD (the NONMEM file also has TIME), records before the first dose (TAFD -1 and -0.5, DV empty), 2-compartment oral, 200 subjects / 10 000 rows; automatic route: 2 compartments chosen (-2LL 2376.6): Ka 1.17, V 19.98, Cl 4.05, Q 1.98, V2 47.6, prop. error 0.156 (truth 1.2, 20, 4, 2, 50, 0.15); VPC by DOSE: 3 panels, no DOSE = NA

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A_selected
- **Estimation method:** FOCE-ELS

## Files

| File | What it is |
|---|---|
| `A_selected.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_selected.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `data.csv` | the dataset to load in the app (simulated, known true values) |
| `data_nonmem.csv` | the same data in NONMEM format |
| `pictures` |  |
| `README.md` | this file |
| `steps.txt` | what to click, in order (short form) |
| `TAFD_test_walkthrough.docx` |  |
| `TAFD_test_walkthrough.html` |  |
| `true_parameters.csv` | the true parameter values of the simulation |
| `WALKTHROUGH.docx` |  |
| `WALKTHROUGH.html` |  |
| `WALKTHROUGH.md` |  |

## How to test

No PowerPoint yet for this case: follow `steps.txt` (below).

1. Start the app (`PK_workflow_app.R`) and open the ready test project of this case (window "Which project?", search `test_` + the case number, "Open the selected project"); it holds a copy of this folder in `case_files`.
2. Do the steps of `steps.txt`:

```
72_tafd_negative_times  (data.csv = data_nonmem/sim_2cmt_oral_tafd_rsnlme.csv)

1. Data: data_nonmem.csv = a NONMEM file (ID TIME TAFD AMT DV CMT EVID MDV DOSE), 200 subjects, 10 000 rows: oral doses of 50, 100 or 200 mg every 12 h (0 to 60 h), 42 concentrations to 108 h.
2. TIME and TAFD are the same numbers here; both are NEGATIVE before the first dose (-1 and -0.5 h, DV empty = no observation). The test: Time mapped to TAFD, negative times, VPC by DOSE.
3. New project. Model builder (tab 4) > Library: PK model 'PK - 1 compartment, oral', PD 'No PD (PK only)' -> 'Build the PK/PD model' (the starting model).
4. Data tab: data_nonmem.csv -> Load. Mapping: Time = TAFD (choose it: the first guess is TIME); Aa = AMT_CMT1 and CObs = DV_CMT2 are filled in by themselves.
5. A yellow note says: 400 records of TAFD are below 0 (lowest -1). Fine here: their DV is empty, so they are not observations (8400 observations are used).
6. Automatic tab: The PK model; Let the app find the best PK model; Oral. Leave DOSE unticked in the covariates (linear PK: dose is not a covariate). Cores 8. 'Run everything automatically'.
7. If the window 'Initial estimates found for you' opens: 'Use these values and run'. Tab 3 runs the models one after the other (about 25 s each with 8 cores).
8. When asked (tab 3): GOF 'Standard GOF plots + by stratum' -> DOSE; VPC 'VPC and pcVPC' -> strata DOSE.
9. Expected (-2LL): 1 compartment 11044; 1 compartment + lag 10979; 2 compartments 2376.6 (CHOSEN); 2 compartments + lag 2376.5 (not significant); 3 compartments 2375.9 (not significant).
10. Expected estimates: Ka 1.17, V 19.98, Cl 4.05, Q (Cl2) 1.98, V2 47.6, proportional error 0.156 (truth 1.2, 20, 4, 2, 50, 0.15); CV % V 23, Ka 28.5, Cl 25.1 (truth 25, 30, 25).
11. Compare: GOF CWRES mean 0.01, SD 1.00; VPC by DOSE: 3 panels (50, 100, 200 mg) and no 'DOSE = NA' panel; observed percentiles inside the simulated intervals in 96 to 100 % of the bins.
12. VPC again without a new fit: Model builder > Run tab > 'VPC of a finished fit (no new fit)': pick auto_final -> Make the VPC (set Cores in the Run tab first); strata DOSE in tab 3.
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

| Parameter | Value | Note |
|---|---|---|
| tvKa | 1.20 | 1/h |
| tvV | 20.00 | L (central) |
| tvCl | 4.00 | L/h |
| tvQ | 2.00 | L/h (intercompartmental) |
| tvV2 | 50.00 | L (peripheral) |
| omega_Ka (CV) | 0.30 |  |
| omega_V (CV) | 0.25 |  |
| omega_Cl (CV) | 0.25 |  |
| omega_Q (CV) | 0.20 |  |
| omega_V2 (CV) | 0.20 |  |
| proportional SD | 0.15 |  |
| pre-dose samples | NA | TIME = TAFD = -1 and -0.5 h, DV empty (no observation); the NLME engine starts its clock at the first record |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-24.
