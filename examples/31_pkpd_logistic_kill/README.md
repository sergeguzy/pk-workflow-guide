# Case 31 · PK/PD library: PK + logistic growth + kill

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A
- **Estimation method:** FOCE-ELS

## Files

| File | What it is |
|---|---|
| `31_pkpd_logistic_kill_test_steps.pptx` | **the PowerPoint to follow**: every click, and what you should see after it |
| `A_pk_logistic_kill.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_pk_logistic_kill.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `data.csv` | the dataset to load in the app (simulated, known true values) |
| `data_nonmem.csv` | the same data in NONMEM format |
| `pictures` |  |
| `README.md` | this file |
| `reference_fit.csv` | the fit your run should reach: each expected model fitted from starting values away from or near the truth (-2LL, estimates, SE) |
| `steps.txt` | what to click, in order (short form) |
| `true_parameters.csv` | the true parameter values of the simulation |
| `WALKTHROUGH.docx` |  |
| `WALKTHROUGH.html` |  |
| `WALKTHROUGH.md` |  |

## How to test

**Open `31_pkpd_logistic_kill_test_steps.pptx` and follow it slide by slide.** Each step says where to click and what you should see.
The short version is below.

1. Start the app (`PK_workflow_app.R`) and open the ready test project of this case (window "Which project?", search `test_` + the case number, "Open the selected project"); it holds a copy of this folder in `case_files`.
2. Do the steps of `steps.txt`:

```
31_pkpd_logistic_kill  (data.csv = data_nonmem/sim_1cmt_oral_logistic_kill_rsnlme.csv)

1. Open the ready project test_NN_... (Which project?). Model builder: Library PK 'PK - 1 compartment, oral', PD 'Logistic growth + kill: dE/dt = ...' (not 'proportional to E') -> Build.
2. Data: data.csv -> Load; Aa = Aa, ADDL = ADDL, II = II, CObs = CObs, EObs = EObs.
3. Compare the PML with A_pk_logistic_kill.mdl (identical before the initial estimates).
4. 3 Initial estimates: 'A. Pre-fit the PK' then the PD sliders, Write these values.
5. Run tab: FOCE-ELS -> Run; step 3: standard errors Yes, VPC Yes (stratify as proposed). Compare the estimates with true_parameters.csv.
6. Truth: CL 5, V 50, Ka 1; Ebase 10, Kg 0.02, Ess 100, Kdel 0.15, ED50 2; PD additive SD 2.
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_pk_logistic_kill.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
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
| Ebase | 10.00 |
| Kg | 0.02 |
| Ess | 100.00 |
| Kdel | 0.15 |
| ED50 | 2.00 |
| CV_CL | 0.30 |
| CV_V | 0.25 |
| CV_Ka | 0.30 |
| CV_Ebase | 0.20 |
| CV_Kg | 0.20 |
| CV_ED50 | 0.30 |
| PK_prop_SD | 0.10 |
| PK_add_SD | 0.01 |
| PD_add_SD | 2.00 |
| II | 24.00 |
| ADDL | 6.00 |

Reference fit (`reference_fit.csv`): FOCE-ELS fit of the expected model (`testing_shiny/reference_fits.R`, or the scripts below for case 36). 
Your fit in the app should end at about the same -2LL; a clearly higher -2LL means a local minimum (try other starting values).

| Variant | Parameter | Estimate | SE | Initial |
|---|---|---|---|---|
| A_pk_logistic_kill | tvV | 50.280000 | 2.09 | 50 |
| A_pk_logistic_kill | tvKa | 1.020000 | 0.0376 | 1 |
| A_pk_logistic_kill | tvCl | 5.738000 | 0.238 | 5 |
| A_pk_logistic_kill | tvKg | 0.019910 | 0.000544 | 0.02 |
| A_pk_logistic_kill | tvEss | 100.000000 | 0.157 | 100 |
| A_pk_logistic_kill | tvKdel | 0.129600 | 0.00796 | 0.15 |
| A_pk_logistic_kill | tvED50 | 1.228000 | 0.283 | 2 |
| A_pk_logistic_kill | tvEbase | 9.863000 | 0.311 | 10 |
| A_pk_logistic_kill | tvCMultStdev | 0.096930 | 0.00246 | 0.1 |
| A_pk_logistic_kill | CEps | 0.009055 | 0.000967 | 0.01 |
| A_pk_logistic_kill | EEps | 1.915000 | 0.0413 | 2 |
| A_pk_logistic_kill | -2LL | 4670.627000 |  |  |
| A_pk_logistic_kill | RetCode | 2.000000 |  |  |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-17.
