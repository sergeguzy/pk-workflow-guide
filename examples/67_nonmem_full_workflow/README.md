# Case 67 · Demo: NONMEM control stream + NONMEM dataset -> RsNLME dataset + PML -> EDA, NCA -> mapping, sliders, parameter settings, FOCE-ELS fit, GOF, VPC -> back to NONMEM

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** -
- **Estimation method:** FOCE-ELS

## Files

| File | What it is |
|---|---|
| `A_final_run1.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `A_run1.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_run1_back.ctl` | expected NONMEM control stream written by the RsNLME -> NONMEM translation (end of step 3) |
| `A_run1_nonmem.csv` | expected NONMEM dataset written by the translation (CMT / EVID / MDV matching the control stream) |
| `A_run1_rsnlme.csv` | expected RsNLME dataset written by the translation (one column per dose point / observation) |
| `A_run1_translation_report.txt` | expected translation report (E = feature missing on the other side, U = by hand, W = check, I = information) |
| `data.csv` | the dataset to load in the app (simulated, known true values) |
| `pictures` |  |
| `README.md` | this file |
| `reference_fit.csv` | the fit your run should reach: each expected model fitted from starting values away from or near the truth (-2LL, estimates, SE) |
| `run1.ctl` | NONMEM control stream to translate (start of step 3) |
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
Case 67 - from NONMEM to an RsNLME fit: control stream + NONMEM dataset -> RsNLME dataset -> PML -> EDA, NCA -> mapping, sliders, parameter settings, fit, GOF, VPC -> back to NONMEM
Data: the simulated tutorial data in NONMEM format (ID TIME AMT CMT EVID MDV DV WT SEX AGE); run1.ctl: 1 compartment oral (ADVAN2 TRANS2), WT on CL (exponent fixed 0.75), proportional + additive error, FOCE-I. The data come from a 2-compartment model with a lag time (true_parameters.csv): run1 (1 compartment) is a simple first model, and its VPC shows the misfit (5th percentile).
1. Tab 3 (step 3), Start: "Do you already have a model file (.mdl)?" = No.
2. "Do you have a NONMEM control stream you want to translate into RsNLME?" = Yes, then run1.ctl of this folder.
3. The PML model and the translation report appear in the Console (I-01 only: ADVAN2 TRANS2 written as differential equations).
4. "Translate the NONMEM dataset into an RsNLME dataset?" = Yes; "Use the dataset of $DATA: data.csv?" = Yes.
5. "What do you want to do with the translated model?" = Full workflow.
6. Mapping of the translated dataset: proposed (ID, TIME, CObs; dose point Aa): Answer / Yes; results next to the dataset = Yes; Model builder = No.
7. EDA = Plots only (no strata, Y axis Both, individual profiles Yes); NCA = Yes (first dose, Aa extravascular): CL/F 3.4, V/F 95.
8. "Build a model now?" = Yes; "How do you want to build the model?" = Use the model translated from NONMEM (run1.mdl).
9. "Start tvV and tvCl from the NCA?" = Yes; sliders = Yes: tvV 60, tvKA 2 (the peaks follow the data), Accept.
10. Fit settings: FOCE-ELS (proposed from $ESTIMATION), defaults for the rest.
11. "Parameter settings ... Change them?" = Yes: tvCL_WT is frozen at 0.75 (0.75 FIX of the control stream); Apply and fit.
12. After the fit: edit the code = No; all GOF plots = Yes; parameter estimates with SE = Yes; VPC = Yes (no strata).
13. Covariate analysis = No (the model fits every response: no other response is asked).
14. "Translate the final model (.mdl) into a NONMEM control stream?" = Yes (final estimates); the RsNLME dataset into a NONMEM dataset = Yes.
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_run1.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
```

5. In the saved `.mmdl`, `##MAP`, `##COLDEF`, `##MODEL` and `##TABLES` must match the expected `.mmdl`.
   `##Author`, `##Description` and the extra `##ESTARGS` options (ODE solver, standard errors, fast optimization, sort) may differ.
6. Then the initial estimates, the fit and the VPC; compare with the results below.

The project folder is `Documents\PK_workflow\projects\<project name>` (names are cut to 15 characters).

## The dataset, the true model and the expected results

From the testing guide (`data_nonmem/TESTING_GUIDE_categorical_count_tte_joint.md`):

### 67. Demo: NONMEM control stream + dataset -> RsNLME fit, GOF, VPC

The data and `run1.ctl` of case 65. Step 3: translate (control stream + dataset) -> "Full workflow" -> EDA (plots) -> NCA
(CL/F 3.4, V/F 95) -> the translated model: automatic mapping (ID, TIME, Aa, CObs, WT, MDV), tvV / tvCL from the NCA,
sliders (tvV 60, tvKA 2: the peaks follow the data), parameter settings (tvCL_WT frozen at 0.75 as `0.75 FIX`), FOCE-ELS
fit, GOF, parameter table, VPC -> the final model back to NONMEM (control stream with the final estimates + dataset).

---


True parameters (`true_parameters.csv`):

| parameter | value |
|---|---|
| Ka | 1.50 |
| Tlag | 0.40 |
| V | 30.00 |
| CL | 4.00 |
| V2 | 50.00 |
| Q | 6.00 |
| WT_on_CL_exponent | 0.75 |
| SEX_female_CL_factor | 0.70 |
| CV_CL | 0.30 |
| CV_V | 0.25 |
| CV_Ka | 0.40 |
| corr_nCL_nV | 0.50 |
| prop_SD | 0.12 |
| add_SD | 0.02 |
| LLOQ | 0.01 |

Reference fit (`reference_fit.csv`): FOCE-ELS fit of the expected model (`testing_shiny/reference_fits.R`, or the scripts below for case 36). 
Your fit in the app should end at about the same -2LL; a clearly higher -2LL means a local minimum (try other starting values).

| Parameter | Estimate | SE | RSE_pct | CI95_low | CI95_high |
|---|---|---|---|---|---|
| tvCL | 3.24400 | 0.15200 | 4.68 | 2.94600 | 3.54200 |
| tvV | 63.11000 | 3.06000 | 4.85 | 57.11000 | 69.12000 |
| tvKA | 1.75100 | 0.20100 | 11.50 | 1.35700 | 2.14500 |
| tvCL_WT | 0.75000 | 0.00000 | 0.00 | 0.75000 | 0.75000 |
| tvCMultStdev | 0.40570 | 0.01870 | 4.62 | 0.36890 | 0.44240 |
| CEps | 0.02244 | 0.00519 | 23.10 | 0.01226 | 0.03262 |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-19.
