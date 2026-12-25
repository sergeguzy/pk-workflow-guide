# Case 35 · oral Weibull release on the dose clock (tad), 5 daily doses

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A
- **Estimation method:** FOCE-ELS

## Files

| File | What it is |
|---|---|
| `35_weibull_release_md_test_steps.pptx` | **the PowerPoint to follow**: every click, and what you should see after it |
| `A_weibull_release.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_weibull_release.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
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

**Open `35_weibull_release_md_test_steps.pptx` and follow it slide by slide.** Each step says where to click and what you should see.
The short version is below.

1. Start the app (`PK_workflow_app.R`) and open the ready test project of this case (window "Which project?", search `test_` + the case number, "Open the selected project"); it holds a copy of this folder in `case_files`.
2. Do the steps of `steps.txt`:

```
35_weibull_release_md  (data.csv = data_nonmem/sim_weibull_release_md_rsnlme.csv)

1. Open the ready project test_NN_... (Which project?). Model builder: Library: PK model 'PK - oral Weibull release (dose clock, multiple doses)', PD 'No PD' -> 'Build the PK/PD model'.
2. Data: data.csv -> Load; Aa = Aa (5 daily doses, one row each), CObs = CObs; stratify by DOSE.
3. The release rate h = (Wb/Wa) x (tad/Wa)^(Wb - 1) uses the time since the LAST dose (tad_Aa: the dose clock) - it restarts at every dose.
4. Compare the PML with A_weibull_release.mdl (identical before the initial estimates).
5. 3 Initial estimates: 'A. Pre-fit the PK', Write these values.
6. Run tab: FOCE-ELS -> Run; step 3: standard errors Yes, VPC Yes (stratify as proposed). Compare the estimates with true_parameters.csv.
7. Truth: V 50, CL 5, Wa 3 h, Wb 2.
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_weibull_release.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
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
| V | 50.00 |
| CL | 5.00 |
| Wa | 3.00 |
| Wb | 2.00 |
| CV_V | 0.25 |
| CV_CL | 0.25 |
| prop_SD | 0.10 |
| add_SD | 0.01 |

Reference fit (`reference_fit.csv`): FOCE-ELS fit of the expected model (`testing_shiny/reference_fits.R`, or the scripts below for case 36). 
Your fit in the app should end at about the same -2LL; a clearly higher -2LL means a local minimum (try other starting values).

| Variant | Parameter | Estimate | SE | Initial |
|---|---|---|---|---|
| A_weibull_release | tvV | 49.29000 | 1.92 | 50 |
| A_weibull_release | tvCl | 4.90000 | 0.165 | 5 |
| A_weibull_release | tvWb | 1.99300 | 0.0125 | 2 |
| A_weibull_release | tvWa | 2.99400 | 0.0253 | 3 |
| A_weibull_release | tvCMultStdev | 0.09869 | 0.00262 | 0.1 |
| A_weibull_release | CEps | 0.01087 | 0.0013 | 0.01 |
| A_weibull_release | -2LL | -1756.42000 |  |  |
| A_weibull_release | RetCode | 1.00000 |  |  |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-24.
