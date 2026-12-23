# Case 24 · oral dose split over 2 absorption sites (fractions, lags), single and multiple dose

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A
- **Estimation method:** FOCE-ELS

## Files

| File | What it is |
|---|---|
| `24_split_absorption_test_steps.pptx` | **the PowerPoint to follow**: every click, and what you should see after it |
| `A_split_absorption.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_split_absorption.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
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

**Open `24_split_absorption_test_steps.pptx` and follow it slide by slide.** Each step says where to click and what you should see.
The short version is below.

1. Start the app (`PK_workflow_app.R`) and open the ready test project of this case (window "Which project?", search `test_` + the case number, "Open the selected project"); it holds a copy of this folder in `case_files`.
2. Do the steps of `steps.txt`:

```
24_split_absorption  (data.csv = data_nonmem/sim_1cmt_oral_split_absorption_md_rsnlme.csv)

1. Open the ready project test_NN_... (Which project?). Model builder: Library: PK model 'PK - oral split over 2 absorption sites (fractions, lags)', PD 'No PD' -> 'Build the PK/PD model'.
2. Data: data.csv -> Load; Aa = Aa (one dose column, 2 sites), CObs = CObs; stratify by REGIMEN (SD single dose, MD 3 daily doses).
3. Compare the PML with A_split_absorption.mdl (identical before the initial estimates).
4. 3 Initial estimates: 'A. Pre-fit the PK', Write these values.
5. Run tab: FOCE-ELS -> Run; step 3: standard errors Yes, VPC Yes (stratify as proposed). Compare the estimates with true_parameters.csv.
6. Truth: CL 10, V 50, Ka1 2, Ka2 0.25, Tlag1 0.5, site 2 starts at Tlag1 + Tlag2 = 2.5 h, F1 0.4.
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_split_absorption.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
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
| CL | 10.0000000 |
| V | 50.0000000 |
| Ka1 | 2.0000000 |
| Ka2 | 0.2500000 |
| Tlag1 | 0.5000000 |
| Tlag2 | 2.0000000 |
| logitF1 | -0.4054651 |
| F1 | 0.4000000 |
| start_site2 | 2.5000000 |
| CV_CL | 0.2500000 |
| CV_V | 0.2000000 |
| CV_Ka1 | 0.3000000 |
| CV_Ka2 | 0.3000000 |
| prop_SD | 0.1000000 |
| add_SD | 0.0050000 |

Reference fit (`reference_fit.csv`): FOCE-ELS fit of the expected model (`testing_shiny/reference_fits.R`, or the scripts below for case 36). 
Your fit in the app should end at about the same -2LL; a clearly higher -2LL means a local minimum (try other starting values).

| Variant | Parameter | Estimate | SE | Initial |
|---|---|---|---|---|
| A_split_absorption | tvV | 49.660000 | 1.58 | 50 |
| A_split_absorption | tvKa1 | 1.877000 | 0.0892 | 2 |
| A_split_absorption | tvKa2 | 0.244800 | 0.0123 | 0.25 |
| A_split_absorption | tvCl | 10.350000 | 0.279 | 10 |
| A_split_absorption | tvTlag1 | 0.499300 | 0.000643 | 0.5 |
| A_split_absorption | tvlogitF1 | -0.393000 | 0.0398 | -0.4055 |
| A_split_absorption | tvTlag2 | 2.009000 | 0.018 | 2 |
| A_split_absorption | tvCMultStdev | 0.112000 | 0.00329 | 0.1 |
| A_split_absorption | CEps | 0.003621 | 0.000384 | 0.005 |
| A_split_absorption | -2LL | -3758.442000 |  |  |
| A_split_absorption | RetCode | 3.000000 |  |  |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-23.
