# Case 23 · triple Weibull absorption: 3 sites, F1, F2

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A
- **Estimation method:** FOCE-ELS

## Files

| File | What it is |
|---|---|
| `23_triple_weibull_test_steps.pptx` | **the PowerPoint to follow**: every click, and what you should see after it |
| `A_triple_weibull.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_triple_weibull.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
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

**Open `23_triple_weibull_test_steps.pptx` and follow it slide by slide.** Each step says where to click and what you should see.
The short version is below.

1. Start the app (`PK_workflow_app.R`) and open the ready test project of this case (window "Which project?", search `test_` + the case number, "Open the selected project"); it holds a copy of this folder in `case_files`.
2. Do the steps of `steps.txt`:

```
23_triple_weibull  (data.csv = data_nonmem/sim_1cmt_oral_triple_weibull_rsnlme.csv)

1. Open the ready project test_NN_... (Which project?). Model builder: Library: PK model 'PK - oral, triple Weibull absorption (same dose, 3 sites)', PD 'No PD' -> 'Build the PK/PD model'.
2. Data: data.csv -> Load; Aa = Aa (one dose column, 3 sites), CObs = CObs.
3. Compare the PML with A_triple_weibull.mdl (identical before the initial estimates).
4. 3 Initial estimates: 'A. Pre-fit the PK', Write these values.
5. Run tab: FOCE-ELS -> Run; step 3: standard errors Yes, VPC Yes (stratify as proposed). Compare the estimates with true_parameters.csv.
6. Truth: CL 15, V 50, F1 0.3, F2 0.4, F3 0.3; Ntr1 1 Ktr1 4; Ntr2 3 Ktr2 0.8; Ntr3 4 Ktr3 0.208.
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_triple_weibull.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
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
| CL | 15.0000000 |
| V | 50.0000000 |
| Ntr1 | 1.0000000 |
| Ktr1 | 4.0000000 |
| Ntr2 | 3.0000000 |
| Ktr2 | 0.8000000 |
| Ntr3 | 4.0000000 |
| Ktr3 | 0.2083333 |
| logitF1 | -0.8472979 |
| dlogitF2 | 1.6945957 |
| F1 | 0.3000000 |
| F2 | 0.4000000 |
| F3 | 0.3000000 |
| b1 | 1.4569991 |
| a1 | 0.5518023 |
| b2 | 2.1228464 |
| a2 | 5.6456270 |
| b3 | 2.3962974 |
| a3 | 27.0740732 |
| CV_CL | 0.2500000 |
| CV_V | 0.2000000 |
| CV_Ktr1 | 0.3000000 |
| CV_Ktr2 | 0.3000000 |
| CV_Ktr3 | 0.3000000 |
| prop_SD | 0.1000000 |
| add_SD | 0.0020000 |

Reference fit (`reference_fit.csv`): FOCE-ELS fit of the expected model (`testing_shiny/reference_fits.R`, or the scripts below for case 36). 
Your fit in the app should end at about the same -2LL; a clearly higher -2LL means a local minimum (try other starting values).

| Variant | Parameter | Estimate | SE | Initial |
|---|---|---|---|---|
| A_triple_weibull | tvV | 50.260000 |  | 50 |
| A_triple_weibull | tvCl | 15.010000 |  | 15 |
| A_triple_weibull | tvlogitF1 | -0.848000 |  | -0.8473 |
| A_triple_weibull | tvdlogitF2 | 1.673000 |  | 1.695 |
| A_triple_weibull | tvNtr1 | 0.996300 |  | 1 |
| A_triple_weibull | tvKtr1 | 4.000000 |  | 4 |
| A_triple_weibull | tvNtr2 | 2.901000 |  | 3 |
| A_triple_weibull | tvKtr2 | 0.802500 |  | 0.8 |
| A_triple_weibull | tvNtr3 | 3.875000 |  | 4 |
| A_triple_weibull | tvKtr3 | 0.208500 |  | 0.2083 |
| A_triple_weibull | tvCMultStdev | 0.100200 |  | 0.1 |
| A_triple_weibull | CEps | 0.001999 |  | 0.002 |
| A_triple_weibull | -2LL | -5727.174000 |  |  |
| A_triple_weibull | RetCode | 2.000000 |  |  |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-18.
