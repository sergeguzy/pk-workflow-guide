# Case 33 · 2 compartments, IV infusion, duration from the dataset (Dur)

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A
- **Estimation method:** FOCE-ELS

## Files

| File | What it is |
|---|---|
| `33_iv_infusion_test_steps.pptx` | **the PowerPoint to follow**: every click, and what you should see after it |
| `A_iv_infusion.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_iv_infusion.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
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

**Open `33_iv_infusion_test_steps.pptx` and follow it slide by slide.** Each step says where to click and what you should see.
The short version is below.

1. Start the app (`PK_workflow_app.R`) and open the ready test project of this case (window "Which project?", search `test_` + the case number, "Open the selected project"); it holds a copy of this folder in `case_files`.
2. Do the steps of `steps.txt`:

```
33_iv_infusion  (data.csv = data_nonmem/sim_2cmt_iv_infusion_rsnlme.csv)

1. Open the ready project test_NN_... (Which project?). Model builder: Library: PK model 'PK - 2 compartments, IV infusion', PD 'No PD' -> 'Build the PK/PD model'.
2. Data: data.csv -> Load; A1 = A1, Dur = DUR (the infusion duration of each dose: 0.5, 1 or 2 h), CObs = CObs; stratify by DOSE.
3. Compare the PML with A_iv_infusion.mdl (identical before the initial estimates).
4. 3 Initial estimates: 'A. Pre-fit the PK', Write these values.
5. Run tab: FOCE-ELS -> Run; step 3: standard errors Yes, VPC Yes (stratify as proposed). Compare the estimates with true_parameters.csv.
6. Truth: V 20, CL 3, V2 40, Q 5 (Cl2).
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_iv_infusion.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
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
| CL | 3.00 |
| V2 | 40.00 |
| Q | 5.00 |
| CV_V | 0.25 |
| CV_CL | 0.25 |
| prop_SD | 0.10 |
| add_SD | 0.01 |

Reference fit (`reference_fit.csv`): FOCE-ELS fit of the expected model (`testing_shiny/reference_fits.R`, or the scripts below for case 36). 
Your fit in the app should end at about the same -2LL; a clearly higher -2LL means a local minimum (try other starting values).

| Variant | Parameter | Estimate | SE | Initial |
|---|---|---|---|---|
| A_iv_infusion | tvV | 20.71000 | 0.599 | 20 |
| A_iv_infusion | tvV2 | 40.31000 | 0.628 | 40 |
| A_iv_infusion | tvCl2 | 5.07500 | 0.0759 | 5 |
| A_iv_infusion | tvCl | 2.99200 | 0.111 | 3 |
| A_iv_infusion | tvCMultStdev | 0.09891 | 0.00299 | 0.1 |
| A_iv_infusion | CEps | 0.01357 | 0.00273 | 0.01 |
| A_iv_infusion | -2LL | -550.78890 |  |  |
| A_iv_infusion | RetCode | 1.00000 |  |  |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-19.
