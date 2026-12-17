# Case 32 · zero-order absorption of estimated duration D1

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A
- **Estimation method:** FOCE-ELS

## Files

| File | What it is |
|---|---|
| `32_zero_order_absorption_test_steps.pptx` | **the PowerPoint to follow**: every click, and what you should see after it |
| `A_zero_order.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_zero_order.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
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

**Open `32_zero_order_absorption_test_steps.pptx` and follow it slide by slide.** Each step says where to click and what you should see.
The short version is below.

1. Start the app (`PK_workflow_app.R`) and open the ready test project of this case (window "Which project?", search `test_` + the case number, "Open the selected project"); it holds a copy of this folder in `case_files`.
2. Do the steps of `steps.txt`:

```
32_zero_order_absorption  (data.csv = data_nonmem/sim_1cmt_zero_order_rsnlme.csv)

1. Open the ready project test_NN_... (Which project?). Model builder: Library: PK model 'PK - 1 compartment, zero-order absorption (estimated duration D1)', PD 'No PD' -> 'Build the PK/PD model'.
2. Data: data.csv -> Load; A1 = A1 (the dose enters A1 at a constant rate over D1), CObs = CObs; stratify by DOSE.
3. Compare the PML with A_zero_order.mdl (identical before the initial estimates).
4. 3 Initial estimates: 'A. Pre-fit the PK', Write these values.
5. Run tab: FOCE-ELS -> Run; step 3: standard errors Yes, VPC Yes (stratify as proposed). Compare the estimates with true_parameters.csv.
6. Truth: V 40, CL 4, D1 3 h (CV 25 %, 25 %, 30 %).
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_zero_order.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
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
| V | 40.00 |
| CL | 4.00 |
| D1 | 3.00 |
| CV_V | 0.25 |
| CV_CL | 0.25 |
| CV_D1 | 0.30 |
| prop_SD | 0.10 |
| add_SD | 0.02 |

Reference fit (`reference_fit.csv`): FOCE-ELS fit of the expected model (`testing_shiny/reference_fits.R`, or the scripts below for case 36). 
Your fit in the app should end at about the same -2LL; a clearly higher -2LL means a local minimum (try other starting values).

| Variant | Parameter | Estimate | SE | Initial |
|---|---|---|---|---|
| A_zero_order | tvV | 40.79000 | 0.835 | 40 |
| A_zero_order | tvCl | 3.88600 | 0.0825 | 4 |
| A_zero_order | tvD1 | 3.06100 | 0.0705 | 3 |
| A_zero_order | tvCMultStdev | 0.10230 | 0.00438 | 0.1 |
| A_zero_order | CEps | 0.01767 | 0.00577 | 0.02 |
| A_zero_order | -2LL | -392.93040 |  |  |
| A_zero_order | RetCode | 2.00000 |  |  |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-17.
