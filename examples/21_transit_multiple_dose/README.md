# Case 21 · transit statement, 11 doses from ADDL / II

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A
- **Estimation method:** FOCE-ELS

## Files

| File | What it is |
|---|---|
| `21_transit_multiple_dose_test_steps.pptx` | **the PowerPoint to follow**: every click, and what you should see after it |
| `A_transit_md.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_transit_md.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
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

**Open `21_transit_multiple_dose_test_steps.pptx` and follow it slide by slide.** Each step says where to click and what you should see.
The short version is below.

1. Start the app (`PK_workflow_app.R`) and open the ready test project of this case (window "Which project?", search `test_` + the case number, "Open the selected project"); it holds a copy of this folder in `case_files`.
2. Do the steps of `steps.txt`:

```
21_transit_multiple_dose  (data.csv = data_nonmem/sim_1cmt_oral_transit_md_rsnlme.csv)

1. Open the ready project test_NN_... (Which project?). Model builder: Library: PK model 'PK - oral, transit statement (Ntr, Ktr estimated)', PD 'No PD' -> 'Build the PK/PD model'.
2. Data: data.csv -> Load; id = ID, time = TIME, Aa = Aa, CObs = CObs, ADDL = ADDL, II = II (the 10 extra doses every 12 h come from ADDL/II).
3. Compare the PML with A_transit_md.mdl (identical before the initial estimates).
4. 3 Initial estimates: 'A. Pre-fit the PK', Write these values.
5. Run tab: FOCE-ELS -> Run; step 3: standard errors Yes, VPC Yes (stratify as proposed). Compare the estimates with true_parameters.csv.
6. Truth: CL 5, V 50, Ka 2, Ktr 1, Ntr 4.5 (MTT 5.5 h); II 12 h, ADDL 10.
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_transit_md.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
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
| Ka | 2.00 |
| Ktr | 1.00 |
| Ntr | 4.50 |
| MTT | 5.50 |
| CV_CL | 0.30 |
| CV_V | 0.25 |
| CV_Ka | 0.30 |
| CV_Ktr | 0.25 |
| prop_SD | 0.10 |
| add_SD | 0.01 |
| II | 12.00 |
| ADDL | 10.00 |

Reference fit (`reference_fit.csv`): FOCE-ELS fit of the expected model (`testing_shiny/reference_fits.R`, or the scripts below for case 36). 
Your fit in the app should end at about the same -2LL; a clearly higher -2LL means a local minimum (try other starting values).

| Variant | Parameter | Estimate | SE | Initial |
|---|---|---|---|---|
| A_transit_md | tvV | 48.400000 | 1.5 | 50 |
| A_transit_md | tvKa | 0.746400 | 0.074 | 2 |
| A_transit_md | tvCl | 4.850000 | 0.195 | 5 |
| A_transit_md | tvNtr | 4.666000 | 0.0746 | 4.5 |
| A_transit_md | tvKtr | 1.292000 | 0.0603 | 1 |
| A_transit_md | tvCMultStdev | 0.110500 | 0.00376 | 0.1 |
| A_transit_md | CEps | 0.008388 | 0.000467 | 0.01 |
| A_transit_md | -2LL | 1055.777000 |  |  |
| A_transit_md | RetCode | 3.000000 |  |  |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-17.
