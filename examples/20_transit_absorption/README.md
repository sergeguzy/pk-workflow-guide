# Case 20 · transit statement (Ntr, Ktr estimated), single dose

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A
- **Estimation method:** FOCE-ELS

## Files

| File | What it is |
|---|---|
| `20_transit_absorption_test_steps.pptx` | **the PowerPoint to follow**: every click, and what you should see after it |
| `A_transit.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_transit.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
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

**Open `20_transit_absorption_test_steps.pptx` and follow it slide by slide.** Each step says where to click and what you should see.
The short version is below.

1. Start the app (`PK_workflow_app.R`) and open the ready test project of this case (window "Which project?", search `test_` + the case number, "Open the selected project"); it holds a copy of this folder in `case_files`.
2. Do the steps of `steps.txt`:

```
20_transit_absorption  (data.csv = data_nonmem/sim_1cmt_oral_transit_rsnlme.csv)

1. Open the ready project test_NN_... (Which project?). Model builder: Library: PK model 'PK - oral, transit statement (Ntr, Ktr estimated)', PD 'No PD' -> 'Build the PK/PD model'.
2. Data: data.csv of this folder -> Load; id = ID, time = TIME, Aa = Aa, CObs = CObs (automatic).
3. Compare the PML with A_transit.mdl (identical before the initial estimates).
4. 3 Initial estimates: 'A. Pre-fit the PK', then Write these values (the transit delay needs a start near MTT 2 h).
5. Run tab: FOCE-ELS -> Run; step 3: standard errors Yes, VPC Yes (stratify as proposed). Compare the estimates with true_parameters.csv.
6. Truth: CL 5, V 50, Ka 1.5, MTT 2 h, Ntr 4.3 (Ktr = (Ntr + 1) / MTT = 2.65).
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_transit.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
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
| CL | 5.000 |
| V | 50.000 |
| Ka | 1.500 |
| MTT | 2.000 |
| Ntr | 4.300 |
| CV_CL | 0.300 |
| CV_V | 0.250 |
| CV_Ka | 0.350 |
| CV_MTT | 0.300 |
| prop_SD | 0.100 |
| add_SD | 0.005 |

Reference fit (`reference_fit.csv`): FOCE-ELS fit of the expected model (`testing_shiny/reference_fits.R`, or the scripts below for case 36). 
Your fit in the app should end at about the same -2LL; a clearly higher -2LL means a local minimum (try other starting values).

| Variant | Parameter | Estimate | SE | Initial |
|---|---|---|---|---|
| A_transit | tvV | 48.050000 | 1.75 | 50 |
| A_transit | tvKa | 3.157000 | 0.182 | 1.5 |
| A_transit | tvCl | 5.176000 | 0.218 | 5 |
| A_transit | tvNtr | 4.426000 | 0.197 | 4.3 |
| A_transit | tvKtr | 2.587000 | 0.174 | 2.65 |
| A_transit | tvCMultStdev | 0.119800 | 0.00467 | 0.1 |
| A_transit | CEps | 0.003529 | 0.000212 | 0.005 |
| A_transit | -2LL | -1786.528000 |  |  |
| A_transit | RetCode | 2.000000 |  |  |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-19.
