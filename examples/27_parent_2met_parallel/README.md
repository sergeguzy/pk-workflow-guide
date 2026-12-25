# Case 27 · parent + 2 metabolites in parallel, metabolites dosed

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A
- **Estimation method:** FOCE-ELS

## Files

| File | What it is |
|---|---|
| `27_parent_2met_parallel_test_steps.pptx` | **the PowerPoint to follow**: every click, and what you should see after it |
| `A_parent_2met_parallel.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_parent_2met_parallel.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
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

**Open `27_parent_2met_parallel_test_steps.pptx` and follow it slide by slide.** Each step says where to click and what you should see.
The short version is below.

1. Start the app (`PK_workflow_app.R`) and open the ready test project of this case (window "Which project?", search `test_` + the case number, "Open the selected project"); it holds a copy of this folder in `case_files`.
2. Do the steps of `steps.txt`:

```
27_parent_2met_parallel  (data.csv = data_nonmem/sim_parent_2met_parallel_rsnlme.csv)

1. Open the ready project test_NN_... (Which project?). Model builder: Library: PK model 'Parent + 2 metabolites in parallel (metabolites dosed: identifiable)', PD 'No PD' -> 'Build the PK/PD model'.
2. Data: data.csv -> Load; Aa = Aa (parent, oral), M1 = M1, M2 = M2 (IV metabolite doses of arms C, D), CpObs, Cm1Obs, Cm2Obs; stratify by ARM.
3. Compare the PML with A_parent_2met_parallel.mdl (identical before the initial estimates).
4. 3 Initial estimates: 'A. Pre-fit the PK', Write these values.
5. Run tab: FOCE-ELS -> Run; step 3: standard errors Yes, VPC Yes (stratify as proposed). Compare the estimates with true_parameters.csv.
6. Truth: Ka 1, V 50, Clo 3; parent -> M1: Clf1 2, VM1 20, Clm1 4; parent -> M2: Clf2 1.5, VM2 30, Clm2 2.5.
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_parent_2met_parallel.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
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
| Ka | 1.000 |
| V | 50.000 |
| CLo | 3.000 |
| CLf1 | 2.000 |
| VM1 | 20.000 |
| CLm1 | 4.000 |
| CLf2 | 1.500 |
| VM2 | 30.000 |
| CLm2 | 2.500 |
| CV_Ka | 0.300 |
| CV_V | 0.200 |
| CV_CLo | 0.250 |
| CV_CLf1 | 0.250 |
| CV_VM1 | 0.200 |
| CV_CLm1 | 0.250 |
| CV_CLf2 | 0.250 |
| CV_VM2 | 0.200 |
| CV_CLm2 | 0.250 |
| prop_SD_parent | 0.100 |
| prop_SD_M1 | 0.120 |
| prop_SD_M2 | 0.120 |
| add_SD_parent | 0.010 |
| add_SD_M1 | 0.005 |
| add_SD_M2 | 0.005 |

Reference fit (`reference_fit.csv`): FOCE-ELS fit of the expected model (`testing_shiny/reference_fits.R`, or the scripts below for case 36). 
Your fit in the app should end at about the same -2LL; a clearly higher -2LL means a local minimum (try other starting values).

| Variant | Parameter | Estimate | SE | Initial |
|---|---|---|---|---|
| A_parent_2met_parallel | tvV | 49.590000 | 1.7 | 50 |
| A_parent_2met_parallel | tvVM1 | 20.390000 | 0.785 | 20 |
| A_parent_2met_parallel | tvVM2 | 33.230000 | 2 | 30 |
| A_parent_2met_parallel | tvKa | 1.026000 | 0.0603 | 1 |
| A_parent_2met_parallel | tvClo | 2.803000 | 0.207 | 3 |
| A_parent_2met_parallel | tvClf1 | 2.058000 | 0.13 | 2 |
| A_parent_2met_parallel | tvClm1 | 4.076000 | 0.199 | 4 |
| A_parent_2met_parallel | tvClf2 | 1.637000 | 0.134 | 1.5 |
| A_parent_2met_parallel | tvClm2 | 2.505000 | 0.136 | 2.5 |
| A_parent_2met_parallel | tvCpMultStdev | 0.122800 | 0.0107 | 0.1 |
| A_parent_2met_parallel | tvCm1MultStdev | 0.166600 | 0.0106 | 0.12 |
| A_parent_2met_parallel | tvCm2MultStdev | 0.224000 | 0.0174 | 0.12 |
| A_parent_2met_parallel | CpEps | 0.007613 | 0.00114 | 0.01 |
| A_parent_2met_parallel | Cm1Eps | 0.004388 | 0.000334 | 0.005 |
| A_parent_2met_parallel | Cm2Eps | 0.005238 | 0.00151 | 0.005 |
| A_parent_2met_parallel | -2LL | -4460.209000 |  |  |
| A_parent_2met_parallel | RetCode | 2.000000 |  |  |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-24.
