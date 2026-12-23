# Case 26 · parent + metabolite, metabolite also dosed (volume identifiable)

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A
- **Estimation method:** FOCE-ELS

## Files

| File | What it is |
|---|---|
| `26_parent_metabolite_test_steps.pptx` | **the PowerPoint to follow**: every click, and what you should see after it |
| `A_parent_metabolite.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_parent_metabolite.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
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

**Open `26_parent_metabolite_test_steps.pptx` and follow it slide by slide.** Each step says where to click and what you should see.
The short version is below.

1. Start the app (`PK_workflow_app.R`) and open the ready test project of this case (window "Which project?", search `test_` + the case number, "Open the selected project"); it holds a copy of this folder in `case_files`.
2. Do the steps of `steps.txt`:

```
26_parent_metabolite  (data.csv = data_nonmem/sim_parent_metabolite_rsnlme.csv)

1. Open the ready project test_NN_... (Which project?). Model builder: Library: PK model 'Parent + metabolite (metabolite also dosed: identifiable)', PD 'No PD' -> 'Build the PK/PD model'.
2. Data: data.csv -> Load; Aa = Aa (parent, oral), M1 = M1 (the IV metabolite doses of arm C), CpObs = CpObs, CmObs = CmObs; stratify by ARM.
3. Compare the PML with A_parent_metabolite.mdl (identical before the initial estimates).
4. 3 Initial estimates: 'A. Pre-fit the PK', Write these values.
5. Run tab: FOCE-ELS -> Run; step 3: standard errors Yes, VPC Yes (stratify as proposed). Compare the estimates with true_parameters.csv.
6. Truth: Ka 1, V 50, Clo 3 (other routes), Clf 2 (formation), VM1 20, Clm 4. Arm C (metabolite dosed) makes VM1 identifiable.
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_parent_metabolite.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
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
| CLf | 2.000 |
| Vm | 20.000 |
| CLm | 4.000 |
| CL_parent_total | 5.000 |
| fm | 0.400 |
| CV_Ka | 0.300 |
| CV_V | 0.200 |
| CV_CLo | 0.250 |
| CV_CLf | 0.250 |
| CV_Vm | 0.200 |
| CV_CLm | 0.250 |
| prop_SD_parent | 0.100 |
| add_SD_parent | 0.010 |
| prop_SD_metabolite | 0.120 |
| add_SD_metabolite | 0.005 |

Reference fit (`reference_fit.csv`): FOCE-ELS fit of the expected model (`testing_shiny/reference_fits.R`, or the scripts below for case 36). 
Your fit in the app should end at about the same -2LL; a clearly higher -2LL means a local minimum (try other starting values).

| Variant | Parameter | Estimate | SE | Initial |
|---|---|---|---|---|
| A_parent_metabolite | tvV | 50.150000 | 1.41 | 50 |
| A_parent_metabolite | tvVM1 | 19.270000 | 0.794 | 20 |
| A_parent_metabolite | tvKa | 1.007000 | 0.0408 | 1 |
| A_parent_metabolite | tvClo | 3.449000 | 0.219 | 3 |
| A_parent_metabolite | tvClf | 2.009000 | 0.134 | 2 |
| A_parent_metabolite | tvClm | 3.944000 | 0.18 | 4 |
| A_parent_metabolite | tvCpMultStdev | 0.114400 | 0.00544 | 0.1 |
| A_parent_metabolite | tvCmMultStdev | 0.189900 | 0.0147 | 0.12 |
| A_parent_metabolite | CpEps | 0.008312 | 0.000761 | 0.01 |
| A_parent_metabolite | CmEps | 0.004952 | 0.000405 | 0.005 |
| A_parent_metabolite | -2LL | -3047.317000 |  |  |
| A_parent_metabolite | RetCode | 1.000000 |  |  |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-23.
