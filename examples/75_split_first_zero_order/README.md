# Case 75 · ONE oral dose (one route, one dose column) split: fraction Fr absorbed first-order (Ka), the rest 1 - Fr enters A1 at a constant rate over D1 (zero-order); Fr in the logit domain; fit: V 39.5, Ka 1.56, CL 3.87, D1 5.86 h, Fr 0.60 (truth 40, 1.5, 4, 6, 0.6); 2-compartment split no gain, plain oral -2LL 350 worse

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A_split_fo_zo
- **Estimation method:** FOCE-ELS

## Files

| File | What it is |
|---|---|
| `75_split_first_zero_order_test_steps.pptx` | **the PowerPoint to follow**: every click, and what you should see after it |
| `A_split_fo_zo.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_split_fo_zo.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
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

**Open `75_split_first_zero_order_test_steps.pptx` and follow it slide by slide.** Each step says where to click and what you should see.
The short version is below.

1. Start the app (`PK_workflow_app.R`) and open the ready test project of this case (window "Which project?", search `test_` + the case number, "Open the selected project"); it holds a copy of this folder in `case_files`.
2. Do the steps of `steps.txt`:

```
75_split_first_zero_order  (data.csv = data_nonmem/sim_split_fo_zo_rsnlme.csv)

1. Data: 60 subjects, ONE oral dose (50, 100 or 200 mg, one dose column Aa), 15 concentrations to 36 h. One route only: no IV dose in the data.
2. Why: part of the dose is absorbed first-order (the fast rise) and the rest enters at a constant rate for some hours (the long plateau): the profile looks like oral + infusion although only one dose was given.
3. New project. Model builder (tab 4) > Library: PK model '1 compartment, ONE oral dose split: fraction Fr first-order + rest zero-order (constant rate, duration D1)', PD 'No PD (PK only)' -> 'Build the PK/PD model'.
4. The diagram: dose Aa -> depot Aa (bioavailability Fr) and a second input into A1 (bioavailability 1 - Fr, duration D1). Both read the SAME column: the PML has dosecol A1 = Aa.
5. Fr = ilogit(logitFr): the fraction is estimated in the logit domain (logitFr = 0 means Fr = 0.5), so it always stays between 0 and 1.
6. Data: data.csv -> Load; Aa = Aa (A1 is filled in by itself with Aa), CObs = CObs; stratify by DOSE.
7. Compare the PML with A_split_fo_zo.mdl (identical before the initial estimates).
8. 3 Initial estimates: 'A. Pre-fit the PK', Write these values.
9. Run tab: FOCE-ELS -> Run; step 3: standard errors Yes, VPC Yes (stratify as proposed). Compare the estimates with true_parameters.csv.
10. Truth: V 40, CL 4, Ka 1.5, Fr 0.6 (logitFr 0.405), D1 6 h (CV 25 %, 25 %, 30 % on V, CL, Ka; proportional error 0.1, additive 0.02).
11. Expected (FOCE-ELS, about 15 s): -2LL -899.2; V 39.5, Ka 1.56, CL 3.87, D1 5.86 h, logitFr 0.403 (Fr 0.60), proportional error 0.103, additive 0.019 (see reference_fit.csv).
12. Compare (same data, same start V 30, CL 3, Ka 1): the 2-compartment split model gives -2LL -898.6, no gain (V2 and Cl2 not identifiable: the data are 1 compartment); the plain oral model 'PK - 1 compartment, oral' gives -2LL -548.3 (350 points worse) and a slower Ka 0.89 that tries to mimic the plateau.
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_split_fo_zo.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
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
| Ka | 1.50 |
| Fr | 0.60 |
| D1 | 6.00 |
| CV_V | 0.25 |
| CV_CL | 0.25 |
| CV_Ka | 0.30 |
| prop_SD | 0.10 |
| add_SD | 0.02 |

Reference fit (`reference_fit.csv`): FOCE-ELS fit of the expected model (`testing_shiny/reference_fits.R`, or the scripts below for case 36). 
Your fit in the app should end at about the same -2LL; a clearly higher -2LL means a local minimum (try other starting values).

| Variant | Parameter | Estimate | SE | Initial |
|---|---|---|---|---|
| A_split_fo_zo | tvV | 39.54000 | 1.4 | 40 |
| A_split_fo_zo | tvKa | 1.56500 | 0.0757 | 1.5 |
| A_split_fo_zo | tvCl | 3.86500 | 0.118 | 4 |
| A_split_fo_zo | tvD1 | 5.86200 | 0.164 | 6 |
| A_split_fo_zo | tvlogitFr | 0.40310 | 0.0649 | 0.4055 |
| A_split_fo_zo | tvCMultStdev | 0.10270 | 0.00305 | 0.1 |
| A_split_fo_zo | CEps | 0.01931 | 0.00187 | 0.02 |
| A_split_fo_zo | -2LL | -899.20210 |  |  |
| A_split_fo_zo | RetCode | 2.00000 |  |  |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-23.
