# Case 34 · PK/PD library: IV bolus + effect compartment (ke0) + Emax

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A
- **Estimation method:** FOCE-ELS

## Files

| File | What it is |
|---|---|
| `34_pkpd_effect_compartment_test_steps.pptx` | **the PowerPoint to follow**: every click, and what you should see after it |
| `A_pk_ecomp_emax.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_pk_ecomp_emax.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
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

**Open `34_pkpd_effect_compartment_test_steps.pptx` and follow it slide by slide.** Each step says where to click and what you should see.
The short version is below.

1. Start the app (`PK_workflow_app.R`) and open the ready test project of this case (window "Which project?", search `test_` + the case number, "Open the selected project"); it holds a copy of this folder in `case_files`.
2. Do the steps of `steps.txt`:

```
34_pkpd_effect_compartment  (data.csv = data_nonmem/sim_pkpd_effect_cmt_emax_rsnlme.csv)

1. Open the ready project test_NN_... (Which project?). Model builder: Library PK 'PK - 1 compartment, IV bolus', PD 'Emax', '2. Effect compartment?' Yes -> Build.
2. Data: data.csv -> Load; A1 = A1, CObs = CObs, EObs = EObs; stratify by DOSE.
3. Compare the PML with A_pk_ecomp_emax.mdl (identical before the initial estimates).
4. 3 Initial estimates: 'A. Pre-fit the PK' then the PD sliders (E0 near 10, Emax near 50), Write these values.
5. Run tab: FOCE-ELS -> Run; step 3: standard errors Yes, VPC Yes (stratify as proposed). Compare the estimates with true_parameters.csv.
6. Truth: V 20, CL 2; ke0 0.5 /h (effect delayed: hysteresis), E0 10, Emax 50, EC50 2; PD additive SD 2.
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_pk_ecomp_emax.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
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
| CL | 2.00 |
| ke0 | 0.50 |
| E0 | 10.00 |
| Emax | 50.00 |
| EC50 | 2.00 |
| CV_V | 0.25 |
| CV_CL | 0.25 |
| CV_ke0 | 0.30 |
| CV_E0 | 0.20 |
| CV_EC50 | 0.30 |
| PK_prop_SD | 0.10 |
| PK_add_SD | 0.01 |
| PD_add_SD | 2.00 |

Reference fit (`reference_fit.csv`): FOCE-ELS fit of the expected model (`testing_shiny/reference_fits.R`, or the scripts below for case 36). 
Your fit in the app should end at about the same -2LL; a clearly higher -2LL means a local minimum (try other starting values).

| Variant | Parameter | Estimate | SE | Initial |
|---|---|---|---|---|
| A_pk_ecomp_emax | tvV | 19.340000 | 0.577 | 20 |
| A_pk_ecomp_emax | tvCl | 2.032000 | 0.0714 | 2 |
| A_pk_ecomp_emax | tvke0 | 0.473300 | 0.0241 | 0.5 |
| A_pk_ecomp_emax | tvE0 | 9.900000 | 0.467 | 10 |
| A_pk_ecomp_emax | tvEmax | 48.670000 | 0.745 | 50 |
| A_pk_ecomp_emax | tvEC50 | 1.855000 | 0.12 | 2 |
| A_pk_ecomp_emax | tvCMultStdev | 0.100500 | 0.00373 | 0.1 |
| A_pk_ecomp_emax | CEps | 0.009908 | 0.0019 | 0.01 |
| A_pk_ecomp_emax | EEps | 1.862000 | 0.0659 | 2 |
| A_pk_ecomp_emax | -2LL | 2536.777000 |  |  |
| A_pk_ecomp_emax | RetCode | 2.000000 |  |  |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-17.
