# Case 30 · PK/PD library: PK + indirect response I (inhibition of Kin), multiple doses

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A
- **Estimation method:** FOCE-ELS

## Files

| File | What it is |
|---|---|
| `30_pkpd_indirect_response_test_steps.pptx` | **the PowerPoint to follow**: every click, and what you should see after it |
| `A_pk_idr1.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_pk_idr1.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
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

**Open `30_pkpd_indirect_response_test_steps.pptx` and follow it slide by slide.** Each step says where to click and what you should see.
The short version is below.

1. Start the app (`PK_workflow_app.R`) and open the ready test project of this case (window "Which project?", search `test_` + the case number, "Open the selected project"); it holds a copy of this folder in `case_files`.
2. Do the steps of `steps.txt`:

```
30_pkpd_indirect_response  (data.csv = data_nonmem/sim_1cmt_oral_irm1_md_rsnlme.csv)

1. Open the ready project test_NN_... (Which project?). Model builder: Library PK 'PK - 1 compartment, oral', PD 'Indirect response 1 - inhibition of production (Kin)', start at steady state -> Build.
2. Data: data.csv -> Load; Aa = Aa, ADDL = ADDL, II = II, CObs = CObs, RObs = RObs.
3. Compare the PML with A_pk_idr1.mdl (identical before the initial estimates).
4. 3 Initial estimates: 'A. Pre-fit the PK' then the PD sliders (R0 near the baseline 100, Kout 0.1), Write these values.
5. Run tab: FOCE-ELS -> Run; step 3: standard errors Yes, VPC Yes (stratify as proposed). Compare the estimates with true_parameters.csv.
6. Truth: CL 5, V 50, Ka 1; R0 100, Kout 0.1 (Kin = R0 x Kout = 10), Imax 0.8 (logitImax 1.386), IC50 3; PD additive SD 4.
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_pk_idr1.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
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
| Ka | 1.00 |
| R0 | 100.00 |
| Kout | 0.10 |
| Imax | 0.80 |
| IC50 | 3.00 |
| Kin | 10.00 |
| CV_CL | 0.30 |
| CV_V | 0.25 |
| CV_Ka | 0.30 |
| CV_R0 | 0.15 |
| CV_Kout | 0.20 |
| CV_IC50 | 0.30 |
| PK_prop_SD | 0.10 |
| PK_add_SD | 0.01 |
| PD_add_SD | 4.00 |
| II | 12.00 |
| ADDL | 10.00 |

Reference fit (`reference_fit.csv`): FOCE-ELS fit of the expected model (`testing_shiny/reference_fits.R`, or the scripts below for case 36). 
Your fit in the app should end at about the same -2LL; a clearly higher -2LL means a local minimum (try other starting values).

| Variant | Parameter | Estimate | SE | Initial |
|---|---|---|---|---|
| A_pk_idr1 | tvV | 48.630000 | 1.4 | 50 |
| A_pk_idr1 | tvKa | 0.922300 | 0.0295 | 1 |
| A_pk_idr1 | tvCl | 4.782000 | 0.164 | 5 |
| A_pk_idr1 | tvIC50 | 3.168000 | 0.177 | 3 |
| A_pk_idr1 | tvKout | 0.104600 | 0.00321 | 0.1 |
| A_pk_idr1 | tvlogitImax | 1.387000 | 0.0518 | 1.386 |
| A_pk_idr1 | tvR0 | 99.690000 | 2.18 | 100 |
| A_pk_idr1 | tvCMultStdev | 0.097800 | 0.00163 | 0.1 |
| A_pk_idr1 | CEps | 0.009627 | 0.00101 | 0.01 |
| A_pk_idr1 | REps | 4.038000 | 0.0853 | 4 |
| A_pk_idr1 | -2LL | 10484.490000 |  |  |
| A_pk_idr1 | RetCode | 1.000000 |  |  |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-23.
