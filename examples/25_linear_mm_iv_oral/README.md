# Case 25 · 2 compartments, IV bolus + oral (F), linear + Michaelis-Menten elimination (flow added in the Flows tab), WT / SEX

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A covariates declared, B WT and SEX on Cl and V
- **Estimation method:** FOCE-ELS

## Files

| File | What it is |
|---|---|
| `25_linear_mm_iv_oral_test_steps.pptx` | **the PowerPoint to follow**: every click, and what you should see after it |
| `A_lin_mm.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_lin_mm.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `B_lin_mm_WT_SEX.mdl` | expected PML: what the graph must write, before the initial estimates |
| `B_lin_mm_WT_SEX.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `data.csv` | the dataset to load in the app (simulated, known true values) |
| `data_nonmem.csv` | the same data in NONMEM format |
| `pictures` |  |
| `README.md` | this file |
| `reference_fit.csv` | the fit your run should reach: each expected model fitted from starting values away from or near the truth (-2LL, estimates, SE) |
| `steps.txt` | what to click, in order (short form) |
| `true_parameters.txt` | the true model of the simulation (text) |
| `WALKTHROUGH.docx` |  |
| `WALKTHROUGH.html` |  |
| `WALKTHROUGH.md` |  |

## How to test

**Open `25_linear_mm_iv_oral_test_steps.pptx` and follow it slide by slide.** Each step says where to click and what you should see.
The short version is below.

1. Start the app (`PK_workflow_app.R`) and open the ready test project of this case (window "Which project?", search `test_` + the case number, "Open the selected project"); it holds a copy of this folder in `case_files`.
2. Do the steps of `steps.txt`:

```
25_linear_mm_iv_oral  (data.csv = data_nonmem/sim_2cmt_lin_mm_sex_wt_rsnlme.csv)

1. Open the ready project test_NN_... (Which project?). Model builder: Library: PK model 'PK - 2 compartments, IV bolus + oral (bioavailability F)', PD 'No PD' -> 'Build the PK/PD model'.
2. Flows tab: add a flow from A1 to elimination, type Michaelis-Menten (Vmax, Km) - the linear clearance stays: linear + saturable.
3. Data: data.csv -> Load; Aa = Aa (oral, ROUTE 2), A1 = A1 (IV bolus, ROUTE 1), CObs = CObs; stratify by ROUTE and DOSE.
4. Covariates: WT, AGE (continuous), SEX (categorical) as proposed, no relation = A_lin_mm.mdl.
5. 3 Initial estimates: 'A. Pre-fit the PK', Write these values.
6. Run tab: FOCE-ELS -> Run; step 3: standard errors Yes, VPC Yes (stratify as proposed). Compare the estimates with true_parameters.csv.
7. Covariates tab: WT on Cl and V (power), SEX on Cl and V (categorical) = B_lin_mm_WT_SEX.mdl (values aside); Run.
8. Truth: CL 2 x (WT/70)^0.75 x exp(-0.35 SEX), V 20 x (WT/70) x exp(0.3 SEX), Ka 1, Q 5, V2 40, Vmax 10, Km 2, F 0.6; AGE no effect.
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_lin_mm.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
```

5. In the saved `.mmdl`, `##MAP`, `##COLDEF`, `##MODEL` and `##TABLES` must match the expected `.mmdl`.
   `##Author`, `##Description` and the extra `##ESTARGS` options (ODE solver, standard errors, fast optimization, sort) may differ.
6. Then the initial estimates, the fit and the VPC; compare with the results below.

The project folder is `Documents\PK_workflow\projects\<project name>` (names are cut to 15 characters).

## The dataset, the true model and the expected results

Not in the testing guide: `steps.txt` above and the files of this folder (`true_parameters.csv` when present) describe the case.

Reference fit (`reference_fit.csv`): FOCE-ELS fit of the expected model (`testing_shiny/reference_fits.R`, or the scripts below for case 36). 
Your fit in the app should end at about the same -2LL; a clearly higher -2LL means a local minimum (try other starting values).

| Variant | Parameter | Estimate | SE | Initial |
|---|---|---|---|---|
| A_lin_mm | tvV | 24.670000 |  | 20 |
| A_lin_mm | tvV2 | 40.170000 |  | 40 |
| A_lin_mm | tvKa | 1.045000 |  | 1 |
| A_lin_mm | tvCl2 | 5.088000 |  | 5 |
| A_lin_mm | tvCl | 1.387000 |  | 2 |
| A_lin_mm | tvVmax | 11.680000 |  | 10 |
| A_lin_mm | tvKm | 2.145000 |  | 2 |
| A_lin_mm | tvlogitF | 0.416500 |  | 0.4055 |
| A_lin_mm | tvCMultStdev | 0.146600 |  | 0.15 |
| A_lin_mm | CEps | 0.001000 |  | 0.01 |
| A_lin_mm | -2LL | -3914.807000 |  |  |
| A_lin_mm | RetCode | 1.000000 |  |  |
| B_lin_mm_WT_SEX | tvV | 30.080000 |  | 20 |
| B_lin_mm_WT_SEX | tvV2 | 39.820000 |  | 40 |
| B_lin_mm_WT_SEX | tvKa | 1.031000 |  | 1 |
| B_lin_mm_WT_SEX | tvCl2 | 5.087000 |  | 5 |
| B_lin_mm_WT_SEX | tvCl | 1.174000 |  | 2 |
| B_lin_mm_WT_SEX | tvVmax | 12.390000 |  | 10 |
| B_lin_mm_WT_SEX | tvKm | 2.322000 |  | 2 |
| B_lin_mm_WT_SEX | tvlogitF | 0.432300 |  | 0.4055 |
| B_lin_mm_WT_SEX | dCldWT | 1.050000 |  | 0.75 |
| B_lin_mm_WT_SEX | dCldSEX0 | 0.481200 |  | 0.35 |
| B_lin_mm_WT_SEX | dVdWT | 1.317000 |  | 1 |
| B_lin_mm_WT_SEX | dVdSEX0 | -0.379900 |  | -0.3 |
| B_lin_mm_WT_SEX | tvCMultStdev | 0.146500 |  | 0.15 |
| B_lin_mm_WT_SEX | CEps | 0.001001 |  | 0.01 |
| B_lin_mm_WT_SEX | -2LL | -4050.005000 |  |  |
| B_lin_mm_WT_SEX | RetCode | 2.000000 |  |  |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-24.
