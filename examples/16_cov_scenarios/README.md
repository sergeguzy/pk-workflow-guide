# Case 16 · covariate scenarios (WT, AGE, SEX, CRCL)

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A base (covariates declared), B scenario WT+CRCL
- **Estimation method:** FOCE-ELS

## Files

| File | What it is |
|---|---|
| `16_cov_scenarios_test_steps.pptx` | **the PowerPoint to follow**: every click, and what you should see after it |
| `A_base.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_base.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `B_S2_WT_CRCL.mdl` | expected PML: what the graph must write, before the initial estimates |
| `B_S2_WT_CRCL.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `data.csv` | the dataset to load in the app (simulated, known true values) |
| `pictures` |  |
| `README.md` | this file |
| `steps.txt` | what to click, in order (short form) |
| `true_parameters.csv` | the true parameter values of the simulation |
| `WALKTHROUGH.docx` |  |
| `WALKTHROUGH.html` |  |
| `WALKTHROUGH.md` |  |

`slides_img/` holds the diagram of the model used in the PowerPoint.

## How to test

**Open `16_cov_scenarios_test_steps.pptx` and follow it slide by slide.** Each step says where to click and what you should see.
The short version is below.

1. Start the app (`PK_workflow_app.R`) and create a new project for this case.
2. Do the steps of `steps.txt`:

```
16_cov_scenarios  (data.csv = data_nonmem/sim_1cmt_oral_covscen_rsnlme.csv)

1. Library: PK - 1 compartment, oral. Data: id = ID, time = TIME, Aa = AMT, CObs = CONC; covariates WT, AGE, SEX, CRCL.
2. Covariates tab: WT, AGE, CRCL continuous (centre = median, as proposed), SEX categorical (0, 1). No relation (A_base.mdl).
3. Run tab > Covariate scenarios: add S1 'WT' = Cl-WT, V-WT; S2 'WT+CRCL' = Cl-WT, V-WT, Cl-CRCL; S3 'WT+CRCL+SEX' = S2 + Cl-SEX; S4 'AGE' = Cl-AGE, V-WT.
4. Keep 'Also fit the base model' ticked -> Run the scenarios (5 fits, tab 3).
5. Expected: S2 has the lowest AIC (green row); S3 adds a SEX effect that is not significant (p > 0.05 against S2); S4 is worse than S2 (AGE acts through CRCL).
6. Select S2 > Take this scenario into the model: the model is B_S2_WT_CRCL.mdl with the estimates of S2 as initial values. Then Run from here.
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_base.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
```

5. In the saved `.mmdl`, `##MAP`, `##COLDEF`, `##MODEL` and `##TABLES` must match the expected `.mmdl`.
   `##Author`, `##Description` and the extra `##ESTARGS` options (ODE solver, standard errors, fast optimization, sort) may differ.
6. Then the initial estimates, the fit and the VPC; compare with the results below.

The project folder is `Documents\PK_workflow\projects\<project name>` (names are cut to 15 characters).

## The dataset, the true model and the expected results

Not in the testing guide: `steps.txt` above and the files of this folder (`true_parameters.csv` when present) describe the case.

True parameters (`true_parameters.csv`):

| Parameter | True |
|---|---|
| tvKa | 1.20 |
| tvV | 50.00 |
| tvCl | 5.00 |
| dVdWT (power, WT/70) | 1.00 |
| dCldWT (power, WT/70) | 0.75 |
| dCldCRCL (power, CRCL/90) | 0.50 |
| AGE effect | 0.00 |
| SEX effect | 0.00 |
| omega_Ka | 0.16 |
| omega_V | 0.09 |
| omega_Cl | 0.09 |
| prop_SD | 0.15 |
| add_SD | 0.02 |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-17.
