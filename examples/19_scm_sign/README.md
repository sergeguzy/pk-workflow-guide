# Case 19 · covariate search (SCM) and "Take the SCM result into the model" (residual SDs taken positive)

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A base (covariates declared), B SCM result Cl-CRCL, V-WT, Cl-WT
- **Estimation method:** FOCE-ELS

## Files

| File | What it is |
|---|---|
| `19_scm_sign_test_steps.pptx` | **the PowerPoint to follow**: every click, and what you should see after it |
| `A_base.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_base.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `B_scm_result.mdl` | expected PML: what the graph must write, before the initial estimates |
| `B_scm_result.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `data.csv` | the dataset to load in the app (simulated, known true values) |
| `pictures` |  |
| `README.md` | this file |
| `steps.txt` | what to click, in order (short form) |
| `true_parameters.csv` | the true parameter values of the simulation |
| `WALKTHROUGH.docx` |  |
| `WALKTHROUGH.html` |  |
| `WALKTHROUGH.md` |  |

## How to test

**Open `19_scm_sign_test_steps.pptx` and follow it slide by slide.** Each step says where to click and what you should see.
The short version is below.

1. Start the app (`PK_workflow_app.R`) and create a new project for this case.
2. Do the steps of `steps.txt`:

```
19_scm_sign  (data.csv = data_nonmem/sim_1cmt_oral_covscen_rsnlme.csv)

1. New project. Model builder: Library: PK model 'PK - 1 compartment, oral', PD 'No PD' -> 'Build the PK/PD model'. Data: data.csv of this folder -> Load; id = ID, time = TIME, Aa = AMT, CObs = CONC (automatic).
2. Covariates tab: add WT, AGE, CRCL (continuous, centre = median, as proposed) and SEX (categorical 0, 1). No relation = A_base.mdl.
3. Run tab: FOCE-ELS -> Run from here (the base fit; answer step 3: SE No, VPC No). Expected -2LL about -106.4.
4. Run tab > Covariate search: tick the 8 relations (Cl and V x WT, AGE, SEX, CRCL); forward p < 0.05, backward p < 0.01 -> Run the covariate search (tab 3; a few minutes).
5. Expected selection (in this order): Cl-CRCL, V-WT, Cl-WT (the truth: true_parameters.csv); AGE and SEX not selected.
6. 'Take the SCM result into the model' = B_scm_result.mdl (values aside). Check: tvCMultStdev and CEps POSITIVE in the PML (an SD enters squared: a fit may end at -0.13; it is taken as 0.13).
7. Run from here: the final fit with the SCM estimates as initial values. Expected -2LL about -199.3; V 52.0, Ka 1.15, Cl 4.85 (at CRCL 78.5, WT 71.6), dCldCRCL 0.54, dVdWT 1.10, dCldWT 0.73.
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
Written by `testing_shiny/make_case_readme.R` on 2026-12-23.
