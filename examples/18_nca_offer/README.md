# Case 18 · step 3 NCA → builder; "Start from the NCA?" when a library model is built before any fit

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A 1 compartment oral (NCA values), B 2 compartments oral (NCA values, V2 and Cl2 from curve stripping)
- **Estimation method:** FOCE-ELS

## Files

| File | What it is |
|---|---|
| `18_nca_offer_test_steps.pptx` | **the PowerPoint to follow**: every click, and what you should see after it |
| `A_1cmt_oral_from_NCA.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_1cmt_oral_from_NCA.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `B_2cmt_oral_from_NCA.mdl` | expected PML: what the graph must write, before the initial estimates |
| `B_2cmt_oral_from_NCA.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `data.csv` | the dataset to load in the app (simulated, known true values) |
| `data_mapping.rds` |  |
| `pictures` |  |
| `README.md` | this file |
| `steps.txt` | what to click, in order (short form) |
| `true_parameters.csv` | the true parameter values of the simulation |
| `WALKTHROUGH.docx` |  |
| `WALKTHROUGH.html` |  |
| `WALKTHROUGH.md` |  |

## How to test

**Open `18_nca_offer_test_steps.pptx` and follow it slide by slide.** Each step says where to click and what you should see.
The short version is below.

1. Start the app (`PK_workflow_app.R`) and create a new project for this case.
2. Do the steps of `steps.txt`:

```
18_nca_offer  (data.csv = data_nonmem/sim_2cmt_cov_rsnlme.csv)

1. New project. Tab 3 Model: Start; 'Start from scratch' if asked; .mdl? No; R; dataset: data.csv of this folder (type its full path, 'Use this file').
2. ID, TIME, CObs, MDV: defaults; EVID: blank -> Answer; doses: 'One column per dosepoint'; A1: blank; Aa: default (Aa).
3. 'Save the results next to the dataset?' No -> the project folder (keeps this folder clean). 'Use the Model builder?' Yes.
4. NCA: Yes; strata: No to SEX and ARM (the NCA is split by dose level by itself); first dose only; Extravascular; all levels (DOSE 50, 100, 200). Expected NCA: Cl 3.509, V 97.89, Ka 2.472.
5. The Model builder opens with A_1cmt_oral_from_NCA.mdl (V, Ka, Cl of the NCA) and the covariates WT, AGE, SEX, DOSE, ARM declared (no relation).
6. Library: PK model 'PK - 2 compartments, oral', PD 'No PD' -> 'Build the PK/PD model': window 'Start from the NCA?' (Cl 3.509, V 97.89, Ka 2.472; V2 = 53.08, Cl2 = 5.166 from the curve stripping) -> 'Yes, take them'; message 'Covariates kept'.
7. Compare with B_2cmt_oral_from_NCA.mdl. Run (FOCE-ELS): -2LL about -1284; V about 31, V2 50, Ka 1.0, Cl2 6.1, Cl 3.5 (true_parameters.csv: 30, 50, 1, 6, 4).
8. Also try: 'No, keep the default values' gives B with the library defaults (V 5, Ka 1.5, Cl 1 ...).
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_1cmt_oral_from_NCA.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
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
| Ka | 1.00 |
| V | 30.00 |
| CL | 4.00 |
| V2 | 50.00 |
| Q | 6.00 |
| WT_on_CL | 0.75 |
| WT_on_V | 1.00 |
| SEX_female_CL_factor | 0.75 |
| AGE_effect | 0.00 |
| CV_CL | 0.30 |
| CV_V | 0.25 |
| CV_Ka | 0.40 |
| prop_SD | 0.12 |
| add_SD | 0.02 |
| LLOQ | 0.01 |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-24.
