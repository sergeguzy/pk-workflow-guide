# Case 00 · the whole workflow: step 2 conversion, NCA, builder, 1 → 2 compartments + lag, covariate search, report

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A 1 compartment oral, B 2 compartments + lag, C final (WT, SEX on Cl)
- **Estimation method:** FOCE-ELS

## Files

| File | What it is |
|---|---|
| `00_tutorial_pk_test_steps.pptx` | **the PowerPoint to follow**: every click, and what you should see after it |
| `A_1cmt_oral.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_1cmt_oral.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `B_2cmt_tlag.mdl` | expected PML: what the graph must write, before the initial estimates |
| `B_2cmt_tlag.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `C_final_WT_SEX_on_Cl.mdl` | expected PML: what the graph must write, before the initial estimates |
| `C_final_WT_SEX_on_Cl.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `data.csv` | the dataset to load in the app (simulated, known true values) |
| `data_nonmem.csv` | the same data in NONMEM format |
| `pictures` |  |
| `README.md` | this file |
| `steps.txt` | what to click, in order (short form) |
| `true_parameters.csv` | the true parameter values of the simulation |
| `WALKTHROUGH.docx` |  |
| `WALKTHROUGH.html` |  |
| `WALKTHROUGH.md` |  |

`slides_img/` holds the diagram of the model used in the PowerPoint.

## How to test

**Open `00_tutorial_pk_test_steps.pptx` and follow it slide by slide.** Each step says where to click and what you should see.
The short version is below.

1. Start the app (`PK_workflow_app.R`) and create a new project for this case.
2. Do the steps of `steps.txt`:

```
00_tutorial_pk  (data.csv = data_nonmem/sim_2cmt_tlag_wt_sex_rsnlme.csv)

1. Tab 1 Setup: every row green ('Check again'). Project window: New project, 'Create and open'.
2. Tab 2 Dataset: Start; 'A NONMEM dataset -> convert it'; data_nonmem.csv of this folder; no define file (No); columns ID TIME EVID CMT AMT DV MDV DVID proposed; route of CMT 1: oral; CMT 1 -> Aa; CMT 2 -> CObs (proposed); save: the proposed <project>/data_rsnlme.csv; Data tools: No; 'Is this the final dataset ...?' Yes.
3. Tab 3 Model: Start; .mdl? No; R; the final dataset is taken without asking; ID, TIME, CObs; covariates WT, AGE (continuous), SEX, DOSE (categorical); ARM (text) only as a stratum.
4. 'Use the Model builder?' Yes; NCA: first dose, extravascular, stratum DOSE -> the Model builder opens with the data, the mapping, the covariates and CL, V, Ka of the NCA.
5. Model builder: Library: PK model 'PK - 1 compartment, oral', PD 'No PD' -> 'Build the PK/PD model' ('Start from the NCA?' Yes; covariates kept) = A_1cmt_oral.mdl (values aside); 3 Initial estimates: 'A. Pre-fit the PK', Write these values; Run (FOCE-ELS); answer step 3 (SE, VPC by DOSE).
6. Library: PK model 'PK - 2 compartments, oral with lag time', PD 'No PD' -> 'Build the PK/PD model' ('Start from the final estimates of the previous model?' Yes: V2, Cl2 from the curve stripping) = B_2cmt_tlag.mdl (values aside); Run - a Run while step 3 still asks: 'Start it when step 3 is done'. -2LL far lower than 1 compartment.
7. 6 Covariate search: WT, SEX, AGE on Cl and V (not DOSE, ARM); expected WT and SEX on Cl, not AGE; Take the SCM result = C_final_WT_SEX_on_Cl.mdl (values aside; residual SDs positive).
8. 7 Final model: GOF, VPC by DOSE (one bin per time, 72 h included); tab 6 My work 'Report on these runs'; tab 5 Report: Base / Final, 'Create full report (Word + HTML)'.
9. Truth: true_parameters.csv (Ka 1.5, Tlag 0.4, V 30, CL 4, V2 50, Q 6; CL x (WT/70)^0.75 x 0.70 for SEX = 1; AGE no effect).
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_1cmt_oral.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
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
| Ka | 1.50 |
| Tlag | 0.40 |
| V | 30.00 |
| CL | 4.00 |
| V2 | 50.00 |
| Q | 6.00 |
| WT_on_CL_exponent | 0.75 |
| SEX_female_CL_factor | 0.70 |
| CV_CL | 0.30 |
| CV_V | 0.25 |
| CV_Ka | 0.40 |
| corr_nCL_nV | 0.50 |
| prop_SD | 0.12 |
| add_SD | 0.02 |
| LLOQ | 0.01 |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-24.
