# Case 61 · Fitting order SEQUENTIAL in 3 stages, one mixed: PK, then categorical + count TOGETHER, then time to event (Naive-Pooled: no random effect left)

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A (case 05 model)
- **Estimation method:** Laplacian

## Files

| File | What it is |
|---|---|
| `A_joint.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_joint.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `data.csv` | the dataset to load in the app (simulated, known true values) |
| `pictures` |  |
| `README.md` | this file |
| `steps.txt` | what to click, in order (short form) |
| `true_parameters.csv` | the true parameter values of the simulation |
| `WALKTHROUGH.docx` |  |
| `WALKTHROUGH.html` |  |
| `WALKTHROUGH.md` |  |

## How to test

No PowerPoint yet for this case: follow `steps.txt` (below).

1. Start the app (`PK_workflow_app.R`) and open the ready test project of this case (window "Which project?", search `test_` + the case number, "Open the selected project"); it holds a copy of this folder in `case_files`.
2. Do the steps of `steps.txt`:

```
61_sequential_joint_3stages  (data.csv = case 05: PK + categorical + count + time to event) - FITTING ORDER: 3 stages, one of them mixed

1. Build the case 05 model (see testing_shiny/05_joint_pk_cat_count_tte/steps.txt) or open A_joint.mmdl of this folder; data.csv -> Load
   (Aa = AMT, ADDL, II, CObs = CONC, CAT, COUNT, EVENT). Starting values near the truth: tvV 20, tvCl 2, tvh0 0.05, tvEmax 5, tva -3, tvb 4, tvd 2, tvEmax_EVENT 3, tvEC50_EVENT 2.
2. Run tab: Fitting order -> 'Sequential: in stages'. CObs = stage 1, CAT = stage 2, COUNT = stage 2 (fitted TOGETHER), EVENT = stage 3.
   Preview: Stage 1 CObs - estimated V, Ka, Cl, CMultStdev; Stage 2 CAT + COUNT - estimated a, b, ec50, d, h0, Emax, EC50, fixed V, Ka, Cl, method Laplacian;
   Stage 3 EVENT - estimated h0_EVENT, Emax_EVENT, EC50_EVENT, fixed V, Ka, Cl, method Naive-Pooled (no random effect left).
3. Run from here (standard errors Yes; VPC No to go fast). 3 fits one after the other (about 1.5 min with 4 cores).
4. Expected (Laplacian in the .mmdl):
   - stage 1: -2LL -728.9, V 19.3, Ka 1.01, Cl 1.94 (truth 20, 1, 2) - the additive PK error goes to 0, so no standard errors: choose a proportional CObs error to get them;
   - stage 2: -2LL 17852.3, a -2.73, b 3.40, ec50 0.88, d 1.84 (truth -3, 4, 1, 2); h0 0.052, Emax 5.7, EC50 1.03 (count truth 0.05, hmax/b0 = 6, 1);
   - stage 3: -2LL 1476.5, h0_EVENT 0.00104, Emax_EVENT 2.3, EC50_EVENT 0.74 (truth 0.001, 3, 2).
   joint_SEQUENTIAL_SUMMARY.csv lists the 3 stages; joint_stage2_data.csv and joint_stage3_data.csv hold the columns V, Ka, Cl (post hoc of stage 1).
5. Tab 3 variant: run A_joint.mmdl in tab 3; 'simultaneously or sequentially?' -> 2; 'Stage 1 ... FIRST?' -> CObs; 'Stage 2 ... NEXT?' -> CAT, COUNT; stage 3 = EVENT (not asked).
6. Other orders to try: every response its own stage (1, 2, 3, 4); or COUNT first (stage 1 = COUNT estimates the PK too, through C).
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_joint.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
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
| Ka | 1.0000 |
| V | 20.0000 |
| Cl | 2.0000 |
| CV_V | 0.3000 |
| CV_Cl | 0.3000 |
| PK_prop_SD | 0.1000 |
| TTE_h0 | 0.0010 |
| TTE_Emax | 3.0000 |
| TTE_EC50 | 2.0000 |
| CAT_a | -3.0000 |
| CAT_b | 4.0000 |
| CAT_ec50 | 1.0000 |
| CAT_d | 2.0000 |
| CAT_omega_a | 0.5000 |
| CNT_b0 | 0.0500 |
| CNT_hmax | 0.3000 |
| CNT_EC50c | 1.0000 |
| CNT_CV_b0 | 0.3000 |
| dropout_hazard | 0.0002 |
| study_end_h | 672.0000 |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-18.
