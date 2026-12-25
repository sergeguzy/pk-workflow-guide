# Case 05 · PK + categorical + count + TTE in one model

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A joint
- **Estimation method:** Laplacian

## Files

| File | What it is |
|---|---|
| `05_joint_pk_cat_count_tte_test_steps.pptx` | **the PowerPoint to follow**: every click, and what you should see after it |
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

`slides_img/` holds the diagram of the model used in the PowerPoint.

## How to test

**Open `05_joint_pk_cat_count_tte_test_steps.pptx` and follow it slide by slide.** Each step says where to click and what you should see.
The short version is below.

1. Start the app (`PK_workflow_app.R`) and create a new project for this case.
2. Do the steps of `steps.txt`:

```
05_joint_pk_cat_count_tte  (data.csv = data_nonmem/sim_1cmt_oral_pk_cat_count_tte_rsnlme.csv)

1. Library: PK - 1 compartment, oral.
2. Data: id = ID, time = TIME, Aa = AMT, ADDL = ADDL, II = II, CObs = CONC; Stratify by DOSE.
3. Responses: Categorical CAT (Emax, C, multi) -> Add; Count COUNT (Poisson, Emax with baseline, time None, C, count) -> Add; Time to event EVENT (Emax with baseline, Constant, C, event) -> Add.
4. Compare with A_joint.mdl (names get suffixes _CAT, _COUNT, _EVENT when several responses share a parameter name).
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

From the testing guide (`data_nonmem/TESTING_GUIDE_categorical_count_tte_joint.md`):

### 5. JOINT model: PK + categorical + count + time to event

| | |
|---|---|
| File | `sim_1cmt_oral_pk_cat_count_tte_rsnlme.csv` |
| Design | 150 subjects, daily oral 0 / 10 / 30 / 100 / 300 mg for 28 days; CONC; CAT (3 levels) 2 h and 24 h after the dose on days 1, 7, 14 and 28; COUNT once a day (events of the previous 24 h); EVENT (first event, dropout) |
| Mapping | id = ID, time = TIME, Aa = AMT, ADDL = ADDL, II = II, CObs = CONC, categorical = CAT, count = COUNT, time to event = EVENT, stratify by DOSE |
| True model | CAT: logit P(CAT >= 2) = a + b·C/(C + ec50) + η_a, logit P(CAT >= 1) = that + d · COUNT: hazard = b0·exp(η) + hmax·C/(C + EC50c) · EVENT: hazard = h0·(1 + Emax·C/(C + EC50)) |
| True values | CAT a = -3, b = 4, ec50 = 1, d = 2, ω²(a) = 0.5 · COUNT b0 = 0.05 /h (CV 30 %), hmax = 0.3 /h, EC50c = 1 · EVENT h0 = 0.001 /h, Emax = 3, EC50 = 2 |
| Reference model | `tte_models/B_pk_cat_count_tte.mmdl` (-2LL 18537.30 at its estimates) |
| Builder check | `tte_models/joint_check/` (see below) |

How to build it in the Model builder: 1-compartment oral template, then in Responses add CAT (categorical, driver C), COUNT
(count, driver C) and EVENT (time to event, driver C), in any order.
- Builder default count hazard = h0·(1 + Emax·C/(C + EC50)), random effect on h0 (it multiplies the drug part too).
- To get exactly the true model, type the count hazard `h0 + hmax * C / (C + EC50c)`. The new names become parameters.

Engine check of the joint model drawn in the builder (`joint_check/joint_check.R`):

| Builder model | -2LL |
|---|---|
| statements (`multi`, `count`, `event`), default count hazard | 18547.71 |
| all `LL()`, default count hazard | 18547.74 (same as the statements) |
| statements, count hazard typed as the true model | 18548.18 (RetCode 2: stopped early, at a different optimum) |
| same, started from the hand-written estimates | **18537.30** = the hand-written model |

The drawn joint model is the same model as the hand-written one. From the default starting values the engine stopped at a
slightly worse optimum (ω²(a) 0.32 instead of 0.56). Use the pre-fits in Initial estimates, or fit twice, before trusting the
-2LL.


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
Written by `testing_shiny/make_case_readme.R` on 2026-12-24.
