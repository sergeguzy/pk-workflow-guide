# Case 01 · ordered categorical, 3 levels, Emax drug effect

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A `multi()`, B `LL()`
- **Estimation method:** Laplacian

## Files

| File | What it is |
|---|---|
| `01_categorical_3levels_test_steps.pptx` | **the PowerPoint to follow**: every click, and what you should see after it |
| `A_multi.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_multi.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `B_LL.mdl` | expected PML: what the graph must write, before the initial estimates |
| `B_LL.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `data.csv` | the dataset to load in the app (simulated, known true values) |
| `pictures` |  |
| `README.md` | this file |
| `steps.txt` | what to click, in order (short form) |
| `WALKTHROUGH.docx` |  |
| `WALKTHROUGH.html` |  |
| `WALKTHROUGH.md` |  |

`slides_img/` holds the diagram of the model used in the PowerPoint.

## How to test

**Open `01_categorical_3levels_test_steps.pptx` and follow it slide by slide.** Each step says where to click and what you should see.
The short version is below.

1. Start the app (`PK_workflow_app.R`) and create a new project for this case.
2. Do the steps of `steps.txt`:

```
01_categorical_3levels  (data.csv = data_nonmem/sim_1cmt_oral_cat3_emax_rsnlme.csv)

1. Library: PK - 1 compartment, oral.
2. Data: load data.csv; id = ID, time = TIME, Aa = AMT, CObs = CONC; Stratify by DOSE.
3. Responses > Categorical: column CAT (levels 0/1/2), effect Emax, driver C, PML form multi() -> Add.
4. Variant B: the same with PML form LL().
5. Compare the PML tab with A_multi.mdl / B_LL.mdl.
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_multi.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
```

5. In the saved `.mmdl`, `##MAP`, `##COLDEF`, `##MODEL` and `##TABLES` must match the expected `.mmdl`.
   `##Author`, `##Description` and the extra `##ESTARGS` options (ODE solver, standard errors, fast optimization, sort) may differ.
6. Then the initial estimates, the fit and the VPC; compare with the results below.

The project folder is `Documents\PK_workflow\projects\<project name>` (names are cut to 15 characters).

## The dataset, the true model and the expected results

From the testing guide (`data_nonmem/TESTING_GUIDE_categorical_count_tte_joint.md`):

### 1. Ordered categorical, 3 levels

| | |
|---|---|
| File | `sim_1cmt_oral_cat3_emax_rsnlme.csv` (column descriptions: `sim_1cmt_oral_cat3_emax_rsnlme_DEFINE.csv`) |
| Design | 80 subjects, single oral dose 0 (placebo) / 10 / 30 / 100 mg at time 0; CONC and CAT at 0.5, 1, 2, 4, 8, 12, 24 h |
| Mapping | id = ID, time = TIME, Aa = AMT, CObs = CONC, categorical response = CAT (levels 0 / 1 / 2), stratify by DOSE |
| True model | logit P(CAT >= 2) = a + b·C/(C + ec50) + η_a; logit P(CAT >= 1) = logit P(CAT >= 2) + d |
| True values | a = -3, b = 4, ec50 = 1, d = 2, ω²(a) = 0.5 |
| Reference models | `cat_models/pk1cmt_cat3_TRUE_values.mdl`, `pk1cmt_cat3_multi.mmdl`, `pk1cmt_cat3_LL.mmdl` |
| Test | `multi()` vs `LL()` form (same -2LL); empirical-logit curves in Initial estimates; categorical VPC (fraction per level) |


---
Written by `testing_shiny/make_case_readme.R` on 2026-12-23.
