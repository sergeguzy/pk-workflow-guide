# Case 09 · Phoenix output tables (5 kinds)

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A (`##TABLES`)
- **Estimation method:** FOCE-ELS

## Files

| File | What it is |
|---|---|
| `09_output_tables_test_steps.pptx` | **the PowerPoint to follow**: every click, and what you should see after it |
| `A_tables.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_tables.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `data.csv` | the dataset to load in the app (simulated, known true values) |
| `pictures` |  |
| `README.md` | this file |
| `steps.txt` | what to click, in order (short form) |
| `WALKTHROUGH.docx` |  |
| `WALKTHROUGH.html` |  |
| `WALKTHROUGH.md` |  |

`slides_img/` holds the diagram of the model used in the PowerPoint.

## How to test

**Open `09_output_tables_test_steps.pptx` and follow it slide by slide.** Each step says where to click and what you should see.
The short version is below.

1. Start the app (`PK_workflow_app.R`) and create a new project for this case.
2. Do the steps of `steps.txt`:

```
09_output_tables  (data.csv = data_nonmem/sim_1cmt_oral_urine_tables_rsnlme.csv)

1. Build the model of 08 (or open 08's .mmdl); Covariates tab: declare WT (no relationship). Data: WT = WT.
2. Run tab > Output tables: T_times.csv at times 0, 12, 24, 36, 48, 60, 72 with C, Ae, nDose, Clnr; T_obs.csv at each observation of CObs, AeObs with C, Ae + TAD, IRES, IWRES;
3.   T_dose.csv at each dose into Aa with nDose, A1 + TAD; T_covr.csv when WT changes with V, Clr; T_keep.csv one row per record with C, Ae.
4. Compare the saved .mmdl with A_tables.mmdl (##TABLES block).
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_tables.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
```

5. In the saved `.mmdl`, `##MAP`, `##COLDEF`, `##MODEL` and `##TABLES` must match the expected `.mmdl`.
   `##Author`, `##Description` and the extra `##ESTARGS` options (ODE solver, standard errors, fast optimization, sort) may differ.
6. Then the initial estimates, the fit and the VPC; compare with the results below.

The project folder is `Documents\PK_workflow\projects\<project name>` (names are cut to 15 characters).

## The dataset, the true model and the expected results

From the testing guide (`data_nonmem/TESTING_GUIDE_categorical_count_tte_joint.md`):

### 9. Output tables (Phoenix tables)

| | |
|---|---|
| File | `sim_1cmt_oral_urine_tables_rsnlme.csv` = the dataset of 8 + a weight column WT (40 to 90 kg, +2 kg from 48 h on, so it changes once per subject) |
| Model | the urine / dose-counter model of section 8; declare WT in the Covariates tab (no relationship needed) |
| Builder | Run tab -> "Output tables (as in Phoenix)": file name, rows at the times / at each dose into / at each observation of / when a covariate changes / one row per record, the variables (columns), special variables TAD, IRES, Weight, IWRES (the last 3 need the observation rows) |
| After the run | the csv files are in the fit folder; the Run tab shows the first 30 rows of each (drop-down) |

The 5 tables of the check and the lines the graph writes into the .mmdl:

```
##TABLES
table(file="T_times.csv", time(0, 12, 24, 36, 48, 60, 72), C, Ae, nDose, Clnr)
table(file="T_obs.csv", obs(CObs, AeObs), C, Ae, specvar(TAD, IRES, IWRES))
table(file="T_dose.csv", dose(Aa), nDose, A1, specvar(TAD))
table(file="T_covr.csv", covr(WT), V, Clr)
table(file="T_keep.csv", C, Ae, mode = keep)
```

Engine check (`doafter_check/tables_check.R`): -2LL 473.96 (the same as without tables). Rows: T_times 280 (40 subjects x 7 times), T_obs 760
(every observation, with ObsName, TAD, IRES, IWRES), T_dose 120 (40 x 3 doses; nDose = 1, 2, 3), T_covr 880, T_keep 880 (one per record,
with TableSource). A covariate listed only in a table is declared `covariate(WT)` in the PML automatically, so the engine can write its rows.


---
Written by `testing_shiny/make_case_readme.R` on 2026-12-19.
