# Case 07 · reset column (2 periods per subject), sort off

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A (`##COLDEF reset`, `sort=FALSE`)
- **Estimation method:** FOCE-ELS

## Files

| File | What it is |
|---|---|
| `07_reset_sort_test_steps.pptx` | **the PowerPoint to follow**: every click, and what you should see after it |
| `A_reset.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_reset.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `data.csv` | the dataset to load in the app (simulated, known true values) |
| `pictures` |  |
| `README.md` | this file |
| `steps.txt` | what to click, in order (short form) |
| `WALKTHROUGH.docx` |  |
| `WALKTHROUGH.html` |  |
| `WALKTHROUGH.md` |  |

`slides_img/` holds the diagram of the model used in the PowerPoint.

## How to test

**Open `07_reset_sort_test_steps.pptx` and follow it slide by slide.** Each step says where to click and what you should see.
The short version is below.

1. Start the app (`PK_workflow_app.R`) and create a new project for this case.
2. Do the steps of `steps.txt`:

```
07_reset_sort  (data.csv = data_nonmem/sim_1cmt_oral_reset_rsnlme.csv)

1. Library: PK - 1 compartment, oral.
2. Data: id = ID, time = TIME, Aa = AMT, CObs = CONC; 'Reset - restart the subject' = RESET (automatic), low/high 1/1.
3. Run tab: the Sort box is unticked automatically.
4. Compare the saved .mmdl with A_reset.mmdl: ##COLDEF reset("RESET", c(1, 1)) and sort=FALSE.
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_reset.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
```

5. In the saved `.mmdl`, `##MAP`, `##COLDEF`, `##MODEL` and `##TABLES` must match the expected `.mmdl`.
   `##Author`, `##Description` and the extra `##ESTARGS` options (ODE solver, standard errors, fast optimization, sort) may differ.
6. Then the initial estimates, the fit and the VPC; compare with the results below.

The project folder is `Documents\PK_workflow\projects\<project name>` (names are cut to 15 characters).

## The dataset, the true model and the expected results

From the testing guide (`data_nonmem/TESTING_GUIDE_categorical_count_tte_joint.md`):

### 7. Reset (two periods per subject) and the sort option

| | |
|---|---|
| File | `sim_1cmt_oral_reset_rsnlme.csv` (generator: `make_sim_reset_crossover_dataset.R`); the same data with period 2 shifted by 1000 h and no reset: `sim_1cmt_oral_reset_shifted_rsnlme.csv` |
| Design | 30 subjects × 2 periods: 10 mg at time 0, then 30 mg; TIME restarts at 0 in period 2; samples 0.5 to 24 h. RESET = 1 on the first record of period 2, else 0 |
| True model | 1 compartment oral, Ka 1, V 20, Cl 2 (30 % CV, the same subject in both periods), 10 % proportional error |
| Builder | Data tab: "Reset - restart the subject" is mapped to RESET automatically; low / high = 1 / 1 proposed from the data; the Run tab "Sort" box is unticked automatically |
| Written | `##COLDEF` / `reset("RESET", c(1, 1))` after `##MAP`, and `sort=FALSE` in `##ESTARGS` |

Engine check (`reset_sort_check/reset_sort_check.R`, FOCE-ELS):

| Model | -2LL | V | Cl | Ka |
|---|---|---|---|---|
| reset column | -1381.325 | 20.68 | 1.995 | 0.995 |
| shifted times, no reset (full washout) | -1381.325 (identical) | 20.68 | 1.995 | 0.995 |
| restarting times, no reset | refused by the engine: "backwards time step from 24 to 0" | | | |
| power/BQL data, sort TRUE vs FALSE | -344.560 both | | | |

The same reset fit started from the app: -1381.32.


---
Written by `testing_shiny/make_case_readme.R` on 2026-12-24.
