# Case 03 · time to the first event, Emax on the hazard

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A `event()`, B `LL()`
- **Estimation method:** Laplacian

## Files

| File | What it is |
|---|---|
| `03_tte_first_event_test_steps.pptx` | **the PowerPoint to follow**: every click, and what you should see after it |
| `A_event.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_event.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `B_LL.mdl` | expected PML: what the graph must write, before the initial estimates |
| `B_LL.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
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

**Open `03_tte_first_event_test_steps.pptx` and follow it slide by slide.** Each step says where to click and what you should see.
The short version is below.

1. Start the app (`PK_workflow_app.R`) and create a new project for this case.
2. Do the steps of `steps.txt`:

```
03_tte_first_event  (data.csv = data_nonmem/sim_1cmt_oral_tte_emax_rsnlme.csv)

1. Library: PK - 1 compartment, oral.
2. Data: id = ID, time = TIME, Aa = AMT, ADDL = ADDL, II = II, CObs = CONC; Stratify by DOSE.
3. Responses > Time to event: column EVENT, drug factor Emax with baseline, time factor Constant, driver C, statement event() -> Add (h0 = crude event rate).
4. Variant B: statement LL().
5. Compare with A_event.mdl / B_LL.mdl; then Initial estimates: Kaplan-Meier per DOSE.
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_event.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
```

5. In the saved `.mmdl`, `##MAP`, `##COLDEF`, `##MODEL` and `##TABLES` must match the expected `.mmdl`.
   `##Author`, `##Description` and the extra `##ESTARGS` options (ODE solver, standard errors, fast optimization, sort) may differ.
6. Then the initial estimates, the fit and the VPC; compare with the results below.

The project folder is `Documents\PK_workflow\projects\<project name>` (names are cut to 15 characters).

## The dataset, the true model and the expected results

From the testing guide (`data_nonmem/TESTING_GUIDE_categorical_count_tte_joint.md`):

### 3. Time to event, first event only

| | |
|---|---|
| File | `sim_1cmt_oral_tte_emax_rsnlme.csv` |
| Design | 150 subjects, daily oral 0 / 10 / 30 / 100 / 300 mg for 28 days; CONC samples; follow-up 672 h; each subject stops at its first event (dropout) |
| Mapping | id = ID, time = TIME, Aa = AMT, ADDL = ADDL, II = II, CObs = CONC, time-to-event response = EVENT, stratify by DOSE |
| EVENT coding | 1 = event at that time, 0 = censored (end of follow-up or dropout without event) |
| True model | hazard = h0·(1 + Emax·C/(C + EC50)); no random effect on the hazard |
| True values | h0 = 0.001 /h, Emax = 3, EC50 = 2; censoring hazard 0.0002 /h; study end 672 h |
| Reference models | `tte_models/A_pk_tte_event.mmdl` (`event()`), `tte_models/A_pk_tte_LL.mmdl` (`LL()`) |
| Test | observed Kaplan-Meier vs predicted survival per DOSE; KM pre-fit; `event()` vs `LL()` (same -2LL); KM VPC in Initial estimates and after the fit |


True parameters (`true_parameters.csv`):

| parameter | value |
|---|---|
| Ka | 1.0000 |
| V | 20.0000 |
| Cl | 2.0000 |
| CV_V | 0.3000 |
| CV_Cl | 0.3000 |
| PK_prop_SD | 0.1000 |
| h0 | 0.0010 |
| Emax | 3.0000 |
| EC50 | 2.0000 |
| dropout_hazard | 0.0002 |
| study_end_h | 672.0000 |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-18.
