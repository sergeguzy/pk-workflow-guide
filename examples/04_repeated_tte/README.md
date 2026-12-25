# Case 04 · repeated time to event, your own time factor exp(-kt·t)

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A `event()`
- **Estimation method:** Laplacian

## Files

| File | What it is |
|---|---|
| `04_repeated_tte_test_steps.pptx` | **the PowerPoint to follow**: every click, and what you should see after it |
| `A_rtte_event.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_rtte_event.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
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

**Open `04_repeated_tte_test_steps.pptx` and follow it slide by slide.** Each step says where to click and what you should see.
The short version is below.

1. Start the app (`PK_workflow_app.R`) and create a new project for this case.
2. Do the steps of `steps.txt`:

```
04_repeated_tte  (data.csv = data_nonmem/sim_1cmt_oral_rtte_emax_rsnlme.csv)

1. As 03 with this data.csv; Responses > Time to event: time factor 'Your expression': exp(-kt * t) -> Add.
2. Compare with A_rtte_event.mdl; Initial estimates: KM per event number (drop-down event 1, 2, 3 ...), 'Simulate: Kaplan-Meier VPC'.
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_rtte_event.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
```

5. In the saved `.mmdl`, `##MAP`, `##COLDEF`, `##MODEL` and `##TABLES` must match the expected `.mmdl`.
   `##Author`, `##Description` and the extra `##ESTARGS` options (ODE solver, standard errors, fast optimization, sort) may differ.
6. Then the initial estimates, the fit and the VPC; compare with the results below.

The project folder is `Documents\PK_workflow\projects\<project name>` (names are cut to 15 characters).

## The dataset, the true model and the expected results

From the testing guide (`data_nonmem/TESTING_GUIDE_categorical_count_tte_joint.md`):

### 4. Repeated time to event (several events per subject)

| | |
|---|---|
| File | `sim_1cmt_oral_rtte_emax_rsnlme.csv` (generator: `make_sim_rtte_dataset.R`) |
| Design | as 3, but a subject can have several events (up to 8); follow-up 672 h; censoring hazard 0.0002 /h |
| Mapping | as 3 |
| EVENT coding | 1 at each event, 0 at the end of follow-up |
| True model | hazard = h0·exp(-kt·t)·(1 + Emax·C/(C + EC50)): the hazard decreases with time and increases with exposure |
| True values | h0 = 0.004 /h, kt = 0.003 /h, Emax = 3, EC50 = 2 |
| Events per number | event 1: 150 at risk / 129 had it; 2: 129 / 90; 3: 90 / 52; 4: 52 / 26; 5: 26 / 12; 6: 12 / 5; 7: 5 / 2; 8: 2 / 1 |
| Reference model | `tte_models/rtte_check/C_rtte_event.mmdl` |
| Builder settings | time factor "Your expression": `exp(-kt * t)` |
| Test | Kaplan-Meier per event number (drop-down: event 1, 2, 3 ...); "Simulate: Kaplan-Meier VPC" (precision 1 h, dropout box off); after the fit, the VPC writes one Kaplan-Meier plot per event number + the events-per-subject plot |

Try also the **dropout** box of the simulation: it stops each simulated subject at its first event. The fitted model is unchanged
(the dropout box affects the simulation copy only).


True parameters (`true_parameters.csv`):

| parameter | value |
|---|---|
| Ka | 1.0000 |
| V | 20.0000 |
| Cl | 2.0000 |
| CV_V | 0.3000 |
| CV_Cl | 0.3000 |
| PK_prop_SD | 0.1000 |
| h0 | 0.0040 |
| kt | 0.0030 |
| Emax | 3.0000 |
| EC50 | 2.0000 |
| dropout_hazard | 0.0002 |
| study_end_h | 672.0000 |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-24.
