# Case 14 · graded event: time to event × severity given the event

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A
- **Estimation method:** Laplacian

## Files

| File | What it is |
|---|---|
| `14_tte_severity_test_steps.pptx` | **the PowerPoint to follow**: every click, and what you should see after it |
| `A_graded_event.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_graded_event.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `A_tte_severity.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_tte_severity.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `data.csv` | the dataset to load in the app (simulated, known true values) |
| `fit_builder_model_from_prefit.R` | R script used to prepare / check this case (not needed to test) |
| `fit_vs_truth.csv` | results of the check script (for reference) |
| `pictures` |  |
| `README.md` | this file |
| `replicates_all.csv` | results of the check script (for reference) |
| `replicates_bias.csv` | results of the check script (for reference) |
| `simulate_and_fit.R` | R script used to prepare / check this case (not needed to test) |
| `steps.txt` | what to click, in order (short form) |
| `steps_phoenix.txt` | the same model built in Phoenix |
| `WALKTHROUGH.docx` |  |
| `WALKTHROUGH.html` |  |
| `WALKTHROUGH.md` |  |

`slides_img/` holds the diagram of the model used in the PowerPoint.

## How to test

**Open `14_tte_severity_test_steps.pptx` and follow it slide by slide.** Each step says where to click and what you should see.
The short version is below.

1. Start the app (`PK_workflow_app.R`) and create a new project for this case.
2. Do the steps of `steps.txt`:

```
14_tte_severity  (data.csv = simulated by simulate_and_fit.R in this folder)

1. Start empty. Data: load data.csv of this folder (id = ID, time = TIME). Covariates: DRUG, continuous.
2. Responses > Time to event: column EVENT, drug factor exp(Beta*X), time factor Weibull, X = DRUG, statement event().
3. Tick 'Each event has a severity level': column SEV (levels 0/1/2 on the 981 event rows), drug effect Linear, severity changes with time, link frequency and severity -> Add.
4. Compare with A_graded_event.mdl (event() + multi(SEV, ...), block(na, nh0)); Run (Laplacian).
5. Truth (simulate_and_fit.R): see fit_vs_truth.csv; hand-written reference model A_tte_severity.mdl gives -2LL 7970.3 at the estimates.
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_graded_event.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
```

5. In the saved `.mmdl`, `##MAP`, `##COLDEF`, `##MODEL` and `##TABLES` must match the expected `.mmdl`.
   `##Author`, `##Description` and the extra `##ESTARGS` options (ODE solver, standard errors, fast optimization, sort) may differ.
6. Then the initial estimates, the fit and the VPC; compare with the results below.

The project folder is `Documents\PK_workflow\projects\<project name>` (names are cut to 15 characters).

## The dataset, the true model and the expected results

Not in the testing guide: `steps.txt` above and the files of this folder (`true_parameters.csv` when present) describe the case.

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-18.
