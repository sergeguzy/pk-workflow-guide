# Case 54 · Automatic time to event: no PK, DOSE lowers a Weibull hazard (Imax), Kaplan-Meier search, time factor and drug effect tested

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A_expected
- **Estimation method:** Naive-Pooled

## Files

| File | What it is |
|---|---|
| `A_expected.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_expected.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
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
54_auto_tte_dose_weibull  (data.csv = data_nonmem/sim_auto_tte_dose_weib_rsnlme.csv)

1. Start empty (no PK model).
2. Data tab: data.csv -> Load. id = ID, time = TIME.
3. Model builder > tab Automatic > 'What do you want the app to do automatically?': Time to event. Event column EVENT; drives the hazard: a column of the dataset, DOSE; drug effect 'Inhibition'; test the drug effect; time factor 'Weibull'; test the time factor; strata DOSE; random effect 'Let the app decide' (one event per subject -> none, Naive-Pooled).
4. Run tab: Cores 4 (optional). Automatic tab: 'Run the time to event automatically'.
5. Tab 3, step 1: 250 subjects, 241 events (one per subject), median follow-up 33.5 days, crude rate 0.023 / day; hazard h0 * gam * t^(gam - 1) * (1 - Imax * DOSE / (DOSE + IC50)).
6. Step 2: KM_FIT/km_fit.png (black = observed Kaplan-Meier, red = predicted survival with the searched values) and the line GOOD REGION FOUND / NO GOOD REGION FOUND. Step 3: auto_structural_models.csv.
7. When asked: VPC 'VPC', stratification as proposed, 100 replicates.
8. Expected: search: distance to the Kaplan-Meier 0.101 -> 0.063, GOOD REGION (h0 0.0054, gam 1.52, Imax 0.78, IC50 30). Weibull needed (constant hazard: -2LL + 60.7, p = 7e-15); drug effect needed (-2LL + 30.8, p = 2e-7). Estimates h0 0.0048, gam 1.55, Imax 0.77, IC50 33 (truth 0.005, 1.5, 0.7, 50). Kaplan-Meier VPC: 91 % of the times inside.
9. Compare FINAL_MODEL with A_expected.mdl (true model and values) and auto_km_search_vs_nlme.csv (Kaplan-Meier search vs NLME estimates).
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_expected.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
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
| h0 | 0.005 |
| gam | 1.500 |
| Imax | 0.700 |
| IC50 | 50.000 |
| dropout | 0.001 |
| follow_up | 180.000 |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-24.
