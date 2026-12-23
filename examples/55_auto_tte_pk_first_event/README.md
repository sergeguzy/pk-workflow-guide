# Case 55 · Automatic time to event: PK (average PK: quick NCA + pre-fit) + first event, Emax of C, KM search, KM VPC

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A_expected
- **Estimation method:** Laplacian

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
55_auto_tte_pk_first_event  (data.csv = data_nonmem/sim_1cmt_oral_tte_emax_rsnlme.csv)

1. Library: PK - 1 compartment, oral; Responses tab: CObs error 'proportional'.
2. Data tab: data.csv -> Load. id = ID, time = TIME, Aa = AMT, ADDL = ADDL, II = II, CObs = CONC.
3. Model builder > tab Automatic > 'What do you want the app to do automatically?': Time to event. Event column EVENT; driven by C; drug effect 'Emax with baseline'; test the drug effect; time factor 'Constant hazard'; strata DOSE; random effect 'Let the app decide'.
4. Run tab: Cores 4 (optional). Automatic tab: 'Run the time to event automatically'.
5. Tab 3, step 1: 150 subjects, one event at most; AVERAGE PK: quick NCA by DOSE -> Cl 1.92, V 20.7, Ka 1.48, then the PK pre-fit V 18.9, Ka 0.98, Cl 2.07 (fixed for the search).
6. Step 2: KM_FIT/km_fit.png (black = observed Kaplan-Meier, red = predicted survival with the searched values) and the line GOOD REGION FOUND / NO GOOD REGION FOUND. Step 3: auto_structural_models.csv.
7. When asked: VPC 'VPC', stratification as proposed, 100 replicates.
8. Expected: search 0.085 -> 0.052, GOOD REGION (h0 0.0011, Emax 1.68, EC50 0.45). Drug effect needed (-2LL + 17.0, p = 2e-4). Estimates V 19.3, Ka 1.01, Cl 1.94, h0 0.00108, Emax 1.82, EC50 0.46 (truth 20, 1, 2, 0.001, 3, 2: 103 events only, Emax and EC50 poorly defined, RSE 50 % / 120 %). Kaplan-Meier VPC: 99 % inside.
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
Written by `testing_shiny/make_case_readme.R` on 2026-12-23.
