# Case 53 · Automatic Markov: no PK, DOSE drives 0->1 (Emax), 5 dose groups, dropout, strata DOSE

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A_expected
- **Estimation method:** Laplacian

## Files

| File | What it is |
|---|---|
| `A_expected.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_expected.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `A_expected_SIMULATION.pml` | expected PML of the simulation (button 'PML of the simulation') |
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
53_auto_markov_dose  (data.csv = data_nonmem/sim_auto_mkv_dose_rsnlme.csv)

1. Start empty (no PK model).
2. Data tab: data.csv -> Load. id = ID, time = TIME.
3. Model builder > tab Automatic > 'What do you want the app to do automatically?': A continuous-time Markov process. State column STATE; driven by a column of the dataset: DOSE; drug effect 'Emax (increase)' on 0->1; test the drug effect; remove the very small rates; strata DOSE; 'Subjects differ' ticked (Laplacian).
4. Run tab: Cores 4 (optional). Automatic tab: 'Run the Markov process automatically'.
5. Tab 3, step 1: 3 states, S2 absorbing (dropout); everybody starts in S0; proportions per DOSE.
6. Step 2: TRANSITION_FIT/transition_fit.png (points = observed fraction of the subjects in each state at the next record, lines = predicted with the fitted rates). Step 3: auto_structural_models.csv.
7. When asked: VPC 'VPC', stratification as proposed, 100 replicates.
8. Expected: drug effect needed (-2LL + 22.5 without it, p = 1e-5); no very small rate. Estimates: baseline 0->1 0.053, Emax 2.35, ED50 6.8; 1->0 0.088; dropout 0.015 / 0.0045 (truth 0.05, 4, 50; 0.10; 0.02 / 0.005). Emax and ED50 trade off (the doses sit on the plateau): the plateau rate 0.053 x 3.35 = 0.18 is right. VPC 97 % of the points inside.
9. Compare FINAL_MODEL with A_expected.mdl (true model and values) and auto_transition_vs_markov.csv (proportion fit vs NLME estimates).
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
| k01 | 5e-02 |
| Emax | 4e+00 |
| ED50 | 5e+01 |
| k10 | 1e-01 |
| k02 | 2e-02 |
| k12 | 5e-03 |
| omega_k01 | 3e-01 |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-23.
