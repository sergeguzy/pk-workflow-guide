# Case 51 · Automatic Markov: 4 grades, no drug, the 5 non-existent transitions removed by LRT

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A_expected
- **Estimation method:** Naive-Pooled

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
| `WALKTHROUGH.docx` |  |
| `WALKTHROUGH.html` |  |
| `WALKTHROUGH.md` |  |

## How to test

No PowerPoint yet for this case: follow `steps.txt` (below).

1. Start the app (`PK_workflow_app.R`) and open the ready test project of this case (window "Which project?", search `test_` + the case number, "Open the selected project"); it holds a copy of this folder in `case_files`.
2. Do the steps of `steps.txt`:

```
51_auto_markov_4states  (data.csv = data_nonmem/sim_markov_4state_rsnlme.csv)

1. Start empty (no PK model).
2. Data tab: data.csv -> Load. id = ID, time = TIME.
3. Model builder > tab Automatic > 'What do you want the app to do automatically?': A continuous-time Markov process. State column STATE; drives the transitions: Nothing; remove the very small rates ticked; no strata; untick 'Subjects differ' (Naive-Pooled).
4. Run tab: Cores 4 (optional). Automatic tab: 'Run the Markov process automatically'.
5. Tab 3, step 1: 4 states S0 - S3, 12 transitions, none absorbing; start = the first observed state (the subjects start in different states).
6. Step 2: TRANSITION_FIT/transition_fit.png (points = observed fraction of the subjects in each state at the next record, lines = predicted with the fitted rates). Step 3: auto_structural_models.csv.
7. When asked: VPC 'VPC', stratification as proposed, 100 replicates.
8. Expected: proportions fitted 97 % -> 96 % of the cells within 2 SE; rates 0->3, 1->3, 2->0, 3->0, 3->1 very small and removed (-2LL + 1.9, p = 0.86). Rates 0->1 0.195, 1->0 0.288, 1->2 0.138, 2->1 0.246, 2->3 0.084, 3->2 0.190, 0->2 0.032 (truth 0.20, 0.30, 0.15, 0.25, 0.10, 0.20, 0.03).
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

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-18.
