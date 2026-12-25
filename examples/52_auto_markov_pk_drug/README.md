# Case 52 · Automatic Markov: PK + NonResp / Resp / dropout, Emax of C on 0->1, eta, drug effect tested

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
| `WALKTHROUGH.docx` |  |
| `WALKTHROUGH.html` |  |
| `WALKTHROUGH.md` |  |

## How to test

No PowerPoint yet for this case: follow `steps.txt` (below).

1. Start the app (`PK_workflow_app.R`) and open the ready test project of this case (window "Which project?", search `test_` + the case number, "Open the selected project"); it holds a copy of this folder in `case_files`.
2. Do the steps of `steps.txt`:

```
52_auto_markov_pk_drug  (data.csv = data_nonmem/sim_markov_pk_drug_rsnlme.csv)

1. Library: PK - 1 compartment, oral; Responses tab: CObs error 'proportional'.
2. Data tab: data.csv -> Load. id = ID, time = TIME, Aa = AMT, CObs = CONC.
3. Model builder > tab Automatic > 'What do you want the app to do automatically?': A continuous-time Markov process. State column STATE; driven by C; drug effect 'Emax (increase)' on 0->1; test the drug effect; remove the very small rates; no strata; 'Subjects differ' ticked (Laplacian).
4. Run tab: Cores 4 (optional). Automatic tab: 'Run the Markov process automatically'.
5. Tab 3, step 1: 3 states, S2 absorbing (dropout: one-way flows into it); everybody starts in S0.
6. Step 2: TRANSITION_FIT/transition_fit.png (points = observed fraction of the subjects in each state at the next record, lines = predicted with the fitted rates). Step 3: auto_structural_models.csv.
7. When asked: VPC 'VPC', stratification as proposed, 100 replicates.
8. Expected: proportions 91 % -> 96 % of the cells within 2 SE; no rate removed (rates into the absorbing state are kept); drug effect needed (-2LL + 26.5, p = 2e-6). V 20.8, Ka 1.04, Cl 1.99; Resp->NonResp 0.161; dropout 0.0027 / 0.0017; NonResp->Resp baseline 0.030, Emax 11.6, EC50 11.0 (truth 20, 1, 2; 0.15; 0.004 / 0.002; 0.03, 5, 3: one dose level, Emax and EC50 trade off). VPC 93 % of the points inside.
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
Written by `testing_shiny/make_case_readme.R` on 2026-12-24.
