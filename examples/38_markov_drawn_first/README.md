# Case 38 · 'Kind of model' chosen first (Markov process); states Well / Ill / Drop drawn in the Compartments tab before any data; same model as 11b (-2LL 1679.509 both)

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A fit + simulation PML
- **Estimation method:** Naive-Pooled

## Files

| File | What it is |
|---|---|
| `A_fit.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_fit.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `A_fit_SIMULATION.pml` | expected PML of the simulation (button 'PML of the simulation') |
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
38_markov_drawn_first  (data.csv = data_nonmem/sim_markov_dropout_rsnlme.csv)

1. Library: Start empty.
2. Model builder, 'Kind of model' (top): Continuous-time Markov process.
3.   The Compartments tab shows the teal box 'Markov process: states and transitions' (the PK quick-add buttons are hidden);
4.   the Flows tab offers only 'Transition rate (k x P(from))' and 'Your own rate expression'.
5. Compartments tab > Markov process: Observed state = STATE, States = Well, Ill, Drop, Codes blank (= 0, 1, 2), Absorbing = Drop, Code at time 0 blank -> 'Create the Markov process'.
6.   You should see: 3 teal rounded states P(STATE = 0/1/2), Drop 'absorbing', 4 teal transitions (Well <-> Ill both ways, Well -> Drop, Ill -> Drop), the dashed frame 'Markov process STATE: ...'.
7. Try 'Kind of model' = Standard: refused (the model has a Markov process).
8. Data: data.csv -> Load; id = ID, time = TIME (STATE and STATENow = STATE mapped automatically).
9. Responses > Markov: column STATE (the states are already assigned) -> 'Add / update the Markov response': the initial rates come from the observed transitions.
10. Compare with A_fit.mdl / A_fit_SIMULATION.pml: same model as 11b, other state names (Well/Ill/Drop instead of S0/S1/S2).
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_fit.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
```

5. In the saved `.mmdl`, `##MAP`, `##COLDEF`, `##MODEL` and `##TABLES` must match the expected `.mmdl`.
   `##Author`, `##Description` and the extra `##ESTARGS` options (ODE solver, standard errors, fast optimization, sort) may differ.
6. Then the initial estimates, the fit and the VPC; compare with the results below.

The project folder is `Documents\PK_workflow\projects\<project name>` (names are cut to 15 characters).

## The dataset, the true model and the expected results

Not in the testing guide: `steps.txt` above and the files of this folder (`true_parameters.csv` when present) describe the case.

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-24.
