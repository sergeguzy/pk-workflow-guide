# Case 37 · joint PK + Markov, exposure effect the generic way: the rate kS0S1 replaced by your expression (Parameters tab); same model as 12

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A fit + simulation PML
- **Estimation method:** Laplacian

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
37_markov_replace_rate  (data.csv = data_nonmem/sim_markov_pk_drug_rsnlme.csv)

1. Library: PK - 1 compartment, oral. Data: id = ID, time = TIME, Aa = AMT, CObs = CONC.
2. Model builder, 'Kind of model' (top): Both (a standard model that drives a Markov process) - after opening the PK model.
3. Responses > Markov: column STATE; 'Create the state compartments' (S2 absorbing); 'Add / update the Markov response'. The transitions are plain first-order rates: deriv(S0 = - kS0S1 * S0 ...).
4. Parameters tab > box 'Replace a parameter by an expression': Parameter = kS0S1, expression = kS0S1_0 * (1 + EmaxS0S1 * C / (EC50S0S1 + C)) -> 'Replace by the expression'.
5.   You should see: arrow S0 -> S1 labelled 'kS0S1 = f(x)'; PML line 'kS0S1 = ... # replaces the structural parameter kS0S1'; deriv(S0 = - kS0S1 * S0 ...) UNCHANGED;
6.   kS0S1_0 (with the eta of kS0S1), EmaxS0S1, EC50S0S1 in the Parameters table. Set EmaxS0S1 = 1, EC50S0S1 = median CONC (2.2) -> Laplacian.
7. Compare with A_fit.mdl / A_fit_SIMULATION.pml. Same model as case 12 (Markov drug-effect option): same -2LL at the same values (check_result.csv).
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
Written by `testing_shiny/make_case_readme.R` on 2026-12-18.
