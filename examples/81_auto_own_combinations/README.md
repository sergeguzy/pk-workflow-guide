# Case 81 · Automatic PK search over your own combinations: transit absorption x saturable elimination

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A_expected
- **Estimation method:** FOCE-ELS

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

1. Start the app (`PK_workflow_app.R`) and create a new project for this case.
2. Do the steps of `steps.txt`:

```
81_auto_own_combinations  (data.csv = data_nonmem/sim_auto_own_transit_mm_rsnlme.csv)

1. Guided tab: describe each model by answering the questions, and 'Add to my list of models' after each one: (1) no absorption delay + saturable (Michaelis-Menten) elimination; (2) 2 transit compartments + linear elimination; (3) 2 transit compartments + saturable elimination.
2. Build and show the diagram (the last model): it comes into the builder.
3. Data tab: data.csv -> Load. id = ID, time = TIME, AtR1_1 = AMT, CObs = CONC.
4. Automatic tab: 'The PK model', 'Let the app find the best PK model'; 'Test only my list'; covariates WT, AGE, SEX.
5. Cores 4 (optional). 'Run everything automatically'.
6. When asked: the app first shows the starting values of the quick NCA (Cl falls from 3.4 to 0.75 when the dose goes from 50 to 450: a saturable elimination): 'Use these values and run'. About 3 min.
7. Tab 3, expected: the third model wins by far (-2LL 2651 without transit, 1138 with a linear elimination, -86 with both). Covariates: WT on V kept (-2LL -41); SEX looks significant alone (men are heavier) but not once WT is in; AGE rejected. Final: V 20.5, Ktr 1.46, Ka 0.56, Vmax 9.99, Km 1.98, WT on V 0.96, proportional error 0.099 (truth 20, 1.5, 0.6, 10, 2, 1, 0.1).
8. When asked: the proposed answers (GOF and VPC by DOSE, both axes, 200 replicates). Expected VPC: the observed percentiles inside the bands, except at DOSE 50 after 24 h: the data have no value below the limit of quantification (0.02 mg/L), so only the highest late values are left (12 of 30 subjects at 30 h, 3 at 36 h).
9. Compare FINAL_MODEL with A_expected.mdl (the true model at the true values).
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
| V | 20.00 |
| Ktr | 1.50 |
| Ka | 0.60 |
| Vmax | 10.00 |
| Km | 2.00 |
| WT_on_V | 1.00 |
| omega2_V | 0.04 |
| omega2_Ktr | 0.05 |
| omega2_Ka | 0.05 |
| prop_SD | 0.10 |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-24.
