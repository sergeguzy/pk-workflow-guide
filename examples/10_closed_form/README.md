# Case 10 · cfMicro instead of deriv()

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A 1 compartment (`data.csv`), B 2 compartments (`data_2cmt.csv`)
- **Estimation method:** FOCE-ELS

## Files

| File | What it is |
|---|---|
| `10_closed_form_test_steps.pptx` | **the PowerPoint to follow**: every click, and what you should see after it |
| `A_1cmt_cfMicro.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_1cmt_cfMicro.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `B_2cmt_cfMicro.mdl` | expected PML: what the graph must write, before the initial estimates |
| `B_2cmt_cfMicro.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `data.csv` | the dataset to load in the app (simulated, known true values) |
| `data_2cmt.csv` | the dataset of variant B |
| `pictures` |  |
| `README.md` | this file |
| `steps.txt` | what to click, in order (short form) |
| `true_parameters.csv` | the true parameter values of the simulation |
| `WALKTHROUGH.docx` |  |
| `WALKTHROUGH.html` |  |
| `WALKTHROUGH.md` |  |

`slides_img/` holds the diagram of the model used in the PowerPoint.

## How to test

**Open `10_closed_form_test_steps.pptx` and follow it slide by slide.** Each step says where to click and what you should see.
The short version is below.

1. Start the app (`PK_workflow_app.R`) and create a new project for this case.
2. Do the steps of `steps.txt`:

```
10_closed_form  (data.csv = data_nonmem/sim_1cmt_oral_power_bql_rsnlme.csv)

1. A: Library PK - 1 compartment, oral; data.csv; CObs = CONC_TRUE; Run tab: tick 'Closed form (cfMicro)'.
2. B: Library PK - 2 compartments, oral; data_2cmt.csv (Aa = Aa, CObs = CObs); tick 'Closed form'.
3. Compare with A_1cmt_cfMicro.mdl / B_2cmt_cfMicro.mdl; untick to get deriv() back (same fit).
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_1cmt_cfMicro.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
```

5. In the saved `.mmdl`, `##MAP`, `##COLDEF`, `##MODEL` and `##TABLES` must match the expected `.mmdl`.
   `##Author`, `##Description` and the extra `##ESTARGS` options (ODE solver, standard errors, fast optimization, sort) may differ.
6. Then the initial estimates, the fit and the VPC; compare with the results below.

The project folder is `Documents\PK_workflow\projects\<project name>` (names are cut to 15 characters).

## The dataset, the true model and the expected results

From the testing guide (`data_nonmem/TESTING_GUIDE_categorical_count_tte_joint.md`):

### 10. Closed form (cfMicro)

| | |
|---|---|
| Files | `sim_1cmt_oral_power_bql_rsnlme.csv` (CObs = CONC_TRUE) for 1 compartment; `sim_2cmt_cov_rsnlme.csv` (Aa = Aa, CObs = CObs; truth Ka 1, V 30, CL 4, V2 50, Q 6) for 2 compartments |
| Builder | Library: a 1-, 2- or 3-compartment model; Run tab: tick "Closed form (cfMicro)". The line under it says whether the model qualifies and shows the statement, or why not |
| Qualifies | one central compartment with a volume and ONE elimination (clearance or rate), up to 2 peripheral compartments (distribution flows), at most one depot (first-order absorption); lag time, bioavailability, IV bolus / infusion are fine; other compartments (effect compartment, PD, hazards) stay deriv() |
| Not possible (and why, shown in the app) | Michaelis-Menten or parallel elimination; a flow out of the PK part (e.g. into urine or a metabolite); a peripheral compartment used in a response or expression; an initial amount; a transit statement or action code on the PK compartments |
| PML written | `cfMicro(A1, Cl / V, first = (Aa = Ka))`; 2 compartments: `cfMicro(A1, Cl / V, Cl2 / V, Cl2 / V2, first = (Aa = Ka))`; the peripheral concentration line (C2 = A2 / V2) is left out |
| Live curve | still drawn from the differential equations (the same model), so the sliders stay fast |

Engine check (`closedform_check/closedform_check.R`, FOCE-ELS):

| Model | -2LL deriv | -2LL cfMicro | estimates |
|---|---|---|---|
| 1 cmt oral, initial values (0 iterations) | 4842.775 | 4842.775 | |
| 2 cmt oral, initial values | 6422.865 | 6422.865 | |
| 3 cmt oral, initial values | 4553.758 | 4553.758 | |
| 1 cmt oral, full fit | -1254.628 | -1254.628 | the same (V 24.93, Cl 2.235, Ka 1.124) |
| 2 cmt oral, full fit | -1029.629 (25 s) | -1029.629 (18 s) | the same (V 32.2, V2 52.2, Cl 3.50, Cl2 6.01, Ka 1.03) |


True parameters (`true_parameters.csv`):

| parameter | value |
|---|---|
| Ka | 1.00 |
| V | 20.00 |
| Cl | 2.00 |
| CV_V | 0.30 |
| CV_Cl | 0.30 |
| sigma | 0.15 |
| power | 0.70 |
| LLOQ | 0.05 |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-17.
