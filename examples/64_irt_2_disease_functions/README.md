# Case 64 · IRT with 2 disease progressions (Parkinson-like): motor items M1-M3 on D1, non-motor items N1-N3 on D2; number of functions + item mapping; subscore VPCs

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A
- **Estimation method:** Laplacian

## Files

| File | What it is |
|---|---|
| `A_irt_2d.mdl` | expected PML: what the graph must write, before the initial estimates |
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
64_irt_2_disease_functions  (data.csv = data_nonmem/sim_irt_2d_rsnlme.csv)

1. Library: Start empty. Data: id = ID, time = TIME.
2. Responses > IRT: the items M1, M2, M3, N1, N2, N3 (MOTOR and NONMOTOR are recognised as sums, not items).
3. "How many disease-progression functions?" = 2. D1: Linear, no drug effect. D2: Linear, no drug effect.
4. Map each item: M1, M2, M3 -> D1; N1, N2, N3 -> D2 (the proposed mapping) -> 'Build / rebuild the IRT model'.
5. Compare with A_irt_2d.mdl (D1 = D1int + D1slope * t, D2 = D2int + D2slope * t, 6 multi(), D1int / D1slope / D2int / D2slope frozen, 4 etas).
6. Then Parameters tab 'B. Fit the logits' (item by item, each on its own D), write the values, Run (Laplacian); step 3 VPC per item, total score and one subscore per D.
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_irt_2d.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
```

5. In the saved `.mmdl`, `##MAP`, `##COLDEF`, `##MODEL` and `##TABLES` must match the expected `.mmdl`.
   `##Author`, `##Description` and the extra `##ESTARGS` options (ODE solver, standard errors, fast optimization, sort) may differ.
6. Then the initial estimates, the fit and the VPC; compare with the results below.

The project folder is `Documents\PK_workflow\projects\<project name>` (names are cut to 15 characters).

## The dataset, the true model and the expected results

From the testing guide (`data_nonmem/TESTING_GUIDE_categorical_count_tte_joint.md`):

### 64. IRT with several disease progressions (e.g. Parkinson: motor and non-motor items)

The same IRT algorithm, but the items follow **two or more disease progressions** D1, D2 ... (up to 6): in Parkinson the motor items may get worse at one pace and the non-motor items at another. Each D<sub>k</sub> has its own form, its own drug effect and its own between-patient variability; each item is driven by ONE of them.

| | |
|---|---|
| Builder | Responses > **IRT**. After the dataset: the **item columns** (read from the data; a column equal to the sum of other columns, such as MOTOR = M1 + M2 + M3, is recognised as a total and not proposed), then **"How many disease-progression functions?"**. 1 = one D for all the items, no mapping. 2 or more: the form and drug effect of D1 (the controls above), of D2 ... (one block each), then **"Map each item to its disease progression"** (one choice per item; proposed: the items in order, split into equal groups) |
| Checks | every function needs at least one item (else an error says which D has none); the number of functions or the mapping changes only with "Build / rebuild"; "Change only the disease progression" changes the form of every D and keeps the items and their values |
| Parameters | per function the same rules with its own prefix: D1int = 0 and D1slope = 0.1 frozen (location and unit of D1), D2int / D2slope the same, D2T50, D2EC50 ...; additive eta on D<sub>k</sub>int, log-normal on D<sub>k</sub>slope (omega^2 0.3); the etas of different functions are independent (diagonal) |
| PML | one line per function (`D1 = D1int + D1slope * t`, `D2 = ...`), each `multi()` uses the D of its item |
| Initial estimates | Parameters tab, **B. Fit the logits**: item by item, each item against its own D |
| VPC (step 3) | per item; **total score** (all the items); and with several functions one **subscore VPC per function** (`VPC_subscore_D1.png`, `vpc_subscore_D1_stats.csv` ...) |

Simulated data `sim_irt_2d_rsnlme.csv` (generator `make_sim_irt_2d.R`): 250 subjects, visits every 2 months 0-24, no drug. D1 (motor) = D1int + D1slope*t with omega^2 0.25 / 0.30; D2 (non-motor) the same form with omega^2 0.40 / 0.15, independent. Items on D1: M1 0-4, M2 0-4, M3 0-2; on D2: N1 0-3, N2 0-2, N3 0/1. Columns MOTOR, NONMOTOR and TOTAL are the sums (not items).

| Parameter | truth | continuous step (each item on its D, D frozen) |
|---|---|---|
| M1 a, b, shifts | -2, 1.5, 0.6 0.5 0.8 | -1.59, 1.26, 0.45 0.38 0.67 |
| M2 a, b, shifts | -1.5, 2.0, 0.8 0.7 0.6 | -1.03, 1.37, 0.60 0.52 0.45 |
| M3 a, b, shift | -0.5, 1.2, 1.0 | -0.28, 0.94, 0.80 |
| N1 a, b, shifts | -1, 1.8, 0.7 0.9 | -0.80, 1.27, 0.51 0.66 |
| N2 a, b, shift | -0.8, 2.5, 1.2 | -0.51, 1.40, 0.79 |
| N3 a, b | 0.3, 1.0 | 0.24, 0.83 |
| omega^2 D1int, D1slope, D2int, D2slope | 0.25, 0.30, 0.40, 0.15 | |

As in case 13 the continuous step flattens b (population-averaged logits); the IRT fit (Laplacian) recovers it.

---


True parameters (`true_parameters.csv`):

| parameter | true | disease_function |
|---|---|---|
| omega2_D1int | 0.25 |  |
| omega2_D1slope | 0.30 |  |
| omega2_D2int | 0.40 |  |
| omega2_D2slope | 0.15 |  |
| a_M1 | -2.00 | D1 |
| b_M1 | 1.50 | D1 |
| d_M1 | 0.60 | D1 |
| e_M1 | 0.50 | D1 |
| f_M1 | 0.80 | D1 |
| a_M2 | -1.50 | D1 |
| b_M2 | 2.00 | D1 |
| d_M2 | 0.80 | D1 |
| e_M2 | 0.70 | D1 |
| f_M2 | 0.60 | D1 |
| a_M3 | -0.50 | D1 |
| b_M3 | 1.20 | D1 |
| d_M3 | 1.00 | D1 |
| a_N1 | -1.00 | D2 |
| b_N1 | 1.80 | D2 |
| d_N1 | 0.70 | D2 |
| e_N1 | 0.90 | D2 |
| a_N2 | -0.80 | D2 |
| b_N2 | 2.50 | D2 |
| d_N2 | 1.20 | D2 |
| a_N3 | 0.30 | D2 |
| b_N3 | 1.00 | D2 |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-17.
