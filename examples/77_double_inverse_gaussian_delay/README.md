# Case 77 · the same with an INVERSE GAUSSIAN delay (delayInfCpt takes the shape itself: the model writes Dn = Ntr + 1, so both families use the same Ntr); gamma and inverse Gaussian are not nested - the AIC decides; same truth as case 76

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A_double_inverse_gaussian_delay
- **Estimation method:** FOCE-ELS

## Files

| File | What it is |
|---|---|
| `A_double_inverse_gaussian_delay.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_double_inverse_gaussian_delay.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `data.csv` | the dataset to load in the app (simulated, known true values) |
| `data_nonmem.csv` | the same data in NONMEM format |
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
77_double_inverse_gaussian_delay  (data.csv = data_nonmem/sim_1cmt_oral_double_ig_delay_rsnlme.csv)

1. Data: 72 subjects, ONE oral dose (100, 300 or 1000 mg, one dose column A1), 22 concentrations to 48 h. One route only: no IV dose.
2. Why: the drug does not arrive in the blood at a single rate. Each molecule needs its own time to get there, and that time
3. is drawn from a INVERSE GAUSSIAN distribution (the arrival time of a diffusion with drift: the classical absorption-time distribution): a MEAN delay time MDT and a shape n = Ntr + 1 that says how wide the spread is (CV = 1 / sqrt(n)).
4. Two parallel pathways share the SAME dose (fraction F1 fast, 1 - F1 slow), so the curve has a fast peak and a long tail.
5. New project. Model builder (tab 4) > Library: PK model 'PK - oral, double inverse Gaussian delay absorption (same dose, 2 pathways)', PD 'No PD (PK only)' -> 'Build the PK/PD model'.
6. The diagram: no depot compartment. The dose arrives IN the central compartment after the delay, drawn as a teal density
7. on the dose arrow; the central compartment is written in 2 pieces (A1, AcD2), one per pathway, and C = (A1 + AcD2) / V.
8. Both dose points read the SAME column (the PML has dosecol AcD2 = A1): one dose, two pathways.
9. Data: data.csv -> Load; A1 = A1 (AcD2 is filled in by itself with A1), CObs = CObs; stratify by DOSE.
10. Compare the PML with A_double_inverse_gaussian_delay.mdl (identical before the initial estimates).
11. The PML: Dn1 = Ntr1 + 1 and delayInfCpt(A1, MDT1, Dn1, out = - Cl * C, dist = InverseGaussian) - for the inverse Gaussian the third
12. argument is the shape ITSELF, so the model writes Dn = Ntr + 1 and both families use the same Ntr (same CV = 1 / sqrt(Ntr + 1)).
13. 3 Initial estimates: 'A. Pre-fit the PK', Write these values.
14. Run tab: FOCE-ELS -> Run; step 3: standard errors Yes, VPC Yes (stratify as proposed). Compare the estimates with true_parameters.csv.
15. Truth: CL 10, V 50, F1 0.6 (logitF1 0.405), pathway 1 MDT1 1 h with Ntr1 1 (n = 2, CV 71 %), pathway 2 MDT2 10 h with Ntr2 3 (n = 4, CV 50 %).
16. Compare with case 76 (the same truth with a gamma delay): the two distributions are NOT nested, so the AIC decides between them.
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_double_inverse_gaussian_delay.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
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
| CL | 10.0000000 |
| V | 50.0000000 |
| MDT1 | 1.0000000 |
| Ntr1 | 1.0000000 |
| MDT2 | 10.0000000 |
| Ntr2 | 3.0000000 |
| logitF1 | 0.4054651 |
| F1 | 0.6000000 |
| n1 | 2.0000000 |
| CV_delay1_pct | 70.7106781 |
| n2 | 4.0000000 |
| CV_delay2_pct | 50.0000000 |
| CV_CL | 0.2500000 |
| CV_V | 0.2000000 |
| CV_MDT1 | 0.3000000 |
| CV_MDT2 | 0.3000000 |
| prop_SD | 0.1000000 |
| add_SD | 0.0050000 |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-24.
