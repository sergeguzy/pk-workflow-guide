# Case 73 · Bioequivalence by modelling + simulation (tab 9): power of a 2x2 crossover simulated from a population model (NCA + TOST), NCA vs population model with sparse sampling, model-based power (Fisher information), BE test of the study data (AUC 90.6 %, CI 81.7-100.4 %), assurance

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A
- **Estimation method:** simulation (R)

## Files

| File | What it is |
|---|---|
| `A_be_formulation.mdl` | PML of the optional fit: 1 compartment oral with the formulation effect (FORMN) on F and KA (run fit_be_formulation.R) |
| `A_be_test.csv` | expected BE test of data.csv (tab 9, BE test of data): ratio, 90 % CI, within-subject CV per metric |
| `A_model_based_be.csv` | expected model-based BE from the fit of fit_be_formulation.R (tab 9, Model-based BE (fit)): AUC and Cmax ratios, 90 % CI |
| `A_power.csv` | expected power by number of subjects (tab 9): NCA rich / sparse, population model sparse, assurance |
| `data.csv` | the dataset to load in the app (simulated, known true values) |
| `fit_be_formulation.R` | R script of the optional fit (RsNLME, about 1 min): writes theta.csv / thetaCovariance.csv for 'Model-based BE (fit)' |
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
Case 73 - BIOEQUIVALENCE by modelling + simulation (tab 9): power of a 2x2 crossover from a population model, model-based power with sparse sampling, the BE test of the study data, assurance
Data: 24 subjects, 2x2 crossover (TR / RT), 100 mg per period, wash-out 7 days, pre-dose + 13 samples per period (true model: true_parameters.csv).
1. Tab 9 Bioequivalence. "1 Model": 1 compartment oral, CL 5, V 50, KA 1.2; CV 30 / 20 / 40 %; additive 0.01, proportional 10 % (the defaults; with a fit of the project: choose it, "Read the fit").
2. "2 Test vs reference": F ratio 93 %, KA ratio 130 %; within-subject CV: CL 15 %, KA 30 %, F 12 %.
3. Model tab: reference (blue) and test (orange) profiles; true ratios AUC 93.0 %, Cmax 96.6 %.
4. "3 Study": 2x2 crossover, dose 100, rich times 0.25 ... 48 h, sparse times 1, 4, 24 h, subjects 12, 18, 24, 36, 48, limits 80-125 %, alpha 0.05, LLOQ 0.01.
5. "4 Simulation": 500 studies, seed 2024, "Also NCA with the sparse times" ticked -> "Simulate the BE studies" (about 10 s).
6. Expected (A_power.csv): power of AUC and Cmax together (NCA, rich) 53 / 71 / 86 / 95 / 98 % for 12 / 18 / 24 / 36 / 48 subjects; NCA with the sparse times 47 / 70 / 79 / 94 / 98 %; population model on the sparse times (dashed): AUC 76 / 89 / 95 / 99 / 100 %.
7. Model-based power tab: SE of the log AUC ratio 0.0454 with 24 subjects (expected 90 % CI x/ 1.077), power 95 %; precision of every parameter.
8. BE test of data: path of data.csv -> columns ID, TAD, DV, FORM (R / T), PERIOD, SEQ found -> "Run the BE test".
9. Expected (A_be_test.csv): AUClast 90.57 % (81.70 - 100.40 %), AUCinf 90.85 % (81.31 - 101.51 %), Cmax 92.93 % (87.09 - 99.15 %): bioequivalent. Within-subject CV AUC 21.0 %, Cmax 13.1 %. Next study: 38 subjects for 80 % power with the observed ratio, 22 with ratio 95 %.
10. Assurance: "2 Test vs reference" -> uncertainty of the F ratio 0.05 -> simulate again: both 49 / 67 / 76 / 88 / 91 % (lower than the power: the ratio itself is uncertain).
11. Optional (needs a fit, about 1 min): fit_be_formulation.R fits data.csv with A_be_formulation.mdl (1 cmt oral, FORMN on F = exp(dFdFORMN) and on KA = exp(dKadFORMN), BLQ records left out; set OUT = a run folder of the project). Expected: F ratio 90.5 % (KA ratio 141 %, true 93 / 130 %).
12. "Model-based BE (fit)": choose the fit (or type its folder) -> CL = tvCl, V = tvV, KA = tvKa, effect on F = dFdFORMN, on KA = dKadFORMN (found automatically), log ratio -> "Compute the model-based ratios".
13. Expected (A_model_based_be.csv): AUC 90.53 % (83.37 - 97.83 %), Cmax 94.46 % (87.86 - 101.36 %): bioequivalent, close to the NCA result of step 9. "Use these ratios" -> F ratio 90.5 %, uncertainty 0.0492 in "2 Test vs reference" (simulate again for the assurance).
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_be_formulation.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
```

5. In the saved `.mmdl`, `##MAP`, `##COLDEF`, `##MODEL` and `##TABLES` must match the expected `.mmdl`.
   `##Author`, `##Description` and the extra `##ESTARGS` options (ODE solver, standard errors, fast optimization, sort) may differ.
6. Then the initial estimates, the fit and the VPC; compare with the results below.

The project folder is `Documents\PK_workflow\projects\<project name>` (names are cut to 15 characters).

## The dataset, the true model and the expected results

Not in the testing guide: `steps.txt` above and the files of this folder (`true_parameters.csv` when present) describe the case.

True parameters (`true_parameters.csv`):

| Parameter | Value | Note |
|---|---|---|
| CL | 5.00 | L/h |
| V | 50.00 | L |
| KA | 1.20 | 1/h |
| IIV CV CL | 0.30 |  |
| IIV CV V | 0.20 |  |
| IIV CV KA | 0.40 |  |
| IOV CV CL | 0.15 | within subject (between periods) |
| IOV CV KA | 0.30 |  |
| IOV CV F | 0.12 |  |
| F ratio T/R | 0.93 | AUC ratio |
| KA ratio T/R | 1.30 | faster absorption |
| proportional SD | 0.10 |  |
| additive SD | 0.01 | mg/L |
| LLOQ | 0.01 | mg/L |
| dose | 100.00 | mg per period |
| design | NA | 2x2 crossover TR/RT, 24 subjects, wash-out 7 days |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-19.
