# Case 66 · Population mixture (tab 8, EM algorithm in R, like NONMEM $MIX): two sub-populations of clearance (70 % CL 5, 30 % CL 1.5); one vs two populations, probability of each sub-population per subject; VPC of both fits (RsNLME simulation)

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A
- **Estimation method:** EM (R)

## Files

| File | What it is |
|---|---|
| `A_mixture_parameters.csv` | expected parameter table of the mixture fit (estimate, SE, RSE%) |
| `A_mixture_report.txt` | expected report of the mixture fit: one vs two populations (-2LL, AIC, BIC), assignments |
| `A_mixture_run.R` | expected script written by tab 8 (the same mixture fit, re-run in RStudio with Source) |
| `A_mixture_vpc.png` | expected VPC (VPC tab): mixture vs one population, observed percentiles inside the simulated 95 % intervals |
| `data.csv` | the dataset to load in the app (simulated, known true values) |
| `pictures` |  |
| `README.md` | this file |
| `Rplots.pdf` |  |
| `steps.txt` | what to click, in order (short form) |
| `true_parameters.csv` | the true parameter values of the simulation |
| `true_subpopulation.csv` | the TRUE sub-population of each subject (to compare with the probabilities of the fit) |
| `WALKTHROUGH.docx` |  |
| `WALKTHROUGH.html` |  |
| `WALKTHROUGH.md` |  |

## How to test

No PowerPoint yet for this case: follow `steps.txt` (below).

1. Start the app (`PK_workflow_app.R`) and open the ready test project of this case (window "Which project?", search `test_` + the case number, "Open the selected project"); it holds a copy of this folder in `case_files`.
2. Do the steps of `steps.txt`:

```
Case 66 - population MIXTURE: two sub-populations of clearance (like NONMEM $MIX), fitted in R by the EM algorithm (tab 8)
Data: 150 subjects, 100 mg orally at 0, 24 and 48 h. 70 % fast (CL 5 L/h), 30 % slow (CL 1.5 L/h); V 30 L, KA 1.2 /h.
1. Tab 8 Mixture: type the path of data.csv of this folder.
2. The columns are found: ID, TIME, AMT (dose), DV (concentration), MDV.
3. Data tab: two bundles of curves on the log scale (slow ones stay high) = two clearances.
4. Model: 1 compartment, first-order absorption. Parameter that differs between the sub-populations: CL. Sub-populations: 2.
5. The starting values come from the data (NCA): keep them. Keep "Also fit ONE population".
6. Click "Fit the mixture" (about 5 minutes; the Progress tab shows the iterations).
7. Results: p = 0.70 / 0.30, CL 5.1 / 1.56, omega^2 CL 0.086; -2LL drops by about 50 for 2 more parameters (AIC and BIC lower): the mixture is needed.
8. Subjects tab: probability of each sub-population per subject. Compare with true_subpopulation.csv (about 142 of 150 right; the others are in between).
9. Plots tab: probabilities (most near 0 or 1), observed vs individual predictions.
10. VPC tab: Replicates 200, keep "Also the one-population fit" -> Run the VPC (about 1 minute, the RsNLME engine simulates).
11. Expected (A_mixture_vpc.png): mixture 0 of 48 observed percentiles outside the simulated 95 % intervals; one population 6 of 48 outside (its median is too high after each dose, its 5th percentile too low at the end: it mixes the slow and fast subjects into one wide clearance distribution).
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

5. In the saved `.mmdl`, `##MAP`, `##COLDEF`, `##MODEL` and `##TABLES` must match the expected `.mmdl`.
   `##Author`, `##Description` and the extra `##ESTARGS` options (ODE solver, standard errors, fast optimization, sort) may differ.
6. Then the initial estimates, the fit and the VPC; compare with the results below.

The project folder is `Documents\PK_workflow\projects\<project name>` (names are cut to 15 characters).

## The dataset, the true model and the expected results

From the testing guide (`data_nonmem/TESTING_GUIDE_categorical_count_tte_joint.md`):

### 66. Population mixture: two clearances (tab 8, EM algorithm in R)

RsNLME has no mixture for general models (NONMEM `$MIX`): tab 8 fits it in R (`07_mixture/pk_mixture_em.R`, Monte-Carlo
EM with importance sampling). Data (`make_sim_mixture_pk.R`): 150 subjects, 100 mg orally at 0, 24, 48 h; 70 % CL 5 L/h,
30 % CL 1.5 L/h; V 30 L, KA 1.2 /h; omega² CL 0.09, V 0.04, KA 0.16; error 0.05 + 15 %.

| | true | fit (K = 2) |
|---|---|---|
| p (fast / slow) | 0.70 / 0.30 | 0.699 / 0.301 |
| CL fast / slow | 5 / 1.5 | 5.11 / 1.56 |
| V, KA | 30, 1.2 | 29.3, 1.21 |
| omega² CL, V, KA | 0.09, 0.04, 0.16 | 0.086, 0.042, 0.193 |
| additive, proportional SD | 0.05, 0.15 | 0.053, 0.146 |

-2LL 1085.8 (one population, omega² CL inflated to 0.38) -> 1035.6 (two): -50 for 2 more parameters. 142 / 150 subjects
in their true sub-population (`true_subpopulation.csv`). Check of the likelihood: at the same values, the -2LL of the R
code with one population (1085.90) equals the NLME engine's QRPEM -2LL (1085.87). About 6 minutes (one + two populations).

---


True parameters (`true_parameters.csv`):

| parameter | true |
|---|---|
| p (sub-population 2) | 0.30 |
| CL sub-population 1 | 5.00 |
| CL sub-population 2 | 1.50 |
| V | 30.00 |
| KA | 1.20 |
| omega^2 CL | 0.09 |
| omega^2 V | 0.04 |
| omega^2 KA | 0.16 |
| additive SD | 0.05 |
| proportional SD | 0.15 |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-24.
