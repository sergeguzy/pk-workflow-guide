# Case 74 · D-optimal sampling times for a new regimen (tab 10): 2-compartment model, 200 mg QD x 7, 4 samples per patient, 1 h grid, >= 2 h apart, day 1 and day 7 windows; 2 sampling groups, efficiency 1.94 vs the proposed design, sampling windows, dataset of the design

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A
- **Estimation method:** FIM (R)

## Files

| File | What it is |
|---|---|
| `A_optimal_design.csv` | expected optimal sampling times per group (tab 10) |
| `A_rse.csv` | expected RSE % of every parameter, optimal vs proposed design (tab 10, Precision) |
| `A_strata.csv` | expected strata designs (tab 10, own allowed times per group): both groups fixed vs group 2 optimised vs free optimal vs proposed (RSE %, times, efficiency) |
| `A_windows.csv` | expected efficiency of sampling windows (tab 10, Sampling windows) |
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
Case 74 - D-OPTIMAL SAMPLING TIMES for a new regimen (tab 10): constraints of the clinical study, sampling groups, comparison with a proposed design, sampling windows, dataset of the design
Model from an earlier study (true_parameters.csv): 2 compartments oral, CL 4, V 40, Q 6, V2 120, KA 0.8; CV CL 30 %, V 25 %, V2 25 %, KA 40 %; additive 0.05, proportional 15 %.
1. Tab 10 Optimal sampling. "1 Model": 2 compartments oral, type the values above (with a fit of the project: choose it, "Read the fit").
2. "2 Regimen": 200 mg every 24 h, 7 doses.
3. "3 Constraints": windows 0.5-12; 144-156 (day 1 and day 7 in the clinic), time precision 1 h, at least 2 h between samples, 4 samples per patient, 60 patients, 1 group, times every patient has: 144 (pre-dose day 7), LLOQ 0.05.
4. "Find the optimal times": message "No design of these constraints can estimate all the parameters": 4 different times cannot estimate a 2-compartment model.
5. Sampling groups 2; "5 Compare with": 1, 4, 144, 148 | 2, 8, 144, 152 -> "Find the optimal times" (about 1 s).
6. Expected (A_optimal_design.csv): group 1 at 0.5, 3.5, 5.5, 144 h; group 2 at 0.5, 9.5, 11.5, 144 h (30 patients each).
7. Precision tab (A_rse.csv): RSE % CL 6.5, V 14.9, Q 14.1, V2 32.5, KA 17.2 (proposed design: 8.1, 15.5, 16.3, 56.4, 21.7). Efficiency 1.94: the proposed design needs about 116 patients for the same precision.
8. Sampling windows -> Compute (A_windows.csv): +/- 0.25 h 96 %, +/- 0.5 h 92 %, +/- 1 h 88 %, +/- 2 h 82 % of the information on average.
9. Dataset template: the 60 patients (doses + sampling records, GROUP), with simulated DV if ticked -> Download, load in tab 2 to check the design by simulation and re-estimation.
10. Strata (each group its own allowed times): Design tab; "3 Constraints": tick "Each group has its own allowed times"; group 1: 1, 3, 5; group 2: 4, 6, 8 -> "Find the optimal times": both groups fixed (as many allowed times as samples with 144): only evaluated. Expected (A_strata.csv): RSE % CL 17.5, V 27.9, Q 33.8, V2 128.4, KA 35.0; efficiency vs the proposed design 0.84 (worse).
11. Group 2: 2-12; 145-156 (inpatients, any time) -> "Find the optimal times": group 1 stays at 1, 3, 5, 144 h, group 2 is optimised around it: 2, 10, 12, 144 h. RSE % CL 6.5, V 14.9, Q 15.5, V2 29.1, KA 21.2; efficiency vs proposed 1.90 (free optimal design: 1.94, so the fixed visits of group 1 cost almost nothing).
12. Each group can also have its own number of samples and of patients (boxes next to its allowed times); a group with fewer allowed times than samples -> "Impossible: Group 1: 3 sample(s) to place but only 2 allowed time(s)".
13. Variants to try: Ds-optimal on CL and V only (4 Criterion); robust design (parameter uncertainty 30 %, 10 parameter sets); 3 groups (efficiency vs 2 groups 1.02: little gain).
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

Not in the testing guide: `steps.txt` above and the files of this folder (`true_parameters.csv` when present) describe the case.

True parameters (`true_parameters.csv`):

| Parameter | Value | Note |
|---|---|---|
| CL | 4.00 | L/h |
| V | 40.00 | L |
| Q | 6.00 | L/h |
| V2 | 120.00 | L |
| KA | 0.80 | 1/h |
| IIV CV CL | 0.30 |  |
| IIV CV V | 0.25 |  |
| IIV CV V2 | 0.25 |  |
| IIV CV KA | 0.40 |  |
| proportional SD | 0.15 |  |
| additive SD | 0.05 | mg/L |
| regimen | NA | 200 mg every 24 h, 7 doses |
| constraints | NA | 4 samples/patient, 60 patients, 1 h grid, >= 2 h apart, windows 0.5-12 h and 144-156 h, pre-dose 144 h for all, LLOQ 0.05 mg/L |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-24.
