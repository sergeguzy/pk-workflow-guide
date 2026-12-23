# Case 60 · Fitting order SEQUENTIAL: PK (stage 1) then the indirect response with V, Ka, Cl fixed per subject at their post hoc values; Run tab, tab 3 questions and automatic PK/PD route

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A (case 30 model)
- **Estimation method:** FOCE-ELS

## Files

| File | What it is |
|---|---|
| `A_pk_idr1.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_pk_idr1.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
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
60_sequential_pkpd  (data.csv = case 30: data_nonmem/sim_1cmt_oral_irm1_md_rsnlme.csv) - FITTING ORDER: sequential PK then PD

A. Model builder, Run tab
1. Model builder: Library PK 'PK - 1 compartment, oral', PD 'Indirect response 1 - inhibition of production (Kin)', start at steady state -> Build.
2. Data: data.csv -> Load; Aa = Aa, ADDL = ADDL, II = II, CObs = CObs, RObs = RObs. Initial estimates as in case 30 (pre-fit the PK, then R0 100, Kout 0.1).
3. Run tab: Fitting order -> 'Sequential: in stages'. CObs = stage 1, RObs = stage 2 (the defaults).
   The preview must say: Stage 1: CObs - estimated: V, Ka, Cl, CMultStdev; Stage 2: RObs - estimated: IC50, Kout, logitImax, R0; fixed per subject (post hoc): V, Ka, Cl.
4. Run from here. Tab 3 runs stage 1 then stage 2 (standard errors Yes, VPC as you like for each stage).
5. Expected: stage 1 -2LL 1495.2, V 48.6, Ka 0.92, Cl 4.78; stage 2 -2LL 8989.6, IC50 3.16, Kout 0.105, logitImax 1.38 (Imax 0.80), R0 99.7, REps 4.04.
   Sum 10484.8 = about the simultaneous fit of case 30 (10484.5). Files: pkidr_stage1/2.mmdl, _stageK_data.csv (V, Ka, Cl columns), <model>_SEQUENTIAL_SUMMARY.csv.
6. Variant: tick 'Stage 1 is already fitted' and choose the stage-1 fit of step 4: only stage 2 runs, same result.

B. Tab 3 (step 3) with the .mmdl
7. Tab 3: model = A_pk_idr1.mmdl of this folder (or the saved builder model), run it. Step 3 asks 'Fit the responses simultaneously or sequentially?' -> 2;
   'Stage 1: which response(s) are fitted FIRST?' -> CObs. Stage 2 = RObs (the last one, not asked). Same results as step 5.

C. Automatic PK/PD route (case 57 data works the same)
8. Library PK 'PK - 1 compartment, oral', PD 'No PD' -> Build; Data: data.csv (Aa, ADDL, II, CObs).
9. Automatic tab: PK/PD; Fitting order -> Sequential. PD column RObs, driving C, Indirect response, Inhibit, Production Kin, shape Emax, strata DOSE -> Run.
10. Log: 'SEQUENTIAL FIT - STAGE 1: the PK (CObs) alone in NLME' (-2LL 1495.2), then 'sequential: RObs fitted, PK fixed per subject (V, Ka, Cl)'; final -2LL 8989.6.
    Folder: fitmodel_auto_stage1_PK_01, README_SEQUENTIAL.txt, <data>_ipp_<model>.csv for each response fit.
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_pk_idr1.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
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
| CL | 5.00 |
| V | 50.00 |
| Ka | 1.00 |
| R0 | 100.00 |
| Kout | 0.10 |
| Imax | 0.80 |
| IC50 | 3.00 |
| Kin | 10.00 |
| CV_CL | 0.30 |
| CV_V | 0.25 |
| CV_Ka | 0.30 |
| CV_R0 | 0.15 |
| CV_Kout | 0.20 |
| CV_IC50 | 0.30 |
| PK_prop_SD | 0.10 |
| PK_add_SD | 0.01 |
| PD_add_SD | 4.00 |
| II | 12.00 |
| ADDL | 10.00 |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-23.
