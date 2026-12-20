# Case 06 · power residual error, BQL (M3)

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A power fixed + BQL flag, B power estimated + flag, C power estimated + fixed LLOQ
- **Estimation method:** Laplacian

## Files

| File | What it is |
|---|---|
| `06_power_error_bql_test_steps.pptx` | **the PowerPoint to follow**: every click, and what you should see after it |
| `A_pow_fixed_flag.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_pow_fixed_flag.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `B_pow_est_flag.mdl` | expected PML: what the graph must write, before the initial estimates |
| `B_pow_est_flag.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `C_pow_est_lloq.mdl` | expected PML: what the graph must write, before the initial estimates |
| `C_pow_est_lloq.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `data.csv` | the dataset to load in the app (simulated, known true values) |
| `pictures` |  |
| `README.md` | this file |
| `steps.txt` | what to click, in order (short form) |
| `true_parameters.csv` | the true parameter values of the simulation |
| `WALKTHROUGH.docx` |  |
| `WALKTHROUGH.html` |  |
| `WALKTHROUGH.md` |  |

`slides_img/` holds the diagram of the model used in the PowerPoint.

## How to test

**Open `06_power_error_bql_test_steps.pptx` and follow it slide by slide.** Each step says where to click and what you should see.
The short version is below.

1. Start the app (`PK_workflow_app.R`) and create a new project for this case.
2. Do the steps of `steps.txt`:

```
06_power_error_bql  (data.csv = data_nonmem/sim_1cmt_oral_power_bql_rsnlme.csv)

1. Library: PK - 1 compartment, oral.
2. Data: id = ID, time = TIME, Aa = AMT, CObs = CONC; Stratify by DOSE.
3. Responses > CObs: Residual error Power, exponent 0.7; BQL 'flag column' -> the Data tab maps 'BQL flag of CObs' = BQL (automatic) -> A.
4. B: tick 'Estimate the exponent'. C: BQL 'One fixed LLOQ' 0.05 with CObs = CONC_FIX (exponent estimated).
5. The method becomes Laplacian automatically. Compare with A/B/C .mdl.
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_pow_fixed_flag.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
```

5. In the saved `.mmdl`, `##MAP`, `##COLDEF`, `##MODEL` and `##TABLES` must match the expected `.mmdl`.
   `##Author`, `##Description` and the extra `##ESTARGS` options (ODE solver, standard errors, fast optimization, sort) may differ.
6. Then the initial estimates, the fit and the VPC; compare with the results below.

The project folder is `Documents\PK_workflow\projects\<project name>` (names are cut to 15 characters).

## The dataset, the true model and the expected results

From the testing guide (`data_nonmem/TESTING_GUIDE_categorical_count_tte_joint.md`):

### 6. Power residual error and BQL (below the quantification limit, M3)

| | |
|---|---|
| File | `sim_1cmt_oral_power_bql_rsnlme.csv` (generator: `make_sim_power_bql_dataset.R`) |
| Design | 60 subjects, single oral dose 10 / 30 / 100 mg at time 0; samples 0.5 to 72 h; 146 of 600 observations (24 %) below the LLOQ |
| Columns | CONC = concentration, with the LLOQ (0.05) on the BQL rows; BQL = 1 below the LLOQ, 0 measured; CONC_FIX = the same with 0 on the BQL rows (for the fixed-LLOQ form); CONC_TRUE = the simulated value |
| True model | 1 compartment oral, Ka 1, V 20, Cl 2 (30 % CV on V and Cl); POWER error: SD of the observation = 0.15 × C^0.7; LLOQ 0.05 |
| Builder | Responses: CObs, Residual error "Power", exponent 0.7 (tick "Estimate the exponent" to estimate it); BQL "flag column" → the Data tab asks for "BQL flag of CObs" (found automatically: column BQL), or "One fixed LLOQ" 0.05 with CObs = CONC_FIX |
| PML written | `observe(CObs = C + C^(0.7) * CEps, bql)`, or `C^(CPower)` with `stparm(CPower = tvCPower)`, or `bql = 0.05` |
| Estimation | Laplacian (set automatically: RsNLME refuses FOCE-ELS with BQL) |

Engine check (`power_bql_check/power_bql_check.R`):

| Builder model | -2LL | V | Cl | sigma | power |
|---|---|---|---|---|---|
| power fixed 0.7, BQL flag | -467.14 | 20.29 | 1.983 | 0.137 | 0.7 (fixed) |
| power estimated, BQL flag | -468.67 | 20.29 | 1.986 | 0.134 | 0.656 |
| power estimated, fixed LLOQ 0.05 | -468.67 (same as the flag form) | 20.29 | 1.986 | 0.134 | 0.656 |
| power estimated, BQL rows left out (M1, FOCE-ELS) | (other data) | 20.60 | 1.972 | 0.134 | 0.666 |
| truth | | 20 | 2 | 0.15 | 0.7 |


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
Written by `testing_shiny/make_case_readme.R` on 2026-12-19.
