# Case 02 · count, Emax with no baseline × exp(-k·t), multiple doses

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A `count()` Poisson, B `LL()` lpois, C `count()` negative binomial
- **Estimation method:** Laplacian

## Files

| File | What it is |
|---|---|
| `02_count_test_steps.pptx` | **the PowerPoint to follow**: every click, and what you should see after it |
| `A_count_poisson.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_count_poisson.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `B_LL_poisson.mdl` | expected PML: what the graph must write, before the initial estimates |
| `B_LL_poisson.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `C_count_negbin.mdl` | expected PML: what the graph must write, before the initial estimates |
| `C_count_negbin.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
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

**Open `02_count_test_steps.pptx` and follow it slide by slide.** Each step says where to click and what you should see.
The short version is below.

1. Start the app (`PK_workflow_app.R`) and create a new project for this case.
2. Do the steps of `steps.txt`:

```
02_count  (data.csv = data_nonmem/sim_1cmt_oral_count_time_emax_md_rsnlme.csv)

1. Library: PK - 1 compartment, oral.
2. Data: id = ID, time = TIME, Aa = AMT, ADDL = ADDL, II = II, CObs = CONC; Stratify by DOSE.
3. Responses > Count: column COUNT, distribution Poisson, drug factor 'Emax, no baseline', time factor 'Exponential exp(-k*t)', driver C, statement count() -> Add.
4. Variant B: statement LL() (lpois). Variant C: negative binomial with count().
5. Compare with A_count_poisson.mdl, B_LL_poisson.mdl, C_count_negbin.mdl.
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_count_poisson.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
```

5. In the saved `.mmdl`, `##MAP`, `##COLDEF`, `##MODEL` and `##TABLES` must match the expected `.mmdl`.
   `##Author`, `##Description` and the extra `##ESTARGS` options (ODE solver, standard errors, fast optimization, sort) may differ.
6. Then the initial estimates, the fit and the VPC; compare with the results below.

The project folder is `Documents\PK_workflow\projects\<project name>` (names are cut to 15 characters).

## The dataset, the true model and the expected results

From the testing guide (`data_nonmem/TESTING_GUIDE_categorical_count_tte_joint.md`):

### 2. Count (events per day), time effect + drug effect, multiple doses

| | |
|---|---|
| File | `sim_1cmt_oral_count_time_emax_md_rsnlme.csv` |
| Design | 80 subjects, daily oral 30 / 100 / 300 / 1000 mg for 14 days (AMT with ADDL = 13, II = 24); COUNT = events of the previous 24 h, once a day from 24 h to 504 h (one week after the last dose) |
| Mapping | id = ID, time = TIME, Aa = AMT, ADDL = ADDL, II = II, CObs = CONC, count response = COUNT, stratify by DOSE |
| True model | hazard = h0·exp(-k·t)·C/(C + EC50) (no baseline: no events without drug); count = integral of the hazard over the day (Poisson) |
| True values | PK: CL = 5, V = 50, Ka = 1 (CV 30 / 25 / 30 %); h0 = 0.4 /h, k = 0.003 /h, EC50 = 2 (CV 30 % on h0 and EC50); PK error 10 % prop. + 0.01 add. |
| Reference models | `count_models/pk1cmt_count_poisson_time_emax.mmdl` (`count()`), `pk1cmt_LL_poisson_time_emax.mmdl` (`LL()` with `lpois`) |
| Builder settings | drug factor "Emax, no baseline", time factor "Exponential exp(-k·t)" |
| Test | rate-based initial estimates; `count()` vs `LL()`; Poisson vs negative binomial; count VPC (mean count, fraction of zeros) |

**Variant, cumulative count:** `sim_1cmt_oral_cumcount_time_emax_md_rsnlme.csv`, the same subjects with CUMCOUNT = the total
number of events since time 0. In the count response, untick the reset (no restart of the hazard integral).


True parameters (`true_parameters.csv`):

| parameter | value |
|---|---|
| CL | 5.000 |
| V | 50.000 |
| Ka | 1.000 |
| h0 | 0.400 |
| k | 0.003 |
| EC50 | 2.000 |
| CV_CL | 0.300 |
| CV_V | 0.250 |
| CV_Ka | 0.300 |
| CV_h0 | 0.300 |
| CV_EC50 | 0.300 |
| PK_prop_SD | 0.100 |
| PK_add_SD | 0.010 |
| II | 24.000 |
| ADDL | 13.000 |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-23.
