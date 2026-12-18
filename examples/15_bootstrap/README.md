# Case 15 · bootstrap of a fit whose standard errors failed (24 subjects)

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A 1 compartment oral
- **Estimation method:** FOCE-ELS

## Files

| File | What it is |
|---|---|
| `15_bootstrap_test_steps.pptx` | **the PowerPoint to follow**: every click, and what you should see after it |
| `A_1cmt_oral.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_1cmt_oral.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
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

**Open `15_bootstrap_test_steps.pptx` and follow it slide by slide.** Each step says where to click and what you should see.
The short version is below.

1. Start the app (`PK_workflow_app.R`) and create a new project for this case.
2. Do the steps of `steps.txt`:

```
15_bootstrap  (data.csv = data_nonmem/sim_1cmt_oral_small_rsnlme.csv)

1. Library: PK - 1 compartment, oral. Data: id = ID, time = TIME, Aa = AMT, CObs = CONC (24 subjects).
2. Run tab: FOCE-ELS, Standard errors Fisher-Score -> Run from here. Look at theta.csv / the Results: are the standard errors there and sensible?
3. Run tab > Bootstrap: 'The fit to bootstrap' = this fit; Replicates 100 (20 for a quick test), Seed 1234, Confidence 95 %, Retries 2, At a time = your cores - 1.
4. Run the bootstrap (tab 3 shows the progress). The table under the button: fit estimate, RSE of the fit (or 'none'), bootstrap median, RSE, 95 % CI.
5. Files in runs/<model>/boot_<fit>/: BOOT_SUMMARY.csv, BOOT_HISTOGRAMS.pdf, BootThetaStacked.csv. True values: true_parameters.csv.
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_1cmt_oral.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
```

5. In the saved `.mmdl`, `##MAP`, `##COLDEF`, `##MODEL` and `##TABLES` must match the expected `.mmdl`.
   `##Author`, `##Description` and the extra `##ESTARGS` options (ODE solver, standard errors, fast optimization, sort) may differ.
6. Then the initial estimates, the fit and the VPC; compare with the results below.

The project folder is `Documents\PK_workflow\projects\<project name>` (names are cut to 15 characters).

## The dataset, the true model and the expected results

Not in the testing guide: `steps.txt` above and the files of this folder (`true_parameters.csv` when present) describe the case.

True parameters (`true_parameters.csv`):

| Parameter | True |
|---|---|
| tvKa | 1.50 |
| tvV | 40.00 |
| tvCl | 4.00 |
| omega_Ka | 0.16 |
| omega_V | 0.09 |
| omega_Cl | 0.09 |
| prop_SD | 0.12 |
| add_SD | 0.02 |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-18.
