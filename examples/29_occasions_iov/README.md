# Case 29 · occasions: inter-occasion variability (IOV) on Clo, with WT and SEX, parent + metabolite

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A covariates declared, B WT, SEX, IOV
- **Estimation method:** FOCE-ELS

## Files

| File | What it is |
|---|---|
| `29_occasions_iov_test_steps.pptx` | **the PowerPoint to follow**: every click, and what you should see after it |
| `A_parent_met_covs.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_parent_met_covs.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `B_WT_SEX_IOV.mdl` | expected PML: what the graph must write, before the initial estimates |
| `B_WT_SEX_IOV.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `data.csv` | the dataset to load in the app (simulated, known true values) |
| `data_nonmem.csv` | the same data in NONMEM format |
| `pictures` |  |
| `README.md` | this file |
| `reference_fit.csv` | the fit your run should reach: each expected model fitted from starting values away from or near the truth (-2LL, estimates, SE) |
| `steps.txt` | what to click, in order (short form) |
| `true_parameters.csv` | the true parameter values of the simulation |
| `WALKTHROUGH.docx` |  |
| `WALKTHROUGH.html` |  |
| `WALKTHROUGH.md` |  |

## How to test

**Open `29_occasions_iov_test_steps.pptx` and follow it slide by slide.** Each step says where to click and what you should see.
The short version is below.

1. Start the app (`PK_workflow_app.R`) and open the ready test project of this case (window "Which project?", search `test_` + the case number, "Open the selected project"); it holds a copy of this folder in `case_files`.
2. Do the steps of `steps.txt`:

```
29_occasions_iov  (data.csv = data_nonmem/sim_cov_occ_parent_met_rsnlme.csv)

1. Open the ready project test_NN_... (Which project?). Model builder: Library: PK model 'Parent + metabolite (metabolite also dosed: identifiable)', PD 'No PD' -> 'Build the PK/PD model'.
2. Data: data.csv -> Load; Aa = Aa, M1 = M1, CpObs = CpObs, CmObs = CmObs; stratify by ARM.
3. Covariates: WT (continuous), SEX (categorical), OCC (kind: occasion, levels 1,2,3), no relation = A_parent_met_covs.mdl.
4. 3 Initial estimates: 'A. Pre-fit the PK', Write these values.
5. Run tab: FOCE-ELS -> Run; step 3: standard errors Yes, VPC Yes (stratify as proposed). Compare the estimates with true_parameters.csv.
6. Covariates tab: WT on Clo and V (power), SEX on Clo (categorical), OCC on Clo (IOV: one eta per occasion) = B_WT_SEX_IOV.mdl (values aside); Run.
7. Truth: Clo 3 x (WT/70)^0.75 x 0.75 if SEX = 1, V 50 x (WT/70); IOV variance on Clo 0.04; Ka 1, Clf 2, VM 20, Clm 4.
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_parent_met_covs.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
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
| Ka | 1.000 |
| V | 50.000 |
| CLo | 3.000 |
| CLf | 2.000 |
| VM | 20.000 |
| CLm | 4.000 |
| WT_CLo | 0.750 |
| WT_V | 1.000 |
| SEX_CLo | 0.750 |
| CV_Ka | 0.300 |
| CV_V | 0.200 |
| CV_CLo | 0.250 |
| CV_CLf | 0.250 |
| CV_VM | 0.200 |
| CV_CLm | 0.250 |
| IOV_variance_CLo | 0.040 |
| prop_SD_parent | 0.100 |
| prop_SD_met | 0.120 |
| add_SD_parent | 0.010 |
| add_SD_met | 0.005 |

Reference fit (`reference_fit.csv`): FOCE-ELS fit of the expected model (`testing_shiny/reference_fits.R`, or the scripts below for case 36). 
Your fit in the app should end at about the same -2LL; a clearly higher -2LL means a local minimum (try other starting values).

| Variant | Parameter | Estimate | SE | Initial |
|---|---|---|---|---|
| A_parent_met_covs | tvV | 52.520000 | 2.57 | 50 |
| A_parent_met_covs | tvVM1 | 19.990000 | 0.709 | 20 |
| A_parent_met_covs | tvKa | 1.068000 | 0.057 | 1 |
| A_parent_met_covs | tvClo | 2.506000 | 0.247 | 3 |
| A_parent_met_covs | tvClf | 2.291000 | 0.179 | 2 |
| A_parent_met_covs | tvClm | 4.422000 | 0.252 | 4 |
| A_parent_met_covs | tvCpMultStdev | 0.167400 | 0.0191 | 0.1 |
| A_parent_met_covs | tvCmMultStdev | 0.193500 | 0.0131 | 0.12 |
| A_parent_met_covs | CpEps | 0.023200 | 0.0116 | 0.01 |
| A_parent_met_covs | CmEps | 0.005612 | 0.00043 | 0.005 |
| A_parent_met_covs | -2LL | -4030.476000 |  |  |
| A_parent_met_covs | RetCode | 1.000000 |  |  |
| B_WT_SEX_IOV | tvV | 49.520000 | 1.58 | 50 |
| B_WT_SEX_IOV | tvVM1 | 19.920000 | 0.695 | 20 |
| B_WT_SEX_IOV | tvKa | 1.048000 | 0.0537 | 1 |
| B_WT_SEX_IOV | tvClo | 2.746000 | 0.302 | 3 |
| B_WT_SEX_IOV | tvClf | 2.315000 | 0.161 | 2 |
| B_WT_SEX_IOV | tvClm | 4.444000 | 0.242 | 4 |
| B_WT_SEX_IOV | dClodWT | 1.090000 | 0.382 | 0.75 |
| B_WT_SEX_IOV | dVdWT | 0.964800 | 0.139 | 1 |
| B_WT_SEX_IOV | dClodSEX1 | -0.235200 | 0.185 | -0.2877 |
| B_WT_SEX_IOV | tvCpMultStdev | 0.121800 | 0.00604 | 0.1 |
| B_WT_SEX_IOV | tvCmMultStdev | 0.200100 | 0.0173 | 0.12 |
| B_WT_SEX_IOV | CpEps | 0.008868 | 0.00133 | 0.01 |
| B_WT_SEX_IOV | CmEps | 0.005155 | 0.00037 | 0.005 |
| B_WT_SEX_IOV | -2LL | -4585.507000 |  |  |
| B_WT_SEX_IOV | RetCode | 1.000000 |  |  |

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-18.
