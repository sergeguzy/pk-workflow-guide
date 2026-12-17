# Case 13b · IRT course demo: 2 items, PK, drug slows D

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A
- **Estimation method:** Laplacian

## Files

| File | What it is |
|---|---|
| `13b_irt_demo_pk_drug_test_steps.pptx` | **the PowerPoint to follow**: every click, and what you should see after it |
| `A_irt_pk_drug.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_irt_pk_drug.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `data.csv` | the dataset to load in the app (simulated, known true values) |
| `pictures` |  |
| `README.md` | this file |
| `steps.txt` | what to click, in order (short form) |
| `WALKTHROUGH.docx` |  |
| `WALKTHROUGH.html` |  |
| `WALKTHROUGH.md` |  |

`slides_img/` holds the diagram of the model used in the PowerPoint.

## How to test

**Open `13b_irt_demo_pk_drug_test_steps.pptx` and follow it slide by slide.** Each step says where to click and what you should see.
The short version is below.

1. Start the app (`PK_workflow_app.R`) and create a new project for this case.
2. Do the steps of `steps.txt`:

```
13b_irt_demo_pk_drug  (data.csv = data_nonmem/irt_demo_rsnlme.csv)

1. Library: PK - 1 compartment, oral. Data: id = id, time = time, Aa = Aa, ADDL = addl, II = ii, CObs = CObs; Stratify by dosing.
2. Responses > IRT: items item1, item2; Linear; drug effect 'slows the progression', X = C -> Build (DEC50 = median CObs).
3. Compare with A_irt_pk_drug.mdl. Then A. Pre-fit the PK, B. Fit the logits, Run (Laplacian; slow with PK etas).
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_irt_pk_drug.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
```

5. In the saved `.mmdl`, `##MAP`, `##COLDEF`, `##MODEL` and `##TABLES` must match the expected `.mmdl`.
   `##Author`, `##Description` and the extra `##ESTARGS` options (ODE solver, standard errors, fast optimization, sort) may differ.
6. Then the initial estimates, the fit and the VPC; compare with the results below.

The project folder is `Documents\PK_workflow\projects\<project name>` (names are cut to 15 characters).

## The dataset, the true model and the expected results

From the testing guide (`data_nonmem/TESTING_GUIDE_categorical_count_tte_joint.md`):

### 13. Item response theory (IRT): items sharing one disease progression

The categorical algorithm (empirical logits -> continuous fit of the logits -> multi() -> VPC) with ONE latent disease progression D(t) per patient shared by every item. Each item keeps its own a_j, b_j and shifts; the between-patient variability is only in D.

| | |
|---|---|
| Builder | Responses > **IRT: items driven by disease progression(s)**. Item columns (the integer columns with 2-11 levels named item / q1 / score are proposed; TOTAL is not), disease progression in time, drug effect on D, X. "Build / rebuild the IRT model" writes D (Expressions tab) and one categorical response per item. "Change only the disease progression" keeps the items and their values |
| D in time | Linear `Dint + Dslope*t`; saturating `Dint + Dslope*t/(DT50 + t)`; exponential `Dint + exp(Dslope*t) - 1`; or your own time term |
| Drug effect on D | none; slows the progression `time term * (1 - X/(X + DEC50))` (course deck); offset `- DEmax*X/(X + DEC50)`. DEC50 starts at the median observed concentration |
| Parameters | Dint = 0 and Dslope = 0.1 **frozen** (location and unit of D), additive eta on Dint, log-normal etas on Dslope and DEC50 (omega^2 0.3); items a = 0, b = 1, shifts 0.2 (> 0.0001) and no eta |
| Initial estimates | Parameters tab, **B. Fit the logits** = the continuous fit of the empirical logits **item by item**, D frozen at its slider values (strata: Data tab, e.g. the dose group); "Write these values into the model" |
| PML | no compartment (no drug): `deriv(Dtime = 1)` is written so that the model time t exists; `D = Dint + Dslope * t`; one `multi()` per item; method Laplacian (set automatically) |

Simulated data `sim_irt_3items_rsnlme.csv` (generator `make_sim_irt_dataset.R`): 200 subjects, months 0-24; item1 0-4, item2 0-2, item3 0/1; no drug.

| Parameter | truth | continuous step (D frozen) | IRT fit (app, 0.5 min, RetCode 1) |
|---|---|---|---|
| item1 a, b | -2, 1.5 | -1.49, 1.16 | -2.01 (RSE 4 %), 1.51 (5 %) |
| item1 shifts | 0.6, 0.5, 0.8 | 0.49, 0.39, 0.64 | 0.64, 0.48, 0.77 |
| item2 a, b, shift | -1, 2.5, 1.0 | -0.44, 1.52, 0.70 | -0.86, 2.41, 0.96 |
| item3 a, b | 0.5, 1.0 | 0.50, 0.90 | 0.52, 0.96 |
| omega^2 Dint, Dslope | 0.25, 0.30 | | 0.247 (shrinkage 14 %), 0.292 (13 %) |

The continuous step flattens b (population-averaged logits, as the deck says); the IRT fit recovers it. Step 3 recognises the 3 categorical responses: categorical VPC per item (every level inside the band).

**Total-score VPC** (step 3, automatic for an IRT model = two or more multi() sharing a variable, D here, di in the course deck): per subject and visit the total = sum of the item scores (data values), observed against the totals of each simulated replicate (the items of a replicate share the simulated etas of the subject). Per stratum and time bin: observed mean total vs the 5-95 % of the replicate means (blue), and the observed 5th / 95th percentiles of the total vs the simulated ones (orange). Files `VPC_total_score.png` and `vpc_total_score_stats.csv` next to the item VPCs. On this dataset: mean total inside the 90 % interval in 10 of 10 time bins (2.9 at month 0 to 6.2 at month 24, max 7).

Course demo `irt_demo_rsnlme.csv` (500 patients, 5 dose groups, 2 items 0-3; PK 1 compartment oral, V = Cl = Ka = 1 frozen as in the deck): check script `irt_check/irt_check.R`. Continuous step item by item (strata = dosing, ~20 s per item): item1 a -1.16, b 2.57, shifts 0.18, 0.18; item2 a -0.21, b 3.22, 0.27, 0.19. IRT fit (Laplacian, 46 s, RetCode 1): DEC50 198 (RSE 2 %), item1 -1.32, 2.81, 0.196, 0.193; item2 -0.38, 4.00, 0.294, 0.206; omega^2 Dint 0.0043, Dslope 0.267, DEC50 0.089; -2LL 66747.3. At the deck's estimates (EC50 141, item1 -1.069, 2.485 ...) the same model gives -2LL 66817.6: the automatic route reaches a better optimum (70 points).

App run on irt_demo with the library PK free (A. PK pre-fit: V 1.14, Ka 1.15, Cl 1.00; then B item by item: item1 -1.17, 2.57, 0.18, 0.18; item2 -0.22, 3.21, 0.27, 0.19), Laplacian, stopped early at iteration 51 (PK etas make it slow, ~11 s per iteration): item1 b 2.39, item2 b 3.48, omega^2 Dslope 0.268, DEC50 0.053. Total-score VPC by dosing (5 panels, the deck's goodness-of-fit plot): the mean total inside the 90 % interval in 55 of the 65 dose x time bins; the dose ordering and the slowing of the progression are reproduced.

---


---
Written by `testing_shiny/make_case_readme.R` on 2026-12-17.
