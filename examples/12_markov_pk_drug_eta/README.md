# Case 12 · joint PK + Markov, Emax drug effect on one transition, eta on its rate

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A fit + simulation PML
- **Estimation method:** Laplacian

## Files

| File | What it is |
|---|---|
| `12_markov_pk_drug_eta_test_steps.pptx` | **the PowerPoint to follow**: every click, and what you should see after it |
| `A_fit.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_fit.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `A_fit_SIMULATION.pml` | expected PML of the simulation (button 'PML of the simulation') |
| `data.csv` | the dataset to load in the app (simulated, known true values) |
| `pictures` |  |
| `README.md` | this file |
| `steps.txt` | what to click, in order (short form) |
| `WALKTHROUGH.docx` |  |
| `WALKTHROUGH.html` |  |
| `WALKTHROUGH.md` |  |

`slides_img/` holds the diagram of the model used in the PowerPoint.

## How to test

**Open `12_markov_pk_drug_eta_test_steps.pptx` and follow it slide by slide.** Each step says where to click and what you should see.
The short version is below.

1. Start the app (`PK_workflow_app.R`) and create a new project for this case.
2. Do the steps of `steps.txt`:

```
12_markov_pk_drug_eta  (data.csv = data_nonmem/sim_markov_pk_drug_rsnlme.csv)

1. Library: PK - 1 compartment, oral (or PK/PD composer: PK 1 compartment oral, PD none). Data: id = ID, time = TIME, Aa = AMT, CObs = CONC.
2. Model builder, 'Kind of model' (top): Both (a standard model that drives a Markov process) - after opening the PK model.
3. Responses > Markov: column STATE; 'Create the state compartments' (S2 absorbing); 'Add / update the Markov response'.
4. 'Drug effect and random effects on the rates': transition S0 -> S1, drug factor Emax, X = C, 'Set the drug effect' (EC50 = median CONC);
5.   tick kS0S1, 'Set the random effects' -> Laplacian.
6. Compare with A_fit.mdl / A_fit_SIMULATION.pml.
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_fit.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
```

5. In the saved `.mmdl`, `##MAP`, `##COLDEF`, `##MODEL` and `##TABLES` must match the expected `.mmdl`.
   `##Author`, `##Description` and the extra `##ESTARGS` options (ODE solver, standard errors, fast optimization, sort) may differ.
6. Then the initial estimates, the fit and the VPC; compare with the results below.

The project folder is `Documents\PK_workflow\projects\<project name>` (names are cut to 15 characters).

## The dataset, the true model and the expected results

From the testing guide (`data_nonmem/TESTING_GUIDE_categorical_count_tte_joint.md`):

### 12. Markov with a drug effect and random effects (joint PK + Markov)

| | |
|---|---|
| File | `sim_markov_pk_drug_rsnlme.csv` (generator `make_sim_markov_dataset.R`, part 3): 100 subjects, 100 mg orally at 0, 24, 48 h; PK 1 compartment (Ka 1 /h, V 20 L, Cl 2 L/h, omega^2 0.1 on V and Cl, proportional error 15 %), CONC at 1, 4, 12, 24, 49, 72 h; states every 4 h: NonResp (0), Resp (1), Drop (2, absorbing). NonResp -> Resp = 0.03 x (1 + 5 C / (3 + C)) x exp(eta), omega^2 0.25; Resp -> NonResp 0.15 /h; dropout 0.004 /h (NonResp), 0.002 /h (Resp); no record and no dose after a dropout. Columns ID, TIME, AMT, CONC, STATE |
| Builder | Library: PK/PD composer, PK 1 compartment oral, PD none, Build. Data: load the file, map CObs = CONC. Responses > Markov: Create the state compartments (S2 absorbing), Add. **Drug effect and random effects on the rates**: Transition S0 -> S1, Drug factor Emax, X = C, "Set the drug effect" (EC50 starts at the median observed CObs); tick kS0S1, "Set the random effects" -> Laplacian |
| PML written | `deriv(S0 = - (kS0S1 * (1 + EmaxS0S1 * C / (EC50S0S1 + C)) * S0) - kS0S2 * S0 + kS1S0 * S1)` ...; `stparm(kS0S1 = tvkS0S1 * exp(nkS0S1))`; the same LL / doafter as section 11; the PK observe() unchanged. Other forms: Imax `(1 - Imax*X/(IC50 + X))`, `exp(Beta*X)`, `(1 + Slope*X)`; the expression can be edited in the Flows tab |
| Initial rates | the matrix logarithm of the observed transitions (the drug averaged in): NonResp -> Resp 0.0803, Resp -> NonResp 0.155, dropout 0.00275 / 0.0017 |

Engine check (`markov_check/markov_drug_check.R`, Laplacian, graph -> PML of the builder):

| Parameter | truth | estimate |
|---|---|---|
| V, Ka, Cl | 20, 1, 2 | 20.7, 1.04, 2.00 |
| Resp -> NonResp | 0.15 | 0.157 |
| dropout from NonResp / Resp | 0.004 / 0.002 | 0.0028 / 0.0016 |
| NonResp -> Resp baseline, Emax, EC50 | 0.03, 5, 3 | 0.021, 7.6, 2.8 (baseline x (1 + Emax) = 0.18 vs 0.18: the two trade off) |
| omega^2 NonResp -> Resp / V / Cl / Ka | 0.25 / 0.1 / 0.1 / 0 | 0.19 / 0.078 / 0.13 / 0.002 |
| -2LL | | 2503.92 |

App run (step 3, library PK with its combined error, started from the library PK values V 10, Cl 1): -2LL 2508.47, V 20.8, Ka 1.04, Cl 1.98, Resp -> NonResp 0.156, baseline 0.028, Emax 3.7, EC50 1.35, omega^2 0.088 on the rate (shrinkage 56 %); no standard errors (the covariance step fails: the baseline and Emax trade off - freeze one, or more dose levels, would separate them). Step 3 recognises the Markov model: no categorical output, and its standard VPC is replaced by a pointer to the Markov VPC of the builder.

Markov VPC with the estimates (100 replicates): 89 % of the observed proportions inside the 90 % band (the responder fraction rises after each dose and falls before the next one, in the data and the simulation); transitions observed vs simulated within 0.01.

### 12b. Markov initial estimates on the proportion scale: P(state j | state i at the previous record)

Builder: Model builder, step **3 Initial estimates**, for any model with a Markov response. The live-curve area gets a
"Markov process: transition proportions" box.

| | |
|---|---|
| Observed | For every stratum and every pair of consecutive records of a subject: the subjects in state i at the first record, and the fraction of them in each state j at the next one. This is done for every combination i → j (P(0\|0), P(1\|0), P(2\|0), P(0\|1) ...), on the proportion scale. Absorbing states (dropout) get no panel. |
| Predicted | The typical subject of the stratum: its doses give its PK, with etas at 0. The state probabilities start at 1 in i, which is the doafter reset of the fit PML, and are carried over the interval with the rates of each time. A drug effect makes the rates follow C. Mathematically, P <- P expm(Q dt) on a fine grid, where row i of Q = the derivatives of the state compartments with 1 in state i and 0 elsewhere. |
| Different schedules | The prediction is made for each interval actually observed, then averaged over the pairs of a cell. A stratum with more than 40 distinct intervals is binned into 25 bins of the end time. |
| Strata | Data tab, "Stratify the curves by". A subject whose doses up to its last record are the beginning of another subject's doses is put in that subject's stratum. So a patient who dropped out before the 2nd dose is not a separate "dosing pattern". |
| Display | One panel per stratum × from-state. Points = observed proportion, with size = number of subjects; lines = predicted with the slider values. The panel also shows the chi-square and the % of cells within 2 binomial SE. |
| B. Fit the transition proportions | PK fixed at the slider values (A. pre-fits the PK first when there is a PK response). (1) The model rates, averaged over time, are matched to the rates of the pooled observed transitions (matrix logarithm). This brings every rate onto the time scale of the data and avoids the ridge where very fast rates in both directions reach equilibrium within each interval. (2) The proportions are fitted by their multinomial deviance: near the optimum this weights the proportions like the chi-square, n / predicted, but it stays finite from poor starts. Nelder-Mead runs with restarts and a small ridge toward the start, so that parameters the data cannot separate (Emax vs EC50 with one dose level) stay near their start. "Write these values into the model", then Run. |
| Code | `fm_fast_sim(...)$mk_cells(par)` and `$mk_fit(par)` in step 3; check script `markov_check/markov_tp_check.R [11 / 11b / 11c / 12] [nofit] [bad] [flat]` |

Checks on the `testing_shiny` cases (`tp_cells_<case>.png` and `.csv` in `markov_check/`):

| Case | Start | Time | Fit criterion (deviance) | Cells within 2 SE | Transition parameters | Truth |
|---|---|---|---|---|---|---|
| 11, 2 states | rates from the data | 1 s | 34.87 → 34.87 | 94 % | 1.125, 0.582 | 1.2, 0.6 |
| 11 | poor start (0.05, 5) | 1 s | 5666 → 34.87 | 94 % | the same | |
| 11b, 3 states + dropout | poor start | 3 s | 7708 → 38.23 | 96 % | 0.211, 0.0354, 0.0695, 0.0063 | 0.25, 0.03, 0.08, 0.01 |
| 12, PK + Emax on S0 → S1 | builder defaults (0.08, Emax 1, EC50 2.2) | 35 s | 101 → 50.7 | 96 % | baseline 0.038, S1 → S0 0.154, dropout 0.0028 / 0.0016; Emax 9.1, EC50 18.5 | 0.03, 0.15, 0.004 / 0.002; Emax 5, EC50 3 |
| 12 | poor start (rates × 10, Emax 50, EC50 0.1) | 63 s | 6540 → 50.1 | 96 % | the same rates; Emax / EC50 stay near their start (51, 127): with one dose level only their ratio is determined | |
| 12, app (graph built by clicking, B button) | builder defaults | 26 s | 116 → 50.7 | 96 % | 0.038, Emax 8.7, EC50 25.7, 0.0028, 0.154, 0.0016 | |

- Before this step, the poor start of case 12 ended on the fast-switching ridge: S0 → S1 8.6 /h and S1 → S0 34 /h, with 52 % of the cells inside. Stage (1) removed that.
- Engine fit of case 12 started from the pre-fitted values: −2LL 2505.1 (Laplacian, 45 iterations). Started from the builder's defaults it was 2508.5 (section 12).
- Emax and EC50 stay correlated in the engine too. A second dose level would separate them.
- Times above are from before the optimizer change: with BFGS (see 11c below), case 12 takes 16 s from the defaults and 21 s from the poor start, with the same deviance (50.8 / 51.1).

### 12c. Four states, all reversible (`testing_shiny/11c_markov_4states`)

Data: `sim_markov_4state_rsnlme.csv`, made by `make_sim_markov_4state_dataset.R`.
- Severity 0 / 1 / 2 / 3; 200 subjects observed every day, days 0 to 28; no dropout.
- Start states differ: 60 % in 0, 25 % in 1, 15 % in 2.
- Truth per day: 0→1 0.20, 1→0 0.30, 1→2 0.15, 2→1 0.25, 2→3 0.10, 3→2 0.20, 0→2 0.03 (direct jump), the 5 other transitions 0.
- The builder creates all 12 transitions, so the 5 truly zero rates should come back near 0.

| Run | Start | Time | Deviance | Cells within 2 SE | Rates 0→1, 1→0, 1→2, 2→1, 2→3, 3→2, 0→2 | The 5 zero rates |
|---|---|---|---|---|---|---|
| pre-fit, script | builder defaults (matrix logarithm) | 65 s | 320.7 → 309.7 | 96 % | 0.194, 0.281, 0.136, 0.233, 0.082, 0.187, 0.032 | ≤ 0.01 |
| pre-fit, script | flat (every rate 0.05) | ~70 s | 1973 → 309.9 | 96 % | the same | ≤ 0.01 |
| pre-fit, script | bad (every rate 1) | 83 s | 7631 → 309.3 | 96 % | the same | ≤ 0.01 |
| pre-fit, app (graph built by clicking, B button) | builder defaults | ~60 s | 320.7 → 309.7 | 96 % (111 cells) | the same | ≤ 0.01 |
| engine fit from the bad-start pre-fit | | 12 s | −2LL 7796.20 at iteration 1 = final | | 0.194, 0.281, 0.137, 0.235, 0.083, 0.190, 0.032 | ~0, no SE (at the bound) |
| engine fit, the 4 rates ~0 frozen at 0 | | | −2LL 7796.29 | | the same, CV 6 to 16 %; 2→0 0.0096, CV 78 % (truth 0) | frozen |

What this test found and changed:
1. **Stage 1 with Nelder-Mead stalled in 12 dimensions.** From the bad start, 1→3 and 3→1 ran to 2735 and 11630 /day (74 % inside). Stage 1 (matching the time scale of the data) now uses BFGS, with Nelder-Mead after it, keeping the better. Stage 2 starts with BFGS too. All cases became 2 to 3 times faster, with the same results.
2. **Subjects starting in different states crashed the engine** ("Fortran Exception", even at numIterations=0). The model started everybody in S0 with probability 1, so a subject first seen in state 1 had probability 0 and log(0). The builder now offers "State at time 0" = **Observed at the first record of each subject**, which writes `sequence { S0 = (STATENow == 0) ... }`. The likelihood is then conditional on the first observed state, the standard choice. It is the default when the first states differ between subjects; cases 11, 11b and 12, where everybody starts in the same state, are unchanged.
3. **The pre-fit reached the maximum likelihood.** The engine did not move from it. The rates that go to 0 have no standard error: freeze them at 0, or delete the arrow, after checking that −2LL hardly changes.


---
Written by `testing_shiny/make_case_readme.R` on 2026-12-17.
