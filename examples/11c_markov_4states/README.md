# Case 11c · Markov, 4 states all reversible (12 rates), subjects start in different states: start = observed first state

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A fit + simulation PML
- **Estimation method:** Naive-Pooled

## Files

| File | What it is |
|---|---|
| `11c_markov_4states_test_steps.pptx` | **the PowerPoint to follow**: every click, and what you should see after it |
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

**Open `11c_markov_4states_test_steps.pptx` and follow it slide by slide.** Each step says where to click and what you should see.
The short version is below.

1. Start the app (`PK_workflow_app.R`) and create a new project for this case.
2. Do the steps of `steps.txt`:

```
11c_markov_4states  (data.csv = data_nonmem/sim_markov_4state_rsnlme.csv)

1. Model builder, 'Kind of model' (top): Continuous-time Markov process.
2. As 11 with this data.csv: 4 states 0 1 2 3, all reversible (everybody leaves every state in the data): 'Create the state compartments' makes S0..S3 and 12 transitions (both ways between every pair).
3. 'Add / update the Markov response' (12 initial rates from the matrix logarithm of the observed transitions). Method Naive-Pooled.
4. Truth per day: 0->1 0.20, 1->0 0.30, 1->2 0.15, 2->1 0.25, 2->3 0.10, 3->2 0.20, 0->2 0.03, the 5 other transitions 0.
5. Compare with A_fit.mdl / A_fit_SIMULATION.pml.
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

### 11. Continuous-time Markov process (states, transitions, dropout)

| | |
|---|---|
| Files | `sim_markov_2state_rsnlme.csv`: Awake (1) / Asleep (0), 80 subjects, everybody awake at 0, observed every hour 0-16 h; truth kAwakeAsleep 0.6 /h, kAsleepAwake 1.2 /h. `sim_markov_dropout_rsnlme.csv`: NonResp (0) / Resp (1) / Drop (2), 150 subjects, visits every 2 weeks to week 24, the dropout visit kept (code 2) and nothing after it; truth NonResp->Resp 0.25, Resp->NonResp 0.08, NonResp->Drop 0.03, Resp->Drop 0.01 per week. Columns ID, TIME, STATE. Generator: `make_sim_markov_dataset.R` (exact jump-process simulation) |
| Builder | Library: Start empty. Data: load the file (ID, TIME mapped). Responses: **Markov process**: the column STATE is found, start state = the most frequent first state. Click **Create the state compartments + transitions both ways** (S0, S1 ...; a value nobody leaves in the data, e.g. dropout, becomes ABSORBING: flows into it only). Remove the transitions that cannot happen (Flows tab). Click **Add / update the Markov response**: the initial rates are computed from the data. Or draw the states (amount compartments) and the transitions (first-order flows, or your own rate expression with a drug effect) yourself and choose the compartment of each value |
| Dropout option | Responses > Markov > Dropout: name, code, tick the states it comes from -> a new state with ONE-WAY flows (one rate each), nothing leaves it |
| Initial estimates | the observed transition matrix over the typical time between records -> its matrix logarithm / dt = the rates (if that fails: transitions / time spent in the state). The panel shows observed transition proportions and the predicted ones with the current values (blue) |
| PML for the FIT | the states' deriv() from the flows; `sequence {start state = 1, others 0}`; `covariate(STATENow)` mapped to the SAME column as STATE (the observed state as a number in the model - set automatically in the Data tab); `LL(STATE, log((STATE == 0) * S0 + (STATE == 1) * S1 + ...), doafter = {S0 = (STATENow == 0); ...})`. Start state = the observed one: `(seen_STATE == 1 ? log(...) : 0)`, so the first visit only sets the state and the likelihood starts at the second visit |
| PML for the SIMULATION | (button "PML of the simulation") `real(u_STATE, s_STATE)`; `simulate = {u_STATE = unif(); STATE = <state drawn from the cumulative probabilities>; s_STATE = STATE}`; `doafter = {S0 = (s_STATE == 0); ...}` - the reset uses the DRAWN state, because in a simulation the previous state is not known in advance |
| Estimation | no random effect -> Naive-Pooled (the builder switches; the engine refuses Laplacian without random effects); with random effects on the rates -> Laplacian |
| Markov VPC | Responses > Markov > **Simulate: Markov VPC**: the simulation PML run by the engine (`##SIMARGS`, `simtbl(file=..., obs(STATE), ...)`) on the design of the data; dropped-out subjects get the remaining visits in the dropout state (it is absorbing); plot = proportion of subjects in each state over time, observed vs simulated median and 5-95 %, plus the transition table. In step 3, answer **No** to its standard VPC (it uses the fitted model) |

Engine check (`markov_check/markov_graph_check.R`, `markov_vpc_check.R`, graph -> PML written by the builder):

| Model | initial rates (from the data) | fit (Naive-Pooled) | -2LL | simulated transitions vs observed |
|---|---|---|---|---|
| 2 states | 0.582, 1.12 | kAwakeAsleep 0.582 (CV 8.8 %), kAsleepAwake 1.126 (CV 9.2 %); truth 0.6, 1.2 | 1595.43 | Awake->Asleep 0.275 vs 0.279; Asleep->Awake 0.538 vs 0.539 |
| 3 states + dropout | 0.211, 0.0695, 0.0354, 0.00626 | the same (the initial rates are already the maximum: 1 iteration); truth 0.25, 0.08, 0.03, 0.01 | 1679.51 | all within 0.003; Drop->Drop 1.000 (absorbing) |
| app run (2 states, step 3) | 1.12, 0.582 | kS0S1 1.125 (SE 0.123), kS1S0 0.583 (SE 0.064) | | |

Markov VPC: 100 % of the observed proportions inside the 90 % band for both datasets (2 states, and 3 states with the dropout design completed).

A hand-written check (`markov_check.R`) also showed: the observed variable cannot be used inside the model (compile error "'State' was not declared"), hence the copy covariate; mapping the same column twice (`State=STATE StateNow=STATE`) works.


---
Written by `testing_shiny/make_case_readme.R` on 2026-12-23.
