# Case 08 · action code: dose counter (dobefore), urine emptied (doafter)

Everything needed to test this case is in this folder. Nothing else has to be opened.

- **Variants (expected files):** A
- **Estimation method:** FOCE-ELS

## Files

| File | What it is |
|---|---|
| `08_dobefore_doafter_test_steps.pptx` | **the PowerPoint to follow**: every click, and what you should see after it |
| `A_urine_counter.mdl` | expected PML: what the graph must write, before the initial estimates |
| `A_urine_counter.mmdl` | expected .mmdl: the PML + ##DATA, ##MAP, ##COLDEF, ##TABLES, ##ESTARGS (what Save writes next to the .mdl) |
| `data.csv` | the dataset to load in the app (simulated, known true values) |
| `pictures` |  |
| `README.md` | this file |
| `steps.txt` | what to click, in order (short form) |
| `WALKTHROUGH.docx` |  |
| `WALKTHROUGH.html` |  |
| `WALKTHROUGH.md` |  |

`slides_img/` holds the diagram of the model used in the PowerPoint.

## How to test

**Open `08_dobefore_doafter_test_steps.pptx` and follow it slide by slide.** Each step says where to click and what you should see.
The short version is below.

1. Start the app (`PK_workflow_app.R`) and create a new project for this case.
2. Do the steps of `steps.txt`:

```
08_dobefore_doafter  (data.csv = data_nonmem/sim_1cmt_oral_urine_doafter_rsnlme.csv)

1. Library: Start empty. Compartments: Aa (amount), A1 (volume V), Ae (amount, urine).
2. Flows: Aa -> A1 first-order (Ka); A1 -> Ae clearance, parameter name Clr; A1 -> elimination 'your own expression': Clnr * (1 + Ind * (nDose > 1)) * C.
3. Doses: Aa; 'Action code at each dose', Before each dose: nDose = nDose + 1.
4. Responses: CObs = C (proportional); AeObs = Ae (proportional), After each observation: Ae = 0.
5. Data: id = ID, time = TIME, Aa = AMT, CObs = CONC, AeObs = UAE.
6. Compare with A_urine_counter.mdl.
```

3. Compare the PML of the app with the expected `.mdl`: identical before the initial estimates
   (the initial estimates change only the numbers in `fixef()` / `ranef()`).
4. Save the model, then compare the saved `.mdl`. A saved `.mdl` has one extra line, `# mg_model {...}` (the diagram), left out below.
   From this folder in PowerShell (no output = identical):

```powershell
Compare-Object (Get-Content .\A_urine_counter.mdl) ((Get-Content "<project folder>\model_builder\<your model name>.mdl") -notmatch '# mg_model ')
```

5. In the saved `.mmdl`, `##MAP`, `##COLDEF`, `##MODEL` and `##TABLES` must match the expected `.mmdl`.
   `##Author`, `##Description` and the extra `##ESTARGS` options (ODE solver, standard errors, fast optimization, sort) may differ.
6. Then the initial estimates, the fit and the VPC; compare with the results below.

The project folder is `Documents\PK_workflow\projects\<project name>` (names are cut to 15 characters).

## The dataset, the true model and the expected results

From the testing guide (`data_nonmem/TESTING_GUIDE_categorical_count_tte_joint.md`):

### 8. Action code: dobefore / doafter on dose points and observations

| | |
|---|---|
| File | `sim_1cmt_oral_urine_doafter_rsnlme.csv` (generator: `make_sim_urine_doafter_dataset.R`) |
| Design | 40 subjects, 100 mg orally at 0, 24 and 48 h; plasma at 1, 2, 4, 8, 24, 49, 50, 52, 56, 72 h; urine collected over 0-4, 4-8, 8-12, 12-24, 24-48, 48-52, 52-56, 56-60, 60-72 h (amount of each interval, recorded at its end) |
| Columns | CONC = plasma concentration (mg/L); UAE = amount in the urine of the interval (mg) |
| True model | 1 compartment oral, Ka 1, V 30; renal clearance Clr 2 into the urine compartment Ae; non-renal clearance Clnr 3, induced from the 2nd dose: Clnr x (1 + Ind), Ind 0.5; 25 % CV on V, Clr, Clnr; 10 % proportional errors |

Build it graphically:
1. **Compartments**: Aa (amount), A1 (volume V), Ae (amount, the urine).
2. **Flows**: Aa -> A1 first-order (Ka); A1 -> Ae clearance, parameter name Clr; A1 -> elimination "your own expression":
   `Clnr * (1 + Ind * (nDose > 1)) * C`.
3. **Doses**: Aa; open "Action code at each dose", Before each dose: `nDose = nDose + 1`.
4. **Responses**: CObs = C (proportional); AeObs = Ae (proportional), After each observation: `Ae = 0`.
5. **Expressions tab**: nDose is listed under "Variables of the action code" (starts at 0).
6. **Data tab**: CObs = CONC, AeObs = UAE.

PML written (the parts that matter):
```
deriv(Ae = Clr * C)
real(nDose)
sequence {
    nDose = 0
}
dosepoint(Aa, dobefore = {nDose = nDose + 1})
observe(AeObs = Ae * (1 + AeEps), doafter = {Ae = 0})
```

Engine check (`doafter_check/doafter_check.R`, FOCE-ELS):

| Builder model | -2LL | Ka | V | Clr | Clnr | Ind |
|---|---|---|---|---|---|---|
| dobefore counter + urine doafter | 473.96 | 1.002 | 30.44 | 1.958 | 3.022 | 0.498 |
| without the urine doafter (urine read as cumulative: wrong) | 2438.33 | 1.028 | 30.59 | 0.541 | 4.481 | 0.347 |
| counter in doafter of the dose instead of dobefore | 473.96 (identical: the dose goes into the depot) | | | | | |
| truth | | 1 | 30 | 2 | 3 | 0.5 |

The live curve of the initial estimates: a model with dobefore, observation action code or a new variable is drawn by the NLME
engine (a few seconds), not by the fast R curve; a dose doafter that only resets a compartment stays on the fast R curve.


---
Written by `testing_shiny/make_case_readme.R` on 2026-12-23.
