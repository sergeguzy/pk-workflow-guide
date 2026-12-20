# Case 63 · covariate search audit

Everything needed to test this case is in this folder. Nothing else has to be opened.

## Files

| File | What it is |
|---|---|
| `pictures` |  |
| `prepare.ps1` |  |
| `README.md` | this file |
| `steps.txt` | what to click, in order (short form) |
| `WALKTHROUGH.docx` |  |
| `WALKTHROUGH.html` |  |
| `WALKTHROUGH.md` |  |

## How to test

No PowerPoint yet for this case: follow `steps.txt` (below).

1. Start the app (`PK_workflow_app.R`) and open the ready test project of this case (window "Which project?", search `test_` + the case number, "Open the selected project"); it holds a copy of this folder in `case_files`.
2. Do the steps of `steps.txt`:

```
63_covariate_search_audit - does the covariate search prove what it says?
=========================================================================

What this example shows
-----------------------
A stepwise covariate search writes one row per fit into scm_log.csv. The rows look like a
result, but a row only means something if the fit behind it really estimated the relation,
and if the next step really started from the fit that was chosen. The Report tab reads the
rows, the fit folders they name and the settings of the search, and answers 13 questions.

This example FITS NOTHING. It uses a search that is already finished, so it takes a few seconds.

Before you start
----------------
Run prepare.ps1 once: it copies a finished covariate search into the demo workflow folder
(C:\pkws\shiny_demo_home\example_search). With your own work you skip this: the search is
already under the project folder the Report tab offers.

The clicks
----------
 1. Open tab "5  Report".
 2. In "or another folder (paste its path)" paste
        C:\pkws\shiny_demo_home\example_search\PK_1_compartment_oral
    (or choose your own project in "Project folder (the runs of ...)").
 3. Click "Find the runs".
    -> The model development table fills: every fit of the analysis, the fits of the search
       included.
 4. Click "Check the covariate search".
    -> The app says how many checks passed, how many did not, how many points are worth a
       sentence in the report, and which relations the search kept.
 5. Click "Show the findings".
    -> One row per question, with the answer in words. If a check marked rows of the search,
       they are listed underneath with the reason.

The 13 questions
----------------
  1  Every candidate fit finished
  2  Every -2LL in the log is the one in its fit folder
  3  No candidate fit ended with a minimization problem
  4  Every p-value matches its drop in -2LL and its df
  5  Every test added or removed at least one parameter
  6  No -2LL moved the wrong way
  7  Every candidate changed the -2LL
  8  The chain of steps is unbroken
  9  Every forward step tested every relation still outside the model
 10  Every decision follows the stated criterion
 11  No decision sits on the edge of the criterion
 12  A relation held out of the search is held at "no effect"
 13  The final model holds exactly the relations the trail kept

What the three results mean
---------------------------
 pass     the check holds for every row of the search
 look     it holds, but a reviewer will ask about it: write a sentence in the report
 PROBLEM  the trail does not support what the table says: fix it before reporting

Check 12 is the one that catches the classic mistake. A relation can be kept out of a search
by freezing its effect - but "off" only means "no effect" when the frozen value is 0. A weight
effect frozen at 1 on a volume, or 0.75 on a clearance, is allometric scaling carried by every
model of the search, the base model included. The check makes you say so in the report.

Where it ends up
----------------
The same table goes into section 6.3 of the full report (Tab 5 -> "Create full report"),
with the rows a check marked and why.

Expected result of this example
-------------------------------
One search, 29 candidate fits, forward p < 0.05 and backward p > 0.01, the model keeping
Cl-CRCL, V-WT and Cl-WT, and all 13 checks "pass".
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

---
Written by `testing_shiny/make_case_readme.R` on 2026-12-19.
