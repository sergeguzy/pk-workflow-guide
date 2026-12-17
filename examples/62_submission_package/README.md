# Case 62 · submission package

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
62_submission_package - the FDA submission package of a finished analysis
=========================================================================

What this example shows
-----------------------
The folder a sponsor sends to an agency: the analysis dataset in SAS XPORT format, the model
files that were run, a listing of every run, a program a reviewer runs to fit them again, and
two documents (what every column of the dataset is, and what is in the package).

This example FITS NOTHING. It uses runs that are already finished, so it takes a few seconds.

Before you start
----------------
Run prepare.ps1 once: it copies the finished example runs into the demo workflow folder
(C:\pkws\shiny_demo_home\example_runs). With your own work you skip this: your runs are
already in the "Project folder" list of the Report tab.

The clicks
----------
 1. Open tab "5  Report".
 2. In "or another folder (paste its path)" paste
        C:\pkws\shiny_demo_home\example_runs\models_rsnlme_dataset_01
    (or choose your own project in "Project folder (the runs of ...)").
 3. Click "Find the runs".
    -> The model development table fills: one row per fit, with -2LL, AIC, the change from the
       run it was made from, and the decision in words.
 4. Look at the Role column: one run says Base and one says Final. These two go in the package.
    To change them, double-click the Role cell and type Base or Final.
 5. In the sidebar, fill in Compound, Study and Author. They are written into the package
    documents.
 6. Click "Build the FDA submission package".
    -> The app writes SUBMISSION_<date_time> next to the runs and says what is in it.
 7. Click "Show the checks".
    -> One row per model. The last column must say TRUE for every row:
         model_code_identical  the model file in the package is the model that was run
         data_identical        the doses, observations and covariates the package model reads
                               from the package dataset are the records the run itself read
 8. Click "Open the folder" to look at what was written, or "Open the reviewer's guide".

What is written
---------------
SUBMISSION_<date_time>/
  README_FIRST.txt                       what this folder is, and what was not done
  check-report.csv                       the sponsor's own check (NOT submitted)
  m5/datasets/<stem>/analysis/legacy/
    datasets/  <stem>.xpt                the analysis dataset, SAS XPORT version 5
               define.docx / .html       every variable: name, label, type, values, missing
               reviewers-guide.docx/.html what is in the package and how to run it
    programs/  <model>-mmdl.txt          the model file that was run, with the package column names
               <model>-listing.txt       the results of the run (the counterpart of a NONMEM .lst)
               <stem>-run.r              the program a reviewer runs to fit the models again

What is checked
---------------
- the dataset is read back out of the XPORT file and compared value by value with what went in;
- the model code (## MODEL block) in the package is identical to the model code that was run;
- the records each package model reads through its ## MAP are identical to the records the run
  read (the engine's own copy of the data, data1.txt, in the fit folder).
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
Written by `testing_shiny/make_case_readme.R` on 2026-12-17.
