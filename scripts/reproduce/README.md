# Reproduce every step on example data

This folder lets a reviewer (for example a sponsor's QC team) run each step of the workflow on **simulated example
data** and compare the results with the **expected results**, which the app produced when this version was built.

## How to run it

1. Unzip the QC scripts (this `reproduce` folder must stay inside the folder of the step scripts `00_...R` to `46_...R`).
2. In R or RStudio, open `RUN_ALL_CHECKS.R` and click **Source**, or run `Rscript RUN_ALL_CHECKS.R`.
   Nothing is installed or changed. Each check runs in its own R session and takes a few seconds.
3. Read the summary in the console, or open `results/REPORT.html`. There is one line per item, with the result
   **PASS**, **FAIL** or **SKIP**.

To run only some steps, set `ONLY <- c("04_nca", "28_data_tools")` at the top of `RUN_ALL_CHECKS.R`.
To run one check on its own, open its file in `checks/` and Source it.

## What each file is

| File | What it is |
|---|---|
| `checks/NN_<step>.R` | The check of step script `NN_<step>.R`. Its first lines say which data it uses and what it proves. |
| `data/` | The simulated example datasets (no real patient data). |
| `expected/` | The expected results, as csv or text files that open in Excel or a text editor. |
| `results/` | The report of the check run made at the build: `REPORT.html`, `REPORT.csv`, `LOG.txt`. Your own run writes here too. |
| `qc_framework.R` | The small set of comparison functions that every check uses. |
| `EXPECTED_CHANGES.txt` | The history: at which build which expected result was new or changed. |

## What PASS means

There are two kinds of items:

- **Reproduced:** the step's functions, run on your computer, give the same numbers as the expected results, and
  exactly the same text (model code, tables). Numbers may differ by at most 1 part in a million, because different
  computers round the last digits differently.
- **Independent truth** (items starting with `hand:` or `truth:`): the result agrees with something computed without
  the app's code. Examples are a hand calculation, a closed-form solution, the true parameters of the simulation, or
  a model file written independently.

**SKIP** means that the item needs something not installed on your computer, such as the Certara NLME engine. The
note names what is missing.

Fits themselves (NLME estimation) are not rerun here. The fit steps are checked on stored fit results: reading them,
the tables, the comparisons, the plots' data. To repeat a whole analysis, use `RUN_ALL_STEPS.R` in the parent folder.

These files are written again by the app at each build. Do not edit them here.