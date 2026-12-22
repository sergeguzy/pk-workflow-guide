# PK workflow - user guide

**Open the user guide: [https://sergeguzy.github.io/pk-workflow-guide/](https://sergeguzy.github.io/pk-workflow-guide/)**

Free and open to everyone: no account, no login, no Certara access needed. It works in any web browser, also on a phone.

## What is in it

- **The user guide**, chapter by chapter, for the PK workflow app: installation, projects, the dataset, the
  exploration and the NCA, the graphical Model builder, initial estimates, the automatic model development,
  the fit, goodness of fit, VPC, covariate search and the report.
- **A tutorial**: a complete population PK analysis, step by step.
- **75 worked examples**, one per feature or type of data (PK, PK/PD, categorical, count, time to event,
  Markov ...). Each has a simulated dataset with known true values, the expected model files, the clicks in order
  and a walkthrough with pictures of the app. The red arrows are numbered in the order of the clicks. Each example
  can be downloaded as a zip.
- **Demo movies** of the app at work.
- **The R scripts of the steps** (47), for quality control. All rights reserved: to read and check, not to copy or redistribute.

## How to get there

1. Open **https://sergeguzy.github.io/pk-workflow-guide/** in your browser. Bookmark it: it always shows the latest version of the guide.
2. Or, from the app: click **User guide** at the top right. It opens the same pages.
3. Or, in `PK_workflow_app.R`: the address is written in the comment at the top of the file.

In the guide:
- start with **Home**, then **Tutorial**;
- the left column lists every chapter;
- the search box finds a word in all chapters and examples.

## The app itself

The app is one R file, `PK_workflow_app.R`. You receive it from its owner; that file is not in this repository.
Open it in RStudio and click **Source**: it installs what it needs and opens in your browser.
It needs R, RStudio, and the Certara NLME engine with Certara.RsNLME (your own Certara licence).

This repository holds the pages of the guide, the example files (simulated data) and the step scripts for QC. The guide is rebuilt
from the app at every new version. This is guide version 1.60.
