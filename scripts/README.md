# QC of the PK workflow: one R script per step

Each script holds the code of one step, copied word for word from the app. The top of each script says what the step does,
what goes in, what comes out and what to check.

## The quickest checks

- **One step script:** open `QC_ONE_STEP.R`, set `STEP <- "05"` (the number of the script), click Source. The last line must say 0 FAIL.
- **Your own model run:** the app puts `QC_THIS_RUN.R` in the folder of every run. Open it there, click Source: it computes the starting
  values, likelihoods, p-values, covariate decisions and the final table again, without the app, and writes `QC_RESULT.html`.

## How to use it

1. Run `CHECK_SAME_AS_APP.R` first. It must end with `OK`: the scripts are the code of the app, nothing changed.
   It needs the original scripts: when this folder was sent alone, set `APP_FOLDER` to the PK_workflow folder of the app.
2. Read the script of the step you review, and do the check of the table below.
3. To run the steps, Source `RUN_ALL_STEPS.R` and answer the questions. To repeat a finished analysis without questions,
   put its `step3_rerun_all_answers.R` in `ANSWERS_FILE` (work on a copy of the project).
4. Fill in `QC_SIGN_OFF.csv`.
5. To reproduce every step on simulated example data and compare with the expected results, Source `reproduce/RUN_ALL_CHECKS.R` (see `reproduce/README.md`).

Scripts 00 and 02 to 20 work together: they only define functions, so running one of them alone shows no result.
Scripts 30 to 46 are the Model builder (tab 4). They also only define functions; the app runs them, `RUN_ALL_STEPS.R` does not.
Scripts 01, 21 and 22 run on their own. Fits and VPCs need the NLME engine and Certara.RsNLME; EDA and NCA do not.

## The steps

| Step | Script | What it is | What to check | Lines | Code last changed |
|---|---|---|---|---|---|
| 00 | `00_shared_questions_and_files.R` | Shared tools: questions, answers, files | A saved answer is reused only when its question is unchanged (function .read_line) | 570 | 2026-12-21 |
| 01 | `01_dataset_conversion.R` | Dataset: NONMEM layout to RsNLME layout | Number of subjects, doses and observations before and after the conversion | 1,055 | 2026-12-24 |
| 02 | `02_column_mapping.R` | Column mapping: the dataset columns the model uses | ID, time, dose and observation columns; units; covariates | 411 | 2026-12-21 |
| 03 | `03_exploratory_data_analysis.R` | Exploratory data analysis (EDA) | N, mean, SD, median recomputed for one time point; records left out (missing, MDV = 1) | 463 | 2026-12-24 |
| 04 | `04_nca.R` | Non-compartmental analysis (NCA) | One subject recomputed by hand or in Phoenix (functions nca_auc and nca_one): AUC rule, points of the terminal slope | 298 | 2026-12-24 |
| 05 | `05_initial_estimates.R` | Initial estimates | The predicted curve against the known 1 / 2 / 3 compartment solutions (functions fm_pred, fm_pred_abs, fm_pred_iv) | 1,681 | 2026-12-24 |
| 06 | `06_structural_model.R` | Structural model: compartments, absorption, elimination, residual error | The PML code written for each model (function fm_mdl_lines); the order of the tests (function run_first_model) | 1,171 | 2026-12-24 |
| 07 | `07_parameter_settings.R` | Parameter settings: fixed effects, random effects, omega matrix | The fixef() and ranef() lines of the model file against the choices made | 245 | 2026-12-21 |
| 08 | `08_run_fit.R` | Fit of the model with the NLME engine (Certara.RsNLME) | Estimation method, iterations, standard error method and return code of the run | 463 | 2026-12-23 |
| 09 | `09_goodness_of_fit.R` | Goodness-of-fit plots (GOF) | The columns plotted (DV, PRED, IPRED, CWRES) against residuals.csv | 124 | 2026-12-21 |
| 10 | `10_results_and_model_comparison.R` | Parameter estimates and comparison of models | LRT: difference in -2LL, degrees of freedom, p-value recomputed with pchisq (functions fm_lrt, fm_nested, fm_best) | 266 | 2026-12-24 |
| 11 | `11_covariate_search.R` | Stepwise covariate search (SCM) | The p-value limits (SCM_FWD, SCM_BWD) and each decision of scm_log.csv | 411 | 2026-12-23 |
| 12 | `12_vpc.R` | Visual predictive check (VPC) | Number of replicates, seed, strata, percentiles, time bins | 615 | 2026-12-21 |
| 13 | `13_final_model.R` | Final model folder | The estimates of FINAL_MODEL/ are those of the chosen fit folder | 88 | 2026-12-21 |
| 14 | `14_next_response.R` | Another response (for example a metabolite) | Which parameters are fixed and which are estimated again | 393 | 2026-12-21 |
| 15 | `15_likelihood_profile.R` | Likelihood profile | The -2LL limit used for the confidence level | 143 | 2026-12-21 |
| 16 | `16_nonparametric.R` | Nonparametric step | The support point probabilities add up to 1 | 101 | 2026-12-21 |
| 17 | `17_simulation.R` | Simulation of new dosing regimens | Doses, intervals, number of subjects, variability included or not (design.csv) | 228 | 2026-12-21 |
| 18 | `18_sequential_fit.R` | Sequential fit of several responses | What each stage estimates and what it takes from the stage before | 337 | 2026-12-21 |
| 19 | `19_nonmem_translation.R` | Translation NONMEM to RsNLME and back | Every E, U and W line of the translation report | 1,322 | 2026-12-23 |
| 20 | `20_main_workflow.R` | The order of the steps | The order of the steps (functions run_eda and have_mdl_path) | 400 | 2026-12-24 |
| 21 | `21_run_a_model_file.R` | Stand-alone: run an existing .mmdl | Estimation settings and cores | 358 | 2026-12-21 |
| 22 | `22_gof_and_vpc_of_a_fit.R` | Stand-alone: GOF and VPC of an existing fit | Settings at the top of the script: replicates, seed, percentiles | 527 | 2026-12-21 |
| 23 | `23_categorical_data_analysis.R` | Ordered categorical data: exploratory analysis | The proportions of one stratum recomputed by hand | 426 | 2026-12-24 |
| 24 | `24_mixture_model.R` | Mixture model (sub-populations), EM algorithm in R | The simulated example 66 against its true parameters | 354 | 2026-12-21 |
| 25 | `25_bioequivalence_and_sampling_design.R` | Bioequivalence and optimal sampling times | The 90 % confidence interval of examples 73 and 74 | 447 | 2026-12-21 |
| 26 | `26_report.R` | Report of the analysis | The numbers of the report against the fit folders | 1,183 | 2026-12-22 |
| 27 | `27_submission_package.R` | Submission package | The files of the package against the files of the project | 521 | 2026-12-21 |
| 28 | `28_data_tools.R` | Data tools: from raw files to the dataset of the model | Run the R script of the recipe and compare its csv with the one of the app | 1,170 | 2026-12-24 |
| 29 | `29_trial_simulation.R` | Trial simulation: covariates (step 1), model (step 2), design and simulated trial (step 3), clinical endpoint and probability of success (step 4), adverse events and safety (step 5), dropout (step 6), enrollment across sites (step 7) | Run the R script of the simulation and compare its csv with the one of the app | 1,586 | 2026-12-24 |
| 30 | `30_builder_model_description.R` | Model builder: how a drawn model is stored | The kinds of flow and their equations (top of the script) | 225 | 2026-12-23 |
| 31 | `31_builder_categorical_irt_count.R` | Model builder: categorical, item response and count responses | The formula of each distribution and drug effect | 288 | 2026-12-21 |
| 32 | `32_builder_time_to_event_and_markov.R` | Model builder: time-to-event and Markov responses | Hazard and likelihood formulas; the transitions allowed | 402 | 2026-12-23 |
| 33 | `33_builder_pml_code.R` | Model builder: from the drawing to the PML code | The PML of a known model (function mg_pml); errors and warnings (function mg_check); a drawing is made from a text only when both give the same equations (function mg_same_pml) | 747 | 2026-12-24 |
| 34 | `34_builder_covariates_bootstrap_scenarios.R` | Model builder: covariate search, bootstrap, profile, simulation, scenarios | p-value limits; number of bootstrap replicates and how many converged | 277 | 2026-12-24 |
| 35 | `35_builder_automatic_pk.R` | Model builder: automatic PK route | The decision at each stage: -2LL, degrees of freedom, p-value | 692 | 2026-12-24 |
| 36 | `36_builder_quick_nca_and_pd_models.R` | Model builder: quick NCA, PD models, average PK | CL and V against script 04; the indirect response equations | 275 | 2026-12-22 |
| 37 | `37_builder_automatic_categorical.R` | Model builder: automatic route, categorical data | Starting values against final estimates; the VPC proportions | 152 | 2026-12-21 |
| 38 | `38_builder_automatic_count.R` | Model builder: automatic route, count data | The rates of one group; the choice between count models | 223 | 2026-12-21 |
| 39 | `39_builder_automatic_markov.R` | Model builder: automatic route, Markov data | The observed transition table recomputed for one group | 237 | 2026-12-23 |
| 40 | `40_builder_automatic_time_to_event.R` | Model builder: automatic route, time to event | The Kaplan-Meier curve of one group; how censoring is coded | 197 | 2026-12-21 |
| 41 | `41_builder_automatic_pkpd.R` | Model builder: automatic route, PK/PD | Which PK parameters are fixed in the sequential fit | 313 | 2026-12-24 |
| 42 | `42_builder_diagram.R` | Model builder: the picture of the model | The diagram shows every compartment and flow of the PML | 206 | 2026-12-23 |
| 43 | `43_builder_library.R` | Model builder: the built-in models of the library | The structure and starting values of the models you use | 293 | 2026-12-24 |
| 44 | `44_builder_data_and_mapping.R` | Model builder: files, dataset, mapping, results of a fit | The mapping proposed for each column (function mb_auto_map) | 620 | 2026-12-24 |
| 45 | `45_builder_screen.R` | Model builder: the screen | Default values shown on the screen | 808 | 2026-12-24 |
| 46 | `46_builder_actions.R` | Model builder: what each button does | The .mmdl written for a run: ##DATA, ##MAP, ##MODEL, ##ESTARGS | 3,553 | 2026-12-24 |
| 47 | `47_builder_starting_value_search.R` | Model builder: search of the starting values, automatic route of my list | One -2LL recomputed by hand (function mg_scout_pred); the rule of the quality (function mg_scout_fit) | 487 | 2026-12-24 |

## Not in this folder

- The installer (`step1_INSTALL_mmdl_tools.bat`) and the screens of the app (`app.R`, `projects.R`, `my_work.R`, `mixture_tab.R`, `be_design_tabs.R`; the data tools are script 28).
- The NLME engine and Certara.RsNLME, which are separate products.

These files are written by `06_shiny_app/make_qc_scripts.R` at each build of the app. Do not edit them here.
