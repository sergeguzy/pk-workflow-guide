# CHECK 20 - Main workflow of step 3 (QC step script 20_main_workflow.R)
# Data: data/pkpd_effect_cmt_sim/ = the SIMULATED PK/PD example 34 of testing_shiny: its .mdl, its dataset and the .mmdl
#       the Model builder writes for it (independent expected file). Copied to a temporary folder; no fit is run
#       (the route is followed with "do not run now").
# Proves: the ".mdl already exists" route, every question answered with Enter (defaults), writes a .mmdl whose mapping
#         line equals the one of the expected .mmdl of the example (independent), whose model is the .mdl unchanged, whose
#         estimation settings are the default line, with the dataset next to it named without a path; the cores file
#         (.json) and the run file (.bat) written next to it equal the ones built by step 8 for 1 core; the .mmdl parses
#         with Certara.RsNLME::read_mmdl (if installed); the "No model -> Pirana" answer stops the route; the order of the
#         EDA route (exploration -> NCA -> first model -> covariate search -> next responses) is as described.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("20_main_workflow", ".mdl route with default answers on a simulated PK/PD example; .mmdl checked against the expected one")
for (s in sprintf("%s.R", c("00_shared_questions_and_files", "01_dataset_conversion", "02_column_mapping", "03_exploratory_data_analysis",
                            "04_nca", "05_initial_estimates", "06_structural_model", "07_parameter_settings", "08_run_fit", "09_goodness_of_fit",
                            "10_results_and_model_comparison", "11_covariate_search", "12_vpc", "13_final_model", "14_next_response",
                            "15_likelihood_profile", "16_nonparametric", "17_simulation", "18_sequential_fit", "19_nonmem_translation"))) qc_step(s)
qc_step("20_main_workflow.R")
.qa <- character(0); .qasked <- character(0)
.read_line <- function(prompt) { .qasked <<- c(.qasked, prompt); if (length(.qasked) > 300) stop("too many questions (a question repeats)")
  if (length(.qa)) { a <- .qa[1]; .qa <<- .qa[-1]; a } else "" }
P <- qc_data_path("pkpd_effect_cmt_sim")
w <- qc_tmp("route"); owd <- setwd(w)                      # read_mmdl may create (and removes) a folder in the working folder
file.copy(file.path(P, c("pkpd_effect_cmt_emax.mdl", "pkpd_effect_cmt_data.csv")), w, overwrite = TRUE)
Sys.setenv(USERNAME = "consultant", USER = "consultant")    # the .mmdl names its author: no personal name in the expected files
out <- capture.output(f <- have_mdl_path(run_now = FALSE, mdl_path = file.path(w, "pkpd_effect_cmt_emax.mdl"), data_path = file.path(w, "pkpd_effect_cmt_data.csv")))
setwd(owd)
qc_truth("one .mmdl written: <model>_fit.mmdl next to the .mdl", as.numeric(basename(f) == "pkpd_effect_cmt_emax_fit.mmdl" && file.exists(f)), 1, 0)
qc_expect_text("questions asked (all answered with Enter)", .qasked)
mm <- readLines(f)
qc_expect_text(".mmdl written (without the dated description line)", mm[!grepl("^##Description:", mm)])
ex <- readLines(file.path(P, "pkpd_effect_cmt_emax.mmdl"))
mapl <- function(l) gsub("\\s+", " ", trimws(grep("^##MAP", l, value = TRUE)))
pairs <- function(l) strsplit(sub("^##MAP ", "", mapl(l)), " ")[[1]]
# step 3 also maps the optional MDV column of the dataset (MDV=MDV); the Model builder leaves it out: the rest must be equal
qc_truth("MAP = the expected .mmdl of example 34 (Model builder) + MDV=MDV", as.numeric(identical(setdiff(pairs(mm), "MDV=MDV"), pairs(ex)) && "MDV=MDV" %in% pairs(mm)), 1, 0, note = mapl(mm))
i <- which(mm == "##MODEL"); j <- which(mm == "##ESTARGS")
qc_truth("MODEL section = the .mdl unchanged", as.numeric(identical(mm[(i + 1):(j - 2)], readLines(file.path(w, "pkpd_effect_cmt_emax.mdl")))), 1, 0)
qc_truth("hand: ESTARGS = the default line of step 8",
         as.numeric(identical(mm[j + 1], "sort=FALSE method=FOCE-ELS numIterations=1000 ODE=MatrixExponent stdErr=Fisher-Score fastOptimization=TRUE isCentralDiffStdErr=TRUE stepSizeStdErr=0.01 numIntegratePtsAGQ=1")), 1, 0)
qc_truth("dataset next to the .mmdl: named without a path", as.numeric(identical(grep("^##DATA", mm, value = TRUE), "##DATA pkpd_effect_cmt_data.csv")), 1, 0)
qc_truth("cores file and run file = step 8 for 1 core, no MPI",
         as.numeric(c(identical(readLines(file.path(w, "pkpd_effect_cmt_emax_fit_nlme_host.json")), host_json_lines(1L, "None")),
                      identical(readLines(file.path(w, "RUN_pkpd_effect_cmt_emax_fit.bat")), run_bat_lines("pkpd_effect_cmt_emax_fit.mmdl", "pkpd_effect_cmt_emax_fit_nlme_host.json", 1L, FALSE)))), c(1, 1), 0)
if (qc_needs("Certara.RsNLME"))
  qc_truth("Certara.RsNLME::read_mmdl parses the .mmdl (printed OK)", as.numeric(any(grepl("OK - the metamodel parses", out))), 1, 0)
qc_truth("no folder left in the working folder by the validation", as.numeric(!dir.exists(file.path(w, "pkpd_effect_cmt_emax_fit"))), 1, 0)
# the "no model" route: Pirana
.qa <- "2"; r <- no_mdl_route()
qc_truth("no .mdl, answer Pirana -> the route stops ('pirana')", as.numeric(identical(r$route, "pirana")), 1, 0)
# order of the EDA route
b <- paste(deparse(run_eda), collapse = "\n")
pos <- vapply(c("eda_setup(", "run_nca(", "run_first_model(", "run_scm(", "run_next_responses("), function(k) regexpr(k, b, fixed = TRUE)[1], 0)
qc_truth("EDA route calls exploration, NCA, first model, covariate search, next responses in this order",
         as.numeric(c(all(pos > 0), !is.unsorted(pos))), c(1, 1), 0, note = paste(names(pos), pos, collapse = " "))
qc_end()