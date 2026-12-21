###############################################################################################
#  RUN_ALL_STEPS.R - runs the workflow from the separate step scripts (same questions as the app)
#
#  RStudio: open this file and click Source. Answer in the Console.
#  To repeat a finished analysis WITHOUT questions: put its step3_rerun_all_answers.R (written by the app in the
#  models folder of the project) in ANSWERS_FILE. Work on a COPY of the project: results are written next to the data.
###############################################################################################
ANSWERS_FILE <- ""        # for example "C:/my_copy/models_data_01/step3_rerun_all_answers.R"

.qc_here <- local({
  f <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (is.null(f)) f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1]
  if (is.na(f) && requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) f <- rstudioapi::getSourceEditorContext()$path
  if (length(f) && !is.na(f) && nzchar(f)) dirname(normalizePath(f, winslash = "/")) else getwd() })

# the scripts only DEFINE the functions of each step; nothing starts before the last line of this file
options(step3.no_autorun = TRUE)
for (f in c(
  "00_shared_questions_and_files.R",
  "02_column_mapping.R",
  "03_exploratory_data_analysis.R",
  "04_nca.R",
  "05_initial_estimates.R",
  "06_structural_model.R",
  "07_parameter_settings.R",
  "08_run_fit.R",
  "09_goodness_of_fit.R",
  "10_results_and_model_comparison.R",
  "11_covariate_search.R",
  "12_vpc.R",
  "13_final_model.R",
  "14_next_response.R",
  "15_likelihood_profile.R",
  "16_nonparametric.R",
  "17_simulation.R",
  "18_sequential_fit.R",
  "19_nonmem_translation.R",
  "20_main_workflow.R"
)) {
  cat("reading", f, "\n"); source(file.path(.qc_here, f), encoding = "UTF-8") }
options(step3.no_autorun = NULL)

if (nzchar(ANSWERS_FILE)) {      # only the vector 'answers' is taken from that file
  .qc_e <- Filter(function(z) is.call(z) && identical(z[[1]], as.name("<-")) && identical(z[[2]], as.name("answers")), as.list(parse(ANSWERS_FILE, encoding = "UTF-8")))
  options(step3.answers = eval(.qc_e[[1]][[3]])) }
make_mmdl()   # KEEP AS THE LAST LINE
