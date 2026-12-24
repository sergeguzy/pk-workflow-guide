###############################################################################################
#  CHECK_SAME_AS_APP.R - proves that the step scripts hold exactly the code the app runs
#
#  The pieces of the scripts that were cut are put back in order and compared line by line with the original; the scripts copied
#  whole are compared too. No package needed. APP_FOLDER = the folder with the original scripts.
###############################################################################################
APP_FOLDER <- ""          # "" = the folder above this one; or the unpacked PK_workflow folder of the app

local({
  f <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (is.null(f)) f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1]
  if (is.na(f) && requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) f <- rstudioapi::getSourceEditorContext()$path
  here <- if (length(f) && !is.na(f) && nzchar(f)) dirname(normalizePath(f, winslash = "/")) else getwd()
  app <- if (nzchar(APP_FOLDER)) APP_FOLDER else dirname(here)
  rd <- function(f) readLines(f, warn = FALSE, encoding = "UTF-8")
  orig <- function(f) { x <- file.path(app, c(f, basename(f), file.path("06_shiny_app", basename(f)))); x <- x[file.exists(x)]; if (length(x)) rd(x[1]) }
  P <- list()
  for (f in c("00_shared_questions_and_files.R",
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
              "20_main_workflow.R",
              "30_builder_model_description.R",
              "31_builder_categorical_irt_count.R",
              "32_builder_time_to_event_and_markov.R",
              "33_builder_pml_code.R",
              "34_builder_covariates_bootstrap_scenarios.R",
              "35_builder_automatic_pk.R",
              "36_builder_quick_nca_and_pd_models.R",
              "37_builder_automatic_categorical.R",
              "38_builder_automatic_count.R",
              "39_builder_automatic_markov.R",
              "40_builder_automatic_time_to_event.R",
              "41_builder_automatic_pkpd.R",
              "42_builder_diagram.R",
              "43_builder_library.R",
              "44_builder_data_and_mapping.R",
              "45_builder_screen.R",
              "46_builder_actions.R",
              "47_builder_starting_value_search.R")) {
    l <- rd(file.path(here, f)); a <- grep("^#>>> QC piece ", l); b <- grep("^#<<< QC piece ", l)
    for (i in seq_along(a)) P[[substr(l[a[i]], 15, 17)]] <- l[seq_len(b[i] - a[i] - 1L) + a[i]] }
  piece <- function(k) { q <- P[startsWith(names(P), k)]; unlist(q[order(names(q))], use.names = FALSE) }
  res <- NULL
  res <- rbind(res, data.frame(script = "step3_make_mmdl_from_mdl.R (all pieces)", same = identical(piece("S"), orig("03_mdl_to_mmdl/step3_make_mmdl_from_mdl.R"))))
  res <- rbind(res, data.frame(script = "model_graph.R (all pieces)", same = identical(piece("G"), orig("06_shiny_app/model_graph.R"))))
  res <- rbind(res, data.frame(script = "model_builder.R (all pieces)", same = identical(piece("B"), orig("06_shiny_app/model_builder.R"))))
  W <- c("01_dataset_conversion.R" = "02_nonmem_to_rsnlme/step2_nonmem_to_rsnlme_dataset.R",
         "21_run_a_model_file.R" = "04_run_mmdl/step4_run_mmdl.R",
         "22_gof_and_vpc_of_a_fit.R" = "05_gof_vpc/step5_gof_vpc.R",
         "23_categorical_data_analysis.R" = "06_shiny_app/cat_eda.R",
         "24_mixture_model.R" = "07_mixture/pk_mixture_em.R",
         "25_bioequivalence_and_sampling_design.R" = "08_be_design/pk_design_engine.R",
         "26_report.R" = "06_shiny_app/pk_report.R",
         "27_submission_package.R" = "06_shiny_app/pk_submission.R",
         "28_data_tools.R" = "06_shiny_app/data_tools.R",
         "29_trial_simulation.R" = "06_shiny_app/trial_sim.R")
  for (f in names(W)) { l <- rd(file.path(here, f)); a <- grep("^#>>> QC whole file", l)[1]; b <- utils::tail(grep("^#<<< QC whole file", l), 1)
    res <- rbind(res, data.frame(script = f, same = identical(l[seq_len(b - a - 1L) + a], orig(W[[f]])))) }
  print(res, right = FALSE, row.names = FALSE)
  if (all(res$same)) cat("\nOK: the step scripts are identical to the code of the app.\n") else {
    cat("\nDIFFERENT: see same = FALSE above (or an original script was not found in ", app, ").\n", sep = "")
    if (!interactive()) quit(status = 1) }
})
