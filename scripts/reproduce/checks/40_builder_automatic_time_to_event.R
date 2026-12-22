# CHECK 40 - Model builder: automatic route, time to event (QC step script 40_builder_automatic_time_to_event.R)
# Data: data/sim_auto_tte_dose_weib_rsnlme.csv (simulated: one event per subject, Weibull hazard lowered by the dose;
#       testing_shiny example 54).
# Proves: the automatic time-to-event route, run on example 54 (column EVENT, driven by the column DOSE, 'Inhibition', strata
#         DOSE, random effect 'Let the app decide'), gives the documented step 1 (250 subjects, 241 events, median follow-up
#         33.5, crude rate 0.023 = the start of h0; all recomputed here by hand from the data) and the documented starting
#         distance to the Kaplan-Meier (0.101). The time factor is 'Constant hazard' here (the Weibull search of the example
#         takes 31 s in R, over the 30 s limit of a check): the route must then report NO good region (a constant hazard
#         cannot follow these Kaplan-Meier curves - the example shows the Weibull is needed, -2LL + 60.7). The hazard handed
#         to NLME is checked by hand. NO NLME fit is run (stub: the route stops at the fit).
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("40_builder_automatic_time_to_event", "automatic time-to-event route up to the NLME fit: step 1 and start = documented values")
pkwf_root <- function() qc_tmp("pkwf_home")          # never the user's own PK_workflow folder
for (f in c("00_shared_questions_and_files.R", "02_column_mapping.R", "03_exploratory_data_analysis.R", "06_structural_model.R", "07_parameter_settings.R",
            "05_initial_estimates.R", "30_builder_model_description.R", "31_builder_categorical_irt_count.R", "32_builder_time_to_event_and_markov.R",
            "33_builder_pml_code.R", "34_builder_covariates_bootstrap_scenarios.R", "35_builder_automatic_pk.R", "36_builder_quick_nca_and_pd_models.R",
            "37_builder_automatic_categorical.R", "38_builder_automatic_count.R", "39_builder_automatic_markov.R", "40_builder_automatic_time_to_event.R",
            "41_builder_automatic_pkpd.R", "42_builder_diagram.R", "43_builder_library.R")) qc_step(f)
CAP <- new.env()                                      # the NLME fit is NOT run: the stub keeps the model and stops the route
fm2_fit <- function(proj, stem, l, mstr, desc, data_file, ea, host, ...) { CAP[[stem]] <- list(pml = l, map = mstr, data = data_file, ea = ea); stop("QC check: no NLME fit") }
run_route <- function(A, data) { rd <- qc_tmp(A$what); df <- file.path(rd, "data.csv"); invisible(file.copy(qc_data_path(data), df, overwrite = TRUE))
  A <- c(A, list(rd = rd, data_file = df, idcol = "ID", tcol = "TIME", estargs = "sort=FALSE method=FOCE-ELS", host = list(cores = 1, mode = "None"),
                 ask_final = FALSE, ask_help = FALSE, seq = FALSE, a_str = 0.05))
  sf <- file.path(rd, "auto_spec.rds"); saveRDS(A, sf); log <- utils::capture.output(mg_auto_run(sf)); list(rd = rd, log = log) }

R <- run_route(list(what = "tte", m = mg_empty(), map = list(id = "ID", time = "TIME"),
                    tte = list(col = "EVENT", name = "EVENT", drv_kind = "column", drv = "DOSE", drug = "imax", drug_test = TRUE, time = "none", texpr = "",
                               time_test = TRUE, strata = "DOSE", eta = "auto")), "sim_auto_tte_dose_weib_rsnlme.csv")
# step 1 by hand: subjects, events, follow-up (last time of each subject), crude rate = events / total follow-up
d <- qc_data("sim_auto_tte_dose_weib_rsnlme.csv"); fu <- tapply(d$TIME, d$ID, max); nev <- sum(d$EVENT == 1, na.rm = TRUE)
l1 <- grep("subjects,.*events", R$log, value = TRUE)[1]; n1 <- as.numeric(regmatches(l1, gregexpr("[0-9]+(\\.[0-9]+)?", l1))[[1]])
qc_truth("step 1 = documented (250 subjects, 241 events, median follow-up 33.5)", c(n1[1:2], round(n1[3], 1)), c(250, 241, 33.5), 0, note = l1)
qc_truth("hand: the same from the data (subjects, events, median follow-up)", n1[1:3], c(length(fu), nev, round(stats::median(fu), 2)), 0)
cr <- as.numeric(sub("^.*= ([0-9.]+) per unit.*$", "\\1", grep("crude event rate", paste(R$log, collapse = " "), value = TRUE)[1] |> sub(pattern = "^.*crude event", replacement = "crude event")))
qc_truth("hand: crude rate = events / total follow-up = 0.0232 (documented 0.023)", cr, signif(nev / sum(fu), 3), 0)
K <- utils::read.csv(file.path(R$rd, "KM_FIT", "km_fit_estimates.csv"))
qc_expect("Kaplan-Meier search: start, searched, estimate", K[, c("Parameter", "Start", "Searched", "Estimate")])
qc_truth("starting values: h0 = crude rate, Imax 0.5, IC50 = median exposure 75", K$Start[match(c("tvh0", "tvImax", "tvIC50"), K$Parameter)], c(signif(nev / sum(fu), 3), 0.5, 75), 1e-9)
qc_truth("hand: median dose of the treated subjects (DOSE > 0) = 75", { ds <- tapply(d$DOSE, d$ID, max); stats::median(ds[ds > 0]) }, 75, 0)
Q <- readLines(file.path(R$rd, "KM_FIT", "km_fit_quality.txt")); qv <- function(k) as.numeric(sub("^.*= ", "", grep(k, Q, value = TRUE)))
qc_truth("distance to the Kaplan-Meier at the start = documented 0.101", round(qv("rmse_start"), 3), 0.101, 0)
qc_truth("constant hazard: the search improves (final < start) but finds NO good region (> 0.08)", as.numeric(c(qv("rmse_final") < qv("rmse_start"), qv("rmse_final") > 0.08,
         any(grepl("NO GOOD REGION FOUND", R$log)))), c(1, 1, 1), 0)
qc_expect("distance at the end of the search", list(rmse_final = qv("rmse_final")))
pml <- CAP[[ls(CAP)[1]]]$pml
qc_truth("hand: hazard = h0 * (1 - Imax * DOSE / (DOSE + IC50)); no random effect (one event per subject: Naive-Pooled)",
         as.numeric(c(any(grepl("h0*(1-Imax*DOSE/(DOSE+IC50))", gsub("\\s", "", pml), fixed = TRUE)), !any(grepl("ranef", pml)), grepl("Naive-Pooled", CAP[[ls(CAP)[1]]]$ea))), c(1, 1, 1), 0)
qc_expect_text("model handed to NLME", pml)
qc_end()