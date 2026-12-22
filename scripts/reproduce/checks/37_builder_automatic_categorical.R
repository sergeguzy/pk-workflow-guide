# CHECK 37 - Model builder: automatic route, categorical data (QC step script 37_builder_automatic_categorical.R)
# Data: data/sim_auto_cat_dose_inhib_rsnlme.csv (simulated: 4-level score lowered by the dose, testing_shiny example 46) and
#       data/builder_expected_46_auto_cat_dose_inhibition__A_expected.mdl (the expected model of that example).
# Proves: the automatic categorical route, run on example 46 exactly as its steps.txt says (score SCORE, driven by the column
#         DOSE, 'Emax: the drug lowers the score', strata DOSE, random effect on a), gives the documented fit of the empirical
#         logits (a 0.60, b 2.56, ec50 66.7, d 0.91, e 1.20: independent truths written in steps.txt when the example was made)
#         and hands to NLME the model of the expected file (same equations). NO NLME fit is run: the call to the fit is replaced by a stub that keeps the model and stops the route
#         there (the route then reports "STOPPED"), so only the deterministic R part of the route is checked.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("37_builder_automatic_categorical", "automatic categorical route up to the NLME fit: logit fit = documented values")
pkwf_root <- function() qc_tmp("pkwf_home")          # never the user's own PK_workflow folder
# the step 3 engine (fast R curves) + the builder pieces 30 - 43
for (f in c("00_shared_questions_and_files.R", "02_column_mapping.R", "03_exploratory_data_analysis.R", "06_structural_model.R", "07_parameter_settings.R",
            "05_initial_estimates.R", "30_builder_model_description.R", "31_builder_categorical_irt_count.R", "32_builder_time_to_event_and_markov.R",
            "33_builder_pml_code.R", "34_builder_covariates_bootstrap_scenarios.R", "35_builder_automatic_pk.R", "36_builder_quick_nca_and_pd_models.R",
            "37_builder_automatic_categorical.R", "38_builder_automatic_count.R", "39_builder_automatic_markov.R", "40_builder_automatic_time_to_event.R",
            "41_builder_automatic_pkpd.R", "42_builder_diagram.R", "43_builder_library.R")) qc_step(f)
# the NLME fit is NOT run: this stub keeps what would be fitted and stops the route
CAP <- new.env()
fm2_fit <- function(proj, stem, l, mstr, desc, data_file, ea, host, ...) { CAP[[stem]] <- list(pml = l, map = mstr, data = data_file, ea = ea); stop("QC check: no NLME fit") }
run_route <- function(A, data) { rd <- qc_tmp(A$what); df <- file.path(rd, "data.csv"); invisible(file.copy(qc_data_path(data), df, overwrite = TRUE))
  A <- c(A, list(rd = rd, data_file = df, idcol = "ID", tcol = "TIME", estargs = "sort=FALSE method=FOCE-ELS", host = list(cores = 1, mode = "None"),
                 ask_final = FALSE, ask_help = FALSE, seq = FALSE, a_str = 0.05))
  sf <- file.path(rd, "auto_spec.rds"); saveRDS(A, sf); log <- utils::capture.output(mg_auto_run(sf)); list(rd = rd, log = log) }
# the model lines that carry the equations (comments, fixef / ranef values and blank lines left out)
eqs <- function(l) { l <- trimws(sub("#.*$", "", unlist(strsplit(paste(l, collapse = "\n"), "\n")))); l <- l[nzchar(l) & !grepl("^(fixef|ranef)\\(", l)]; sub("^[A-Za-z_][A-Za-z0-9_]*\\(\\)\\s*\\{", "test(){", l) }

R <- run_route(list(what = "cat", m = mg_empty(), map = list(id = "ID", time = "TIME"),
                    cat = list(col = "SCORE", name = "SCORE", drv_kind = "column", drv = "DOSE", eff = "emax_dec", strata = "DOSE", eta = TRUE)),
               "sim_auto_cat_dose_inhib_rsnlme.csv")
st <- readLines(file.path(R$rd, "auto_status.txt"))
qc_truth("the route stops at the NLME fit (stub), after steps 1 and 2", as.numeric(c(grepl("^STOPPED", st[2]), exists("auto_cat", CAP))), c(1, 1), 0)
LT <- utils::read.csv(file.path(R$rd, "LOGIT_FIT", "logit_fit_estimates.csv"))
qc_expect("logit fit: starting values and estimates", LT[, c("Parameter", "Start", "Estimate")])
qc_truth("starting values: a 0, b 1, ec50 = median DOSE of the scored records, shifts d, e 1", LT$Start[match(c("tva", "tvb", "tvec50", "tvd", "tve"), LT$Parameter)],
         c(0, 1, signif(stats::median({ x <- qc_data("sim_auto_cat_dose_inhib_rsnlme.csv"); x$DOSE[is.finite(x$SCORE) & x$DOSE > 0] }), 3), 1, 1), 1e-9)
qc_truth("logit fit = documented values of example 46 (a 0.60, b 2.56, ec50 66.7, d 0.91, e 1.20; 2 - 3 digits)",
         LT$Estimate[match(c("tva", "tvb", "tvec50", "tvd", "tve"), LT$Parameter)], c(0.60, 2.56, 66.7, 0.91, 1.20), 0.01)
qc_truth("hand: the clock state Tclock (deriv = 1) is added (no compartment), as steps.txt says", as.numeric(any(grepl("^deriv\\(Tclock=\\(?1\\)?\\)$", gsub("\\s", "", CAP$auto_cat$pml)))), 1, 0)
qc_expect_text("model handed to NLME", CAP$auto_cat$pml)
ex <- readLines(qc_data_path("builder_expected_46_auto_cat_dose_inhibition__A_expected.mdl"), warn = FALSE)
qc_truth("its equations = those of A_expected.mdl of example 46 (only the values differ)", as.numeric(identical(eqs(CAP$auto_cat$pml), eqs(ex))), 1, 0,
         note = paste(setdiff(eqs(CAP$auto_cat$pml), eqs(ex)), collapse = " | "))
fx <- function(l, p) as.numeric(sub(sprintf("^.*fixef\\(%s = c\\([^,]*,\\s*([-0-9.eE]+).*$", p), "\\1", grep(sprintf("fixef\\(%s =", p), l, value = TRUE)))
qc_truth("its initial values = the logit fit (4 digits)", vapply(c("tva", "tvb", "tvec50", "tvd", "tve"), function(p) fx(CAP$auto_cat$pml, p), 0), signif(LT$Estimate[match(c("tva", "tvb", "tvec50", "tvd", "tve"), LT$Parameter)], 4), 1e-9)
qc_truth("method Laplacian (random effect on a); the score column mapped", as.numeric(c(grepl("method=Laplacian", CAP$auto_cat$ea), "SCORE=SCORE" %in% CAP$auto_cat$map)), c(1, 1), 0)
cm <- utils::read.csv(file.path(R$rd, "CATEGORY_MAP.csv"))
qc_truth("hand: levels 0 - 3 already coded 0 - 3 (CATEGORY_MAP)", c(cm$original, cm$code), c(0:3, 0:3), 0)
qc_end()