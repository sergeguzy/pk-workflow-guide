# CHECK 38 - Model builder: automatic route, count data (QC step script 38_builder_automatic_count.R)
# Data: data/sim_auto_cnt_dose_nb_rsnlme.csv (simulated weekly counts, negative binomial, rate lowered by the dose: testing_shiny
#       example 49) and data/builder_expected_49_auto_count_dose_nb__A_expected.mdl (the expected model of that example).
# Proves: the automatic count route, run on example 49 as its steps.txt says (column COUNT, driven by the column DOSE,
#         'Inhibition', no time factor, 'Let the app decide', strata DOSE), gives the documented step 1 (variance / mean 2.79;
#         zeros 29.7 % observed vs 18.4 % Poisson -> the 4 distributions) and the documented rate fit (h0 0.523, Imax 0.734,
#         IC50 35.4): independent truths written when the example was made. The pooled empirical rates are recomputed here
#         by hand from the data, and the rate fit is redone here with an own Poisson-deviance fit. The negative binomial model
#         handed to NLME has the equations of the expected file. NO NLME fit is run (stub: the route stops at the fit).
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("38_builder_automatic_count", "automatic count route up to the NLME fits: rates, dispersion, rate fit = documented values")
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
eqs <- function(l) { l <- trimws(sub("#.*$", "", unlist(strsplit(paste(l, collapse = "\n"), "\n")))); l <- l[nzchar(l) & !grepl("^(fixef|ranef)\\(", l)]; sub("^[A-Za-z_][A-Za-z0-9_]*\\(\\)\\s*\\{", "test(){", l) }

R <- run_route(list(what = "count", m = mg_empty(), map = list(id = "ID", time = "TIME"),
                    cnt = list(col = "COUNT", name = "COUNT", drv_kind = "column", drv = "DOSE", drug = "imax", time = "none", time_test = TRUE,
                               dist = "auto", strata = "DOSE", eta = TRUE)), "sim_auto_cnt_dose_nb_rsnlme.csv")
num_in <- function(pat) as.numeric(regmatches(grep(pat, R$log, value = TRUE)[1], gregexpr("[0-9]+\\.[0-9]+", grep(pat, R$log, value = TRUE)[1]))[[1]])
qc_truth("step 1 = documented: variance / mean 2.79, zeros 29.7 % observed, 18.4 % Poisson", num_in("^Dispersion")[1:3], c(2.79, 29.7, 18.4), 0)
qc_truth("the 4 distributions are tried (Poisson, NB, ZIP, ZINB), each stopped at the NLME stub", as.numeric(setequal(ls(CAP), c("auto_pois", "auto_nb", "auto_zip", "auto_zinb"))), 1, 0,
         note = paste(ls(CAP), collapse = " "))
# the pooled empirical rates, by hand: each count / the time since the previous count of the subject (the first: since 0),
# pooled per DOSE x interval midpoint: rate = (sum of counts + 0.5) / sum of the intervals
d <- qc_data("sim_auto_cnt_dose_nb_rsnlme.csv"); d <- d[order(d$ID, d$TIME), ]
d$prev <- ave(d$TIME, d$ID, FUN = function(t) c(NA, head(t, -1))); ob <- d[is.finite(d$COUNT), ]; ob$prev[is.na(ob$prev)] <- 0
ob$mid <- (ob$TIME + ob$prev) / 2; ob$dt <- ob$TIME - ob$prev
H <- aggregate(cbind(sy = COUNT, sdt = dt) ~ DOSE + mid, ob, sum); H$rate <- (H$sy + 0.5) / H$sdt
E <- utils::read.csv(file.path(R$rd, "RATE_FIT", "empirical_rates.csv")); E$DOSE <- as.numeric(sub("^DOSE ", "", E$key))
k <- match(paste(H$DOSE, H$mid), paste(E$DOSE, E$t))
qc_truth("hand: pooled rates per DOSE x midpoint (36 points) = RATE_FIT/empirical_rates.csv", c(nrow(E), E$rate[k]), c(nrow(H), H$rate), 1e-12)
F <- utils::read.csv(file.path(R$rd, "RATE_FIT", "rate_fit_estimates.csv"))
qc_expect("rate fit: starting values and estimates", F)
qc_truth("rate fit = documented values of example 49 (h0 0.523, Imax 0.734, IC50 35.4)", F$Estimate[match(c("h0", "Imax", "IC50"), F$Parameter)], c(0.523, 0.734, 35.4), 0.002)
qc_truth("starting values: h0 = median pooled rate, Imax 0.5, IC50 = median dose > 0 of the points", F$Start[match(c("h0", "Imax", "IC50"), F$Parameter)],
         c(signif(stats::median(H$rate), 4), 0.5, stats::median(H$DOSE[H$DOSE > 0])), 1e-3)
# own fit: Poisson deviance of the pooled counts, expected = h0 (1 - Imax X / (X + IC50)) x summed intervals, plus the small
# pull toward the start that the route documents (0.01 per point per squared unit on log h0, logit Imax, log IC50)
dev <- function(p) { h <- exp(p[1]) * (1 - plogis(p[2]) * H$DOSE / (H$DOSE + exp(p[3]))); mu <- h * H$sdt; 2 * sum(ifelse(H$sy > 0, H$sy * log(H$sy / mu), 0) - (H$sy - mu)) + 0.01 * nrow(H) * sum((p - u0)^2) }
u0 <- c(log(F$Start[F$Parameter == "h0"]), 0, log(F$Start[F$Parameter == "IC50"]))
o <- stats::optim(c(log(0.3), 0, log(50)), dev, control = list(reltol = 1e-12, maxit = 5000)); o <- stats::optim(o$par, dev, method = "BFGS", control = list(reltol = 1e-14))
qc_truth("hand: own Poisson-deviance fit (with the pull to the start) of the pooled rates = the route's rate fit (3 digits)", F$Estimate[match(c("h0", "Imax", "IC50"), F$Parameter)],
         c(exp(o$par[1]), plogis(o$par[2]), exp(o$par[3])), 2e-3)
qc_expect_text("negative binomial model handed to NLME", CAP$auto_nb$pml)
ex <- readLines(qc_data_path("builder_expected_49_auto_count_dose_nb__A_expected.mdl"), warn = FALSE)
qc_truth("its equations = those of A_expected.mdl of example 49 (only the values differ)", as.numeric(identical(eqs(CAP$auto_nb$pml), eqs(ex))), 1, 0,
         note = paste(setdiff(eqs(CAP$auto_nb$pml), eqs(ex)), collapse = " | "))
qc_expect_text("Poisson model handed to NLME", CAP$auto_pois$pml)
qc_end()