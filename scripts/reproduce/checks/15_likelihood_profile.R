# CHECK 15 - Likelihood profile (QC step script 15_likelihood_profile.R)
# Data: the stored fitted model of a SIMULATED study (data/fits_sim_2cmt_mm_sexwt/, fit fitmodel_rsnlme_dataset_2cmt_lin_mm_01
#       and the final covariate model fitmodel_scm_f04_ClWT_01) and small made-up profiles (-2LL values) written here.
# Proves (DETERMINISTIC HELPERS ONLY): the profile itself (fm_profile) refits the model 13 times per parameter with the NLME
#         engine and is NOT run here (rule: no fits). What is checked: the fixed effects that would be profiled are read
#         correctly from the model text (name, lower / upper bound, frozen or not) - compared with the fixef lines read
#         by hand; the count of profile points that do not rise away from the estimate (signal of a refit that stopped
#         early) is right on hand-made profiles; the profile confidence limit rule (where dOFV crosses qchisq(0.95, 1)
#         = 3.84, linear interpolation) is written out by hand for a quadratic profile, whose exact limit is known.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("15_likelihood_profile", "fixed effects to profile read from stored models; bump count on hand-made profiles (no refits)")
for (s in c("00_shared_questions_and_files.R", "06_structural_model.R")) qc_step(s)
qc_step("15_likelihood_profile.R")
P <- qc_data_path("fits_sim_2cmt_mm_sexwt")
mm <- readLines(file.path(P, "fitmodel_rsnlme_dataset_2cmt_lin_mm_01", "fitted_model.mmdl"), warn = FALSE)
fx <- fm_profile_fixefs(mm)
qc_expect("fixed effects of the linear + MM model", fx)
qc_truth("hand: 8 fixed effects, in model order", as.numeric(identical(fx$name, c("tvV", "tvCl", "tvVmax", "tvKm", "tvKa", "tvV2", "tvCl2", "tvlogitbio"))), 1, 0)
qc_truth("hand: lower bound 0 only for tvVmax and tvKm; no upper bounds; none frozen",
         c(as.numeric(!is.na(fx$lo)), fx$lo[3:4], as.numeric(is.na(fx$hi)), as.numeric(fx$freeze)),
         c(0, 0, 1, 1, 0, 0, 0, 0, 0, 0, rep(1, 8), rep(0, 8)), 0)
fx2 <- fm_profile_fixefs(readLines(file.path(P, "fitmodel_scm_f04_ClWT_01", "fitted_model.mmdl"), warn = FALSE))
qc_expect("fixed effects of the final covariate model", fx2)
qc_truth("covariate model: 8 + 4 covariate effects (dVdWT, dVdSEX, dCldSEX, dCldWT)", as.numeric(all(c("dVdWT", "dVdSEX", "dCldSEX", "dCldWT") %in% fx2$name) && nrow(fx2) == 12), 1, 0)
fx3 <- fm_profile_fixefs(c("\tfixef(tvKa(freeze) = c(, 1.2, ))", "\tfixef( tvV = c(0.5, 20, 100) )", "\tfixef(tvCl = c(, 2, ))  # comment"))
qc_truth("hand: frozen parameter, bounds 0.5 and 100", c(as.numeric(fx3$freeze), fx3$lo[2], fx3$hi[2]), c(1, 0, 0, 0.5, 100), 0)
# bumps: points that do not rise when going away from the estimate (estimate 10)
x <- c(7, 8, 9, 10, 11, 12, 13)
qc_truth("hand: a clean profile has 0 bumps", fm_profile_bumps(x, c(9, 4, 1, 0, 1, 4, 9), 10), 0, 0)
qc_truth("hand: one point lower than its neighbour nearer the estimate (left) -> 1", fm_profile_bumps(x, c(3, 4, 1, 0, 1, 4, 9), 10), 1, 0)
qc_truth("hand: a flat right side (rise <= 0.05) -> 2; non-finite points ignored", fm_profile_bumps(c(x, 14), c(9, 4, 1, 0, 1, 1.03, 1.05, NA), 10), 2, 0)
# profile limit rule by hand: quadratic profile dOFV = ((x - 10) / 1)^2 -> exact 95 % limits 10 -/+ sqrt(3.84)
cr <- stats::qchisq(0.95, 1); xs <- seq(7, 13, by = 0.5); y <- (xs - 10)^2
up <- function(x, y, c) { i <- which(x > 10 & y >= c)[1]; x[i - 1] + (c - y[i - 1]) * (x[i] - x[i - 1]) / (y[i] - y[i - 1]) }
qc_truth("hand: qchisq(0.95, 1) = 1.96^2 (the 3.84 of the profile CI)", cr, stats::qnorm(0.975)^2, 1e-12)
qc_truth("reference only (rule written by hand, not app code): interpolated upper limit on a 0.5 grid is within 0.03 of the exact 10 + 1.96", up(xs, y, cr), 10 + sqrt(cr), 0.003)
qc_end()