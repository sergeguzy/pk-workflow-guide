# CHECK 10 - Parameter estimates and comparison of models (QC step script 10_results_and_model_comparison.R)
# Data: data/fits_sim_2cmt_mm_sexwt/ = stored results of three real fits of a SIMULATED study (1 compartment; 2 compartments;
#       2 compartments with linear + Michaelis-Menten elimination - the true model) and of the final covariate model
#       (fitmodel_scm_f04_ClWT_01); reference_outputs/ = the final_parameter_estimates.csv / final_random_effects.csv that
#       the ORIGINAL run wrote in its FINAL_MODEL and FINAL_COVARIATE_MODEL folders. No fit is run.
# Proves: the likelihood ratio test (drop in -2LL, degrees of freedom = extra parameters, p-value) equals pchisq computed
#         by hand; which models are nested; the reference model chosen for a test; the best model suggested (the true
#         model, 2 compartments linear + MM); the parameter table (estimates, SE, RSE%, 95% CI, bio = ilogit, omega CV%,
#         shrinkage) is identical to the one the original run wrote (independent file) and its CV% follows
#         100 * sqrt(exp(omega) - 1); the printed report and comparison table.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("10_results_and_model_comparison", "LRT / nested / best model against pchisq by hand, parameter tables against the original run")
for (s in c("00_shared_questions_and_files.R", "03_exploratory_data_analysis.R", "06_structural_model.R", "07_parameter_settings.R", "08_run_fit.R")) qc_step(s)
qc_step("10_results_and_model_comparison.R")
P <- qc_data_path("fits_sim_2cmt_mm_sexwt")
nz <- function(m) { m <- as.matrix(m); m[is.na(m)] <- -999; m }     # NA (no SE of bio) compared as a number
fit <- function(name, ncmt, elim) { d <- file.path(P, name); c(list(ncmt = ncmt, elim = elim, fit_dir = d), fm_read_fit(d, list(err = "prop"))) }
m1 <- fit("fitmodel_rsnlme_dataset_1cmt_01", 1L, "linear"); m2 <- fit("fitmodel_rsnlme_dataset_2cmt_01", 2L, "linear")
m3 <- fit("fitmodel_rsnlme_dataset_2cmt_lin_mm_01", 2L, "both")
qc_truth("FM_ALPHA (significance level of the LRT) = 0.001", FM_ALPHA, 0.001, 0)

# 1. likelihood ratio tests
l12 <- fm_lrt(m1, m2); l23 <- fm_lrt(m2, m3)
qc_expect("LRT 1 cmt -> 2 cmt", l12[c("d", "df", "p")]); qc_expect("LRT 2 cmt -> 2 cmt linear + MM", l23[c("d", "df", "p")])
qc_truth("hand: drop in -2LL 1 -> 2 cmt (Overall.csv)", l12$d, -1018.662580 - (-3625.365820), 1e-12)
qc_truth("hand: df 1 -> 2 cmt = 10 - 8 parameters", l12$df, 2, 0)
qc_truth("hand: p 1 -> 2 cmt = pchisq(drop, 2, upper tail)", l12$p, stats::pchisq(2606.70324, 2, lower.tail = FALSE), 1e-10)
qc_truth("hand: drop 2 cmt -> linear + MM", l23$d, -3625.365820 - (-4136.797320), 1e-12)
qc_truth("hand: df 2 cmt -> linear + MM = 12 - 10", l23$df, 2, 0)
qc_truth("hand: log p 2 cmt -> linear + MM = log pchisq(511.4315, 2)", log(l23$p), stats::pchisq(511.4315, 2, lower.tail = FALSE, log.p = TRUE), 1e-10)
up <- fm_lrt(m3, m2)                                   # the wrong way round: -2LL increases -> p = 1 (no df > 0 -> NA)
qc_truth("worse / simpler model second: no test (p NA)", as.numeric(is.na(up$p)), 1, 0)
qc_truth("hand: p of a small drop (3.0, df 1) = 0.0833", fm_lrt(list(ofv = 103, npar = 5, ncmt = 1), list(ofv = 100, npar = 6, ncmt = 2))$p,
         stats::pchisq(3, 1, lower.tail = FALSE), 1e-12)

# 2. nesting, reference model, suggested model
qc_truth("nested: 1 cmt in 2 cmt, 2 cmt in 2 cmt lin+MM; NOT 1 cmt in 2 cmt lin+MM; NOT 2 cmt in 1 cmt",
         as.numeric(c(fm_nested(m1, m2), fm_nested(m2, m3), fm_nested(m1, m3), fm_nested(m2, m1))), c(1, 1, 0, 0), 0)
models <- list(m1, m2, m3)
lr <- fm_lrt_ref(models, m1, m3)                     # m3 is not nested in m1 -> tested against the last model nested in it (m2)
qc_truth("reference of lin+MM = the 2-cmt fit (nested), not the 1-cmt start", as.numeric(identical(lr$ref_fit, m2$fit_dir)), 1, 0)
m2$lrt <- l12; m3$lrt <- lr; models <- list(m1, m2, m3)
qc_truth("suggested model = 3 (2 cmt, linear + MM = the simulated truth)", fm_best(models), 3, 0)
m3b <- m3; m3b$lrt$p <- 0.2
qc_truth("not significant -> the 2-cmt model stays the suggestion", fm_best(list(m1, m2, m3b)), 2, 0)
qc_expect_text("comparison table", capture.output(fm_compare(models)))

# 3. report and parameter tables
qc_expect_text("report of the linear + MM fit", capture.output(fm_report(m3$fit_dir)))
o <- qc_tmp("tables")
f <- fm_param_table(m3$fit_dir, o)
pt <- utils::read.csv(f, check.names = FALSE); re <- utils::read.csv(file.path(o, "final_random_effects.csv"))
qc_expect("parameter table - final base model", pt); qc_expect("random effects - final base model", re)
ref_pt <- utils::read.csv(file.path(P, "reference_outputs", "FINAL_MODEL_final_parameter_estimates.csv"), check.names = FALSE)
ref_re <- utils::read.csv(file.path(P, "reference_outputs", "FINAL_MODEL_final_random_effects.csv"))
qc_truth("parameter table = FINAL_MODEL of the original run (all numbers)", nz(pt[, -1]), nz(ref_pt[, -1]), 1e-12)
qc_truth("parameter names = FINAL_MODEL of the original run", as.numeric(identical(pt$Parameter, ref_pt$Parameter)), 1, 0)
qc_truth("random effects = FINAL_MODEL of the original run", nz(re[, -1]), nz(ref_re[, -1]), 1e-12)
qc_truth("hand: CV% = 100 * sqrt(exp(omega) - 1)", re$CV_pct, signif(100 * sqrt(exp(c(0.131566814421394, 0.212554458723472, 0.158452217256156)) - 1), 3), 1e-12)
qc_truth("hand: bio = ilogit(tvlogitbio)", pt$Estimate[pt$Parameter == "bio = ilogit(tvlogitbio)"], signif(1 / (1 + exp(-0.408526572876183)), 4), 1e-12)
o2 <- qc_tmp("tables_cov")
f2 <- fm_param_table(file.path(P, "fitmodel_scm_f04_ClWT_01"), o2)
pt2 <- utils::read.csv(f2, check.names = FALSE)
qc_expect("parameter table - final covariate model", pt2)
ref2 <- utils::read.csv(file.path(P, "reference_outputs", "FINAL_COVARIATE_MODEL_final_parameter_estimates.csv"), check.names = FALSE)
qc_truth("covariate model table = FINAL_COVARIATE_MODEL of the original run", nz(pt2[, -1]), nz(ref2[, -1]), 1e-12)
qc_truth("no Secondary.csv -> no secondary parameters", as.numeric(is.null(fm_secondary(m3$fit_dir))), 1, 0)
qc_truth("standard errors present -> no warning (fm_se_hint NULL)", as.numeric(is.null(fm_se_hint(utils::read.csv(file.path(m3$fit_dir, "theta.csv")), m3$fit_dir))), 1, 0)
# 4. Weibull absorption: classical parameters from Ntr, Ktr (hand: b = (Ntr+1)^0.543, a = MTT / Gamma(1 + 1/b), MTT = (Ntr+1)/Ktr)
W <- fm_report_weibull(c(tvNtr1 = 3, tvKtr1 = 2))
b <- 4^0.543; a <- 2 / gamma(1 + 1 / b)
qc_truth("hand: Weibull shape b, scale a, MTT, T50", c(W$shape_b, W$scale_a, W$MTT, W$T50), signif(c(b, a, 2, a * log(2)^(1 / b)), 4), 1e-12)
# the per-run QC script (QC_THIS_RUN.R, put by the app in every run folder): it must accept the stored run and catch a number that was changed
qr <- function(change) { d <- qc_tmp(if (change) "run_changed" else "run_ok"); invisible(file.copy(list.files(P, full.names = TRUE), d, recursive = TRUE))
  if (change) { f <- file.path(d, "scm_log.csv"); L <- utils::read.csv(f, stringsAsFactors = FALSE); L$OFV[1] <- L$OFV[1] + 10; utils::write.csv(L, f, row.names = FALSE) }
  Sys.setenv(QC_RUN_FOLDER = d); on.exit(Sys.unsetenv("QC_RUN_FOLDER")); utils::capture.output(source(file.path(QC$steps, "QC_THIS_RUN.R"), local = new.env()))
  sum(utils::read.csv(file.path(d, "QC_RESULT.csv"))$Status == "FAIL") }
qc_truth("QC_THIS_RUN.R: 0 FAIL on the stored run", qr(FALSE), 0, 0); qc_truth("QC_THIS_RUN.R: a changed -2LL is found (FAIL)", as.numeric(qr(TRUE) > 0), 1, 0)
# the runs of the Guided tab models and "Everything in one run": rate Ka1 instead of Ka, a table of starting values without rules, decision PK MODEL FOUND
qg <- function(rules, ktr = 0.4) { d <- qc_tmp(paste0("run_guided_", rules, ktr)); w <- function(x, f) utils::write.csv(x, file.path(d, f), row.names = FALSE)
  for (k in 1:2) { dir.create(file.path(d, paste0("fit", k)), showWarnings = FALSE); utils::write.csv(data.frame(RetCode = 1, LogLik = c(-50, -40)[k], `-2LL` = c(100, 80)[k], AIC = c(108, 90)[k], BIC = NA, nParm = 3 + k, nObs = 50, nSub = 10, check.names = FALSE), file.path(d, paste0("fit", k), "Overall.csv"), row.names = FALSE) }
  w(data.frame(Step = 1:2, Model = c("PK: A", "PK: A + V-WT"), `Compared with` = c("", "PK: A"), Test = c("first model", "covariate search (SCM)"), NPar = 4:5, `-2LL` = c(100, 80), dOFV = c(NA, -20), df = c(NA, 1), p = c(NA, stats::pchisq(20, 1, lower.tail = FALSE)), RetCode = 1, Decision = c("starting model", "PK MODEL FOUND"), Fit = c("fit1", "fit2"), check.names = FALSE), "auto_structural_models.csv")
  s <- data.frame(Model = "PK: A", Parameter = c("Ka1", "KtrR1"), Start = c(0.2, ktr)); if (rules) s$Rule <- c("value of the NCA", "2 x Ka1"); w(s, "initial_estimates.csv")
  Sys.setenv(QC_RUN_FOLDER = d); on.exit(Sys.unsetenv("QC_RUN_FOLDER")); utils::capture.output(source(file.path(QC$steps, "QC_THIS_RUN.R"), local = new.env())); sum(utils::read.csv(file.path(d, "QC_RESULT.csv"))$Status == "FAIL") }
qc_truth("QC_THIS_RUN.R: 0 FAIL on a run with Ka1 and PK MODEL FOUND, with and without rules", c(qg(TRUE), qg(FALSE)), c(0, 0), 0); qc_truth("QC_THIS_RUN.R: a wrong Ktr = 2 x Ka1 is found (FAIL)", qg(TRUE, 0.5), 1, 0)
qc_end()
