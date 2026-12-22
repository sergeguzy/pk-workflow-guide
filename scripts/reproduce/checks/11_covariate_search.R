# CHECK 11 - Stepwise covariate search, SCM (QC step script 11_covariate_search.R)
# Data: data/fits_sim_2cmt_mm_sexwt/ = the stored results of a REAL covariate search run by the app on a SIMULATED study
#       (true model: CL ~ (WT/70)^0.75 * exp(-0.35 SEX), V ~ (WT/70) * exp(0.3 SEX), no effect on Ka; see
#       sim_2cmt_lin_mm_sex_wt_TRUE.txt): the base fit, the 24 SCM fits (fitmodel_scm_*), the scm_log.csv and
#       scm_final_covariate_effects.csv that run wrote, and the .mdl files of two of its steps.
#       NO FIT IS RUN: each "fit" of the search is read from its stored folder (the fit function is replaced for the check).
# Proves: the questions of the search (covariates WT and SEX, centre = median weight 73.4, allometric initial values 1 / 0.75)
#         give the relations tested; the WHOLE search replayed on the stored fits - every forward / backward decision,
#         drop in -2LL, df and p-value - is identical to the scm_log.csv of the original run (independent file), and its
#         final effects to scm_final_covariate_effects.csv; p-values = pchisq by hand; the model text written for each
#         step (covariate terms in stparm, covariate(), effect fixef with its initial value) equals the stored model of
#         every one of the 24 fits; the SCM keeps WT and SEX on V and Cl and rejects Ka (the simulated truth).
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("11_covariate_search", "SCM replayed on 24 stored fits: decisions, p-values and model texts against the original run")
for (s in c("00_shared_questions_and_files.R", "03_exploratory_data_analysis.R", "06_structural_model.R", "07_parameter_settings.R", "08_run_fit.R",
            "09_goodness_of_fit.R", "10_results_and_model_comparison.R")) qc_step(s)
qc_step("11_covariate_search.R")
.qa <- character(0); .qasked <- character(0)
.read_line <- function(prompt) { .qasked <<- c(.qasked, prompt); if (length(.qa)) { a <- .qa[1]; .qa <<- .qa[-1]; a } else "" }
P <- qc_data_path("fits_sim_2cmt_mm_sexwt")
d <- utils::read.csv(file.path(P, "rsnlme_dataset.csv"), check.names = FALSE, stringsAsFactors = FALSE)
base <- c(list(ncmt = 2L, elim = "both", fit_dir = file.path(P, "fitmodel_rsnlme_dataset_2cmt_lin_mm_01")),
          fm_read_fit(file.path(P, "fitmodel_rsnlme_dataset_2cmt_lin_mm_01"), list(err = "prop")))

# 1. p-value and expressions
qc_truth("hand: scm_p(38.329, 1) = pchisq upper tail", scm_p(38.329, 1), stats::pchisq(38.329, 1, lower.tail = FALSE), 1e-12)
qc_truth("hand: scm_p(5, 2) = exp(-5/2)", scm_p(5, 2), exp(-2.5), 1e-12)
qc_truth("worse -2LL -> p = 1; no df -> NA", c(scm_p(-1, 1), as.numeric(is.na(scm_p(3, 0)))), c(1, 1), 0)
qc_expect_text("relation expressions", c(
  scm_expr(list(par = "V", term = "WT", type = "cont", center = 73.4)),
  scm_expr(list(par = "Cl", term = "WT", type = "cont", center = NA)),
  scm_expr(list(par = "Cl", term = "RACE", type = "cat", levels = c("2", "3"), codes = c("2", "3"))),
  scm_desc(list(par = "Cl", cov = "SEX", term = "SEX", type = "cat", levels = "1", codes = "1", ref = "0"))))
qc_truth("hand: power / exponential terms written as stated",
         as.numeric(c(identical(scm_expr(list(par = "V", term = "WT", type = "cont", center = 73.4)), "(WT/73.4)^dVdWT"),
                      identical(scm_expr(list(par = "Cl", term = "RACE", type = "cat", levels = c("2", "3"), codes = c("2", "3"))),
                                "exp(dCldRACE2*(RACE==2)) * exp(dCldRACE3*(RACE==3))"))), c(1, 1), 0)
sp <- scm_params(list(), base)
qc_truth("parameters that can carry a covariate (read from the fitted model): eta first, not logitbio",
         as.numeric(c(identical(sp$eta, c("V", "Cl", "Ka")), identical(sp$all, c("V", "Cl", "Ka", "Vmax", "Km", "V2", "Cl2")))), c(1, 1), 0)

# 2. the questions: covariates WT and SEX, every other answer = Enter (defaults)
S <- list(data = d, id = "ID", time = "TIME", conts = c("WT", "AGE"), path = file.path(P, "rsnlme_dataset.csv"),
          cats = data.frame(name = c("SEX", "DOSE", "ROUTE"), within = FALSE), obs = data.frame(.resp = "PK"))
ctx <- list(dp = c("Aa", "A1"), M = list(), mdir = qc_tmp("scm"), S = S)
.qa <- c("WT, SEX")
spec <- scm_setup(S, ctx, base)
qc_expect_text("questions of the covariate search", .qasked)
rl <- spec$rels
qc_expect("relations to test", data.frame(id = vapply(rl, scm_rid, ""), type = vapply(rl, `[[`, "", "type"),
                                           center = vapply(rl, function(r) if (is.null(r$center)) NA_real_ else r$center, 0),
                                           init = vapply(rl, `[[`, 0, "init"), freeze = vapply(rl, function(r) isTRUE(r$freeze), FALSE)))
qc_truth("hand: centre = median of the subjects' weights", rl[[1]]$center, signif(stats::median(tapply(d$WT, d$ID, function(z) z[1])), 4), 1e-12)
qc_truth("allometric proposals: V-WT 1, Cl-WT 0.75, others 0", vapply(rl, `[[`, 0, "init"), c(1, 0.75, 0, 0, 0, 0), 0)
qc_truth("significance levels: forward 0.05, backward 0.01", c(spec$afwd, spec$abwd), c(0.05, 0.01), 0)

# 3. the whole search replayed: each fit read from its stored folder; the model text of each step kept for step 4
base_lines <- readLines(file.path(P, "rsnlme_dataset_2cmt_lin_mm.mdl"), warn = FALSE)
TXT <- list()
scm_fit1 <- function(ctx, base, est, rels, estargs, host, tag) {
  TXT[[tag]] <<- scm_apply(base_lines, rels, est)
  fd <- file.path(P, paste0("fitmodel_scm_", tag, "_01")); if (!dir.exists(fd)) return(NULL)
  c(list(fit_dir = fd, ncmt = 2L, elim = "both"), fm_read_fit(fd, est)) }
res <- scm_run(ctx, base, spec, "", list(cores = 1L))
lg <- res$log
qc_expect("scm_log - every step", lg)
ref <- utils::read.csv(file.path(P, "scm_log.csv"), stringsAsFactors = FALSE)
qc_truth("scm_log = original run: same rows, relations, decisions, fits",
         as.numeric(identical(paste(lg$Direction, lg$Step, lg$Relation, lg$Selected, lg$Fit), paste(ref$Direction, ref$Step, ref$Relation, ref$Selected, ref$Fit))), 1, 0)
qc_truth("scm_log = original run: -2LL, drop, df, p-value", c(lg$OFV, lg$dOFV, lg$df, lg$p_value), c(ref$OFV, ref$dOFV, ref$df, ref$p_value), 1e-9)
k <- which(lg$Direction == "forward" & lg$Step == 1 & lg$Relation == "V-WT")
ov1 <- utils::read.csv(file.path(P, "fitmodel_scm_f01_VWT_01", "Overall.csv"), check.names = FALSE)[["-2LL"]]
qc_truth("hand: forward step 1 V-WT: p = pchisq(-2LL base - -2LL with V-WT (Overall.csv files), 1)", lg$p_value[k],
         signif(stats::pchisq(-4136.797320 - ov1, 1, lower.tail = FALSE), 4), 1e-12)
qc_truth("SCM result = simulated truth: WT and SEX on V and Cl, nothing on Ka",
         as.numeric(identical(sort(vapply(res$rels, scm_rid, "")), sort(c("V-WT", "V-SEX", "Cl-SEX", "Cl-WT")))), 1, 0)
eff <- scm_effects(res$final, res$rels)
qc_expect("final covariate effects", eff)
ref_e <- utils::read.csv(file.path(P, "scm_final_covariate_effects.csv"), stringsAsFactors = FALSE)
qc_truth("final effects = scm_final_covariate_effects.csv of the original run (estimates)", eff$Estimate, ref_e$Estimate, 1e-12)
qc_truth("final effects = original run (relations, meaning in words)", as.numeric(identical(paste(eff$Relation, eff$Parameter, eff$Meaning), paste(ref_e$Relation, ref_e$Parameter, ref_e$Meaning))), 1, 0)

# 4. the model text of each of the 24 steps vs the stored model of that fit (covariate lines: stparm of V / Cl / Ka,
#    covariate(), effect fixef with its initial value)
cvl <- function(l) { l <- sub("\\s+$", "", unname(l)); l[grepl("^\\s*stparm\\((V|Cl|Ka) =|^\\s*f?covariate\\(|^\\s*fixef\\(d", l)] }
same <- vapply(names(TXT), function(tag) { mm <- readLines(file.path(P, paste0("fitmodel_scm_", tag, "_01"), "fitted_model.mmdl"), warn = FALSE)
  identical(cvl(TXT[[tag]]), cvl(mm)) }, TRUE)
qc_truth(sprintf("model text of all %d steps = stored fitted_model.mmdl (covariate lines)", length(TXT)), as.numeric(all(same)), 1, 0,
         note = if (!all(same)) paste("differs:", paste(names(TXT)[!same], collapse = ", ")) else "")
qc_expect_text("model text of step f04_ClWT", TXT[["f04_ClWT"]])
qc_truth("step f04_ClWT = stored scm_f04_ClWT.mdl (covariate lines)", as.numeric(identical(cvl(TXT[["f04_ClWT"]]), cvl(readLines(file.path(P, "scm_f04_ClWT.mdl"))))), 1, 0)
qc_end()