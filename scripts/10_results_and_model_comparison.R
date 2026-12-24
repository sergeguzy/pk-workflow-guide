###############################################################################################
#  QC STEP 10 - Parameter estimates and comparison of models
#
#  Does:      Estimates with standard errors, -2LL, AIC, likelihood ratio test (LRT)
#             between nested models, choice of the best model.
#  Input:     Overall.csv, theta.csv, omega.csv of the fits
#  Output:    final_parameter_estimates.csv, final_random_effects.csv, comparison table
#  Check:     LRT: difference in -2LL, degrees of freedom, p-value recomputed with pchisq
#             (functions fm_lrt, fm_nested, fm_best)
#
#  Source:    03_mdl_to_mmdl/step3_make_mmdl_from_mdl.R (copied word for word; do not edit
#             here)
#
#  Functions: fm_report_weibull, fm_report_delay, fm_report_split, fm_se_hint, fm_report,
#             fm_lrt, fm_nested, fm_lrt_ref, fm_best, fm_final_box, fm_secondary,
#             fm_param_table, fm_compare
###############################################################################################

#>>> QC piece S24: lines 5147-5397 of step3_make_mmdl_from_mdl.R

# Weibull absorption: classical Weibull parameters and fractions computed from the estimates (typical values)
fm_report_weibull <- function(tv, fit_dir = NULL) {
  # several pathways need the fraction logitF1 of the library models. Without it (Guided models: R1logitF1 ..., or two oral / SC
  # routes with their own Ka1 and Ka2) it is another model: no table
  if (is.na(tv["tvlogitF1"]) && any(c("tvKa2", "tvMDT2", "tvKtr2") %in% names(tv))) return(invisible(NULL))
  if (!is.na(tv["tvKa1"]) && !is.na(tv["tvKa2"])) return(fm_report_split(tv, fit_dir))
  if (!is.na(tv["tvMDT1"])) return(fm_report_delay(tv, fit_dir))
  if (is.na(tv["tvKtr1"]) || is.na(tv["tvNtr1"])) return(invisible(NULL))
  k <- if (!is.na(tv["tvKtr3"])) 3L else if (!is.na(tv["tvKtr2"])) 2L else 1L
  fr <- if (k == 1) 1 else fm_weib_fracs(tv[["tvlogitF1"]], if (k == 3) tv[["tvdlogitF2"]] else NULL)
  bio <- if (!is.na(tv["tvlogitbio"])) 1 / (1 + exp(-tv[["tvlogitbio"]])) else NA
  W <- do.call(rbind, lapply(seq_len(k), function(i) {
    w <- fm_weib_ab(tv[[paste0("tvNtr", i)]], tv[[paste0("tvKtr", i)]])
    data.frame(Site = i, Ntr = signif(w[["n"]] - 1, 4), Ktr = signif(tv[[paste0("tvKtr", i)]], 4), MTT = signif(w[["MTT"]], 4),
               shape_b = signif(w[["b"]], 4), scale_a = signif(w[["a"]], 4), T50 = signif(w[["a"]] * log(2)^(1 / w[["b"]]), 4),
               Fraction = signif(fr[i], 4), Fabs = if (is.na(bio)) NA else signif(bio * fr[i], 4))
  }))
  if (is.na(bio)) W$Fabs <- NULL
  if (!is.na(tv["tvTlag1"])) {                              # lag per site: increment and start time after the dose
    tl <- vapply(seq_len(k), function(i) { x <- tv[paste0("tvTlag", i)]; if (is.na(x)) 0 else max(x, 0) }, 0)
    W$Tlag <- signif(tl, 4); W$Start <- signif(cumsum(tl), 4); W$T50 <- signif(W$T50 + W$Start, 4)
  }
  cat(sprintf("\nWeibull absorption (%d release site%s) - classical Weibull parameters computed from Ntr, Ktr:\n", k, if (k > 1) "s" else ""))
  cat("   shape b = (Ntr + 1)^0.543,  scale a = MTT / Gamma(1 + 1/b),  T50 = Start + a * ln(2)^(1/b)  (time after dose, 50 % released)\n")
  if (!is.null(W$Start)) cat("   Start = time after the dose when the site starts releasing = Tlag1 + ... + Tlag(site)\n")
  print(W, row.names = FALSE)
  if (!is.null(fit_dir)) try(utils::write.csv(W, file.path(fit_dir, "weibull_parameters.csv"), row.names = FALSE), silent = TRUE)
  invisible(W)
}

# distributed delay (delayInfCpt): mean delay time, shape and spread of the delay of each pathway (typical values).
#   n = Ntr + 1 = the shape; SD of the delay = MDT / sqrt(n), so CV = 1 / sqrt(n) (as a chain of n transit stages);
#   T50 = the time by which half of that pathway has arrived (median of the distribution, found numerically).
fm_report_delay <- function(tv, fit_dir = NULL, dist = NULL) {
  k <- if (!is.na(tv["tvMDT3"])) 3L else if (!is.na(tv["tvMDT2"])) 2L else 1L
  if (is.null(dist)) {                        # which distribution? read it from the model code of the fit
    dist <- "Gamma"
    mf <- if (is.null(fit_dir)) character(0) else list.files(fit_dir, "\\.(mmdl|mdl|txt)$", full.names = TRUE)
    for (f in mf) if (any(grepl("InverseGaussian", readLines(f, warn = FALSE), fixed = TRUE))) { dist <- "InverseGaussian"; break }
  }
  ig <- dist == "InverseGaussian"
  fr <- if (k == 1) 1 else fm_weib_fracs(tv[["tvlogitF1"]], if (k == 3) tv[["tvdlogitF2"]] else NULL)
  bio <- if (!is.na(tv["tvlogitbio"])) 1 / (1 + exp(-tv[["tvlogitbio"]])) else NA
  W <- do.call(rbind, lapply(seq_len(k), function(i) {
    mu <- tv[[paste0("tvMDT", i)]]; n <- max(tv[[paste0("tvNtr", i)]] + 1, 1e-6)
    t50 <- tryCatch(stats::uniroot(function(t) (if (ig) fm_pig(t, mu, n * mu) else stats::pgamma(t, shape = n, rate = n / mu)) - 0.5,
                                   c(1e-8, 1000 * mu))$root, error = function(e) NA_real_)
    data.frame(Pathway = i, MDT = signif(mu, 4), Ntr = signif(n - 1, 4), shape_n = signif(n, 4),
               SD_delay = signif(mu / sqrt(n), 4), CV_delay = signif(100 / sqrt(n), 3), T50 = signif(t50, 4),
               Fraction = signif(fr[i], 4), Fabs = if (is.na(bio)) NA else signif(bio * fr[i], 4))
  }))
  if (is.na(bio)) W$Fabs <- NULL
  cat(sprintf("\n%s delay absorption (%d pathway%s) - spread of the delay computed from MDT, Ntr:\n",
              if (ig) "Inverse Gaussian" else "Gamma", k, if (k > 1) "s" else ""))
  cat("   shape n = Ntr + 1,  SD of the delay = MDT / sqrt(n),  CV_delay (%) = 100 / sqrt(n)  (the CV of a chain of n transit stages)\n")
  cat("   T50 = time after the dose by which half of that pathway has arrived in the central compartment\n")
  print(W, row.names = FALSE)
  if (!is.null(fit_dir)) try(utils::write.csv(W, file.path(fit_dir, "delay_absorption_parameters.csv"), row.names = FALSE), silent = TRUE)
  invisible(W)
}
# split first-order absorption: fraction, Ka, absorption half-life and start time of each site (typical values)
fm_report_split <- function(tv, fit_dir = NULL) {
  k <- if (!is.na(tv["tvKa3"])) 3L else 2L
  fr <- fm_weib_fracs(tv[["tvlogitF1"]], if (k == 3) tv[["tvdlogitF2"]] else NULL)
  bio <- if (!is.na(tv["tvlogitbio"])) 1 / (1 + exp(-tv[["tvlogitbio"]])) else NA
  ka <- vapply(seq_len(k), function(i) tv[[paste0("tvKa", i)]], 0)
  W <- data.frame(Site = seq_len(k), Ka = signif(ka, 4), T_half_abs = signif(log(2) / ka, 4), Fraction = signif(fr, 4))
  if (!is.na(bio)) W$Fabs <- signif(bio * fr, 4)
  if (!is.na(tv["tvTlag1"])) {
    tl <- vapply(seq_len(k), function(i) { x <- tv[paste0("tvTlag", i)]; if (is.na(x)) 0 else max(x, 0) }, 0)
    W$Tlag <- signif(tl, 4); W$Start <- signif(cumsum(tl), 4)
  }
  cat(sprintf("\nSplit first-order absorption (%d sites) - fractions, Ka, absorption half-life = ln(2) / Ka%s:\n", k,
              if (!is.null(W$Start)) "; Start = Tlag1 + ... + Tlag(site) after the dose" else ""))
  print(W, row.names = FALSE)
  if (!is.null(fit_dir)) try(utils::write.csv(W, file.path(fit_dir, "split_absorption_parameters.csv"), row.names = FALSE), silent = TRUE)
  invisible(W)
}

# no standard errors at all after a real fit: say so, and point at the parameters that ran away (a part of the
# model the data cannot see - e.g. a needless peripheral compartment whose volume goes to 0)
fm_se_hint <- function(th, fit_dir) {
  sf <- file.path(fit_dir, "STOPPED_FIT_NOTE.txt")                   # button "Stop now": no standard errors were asked, nothing failed
  if (file.exists(sf) && any(grepl("No standard errors.", n <- readLines(sf, warn = FALSE), fixed = TRUE))) { cat("\nNOTE: ", paste(n, collapse = "\n      "), "\n", sep = ""); return(invisible(NULL)) }
  est <- eda_num(th$Estimate); se <- eda_num(th$Stderr)
  if (!length(est) || any(is.finite(se))) return(invisible(NULL))
  ini <- tryCatch(utils::read.csv(file.path(fit_dir, "iniest.csv"), check.names = FALSE), error = function(e) NULL)
  i0 <- lo <- hi <- rep(NA_real_, length(est))
  if (!is.null(ini) && all(c("parameter", "init") %in% names(ini))) { j <- match(th$Parameter, ini$parameter)
    i0 <- eda_num(ini$init[j]); if (!is.null(ini$low)) lo <- eda_num(ini$low[j]); if (!is.null(ini$high)) hi <- eda_num(ini$high[j]) }
  moved <- is.finite(i0) & abs(est - i0) > 1e-6 * pmax(abs(i0), 1e-12)
  if (any(is.finite(i0)) && !any(moved)) return(invisible(NULL))          # 0-iteration preview: nothing estimated
  r <- abs(est) / pmax(abs(i0), 1e-12)
  near <- function(b) is.finite(b) & abs(est - b) <= 1e-3 * pmax(abs(b), abs(i0), 1e-8)
  bad <- ((is.finite(r) & (r < 0.05 | r > 20)) | near(lo) | near(hi)) & moved     # a frozen parameter (not moved, e.g. IRT Dint = 0) is not the cause
  cat("\nNOTE: no standard errors (all RSE = NA) - the covariance step failed. Usually a part of the model is NOT supported\n",
      "by the data (e.g. a peripheral compartment or a flow the data cannot see): its parameter runs to 0 or to a bound.\n", sep = "")
  if (any(bad)) cat("Look at: ", paste(sprintf("%s = %s (start %s%s)", th$Parameter[bad], signif(est[bad], 3), signif(i0[bad], 3),
                                               ifelse(near(lo)[bad] | near(hi)[bad], ", at its bound", "")), collapse = ";  "), "\n", sep = "")
  cat("Try: remove that part of the model (fewer compartments / flows), fix (freeze) the parameter, or start it closer; then fit again.\n")
  invisible(th$Parameter[bad])
}

fm_report <- function(fit_dir) {
  ov <- tryCatch(utils::read.csv(file.path(fit_dir, "Overall.csv"), check.names = FALSE), error = function(e) NULL)
  if (!is.null(ov)) { cat("\n"); print(ov[, intersect(c("RetCode", "-2LL", "AIC", "BIC", "nParm", "nObs", "nSub"), names(ov)), drop = FALSE], row.names = FALSE) }
  th <- tryCatch(utils::read.csv(file.path(fit_dir, "theta.csv"), check.names = FALSE), error = function(e) NULL)
  if (!is.null(th)) {
    tt <- data.frame(Parameter = th$Parameter, Estimate = signif(eda_num(th$Estimate), 4),
                     RSE_pct = signif(100 * eda_num(th$Stderr) / abs(eda_num(th$Estimate)), 3))
    lb <- tt$Parameter == "tvlogitbio"
    if (any(lb)) tt <- rbind(tt, data.frame(Parameter = "bio (= ilogit)", Estimate = signif(1 / (1 + exp(-tt$Estimate[lb])), 4), RSE_pct = NA))
    cat("\nFixed effects (theta) and residual error:\n"); print(tt, row.names = FALSE)
    fm_se_hint(th, fit_dir)
    tryCatch(fm_report_weibull(stats::setNames(eda_num(th$Estimate), th$Parameter), fit_dir), error = function(e) cat("   (no absorption table:", conditionMessage(e), ")\n"))
    sc <- fm_secondary(fit_dir)
    if (!is.null(sc)) { cat("\nSecondary parameters (functions of the fixed effects):\n"); print(sc[, c("Parameter", "Estimate", "RSE_pct")], row.names = FALSE) }
  }
  # random effects: omega, CV% and shrinkage
  om <- if (!file.exists(file.path(fit_dir, "omega.csv"))) NULL else tryCatch(utils::read.csv(file.path(fit_dir, "omega.csv"), check.names = FALSE, colClasses = "character"), error = function(e) NULL)
  if (!is.null(om)) {
    etas <- setdiff(names(om), c("Scenario", "Label")); i0 <- which(om$Label == "Omega")[1]
    if (!is.na(i0) && length(etas)) {
      blk <- om[seq(i0 + 1, length.out = length(etas)), , drop = FALSE]; blk <- blk[blk$Label %in% etas, , drop = FALSE]
      v <- vapply(seq_len(nrow(blk)), function(i) eda_num(blk[i, blk$Label[i]])[1], numeric(1))
      sh <- om[om$Label == "Shrinkage", , drop = FALSE]
      shv <- if (nrow(sh)) vapply(blk$Label, function(e) eda_num(sh[[e]][1]), numeric(1)) else rep(NA, length(v))
      cat("\nRandom effects (omega; CV% = 100*sqrt(exp(omega)-1)):\n")
      print(data.frame(Eta = blk$Label, Omega = signif(v, 4), CV_pct = signif(100 * sqrt(exp(v) - 1), 3),
                       Shrinkage_pct = signif(100 * shv, 3)), row.names = FALSE)
    }
  }
  lg <- file.path(fit_dir, "nlme7engine.log")
  if (file.exists(lg)) { l <- readLines(lg, warn = FALSE); cv <- grep("onvergence|return code", l, value = TRUE)
    if (length(cv)) cat(paste0("   ", trimws(utils::tail(cv, 2))), sep = "\n") }
}

# likelihood ratio test (chi-square) between nested models
fm_lrt <- function(a, b) {
  d <- a$ofv - b$ofv; df <- b$npar - a$npar
  p <- if (is.finite(d) && is.finite(df) && df > 0) (if (d > 0) stats::pchisq(d, df, lower.tail = FALSE) else 1) else NA
  la <- fm_lab(a); lb <- fm_lab(b)
  hr(sprintf("LIKELIHOOD RATIO TEST: %s vs %s", lb, la))
  cat(sprintf("   -2LL  %s = %.2f   |   %s = %.2f\n", la, a$ofv, lb, b$ofv))
  cat(sprintf("   drop in -2LL = %.2f, degrees of freedom = %d (extra parameters)\n", d, df))
  cat(sprintf("   chi-square p-value = %s  ->  %s\n", format.pval(p, digits = 3),
              if (isTRUE(p < FM_ALPHA)) sprintf("the %s model is significantly better (p < %s; critical drop %.2f)", lb, FM_ALPHA, stats::qchisq(1 - FM_ALPHA, df))
              else sprintf("NOT significantly better (p >= %s; a drop of %.2f is needed)", FM_ALPHA, stats::qchisq(1 - FM_ALPHA, df))))
  cat(sprintf("   AIC: %.2f -> %.2f\n", a$aic, b$aic))
  list(d = d, df = df, p = p, ref_lab = if (is.null(a$elim)) sprintf("%d cmt", a$ncmt) else la, ref_fit = a$fit_dir)
}

# is model a nested in model b?  (one more compartment, same elimination; or linear / MM only -> linear + MM)
fm_nested <- function(a, b) {
  if (!is.null(a$custom) || !is.null(b$custom)) return(FALSE)     # edited code: nesting unknown -> AIC comparison
  ea <- fm_elim_of(a$elim); eb <- fm_elim_of(b$elim)
  same_abs <- identical(fm_abs_tag(a$abs), fm_abs_tag(b$abs))
  (same_abs && ((b$ncmt == a$ncmt + 1L && ea == eb) || (b$ncmt == a$ncmt && ea != "both" && eb == "both"))) ||
    (b$ncmt == a$ncmt && ea == eb && fm_abs_nested(a$abs, b$abs))      # absorption: first < chain < transit
}
# LRT of a new model vs the model it is nested in (the reference model first, else the last nested one);
# not nested (e.g. MM only vs linear: no common sub-model) -> AIC comparison, no p-value
fm_lrt_ref <- function(models, ref, nw) {
  if (fm_nested(ref, nw)) return(fm_lrt(ref, nw))
  nst <- Filter(function(m) fm_nested(m, nw), models)
  if (length(nst)) return(fm_lrt(nst[[length(nst)]], nw))
  hr(sprintf("COMPARISON (not nested -> AIC): %s vs %s", fm_lab(nw), fm_lab(ref)))
  cat(sprintf("   -2LL: %.2f -> %.2f   |   AIC: %.2f -> %.2f   (%s)\n", ref$ofv, nw$ofv, ref$aic, nw$aic,
              if (isTRUE(nw$aic < ref$aic)) sprintf("lower AIC: the %s model is better", fm_lab(nw)) else sprintf("the %s model is not better", fm_lab(nw))))
  NULL
}
# suggested model: start from the first (simplest); a model significantly better (LRT) than the current
# suggestion, or with a lower AIC when it is not nested, becomes the suggestion
fm_best <- function(models) {
  best <- 1L
  if (length(models) > 1L) for (k in 2:length(models)) {
    m <- models[[k]]
    if (!is.null(m$lrt)) { if (isTRUE(m$lrt$p < FM_ALPHA) && identical(m$lrt$ref_fit, models[[best]]$fit_dir)) best <- k }
    else if (isTRUE(m$aic < models[[best]]$aic)) best <- k
  }
  best
}

# where the final files are (printed when the final model is chosen, and at the very end)
fm_final_box <- function(fdir, final, S, cmt_txt) {
  fdir <- normalizePath(fdir, winslash = "/", mustWork = FALSE)
  cat("\n", strrep("*", 78), "\n",
      "  FINAL MODEL (", cmt_txt, ") - saved in ONE folder, ready for Pirana:\n",
      "     ", fdir, "\n",
      "       .mdl  (final estimates)  : ", file.path(fdir, basename(final$mdl)), "\n",
      "       .mmdl (final estimates)  : ", file.path(fdir, basename(final$mmdl)), "\n",
      "       dataset used for the fit : ", file.path(fdir, basename(S$path)), "\n",
      "  The .mmdl reads the dataset in the same folder (##DATA ", basename(S$path), ").\n",
      "  Pirana: open this folder, select the .mmdl and run it.\n",
      strrep("*", 78), "\n", sep = "")
  try(.s3_write_index(quiet = TRUE), silent = TRUE)      # keep RESULTS_INDEX.txt up to date
}

# SECONDARY PARAMETERS of a fit (PML secondary(name = expression of the fixed effects), as in Phoenix): the engine writes
# Secondary.csv (estimate, SE by the delta method, CV%, 95 % CI). NULL when the model has none.
fm_secondary <- function(fit_dir) {
  f <- file.path(fit_dir, "Secondary.csv"); if (!file.exists(f)) return(NULL)
  s <- tryCatch(utils::read.csv(f, check.names = FALSE, colClasses = "character"), error = function(e) NULL)
  if (is.null(s) || !nrow(s) || !"Secondary" %in% names(s)) return(NULL)
  g <- function(k) if (k %in% names(s)) eda_num(s[[k]]) else rep(NA_real_, nrow(s))
  est <- g("Estimate"); se <- g("Stderr")
  data.frame(Parameter = s$Secondary, Estimate = signif(est, 4), SE = signif(se, 3), RSE_pct = signif(100 * se / abs(est), 3),
             CI95_low = signif(g("2.5% CI"), 4), CI95_high = signif(g("97.5% CI"), 4), check.names = FALSE)
}

# parameter table of a fit: estimates, SE, RSE%, 95% CI; omegas (CV%) and shrinkage
fm_param_table <- function(fit_dir, out_dir) {
  rd <- function(f) if (!file.exists(file.path(fit_dir, f))) NULL else tryCatch(utils::read.csv(file.path(fit_dir, f), check.names = FALSE, colClasses = "character"), error = function(e) NULL)
  th <- rd("theta.csv"); om <- rd("omega.csv"); oms <- rd("omega_stderr.csv")
  if (is.null(th)) { cat("   no theta.csv -> no parameter table.\n"); return(NULL) }
  hr("PARAMETER ESTIMATES (final model)")
  est <- eda_num(th$Estimate); se <- eda_num(th$Stderr)
  lo <- if ("2.5%CI" %in% names(th)) eda_num(th[["2.5%CI"]]) else est - 1.96 * se
  hi <- if ("97.5%CI" %in% names(th)) eda_num(th[["97.5%CI"]]) else est + 1.96 * se
  tt <- data.frame(Parameter = th$Parameter, Estimate = signif(est, 4), SE = signif(se, 3),
                   RSE_pct = signif(100 * se / abs(est), 3), CI95_low = signif(lo, 4), CI95_high = signif(hi, 4))
  lb <- tt$Parameter == "tvlogitbio"
  if (any(lb)) { il <- function(x) 1 / (1 + exp(-x))
    tt <- rbind(tt, data.frame(Parameter = "bio = ilogit(tvlogitbio)", Estimate = signif(il(est[lb]), 4), SE = NA, RSE_pct = NA,
                               CI95_low = signif(il(lo[lb]), 4), CI95_high = signif(il(hi[lb]), 4))) }
  cat("Fixed effects and residual error:\n"); print(tt, row.names = FALSE)
  ot <- NULL
  if (!is.null(om)) {
    etas <- setdiff(names(om), c("Scenario", "Label")); i0 <- which(om$Label == "Omega")[1]
    blk <- om[seq(i0 + 1, length.out = length(etas)), , drop = FALSE]; blk <- blk[blk$Label %in% etas, , drop = FALSE]
    v <- vapply(seq_len(nrow(blk)), function(i) eda_num(blk[i, blk$Label[i]])[1], numeric(1))
    sh <- om[om$Label == "Shrinkage", , drop = FALSE]
    shv <- if (nrow(sh)) vapply(blk$Label, function(e) eda_num(sh[[e]][1]), numeric(1)) else rep(NA, length(v))
    sev <- if (!is.null(oms)) vapply(blk$Label, function(e) { r <- oms[oms$Label == e, , drop = FALSE]; if (nrow(r) && e %in% names(r)) eda_num(r[[e]][1]) else NA }, numeric(1)) else rep(NA, length(v))
    ot <- data.frame(Eta = blk$Label, Omega = signif(v, 4), SE = signif(sev, 3), RSE_pct = signif(100 * sev / v, 3),
                     CV_pct = signif(100 * sqrt(exp(v) - 1), 3), Shrinkage_pct = signif(100 * shv, 3))
    cat("\nRandom effects (CV% = 100*sqrt(exp(omega)-1)):\n"); print(ot, row.names = FALSE)
  }
  f <- file.path(out_dir, "final_parameter_estimates.csv")
  utils::write.csv(tt, f, row.names = FALSE)
  if (!is.null(ot)) utils::write.csv(ot, file.path(out_dir, "final_random_effects.csv"), row.names = FALSE)
  sc <- fm_secondary(fit_dir)
  if (!is.null(sc)) { cat("\nSecondary parameters (secondary() of the model: functions of the fixed effects; SE by the delta method):\n")
    print(sc, row.names = FALSE); utils::write.csv(sc, file.path(out_dir, "final_secondary_parameters.csv"), row.names = FALSE) }
  W <- tryCatch(fm_report_weibull(stats::setNames(est, th$Parameter)), error = function(e) NULL)           # Weibull absorption: classical parameters
  if (!is.null(W)) utils::write.csv(W, file.path(out_dir, if ("Ka" %in% names(W)) "final_split_absorption_parameters.csv" else
    if ("MDT" %in% names(W)) "final_delay_absorption_parameters.csv" else "final_weibull_parameters.csv"), row.names = FALSE)
  cat("   written:", f, "\n")
  f
}
#<<< QC piece S24
#>>> QC piece S28: lines 5870-5884 of step3_make_mmdl_from_mdl.R

fm_compare <- function(models) {
  hr("MODEL COMPARISON (likelihood ratio test, chi-square)")
  tb <- do.call(rbind, lapply(models, function(m) data.frame(
    Model = fm_lab(m),
    `-2LL` = sprintf("%.2f", m$ofv), AIC = sprintf("%.2f", m$aic), nParm = m$npar,
    `vs` = if (is.null(m$lrt)) "" else if (!is.null(m$lrt$ref_lab)) m$lrt$ref_lab else sprintf("%d cmt", m$ncmt - 1),
    `drop -2LL` = if (is.null(m$lrt)) "" else sprintf("%.2f", m$lrt$d),
    df = if (is.null(m$lrt)) "" else as.character(m$lrt$df),
    `p-value` = if (is.null(m$lrt)) "" else format.pval(m$lrt$p, digits = 3),
    Significant = if (is.null(m$lrt)) "" else if (isTRUE(m$lrt$p < FM_ALPHA)) sprintf("yes (p < %s)", FM_ALPHA) else "no",
    check.names = FALSE)))
  print(tb, row.names = FALSE, right = FALSE)
  cat(sprintf("   (p-value: chi-square on the drop in -2LL, df = number of extra parameters; significant if p < %s)\n", FM_ALPHA))
}
#<<< QC piece S28
