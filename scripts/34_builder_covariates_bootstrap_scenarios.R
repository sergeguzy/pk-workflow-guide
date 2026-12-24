###############################################################################################
#  QC STEP 34 - Model builder: covariate search, bootstrap, profile, simulation, scenarios
#
#  Does:      Runs these analyses on a finished fit; the covariate search, profile and
#             simulation use scripts 11, 15 and 17.
#  Input:     A finished fit, the choices of the user
#  Output:    scm_log.csv, bootstrap and scenario tables
#  Check:     p-value limits; number of bootstrap replicates and how many converged
#
#  Source:    06_shiny_app/model_graph.R (copied word for word; do not edit here)
#
#  Functions: mg_scm_start, mg_scm_run, mg_boot_run, mg_prof_run, mg_sim_run, mg_scen_run,
#             mg_s3, mg_strip_val
###############################################################################################

#>>> QC piece G05: lines 1652-1928 of model_graph.R

# Starting values of a model whose covariate relations differ from those of the fit in fit_dir (a relation added or removed).
# An effect that starts at exactly 0 can stop the engine at once: a real covariate then looks worthless. Here, for every parameter
# whose relations change: T = ETA + the covariate effects of the fit = the full deviation of each subject from the typical value;
# linear regression of T on the covariates of the new model -> slopes = the effects, intercept = the change of the typical value,
# variance of the residuals / variance of the ETAs = the change of omega. Only starting values: NLME then estimates everything.
# A covariate that changes over time enters with its first value; the ratio of the variances is kept between 0.05 and 20.
mg_scm_start <- function(cur, new, est, fit_dir, d, idcol) {
  f <- file.path(fit_dir %||% "", "Eta.csv"); if (!length(est$th) || !file.exists(f)) return(est)
  et <- utils::read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
  if ("Scenario" %in% names(et)) et <- et[et$Scenario == et$Scenario[1], , drop = FALSE]
  idc <- intersect(c("ID", idcol, "ID1", "ID5"), names(et))[1]; if (is.na(idc) || !idcol %in% names(d)) return(est)
  id <- as.character(d[[idcol]]); ids <- as.character(et[[idc]]); cv <- new$covs; pv <- mg_params(new)
  key <- function(m, p) { r <- m$covrel[m$covrel$par == p & m$covrel$form != "iov", , drop = FALSE]; r[order(r$cov), , drop = FALSE] }
  # the design columns of the relations of one parameter, named like the effects of the model; NULL = a form not handled here
  dsg <- function(r, p, add) { X <- list()
    for (i in seq_len(nrow(r))) { k <- match(r$cov[i], cv$name); if (is.na(k) || !r$cov[i] %in% names(d)) return(NULL)
      v <- suppressWarnings(as.numeric(as.character(d[[r$cov[i]]]))); ok <- is.finite(v); x <- unname(tapply(v[ok], id[ok], function(z) z[1])[ids])
      dn <- paste0("d", p, "d", r$cov[i]); ctr <- suppressWarnings(as.numeric(cv$center[k])); if (!is.finite(ctr)) ctr <- 1
      if (r$form[i] == "cat") for (l in setdiff(mg_lev(cv$levels[k]), cv$ref[k])) X[[paste0(dn, mg_levtag(l))]] <- as.numeric(x == as.numeric(l))
      else if (add && r$form[i] %in% c("power", "exp", "lin")) X[[dn]] <- x - ctr
      else if (r$form[i] == "power") X[[dn]] <- log(x / ctr) else if (r$form[i] == "exp") X[[dn]] <- x - ctr else return(NULL) }
    X }
  for (p in unique(c(cur$covrel$par, new$covrel$par))) { a <- key(cur, p); b <- key(new, p); e <- paste0("n", p); tv <- paste0("tv", p)
    if (identical(paste(a$cov, a$form, a$expr), paste(b$cov, b$form, b$expr)) || !e %in% names(et) || !tv %in% names(est$th)) next
    lo <- pv$lower[match(p, pv$name)]; add <- grepl("^logit|^dlogit", p) || is.na(lo) || lo < 0        # the same rule as mg_cov_model
    XA <- tryCatch(suppressWarnings(dsg(a, p, add)), error = function(e) NULL); XB <- tryCatch(suppressWarnings(dsg(b, p, add)), error = function(e) NULL); if (is.null(XA) || is.null(XB)) next
    y0 <- suppressWarnings(as.numeric(et[[e]])); y <- y0; if (!all(names(XA) %in% names(est$th))) next
    for (n in names(XA)) y <- y + est$th[[n]] * XA[[n]]
    D <- do.call(cbind, c(list(rep(1, length(y))), XB)); g <- is.finite(y) & rowSums(!is.finite(D)) == 0; if (sum(g) < ncol(D) + 3L) next
    q <- stats::lm.fit(D[g, , drop = FALSE], y[g]); co <- unname(q$coefficients); co[!is.finite(co)] <- 0
    est$th[[tv]] <- if (add) est$th[[tv]] + co[1] else est$th[[tv]] * exp(co[1])
    for (j in seq_along(XB)) est$th[[names(XB)[j]]] <- signif(co[j + 1L], 4)
    v0 <- stats::var(y0[g]); w <- stats::var(q$residuals) / v0
    if (e %in% names(est$om) && is.finite(w) && v0 > 0) est$om[[e]] <- est$om[[e]] * min(20, max(0.05, w)) }
  est }

# ---- covariate search (SCM) of a drawn model. Runs in the step 3 process (tab 3): the step 3 SCM (scm_run:
# forward inclusion / backward elimination, chi-square on the drop in -2LL) with step 3 fits (fm2_fit: validation,
# reuse of identical fits); every candidate model = the drawn model + the relations, written by mg_pml.
# spec_file (.rds): m (base model: the relations not tested), cands (par, cov, form, expr, init), map, data_file
# (in rd), estargs, host, rd, afwd, abwd. Result: rd/scm_result.rds (covrel of the final model, fit folder).
mg_scm_run <- function(spec_file) {
  B <- readRDS(spec_file); ctx <- list(mdir = B$rd); cv <- B$m$covs
  rels <- lapply(seq_len(nrow(B$cands)), function(i) { r <- B$cands[i, , drop = FALSE]; k <- match(r$cov, cv$name); ct <- identical(cv$type[k], "cat")
    list(par = r$par, cov = r$cov, term = r$cov, type = if (ct) "cat" else "cont", levels = if (ct) setdiff(mg_lev(cv$levels[k]), cv$ref[k]) else character(0),
         center = suppressWarnings(as.numeric(cv$center[k])), row = r, freeze = FALSE) })
  build <- function(est, rr) { m <- B$m                       # + the relations; starting values = the estimates of the current model
    for (r in rr) m$covrel <- rbind(m$covrel, r$row)
    th <- est$th; pv <- mg_params(m)
    if (length(th)) { cfx <- mg_cov_model(m, pv)$fx$name
      for (n in names(th)) { b <- sub("^tv", "", n)
        if (n %in% cfx) m <- mg_set_par(m, n, value = th[[n]]) else if (startsWith(n, "tv") && b %in% pv$name) m <- mg_set_par(m, b, value = th[[n]]) } }
    om <- est$om; for (e in names(om)) { p <- sub("^n", "", e); if (p %in% pv$name && is.finite(om[[e]]) && om[[e]] > 0) m <- mg_set_par(m, p, omega = om[[e]]) }
    m }
  rid <- function(rr) if (length(rr)) paste(vapply(rr, function(r) paste0(r$par, "-", r$cov), ""), collapse = ", ") else "none"
  dd <- if (file.exists(B$data_file)) tryCatch(utils::read.csv(B$data_file, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA", ".")), error = function(e) NULL)
  if (!is.null(dd)) names(dd)[1] <- sub("^#+\\s*", "", names(dd)[1]); idc <- sub("^id=", "", grep("^id=", B$map, value = TRUE)[1])
  tag_est <- function(r) { if (!is.null(r)) { r$est$from <- r$fit_dir; r$est$cmod <- r$model; r$est$ofv0 <- r$ofv }; r }     # the fit behind these estimates
  # starting values from the individual effects of the current fit; a larger model that ends above the smaller one it contains did
  # not finish: fitted again from the plain starting values, the better of the two is kept
  fit <- function(est, rr, tag) { e1 <- if (is.null(est$from) || is.null(dd) || is.na(idc)) est else tryCatch(mg_scm_start(est$cmod, build(est, rr), est, est$from, dd, idc), error = function(e) est)
    r <- fit0(e1, rr, tag); more <- !is.null(est$cmod) && length(rr) + nrow(B$m$covrel) > nrow(est$cmod$covrel)
    if (more && !identical(e1$th, est$th) && (is.null(r) || r$ofv > est$ofv0 + 0.01)) {
      cat("   this fit did not improve on the smaller model it contains: fitted again from the starting value 0 of the effect\n")
      r2 <- fit0(est, rr, paste0(tag, "r")); if (!is.null(r2) && (is.null(r) || r2$ofv < r$ofv)) r <- r2 }
    tag_est(r) }
  fit0 <- function(est, rr, tag) { m <- build(est, rr); l <- mg_pml(m); l[1] <- sub("^\\s*[A-Za-z_][A-Za-z0-9_]*\\s*\\(", "test(", l[1])
    mp <- B$map; used <- names(mg_cov_model(m)$decl); have <- sub("=.*$", "", mp)       # covariates of this model: mapped (column of the same name)
    if (length(used)) mp <- c(mp, paste0(setdiff(used, have), "=", setdiff(used, have)))
    r <- tryCatch(fm2_fit(ctx, paste0("scm_", tag), l, mp, paste0(B$stem, " + covariates: ", rid(rr), " (Model builder SCM)"),
                          B$data_file, B$estargs, B$host, est, list()), error = function(e) { cat("   fit error:", conditionMessage(e), "\n"); NULL })
    if (!is.null(r)) r$model <- m
    r }
  scm_fit1 <<- function(ctx, base, est, rels, estargs, host, tag) fit(est, rels, tag)      # used by scm_run
  hr(sprintf("COVARIATE SEARCH (SCM) - model %s from the Model builder", B$stem))
  cat("Relations tested:", rid(rels), "\n")
  kept0 <- B$m$covrel; if (nrow(kept0)) cat("Always in the model (not tested):", paste(paste0(kept0$par, "-", kept0$cov, " (", kept0$form, ")"), collapse = ", "), "\n")
  cat(sprintf("Forward inclusion p < %s, backward elimination p < %s; folder %s\n", B$afwd, B$abwd, B$rd))
  hr("SCM - base model (without the tested relations)")
  base <- if (!is.null(B$base_fit)) { cat("Base model = the fit", basename(B$base_fit$fit_dir), "(already done)\n"); B$base_fit } else fit(list(), list(), "base")
  if (is.null(base)) { cat("The base model fit failed -> no covariate search.\n"); return(invisible(NULL)) }
  base$model <- B$m; base <- tag_est(base)
  res <- scm_run(ctx, base, list(rels = rels, afwd = B$afwd, abwd = B$abwd), B$estargs, B$host)
  logf <- file.path(B$rd, "scm_log.csv"); utils::write.csv(res$log, logf, row.names = FALSE)
  fin <- res$final; fm <- if (!is.null(fin$model)) fin$model else build(fin$est, res$rels)
  fx <- mg_cov_model(fm)$fx; th <- fin$est$th
  eff <- if (nrow(fx)) data.frame(Effect = fx$name, Estimate = signif(unname(th[fx$name]), 4)) else NULL
  hr("SCM SUMMARY (Model builder)")
  cat(sprintf("Base model     : -2LL = %.3f\n", base$ofv))
  cat(sprintf("After forward  : %s  (-2LL = %.3f)\n", rid(res$fwd_rels), res$fwd$ofv))
  cat(sprintf("After backward : %s  (-2LL = %.3f)\n", rid(res$rels), fin$ofv))
  if (!is.null(eff)) { cat("\nCovariate effects of the final model:\n"); print(eff, row.names = FALSE, right = FALSE) }
  cat("\nAll SCM fits and p-values:", logf, "\nFinal model fit:", fin$fit_dir,
      "\n\n-> Model builder > Run > 'Take the SCM result into the model', then 'Run from here' for the VPC / FINAL folder.\n")
  saveRDS(list(covrel = fm$covrel, fit_dir = fin$fit_dir, ofv = fin$ofv, base_ofv = base$ofv, selected = rid(res$rels), t = Sys.time()),
          file.path(B$rd, "scm_result.rds"))
  invisible(res)
}
# ==== BOOTSTRAP of a finished fit (RsNLME bootstrap): resample the subjects with replacement, refit each replicate ====
# the model of the fit (fitted_model.mmdl) with its FINAL estimates (dmp.txt) as the initial values of every replicate;
# no standard errors per replicate (not needed, faster); replicates run in parallel (Multicore, 'cores' at once).
# Output in spec$rd: the RsNLME Boot*.csv files + BOOT_SUMMARY.csv (fit estimate, its SE if any, bootstrap median,
# confidence interval, RSE) + BOOT_HISTOGRAMS.pdf + boot_result.rds (read by the app)
mg_boot_run <- function(spec_file) {
  B <- readRDS(spec_file); fd <- B$fit_dir; rd <- B$rd
  hr(sprintf("BOOTSTRAP - %s (%d replicates)", basename(fd), as.integer(B$nrep)))
  mm <- readLines(file.path(fd, "fitted_model.mmdl"), warn = FALSE)
  dat <- trimws(sub("^##DATA\\s+", "", grep("^##DATA", mm, value = TRUE)[1]))
  src <- file.path(dirname(fd), dat); if (!file.exists(src)) src <- dat
  if (!file.exists(src)) stop("the dataset of the fit was not found: ", dat, call. = FALSE)
  dir.create(rd, recursive = TRUE, showWarnings = FALSE); unlink(file.path(rd, "boot_result.rds"))
  file.copy(src, file.path(rd, basename(src)), overwrite = TRUE)
  mm <- sub("^##DATA .*$", paste0("##DATA ", basename(src)), mm)
  i_e <- grep("^##ESTARGS", mm); if (length(i_e) > 1) mm <- mm[seq_len(i_e[2] - 1L)]    # one estimation only
  mf <- file.path(rd, "boot_model.mmdl"); writeLines(mm, mf)
  wd <- file.path(rd, "work"); unlink(wd, recursive = TRUE)
  A <- Certara.RsNLME:::.build_model_from_mmdl(mmdlfile = mf, directoryToRun = wd)
  pr <- A$params; if (is.list(pr) && !inherits(pr, "NlmeEngineExtraParams")) pr <- pr[[1]]
  # the final estimates of the fit -> initial values of every replicate
  if (file.exists(file.path(fd, "dmp.txt"))) {
    tm <- tryCatch(Certara.NLME8::UpdateMDLfrom_dmptxt(dmpfile = "dmp.txt", SharedWorkingDir = fd, model_file = file.path(fd, "test.mdl"),
                                                         compile = FALSE, output_file = file.path(rd, "boot_start.mdl")), error = function(e) NULL)
    nm <- if (!is.null(tm) && file.exists(tm)) tm else file.path(fd, "test_new.mdl")
    if (file.exists(nm)) { A$model@statements <- as.list(readLines(nm, warn = FALSE)); cat("Initial values = the final estimates of", basename(fd), "\n") }
  } else cat("dmp.txt not found: the initial values of the fitted model are used.\n")
  pr@xstderr <- 0L                                            # no standard errors in the replicates
  cores <- max(1L, as.integer(B$cores))
  host <- Certara.RsNLME::hostParams(parallelMethod = if (cores > 1L) "Multicore" else "None", hostName = "local",
                                     numCores = cores, sharedDirectory = wd)
  bp <- Certara.RsNLME::BootstrapParams(numReplicates = as.integer(B$nrep), numRetries = as.integer(B$retries),
                                        randomNumSeed = as.integer(B$seed), confidenceLevel = as.numeric(B$ci),
                                        stratifyColumns = if (length(B$strat)) paste(B$strat, collapse = ",") else "")
  cat(sprintf("Replicates %d, seed %d, confidence level %s %%, retries %d, %d at a time%s\nFolder: %s\n\n", as.integer(B$nrep), as.integer(B$seed),
              B$ci, as.integer(B$retries), cores, if (length(B$strat)) paste0(", stratified by ", paste(B$strat, collapse = ", ")) else "", rd))
  t0 <- Sys.time()
  r <- Certara.RsNLME::bootstrap(A$model, hostPlatform = host, params = pr, bootParams = bp)
  for (f in list.files(wd, "^Boot.*\\.csv$", full.names = TRUE)) file.copy(f, rd, overwrite = TRUE)
  rdcsv <- function(f) { p <- file.path(rd, f); if (file.exists(p)) utils::read.csv(p, check.names = FALSE, stringsAsFactors = FALSE) else NULL }
  bo <- rdcsv("BootOverall.csv"); bt <- rdcsv("BootTheta.csv"); boc <- rdcsv("BootOmegaCI.csv"); bsc <- rdcsv("BootSigmaCI.csv")
  nok <- if (!is.null(bo)) sum(bo$ReturnCode %in% 1:3) else NA_integer_
  th <- tryCatch(utils::read.csv(file.path(fd, "theta.csv"), check.names = FALSE, stringsAsFactors = FALSE), error = function(e) NULL)
  lo <- grep("^[0-9.]+%$", names(bt), value = TRUE)          # 2.5% / 97.5% (not CV%)
  S <- NULL
  if (!is.null(bt)) { k <- if (!is.null(th)) match(bt$Parameter, th$Parameter) else rep(NA_integer_, nrow(bt))
    est <- if (!is.null(th)) suppressWarnings(as.numeric(th$Estimate[k])) else NA_real_
    se <- if (!is.null(th) && "Stderr" %in% names(th)) suppressWarnings(as.numeric(th$Stderr[k])) else NA_real_
    S <- data.frame(Parameter = bt$Parameter, Type = ifelse(grepl("Eps$", bt$Parameter), "residual SD", "fixed effect"), Estimate = signif(est, 5),
                    `RSE % (fit)` = ifelse(is.finite(se) & is.finite(est) & est != 0, signif(100 * se / abs(est), 3), NA),
                    `Bootstrap median` = signif(bt$Median, 5), `Bootstrap mean` = signif(bt$Mean, 5),
                    `RSE % (bootstrap)` = ifelse(is.finite(bt$Mean) & bt$Mean != 0, signif(100 * bt$Stderr / abs(bt$Mean), 3), NA),
                    Lower = signif(bt[[lo[1]]], 5), Upper = signif(bt[[lo[2]]], 5), check.names = FALSE) }
  ex <- function(x, nm, ty) { if (is.null(x) || !nrow(x)) return(NULL); if ("Diagonal" %in% names(x)) x <- x[as.logical(x$Diagonal), , drop = FALSE]
    l2 <- grep("^[0-9.]+%$", names(x), value = TRUE); x[[nm]] <- sub("^([A-Za-z0-9_]+?)_\\1$", "\\1", x[[nm]], perl = TRUE)   # nV_nV -> nV
    data.frame(Parameter = x[[nm]], Type = ty, Estimate = NA, `RSE % (fit)` = NA, `Bootstrap median` = signif(x$Median, 5), `Bootstrap mean` = signif(x$Mean, 5),
               `RSE % (bootstrap)` = ifelse(x$Mean != 0, signif(100 * x$Stderr / abs(x$Mean), 3), NA),
               Lower = signif(x[[l2[1]]], 5), Upper = signif(x[[l2[2]]], 5), check.names = FALSE) }
  sg <- ex(bsc, "Sigma", "residual SD"); if (!is.null(sg) && !is.null(S)) sg <- sg[!sg$Parameter %in% S$Parameter, , drop = FALSE]   # sigma already a fixed effect
  S <- rbind(S, ex(boc, "Omega", "omega (variance)"), sg)
  # estimates of the omegas of the fit (diagonal of omega.csv)
  om <- tryCatch(utils::read.csv(file.path(fd, "omega.csv"), check.names = FALSE, stringsAsFactors = FALSE), error = function(e) NULL)
  if (!is.null(S) && !is.null(om)) for (i in which(S$Type == "omega (variance)")) { j <- match(S$Parameter[i], om$Label)
    if (!is.na(j) && S$Parameter[i] %in% names(om)) S$Estimate[i] <- signif(suppressWarnings(as.numeric(om[j, S$Parameter[i]])), 5) }
  if (!is.null(S) && !is.null(th)) for (i in which(S$Type == "residual SD")) { j <- match(S$Parameter[i], th$Parameter)
    if (!is.na(j)) S$Estimate[i] <- signif(suppressWarnings(as.numeric(th$Estimate[j])), 5) }
  if (!is.null(S)) { names(S)[names(S) == "Lower"] <- sprintf("%s %% CI lower", B$ci); names(S)[names(S) == "Upper"] <- sprintf("%s %% CI upper", B$ci)
    utils::write.csv(S, file.path(rd, "BOOT_SUMMARY.csv"), row.names = FALSE, na = "") }
  # histograms of the replicates, with the estimate of the fit (red) and the interval (dashed)
  st <- rdcsv("BootThetaStacked.csv")
  if (!is.null(st) && nrow(st)) try({ grDevices::pdf(file.path(rd, "BOOT_HISTOGRAMS.pdf"), width = 10, height = 7.5)
    ps <- unique(st$Theta); graphics::par(mfrow = c(3, 3), mar = c(4, 4, 2.5, 1))
    for (p in ps) { v <- st$Value[st$Theta == p]; v <- v[is.finite(v)]; if (!length(v)) next
      graphics::hist(v, breaks = 20, main = p, xlab = "estimate in the replicates", col = "#cfe3f2", border = "white")
      e <- if (!is.null(S)) S$Estimate[match(p, S$Parameter)] else NA
      if (is.finite(e)) graphics::abline(v = e, col = "red", lwd = 2)
      graphics::abline(v = stats::quantile(v, c((1 - B$ci / 100) / 2, 1 - (1 - B$ci / 100) / 2)), lty = 2) }
    grDevices::dev.off() }, silent = TRUE)
  mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  hr("BOOTSTRAP SUMMARY")
  cat(sprintf("%s of %d replicates converged (return code 1-3) in %.1f min.\n\n", nok, as.integer(B$nrep), mins))
  if (!is.null(S)) print(S, row.names = FALSE, right = FALSE)
  cat("\nFiles:", file.path(rd, "BOOT_SUMMARY.csv"), "and BOOT_HISTOGRAMS.pdf; every replicate: BootThetaStacked.csv\n")
  saveRDS(list(summary = S, nok = nok, nrep = as.integer(B$nrep), fit_dir = fd, ci = B$ci, mins = mins, t = Sys.time()), file.path(rd, "boot_result.rds"))
  invisible(S)
}

# ==== LIKELIHOOD PROFILE of a finished fit (as the Phoenix 'Profile' run): fm_profile of step 3 ====
# spec: fit_dir, rd (output folder), nse (range in SE), npts, level, cores, pars (empty = every estimated fixed effect)
mg_prof_run <- function(spec_file) {
  B <- readRDS(spec_file)
  fm_profile(B$fit_dir, B$rd, cores = B$cores, nse = B$nse, npts = B$npts, level = B$level, pars = B$pars)
}

# ==== SIMULATION OF NEW DOSING REGIMENS with a finished fit ("what if"): fm_simulate of step 3 ====
# spec: fit_dir, rd (output folder), regimens (text: amount, interval, doses[, infusion duration] per line), dose_to, nsub,
# iiv, unc, tend, low, high, seed
mg_sim_run <- function(spec_file) {
  B <- readRDS(spec_file)
  fm_simulate(B$fit_dir, B$rd, B$regimens, dose_to = B$dose_to, nsub = B$nsub, iiv = B$iiv, unc = B$unc, tend = B$tend,
              low = B$low, high = B$high, seed = B$seed)
}

# ==== COVARIATE SCENARIOS (as in Phoenix): each scenario = a set of parameter-covariate relations chosen by the user ====
# every scenario = the base model (the model without any of the relations used by the scenarios) + its relations, fitted
# one after the other (an identical earlier fit is reused); compared by -2LL, AIC, BIC and the likelihood ratio test
# against the base model. Output in spec$rd: SCENARIOS_RESULTS.csv + scen_result.rds (read by the app)
mg_scen_run <- function(spec_file) {
  B <- readRDS(spec_file); ctx <- list(mdir = B$rd); cv <- B$m$covs
  hr(sprintf("COVARIATE SCENARIOS - model %s from the Model builder (%d scenarios)", B$stem, length(B$scen)))
  unlink(file.path(B$rd, "scen_result.rds"))
  row_of <- function(key) { pc <- strsplit(key, "|", fixed = TRUE)[[1]]; k <- match(pc[2], cv$name)
    old <- match(key, B$old_key); form <- if (identical(cv$type[k], "cat")) "cat" else "power"; expr <- ""
    if (!is.na(old) && B$old_form[old] %in% c("power", "exp", "lin", "expr")) { form <- B$old_form[old]; expr <- B$old_expr[old] }
    mg_df(par = pc[1], cov = pc[2], form = form, expr = expr, init = NA_real_) }
  fit1 <- function(keys, tag, label) { m <- B$m; for (k in keys) m$covrel <- rbind(m$covrel, row_of(k))
    l <- mg_pml(m); l[1] <- sub("^\\s*[A-Za-z_][A-Za-z0-9_]*\\s*\\(", "test(", l[1])
    mp <- B$map; used <- names(mg_cov_model(m)$decl); have <- sub("=.*$", "", mp)
    if (length(used)) mp <- c(mp, paste0(setdiff(used, have), "=", setdiff(used, have)))
    hr(sprintf("SCENARIO %s: %s", label, if (length(keys)) gsub("|", "-", paste(keys, collapse = ", "), fixed = TRUE) else "no tested relation (base)"))
    r <- tryCatch(fm2_fit(ctx, paste0("sc_", tag), l, mp, paste0(B$stem, " - scenario ", label, " (Model builder)"),
                          B$data_file, B$estargs, B$host, list(), list()), error = function(e) { cat("   fit error:", conditionMessage(e), "\n"); NULL })
    ov <- if (!is.null(r)) tryCatch(utils::read.csv(file.path(r$fit_dir, "Overall.csv"), check.names = FALSE), error = function(e) NULL) else NULL
    list(keys = keys, fit_dir = if (!is.null(r)) r$fit_dir else NA_character_, covrel = m$covrel, ov = ov) }
  tagof <- function(s) substr(gsub("[^A-Za-z0-9]+", "_", s), 1, 24)
  res <- list()
  if (isTRUE(B$base)) res[["(base)"]] <- fit1(character(0), "base", "(base)")
  for (nm in names(B$scen)) res[[nm]] <- fit1(B$scen[[nm]], tagof(nm), nm)
  g <- function(o, k) if (!is.null(o) && k %in% names(o)) suppressWarnings(as.numeric(o[[k]][1])) else NA_real_
  T <- do.call(rbind, lapply(names(res), function(nm) { x <- res[[nm]]
    data.frame(Scenario = nm, Relations = if (length(x$keys)) gsub("|", "-", paste(x$keys, collapse = ", "), fixed = TRUE) else "none",
               `-2LL` = g(x$ov, "-2LL"), NPar = g(x$ov, "nParm"), AIC = g(x$ov, "AIC"), BIC = g(x$ov, "BIC"),
               RetCode = g(x$ov, "RetCode"), Condition = g(x$ov, "Condition"), Fit = basename(x$fit_dir), check.names = FALSE) }))
  b <- T[T$Scenario == "(base)", , drop = FALSE]
  T$dOFV <- if (nrow(b)) T$`-2LL` - b$`-2LL`[1] else NA_real_
  T$df <- if (nrow(b)) T$NPar - b$NPar[1] else NA_real_
  T$p <- ifelse(is.finite(T$dOFV) & T$df > 0, signif(stats::pchisq(-T$dOFV, T$df, lower.tail = FALSE), 3), NA)
  T$`Best AIC` <- ifelse(is.finite(T$AIC) & T$AIC == min(T$AIC, na.rm = TRUE), "<-", "")
  T$`Best BIC` <- ifelse(is.finite(T$BIC) & T$BIC == min(T$BIC, na.rm = TRUE), "<-", "")
  T <- T[order(T$AIC), c("Scenario", "Relations", "-2LL", "NPar", "dOFV", "df", "p", "AIC", "BIC", "Best AIC", "Best BIC", "RetCode", "Condition", "Fit"), drop = FALSE]
  utils::write.csv(T, file.path(B$rd, "SCENARIOS_RESULTS.csv"), row.names = FALSE, na = "")
  hr("SCENARIOS SUMMARY (sorted by AIC)")
  P <- T; P$`-2LL` <- round(P$`-2LL`, 2); P$dOFV <- round(P$dOFV, 2); P$AIC <- round(P$AIC, 2); P$BIC <- round(P$BIC, 2); P$Condition <- signif(P$Condition, 3)
  print(P[, setdiff(names(P), "Fit")], row.names = FALSE, right = FALSE)
  cat("\ndOFV, df, p: likelihood ratio test against the base model. Table:", file.path(B$rd, "SCENARIOS_RESULTS.csv"),
      "\n-> Model builder > Run > 'Take this scenario into the model', then 'Run from here' for the VPC / FINAL folder.\n")
  saveRDS(list(table = T, fits = lapply(res, function(x) list(fit_dir = x$fit_dir, covrel = x$covrel)), t = Sys.time()), file.path(B$rd, "scen_result.rds"))
  invisible(T)
}

# ==== AUTOMATIC ROUTE: structural models in order (LRT) -> ETA-covariate screening -> SCM -> final run -> report ====
# Rules (placeholders, to refine):
#   structure : the models chosen, IN THE ORDER the user picked them, each compared with the best so far. At each
#               number of compartments the lag time variant (if chosen) is tested against the variant without (LRT,
#               alpha a_str); the Tlag choice of the best model carries to the next number of compartments; one more
#               compartment is kept only if the LRT says so, else no more compartments. Absorption models (oral bolus:
#               1 / 2 transit compartments, transit statement, single / double / triple Weibull) go on the number of
#               compartments of the best model: nested -> LRT, not nested -> AIC; rejected by the LRT -> the next
#               models of the same family are not tested (an AIC loss does not stop the family). Once one is the
#               best, more compartments keep that absorption.
#   screening : every ETA of the best structural model versus every chosen covariate: continuous = linear regression
#               (H0: slope = 0), categorical = one-way ANOVA (H0: same mean in every group; = t-test for 2 groups);
#               p < a_eta -> the parameter-covariate relation goes into the SCM.
#   SCM       : forward p < afwd, backward p < abwd (mg_scm_run); continuous = power (centred on the median),
#               categorical = one effect per level other than the most frequent (reference).
#   final     : refit with the final estimates; GOF (also by the categorical covariates kept), ETA vs covariates,
#               SE table, VPC stratified by the categorical covariates kept, FINAL_MODEL folder; report (Word + HTML).

# estimates of a fit (est$th: tvV, CEps, dCldWT ...; est$om: nV ...) -> initial values of model m; new peripheral
# compartments: Vk and Clk from the curve stripping of the data (est$strip, see fm_strip_all in step 3); when it is not
# possible (negative values ...): the backup rule V2 = V3 = V, Cl2 = Cl3 = Cl
mg_s3 <- function(f) if (exists(f, mode = "function")) get(f, mode = "function") else if (exists("mb_e3", mode = "function")) mb_e3()[[f]] else NULL
# starting value of a new peripheral parameter p (V2, Cl2, Q, V3 ...) from the stripping; NULL = not available
mg_strip_val <- function(strip, pv, new, i, k, known) { if (is.null(strip)) return(NULL)
  kk <- suppressWarnings(as.integer(sub("^\\D+", "", pv$name[new]))); kk[!is.finite(kk)] <- 2L
  if (!all(c("volume", "dist") %in% pv$role[new[kk == k]])) return(NULL)              # both V and Cl of the compartment must be new
  v <- mg_s3("fm_strip_get")(strip, k, 1L + sum(pv$role == "volume" & grepl("^V[0-9]+$", pv$name)), "V2" %in% known)
  if (is.null(v)) NULL else v[[if (pv$role[i] == "volume") "V" else "Cl"]] }
#<<< QC piece G05
