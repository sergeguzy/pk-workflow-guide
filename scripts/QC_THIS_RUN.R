###############################################################################################
#  QC_THIS_RUN.R - checks one model-building run again, WITHOUT the app and without any of its functions
#
#  WHERE TO RUN IT   The app copies this file into the folder of every run (next to the fitmodel_... folders).
#                    RStudio: open it there and click Source. Or: Rscript QC_THIS_RUN.R
#                    From another place: put the folder of the run in RUN_FOLDER below.
#  WHAT IT NEEDS     Plain R. No package, no Certara engine, no licence: the fits are read, not run again.
#  WHAT TO EXPECT    One line per check: PASS, FAIL, or LOOK (a person must decide). The last line must say 0 FAIL.
#                    QC_RESULT.html and QC_RESULT.csv are written in the folder: the value of the app next to the value
#                    computed here.
#
#  WHAT IS CHECKED   1 Curve stripping: V2, Cl2, V3, Cl3 (from the mean profiles)    5 ETA versus covariates: p-values
#                    2 Starting values: the rule of each one, and the value the      6 Covariate search: every p-value and decision
#                      engine really started from (iniest.csv)                       7 Final parameter table
#                    3 Every fit: -2LL, AIC, BIC, residuals, CV%
#                    4 Comparison of the models: difference of -2LL, p-value, decision
###############################################################################################
RUN_FOLDER <- ""          # "" = the folder of this script

local({
  here <- local({ f <- tryCatch(sys.frames()[[1]]$ofile, error = function(e) NULL)
    if (is.null(f)) f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1]
    if ((is.null(f) || is.na(f)) && requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) f <- rstudioapi::getSourceEditorContext()$path
    if (length(f) && !is.na(f) && nzchar(f)) dirname(normalizePath(f, winslash = "/")) else getwd() })
  rd <- if (nzchar(RUN_FOLDER)) RUN_FOLDER else here
  if (nzchar(Sys.getenv("QC_RUN_FOLDER"))) rd <- Sys.getenv("QC_RUN_FOLDER")
  rd <- normalizePath(rd, winslash = "/", mustWork = TRUE)
  RES <- NULL; out <- Sys.getenv("QC_RUN_OUT", rd)
  csv <- function(...) { f <- file.path(...); if (!file.exists(f)) return(NULL)
    tryCatch(utils::read.csv(f, check.names = FALSE, stringsAsFactors = FALSE, fill = TRUE), error = function(e) NULL) }
  num <- function(x) suppressWarnings(as.numeric(as.character(x)))
  add <- function(part, item, app, here, status, how) RES <<- rbind(RES, data.frame(Part = part, Item = item, App = paste(app, collapse = ", "),
    Recomputed = paste(here, collapse = ", "), Status = status, How = how, stringsAsFactors = FALSE))
  # numbers: PASS when the relative difference is at most tol (or the difference at most abs)
  same <- function(a, b, tol, abs = 0) length(a) == length(b) && all(is.finite(a) & is.finite(b)) && all(abs(a - b) <= pmax(tol * pmax(abs(a), abs(b)), abs))
  cmp <- function(part, item, app, here, how, tol = 1e-3, abs = 0) { app <- num(app); here <- num(here)
    add(part, item, signif(app, 6), signif(here, 6), if (same(app, here, tol, abs)) "PASS" else "FAIL", how) }
  yes <- function(part, item, app, here, how) add(part, item, app, here, if (identical(as.character(app), as.character(here))) "PASS" else "FAIL", how)

  ov <- function(f) { x <- csv(rd, f, "Overall.csv"); if (is.null(x)) x <- csv(f, "Overall.csv"); if (is.null(x)) NULL else x[1, ] }
  theta <- function(f) { x <- csv(rd, f, "theta.csv"); if (is.null(x)) NULL else stats::setNames(num(x$Estimate), x$Parameter) }
  S <- csv(rd, "auto_structural_models.csv"); if (is.null(S)) S <- csv(rd, "structural_models.csv"); SET <- csv(rd, "scm_settings.csv"); I <- csv(rd, "initial_estimates.csv"); K <- csv(rd, "curve_stripping.csv"); P <- csv(rd, "mean_profiles.csv")
  rds <- function(f) { f <- file.path(rd, f); if (file.exists(f)) tryCatch(readRDS(f), error = function(e) NULL) }; spec <- rds("auto_spec.rds"); res <- rds("auto_result.rds")
  if (!all(c("Model", "Fit", "Compared with", "Decision", "-2LL", "NPar", "dOFV", "p", "Test") %in% names(S))) S <- NULL
  lim <- function(n, d) { v <- num(c(spec[[n]], SET[[n]])[1]); if (length(v) == 1 && is.finite(v)) v else d }

  # ---- 1. curve stripping: the kinetic parameters give back the slopes (eigenvalues of the rate matrix) and the mean profile
  part <- "1 Curve stripping"
  if (!is.null(K) && !is.null(P)) for (i in seq_len(nrow(K))) for (n in 2:3) {
    g <- function(p) num(K[[paste0(p, "_", n, "cmt")]][i]); lab <- sprintf("%s, %d compartments", K$Stratum[i], n)
    V <- g("V"); if (!length(V) || !is.finite(V)) { add(part, lab, "not possible", "-", "LOOK", paste("The earlier rule was used.", K$Note[i])); next }
    Vp <- g("V2"); Qp <- g("Cl2"); if (n == 3) { Vp <- c(Vp, g("V3")); Qp <- c(Qp, g("Cl3")) }
    M <- diag(c(-(g("Cl") + sum(Qp)) / V, -Qp / Vp)); M[1, -1] <- Qp / Vp; M[-1, 1] <- Qp / V          # amounts, dA/dt = M A
    e <- eigen(M); l <- -Re(e$values); w <- Re(e$vectors[1, ] * solve(e$vectors, c(num(K$Dose[i]), rep(0, n - 1)))) / V   # C after a bolus = sum(w exp(-l t))
    o <- order(l, decreasing = TRUE); l <- l[o]; w <- w[o]; app <- num(strsplit(K[[paste0("Slopes_", n, "cmt")]][i], ";")[[1]])
    cmp(part, paste0(lab, ": slopes (1/h)"), app, l, "eigenvalues of the rate matrix built from V, Cl, V2, Cl2 ... = the slopes read on the curve", 2e-3)
    p <- P[P$Stratum == K$Stratum[i], ]; t <- num(p$Time) - num(K$Tlag[i]); y <- num(p$Mean); ka <- num(K$Ka[i]); ti <- num(K$Tinf[i]); oral <- isTRUE(K$Route[i] == "oral")
    if (oral) w <- w * ka / (ka - l); if (is.finite(ti) && ti > 0) w <- w * (exp(l * ti) - 1) / (l * ti)
    pk <- t[which.max(y)]; u <- if (oral) t > pk else t >= max(pk, ti, na.rm = TRUE); q <- colSums(w * exp(-outer(l, t[u])))
    rms <- sqrt(mean((log(y[u]) - log(q))^2)); a <- g("RMS")
    cmp(part, paste0(lab, ": distance to the mean profile after the peak"), a, rms, "root mean square of log(observed mean) - log(sum of the exponentials)", 0.02, 2e-3)
    if (rms > 0.3) add(part, paste0(lab, ": quality"), signif(rms, 3), "0.3 or less", "LOOK", "the exponentials are far from the mean profile: the starting values are rough") }

  # ---- 2. starting values
  part <- "2 Starting values"; TP <- csv(rd, "transit_prefit.csv"); TF <- csv(rd, "transit_profile.csv")
  # pre-fit of the transit statement: the curve is computed again another way (numerical integral of the gamma input x the response of the
  # compartments); the distance to the mean profile must be the one written, and moving Ntr, Ktr or Ka by 10 % must not bring the curve closer
  if (!is.null(TP) && !is.null(TF)) { TP <- TP[1, ]; per <- c(2, 3)[vapply(2:3, function(j) isTRUE(is.finite(num(TP[[paste0("V", j)]]))), TRUE)]; V <- num(TP$V)
    shape <- function(Ntr, Ktr, Ka, f, t) { Cl <- num(TP$Cl) * f; Vp <- vapply(per, function(j) num(TP[[paste0("V", j)]]), 0); Qp <- vapply(per, function(j) num(TP[[paste0("Cl", j)]]), 0)
      if (length(per)) { M <- diag(c(-(Cl + sum(Qp)) / V, -Qp / Vp)); M[1, -1] <- Qp / Vp; M[-1, 1] <- Qp / V; e <- eigen(M); l <- -Re(e$values); w <- Re(e$vectors[1, ] * solve(e$vectors)[, 1]) } else { l <- Cl / V; w <- 1 }
      l[abs(l - Ka) < 1e-6 * Ka] <- Ka * (1 + 1e-5)
      vapply(t, function(T) { s <- seq(0, T, length.out = 2001); g <- stats::dgamma(s, Ntr + 1, Ktr); g[!is.finite(g)] <- 0; u <- T - s
        r <- colSums(w * Ka / (Ka - l) * (exp(-outer(l, u)) - rep(exp(-Ka * u), each = length(l)))); q <- g * r; sum((q[-1] + q[-2001]) / 2) * T / 2000 }, 0) }
    dis <- function(Ntr, Ktr, Ka, f) { d <- unlist(lapply(split(TF, TF$Stratum), function(p) { y <- num(p$Mean) / max(num(p$Mean)); c1 <- shape(Ntr, Ktr, Ka, f, num(p$Time)); c1 <- c1 / max(c1)
      h <- function(a) log(y + 0.01) - log(exp(a) * c1 + 0.01); h(stats::optimize(function(a) sum(h(a)^2), c(-1.5, 1.5))$minimum) })); sqrt(mean(d^2)) }
    q <- c(num(TP$Ntr), num(TP$Ktr), num(TP$Ka)); d0 <- dis(q[1], q[2], q[3], num(TP$Cl_factor)); how <- "root mean square of the log differences to transit_profile.csv, curve by numerical integration"
    cmp(part, "transit pre-fit: distance with the values of the rule", TP$Distance_rule, dis(num(TP$Ntr_rule), num(TP$Ktr_rule), num(TP$Ka_rule), 1), how, 0.03, 3e-3)
    cmp(part, "transit pre-fit: distance with the pre-fitted values", TP$Distance, d0, how, 0.03, 3e-3)
    nb <- unlist(lapply(1:3, function(j) vapply(c(0.9, 1.1), function(f) { z <- q; z[j] <- z[j] * f; dis(z[1], z[2], z[3], num(TP$Cl_factor)) }, 0)))
    yes(part, "transit pre-fit: Ntr, Ktr, Ka +/- 10 % not closer", "yes", if (all(nb >= d0 - 1e-3)) "yes" else "no", "the six neighbours give a larger distance") }
  # the absorption rate named in a rule: "2 x Ka", or for a model of the Guided tab "2 x Ka1", "2 x Ka1 / 4" (NA = not a parameter of this model: no check)
  rate_of <- function(ru, v) { s <- sub("^.* x ", "", ru); n <- sub(" .*$", "", s); a <- unname(v[n]); if (is.na(a) && n == "Ka") a <- unname(v["Ka1"]); a / (if (grepl(" / [0-9]+$", s)) num(sub("^.* / ", "", s)) else 1) }
  if (!is.null(I)) for (md in unique(I$Model)) { x <- I[I$Model == md, ]; v <- stats::setNames(num(x$Start), x$Parameter); r <- stats::setNames(if (is.null(x$Rule)) rep("", nrow(x)) else x$Rule, x$Parameter)
    k <- if (!is.null(S)) which(S$Model == md)[1] else NA; fit <- if (!is.na(k)) S$Fit[k] else ""
    for (p in x$Parameter) { ru <- r[[p]]; it <- paste0(md, ": ", p)
      if (grepl("^pre-fit on the mean profile", ru) && !is.null(TP)) cmp(part, it, v[[p]], if (p == "MTT") (num(TP$Ntr) + 1) / num(TP$Ktr) else num(TP[[p]]), if (p == "MTT") "(Ntr + 1) / Ktr of transit_prefit.csv" else "transit_prefit.csv")
      else if (grepl("^[0-9]+ x Ka", ru)) { if (is.finite(kr <- rate_of(ru, v))) cmp(part, it, v[[p]], num(sub(" x Ka.*", "", ru)) * kr, paste("Ktr = number of transit compartments x", sub("^[0-9]+ x ", "", ru))) }
      else if (grepl("^\\(Ntr \\+ 1\\) x Ka", ru)) { nt <- unname(v[sub("^Ktr", "Ntr", p)]); if (is.finite(nt) && is.finite(kr <- rate_of(ru, v))) cmp(part, it, v[[p]], (nt + 1) * kr, paste("Ktr = (Ntr + 1) x", sub("^.* x ", "", ru))) }
      else if (grepl("^MTT = ", ru)) { if (grepl("last chain", ru)) { ch <- which(grepl("[0-9] transit compartment", S$Model) & seq_len(nrow(S)) < k); f <- if (length(ch)) theta(S$Fit[max(ch)])
          N <- if (length(ch)) num(sub("^.*?([0-9]+) transit compartment.*$", "\\1", S$Model[max(ch)], perl = TRUE)); cmp(part, it, v[[p]], if (is.null(f)) NA else (v[["Ntr"]] + 1) / (N / f[["tvMTT"]]), "(Ntr + 1) / Ktr; Ktr = N / MTT of the last fit with N transit compartments") }
        else cmp(part, it, v[[p]], 1 / v[["Ka"]], "N / (N x Ka) = 1 / Ka") }
      else if (grepl("^backup rule: = ", ru)) cmp(part, it, v[[p]], v[[sub("^backup rule: = ", "", ru)]], paste(sub("^backup rule: = ", "", ru), "of the same model (curve stripping not possible)"))
      else if (grepl("^earlier rule: = ", ru)) cmp(part, it, v[[p]], v[[sub("^earlier rule: = ", "", ru)]], paste(sub("^earlier rule: = ", "", ru), "of the model before (curve stripping not possible)"))
      else if (grepl("^fitted Ktr of the chain", ru) && !is.null(S)) { ch <- which(grepl("transit compartment", S$Model) & S$Fit != "FAILED" & seq_len(nrow(S)) < k); f <- if (length(ch)) theta(S$Fit[max(ch)])
        cmp(part, it, v[[p]], if (is.null(f)) NA else f[["tvKtr"]], "the Ktr estimated in the last fit with 1 or 2 transit compartments") }
      else if (ru == "curve stripping" && !is.null(K)) { b <- v[[p]]; m <- function(co) { z <- num(K[[co]]); z <- z[is.finite(z)]; if (length(z)) stats::median(z) else NA }
        a <- c(m(paste0(p, "_2cmt")), if (paste0(p, "_3cmt") %in% names(K)) m(paste0(p, "_3cmt"))); a <- a[is.finite(a)]
        near <- if (length(a)) a[which.min(abs(a - b))] else NA; cmp(part, it, b, near, "median over the strata of curve_stripping.csv") }
      else if (grepl("^earlier rule", ru)) { s <- sub("[0-9]+$", "", p); n <- num(sub("^\\D+", "", p)); nm <- c(s, if (n > 2) paste0(s, 2:(n - 1)))
        cmp(part, it, v[[p]], mean(v[nm]), paste("average of", paste(nm, collapse = ", "), "(curve stripping not possible)")) }
      else if (grepl("^value of ", ru) && !is.null(S)) { ref <- sub("^value of ", "", ru); j <- which(S$Model == ref & S$Fit != "FAILED"); j <- j[j < k]
        if (length(j)) cmp(part, it, v[[p]], unname(theta(S$Fit[max(j)])[paste0("tv", p)]), paste("final estimate of", ref)) } }
    ini <- if (nzchar(fit)) csv(rd, fit, "iniest.csv")
    if (!is.null(ini)) { a <- stats::setNames(num(ini$init), sub("^tv", "", ini$parameter)); nm <- intersect(names(v), names(a))
      cmp(part, paste0(md, ": values used by the engine (", paste(nm, collapse = ", "), ")"), v[nm], a[nm], paste0("iniest.csv of ", fit, ", written by the NLME engine")) } }

  # ---- 3. every fit
  part <- "3 Fits"
  fd <- list.dirs(rd, recursive = TRUE); fd <- fd[grepl("^fitmodel_", basename(fd)) & file.exists(file.path(fd, "Overall.csv")) & !grepl("FINAL_|/SUBMISSION|/REPORT", sub(rd, "", fd, fixed = TRUE))]
  for (f in fd) { o <- csv(f, "Overall.csv")[1, ]; n <- sub(paste0(rd, "/"), "", f, fixed = TRUE); l2 <- num(o$`-2LL`)
    if (!is.finite(l2)) { add(part, n, "no -2LL", "-", "LOOK", "this fit did not converge: read its log"); next }
    cmp(part, paste0(n, ": -2LL"), l2, -2 * num(o$LogLik), "-2 x log-likelihood", 1e-6, 1e-4)
    cmp(part, paste0(n, ": AIC and BIC"), c(num(o$AIC), num(o$BIC)), l2 + num(o$nParm) * c(2, log(num(o$nObs))), "-2LL + 2 p;  -2LL + p log(number of observations)", 1e-5, 1e-3)
    r <- csv(f, "residuals.csv")
    if (!is.null(r) && all(c("DV", "IPRED", "IRES") %in% names(r))) { a <- num(r$IRES); b <- num(r$DV) - num(r$IPRED); w <- is.finite(a) & is.finite(b)
      if (any(w)) add(part, paste0(n, ": residuals"), sprintf("%d values", sum(w)), sprintf("largest difference %.2g", max(abs(a[w] - b[w]))),
          if (all(abs(a[w] - b[w]) <= 1e-3 * pmax(abs(num(r$DV)[w]), abs(num(r$IPRED)[w]), 1e-6))) "PASS" else "FAIL", "IRES = DV - IPRED, every observation") }
    th <- csv(f, "theta.csv"); if (!is.null(th) && all(c("Stderr", "CV%") %in% names(th))) { a <- num(th$`CV%`); b <- 100 * num(th$Stderr) / abs(num(th$Estimate)); w <- is.finite(a) & is.finite(b)
      if (any(w)) cmp(part, paste0(n, ": CV%"), abs(a[w]), b[w], "100 x standard error / estimate", 1e-3) }
    if (isTRUE(num(o$RetCode) > 3)) add(part, paste0(n, ": return code"), o$RetCode, "1 to 3", "LOOK", "the minimisation had a problem: read the log of this fit") }

  # ---- 4. comparison of the structural models
  part <- "4 Model comparison"; as <- lim("a_str", 0.05)
  if (!is.null(S)) for (i in seq_len(nrow(S))) { if (S$Fit[i] == "FAILED") { add(part, S$Model[i], "FAILED", "-", "LOOK", "the fit failed"); next }
    o <- ov(S$Fit[i]); if (is.null(o)) next
    cmp(part, paste0(S$Model[i], ": -2LL and parameters"), c(num(S$`-2LL`[i]), S$NPar[i]), c(num(o$`-2LL`), num(o$nParm)), paste("Overall.csv of", S$Fit[i]), 1e-6, 1e-3)
    if (is.na(S$`Compared with`[i]) || !nzchar(S$`Compared with`[i])) next
    j <- which(S$Model == S$`Compared with`[i] & S$Fit != "FAILED"); j <- j[j < i]; if (!length(j)) next
    b <- ov(S$Fit[max(j)]); d <- num(o$`-2LL`) - num(b$`-2LL`); it <- sprintf("%s against %s", S$Model[i], S$`Compared with`[i])
    cmp(part, paste0(it, ": difference of -2LL"), S$dOFV[i], d, "-2LL of the two fits", 1e-5, 2e-3)
    if (S$Decision[i] == "chosen by the user") { q <- num(o$nParm) - num(b$nParm); cmp(part, paste0(it, ": p-value"), S$p[i], if (d < 0) stats::pchisq(-d, q, lower.tail = FALSE) else 1, sprintf("chi-square, %d degree(s) of freedom; the choice is the user's", q), 2e-3, 1e-290); next }
    if (grepl("^FINAL MODEL", S$Decision[i])) next                                    # the chosen structure fitted again with more iterations
    said <- if (grepl("^(ACCEPTED|PK MODEL FOUND)", S$Decision[i])) "ACCEPTED" else "REJECTED"
    if (is.finite(num(S$p[i]))) { q <- num(o$nParm) - num(b$nParm); p <- if (-sign(q) * d > 0) stats::pchisq(abs(d), abs(q), lower.tail = FALSE) else 1
      cmp(part, paste0(it, ": p-value"), S$p[i], p, sprintf("chi-square, %d degree(s) of freedom", abs(q)), 2e-3, 1e-290)
      want <- if (q > 0) (if (p < as) "ACCEPTED" else "REJECTED") else if (p < as) "REJECTED" else "ACCEPTED"
      if (said != want && grepl("RSE", S$Test[i])) add(part, paste0(it, ": decision"), said, want, "LOOK", paste("the likelihood ratio test accepts; rejected by the limit on the standard errors:", S$Test[i]))
      else yes(part, paste0(it, ": decision"), said, want, sprintf("a bigger model is kept when p < %s", as)) }
    else yes(part, paste0(it, ": decision"), said, if (num(o$AIC) < num(b$AIC)) "ACCEPTED" else "REJECTED", "not nested: the lower AIC") }

  # ---- 5. ETA versus covariates
  part <- "5 ETA versus covariates"; E <- csv(rd, "auto_eta_covariate_screening.csv"); D <- if (!is.null(spec$data_file)) csv(rd, basename(spec$data_file))
  if (!is.null(E) && nrow(E) && !is.null(D) && !is.null(res$base)) { et <- csv(rd, basename(res$base), "Eta.csv"); id <- as.character(D[[spec$idcol]])
    if (!is.null(et)) for (i in seq_len(nrow(E))) { x <- num(D[[E$Covariate[i]]]); x <- vapply(as.character(et$ID), function(s) x[id == s & is.finite(x)][1], 0); y <- num(et[[E$ETA[i]]])
      p <- if (E$Type[i] == "continuous") { r <- stats::cor(x, y, use = "complete.obs"); n <- sum(is.finite(x) & is.finite(y)); 2 * stats::pt(-abs(r) * sqrt((n - 2) / (1 - r^2)), n - 2) }
           else stats::oneway.test(y ~ factor(x), var.equal = TRUE)$p.value
      cmp(part, sprintf("%s - %s: p-value", E$ETA[i], E$Covariate[i]), E$p[i], p, if (E$Type[i] == "continuous") "t-test of the correlation" else "one-way analysis of variance", 2e-3)
      yes(part, sprintf("%s - %s: selected", E$ETA[i], E$Covariate[i]), as.logical(E$Selected[i]), p < lim("a_eta", 0.01), sprintf("p < %s", lim("a_eta", 0.01))) } }

  # ---- 6. covariate search
  part <- "6 Covariate search"; sd <- file.path(rd, "scm"); if (!file.exists(file.path(sd, "scm_log.csv"))) sd <- rd; L <- csv(sd, "scm_log.csv")
  if (!is.null(L) && nrow(L) && all(c("Direction", "Step", "OFV", "dOFV", "df", "p_value", "Selected") %in% names(L))) {
    base <- if (!is.null(res$base)) num(ov(basename(res$base))$`-2LL`) else if (!is.null(SET)) num(SET$base_ofv) else NA; cur <- base; L$Selected <- as.logical(L$Selected)
    for (k in unique(paste(L$Direction, L$Step))) { z <- which(paste(L$Direction, L$Step) == k); fw <- L$Direction[z[1]] == "forward"; al <- if (fw) lim("afwd", NA) else lim("abwd", NA)
      for (i in z) { it <- sprintf("%s step %s, %s", L$Direction[i], L$Step[i], L$Relation[i]); o <- csv(sd, L$Fit[i], "Overall.csv")
        if (!is.null(o)) cmp(part, paste0(it, ": -2LL"), L$OFV[i], o$`-2LL`[1], paste("Overall.csv of", L$Fit[i]), 1e-6, 2e-3)
        if (is.finite(cur) && is.finite(num(L$OFV[i]))) cmp(part, paste0(it, ": difference of -2LL"), L$dOFV[i], if (fw) cur - num(L$OFV[i]) else num(L$OFV[i]) - cur, "against the model of the step before", 1e-4, 3e-3)
        if (is.finite(num(L$dOFV[i]))) { pc <- function(d) stats::pchisq(pmax(d, 0), num(L$df[i]), lower.tail = FALSE); d <- num(L$dOFV[i])
          cmp(part, paste0(it, ": p-value"), L$p_value[i], pc(d), "chi-square (the difference is written with 3 decimals)", 5e-3, max(abs(pc(d + c(-6e-4, 6e-4)) - pc(d)))) } }
      s <- z[L$Selected[z] %in% TRUE]; p <- num(L$p_value[z])
      if (is.finite(al)) { best <- if (all(!is.finite(p))) integer(0) else if (fw) z[which.min(p)] else z[which.max(p)]
        want <- if (length(best) && (if (fw) num(L$p_value[best]) < al else num(L$p_value[best]) > al)) L$Relation[best] else "none"
        yes(part, sprintf("%s: relation %s", k, if (fw) "added" else "removed"), if (length(s)) L$Relation[s] else "none", want, if (fw) sprintf("the smallest p-value, below %s", al) else sprintf("the largest p-value, above %s", al)) }
      if (length(s)) cur <- num(L$OFV[s[1]]) } }

  # ---- 7. the final parameter table
  part <- "7 Final model"; Fp <- csv(rd, "FINAL_MODEL", "final_parameter_estimates.csv")
  if (!is.null(Fp) && !is.null(res$final)) { th <- theta(basename(res$final)); nm <- intersect(Fp$Parameter, names(th))
    if (length(nm)) cmp(part, paste("final table:", paste(nm, collapse = ", ")), Fp$Estimate[match(nm, Fp$Parameter)], th[nm], paste("theta.csv of", basename(res$final)), 1e-3) }

  if (is.null(RES)) { cat("Nothing to check in", rd, "\nPut the folder that holds the fitmodel_... folders in RUN_FOLDER.\n"); return(invisible()) }
  utils::write.csv(RES, file.path(out, "QC_RESULT.csv"), row.names = FALSE)
  esc <- function(x) gsub("<", "&lt;", gsub("&", "&amp;", x, fixed = TRUE), fixed = TRUE); n <- table(factor(RES$Status, c("PASS", "FAIL", "LOOK"))); o <- order(match(RES$Status, c("FAIL", "LOOK", "PASS")))
  col <- c(PASS = "#1b7f3b", FAIL = "#b3261e", LOOK = "#8a5a00")
  writeLines(enc2utf8(c("<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'><title>QC of a run</title><style>body{font-family:Segoe UI,Arial,sans-serif;margin:24px;color:#222}td,th{padding:4px 10px;border-bottom:1px solid #ddd;text-align:left;font-size:14px;vertical-align:top}</style></head><body>",
    sprintf("<h2>QC of the run %s</h2><p><b>%d PASS, %d FAIL, %d LOOK</b> (LOOK = a person must decide). %s, R %s. Computed without the app.</p>", esc(basename(rd)), n[["PASS"]], n[["FAIL"]], n[["LOOK"]], format(Sys.time(), "%Y-%m-%d %H:%M"), getRversion()),
    "<table><tr><th>Part</th><th>What</th><th>App</th><th>Computed here</th><th>Result</th><th>How</th></tr>",
    sprintf("<tr><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td style='color:%s;font-weight:bold'>%s</td><td>%s</td></tr>", RES$Part[o], esc(RES$Item[o]), esc(RES$App[o]), esc(RES$Recomputed[o]), col[RES$Status[o]], RES$Status[o], esc(RES$How[o])),
    "</table></body></html>")), file.path(out, "QC_RESULT.html"), useBytes = TRUE)
  tb <- table(RES$Part, factor(RES$Status, c("PASS", "FAIL", "LOOK"))); print(tb)
  bad <- RES[RES$Status != "PASS", c("Item", "App", "Recomputed", "Status")]; if (nrow(bad)) { cat("\n"); print(utils::head(bad, 30), row.names = FALSE, right = FALSE) }
  cat(sprintf("\n%d PASS, %d FAIL, %d LOOK. Details: %s\n", n[["PASS"]], n[["FAIL"]], n[["LOOK"]], file.path(out, "QC_RESULT.html")))
})
