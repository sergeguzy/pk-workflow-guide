###############################################################################################
#  QC STEP 17 - Simulation of new dosing regimens
#
#  Does:      Simulates new doses and intervals with a finished fit.
#  Input:     A finished fit, the regimens
#  Output:    SIM_SUMMARY.csv, SIM_SUBJECTS.csv, SIM_PROFILES.csv, SIM_PLOTS.pdf
#  Check:     Doses, intervals, number of subjects, variability included or not
#             (design.csv)
#
#  Source:    03_mdl_to_mmdl/step3_make_mmdl_from_mdl.R (copied word for word; do not edit
#             here)
#
#  Functions: fm_sim_regimens, fm_simulate
###############################################################################################

#>>> QC piece S27: lines 5326-5553 of step3_make_mmdl_from_mdl.R

# table of all fitted models with the likelihood ratio tests (chi-square, df = extra parameters)
# ============================================================================
# SIMULATION OF NEW DOSING REGIMENS with a finished fit ("what if", as a Phoenix simulation run)
#   The model with its final estimates is simulated by the NLME engine (##SIMARGS + simtbl) on a NEW design: virtual
#   subjects drawn (with replacement) from the subjects of the data (their covariates, first value), each given every
#   regimen (same subjects for every regimen: the regimens are compared on the same people). Options: between-subject
#   variability (etas) on/off (off = typical subject of each covariate set), parameter uncertainty (each virtual subject
#   gets its own fixed effects drawn from the covariance matrix of the estimates: the fixed effects become covariates of
#   the design), a target window (low / high concentration).
#   regimens: data.frame(amt, tau, n, dur) or text, one per line: "amount, interval, number of doses[, infusion duration]"
#   Summary per regimen (from the prediction without residual error, first response): Cmax and AUC of the first and the
#   last interval, Tmax, trough (end of the last interval), Cavg, accumulation (AUC last / first), % of subjects in the window.
# Output in out_dir: SIM_SUMMARY.csv, SIM_SUBJECTS.csv, SIM_PROFILES.csv (percentiles by time), SIM_PLOTS.pdf / .png,
#   design.csv + simulation.mmdl (rerun in Pirana), sim_result.rds
# ============================================================================
fm_sim_regimens <- function(x) {
  if (is.data.frame(x)) { r <- x } else {
    l <- trimws(unlist(strsplit(paste(x, collapse = "\n"), "[\n;]"))); l <- l[nzchar(l) & !grepl("^#", l)]
    r <- do.call(rbind, lapply(l, function(s) { v <- suppressWarnings(as.numeric(trimws(strsplit(s, "[,[:space:]]+")[[1]])))
      if (length(v) < 3 || any(!is.finite(v[1:3]))) stop("regimen '", s, "': write amount, interval, number of doses[, infusion duration]", call. = FALSE)
      data.frame(amt = v[1], tau = v[2], n = as.integer(v[3]), dur = if (length(v) >= 4 && is.finite(v[4])) v[4] else 0) })) }
  if (is.null(r) || !nrow(r)) stop("no regimen given", call. = FALSE)
  if (is.null(r$dur)) r$dur <- 0
  if (any(r$amt <= 0 | r$tau <= 0 | r$n < 1)) stop("amount, interval and number of doses must be > 0", call. = FALSE)
  f <- function(v) format(signif(v, 6), scientific = FALSE, trim = TRUE)
  r$label <- sprintf("%s every %s x %d%s", f(r$amt), f(r$tau), as.integer(r$n), ifelse(r$dur > 0, paste0(", infusion ", f(r$dur)), ""))
  r
}
fm_simulate <- function(fit_dir, out_dir, regimens, dose_to = NULL, nsub = 200L, iiv = TRUE, unc = FALSE, tend = NA, dt = NA,
                        low = NA, high = NA, seed = 1234L) {
  t0 <- Sys.time(); R <- fm_sim_regimens(regimens); nsub <- max(1L, as.integer(nsub))
  rds <- list.files(fit_dir, "^fitmodel_.*\\.rds$", full.names = TRUE)
  if (!length(rds)) rds <- list.files(fit_dir, "\\.rds$", full.names = TRUE)
  x <- if (length(rds)) tryCatch(readRDS(rds[order(file.info(rds)$mtime, decreasing = TRUE)][1]), error = function(e) NULL) else NULL
  if (is.null(x$model)) stop("no fitted model (.rds) in ", fit_dir, call. = FALSE)
  mod <- x$model; sdat <- as.data.frame(mod@inputData, stringsAsFactors = FALSE)
  cm <- mod@columnMapping@mapping
  map <- stats::setNames(vapply(cm, function(z) as.character(z@columnName)[1], ""), vapply(cm, function(z) as.character(z@variableName)[1], ""))
  map <- map[!is.na(map) & nzchar(map) & map != "?" & map %in% names(sdat)]
  idcol <- unname(map["id"]); tcol <- unname(map["time"])
  if (is.na(idcol) || is.na(tcol)) stop("ID / time columns not found in the mapping of the fit", call. = FALSE)
  mf <- file.path(fit_dir, "fitted_model.mmdl")
  pml <- if (file.exists(mf)) tr_mmdl_section(readLines(mf, warn = FALSE), "MODEL") else readLines(file.path(fit_dir, "test.mdl"), warn = FALSE)
  pml <- tr_pml_set_final(pml, fit_dir)
  pml <- pml[!grepl("^\\s*secondary\\s*\\(", pml)]
  code <- gsub("#.*$", "", pml)
  g1 <- function(rx) unique(sub(rx, "\\1", grep(rx, code, value = TRUE, perl = TRUE), perl = TRUE))
  dps <- g1("^\\s*dosepoint2?\\s*\\(\\s*([A-Za-z_][A-Za-z0-9_]*).*$"); dps <- dps[dps %in% names(map)]
  if (!length(dps)) stop("no dose point of the model is mapped to a dataset column", call. = FALSE)
  if (is.null(dose_to) || !dose_to %in% dps) {                                # the dose point used most in the data
    nd <- vapply(dps, function(d) sum(suppressWarnings(as.numeric(sdat[[map[[d]]]])) > 0, na.rm = TRUE), 0); dose_to <- dps[which.max(nd)] }
  obs <- g1("^\\s*observe\\s*\\(\\s*([A-Za-z_][A-Za-z0-9_]*)\\s*=.*$"); obs <- obs[obs %in% names(map)]
  if (!length(obs)) stop("the simulation is for continuous responses (observe()); this model has none", call. = FALSE)
  pred <- vapply(obs, function(o) { l <- grep(sprintf("^\\s*observe\\s*\\(\\s*%s\\s*=", o), code, value = TRUE)[1]
    e <- trimws(sub(sprintf("^\\s*observe\\s*\\(\\s*%s\\s*=", o), "", l)); p <- sub("^\\(?\\s*([A-Za-z_][A-Za-z0-9_]*).*$", "\\1", e)
    if (grepl("^\\(?\\s*[A-Za-z_][A-Za-z0-9_]*\\s*\\(", e) || identical(p, e)) NA_character_ else p }, "")
  # infusion: the duration of this dose point read from a covariate (duration = (Dur))
  dl <- grep(sprintf("^\\s*dosepoint2?\\s*\\(\\s*%s\\b", dose_to), code, value = TRUE)[1]
  durv <- if (!is.na(dl) && grepl("duration\\s*=", dl)) sub("^.*duration\\s*=\\s*\\(?\\s*([A-Za-z_][A-Za-z0-9_]*).*$", "\\1", dl) else NA_character_
  if (!is.na(durv) && !durv %in% names(map)) durv <- NA_character_
  if (any(R$dur > 0) && is.na(durv)) cat("   Note: dose point", dose_to, "has no infusion duration in the model (duration = covariate): the durations given are ignored.\n")
  if (is.na(durv) && any(R$dur > 0)) R$dur <- 0
  # covariates of the model: one value per subject (the first one: time-varying covariates are taken at their first value)
  covv <- unique(trimws(unlist(strsplit(gsub("\\(\\s*\\)|\\*", "", g1("^\\s*f?covariate\\s*\\((.*)\\)\\s*$")), ","))))
  covv <- setdiff(covv[covv %in% names(map)], durv)
  ids <- unique(sdat[[idcol]])
  first <- function(col) vapply(ids, function(i) { v <- sdat[[col]][sdat[[idcol]] == i]; v <- v[!is.na(v) & v != "."]; if (length(v)) as.character(v[1]) else NA_character_ }, "")
  CV <- if (length(covv)) as.data.frame(stats::setNames(lapply(covv, function(v) first(map[[v]])), covv), stringsAsFactors = FALSE) else NULL
  set.seed(seed); pick <- sample(seq_along(ids), nsub, replace = TRUE)
  # parameter uncertainty: the estimated fixed effects drawn from N(estimate, covariance), one draw per virtual subject
  TH <- NULL
  if (isTRUE(unc)) {
    cvf <- file.path(fit_dir, "thetaCovariance.csv"); th <- tryCatch(utils::read.csv(file.path(fit_dir, "theta.csv"), check.names = FALSE), error = function(e) NULL)
    if (!file.exists(cvf) || is.null(th)) stop("parameter uncertainty needs the covariance matrix of the estimates (thetaCovariance.csv): this fit has no standard errors", call. = FALSE)
    cv <- utils::read.csv(cvf, check.names = FALSE); nm <- setdiff(names(cv), "Scenario"); M <- as.matrix(cv[, nm]); M[is.na(M)] <- 0
    M <- M + t(M) - diag(diag(M)); dimnames(M) <- list(nm, nm)
    fx <- fm_profile_fixefs(pml); fx <- fx[!fx$freeze & fx$name %in% nm, , drop = FALSE]
    if (!nrow(fx)) stop("no estimated fixed effect in the covariance matrix", call. = FALSE)
    mu <- stats::setNames(as.numeric(th$Estimate[match(fx$name, th$Parameter)]), fx$name); S <- M[fx$name, fx$name, drop = FALSE]
    Lc <- tryCatch(chol(S), error = function(e) { ev <- eigen(S, symmetric = TRUE); chol(ev$vectors %*% diag(pmax(ev$values, 1e-12), nrow(S)) %*% t(ev$vectors)) })
    draw <- function(k) sweep(matrix(stats::rnorm(k * length(mu)), k) %*% Lc, 2, mu, "+")
    TH <- draw(nsub); colnames(TH) <- fx$name
    okb <- function(T) apply(T, 1, function(r) all((is.na(fx$lo) | r > fx$lo) & (is.na(fx$hi) | r < fx$hi)))
    for (it in 1:50) { bad <- which(!okb(TH)); if (!length(bad)) break; TH[bad, ] <- draw(length(bad)) }
    bad <- which(!okb(TH)); if (length(bad)) TH[bad, ] <- matrix(mu, length(bad), length(mu), byrow = TRUE)
    # each drawn fixed effect = its estimate (the fixef, not refitted: zero iterations) + a shift per virtual subject (covariate
    # d_<name> = draw - estimate). The engine needs a fixed effect inside the structural parameters (a covariate alone, or
    # every fixef frozen, does not compile), so the fixef stays and the shift is added to it
    fxl <- grepl("^\\s*fixef\\s*\\(", pml)
    for (p in fx$name) { rx <- sprintf("(?<![A-Za-z0-9_.])%s(?![A-Za-z0-9_])", p)
      pml[!fxl] <- gsub(rx, sprintf("(%s + d_%s)", p, p), pml[!fxl], perl = TRUE) }
    e <- max(grep("^\\s*\\}\\s*$", pml))
    pml <- append(pml, sprintf("\tcovariate(d_%s)                  # drawn from the uncertainty of the estimate (shift from it)", fx$name), e - 1L)
    TH <- sweep(TH, 2, mu, "-"); colnames(TH) <- paste0("d_", fx$name)
    map <- c(map, stats::setNames(colnames(TH), colnames(TH))) }
  # no between-subject variability: every omega x 1e-8 (the typical subject of each covariate set)
  if (!isTRUE(iiv)) for (k in grep("^\\s*ranef\\s*\\(", pml)) { s <- pml[k]
    m0 <- gregexpr("c\\([^)]*\\)", s)[[1]]; if (m0[1] < 0) next
    regmatches(s, list(m0)) <- list(vapply(regmatches(s, list(m0))[[1]], function(z) {
      v <- suppressWarnings(as.numeric(trimws(strsplit(sub("^c\\((.*)\\)$", "\\1", z), ",")[[1]])))
      paste0("c(", paste(format(v * 1e-8, scientific = TRUE), collapse = ", "), ")") }, ""))
    pml[k] <- s }
  # the design: every regimen x the same virtual subjects; dose records only (the outputs come from simtbl)
  rows <- list(); kk <- 0L
  for (r in seq_len(nrow(R))) for (i in seq_len(nsub)) { kk <- kk + 1L
    tt <- (seq_len(R$n[r]) - 1) * R$tau[r]
    # + ONE observation record (time tau/2, a typical observed value): without any observation the engine draws no
    # random effects (every subject = the typical one); the value only enters the zero-iteration evaluation
    d <- data.frame(ID = (r - 1L) * nsub + i, TIME = c(tt, R$tau[r] / 2), AMT = c(rep(R$amt[r], length(tt)), NA), OBSROW = c(rep(FALSE, length(tt)), TRUE))
    d$REG <- r; d$SUBJ <- ids[pick[i]]
    rows[[kk]] <- d[order(d$TIME, d$OBSROW), , drop = FALSE] }
  D <- do.call(rbind, rows); names(D)[1:3] <- c(idcol, tcol, map[[dose_to]])
  ov1 <- suppressWarnings(as.numeric(sdat[[map[[obs[1]]]]])); ov1 <- stats::median(ov1[is.finite(ov1) & ov1 > 0])
  if (!is.finite(ov1)) ov1 <- 1
  D[[map[[obs[1]]]]] <- ifelse(D$OBSROW, format(signif(ov1, 6), scientific = FALSE, trim = TRUE), ".")
  for (v in setdiff(names(map), c("id", "time", dose_to))) { col <- map[[v]]; if (col %in% names(D)) next
    D[[col]] <- if (v %in% covv) CV[[v]][match(D$SUBJ, ids)] else if (!is.null(TH) && v %in% colnames(TH)) TH[(D[[idcol]] - 1L) %% nsub + 1L, v]
                else if (identical(v, durv)) ifelse(D$OBSROW, ".", R$dur[D$REG]) else if (tolower(v) == "mdv") as.integer(!D$OBSROW)
                else if (tolower(v) %in% c("addl", "ii", "ss")) 0 else "." }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE); out_dir <- normalizePath(out_dir, winslash = "/")
  wd <- file.path(out_dir, "work"); unlink(wd, recursive = TRUE); dir.create(wd)
  utils::write.csv(D[, setdiff(names(D), c("REG", "SUBJ", "OBSROW")), drop = FALSE], file.path(wd, "design.csv"), row.names = FALSE, quote = FALSE, na = ".")
  # output times: a grid + the dose times and the ends of the dosing intervals (exact first / last intervals)
  te <- if (is.finite(tend) && tend > 0) tend else max(R$n * R$tau)
  stp <- if (is.finite(dt) && dt > 0) dt else max(min(R$tau) / 12, te / 600)
  tg <- sort(unique(signif(c(seq(0, te, by = stp), unlist(lapply(seq_len(nrow(R)), function(r) (0:R$n[r]) * R$tau[r])), te), 8)))
  tg <- tg[tg <= te + 1e-9]
  vars <- unique(c(stats::na.omit(pred), obs))
  meth <- if (any(grepl("^\\s*ranef\\s*\\(", pml))) "FOCE-ELS" else "Naive-Pooled"
  L <- c("##DATA design.csv", "", paste0("##MAP  ", paste(paste0(names(map), "=", map), collapse = " ")), "", "##MODEL", pml, "",
         "##TABLES", sprintf('simtbl(file="sim_out.csv", time(%s), %s)', paste(format(tg, scientific = FALSE, trim = TRUE, drop0trailing = TRUE), collapse = ", "), paste(vars, collapse = ", ")), "",
         "##ESTARGS", sprintf("sort=FALSE method=%s numIterations=0 stdErr=None", meth), "",
         "##SIMARGS", sprintf("numReplicates=1 seed=%d sort=FALSE", as.integer(seed)), "")
  mfile <- file.path(wd, "simulation.mmdl"); writeLines(L, mfile)
  hj <- file.path(wd, "host.json")
  writeLines(c("{", '  "profile_name": "local",', '  "hostname": "localhost",', sprintf('  "os": "%s",', if (.Platform$OS.type == "windows") "Windows" else "Linux"),
               '  "parallel_mode": "None",', '  "cores_number": "1"', "}"), hj)
  cat(sprintf("Simulating %d regimen(s) x %d virtual subjects (%s%s), %d output times ...\n", nrow(R), nsub,
              if (isTRUE(iiv)) "with between-subject variability" else "typical subjects (no between-subject variability)",
              if (isTRUE(unc)) ", with parameter uncertainty" else "", length(tg)))
  owd <- setwd(wd); on.exit(setwd(owd), add = TRUE)
  utils::capture.output(suppressMessages(try(Certara.RsNLME::run_metamodel(mfile, nlme_hostPath = hj), silent = TRUE)))
  setwd(owd)
  f <- list.files(wd, "^sim_out\\.csv$", recursive = TRUE, full.names = TRUE)[1]
  if (is.na(f) || file.size(f) < 50) {
    ef <- list.files(wd, "^err[0-9]*\\.txt$|compilelog\\.txt$", recursive = TRUE, full.names = TRUE)
    msg <- unique(unlist(lapply(ef, readLines, warn = FALSE))); stop(paste(c("the simulation gave no table:", utils::head(msg[nzchar(msg)], 4)), collapse = "\n"), call. = FALSE) }
  Sx <- utils::read.csv(f, check.names = FALSE); nm <- names(Sx)
  ic <- rev(grep("^id[0-9]", nm, value = TRUE)); ic <- ic[vapply(ic, function(c0) length(unique(Sx[[c0]])) > 1, TRUE)][1]
  if (is.na(ic)) ic <- grep("^id", nm, value = TRUE)[1]
  S <- data.frame(ID = as.integer(Sx[[ic]]), time = as.numeric(Sx$time)); for (v in vars) S[[v]] <- as.numeric(Sx[[v]])
  S$REG <- (S$ID - 1L) %/% nsub + 1L; S$SUBJ <- (S$ID - 1L) %% nsub + 1L
  S <- S[order(S$ID, S$time), , drop = FALSE]; S <- S[!duplicated(S[, c("ID", "time")], fromLast = TRUE), , drop = FALSE]   # after a dose at the same time
  P1 <- if (!is.na(pred[1])) pred[1] else obs[1]
  # per subject: metrics of the first and the last dosing interval (prediction without residual error)
  auc <- function(t, y) if (length(t) < 2) NA_real_ else sum(diff(t) * (head(y, -1) + tail(y, -1)) / 2)
  per <- do.call(rbind, lapply(split(S, S$ID), function(s) { r <- s$REG[1]; tau <- R$tau[r]; n <- R$n[r]
    i1 <- s$time >= 0 & s$time <= tau + 1e-9; a <- (n - 1) * tau; iL <- s$time >= a - 1e-9 & s$time <= a + tau + 1e-9
    y1 <- s[[P1]][i1]; yL <- s[[P1]][iL]; tL <- s$time[iL]
    inw <- if (length(yL) > 1 && (is.finite(low) || is.finite(high))) { w <- (!is.finite(low) | yL >= low) & (!is.finite(high) | yL <= high)
      auc(tL, as.numeric(w)) / tau * 100 } else NA_real_
    data.frame(REG = r, SUBJ = s$SUBJ[1], Cmax_first = if (length(y1)) max(y1) else NA, AUC_first = auc(s$time[i1], y1),
               Cmax_last = if (length(yL)) max(yL) else NA, Tmax_last = if (length(yL)) tL[which.max(yL)] - a else NA,
               Ctrough_last = if (any(abs(tL - (a + tau)) < 1e-6)) yL[which.min(abs(tL - (a + tau)))] else NA,
               AUC_last = if (max(tL, -Inf) >= a + tau - 1e-6) auc(tL, yL) else NA, pct_time_in_window = inw) }))
  per$Cavg_last <- per$AUC_last / R$tau[per$REG]; per$Accumulation <- per$AUC_last / per$AUC_first
  if (!is.null(TH)) per <- cbind(per, TH[per$SUBJ, , drop = FALSE])
  met <- c("Cmax_first", "AUC_first", "Cmax_last", "Tmax_last", "Ctrough_last", "AUC_last", "Cavg_last", "Accumulation", if (is.finite(low) || is.finite(high)) "pct_time_in_window")
  qf <- function(v) { v <- v[is.finite(v)]; if (!length(v)) return("") ; q <- stats::quantile(v, c(0.5, 0.05, 0.95), names = FALSE)
    sprintf("%s (%s - %s)", format(signif(q[1], 4)), format(signif(q[2], 4)), format(signif(q[3], 4))) }
  SUM <- data.frame(Metric = met, check.names = FALSE, stringsAsFactors = FALSE)
  for (r in seq_len(nrow(R))) SUM[[R$label[r]]] <- vapply(met, function(k) qf(per[[k]][per$REG == r]), "")
  names(SUM) <- c("Metric", R$label)
  addrow <- function(lab, v) { z <- as.data.frame(as.list(c(lab, v)), stringsAsFactors = FALSE); names(z) <- names(SUM); rbind(SUM, z) }
  if (is.finite(low)) SUM <- addrow(sprintf("%% subjects with trough >= %s", format(low)),
                                    vapply(seq_len(nrow(R)), function(r) sprintf("%.0f %%", 100 * mean(per$Ctrough_last[per$REG == r] >= low, na.rm = TRUE)), ""))
  if (is.finite(high)) SUM <- addrow(sprintf("%% subjects with Cmax <= %s", format(high)),
                                     vapply(seq_len(nrow(R)), function(r) sprintf("%.0f %%", 100 * mean(per$Cmax_last[per$REG == r] <= high, na.rm = TRUE)), ""))
  # percentiles by time for every output and regimen
  PR <- do.call(rbind, lapply(vars, function(v) do.call(rbind, lapply(split(S, list(S$REG, S$time), drop = TRUE), function(s) {
    q <- stats::quantile(s[[v]], c(0.05, 0.5, 0.95), na.rm = TRUE, names = FALSE)
    data.frame(output = v, REG = s$REG[1], regimen = R$label[s$REG[1]], time = s$time[1], p05 = q[1], median = q[2], p95 = q[3]) }))))
  PR <- PR[order(PR$output, PR$REG, PR$time), , drop = FALSE]
  utils::write.csv(SUM, file.path(out_dir, "SIM_SUMMARY.csv"), row.names = FALSE)
  utils::write.csv(cbind(regimen = R$label[per$REG], per), file.path(out_dir, "SIM_SUBJECTS.csv"), row.names = FALSE)
  utils::write.csv(PR, file.path(out_dir, "SIM_PROFILES.csv"), row.names = FALSE)
  file.copy(c(mfile, file.path(wd, "design.csv")), out_dir, overwrite = TRUE)
  # plots: one panel per regimen (median and 90 % interval of the prediction; lighter: with the residual error), then the medians together
  # (the PDF: one set of pages per response of the model, linear then log; the PNG: the first response)
  draw <- function(logy = FALSE, P = P1) { ob1 <- obs[match(P, pred)]; tg <- identical(P, P1)        # target window: first response only
    np <- nrow(R) + (nrow(R) > 1); nc <- min(3L, np); nr <- ceiling(np / nc)
    graphics::par(mfrow = c(nr, nc), mar = c(4, 4.2, 2.6, 1), oma = c(1.8, 0, 0, 0))
    yl <- range(c(PR$p05[PR$output %in% c(P, ob1)], PR$p95[PR$output %in% c(P, ob1)], if (tg) c(low, high)), na.rm = TRUE)
    if (logy) yl[1] <- max(yl[1], min(PR$median[PR$output == P & PR$median > 0], na.rm = TRUE) / 20, 1e-6)
    ylv <- if (logy) "y" else ""
    for (r in seq_len(nrow(R))) { p <- PR[PR$output == P & PR$REG == r, ]; if (logy) p <- p[p$p05 > 0, ]
      graphics::plot(p$time, p$median, type = "n", ylim = yl, log = ylv, xlab = "Time", ylab = P, main = R$label[r], cex.main = 0.95)
      if (!is.na(ob1)) { o <- PR[PR$output == ob1 & PR$REG == r, ]; if (logy) o <- o[o$p05 > 0, ]
        graphics::polygon(c(o$time, rev(o$time)), c(o$p05, rev(o$p95)), col = "#dbe9f6", border = NA) }
      graphics::polygon(c(p$time, rev(p$time)), c(p$p05, rev(p$p95)), col = "#9ecae1", border = NA)
      graphics::lines(p$time, p$median, lwd = 2, col = "#08519c")
      if (tg && is.finite(low)) graphics::abline(h = low, lty = 2, col = "#2ca02c", lwd = 1.5)
      if (tg && is.finite(high)) graphics::abline(h = high, lty = 2, col = "#d62728", lwd = 1.5) }
    if (nrow(R) > 1) { cl <- grDevices::hcl.colors(nrow(R), "Dark 3")
      p <- PR[PR$output == P, ]; if (logy) p <- p[p$median > 0, ]
      graphics::plot(p$time, p$median, type = "n", ylim = yl, log = ylv, xlab = "Time", ylab = paste(P, "(median)"), main = "Medians of the regimens", cex.main = 0.95)
      for (r in seq_len(nrow(R))) { q <- p[p$REG == r, ]; graphics::lines(q$time, q$median, lwd = 2, col = cl[r]) }
      graphics::legend("topleft", R$label, col = cl, lwd = 2, bty = "n", cex = 0.75) }
    graphics::mtext(sprintf("%d virtual subjects per regimen%s%s. Dark band = 90 %% interval of %s (no residual error)%s; line = median%s.",
                            nsub, if (isTRUE(iiv)) "" else " (typical, no IIV)", if (isTRUE(unc)) " with parameter uncertainty" else "", P,
                            if (!is.na(ob1)) paste0("; light = with the residual error (", ob1, ")") else "",
                            if (tg && (is.finite(low) || is.finite(high))) "; dashed = target window" else ""), side = 1, outer = TRUE, line = 0.4, cex = 0.75) }
  nr <- ceiling((nrow(R) + (nrow(R) > 1)) / min(3L, nrow(R) + (nrow(R) > 1)))
  grDevices::pdf(file.path(out_dir, "SIM_PLOTS.pdf"), width = 11, height = 3.6 * nr + 0.6)
  for (v in unique(stats::na.omit(pred))) { draw(FALSE, v); draw(TRUE, v) }; grDevices::dev.off()
  grDevices::png(file.path(out_dir, "SIM_PLOTS.png"), width = 1100, height = 360 * nr + 60); draw(FALSE); grDevices::dev.off()
  mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  hr("SIMULATION OF NEW DOSING REGIMENS - SUMMARY")
  cat(sprintf("Model: %s (final estimates). Dose into %s%s. %s per regimen; median (5th - 95th percentile) of the prediction %s:\n\n",
              fit_dir, dose_to, if (!is.na(durv)) sprintf(" (infusion duration from %s)", durv) else "", nsub, P1))
  print(SUM, row.names = FALSE, right = FALSE)
  cat(sprintf("\n(%.1f min). Files: %s/SIM_SUMMARY.csv, SIM_SUBJECTS.csv (every subject), SIM_PROFILES.csv, SIM_PLOTS.pdf / .png,\n  simulation.mmdl + design.csv (the same simulation, to rerun)\n", mins, out_dir))
  res <- list(summary = SUM, regimens = R, nsub = nsub, iiv = iiv, unc = unc, low = low, high = high, dose_to = dose_to, output = P1,
              fit_dir = fit_dir, out_dir = out_dir, mins = mins, t = Sys.time())
  saveRDS(res, file.path(out_dir, "sim_result.rds"))
  invisible(res)
}
#<<< QC piece S27
