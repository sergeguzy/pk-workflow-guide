###############################################################################################
#  QC STEP 15 - Likelihood profile
#
#  Does:      Confidence intervals from the -2LL profile of each parameter.
#  Input:     A finished fit
#  Output:    PROFILE_SUMMARY.csv, PROFILE_POINTS.csv, PROFILE_PLOTS.pdf
#  Check:     The -2LL limit used for the confidence level
#
#  Source:    03_mdl_to_mmdl/step3_make_mmdl_from_mdl.R (copied word for word; do not edit
#             here)
#
#  Functions: fm_profile_fixefs, fm_profile_bumps, fm_profile
###############################################################################################

#>>> QC piece S25: lines 4951-5093 of step3_make_mmdl_from_mdl.R

# ============================================================================
# LIKELIHOOD PROFILE of a finished fit (as the Phoenix 'Profile' run; RsNLME profilePertubate)
#   every estimated fixed effect (not the frozen ones) is FIXED at values around its estimate
#   (estimate + k * SE, k from -nse to +nse, npts points; 10 % of the estimate when there is no SE),
#   the other parameters are refitted -> -2LL at each value. dOFV = -2LL - (-2LL of the fit).
#   Profile confidence interval = where dOFV crosses qchisq(level, 1) (3.84 for 95 %), linear interpolation;
#   compared with the Wald interval (estimate +/- 1.96 SE). Asymmetric or open intervals = poorly determined.
# Output in out_dir: PROFILE_SUMMARY.csv, PROFILE_POINTS.csv, PROFILE_PLOTS.pdf / .png, profile_result.rds
# ============================================================================
fm_profile_fixefs <- function(mm) {          # fixef(name = c(lo, init, hi)) / fixef(name(freeze) = ...) of the model lines
  fl <- grep("fixef\\s*\\(", mm, value = TRUE)
  r <- regmatches(fl, regexec("fixef\\s*\\(\\s*([A-Za-z_][A-Za-z0-9_]*)\\s*(\\(\\s*freeze\\s*\\))?\\s*=\\s*c\\(([^)]*)\\)", fl))
  r <- r[lengths(r) > 0]
  if (!length(r)) return(data.frame(name = character(0), lo = numeric(0), hi = numeric(0), freeze = logical(0)))
  do.call(rbind, lapply(r, function(x) { b <- trimws(strsplit(paste0(x[4], " "), ",")[[1]])
    nb <- function(s) if (length(s) && nzchar(s)) suppressWarnings(as.numeric(s)) else NA_real_
    data.frame(name = x[2], lo = nb(b[1]), hi = if (length(b) >= 3) nb(b[3]) else NA_real_, freeze = nzchar(x[3])) }))
}

# number of profile points that do not rise when going away from the estimate (a refit that stopped early or a flat
# region): on each side, dOFV should increase with the distance; a tolerance of 0.05 allows for numerical noise
fm_profile_bumps <- function(x, y, est, tol = 0.05) { ok <- is.finite(x) & is.finite(y); x <- x[ok]; y <- y[ok]
  side <- function(s) { k <- if (s < 0) which(x < est) else which(x > est); if (length(k) < 2) return(0L)
    yy <- y[k][order(abs(x[k] - est))]; sum(diff(yy) <= tol) }
  side(-1) + side(1) }

fm_profile <- function(fit_dir, out_dir, cores = 1L, nse = 3, npts = 13L, level = 95, pars = NULL) {
  fd <- normalizePath(fit_dir, winslash = "/", mustWork = FALSE)
  hr(sprintf("LIKELIHOOD PROFILE - %s", basename(fd)))
  mmf <- file.path(fd, "fitted_model.mmdl"); thf <- file.path(fd, "theta.csv")
  if (!file.exists(mmf) || !file.exists(thf)) { cat("   no fitted_model.mmdl / theta.csv in", fd, "-> no profile.\n"); return(invisible(NULL)) }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE); rd <- normalizePath(out_dir, winslash = "/")
  unlink(file.path(rd, "profile_result.rds"))
  mm <- readLines(mmf, warn = FALSE)
  dat <- trimws(sub("^##DATA\\s+", "", grep("^##DATA", mm, value = TRUE)[1]))
  src <- file.path(dirname(fd), dat); if (!file.exists(src)) src <- dat
  if (!file.exists(src)) { cat("   the dataset of the fit was not found:", dat, "\n"); return(invisible(NULL)) }
  file.copy(src, file.path(rd, basename(src)), overwrite = TRUE)
  mm <- sub("^##DATA .*$", paste0("##DATA ", basename(src)), mm)
  i_e <- grep("^##ESTARGS", mm); if (length(i_e) > 1) mm <- mm[seq_len(i_e[2] - 1L)]      # one estimation only
  mf <- file.path(rd, "profile_model.mmdl"); writeLines(mm, mf)
  wd <- file.path(rd, "work"); unlink(wd, recursive = TRUE)
  A <- Certara.RsNLME:::.build_model_from_mmdl(mmdlfile = mf, directoryToRun = wd)
  pr <- A$params; if (is.list(pr) && !inherits(pr, "NlmeEngineExtraParams")) pr <- pr[[1]]
  if (file.exists(file.path(fd, "dmp.txt"))) {                       # final estimates -> initial values of every refit
    tm <- tryCatch(Certara.NLME8::UpdateMDLfrom_dmptxt(dmpfile = "dmp.txt", SharedWorkingDir = fd, model_file = file.path(fd, "test.mdl"),
                                                         compile = FALSE, output_file = file.path(rd, "profile_start.mdl")), error = function(e) NULL)
    nm <- if (!is.null(tm) && file.exists(tm)) tm else file.path(fd, "test_new.mdl")
    if (file.exists(nm)) A$model@statements <- as.list(readLines(nm, warn = FALSE))
  }
  pr@xstderr <- 0L                                                    # no standard errors in the refits
  th <- utils::read.csv(thf, check.names = FALSE, stringsAsFactors = FALSE)
  est <- stats::setNames(suppressWarnings(as.numeric(th$Estimate)), th$Parameter)
  se <- stats::setNames(if ("Stderr" %in% names(th)) suppressWarnings(as.numeric(th$Stderr)) else rep(NA_real_, nrow(th)), th$Parameter)
  fx <- fm_profile_fixefs(mm); fx <- fx[!fx$freeze & fx$name %in% names(est) & is.finite(est[fx$name]), , drop = FALSE]
  if (length(pars)) fx <- fx[fx$name %in% pars, , drop = FALSE]
  if (!nrow(fx)) { cat("   no estimated fixed effect to profile.\n"); return(invisible(NULL)) }
  npts <- max(5L, as.integer(npts)); if (npts %% 2L == 0L) npts <- npts + 1L        # odd: the estimate itself is a point
  k <- seq(-nse, nse, length.out = npts)
  grid <- lapply(seq_len(nrow(fx)), function(i) { p <- fx$name[i]; e <- est[[p]]; s <- se[[p]]
    st <- if (is.finite(s) && s > 0) s else 0.1 * max(abs(e), 1e-6)
    d <- k * st; v <- e + d
    ok <- (is.na(fx$lo[i]) | v > fx$lo[i]) & (is.na(fx$hi[i]) | v < fx$hi[i]); ok[k == 0] <- TRUE
    list(name = p, est = e, se = s, step = st, delta = signif(d[ok], 8)) })
  cat(sprintf("Profiled: %s\n%d values each (estimate +/- %s x SE; 10 %% of the estimate without SE), the other parameters refitted;\n%d at a time. Folder: %s\n\n",
              paste(fx$name, collapse = ", "), npts, nse, as.integer(cores), rd))
  # RsNLME names the model file of each refit test_<parameter>_<value with 2 decimals>.mdl: two values that round to the
  # same 2 decimals (0.105 and 0.111) share one file and are BOTH fitted at one of them (pairs of equal -2LL). So the
  # points are sent in batches in which every file name is unique (one call of profilePertubate per batch).
  pts <- do.call(rbind, lapply(grid, function(g) data.frame(name = g$name, est = g$est, delta = g$delta,
                                                          lab = sprintf("%s_%05.2f", g$name, g$est + g$delta), stringsAsFactors = FALSE)))
  pts$batch <- stats::ave(seq_len(nrow(pts)), pts$lab, FUN = seq_along)                   # k-th point with this file name -> batch k
  nb <- max(pts$batch)
  if (nb > 1L) cat(sprintf("(%d batches: some values give the same 2-decimal file name in RsNLME and are fitted in separate batches)\n", nb))
  cores <- max(1L, as.integer(cores))
  t0 <- Sys.time()
  r <- do.call(rbind, lapply(seq_len(nb), function(b) { q <- pts[pts$batch == b, , drop = FALSE]
    wdb <- if (nb > 1L) file.path(wd, sprintf("batch%02d", b)) else wd; dir.create(wdb, recursive = TRUE, showWarnings = FALSE)
    pv <- lapply(split(q, factor(q$name, unique(q$name))), function(x) Certara.RsNLME::ProfileVar(x$name[1], x$est[1], paste(x$delta, collapse = ",")))
    profs <- Certara.RsNLME::ProfileParameters("USE_DELTA", do.call(c, unname(pv)))
    host <- Certara.RsNLME::hostParams(parallelMethod = if (cores > 1L) "Multicore" else "None", hostName = "local",
                                       numCores = cores, sharedDirectory = wdb)
    as.data.frame(Certara.RsNLME::profilePertubate(A$model, hostPlatform = host, params = pr, profiles = profs)) }))
  ov <- tryCatch(utils::read.csv(file.path(fd, "Overall.csv"), check.names = FALSE), error = function(e) NULL)
  ofv_fit <- if (!is.null(ov)) as.numeric(ov[["-2LL"]][1]) else NA_real_
  ll <- suppressWarnings(as.numeric(r$LogLik)); dl <- suppressWarnings(as.numeric(r$Delta))
  # LogLik = log-likelihood (-2LL = -2 LogLik) or already -2LL: the value at delta 0 tells which
  z <- which(abs(dl) < 1e-12 & is.finite(ll))
  ref <- if (length(z)) ll[z[1]] else ll[which.min(abs(dl))]
  m2 <- if (is.finite(ofv_fit) && abs(ref - ofv_fit) < abs(-2 * ref - ofv_fit)) ll else -2 * ll
  if (!is.finite(ofv_fit)) ofv_fit <- min(m2, na.rm = TRUE)
  P <- data.frame(Parameter = as.character(r$Theta), Delta = dl, Value = NA_real_, `-2LL` = m2, dOFV = m2 - ofv_fit,
                  RetCode = suppressWarnings(as.integer(r$RetCode)), check.names = FALSE)
  P$Value <- est[P$Parameter] + P$Delta
  P <- P[order(P$Parameter, P$Value), , drop = FALSE]
  crit <- stats::qchisq(level / 100, 1)
  cross <- function(x, y, side) {                  # first crossing of crit going away from the estimate
    o <- if (side < 0) order(-x) else order(x); x <- x[o]; y <- y[o]
    j <- which(y >= crit)[1]; if (is.na(j)) return(NA_real_); if (j == 1L) return(x[1])
    x[j - 1] + (crit - y[j - 1]) * (x[j] - x[j - 1]) / (y[j] - y[j - 1]) }
  S <- do.call(rbind, lapply(grid, function(g) { q <- P[P$Parameter == g$name & is.finite(P$dOFV), , drop = FALSE]
    lo_s <- q[q$Value <= g$est, , drop = FALSE]; hi_s <- q[q$Value >= g$est, , drop = FALSE]
    L <- cross(lo_s$Value, lo_s$dOFV, -1); U <- cross(hi_s$Value, hi_s$dOFV, 1)
    zw <- stats::qnorm(1 - (1 - level / 100) / 2)
    note <- c(if (is.na(L)) sprintf("lower limit not reached (below %s)", signif(min(q$Value), 4)),
              if (is.na(U)) sprintf("upper limit not reached (above %s)", signif(max(q$Value), 4)),
              if (nrow(q) && min(q$dOFV) < -0.1) sprintf("-2LL drops by %.2f: the fit was not at the minimum", -min(q$dOFV)),
              if (is.finite(L) && is.finite(U) && abs((U - g$est) - (g$est - L)) > 0.2 * (U - L) / 2) "asymmetric",
              if (any(!q$RetCode %in% 1:3)) sprintf("%d refit(s) did not converge", sum(!q$RetCode %in% 1:3)),
              if (fm_profile_bumps(q$Value, q$dOFV, g$est) > 0) sprintf("%d value(s) where the curve does not rise away from the estimate (a refit stopped early?)",
                                                                       fm_profile_bumps(q$Value, q$dOFV, g$est)))
    data.frame(Parameter = g$name, Estimate = signif(g$est, 5), SE = signif(g$se, 4),
               `Wald lower` = signif(g$est - zw * g$se, 5), `Wald upper` = signif(g$est + zw * g$se, 5),
               `Profile lower` = signif(L, 5), `Profile upper` = signif(U, 5),
               Note = if (length(note)) paste(note, collapse = "; ") else "", check.names = FALSE) }))
  utils::write.csv(S, file.path(rd, "PROFILE_SUMMARY.csv"), row.names = FALSE, na = "")
  utils::write.csv(P, file.path(rd, "PROFILE_POINTS.csv"), row.names = FALSE, na = "")
  pl <- function() { n <- nrow(S); nc <- min(3L, n); graphics::par(mfrow = c(ceiling(n / nc), nc), mar = c(4, 4, 2.5, 1), oma = c(1.6, 0, 0, 0))
    for (g in grid) { q <- P[P$Parameter == g$name & is.finite(P$dOFV), , drop = FALSE]; s <- S[S$Parameter == g$name, ]
      if (!nrow(q)) { graphics::plot.new(); graphics::title(g$name); next }
      graphics::plot(q$Value, q$dOFV, type = "b", pch = 19, col = "#1f5f8b", lwd = 1.5, xlab = g$name, ylab = "dOFV = -2LL minus -2LL of the fit",
                     main = g$name, ylim = range(c(0, crit * 1.3, q$dOFV), na.rm = TRUE))
      graphics::abline(h = crit, col = "#d62728", lty = 2, lwd = 2); graphics::abline(v = g$est, col = "black", lwd = 1.5)
      vb <- c(s[["Profile lower"]], s[["Profile upper"]]); vb <- vb[is.finite(vb)]; if (length(vb)) graphics::abline(v = vb, col = "#d62728", lwd = 2)
      wb <- c(s[["Wald lower"]], s[["Wald upper"]]); wb <- wb[is.finite(wb)]; if (length(wb)) graphics::abline(v = wb, col = "grey45", lty = 3, lwd = 2)
      bad <- !q$RetCode %in% 1:3; if (any(bad)) graphics::points(q$Value[bad], q$dOFV[bad], pch = 4, col = "#d62728", cex = 1.6, lwd = 2) }
    graphics::mtext(sprintf("Red dashed = %.2f (%s %%); red lines = profile interval; dotted grey = Wald interval (estimate +/- 1.96 SE); black = estimate; x = refit not converged", crit, level),
                    side = 1, line = 0.4, outer = TRUE, cex = 0.75) }
  n <- nrow(S); hgt <- 3.4 * ceiling(n / min(3L, n)) + 0.6
  try({ grDevices::pdf(file.path(rd, "PROFILE_PLOTS.pdf"), width = 10, height = hgt); pl(); grDevices::dev.off() }, silent = TRUE)
  try({ grDevices::png(file.path(rd, "PROFILE_PLOTS.png"), width = 1000, height = 100 * hgt, res = 100); pl(); grDevices::dev.off() }, silent = TRUE)
  try({ op <- graphics::par(no.readonly = TRUE); pl(); graphics::par(op) }, silent = TRUE)       # Plots pane / Plots tab of the app
  mins <-as.numeric(difftime(Sys.time(), t0, units = "mins"))
  hr("LIKELIHOOD PROFILE SUMMARY")
  cat(sprintf("-2LL of the fit %.3f; %s %% interval = where dOFV reaches %.2f (%.1f min).\n\n", ofv_fit, level, crit, mins))
  print(S, row.names = FALSE, right = FALSE)
  cat("\nFiles:", file.path(rd, "PROFILE_SUMMARY.csv"), "+ PROFILE_POINTS.csv, PROFILE_PLOTS.pdf / .png\n")
  if (interactive() && !isTRUE(.S3$muted) && .Platform$OS.type == "windows") try(shell.exec(file.path(rd, "PROFILE_PLOTS.png")), silent = TRUE)
  res <- list(summary = S, points = P, crit = crit, level = level, ofv = ofv_fit, fit_dir = fd, mins = mins, t = Sys.time())
  saveRDS(res, file.path(rd, "profile_result.rds"))
  invisible(res)
}
#<<< QC piece S25
