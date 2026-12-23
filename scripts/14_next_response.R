###############################################################################################
#  QC STEP 14 - Another response (for example a metabolite)
#
#  Does:      Adds a second response to the final model of the first one.
#  Input:     The final model of the first response, the dataset
#  Output:    Model files, fits, final model of the joint analysis
#  Check:     Which parameters are fixed and which are estimated again
#
#  Source:    03_mdl_to_mmdl/step3_make_mmdl_from_mdl.R (copied word for word; do not edit
#             here)
#
#  Functions: fm2_parent_pars, fm2_mdl_lines, fm2_sim, fm2_preview, fm2_read_est, fm2_fit,
#             fm_expand_response, run_next_responses
###############################################################################################

#>>> QC piece S36: lines 7500-7892 of step3_make_mmdl_from_mdl.R

# parameters of the first (parent) model that can come from the post hoc table
fm2_parent_pars <- function(M, pn, pelim = "linear") { pelim <- fm_elim_of(pelim)
  c("V", if (pelim != "mm") "Cl", if (pelim != "linear") c("Vmax", "Km"), if (!is.na(M$ev)) "Ka",
    unlist(lapply(if (pn >= 2) 2:pn else integer(0), function(j) c(paste0("V", j), paste0("Cl", j)))),
    if (M$bio) "logitbio") }

# model text: final parent model + the new response
fm2_mdl_lines <- function(M, pe, pn, N, e2, mper = FALSE) {
  ev <- M$ev; iv <- M$iv; bio <- M$bio; pelim <- fm_elim_of(N$pelim)
  per <- if (pn >= 2) 2:pn else integer(0)
  dist <- paste0(vapply(per, function(j) sprintf(" - Cl%d * (C - C%d)", j, j), ""), collapse = "")
  pp <- fm2_parent_pars(M, pn, pelim)
  pval <- function(p) if (p == "logitbio") log(pe$F / (1 - pe$F)) else pe[[p]]
  etas_p <- c("nV", if (pelim == "mm") "nVmax" else "nCl", if (!is.na(ev)) "nKa")
  om <- if (!is.null(pe$om)) pe$om else c(none = NA_real_)
  omp <- vapply(etas_p, function(e) if (!is.na(om[e])) om[[e]] else 0.1, numeric(1))
  om2 <- if (!is.null(e2$om)) e2$om else om
  par_lines <- switch(N$pmode,
    estimate = c("\tstparm(V = tvV * exp(nV))", if (pelim != "mm") "\tstparm(Cl = tvCl * exp(nCl))",
                 if (pelim == "mm") "\tstparm(Vmax = tvVmax * exp(nVmax))", if (pelim == "both") "\tstparm(Vmax = tvVmax)",
                 if (pelim != "linear") "\tstparm(Km = tvKm)", if (!is.na(ev)) "\tstparm(Ka = tvKa * exp(nKa))",
                 unlist(lapply(per, function(j) c(sprintf("\tstparm(V%d = tvV%d)", j, j), sprintf("\tstparm(Cl%d = tvCl%d)", j, j)))),
                 if (bio) "\tstparm(logitbio = tvlogitbio)",
                 vapply(pp, function(p) sprintf("\tfixef(tv%s = c(, %s, ))", p, fm_fmt(pval(p))), ""),
                 sprintf("\tranef(diag(%s) = c(%s))", paste(etas_p, collapse = ", "), paste(fm_fmt(omp), collapse = ", "))),
    posthoc  = c(vapply(pp, function(p) sprintf("\tfcovariate(%s)                # %s post hoc of the %s model", N$ph[[p]], p, N$resp1), ""),
                 vapply(pp, function(p) sprintf("\t%s = %s", p, N$ph[[p]]), "")),
    frozen   = c(vapply(pp, function(p) sprintf("\tstparm(%s = tv%s)", p, p), ""),
                 vapply(pp, function(p) sprintf("\tfixef(tv%s(freeze) = c(, %s, ))   # frozen at the final %s estimate", p, fm_fmt(pval(p)), N$resp1), "")))
  form  <- if (N$link == "linear") fm_elim_flux(pelim) else "Vmaxf * C / (Kmf + C)"   # linear: formed by the parent elimination flux
  elimx <- if (N$elim == "linear") "Clm * Cm" else "Vmaxm * Cm / (Kmm + Cm)"
  mdist <- if (mper) " - Clm2 * (Cm - Cm2)" else ""
  ov <- N$obsvar
  merr <- switch(N$err,
    prop    = c(sprintf("\terror(MEps = %s)                 # proportional SD", fm_fmt(e2$prop)),
                sprintf("\tobserve(%s = Cm + MEps * sqrt(%s + Cm^2))   # proportional (tiny constant avoids a zero variance)", ov, fm_fmt(e2$add_tiny^2))),
    comb    = c(sprintf("\terror(MEps = %s)                 # proportional SD", fm_fmt(e2$prop)),
                sprintf("\tobserve(%s = Cm + MEps * sqrt((MAdd/sigma())^2 + Cm^2))   # combined: SD = sqrt(MAdd^2 + (MEps*Cm)^2)", ov)),
    add     = c(sprintf("\terror(MEps = %s)                 # additive SD", fm_fmt(e2$add)), sprintf("\tobserve(%s = Cm + MEps)", ov)))
  etas_m <- c("nVm", if (N$elim == "linear") "nClm" else "nVmaxm")
  omm <- vapply(etas_m, function(e) if (!is.na(om2[e])) om2[[e]] else 0.1, numeric(1))
  c("test(){",
    sprintf("\t# %s: final %d-compartment model, %s elimination (%s)", N$resp1, pn, fm_elim_short(pelim),
            switch(N$pmode, estimate = "estimated together with the new response", posthoc = "individual post hoc parameters as covariates",
                   frozen = "parameters frozen at the final estimates")),
    sprintf("\t# %s: %s formation from the %s central compartment, %s elimination%s", N$resp, N$link, N$resp1, N$elim,
            if (mper) ", peripheral compartment (linear)" else ""),
    if (!is.na(ev)) sprintf("\tderiv(%s = - Ka * %s)", ev, ev),
    sprintf("\tderiv(A1 = %s- %s%s)", if (!is.na(ev)) paste0("Ka * ", ev, " ") else "", fm_elim_flux(pelim), dist),
    vapply(per, function(j) sprintf("\tderiv(A%d = Cl%d * (C - C%d))", j, j, j), ""),
    "\tC = A1 / V",
    vapply(per, function(j) sprintf("\tC%d = A%d / V%d", j, j, j), ""),
    if (!is.na(iv)) (if (M$inf) "\tdosepoint(A1, duration = (Dur))" else "\tdosepoint(A1)"),
    if (!is.na(ev)) (if (bio) sprintf("\tdosepoint(%s, bioavail = (bio))", ev) else sprintf("\tdosepoint(%s)", ev)),
    if (M$inf) "\tcovariate(Dur)                       # IV infusion duration",
    if (bio) "\tbio = ilogit(logitbio)",
    if (N$keep1) { el <- fm_err_lines(M$err, pe); c(el$obs, el$st, el$fx) },   # parent: same residual error model as its final model
    par_lines,
    sprintf("\t# --- %s ---", N$resp),
    sprintf("\tderiv(Am = %s - %s%s)", form, elimx, mdist),
    if (mper) "\tderiv(Am2 = Clm2 * (Cm - Cm2))",
    "\tCm = Am / Vm",
    if (mper) "\tCm2 = Am2 / Vm2",
    merr,
    "\tstparm(Vm = tvVm * exp(nVm))",
    if (N$elim == "linear") "\tstparm(Clm = tvClm * exp(nClm))" else c("\tstparm(Vmaxm = tvVmaxm * exp(nVmaxm))", "\tstparm(Kmm = tvKmm)"),
    if (N$link == "saturable") c("\tstparm(Vmaxf = tvVmaxf)", "\tstparm(Kmf = tvKmf)"),
    if (mper) c("\tstparm(Vm2 = tvVm2)", "\tstparm(Clm2 = tvClm2)"),
    if (N$err == "comb") "\tstparm(MAdd = tvMAdd)",
    sprintf("\tfixef(tvVm = c(0, %s, ))", fm_fmt(e2$Vm)),
    if (N$elim == "linear") sprintf("\tfixef(tvClm = c(0, %s, ))", fm_fmt(e2$Clm)) else
      c(sprintf("\tfixef(tvVmaxm = c(0, %s, ))", fm_fmt(e2$Vmaxm)), sprintf("\tfixef(tvKmm = c(0, %s, ))", fm_fmt(e2$Kmm))),
    if (N$link == "saturable") c(sprintf("\tfixef(tvVmaxf = c(0, %s, ))", fm_fmt(e2$Vmaxf)), sprintf("\tfixef(tvKmf = c(0, %s, ))", fm_fmt(e2$Kmf))),
    if (mper) c(sprintf("\tfixef(tvVm2 = c(0, %s, ))", fm_fmt(e2$Vm2)), sprintf("\tfixef(tvClm2 = c(0, %s, ))", fm_fmt(e2$Clm2))),
    if (N$err == "comb") (if (isTRUE(N$addfix)) sprintf("\tfixef(tvMAdd(freeze) = c(, %s, ))   # additive SD, FIXED", fm_fmt(e2$addc)) else
                            sprintf("\tfixef(tvMAdd = c(0, %s, ))   # additive SD, estimated", fm_fmt(e2$addc))),
    sprintf("\tranef(diag(%s) = c(%s))", paste(etas_m, collapse = ", "), paste(fm_fmt(omm), collapse = ", ")),
    "}")
}

# typical profiles (parent + new response) by numerical integration (RK4), single dose
fm2_sim <- function(tg, amt, dur, ev, M, pe, pn, N, e2, mper = FALSE) {
  V <- pe$V; Cl <- pe$Cl; Ka <- pe$Ka; F <- if (M$bio) pe$F else 1
  Vp <- c(pe$V2, pe$V3); Clp <- c(pe$Cl2, pe$Cl3); np <- pn - 1
  rate <- if (!ev && is.finite(dur) && dur > 0) amt / dur else 0
  pelim <- fm_elim_of(N$pelim)                  # parent elimination flux (linear / MM / both)
  pflux <- function(C) (if (pelim != "mm") Cl * C else 0) + (if (pelim != "linear") pe$Vmax * C / (pe$Km + C) else 0)
  f <- function(t, y) {
    C <- y[2] / V; Cm <- y[5] / e2$Vm
    dp <- 0; dy <- numeric(7)
    for (j in seq_len(np)) { Cj <- y[2 + j] / Vp[j]; fl <- Clp[j] * (C - Cj); dp <- dp + fl; dy[2 + j] <- fl }
    pel <- pflux(C)
    form <- if (N$link == "linear") pel else e2$Vmaxf * C / (e2$Kmf + C)
    el <- if (N$elim == "linear") e2$Clm * Cm else e2$Vmaxm * Cm / (e2$Kmm + Cm)
    md <- if (mper) e2$Clm2 * (Cm - y[6] / e2$Vm2) else 0
    dy[1] <- -Ka * y[1]
    dy[2] <- Ka * y[1] - pel - dp + (if (t < dur) rate else 0)
    dy[5] <- form - el - md
    dy[6] <- md
    dy
  }
  y <- numeric(7)
  if (ev) y[1] <- F * amt else if (rate == 0) y[2] <- amt
  out <- matrix(NA_real_, length(tg), 2)
  out[1, ] <- c(y[2] / V, y[5] / e2$Vm)
  for (i in seq_along(tg)[-1]) {
    h <- tg[i] - tg[i - 1]; t <- tg[i - 1]
    k1 <- f(t, y); k2 <- f(t + h / 2, y + h / 2 * k1); k3 <- f(t + h / 2, y + h / 2 * k2); k4 <- f(t + h, y + h * k3)
    y <- y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    out[i, ] <- c(y[2] / V, y[5] / e2$Vm)
  }
  out
}

fm2_preview <- function(S, M, pe, pn, N, e2, route_obs, yscale, out_dir, tag) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !length(route_obs)) return(invisible(NULL))
  bin_t <- function(x) { u <- sort(unique(x)); g <- cumsum(c(TRUE, diff(u) > pmax(0.15 * u[-1], 1e-6)))
                         stats::ave(x, g[match(x, u)], FUN = stats::median) }
  O <- list(); MN <- list(); PR <- list()
  for (nm in names(route_obs)) {
    o <- route_obs[[nm]]; if (is.null(o) || !nrow(o)) next
    ev <- !identical(nm, "A1")
    pan <- sprintf("%s after %s (%s, first dose, %s)", N$resp, nm, if (ev) "absorption" else if (M$inf) "IV infusion" else "IV bolus", attr(o, "where"))
    o$.pan <- pan; o$.grp <- paste(o$.id, o$.dose_no); o$.xn <- bin_t(o$.tad_nca)
    O[[nm]] <- o[, c(".pan", ".grp", ".tad_nca", ".y")]
    mm <- stats::aggregate(.y ~ .xn, data = o, FUN = function(v) c(m = mean(v), s = stats::sd(v)))
    MN[[nm]] <- data.frame(.pan = pan, .xn = mm$.xn, m = mm$.y[, "m"], s = mm$.y[, "s"])
    tg <- seq(0, max(o$.tad_nca) * 1.05, length.out = 800)
    key <- unique(o[, c(".id", ".dose_no", ".dose", ".dose_row")])
    durs <- if (M$inf && !ev) eda_num(S$data[[M$durcol]][key$.dose_row]) else rep(0, nrow(key))
    pr <- rowMeans(vapply(seq_len(nrow(key)), function(i) fm2_sim(tg, key$.dose[i], durs[i], ev, M, pe, pn, N, e2)[, 2], numeric(length(tg))))
    PR[[nm]] <- data.frame(.pan = pan, t = tg, p = pr)
  }
  if (!length(O)) return(invisible(NULL))
  O <- do.call(rbind, O); MN <- do.call(rbind, MN); PR <- do.call(rbind, PR)
  ttl <- sprintf("%s initial estimates: Vm = %s, %s", N$resp, signif(e2$Vm, 3),
                 if (N$elim == "linear") paste("Clm =", signif(e2$Clm, 3)) else paste0("Vmaxm = ", signif(e2$Vmaxm, 3), ", Kmm = ", signif(e2$Kmm, 3)))
  for (lg in c(FALSE, TRUE)[c(yscale %in% c("Linear", "Both"), yscale %in% c("Log", "Both"))]) {
    oo <- if (lg) O[O$.y > 0, ] else O; mm <- if (lg) MN[MN$m > 0, ] else MN; pp <- if (lg) PR[PR$p > 0, ] else PR
    p <- ggplot2::ggplot() +
      ggplot2::geom_line(data = oo, ggplot2::aes(.tad_nca, .y, group = .grp), colour = "grey75", alpha = 0.6) +
      ggplot2::geom_errorbar(data = mm, ggplot2::aes(.xn, ymin = pmax(m - s, if (lg) m / 10 else -Inf), ymax = m + s), width = 0) +
      ggplot2::geom_point(data = mm, ggplot2::aes(.xn, m), size = 2.2) +
      ggplot2::geom_line(data = pp, ggplot2::aes(t, p), colour = "red", linewidth = 1.1) +
      ggplot2::facet_wrap(~.pan, scales = "free") + ggplot2::theme_bw(base_size = 11) +
      ggplot2::labs(title = paste0(ttl, if (lg) "  (log)" else ""), x = "Time after dose", y = N$resp,
                    caption = sprintf("black = observed %s mean (SD), grey = individual profiles, red = predicted typical %s (from the final %s model)", N$resp, N$resp, N$resp1))
    if (lg) p <- p + ggplot2::scale_y_log10()
    f <- file.path(out_dir, sprintf("preview_%s_%s%s.png", N$resp, tag, if (lg) "_log" else ""))
    suppressMessages(suppressWarnings(ggplot2::ggsave(f, p, width = 5 + 4.5 * length(unique(O$.pan)), height = 5.5, dpi = 130)))
    suppressMessages(suppressWarnings(print(p)))
  }
  invisible(NULL)
}

# final estimates of a fit -> starting values (new-response parameters)
fm2_read_est <- function(fit_dir, e2) {
  th <- tryCatch(utils::read.csv(file.path(fit_dir, "theta.csv"), check.names = FALSE, colClasses = "character"), error = function(e) NULL)
  if (is.null(th)) return(e2)
  tv <- stats::setNames(eda_num(th$Estimate), th$Parameter)
  for (p in c("Vm", "Clm", "Vmaxm", "Kmm", "Vmaxf", "Kmf", "Vm2", "Clm2")) if (!is.na(tv[paste0("tv", p)])) e2[[p]] <- unname(tv[paste0("tv", p)])
  if (!is.na(tv["tvMMultStdev"])) e2$prop <- unname(tv["tvMMultStdev"])
  if (!is.na(tv["MEps"])) { e2$add <- unname(tv["MEps"]); e2$prop <- unname(tv["MEps"]) }
  if (!is.na(tv["tvMAdd"])) e2$addc <- unname(tv["tvMAdd"])
  e2
}

fm2_fit <- function(ctx, mname, lines, map, desc, data_file, estargs, host, pe, e2) {
  SQ <- getOption("pkwf.seq_ipp")             # sequential automatic route: fit the response stage (PK fixed per subject)
  if (!is.null(SQ)) { T <- tryCatch(fm_seq_apply(SQ, lines, map, data_file, estargs, ctx$mdir, mname), error = function(e) { cat("   sequential:", conditionMessage(e), "\n"); NULL })
    if (!is.null(T)) { lines <- T$lines; map <- T$map; data_file <- T$data_file; estargs <- T$estargs
      desc <- paste0(desc, " - SEQUENTIAL: PK fixed per subject (post hoc of ", basename(SQ$fit), ")")
      cat(sprintf("   sequential: %s fitted, PK fixed per subject (%s)\n", paste(T$obs, collapse = " + "), paste(T$ipp, collapse = ", "))) } }
  mname <- fm_short_mname(mname, ctx$mdir)
  txt <-c(paste0("##Author: ", Sys.getenv("USERNAME", "consultant")), paste0("##Description: ", desc),
           paste0("##Based on: ", mname, ".mdl"), "", paste0("##DATA ", basename(data_file)), "",
           paste0("##MAP  ", paste(map, collapse = " ")), "", "##MODEL", lines, "", "##ESTARGS", estargs, "")
  mdl_file <- file.path(ctx$mdir, paste0(mname, ".mdl")); mmdl_file <- file.path(ctx$mdir, paste0(mname, ".mmdl"))
  writeLines(lines, mdl_file); writeLines(txt, mmdl_file); if (!is.null(.S3$tr_preset)) .S3$last_mmdl <- mmdl_file
  cat("Model files:", basename(mdl_file), "+", basename(mmdl_file), "  (", ctx$mdir, ")\n")
  json <- file.path(ctx$mdir, paste0(mname, "_nlme_host.json")); writeLines(host_json_lines(host$cores, host$mode), json)
  fd <- list.dirs(ctx$mdir, recursive = FALSE); fd <- fd[grepl(paste0("^fitmodel_", mname, "_[0-9]+$"), basename(fd))]
  same <- fd[vapply(fd, function(d) { f <- file.path(d, "fitted_model.mmdl")
    file.exists(f) && file.exists(file.path(d, "theta.csv")) && identical(.fm_norm(readLines(f, warn = FALSE)), .fm_norm(txt)) }, logical(1))]
  if (length(same)) {
    fit_dir <- same[1]; cat("   (this model was already fitted - results reused from", basename(fit_dir), ")\n")
  } else {
    ok <- tryCatch({ suppressMessages(Certara.RsNLME::read_mmdl(mmdl_file, directoryToRun = file.path(tempdir(), "fm2_check"))); TRUE },
                   error = function(e) { cat("  VALIDATION ERROR:", conditionMessage(e), "\n"); FALSE })
    if (!ok) return(NULL)
    t0 <- Sys.time()
    run_metamodel_stoppable(mmdl_file, json)
    fd <- list.dirs(ctx$mdir, recursive = FALSE); fd <- fd[grepl(paste0("^fitmodel_", mname, "_[0-9]+$"), basename(fd))]
    if (!length(fd)) { cat("No fit folder found\n"); return(NULL) }
    fit_dir <- fd[order(file.info(fd)$mtime, decreasing = TRUE)][1]
    cat(sprintf("\nFit finished in %.1f min -> %s\n", as.numeric(difftime(Sys.time(), t0, units = "mins")), fit_dir))
    if (!file.exists(file.path(fit_dir, "theta.csv"))) {
      ef <- list.files(fit_dir, "^err[0-9]*\\.txt$", full.names = TRUE)
      msg <- unique(unlist(lapply(ef, readLines, warn = FALSE))); msg <- msg[nzchar(trimws(msg))]
      cat("\nTHE FIT FAILED. Engine messages:\n", paste0("   ", utils::head(msg, 6)), sep = "\n")
      return(NULL)
    }
    writeLines(txt, file.path(fit_dir, "fitted_model.mmdl"))
  }
  rf <- fm_read_fit(fit_dir, pe)
  e2n <- fm2_read_est(fit_dir, e2); if (!is.null(rf$est$om)) e2n$om <- rf$est$om
  fm_report(fit_dir)
  c(list(mdl = mdl_file, mmdl = mmdl_file, fit_dir = fit_dir, e2 = e2n), rf)
}

fm_expand_response <- function(S, fm, nca, yscale) {
  ctx <- fm$ctx; final <- fm$final; M <- ctx$M; r1 <- ctx$r
  hr("EXPAND THE MODEL WITH A NEW RESPONSE")
  if (!ask_yn(sprintf("Expand the final %s model (%s) to include the new response?", r1, fm_lab(final)), TRUE)) return(invisible(NULL))
  others <- setdiff(unique(S$obs$.resp), r1)
  r2 <- ask("Name (dataset column) of the new response", if (length(others)) others[1] else "")
  # dataset
  dch <- ask_choice(sprintf("Dataset for %s:", r2),
                    c(sprintf("Current dataset (%s)", basename(S$path)), "Another dataset (a window opens; e.g. one that already has the post hoc values)"),
                    sprintf("Current dataset (%s)", basename(S$path)))
  dpath <- if (startsWith(dch, "Current")) S$path else
    ask_file("Select the dataset for the new response", exts = c("csv", "txt", "dat"), start_dir = dirname(S$path), filter_name = "Dataset")
  d2 <- utils::read.csv(dpath, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA", "."))
  if (grepl("^#", names(d2)[1])) names(d2)[1] <- sub("^#\\s*", "", names(d2)[1])
  hit <- names(d2)[toupper(names(d2)) == toupper(r2)]
  r2 <- if (length(hit)) hit[1] else eda_ask_col(sprintf("'%s' is not a column of %s. Column of the new response", r2, basename(dpath)), names(d2))
  for (cc in c(S$id, S$time, ctx$dp)) if (!cc %in% names(d2)) { cat("The dataset has no column", cc, "-> stopping here.\n"); return(invisible(NULL)) }
  # post hoc
  pelim <- fm_elim_of(final$elim)
  pp <- fm2_parent_pars(M, final$ncmt, pelim)
  use_ph <- ask_yn(sprintf("Use the post hoc (individual) parameters of the %s model to expand the dataset (%s)?", r1, paste(pp, collapse = ", ")), FALSE)
  ph <- list(); changed <- FALSE
  if (use_ph) {
    phf <- tryCatch(utils::read.csv(file.path(final$fit_dir, "posthoc.csv"), check.names = FALSE), error = function(e) NULL)
    idp <- if (!is.null(phf)) (if (S$id %in% names(phf)) S$id else names(phf)[2]) else NA
    if (!is.null(phf)) phf <- phf[!duplicated(phf[[idp]]), , drop = FALSE]
    for (p in pp) {
      have <- eda_find(names(d2), c(paste0("PH_", p)))
      if (nzchar(have)) { ph[[p]] <- have; next }
      if (is.null(phf) || !p %in% names(phf)) { cat("   post hoc of", p, "not found -> stopping here.\n"); return(invisible(NULL)) }
      v <- phf[[p]][match(d2[[S$id]], phf[[idp]])]
      tvp <- if (p == "logitbio") log(final$est$F / (1 - final$est$F)) else final$est[[p]]
      v[is.na(v)] <- tvp
      d2[[paste0("PH_", p)]] <- v; ph[[p]] <- paste0("PH_", p); changed <- TRUE
    }
    cat("   post hoc columns:", paste(unlist(ph), collapse = ", "), if (changed) "(added from the final fit)" else "(already in the dataset)", "\n")
  }
  data_file <- file.path(ctx$mdir, if (changed) paste0(tools::file_path_sans_ext(basename(dpath)), "_with_posthoc_", r1, ".csv") else basename(dpath))
  if (changed) utils::write.csv(d2, data_file, row.names = FALSE, na = ".") else if (normalizePath(dpath, winslash = "/") != normalizePath(data_file, winslash = "/", mustWork = FALSE)) file.copy(dpath, data_file, overwrite = TRUE)
  cat("   dataset for the new model:", data_file, "\n")
  # model structure
  mode <- ask_choice(sprintf("Model %s only, or %s and %s simultaneously?", r2, r1, r2),
                     c(sprintf("%s only (the %s observations are not used)", r2, r1), sprintf("Both responses simultaneously (%s + %s)", r1, r2)),
                     sprintf("%s only (the %s observations are not used)", r2, r1))
  simul <- startsWith(mode, "Both")
  link <- if (startsWith(ask_choice(sprintf("How is %s formed from the central compartment of %s?", r2, r1),
                                    c(sprintf("Linear (formed by the %s elimination flux %s)", r1, fm_elim_flux(pelim)), "Saturable (Vmaxf * C / (Kmf + C))"),
                                    sprintf("Linear (formed by the %s elimination flux %s)", r1, fm_elim_flux(pelim))), "Linear")) "linear" else "saturable"
  elim <- if (startsWith(ask_choice(sprintf("How is %s eliminated?", r2), c("Linear clearance (Clm * Cm)", "Saturable (Vmaxm * Cm / (Kmm + Cm))"),
                                    "Linear clearance (Clm * Cm)"), "Linear")) "linear" else "saturable"
  y2v <- eda_num(d2[[r2]]); y2v <- y2v[is.finite(y2v) & y2v > 0]
  add0 <- fm_add_sd0(y2v)                           # proposed additive SD = 10th percentile of the observed values
  eopt <- c(sprintf("Combined: additive + proportional (additive SD proposed = 10th percentile of %s = %s)", r2, add0),
            "Proportional", "Additive")
  errc <- ask_choice(sprintf("Residual error of %s%s:", r2, if (simul) sprintf(" (its own error, different from the %s CEps)", r1) else ""),
                     eopt, eopt[1])
  err <- c("comb", "prop", "add")[match(errc, eopt)]
  addc <- add0; addfix <- TRUE
  if (err == "comb") {
    addc   <- ask_number(sprintf("  Additive SD (10th percentile of %s = %s, smallest = %s)", r2, add0, signif(min(y2v), 3)), add0, min = 0)
    addfix <- ask_yn("  Fix the additive SD (not estimated)?", TRUE)
  }
  pmode <- if (simul) "estimate" else if (use_ph) "posthoc" else "frozen"
  N <- list(resp = r2, resp1 = r1, obsvar = paste0(gsub("[^A-Za-z0-9]", "", r2), "Obs"), pmode = pmode, keep1 = simul,
            link = link, elim = elim, err = err, ph = ph, addfix = addfix, pelim = pelim)
  if (identical(N$obsvar, "CObs")) N$obsvar <- "C2Obs"
  # initial estimates: volume and clearance like the parent
  y1 <- S$obs$.y[S$obs$.resp == r1 & S$obs$.y > 0]; y2 <- eda_num(d2[[r2]]); y2 <- y2[is.finite(y2) & y2 > 0]
  pe <- final$est
  e2 <- list(Vm = pe$V, Clm = pe$Cl, Kmm = signif(stats::median(y2), 3), Kmf = signif(stats::median(y1), 3), prop = 0.3,
             add = signif(0.05 * stats::median(y2), 2), add_tiny = signif(0.001 * stats::median(y2), 2), addc = addc)
  e2$Vmaxm <- e2$Clm * e2$Kmm; e2$Vmaxf <- pe$Cl * e2$Kmf
  cat(sprintf("\nModel: %s (%s) + %s: %s formation, %s elimination, %s error\n", r1,
              switch(pmode, estimate = "estimated", posthoc = "post hoc covariates", frozen = "frozen final estimates"), r2, link, elim, errc))
  # observed first-dose profiles of the new response per route (same stratum as the first model)
  ob2 <- data.frame(d2, check.names = FALSE); ob2$.y <- eda_num(ob2[[r2]])
  mdv <- eda_find(names(ob2), "MDV"); keep <- is.finite(ob2$.y)
  if (nzchar(mdv)) keep <- keep & !(eda_num(ob2[[mdv]]) %in% 1)
  ob2 <- ob2[keep, , drop = FALSE]; ob2$.id <- ob2[[S$id]]; ob2$.t <- eda_num(ob2[[S$time]]); ob2$.resp <- r2
  route_obs <- list()
  for (nm in c(M$iv, M$ev)[!is.na(c(M$iv, M$ev))]) if (!is.null(nca$routes[[nm]]))
    route_obs[[nm]] <- tryCatch(fm_route_obs(S, ob2, nca$routes[[nm]], nca$routes, intersect(nca$res[[r1]]$st, names(ob2)), ctx$src),
                                error = function(e) NULL)
  mname <- sprintf("%s_%s_%s_1cmt", ctx$stem, r1, r2)
  k <- 0L
  repeat {
    k <- k + 1L
    writeLines(fm2_mdl_lines(M, pe, final$ncmt, N, e2), file.path(ctx$mdir, paste0(mname, ".mdl")))
    cat("\nInitial estimates for ", r2, " (written to ", mname, ".mdl):\n", sep = "")
    cat(sprintf("   Vm    = %s\n", signif(e2$Vm, 5)))
    if (elim == "linear") cat(sprintf("   Clm   = %s\n", signif(e2$Clm, 5))) else cat(sprintf("   Vmaxm = %s\n   Kmm   = %s\n", signif(e2$Vmaxm, 5), signif(e2$Kmm, 5)))
    if (link == "saturable") cat(sprintf("   Vmaxf = %s\n   Kmf   = %s\n", signif(e2$Vmaxf, 5), signif(e2$Kmf, 5)))
    fm2_preview(S, M, pe, final$ncmt, N, e2, route_obs, yscale, ctx$mdir, sprintf("%02d", k))
    cat("   preview (observed", r2, "mean vs predicted typical profile) in", ctx$mdir, "\n")
    if (ask_yn("Accept these initial estimates?", TRUE)) break
    cat("Enter the new values (Enter = keep):\n")
    e2$Vm <- ask_number("  Vm", signif(e2$Vm, 5), min = 1e-12)
    if (elim == "linear") e2$Clm <- ask_number("  Clm", signif(e2$Clm, 5), min = 1e-12) else {
      e2$Vmaxm <- ask_number("  Vmaxm", signif(e2$Vmaxm, 5), min = 1e-12); e2$Kmm <- ask_number("  Kmm", signif(e2$Kmm, 5), min = 1e-12) }
    if (link == "saturable") { e2$Vmaxf <- ask_number("  Vmaxf", signif(e2$Vmaxf, 5), min = 1e-12); e2$Kmf <- ask_number("  Kmf", signif(e2$Kmf, 5), min = 1e-12) }
  }
  # fit
  nonlin <- link == "saturable" || elim == "saturable" || pelim != "linear"
  estargs <- ask_estargs(ode_default = if (nonlin) "DVERK" else "MatrixExponent")
  host <- if (!is.null(fm$host)) fm$host else ask_cores()
  cols <- names(d2)
  map <- c(paste0("id=", S$id), paste0("time=", S$time), paste0(ctx$dp, "=", ctx$dp), if (M$inf) paste0("Dur=", M$durcol),
           if (simul) paste0("CObs=", r1), paste0(N$obsvar, "=", r2), if (nzchar(mdv)) paste0("MDV=", mdv),
           if (pmode == "posthoc") paste0(unlist(ph), "=", unlist(ph)))
  desc <- sprintf("%s + %s (%s; %s formation, %s elimination) - step 3", r1, r2, if (simul) "simultaneous" else "sequential", link, elim)
  hr(sprintf("FIT - %s with 1 compartment", r2))
  m1 <- fm2_fit(ctx, mname, fm2_mdl_lines(M, pe, final$ncmt, N, e2), map, desc, data_file, estargs, host, pe, e2)
  if (is.null(m1)) return(invisible(NULL))
  m1$ncmt <- 1L; m1 <- fm_show_gof(m1, sprintf("%s + %s (1 compartment for %s)", r1, r2, r2))
  models <- list(m1); cur <- m1
  if (ask_yn(sprintf("Add a peripheral compartment to %s (linear flow around its central compartment)?", r2), FALSE)) {
    e3 <- m1$e2; e3$Vm2 <- e3$Vm; e3$Clm2 <- if (elim == "linear") e3$Clm else e3$Vmaxm / e3$Kmm
    pe3 <- if (simul) m1$est else pe
    if (!ask_yn("Same estimation settings as the previous fit?", TRUE)) estargs <- ask_estargs(ode_default = if (nonlin) "DVERK" else "MatrixExponent")
    hr(sprintf("FIT - %s with 2 compartments", r2))
    mname2 <- sub("_1cmt$", "_2cmt", mname)
    m2 <- fm2_fit(ctx, mname2, fm2_mdl_lines(M, pe3, final$ncmt, N, e3, mper = TRUE), map, sub(" - step 3", ", peripheral compartment - step 3", desc),
                  data_file, estargs, host, pe3, e3)
    if (!is.null(m2)) {
      m2$ncmt <- 2L; m2$lrt <- fm_lrt(m1, m2)
      m2 <- fm_show_gof(m2, sprintf("%s + %s (2 compartments for %s)", r1, r2, r2))
      models <- list(m1, m2)
      fm_compare(models)
    } else cat("The 2-compartment fit failed - you stay with 1 compartment for", r2, "\n")
  }
  if (length(models) > 1L) {
    sug <- if (isTRUE(models[[2]]$lrt$p < FM_ALPHA)) 2L else 1L
    lab <- c(sprintf("1 compartment for %s  (-2LL = %.2f)", r2, models[[1]]$ofv),
             sprintf("2 compartments for %s  (-2LL = %.2f, p vs 1 cmt = %s)", r2, models[[2]]$ofv, format.pval(models[[2]]$lrt$p, digits = 3)))
    lab[sug] <- paste0(lab[sug], "   <- SUGGESTED")
    cur <- models[[match(ask_choice(sprintf("Which %s model do you keep?", r2), lab, lab[sug]), lab)]]
  }
  # FINAL folder for the new response: .mdl + .mmdl (final estimates) + dataset
  fdir <- file.path(ctx$mdir, paste0("FINAL_MODEL_", r2)); dir.create(fdir, showWarnings = FALSE)
  file.copy(data_file, fdir, overwrite = TRUE)
  pef <- if (simul) cur$est else pe
  lines_f <- fm2_mdl_lines(M, pef, final$ncmt, N, cur$e2, mper = cur$ncmt == 2L)
  writeLines(lines_f, file.path(fdir, basename(cur$mdl)))
  mm <- readLines(cur$mmdl, warn = FALSE); i1 <- which(mm == "##MODEL"); i2 <- which(mm == "##ESTARGS")
  mm <- c(mm[seq_len(i1)], lines_f, "", mm[i2:length(mm)])
  mm <- sub("^##DATA .*$", paste0("##DATA ", basename(data_file)), mm)
  mm <- sub("^##Description: (.*)$", "##Description: FINAL \\1 - initial values = final estimates", mm)
  writeLines(mm, file.path(fdir, basename(cur$mmdl)))
  cur <- fm_final_extras(cur, d2, S$id, S$time, host, yscale, fdir,
                         sprintf("%s + %s (%d compartment%s for %s)", r1, r2, cur$ncmt, if (cur$ncmt > 1) "s" else "", r2),
                         excl = c(ctx$dp, r1, r2, unique(S$obs$.resp)),
                         model_files = list(mmdl = file.path(fdir, basename(cur$mmdl)), mdl = file.path(fdir, basename(cur$mdl))), inplace = TRUE,
                         final_dir = fdir)
  box <- list(fdir = fdir, final = cur, S = list(path = data_file),
              cmt_txt = sprintf("%s + %s, %d compartment%s for %s", r1, r2, cur$ncmt, if (cur$ncmt > 1) "s" else "", r2))
  do.call(fm_final_box, box)
  if (interactive() && !isTRUE(.S3$muted) && .Platform$OS.type == "windows") try(shell.exec(fdir), silent = TRUE)
  invisible(list(models = models, final = cur, dir = fdir, box = box))
}

run_next_responses <- function(S, fm, nca, yscale) {
  res <- list()
  # a drawn model that already observes EVERY response of the dataset: nothing left to add
  oc <- c(fm$ctx$M$custom$obs_cols, fm$final$ctx$M$custom$obs_cols)
  left <- setdiff(unique(as.character(S$obs$.resp)), oc)
  if (length(oc) && !length(left)) {
    cat("\nThe model already fits every response of the dataset (", paste(unique(oc), collapse = ", "),
        ") simultaneously - no other response to add.\n", sep = "")
    return(invisible(res))
  }
  repeat {
    hr("ANOTHER RESPONSE?")
    if (!ask_yn("Do you have another response to analyze (e.g. a metabolite)?", FALSE)) break
    if (ask_yn("Do you already have a model file (.mdl) for this response?", FALSE)) {
      res[[length(res) + 1L]] <- have_mdl_path(run_now = TRUE, yscale = yscale)
      next
    }
    res[[length(res) + 1L]] <- fm_expand_response(S, fm, nca, yscale)
    break
  }
  invisible(res)
}
#<<< QC piece S36
