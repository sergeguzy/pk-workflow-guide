###############################################################################################
#  QC STEP 41 - Model builder: automatic route, PK/PD
#
#  Does:      Average PK, starting values of the PD, PK and PD fit together, VPC. Also the
#             sequential fit with individual PK parameters.
#  Input:     Dataset with a PK and a PD response
#  Output:    Fit folders, tables, VPC
#  Check:     Which PK parameters are fixed in the sequential fit
#
#  Source:    06_shiny_app/model_graph.R (copied word for word; do not edit here)
#
#  Functions: mg_auto_pkpd_run, mg_seq_prepare, mg_seq_data
###############################################################################################

#>>> QC piece G12: lines 3650-3929 of model_graph.R

# ---- AUTOMATIC PK/PD ROUTE (continuous PD: direct Emax or indirect response), on top of the PK model of the builder:
#   1. the PD model added to the PK model (any PK model the PK route handles: IV, oral, IV + oral, infusions, 1-3 compartments):
#      direct Emax (enhance: E = E0 + Emax x C/(EC50 + C); inhibit: E = E0 x (1 - Imax x C/(IC50 + C))), optional effect
#      compartment; or indirect response (inhibit / stimulate the production Kin or the loss Kout, baseline at steady state
#      Kin = R0 x Kout); with or without the Hill coefficient Gam (or both, tested by LRT)
#   2. THE AVERAGE PK: quick NCA starting values, then the typical curve of each stratum fitted to the concentrations and FIXED
#   3. PD starting values from the data and the average PK: E0 / R0 = the first observed PD value (median over subjects),
#      Emax / Imax = the maximum effect seen in the stratum x time means, EC50 / IC50 = the median concentration of the average
#      PK, Kout (and ke0) = ln 2 / the delay between the peak concentration and the peak effect, Gam = 1; then the PD part
#      fitted to the data with the PK fixed (a coarse search + a local fit = fm_fast_sim()$pd_fit); good = r2 of the means >= 0.6
#   4. PK and PD estimated together in NLME from those values; if the fit fails: a second try with random effects only on the PK
#      and the baseline; if it still fails or the PD search found no good region, the user is ASKED (tab 3) for other initial
#      values (or to continue / stop) - the user helps the automatic system
#   5. Hill coefficient tested (LRT) when asked, VPC of the PK and the PD by stratum, the report
MG_PKPD_SHAPE <- c("Emax without the Hill coefficient" = "emax", "Sigmoid Emax (Hill coefficient Gam)" = "sig",
                   "Let the app decide: Emax first, then the Hill coefficient tested (likelihood ratio test)" = "test")
mg_auto_pkpd_run <- function(A) {
  on.exit(options(pkwf.seq_ipp = NULL, pkwf.seq_tried = NULL), add = TRUE)   # sequential fit: state of this route only
  rd <- A$rd; K <- A$pkpd; a_str <- A$a_str %||% 0.05
  status <- function(...) { x <- paste0(...); writeLines(c(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), x), file.path(rd, "auto_status.txt")); hr(paste("AUTOMATIC PK/PD ROUTE -", x)) }
  num <- function(v) suppressWarnings(as.numeric(as.character(v)))
  sdat <- utils::read.csv(A$data_file, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA", "."))
  if (!K$col %in% names(sdat)) stop("the PD column ", K$col, " is not in the dataset", call. = FALSE)
  y <- num(sdat[[K$col]]); if (sum(is.finite(y)) < 5) stop("the PD column ", K$col, " has fewer than 5 values", call. = FALSE)
  # ---- 1. the PK/PD model
  status("1. the PK/PD model")
  m0 <- A$m; mp <- A$map
  pk_o <- m0$obs$name[!m0$obs$err %in% c("cat", "count", "tte", "markov")]
  pk_o <- pk_o[pk_o %in% names(mp) & vapply(pk_o, function(k) isTRUE(mp[[k]] %in% names(sdat)) && !identical(mp[[k]], K$col), TRUE)]
  if (!length(pk_o) || !nrow(m0$doses)) stop("the PK/PD route needs the PK model with its doses and its concentrations mapped (Data tab): it starts from the average PK", call. = FALSE)
  m0$obs <- m0$obs[m0$obs$name %in% pk_o, , drop = FALSE]; mp <- mp[!names(mp) %in% setdiff(A$m$obs$name, pk_o)]
  ind <- identical(K$kind, "indirect"); inh <- identical(K$dir, "inhibit")
  pdm <- if (ind) { if (identical(K$where, "loss")) (if (inh) "2" else "4") else (if (inh) "1" else "3") } else "emax"
  drv <- K$drv %||% ""; if (!nzchar(drv)) drv <- m0$cmts$conc[nzchar(m0$cmts$conc)][1]
  ecomp <- !ind && isTRUE(K$ecomp); shape <- K$shape %||% "emax"
  up <- if (ind) pdm %in% c("2", "3") else !inh                          # does the drug raise the response?
  sfx <- ""
  addpd <- function(m, sig) { r <- NULL
    for (s in c(sfx, "PD", "PD2")) { r <- mb_add_pd(m, if (ind) "indirect" else "direct", pdm, drv, inhib = inh, sigmoid = sig, start = "ss", sfx = s, ecomp = ecomp)
      if (!is.character(r)) { sfx <<- s; break } }
    if (is.character(r)) stop(r, call. = FALSE); r }
  m <- addpd(m0, identical(shape, "sig")); ob <- utils::tail(m$obs$name, 1); mp[ob] <- K$col
  P <- function(x) paste0(x, sfx)
  lab_pd <- function(sig) sprintf("%s%s%s", if (ind) c("1" = "indirect response I (inhibition of the production Kin)", "2" = "indirect response II (inhibition of the loss Kout)",
                                                          "3" = "indirect response III (stimulation of the production Kin)", "4" = "indirect response IV (stimulation of the loss Kout)")[[pdm]]
                                           else sprintf("direct %s", if (inh) "inhibitory Imax" else "Emax"),
                                  if (sig) " with Hill coefficient" else "", if (ecomp) ", effect compartment" else "")
  sd_y <- stats::sd(y, na.rm = TRUE); m$obs$sd[m$obs$name == ob] <- signif(max(0.1 * stats::median(abs(y[is.finite(y)])), 0.05 * sd_y, 1e-6), 3)
  cat(sprintf("PD response %s (column %s, %d values) driven by %s of the PK model: %s.\n", ob, K$col, sum(is.finite(y)), drv, lab_pd(identical(shape, "sig"))))
  mstr <- paste0(names(mp), "=", unlist(mp))
  st <- intersect(K$strata %||% character(0), names(sdat)); scol <- NULL; fdat <- sdat
  if (length(st) == 1L) scol <- st else if (length(st) > 1L) {
    fdat$STRATUM__ <- do.call(paste, c(lapply(st, function(s) paste0(s, "=", fdat[[s]])), sep = ", ")); scol <- "STRATUM__" }
  # baseline from the data: per subject, the first PD value at or before its first dose (else its first PD value)
  id <- as.character(sdat[[A$idcol]]); tt <- num(sdat[[A$tcol]])
  dcols <- unique(unlist(mp[intersect(m0$doses$cmt, names(mp))])); dcols <- dcols[dcols %in% names(sdat)]
  amt <- if (length(dcols)) Reduce(`+`, lapply(dcols, function(k) { a <- num(sdat[[k]]); ifelse(is.finite(a) & a > 0, a, 0) })) else rep(0, nrow(sdat))
  tfd <- tapply(tt[amt > 0], id[amt > 0], min)
  b_i <- vapply(split(which(is.finite(y)), id[is.finite(y)]), function(w) { w <- w[order(tt[w])]; t1 <- tfd[id[w[1]]]
    pre <- if (length(t1) && is.finite(t1)) w[tt[w] <= t1] else integer(0); c(y[if (length(pre)) pre[length(pre)] else w[1]], length(pre) > 0) }, c(0, 0))
  # PD values recorded at the very time of a dose: the model sees them AFTER that dose (an IV bolus already gives C > 0), so
  # a pre-dose baseline written at the dose time looks fully drug-affected and pulls Emax / Imax down - say so
  ivc <- intersect(m0$doses$cmt[!(m0$doses$inf %in% c(TRUE, "TRUE")) & !nzchar(m0$doses$dur %||% rep("", nrow(m0$doses)))],m0$cmts$name[m0$cmts$kind == "volume"]); ivc <- unique(unlist(mp[intersect(ivc, names(mp))]))
  aiv <- if (length(ivc)) Reduce(`+`, lapply(intersect(ivc, names(sdat)), function(k) { a <- num(sdat[[k]]); ifelse(is.finite(a) & a > 0, a, 0) }), 0) else 0
  key_d <- unique(paste(id[aiv > 0], tt[aiv > 0])); at_dose <- if (length(ivc)) sum(is.finite(y) & paste(id, tt) %in% key_d) else 0L
  if (at_dose) cat(sprintf(paste0("WARNING: %d PD value(s) at the same time as a dose. NLME (and this route) evaluates them AFTER the dose. If they are pre-dose\n",
                                  "  baselines, give them a time just before the dose (e.g. dose at 0.5, baseline at 0), else the model sees the full drug effect there.\n"), at_dose))
  base <- signif(stats::median(b_i[1, ], na.rm = TRUE), 4); npre <- sum(b_i[2, ])
  cat(sprintf("Baseline (%s): the first observed PD value of each subject, median over %d subjects = %s%s.\n", P(if (ind) "R0" else "E0"), ncol(b_i), base,
              if (npre == ncol(b_i)) " (all measured at or before the first dose)" else if (npre) sprintf(" (%d subjects with a value before the first dose)", npre)
              else " - NO value before the first dose: this first value already carries some drug effect; the search below corrects it"))
  # ---- 2. the average PK
  status("2. the average PK (quick NCA, then the typical curve of each stratum, fixed)")
  m <- mg_auto_pk_start(m, fdat, mp, pk_o, scol %||% character(0))
  ck <- mg_check(m)$errors; if (length(ck)) { status("STOPPED: ", ck[1]); stop(ck[1], call. = FALSE) }
  f <- fm_fast_sim(mg_pml(m), mstr, fdat, max_groups = 40L, strat = scol)
  par <- list(); LT <- NULL
  r <- tryCatch(f$pk_fit(par, resp = pk_o), error = function(e) { cat("   PK pre-fit failed:", conditionMessage(e), "- the PK values of the model are kept\n"); NULL })
  if (!is.null(r)) { par[names(r$par)] <- as.list(r$par)
    cat(sprintf("Average PK (typical curve per stratum, log scale): %s\n", paste(sprintf("%s = %s", sub("^tv", "", names(r$par)), signif(r$par, 4)), collapse = ", ")))
    LT <- rbind(LT, data.frame(Step = "average PK (PK pre-fit)", Parameter = names(r$par), Start = signif(unlist(r$start), 4), Searched = NA, Estimate = signif(r$par, 4))) }
  # ---- 3. PD starting values from the data and the average PK
  status("3. PD initial estimates, then the PD fitted with the PK fixed")
  cu <- f$curve(par); obs <- attr(cu, "obs")
  cpk <- cu[cu$resp == pk_o[1] & is.finite(cu$p), , drop = FALSE]; opd <- obs[obs$resp == ob & is.finite(obs$y), , drop = FALSE]
  tpd <- if (nrow(opd)) max(opd$t) else Inf
  cc <- cpk$p[cpk$p > 0 & cpk$t <= tpd]; c50 <- if (length(cc)) signif(stats::median(cc), 3) else 1
  # the stratum x time means of the PD (times binned when > 40 per stratum): the extreme mean = the maximum effect seen
  cells <- do.call(rbind, lapply(split(opd, opd$dose), function(z) { tu <- unique(z$t)
    tb <- if (length(tu) > 40L) { br <- unique(stats::quantile(z$t, seq(0, 1, length.out = 21))); cut(z$t, br, include.lowest = TRUE) } else factor(z$t)
    data.frame(dose = z$dose[1], t = as.numeric(tapply(z$t, tb, mean)), y = as.numeric(tapply(z$y, tb, mean)), stringsAsFactors = FALSE) }))
  cells <- cells[is.finite(cells$y), , drop = FALSE]
  k <- if (up) which.max(cells$y) else which.min(cells$y); ext <- cells$y[k]; tex <- cells$t[k]
  cs <- cpk[cpk$dose == cells$dose[k], , drop = FALSE]; tcm <- if (nrow(cs)) cs$t[which.max(cs$p)] else 0
  dts <- diff(sort(unique(opd$t))); dt0 <- if (length(dts)) min(dts[dts > 0]) else 1
  delay <- max(tex - tcm, dt0); k_del <- signif(log(2) / delay, 3)
  clamp <- function(x, a, b) min(max(x, a), b)
  # direct effect (no delay): EC50 / IC50 = the concentration of the average PK where the mean effect is half the maximum one,
  # from every stratum x time mean between 20 and 80 % of the maximum effect (C x (1 - f) / f, geometric mean); else the median
  c50how <- "median concentration of the average PK"
  if (!ind && !ecomp) {
    cells$c <- NA_real_
    for (g in unique(cells$dose)) { cg <- cpk[cpk$dose == g, , drop = FALSE]; w <- cells$dose == g
      if (nrow(cg) > 1L) cells$c[w] <- stats::approx(cg$t, cg$p, xout = cells$t[w], rule = 2, ties = mean)$y }
    fe <- if (up) (cells$y - base) / (ext - base) else (base - cells$y) / (base - ext)
    okc <- is.finite(fe) & fe >= 0.2 & fe <= 0.8 & is.finite(cells$c) & cells$c > 0
    if (sum(okc) >= 2L) { c50 <- signif(exp(mean(log(cells$c[okc] * (1 - fe[okc]) / fe[okc]))), 3)
      c50how <- sprintf("concentration of the average PK at half the maximum effect, %d means", sum(okc)) } }
  bz <- if (abs(base) > 1e-12) base else sd_y
  if (!ind) { mx <- if (inh) clamp((base - ext) / bz, 0.05, 0.95) else max(ext - base, 0.1 * sd_y) }
  else mx <- switch(pdm, "1" = clamp(1 - ext / bz, 0.05, 0.95), "2" = clamp(1 - bz / ext, 0.05, 0.95), "3" = max(ext / bz - 1, 0.1), "4" = max(bz / ext - 1, 0.1))
  mx <- signif(mx, 3)
  st_v <- c(stats::setNames(base, P(if (ind) "R0" else "E0")), stats::setNames(c50, P(if (inh) "IC50" else "EC50")),
            if (inh) stats::setNames(signif(log(mx / (1 - mx)), 3), P("logitImax")) else stats::setNames(mx, P("Emax")),
            if (ind) stats::setNames(k_del, P("Kout")), if (ecomp) stats::setNames(k_del, P("ke0")))
  cat(sprintf("Maximum effect seen: mean %s = %s at time %s (stratum %s); peak of the average PK at time %s -> delay %s.\n",
              ob, signif(ext, 4), signif(tex, 4), cells$dose[k], signif(tcm, 4), signif(delay, 3)))
  cat("PD starting values:\n", paste(sprintf("   %-10s = %-10s %s", names(st_v), st_v,
      c(sprintf("(first observed %s)", ob), sprintf("(%s)", c50how),if (inh) sprintf("(Imax = %s: the maximum effect relative to the baseline)", mx) else "(the maximum effect seen)",
        if (ind) "(ln 2 / delay peak concentration -> peak effect)", if (ecomp) "(ln 2 / delay)")), collapse = "\n"), "\n", sep = "")
  for (n in names(st_v)) m <- mg_set_par(m, n, value = st_v[[n]])
  fr <- f$pd_free_of(ob); fmap <- stats::setNames(fr, sub("^tv", "", fr))
  for (n in intersect(names(st_v), names(fmap))) par[[fmap[[n]]]] <- st_v[[n]]
  pdir <- file.path(rd, "PD_FIT"); dir.create(pdir, showWarnings = FALSE)
  plot_fit <- function(par, r, file) { cu <- tryCatch(f$curve(par), error = function(e) NULL)
    if (is.null(cu) || !requireNamespace("ggplot2", quietly = TRUE)) return(invisible(NULL))
    o2 <- attr(cu, "obs"); o2 <- o2[o2$resp %in% c(pk_o, ob) & is.finite(o2$y), , drop = FALSE]; cu <- cu[cu$resp %in% c(pk_o, ob), , drop = FALSE]
    so <- unique(cu$dose); nv <- suppressWarnings(as.numeric(sub("^.*?(-?[0-9.]+)[^0-9]*$", "\\1", so))); if (all(is.finite(nv))) so <- so[order(nv)]
    cu$dose <- factor(cu$dose, so); o2$dose <- factor(o2$dose, so)
    p <- ggplot2::ggplot() + ggplot2::geom_point(data = o2, ggplot2::aes(t, y), colour = "grey45", alpha = 0.5, size = 1) +
      ggplot2::geom_line(data = cu, ggplot2::aes(t, p), colour = "#d5573a", linewidth = 0.9) + ggplot2::facet_grid(resp ~ dose, scales = "free_y") +
      ggplot2::theme_bw(base_size = 10) +
      ggplot2::labs(title = "Average PK (fixed) and the PD with the searched values: data (grey) and the typical curve of each stratum (red)",
                    subtitle = sprintf("PD: r2 of the stratum x time means %s -> %s: %s", signif(r$r2_start, 3), signif(r$r2, 3),
                                       if (isTRUE(r$good)) "good region found" else "NO good region found"), x = "Time", y = "")
    nd <- length(so); suppressMessages(ggplot2::ggsave(file, p, width = min(18, 4 + 3 * nd), height = 2.5 + 2.4 * (length(pk_o) + 1), dpi = 120)); print(p) }
  rpd <- function(par) f$pd_fit(par, ob, search = TRUE)
  r <- rpd(par)
  show_r <- function(r) cat(sprintf("PD fit with the PK fixed (%d observations): r2 of the stratum x time means %s (start) -> %s (search + local fit, %d evaluations): %s\n",
                                    r$n, signif(r$r2_start, 3), signif(r$r2, 3), r$evals, if (isTRUE(r$good)) "GOOD REGION FOUND" else "NO GOOD REGION FOUND (r2 < 0.6)"))
  show_r(r)
  # ---- the user helps when the search found no good region
  ask_help <- isTRUE(A$ask_help); helped <- 0L
  ask_vals <- function(nms, cur) { v <- cur
    for (n in nms) v[[n]] <- ask_number(sprintf("  %s (now %s)", sub("^tv", "", n), signif(cur[[n]], 4)), signif(cur[[n]], 4))
    v }
  while (!isTRUE(r$good) && ask_help && helped < 3L) {
    plot_fit(utils::modifyList(par, as.list(r$par)), r, file.path(pdir, "pd_fit.png"))
    hr("THE AUTOMATIC SEARCH NEEDS YOUR HELP (see the plot: the red curve should follow the PD data)")
    old_a <- options(pkwf.auto = FALSE)
    ch <- tryCatch(ask_choice("No good region found for the PD part. What do you want to do?",
                              c("Give other initial values for the PD parameters", "Continue with the best values found", "Stop the route"), "Give other initial values for the PD parameters"),
                   error = function(e) "Continue with the best values found")
    if (ch == "Stop the route") { options(old_a); status("STOPPED by the user (PD initial values)"); return(invisible(NULL)) }
    if (ch != "Give other initial values for the PD parameters") { options(old_a); break }
    cur <- utils::modifyList(par, as.list(r$par)); nv <- tryCatch(ask_vals(names(r$par), cur), error = function(e) NULL); options(old_a)
    if (is.null(nv)) break
    helped <- helped + 1L; par2 <- par; par2[names(r$par)] <- nv[names(r$par)]
    r2 <- rpd(par2); show_r(r2); if (!is.finite(r$r2) || (is.finite(r2$r2) && r2$r2 > r$r2)) r <- r2 }
  if (!isTRUE(r$good)) cat("NO GOOD REGION FOUND: play yourself with the initial estimates (Model builder > Initial estimates, move the sliders until the curve follows the\n",
                           "PD data). The route goes on from the best values found; check the fit and the VPC.\n", sep = "")
  par[names(r$par)] <- as.list(r$par)
  LT <- rbind(LT, data.frame(Step = "PD search (PK fixed)", Parameter = names(r$par), Start = signif(r$start, 4), Searched = signif(r$searched, 4), Estimate = signif(r$par, 4)))
  print(LT, row.names = FALSE)
  utils::write.csv(LT, file.path(pdir, "pd_fit_estimates.csv"), row.names = FALSE)
  writeLines(c(sprintf("r2_start = %s", signif(r$r2_start, 4)), sprintf("r2_final = %s", signif(r$r2, 4)), sprintf("good = %s", isTRUE(r$good)), sprintf("user_help = %d", helped)),
             file.path(pdir, "pd_fit_quality.txt"))
  plot_fit(par, r, file.path(pdir, "pd_fit.png"))
  for (k in names(par)) { pn <- sub("^tv", "", k); if (pn %in% mg_params(m)$name) m <- mg_set_par(m, pn, value = signif(par[[k]], 4)) }
  # ---- 4. PK and PD together in NLME
  fitm <- function(m, tag, lab) { mg_auto_seq_on(A, m, pk_o, mstr, A$data_file, rd)      # sequential: stage 1 = the PK alone (once)
    l <- mg_pml(m); l[1] <- sub("^\\s*[A-Za-z_][A-Za-z0-9_]*\\s*\\(", "test(", l[1])
    r <- tryCatch(fm2_fit(list(mdir = rd), paste0("auto_", tag), l, mstr, paste("Automatic PK/PD route:", lab), A$data_file, A$estargs, A$host, list(), list()),
                  error = function(e) { cat("   fit error:", conditionMessage(e), "\n"); NULL })
    if (!is.null(r)) { r$model <- m; r$fit_dir <- normalizePath(r$fit_dir, winslash = "/") }; r }
  bad <- function(f) is.null(f) || !is.finite(f$ofv %||% NA) || (is.finite(f$ret %||% NA) && !f$ret %in% 1:4)
  LOG <- list(); step <- 0L
  addlog <- function(lab, ref, test, t, dec, f) { step <<- step + 1L
    LOG[[length(LOG) + 1L]] <<- data.frame(Step = step, Model = lab, `Compared with` = ref, Test = test, NPar = if (is.null(f)) NA else f$npar,
      `-2LL` = if (is.null(f)) NA else round(f$ofv, 3), dOFV = if (is.null(t)) NA else round(-t$d, 3), df = if (is.null(t)) NA else t$df, p = if (is.null(t)) NA else signif(t$p, 4),
      RetCode = if (is.null(f)) NA else f$ret, Decision = dec, Fit = if (is.null(f)) "FAILED" else basename(f$fit_dir), check.names = FALSE) }
  lrt <- function(s, b) { d <- s$ofv - b$ofv; df <- b$npar - s$npar; list(d = d, df = df, p = if (df > 0) (if (d > 0) stats::pchisq(d, df, lower.tail = FALSE) else 1) else NA_real_) }
  sig <- identical(shape, "sig"); lab0 <- paste("PK +", lab_pd(sig))
  status("4. PK and PD estimated together (NLME), from the average PK and the PD search")
  full <- fitm(m, "pkpd", lab0); tries <- 1L
  if (bad(full)) {      # second try: random effects only on the PK and the baseline
    cat("The fit had a problem", if (!is.null(full)) sprintf("(RetCode %s, -2LL %s)", full$ret, signif(full$ofv, 6)) else "", "- second try: random effects only on the PK and the PD baseline.\n")
    addlog(lab0, "", "initial values from the average PK and the PD search", NULL, "FIT PROBLEM: second try", full)
    pv <- mg_params(m); dro <- setdiff(pv$name[pv$eta & pv$name %in% sub("^tv", "", fr)], P(c("E0", "R0")))
    m1 <- m; for (n in dro) m1 <- mg_set_par(m1, n, eta = FALSE)
    if (length(dro)) { full <- fitm(m1, "pkpd_try2", paste(lab0, "(fewer random effects)")); tries <- 2L; if (!is.null(full)) m <- m1 } }
  while (bad(full) && isTRUE(A$ask_help) && tries < 5L) {
    hr("THE NLME FIT NEEDS YOUR HELP")
    old_a <- options(pkwf.auto = FALSE)
    ch <- tryCatch(ask_choice(sprintf("The PK/PD fit failed or did not converge%s. What do you want to do?", if (!is.null(full)) sprintf(" (RetCode %s)", full$ret) else ""),
                              c("Give other initial values for the PD parameters", "Keep this fit as it is", "Stop the route"), "Give other initial values for the PD parameters"),
                   error = function(e) "Keep this fit as it is")
    if (ch == "Stop the route") { options(old_a); status("STOPPED by the user (NLME fit)"); return(invisible(NULL)) }
    if (ch != "Give other initial values for the PD parameters") { options(old_a); break }
    pv <- mg_params(m); pn <- intersect(pv$name, sub("^tv", "", fr))
    cur <- stats::setNames(as.list(num(pv$value[match(pn, pv$name)])), pn)
    nv <- tryCatch(ask_vals(pn, cur), error = function(e) NULL); options(old_a); if (is.null(nv)) break
    for (n in pn) m <- mg_set_par(m, n, value = nv[[n]])
    tries <- tries + 1L; f2 <- fitm(m, sprintf("pkpd_user%d", tries), paste(lab0, "(initial values from the user)")); if (!is.null(f2)) full <- f2 }
  if (is.null(full)) { status("STOPPED: the PK/PD fit failed (see the log)"); return(invisible(NULL)) }
  if (bad(full)) cat("WARNING: the final PK/PD fit still has a problem (RetCode", full$ret, ") - check the estimates and the plots.\n")
  addlog(lab0, "", sprintf("initial values from the average PK and the PD search (%s)", if (isTRUE(r$good)) "good region" else "no good region found"), NULL, "starting model", full)
  best <- list(lab = lab0, fit = full, sig = sig)
  cat(sprintf("-2LL = %s\n", round(full$ofv, 3)))
  # Hill coefficient: needed? (LRT, 1 degree of freedom)
  if (identical(shape, "test")) {
    lab <- paste("PK +", lab_pd(TRUE)); status("4. ", lab)
    m2 <- mg_carry(addpd(m0, TRUE), best$fit$est)
    pvm <- mg_params(m); for (n in intersect(pvm$name[!pvm$eta], mg_params(m2)$name)) m2 <- mg_set_par(m2, n, eta = FALSE)
    m2$obs$sd[m2$obs$name == ob] <- m$obs$sd[m$obs$name == ob]
    # a steeper curve moves Emax and EC50 too: the PD searched again (Gam free) with the PK fixed at the fitted values
    fh <- tryCatch(fm_fast_sim(mg_pml(m2), mstr, fdat, max_groups = 40L, strat = scol), error = function(e) NULL)
    rh <- if (!is.null(fh)) tryCatch(fh$pd_fit(list(), ob, search = TRUE), error = function(e) { cat("   PD search of the Hill model failed:", conditionMessage(e), "\n"); NULL })
    if (!is.null(rh)) { cat(sprintf("PD search of the Hill model (PK fixed at the fitted values): r2 %s -> %s; %s\n", signif(rh$r2_start, 3), signif(rh$r2, 3),
                                    paste(sprintf("%s = %s", sub("^tv", "", names(rh$par)), signif(rh$par, 4)), collapse = ", ")))
      for (k in names(rh$par)) { pn <- sub("^tv", "", k); if (pn %in% mg_params(m2)$name) m2 <- mg_set_par(m2, pn, value = signif(rh$par[[k]], 4)) }
      LT <- rbind(LT, data.frame(Step = "PD search, Hill model (PK fixed)", Parameter = names(rh$par), Start = signif(rh$start, 4), Searched = signif(rh$searched, 4), Estimate = signif(rh$par, 4)))
      utils::write.csv(LT, file.path(pdir, "pd_fit_estimates.csv"), row.names = FALSE)
      for (k in names(rh$par)) par[[k]] <- rh$par[[k]] }
    f2 <- fitm(m2, "pkpd_hill", lab)
    if (!is.null(f2) && !bad(f2)) { t <- lrt(best$fit, f2); keep <- isTRUE(t$p < a_str)
      addlog(lab, best$lab, "LRT, bigger model (Hill coefficient Gam added)", t,if (keep) "ACCEPTED: the Hill coefficient is needed" else "REJECTED: no Hill coefficient", f2)
      cat(sprintf("-> Hill coefficient %s (p = %s)\n", if (keep) "kept" else "not needed", signif(t$p, 3)))
      if (keep) best <- list(lab = lab, fit = f2, sig = TRUE) }
    else addlog(lab, best$lab, "", NULL, "FIT FAILED", f2) }
  lad <- do.call(rbind, LOG); utils::write.csv(lad, file.path(rd, "auto_structural_models.csv"), row.names = FALSE)
  fin <- best$fit; cat(sprintf("\nFINAL PK/PD MODEL: %s, -2LL %s\n", best$lab, round(fin$ofv, 3)))
  th <- tryCatch(utils::read.csv(file.path(fin$fit_dir, "theta.csv"), check.names = FALSE), error = function(e) NULL)
  if (!is.null(th)) { cmp <- data.frame(Parameter = th$Parameter, `Average PK + PD search (start)` = vapply(th$Parameter, function(p) { v <- par[[p]] %||% par[[paste0("tv", p)]]; if (is.null(v)) NA_real_ else signif(as.numeric(v), 4) }, 0),
                                       `NLME estimate` = signif(num(th$Estimate), 4), check.names = FALSE)
    print(cmp, row.names = FALSE); utils::write.csv(cmp, file.path(rd, "auto_pd_search_vs_nlme.csv"), row.names = FALSE) }
  # ---- 5. VPC of the PK and the PD
  status("5. VPC")
  G <- list(vpc = TRUE, vpc_by = st, nrep = 200L)
  if (isTRUE(A$ask_final)) {
    scols <- Filter(function(n) { x <- sdat[[n]]; ok <- !is.na(x); any(ok) && length(unique(x[ok])) %in% 2:12 &&
      all(tapply(as.character(x[ok]), sdat[[A$idcol]][ok], function(v) length(unique(v))) == 1) }, setdiff(names(sdat), c(A$idcol, A$tcol, K$col, unlist(mp))))
    hr("MODEL FOUND - choose the VPC")
    cat("Columns that can stratify (one value per subject, 2 - 12 values):", if (length(scols)) paste(scols, collapse = ", ") else "none", "\n")
    old_a <- options(pkwf.auto = FALSE)
    G <- tryCatch({ v <- ask_choice("VPC of the PK and the PD (observed percentiles vs simulated):", c("VPC", "No VPC"), "VPC")
      vb <- if (v == "VPC") ask_names("  Stratify the VPC by (comma-separated, blank = none)", paste(st, collapse = ", "), allowed = scols) else character(0)
      nr <- if (v == "VPC") as.integer(ask_number("  VPC replicates", 200, integer = TRUE, min = 20, max = 2000)) else 200L
      list(vpc = v == "VPC", vpc_by = vb, nrep = nr) }, error = function(e) { cat("   (question not answered - the defaults are used)\n"); G })
    options(old_a) }
  fdir <- file.path(rd, "FINAL_MODEL"); dir.create(fdir, showWarnings = FALSE)
  fin$par_file <- tryCatch(fm_param_table(fin$fit_dir, fdir), error = function(e) NULL)
  if (isTRUE(G$vpc)) fin$vpc_dir <- tryCatch(fm_vpc(fin, sdat, A$idcol, A$tcol, G$vpc_by, A$host, "Linear", label = paste(best$lab, "(automatic PK/PD route)"), nrep = G$nrep),
                                             error = function(e) { cat("VPC error:", conditionMessage(e), "\n"); NULL })
  try(fm_finalize(fdir, fin))
  for (x in c(fin$mmdl, fin$mdl, A$data_file, file.path(pdir, c("pd_fit.png", "pd_fit_estimates.csv", "pd_fit_quality.txt")),
              file.path(rd, c("auto_pd_search_vs_nlme.csv", "auto_structural_models.csv"))))
    if (!is.null(x) && file.exists(x)) file.copy(x, fdir, overwrite = TRUE)
  REF <- list(); for (i in seq_len(nrow(lad))) { a <- lad$Fit[i]; b <- lad$Fit[match(lad[["Compared with"]][i], lad$Model)]
    if (!is.na(b) && a != "FAILED" && b != "FAILED") REF[[normalizePath(file.path(rd, a), winslash = "/")]] <- normalizePath(file.path(rd, b), winslash = "/") }
  RES <- list(ladder = lad, screen = NULL, base = fin$fit_dir, base_label = best$lab, final = fin$fit_dir, kept = character(0), strata = G$vpc_by,
              ref = REF, final_dir = normalizePath(fdir, winslash = "/"), scm_dir = NULL, t = Sys.time(), what = "pkpd", pd_good = isTRUE(r$good), pd_r2 = r$r2, user_help = helped)
  saveRDS(RES, file.path(rd, "auto_result.rds"))
  status("6. report (Word + HTML)")
  rep <- tryCatch(mg_auto_report(A, RES), error = function(e) { cat("REPORT ERROR:", conditionMessage(e), "\n"); NULL })
  if (!is.null(rep)) { RES$report <- rep; saveRDS(RES, file.path(rd, "auto_result.rds")) }
  try(writeLines(c(sprintf("AUTOMATIC PK/PD RUN %s - finished %s", basename(rd), format(Sys.time(), "%Y-%m-%d %H:%M")), "",
    "ALL the results of this run are in this folder:", paste0("  ", normalizePath(rd, winslash = "\\")), "",
    "REPORT (Word + HTML):", if (!is.null(rep)) paste0("  ", normalizePath(c(rep$docx, rep$html), winslash = "\\")) else "  (not made: see the log in tab 3)", "",
    "FINAL MODEL:", paste0("  ", normalizePath(fdir, winslash = "\\"), "   (", best$lab, ")"), "",
    sprintf("  PD_FIT\\pd_fit.png                 steps 2-3: the average PK (fixed) and the PD with the searched values (%s)", if (isTRUE(r$good)) "good region found" else "NO good region found"),
    "  PD_FIT\\pd_fit_estimates.csv       steps 2-3: start, searched and fitted values",
    "  auto_structural_models.csv        step 4: the PK/PD models fitted (and the Hill test)",
    "  auto_pd_search_vs_nlme.csv        the initial values next to the NLME estimates",
    "  fitmodel_auto_*                   every fit;  VPC_*: the VPC of the PK and the PD"), file.path(rd, "READ_ME_RESULTS.txt")), silent = TRUE)
  status(if (!is.null(rep)) paste("DONE - report:", rep$docx) else "DONE (no report: see the log)")
  hr("AUTOMATIC PK/PD ROUTE - DONE"); cat("FINAL folder:", fdir, "\n")
  invisible(RES)
}
#<<< QC piece G12
#>>> QC piece G14: lines 4041-4073 of model_graph.R
# <- end of the route of my list

# ---- SEQUENTIAL PK/PD (IPP): the PK parameters fixed per subject at the post hoc values of an earlier PK fit,
# the PK observations dropped, the PD parameters estimated. Returns the PD model (m$ipp = the parameters read from
# the dataset as covariates), the per-subject values (ind: id + one column per parameter), or an error text.
mg_seq_prepare <- function(m, fit_dir) {
  ph_f <- file.path(fit_dir, "posthoc.csv"); if (!file.exists(ph_f)) return("This PK fit has no posthoc.csv (individual parameters).")
  ph <- tryCatch(utils::read.csv(ph_f, check.names = FALSE), error = function(e) NULL); if (is.null(ph) || !nrow(ph)) return("Cannot read posthoc.csv of the PK fit.")
  if ("TableSource" %in% names(ph)) ph <- ph[ph$TableSource %in% c("Main", ""), , drop = FALSE]
  idp <- setdiff(names(ph), "Scenario")[1]
  mf <- file.path(fit_dir, c("fitted_model.mmdl", "test.mdl")); mf <- mf[file.exists(mf)]
  txt <- if (length(mf)) readLines(mf[1], warn = FALSE) else character(0)
  nm1 <- function(l, kw) unique(sub(sprintf("^\\s*%s\\(\\s*([A-Za-z_][A-Za-z0-9_]*).*$", kw), "\\1", grep(sprintf("^\\s*%s\\(", kw), l, value = TRUE)))
  pk_obs <- intersect(nm1(txt, "observe"), m$obs$name)
  if (!length(pk_obs)) return("None of the responses of this model was fitted in that PK fit: choose the PK fit of this PK model.")
  if (length(pk_obs) == nrow(m$obs)) return(paste0("That fit already has ALL the responses of this model (", paste(pk_obs, collapse = ", "),
    "): choose the fit of the PK model ALONE - or, if this model has no PD part yet, add it first (PD tab or Library)."))
  ipp <- intersect(intersect(nm1(txt, "stparm"), names(ph)), mg_params(m)$name)
  if (!length(ipp)) return("No PK parameter of this model is in that PK fit.")
  vary <- ipp[vapply(ipp, function(p) any(tapply(ph[[p]], ph[[idp]], function(v) length(unique(signif(v, 8))) > 1)), TRUE)]
  ind <- ph[!duplicated(ph[[idp]]), c(idp, ipp), drop = FALSE]; names(ind)[1] <- ".id"
  m$obs <- m$obs[!m$obs$name %in% pk_obs, , drop = FALSE]; m$ipp <- ipp
  m$covrel <- (m$covrel %||% mg_empty()$covrel); m$covrel <- m$covrel[!m$covrel$par %in% ipp, , drop = FALSE]
  list(m = m, ipp = ipp, pk_obs = pk_obs, ind = ind, vary = vary)
}
# the dataset of a sequential run: the per-subject PK parameters added as columns (named like the parameters);
# subjects of the dataset without a PK post hoc value are dropped (returned in $dropped)
mg_seq_data <- function(d, idcol, S) {
  k <- match(as.character(d[[idcol]]), as.character(S$ind$.id))
  for (p in S$ipp) d[[p]] <- S$ind[[p]][k]
  miss <- unique(d[[idcol]][is.na(k)]); if (length(miss)) d <- d[!is.na(k), , drop = FALSE]
  list(d = d, dropped = miss)
}
#<<< QC piece G14
