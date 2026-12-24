###############################################################################################
#  QC STEP 38 - Model builder: automatic route, count data
#
#  Does:      Rates by group, approximate continuous model, count models, VPC.
#  Input:     Dataset with a count response
#  Output:    Fit folders, tables, VPC
#  Check:     The rates of one group; the choice between count models
#
#  Source:    06_shiny_app/model_graph.R (copied word for word; do not edit here)
#
#  Functions: mg_auto_cnt_run
###############################################################################################

#>>> QC piece G09: lines 2993-3215 of model_graph.R

# ---- AUTOMATIC COUNT ROUTE (the method of the count-data deck: the RATE approximation):
#   1. EMPIRICAL RATES: per subject, rate = count / time since its previous count observation (or its first dose), placed at
#      the MIDPOINT of that interval; per stratum x time (bins when the times differ): pooled rate (sum of counts + 0.5) / (sum of
#      the intervals) - an approximate continuous response
#   2. CONTINUOUS MODEL OF THE RATE: log rate = log(h0 * time factor(t) * drug factor(X)), weighted least squares (weight = the
#      number of counts of the point); X = the exposure at the midpoint (PK pre-fitted first: the typical curve of the stratum),
#      a data column, or none
#   3. COUNT MODELS in NLME from those values: Poisson, and - when the data suggest it - negative binomial (variance > mean)
#      and zero-inflated (more zeros than the Poisson); nested models compared by the likelihood ratio test, others by AIC;
#      then the time factor tested (k = 0, LRT)
#   4. count VPC (mean count and fraction of zeros) by stratum, then the report
mg_auto_cnt_run <- function(A) {
  on.exit(options(pkwf.seq_ipp = NULL, pkwf.seq_tried = NULL), add = TRUE)   # sequential fit: state of this route only
  rd <- A$rd; C <- A$cnt; a_str <- A$a_str %||% 0.05
  status <- function(...) { x <- paste0(...); writeLines(c(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), x), file.path(rd, "auto_status.txt")); hr(paste("AUTOMATIC COUNT ROUTE -", x)) }
  num <- function(v) suppressWarnings(as.numeric(as.character(v)))
  sdat <- utils::read.csv(A$data_file, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA", "."))
  status("1. empirical rates")
  m0 <- A$m; o <- C$name; mp <- A$map
  pk_o <- m0$obs$name[!m0$obs$err %in% c("cat", "count", "tte", "markov")]
  pk_o <- pk_o[pk_o %in% names(mp) & vapply(pk_o, function(k) isTRUE(mp[[k]] %in% names(sdat)), TRUE)]
  m0$obs <- m0$obs[m0$obs$name %in% pk_o, , drop = FALSE]
  mp <- mp[!names(mp) %in% setdiff(A$m$obs$name, pk_o)]
  drug <- if (identical(C$drv_kind, "none")) "none" else C$drug
  if (identical(C$drv_kind, "column")) { cv <- m0$covs %||% mg_empty()$covs
    if (!C$drv %in% cv$name) m0$covs <- rbind(cv, mg_df(name = C$drv, type = "cont", center = "", levels = "", ref = "")); mp[C$drv] <- C$drv }
  drv <- if (drug == "none") "" else C$drv
  mp[o] <- C$col; mstr <- paste0(names(mp), "=", unlist(mp))
  # strata: the columns chosen (several pasted into one); with the PK model as driver and no stratum: the first dose amount
  id <- as.character(sdat[[A$idcol]]); tt <- num(sdat[[A$tcol]]); y <- num(sdat[[C$col]])
  dcols <- unique(unlist(mp[intersect(m0$doses$cmt, names(mp))])); dcols <- dcols[dcols %in% names(sdat)]
  am <- if (length(dcols)) Reduce(`+`, lapply(dcols, function(k) { a <- num(sdat[[k]]); ifelse(is.finite(a) & a > 0, a, 0) })) else rep(0, nrow(sdat))
  st <- intersect(C$strata %||% character(0), names(sdat)); fdat <- sdat; scol <- NULL
  if (length(st) == 1L) scol <- st else if (length(st) > 1L) {
    fdat$STRATUM__ <- do.call(paste, c(lapply(st, function(s) paste0(s, "=", fdat[[s]])), sep = ", ")); scol <- "STRATUM__" }
  if (is.null(scol) && identical(C$drv_kind, "model") && any(am > 0)) {
    fd <- tapply(seq_along(id), id, function(w) { a <- am[w][am[w] > 0]; if (length(a)) a[1] else 0 })
    fdat$FIRSTDOSE__ <- unname(fd[id]); scol <- "FIRSTDOSE__"; cat("No stratum chosen: one stratum per first dose amount (the exposure needs a dosing pattern).\n") }
  skey <- if (is.null(scol)) rep("All", nrow(fdat)) else paste(scol, as.character(fdat[[scol]]))     # = the stratum labels of the fast curve
  # the rates: interval since the previous count observation of the subject (the first one: since its first dose, else time 0)
  R <- do.call(rbind, lapply(split(seq_along(id), id), function(w) { w <- w[order(tt[w])]; ob <- w[is.finite(y[w]) & is.finite(tt[w])]; if (!length(ob)) return(NULL)
    d1 <- w[am[w] > 0]; t0 <- if (length(d1)) min(tt[d1]) else 0
    tp <- c(t0, tt[ob][-length(ob)]); dt <- tt[ob] - tp; ok <- dt > 0
    if (!any(ok)) return(NULL)
    data.frame(id = id[ob][ok], key = skey[ob][ok], t = tt[ob][ok], tmid = ((tt[ob] + tp) / 2)[ok], trel = ((tt[ob] + tp) / 2 - t0)[ok], dt = dt[ok], y = y[ob][ok],
               X = if (identical(C$drv_kind, "column")) num(sdat[[C$drv]][ob][ok]) else NA_real_, stringsAsFactors = FALSE) }))
  if (is.null(R) || !nrow(R)) stop("no count observation with a positive interval", call. = FALSE)
  R$bin <- R$tmid
  for (k in unique(R$key)) { w <- which(R$key == k); u <- unique(R$tmid[w]); if (length(u) <= 25L) next
    br <- unique(stats::quantile(R$tmid[w], seq(0, 1, length.out = 26L), names = FALSE)); b <- findInterval(R$tmid[w], br, rightmost.closed = TRUE, all.inside = TRUE)
    R$bin[w] <- stats::ave(R$tmid[w], b, FUN = stats::median) }
  B <- do.call(rbind, lapply(split(R, list(R$key, R$bin), drop = TRUE), function(z) data.frame(key = z$key[1], t = z$bin[1], trel = stats::median(z$trel), n = nrow(z),
         sy = sum(z$y), sdt = sum(z$dt), rate = (sum(z$y) + 0.5) / sum(z$dt), mcount = mean(z$y), vcount = if (nrow(z) > 1) stats::var(z$y) else NA_real_,
         X = mean(z$X), zeros = mean(z$y == 0), stringsAsFactors = FALSE)))
  B <- B[order(B$key, B$t), , drop = FALSE]
  cat(sprintf("%d counts of %d subjects -> %d stratum x time points (%s; rate = (sum of counts + 0.5) / sum of the intervals, at the interval midpoints).\n",
              nrow(R), length(unique(R$id)), nrow(B), if (is.null(scol)) "all subjects together" else paste("by", if (scol %in% c("STRATUM__", "FIRSTDOSE__")) if (scol == "FIRSTDOSE__") "first dose" else paste(st, collapse = " + ") else scol)))
  # dispersion and zeros (counts of the same stratum x time: similar intervals)
  Bv <- B[B$n > 2 & B$mcount > 0, , drop = FALSE]
  phi <- if (nrow(Bv)) sum((Bv$n - 1) * Bv$vcount) / sum((Bv$n - 1) * Bv$mcount) else 1
  z_obs <- mean(R$y == 0); z_pois <- sum(B$n * exp(-B$mcount)) / sum(B$n)
  cat(sprintf("Dispersion: variance / mean of the counts = %.2f (Poisson: 1; the differences between subjects add to it). Zeros: %.1f %% observed, %.1f %% expected from a Poisson.\n",
              phi, 100 * z_obs, 100 * z_pois))
  # ---- exposure at the midpoints
  m0 <- mg_auto_pk_start(m0, fdat, mp, pk_o, scol %||% character(0))   # the average PK: quick NCA starting values, then the PK pre-fit
  ex_mid <- NULL; m_base <- mg_add_count(m0, o, if (nzchar(drv)) drv else "0", dist = "pois", drug = drug, time = C$time)
  if (!nrow(m_base$cmts)) m_base <- mg_add_cmt(m_base, "Tclock", "amount", init = "0") |> mg_add_flow("", "Tclock", "expr", expr = "1")
  par_pk <- list()
  if (identical(C$drv_kind, "model")) {
    f <- fm_fast_sim(mg_pml(m_base), mstr, fdat, max_groups = 40L, strat = scol)
    if (length(f$pk_obs)) { r <- tryCatch(f$pk_fit(list()), error = function(e) { cat("   PK pre-fit failed:", conditionMessage(e), "\n"); NULL })
      if (!is.null(r)) { par_pk[names(r$par)] <- as.list(r$par)
        cat(sprintf("PK pre-fit (typical curve per stratum, log scale): %s\n", paste(sprintf("%s = %s", names(r$par), signif(r$par, 4)), collapse = ", "))) } }
    cu <- f$curve(par_pk); po <- if (length(pk_o)) pk_o[1] else NA
    if (is.na(po)) stop("the PK model as driver needs the PK observations mapped (Data tab)", call. = FALSE)
    cu <- cu[cu$resp == po, , drop = FALSE]
    B$X <- vapply(seq_len(nrow(B)), function(i) { z <- cu[cu$dose == B$key[i], , drop = FALSE]; if (nrow(z) < 2) return(NA_real_)
      stats::approx(z$t, z$p, B$trel[i], rule = 2)$y }, 0)
    ex_mid <- cu
    if (any(!is.finite(B$X))) cat("   (no exposure curve for:", paste(unique(B$key[!is.finite(B$X)]), collapse = ", "), "- X = 0 there: placebo)\n")
    B$X[!is.finite(B$X)] <- 0 }
  if (drug == "none") B$X <- 0
  # ---- 2. the continuous model of the rate
  status("2. approximate continuous model: fit of the empirical rates")
  N <- mg_cnt_names(m_base, o); xm <- stats::median(B$X[B$X > 0]); if (!is.finite(xm)) xm <- 1
  pn <- c("h0", switch(drug, emax = c("Emax", "EC50"), emax0 = "EC50", imax = c("Imax", "IC50"), lin = "Slope", character(0)),
          switch(C$time, exp = "k", plac = c("Pmax", "kpl"), character(0)))
  h00 <- stats::median(B$rate); tmx <- max(B$t)
  st0 <- c(h0 = if (drug == "emax0") 2 * h00 else h00, Emax = 1, EC50 = xm, Imax = 0.5, IC50 = xm, Slope = 0, k = 0, Pmax = 0.5, kpl = 3 / max(tmx, 1e-6))[pn]
  tr <- function(p, v) switch(p, Imax = stats::qlogis(v), Slope = v, k = v, log(v))
  itr <- function(p, u) switch(p, Imax = stats::plogis(u), Slope = u, k = u, exp(u))
  pred <- function(P, X, t) { h <- P[["h0"]]
    h <- h * switch(drug, emax = 1 + P[["Emax"]] * X / (X + P[["EC50"]]), emax0 = X / (X + P[["EC50"]]), imax = 1 - P[["Imax"]] * X / (X + P[["IC50"]]),
                    lin = 1 + P[["Slope"]] * X, 1)
    h * switch(C$time, exp = exp(-P[["k"]] * t), plac = 1 + P[["Pmax"]] * (1 - exp(-P[["kpl"]] * t)), 1) }
  # the fit of the pooled rates: Poisson deviance of the pooled counts, expected count = rate x the summed intervals (a point
  # with more counting time weighs more; points with no event - e.g. after the drug is gone - are fitted too, which the log
  # of a rate cannot do)
  obj <- function(u) { P <- stats::setNames(Map(itr, pn, u), pn); p <- pred(P, B$X, B$t); if (any(!is.finite(p) | p < 0)) return(1e10)
    mu <- pmax(p * B$sdt, 1e-12); 2 * sum(ifelse(B$sy > 0, B$sy * log(B$sy / mu), 0) - (B$sy - mu)) }
  u0 <- unname(mapply(tr, pn, st0)); s0 <- obj(u0)
  # small pull (0.01 per point per squared log unit) toward the start: what the rates cannot determine (e.g. Emax and EC50
  # when the exposure stays below EC50: only their ratio) stays near its start instead of drifting to 1e6
  lam <- 0.01 * nrow(B); objr <- function(u) obj(u) + lam * sum((u - u0)^2)
  rr <- stats::optim(u0, objr, method = "BFGS", control = list(maxit = 500))
  for (k in 1:4) { r2 <- stats::optim(rr$par, objr, method = "Nelder-Mead", control = list(maxit = 2000)); if (rr$value - r2$value < 1e-6) break; rr <- r2 }
  rr$value <- obj(rr$par)
  est <- stats::setNames(mapply(itr, pn, rr$par), pn)
  LT <- data.frame(Parameter = c(N[pn] |> unlist() |> unname()), Start = signif(st0, 4), Estimate = signif(est, 4))
  cat(sprintf("Poisson deviance of the pooled counts (rate x interval): %s -> %s (%d points)\n", signif(s0, 4), signif(rr$value, 4), nrow(B))); print(LT, row.names = FALSE)
  ldir <- file.path(rd, "RATE_FIT"); dir.create(ldir, showWarnings = FALSE)
  utils::write.csv(LT, file.path(ldir, "rate_fit_estimates.csv"), row.names = FALSE); utils::write.csv(B, file.path(ldir, "empirical_rates.csv"), row.names = FALSE)
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    G <- do.call(rbind, lapply(unique(B$key), function(k) { z <- B[B$key == k, , drop = FALSE]; tg <- seq(0, max(z$t), length.out = 200)
      X <- if (identical(C$drv_kind, "model")) { cz <- ex_mid[ex_mid$dose == k, , drop = FALSE]; if (nrow(cz) > 1) stats::approx(cz$t, cz$p, tg - (z$t[1] - z$trel[1]), rule = 2)$y else 0 * tg } else rep(mean(z$X), length(tg))
      data.frame(key = k, t = tg, rate = pred(as.list(est), X, tg)) }))
    so <- unique(B$key); nv <- suppressWarnings(as.numeric(sub("^.*?(-?[0-9.]+)[^0-9]*$", "\\1", so))); if (all(is.finite(nv))) so <- so[order(nv)]
    B$key <- factor(B$key, so); G$key <- factor(G$key, so)
    p <- ggplot2::ggplot() + ggplot2::geom_point(data = B, ggplot2::aes(t, rate, size = n), alpha = 0.6) + ggplot2::geom_line(data = G, ggplot2::aes(t, rate), colour = "blue", linewidth = 0.8) +
      ggplot2::facet_wrap(~key) + ggplot2::theme_bw(base_size = 10) + ggplot2::scale_size_area(max_size = 3, name = "counts") +
      ggplot2::labs(title = "Approximate continuous model: empirical rates (points, at the interval midpoints) and the fitted hazard (line)", x = "Time", y = "events per unit of time")
    suppressMessages(ggplot2::ggsave(file.path(ldir, "rate_fit.png"), p, width = min(16, 4 + 3.5 * min(4, length(so))), height = 3 + 2.6 * ceiling(length(so) / 4), dpi = 120)); print(p)
    B$key <- as.character(B$key) }
  # ---- 3. the count models in NLME
  setall <- function(m) { for (k in names(par_pk)) { pn2 <- sub("^tv", "", k); if (pn2 %in% mg_params(m)$name) m <- mg_set_par(m, pn2, value = signif(par_pk[[k]], 4)) }
    for (k in pn) m <- mg_set_par(m, N[[k]], value = signif(est[[k]], 4))
    if (!isTRUE(C$eta)) m <- mg_set_par(m, N$h0, eta = FALSE) else m <- mg_set_par(m, N$h0, eta = TRUE, omega = 0.2); m }
  meth <- if (isTRUE(C$eta)) "Laplacian" else "Naive-Pooled"; ea <- sub("method=[^ ]+", paste0("method=", meth), A$estargs)
  mu <- stats::weighted.mean(B$mcount, B$n)
  beta0 <- log(max((phi - 1) / max(mu, 1e-3), 0.05)); zx <- max(z_obs - z_pois, 0.02); lz0 <- stats::qlogis(min(zx / max(1 - z_pois, 0.05), 0.5))
  mkm <- function(dist, time = C$time, from = NULL) { m <- mg_add_count(m0, o, if (nzchar(drv)) drv else "0", dist = dist, drug = drug, time = time)
    if (!nrow(m$cmts)) m <- mg_add_cmt(m, "Tclock", "amount", init = "0") |> mg_add_flow("", "Tclock", "expr", expr = "1")
    m <- setall(m)
    if (dist %in% c("nb", "zinb")) m <- mg_set_par(m, N$beta, value = signif(beta0, 3))
    if (dist %in% c("zip", "zinb")) m <- mg_set_par(m, N$logitZ, value = signif(lz0, 3))
    if (!is.null(from)) m <- mg_carry(m, from$est)          # from = an earlier fit: its estimates
    m }
  fitm <- function(m, tag, lab) { mg_auto_seq_on(A, m, pk_o, mstr, A$data_file, rd)      # sequential: stage 1 = the PK alone (once)
    l <- mg_pml(m); l[1] <- sub("^\\s*[A-Za-z_][A-Za-z0-9_]*\\s*\\(", "test(", l[1])
    r <- tryCatch(fm2_fit(list(mdir = rd), paste0("auto_", tag), l, mstr, paste("Automatic count route:", lab), A$data_file, ea, A$host, list(), list()),
                  error = function(e) { cat("   fit error:", conditionMessage(e), "\n"); NULL })
    if (!is.null(r)) { r$model <- m; r$fit_dir <- normalizePath(r$fit_dir, winslash = "/") }; r }
  DL <- c(pois = "Poisson", nb = "negative binomial", zip = "zero-inflated Poisson", zinb = "zero-inflated negative binomial")
  want <- if (identical(C$dist, "auto")) c("pois", if (phi > 1.2) "nb", if (z_obs - z_pois > 0.03) "zip", if (phi > 1.2 && z_obs - z_pois > 0.03) "zinb") else unique(c("pois", C$dist))
  if (identical(C$dist, "auto")) cat(sprintf("Distributions to compare: %s (negative binomial when variance / mean > 1.2; zero-inflated when the observed zeros exceed the Poisson ones by > 3 %%).\n",
                                             paste(DL[want], collapse = ", ")))
  nest <- list(pois = character(0), nb = "pois", zip = "pois", zinb = c("pois", "nb", "zip"))
  LOG <- list(); fits <- list(); best <- NULL; step <- 0L
  addlog <- function(lab, ref, test, t, dec, f) { step <<- step + 1L
    LOG[[length(LOG) + 1L]] <<- data.frame(Step = step, Model = lab, `Compared with` = ref, Test = test, NPar = if (is.null(f)) NA else f$npar,
      `-2LL` = if (is.null(f)) NA else round(f$ofv, 3), dOFV = if (is.null(t)) NA else round(-t$d, 3), df = if (is.null(t)) NA else t$df, p = if (is.null(t)) NA else signif(t$p, 4),
      RetCode = if (is.null(f)) NA else f$ret, Decision = dec, Fit = if (is.null(f)) "FAILED" else basename(f$fit_dir), check.names = FALSE) }
  lrt <- function(s, b) { d <- s$ofv - b$ofv; df <- b$npar - s$npar; list(d = d, df = df, p = if (df > 0) (if (d > 0) stats::pchisq(d, df, lower.tail = FALSE) else 1) else NA_real_) }
  tlab <- function(time) if (time == "none") "" else paste0(", time factor ", names(MG_CNT_TIME)[match(time, MG_CNT_TIME)])
  for (dz in want) { lab <- paste0(DL[[dz]], tlab(C$time))
    status(sprintf("3. count model: %s (%s)", lab, meth))
    f <- fitm(mkm(dz, from = if (dz != "pois") fits$pois else NULL), dz, lab)
    if (is.null(f)) { addlog(lab, if (is.null(best)) "" else best$lab, "", NULL, "FIT FAILED", NULL); next }
    cand <- list(lab = lab, dist = dz, fit = f); fits[[dz]] <- f
    if (is.null(best)) { addlog(lab, "", "first model (initial values from the rate fit)", NULL, "starting model", f); best <- cand; next }
    if (best$dist %in% nest[[dz]]) { t <- lrt(best$fit, f); ok <- isTRUE(t$p < a_str); how <- "LRT" }
    else { t <- NULL; ok <- isTRUE(f$aic < best$fit$aic); how <- "not nested: AIC" }
    addlog(lab, best$lab, how, t, if (ok) "ACCEPTED" else "REJECTED", f)
    cat(sprintf("-> %s vs %s: %s\n", lab, best$lab, if (ok) "ACCEPTED" else "REJECTED")); if (ok) best <- cand }
  if (is.null(best)) { status("STOPPED: every count fit failed (see the log)"); return(invisible(NULL)) }
  # the time factor: is it needed? (k = 0 / Pmax = 0: LRT)
  if (C$time %in% c("exp", "plac") && isTRUE(C$time_test)) {
    lab <- paste0(DL[[best$dist]], " without the time factor")
    status(sprintf("3. count model: %s", lab))
    f <- fitm(mkm(best$dist, time = "none", from = best$fit), paste0(best$dist, "_notime"), lab)
    if (!is.null(f)) { t <- lrt(f, best$fit); keep <- isTRUE(t$p < a_str)
      addlog(lab, best$lab, "LRT, simpler model (time factor removed)", t, if (keep) "REJECTED: the time factor is needed" else "ACCEPTED: no time effect", f)
      cat(sprintf("-> time factor %s (p = %s)\n", if (keep) "kept" else "removed", signif(t$p, 3)))
      if (!keep) best <- list(lab = lab, dist = best$dist, fit = f) } }
  lad <- do.call(rbind, LOG); utils::write.csv(lad, file.path(rd, "auto_structural_models.csv"), row.names = FALSE)
  fin <- best$fit; cat(sprintf("\nFINAL COUNT MODEL: %s, -2LL %s\n", best$lab, round(fin$ofv, 3)))
  th <- tryCatch(utils::read.csv(file.path(fin$fit_dir, "theta.csv"), check.names = FALSE), error = function(e) NULL)
  if (!is.null(th)) { cmp <- data.frame(Parameter = th$Parameter, `Rate fit (start)` = vapply(sub("^tv", "", th$Parameter), function(p) { k <- match(p, unlist(N[pn])); if (is.na(k)) NA_real_ else signif(est[[k]], 4) }, 0),
                                       `Count model` = signif(num(th$Estimate), 4), check.names = FALSE)
    print(cmp, row.names = FALSE); utils::write.csv(cmp, file.path(rd, "auto_rate_vs_count.csv"), row.names = FALSE) }
  # ---- 4. VPC
  status("4. count VPC")
  G <- list(vpc = TRUE, vpc_by = st, nrep = 200L)
  if (isTRUE(A$ask_final)) {
    scols <- Filter(function(n) { x <- sdat[[n]]; ok <- !is.na(x); any(ok) && length(unique(x[ok])) %in% 2:12 &&
      all(tapply(as.character(x[ok]), sdat[[A$idcol]][ok], function(v) length(unique(v))) == 1) }, setdiff(names(sdat), c(A$idcol, A$tcol, C$col)))
    hr("MODEL FOUND - choose the VPC")
    cat("Columns that can stratify (one value per subject, 2 - 12 values):", if (length(scols)) paste(scols, collapse = ", ") else "none", "\n")
    old_a <- options(pkwf.auto = FALSE)
    G <- tryCatch({ v <- ask_choice("Count VPC (mean count and fraction of zeros, observed vs simulated):", c("VPC", "No VPC"), "VPC")
      vb <- if (v == "VPC") ask_names("  Stratify the VPC by (comma-separated, blank = none)", paste(st, collapse = ", "), allowed = scols) else character(0)
      nr <- if (v == "VPC") as.integer(ask_number("  VPC replicates", 200, integer = TRUE, min = 20, max = 2000)) else 200L
      list(vpc = v == "VPC", vpc_by = vb, nrep = nr) }, error = function(e) { cat("   (question not answered - the defaults are used)\n"); G })
    options(old_a) }
  fdir <- file.path(rd, "FINAL_MODEL"); dir.create(fdir, showWarnings = FALSE)
  fin$par_file <- tryCatch(fm_param_table(fin$fit_dir, fdir), error = function(e) NULL)
  if (isTRUE(G$vpc)) fin$vpc_dir <- tryCatch(fm_vpc(fin, sdat, A$idcol, A$tcol, G$vpc_by, A$host, "Linear", label = "count model (automatic route)", nrep = G$nrep),
                                             error = function(e) { cat("VPC error:", conditionMessage(e), "\n"); NULL })
  try(fm_finalize(fdir, fin))
  for (x in c(fin$mmdl, fin$mdl, A$data_file, file.path(ldir, c("rate_fit.png", "rate_fit_estimates.csv", "empirical_rates.csv")), file.path(rd, c("auto_rate_vs_count.csv", "auto_structural_models.csv"))))
    if (!is.null(x) && file.exists(x)) file.copy(x, fdir, overwrite = TRUE)
  REF <- list(); for (i in seq_len(nrow(lad))) { a <- lad$Fit[i]; b <- lad$Fit[match(lad[["Compared with"]][i], lad$Model)]
    if (!is.na(b) && a != "FAILED" && b != "FAILED") REF[[normalizePath(file.path(rd, a), winslash = "/")]] <- normalizePath(file.path(rd, b), winslash = "/") }
  RES <- list(ladder = lad, screen = NULL, base = fin$fit_dir, base_label = best$lab, final = fin$fit_dir, kept = character(0), strata = G$vpc_by,
              ref = REF, final_dir = normalizePath(fdir, winslash = "/"), scm_dir = NULL, t = Sys.time(), what = "count")
  saveRDS(RES, file.path(rd, "auto_result.rds"))
  status("5. report (Word + HTML)")
  rep <- tryCatch(mg_auto_report(A, RES), error = function(e) { cat("REPORT ERROR:", conditionMessage(e), "\n"); NULL })
  if (!is.null(rep)) { RES$report <- rep; saveRDS(RES, file.path(rd, "auto_result.rds")) }
  try(writeLines(c(sprintf("AUTOMATIC COUNT RUN %s - finished %s", basename(rd), format(Sys.time(), "%Y-%m-%d %H:%M")), "",
    "ALL the results of this run are in this folder:", paste0("  ", normalizePath(rd, winslash = "\\")), "",
    "REPORT (Word + HTML):", if (!is.null(rep)) paste0("  ", normalizePath(c(rep$docx, rep$html), winslash = "\\")) else "  (not made: see the log in tab 3)", "",
    "FINAL MODEL:", paste0("  ", normalizePath(fdir, winslash = "\\"), "   (", best$lab, ")"), "",
    "  RATE_FIT\\empirical_rates.csv      step 1: rates per stratum x time (midpoints), dispersion and zeros",
    "  RATE_FIT\\rate_fit.png / .csv      step 2: the fitted continuous model of the rate",
    "  auto_structural_models.csv        step 3: the count models compared (LRT / AIC)",
    "  auto_rate_vs_count.csv            the initial values (rate fit) next to the estimates of the count model",
    "  fitmodel_auto_*                   every fit;  VPC_*: the count VPC"), file.path(rd, "READ_ME_RESULTS.txt")), silent = TRUE)
  status(if (!is.null(rep)) paste("DONE - report:", rep$docx) else "DONE (no report: see the log)")
  hr("AUTOMATIC COUNT ROUTE - DONE"); cat("FINAL folder:", fdir, "\n")
  invisible(RES)
}
#<<< QC piece G09
