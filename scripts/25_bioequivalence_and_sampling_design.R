###############################################################################################
#  QC STEP 25 - Bioequivalence and optimal sampling times
#
#  Does:      Bioequivalence test and trial simulation, choice of sampling times.
#  Input:     Dataset or design
#  Output:    Tables and plots
#  Check:     The 90 % confidence interval of examples 73 and 74
#
#  Source:    08_be_design/pk_design_engine.R (copied word for word; do not edit here)
#
#  Functions: pkd_struct_pars, pkd_is_oral, pkd_regimen, pkd_regimen_text, pkd_unit,
#             pkd_conc_mat, pkd_conc, pkd_thalf, pkd_nca_mat, pkd_tost_contrast,
#             pkd_tost_parallel, pkd_draw_eta, pkd_ind_pars, pkd_add_error, pkd_be_sim,
#             pkd_power_cv, pkd_power_se, pkd_cmax_ratio, pkd_mb_power, pkd_be_test,
#             pkd_occ_deriv, pkd_fim_params, pkd_fim_subject, pkd_fim, pkd_sub_occ,
#             pkd_rse, pkd_logdet, pkd_crit, pkd_optimize, pkd_design_fim, pkd_deff,
#             pkd_window_eff, pkd_grid, pkd_parse_times, pkd_mbbe, pkd_read_fit,
#             pkd_guess_map, pkd_example_spec, pkd_example_be, pkd_example_dopt
###############################################################################################

#>>> QC whole file
# =============================================================================
# pk_design_engine.R - PK model + simulation + bioequivalence + optimal design, in pure R (no extra package)
# Used by the app: tab 9 "Bioequivalence" and tab 10 "Optimal sampling" (06_shiny_app/be_design_tabs.R).
# Examples 73 and 74 (testing_shiny); their expected results: 08_be_design/make_expected_73_74.R.
# Also usable alone in RStudio: source() this file, then see the examples at the end (pkd_example_*).
#
#   pkd_conc_mat()   concentrations, analytic 1- or 2-compartment model, oral (first-order absorption, lag time) or IV
#                    (bolus / infusion), any regimen (superposition), one row per subject (parameters can differ)
#   pkd_nca_mat()    NCA of many profiles at once: Cmax, Tmax, AUC(0-tlast) linear-up / log-down, AUC(0-inf)
#   pkd_be_sim()     clinical trial simulation of a bioequivalence study (2x2 crossover, 4-period replicate, parallel)
#                    from the population model -> NCA -> TOST (90 % CI inside 80-125 %) -> power vs number of subjects
#   pkd_be_test()    the BE test of REAL data (NCA + ANOVA + 90 % CI), crossover, replicate or parallel
#   pkd_fim()        population Fisher information matrix (FO approximation, block diagonal, like PFIM / PopED):
#                    expected standard errors of a design WITHOUT simulating; used for
#                      - model-based BE power (SE of the formulation effect for a sparse design)
#                      - D-optimal sampling (pkd_optimize)
#   pkd_optimize()   D / Ds / robust (ED) optimal sampling times on a time grid with constraints (samples per patient,
#                    minimum time between 2 samples, allowed windows, fixed times, LLOQ, several sampling groups)
#
# Parameters (natural scale, named): CL, V, KA, Q, V2, TLAG (oral), F (bioavailability, 1 = reference).
# Every random effect is exponential (log-normal). Residual error: additive SD 'add' and proportional SD 'prop'.
# =============================================================================

PKD_MODELS <- c("1 compartment, oral (CL, V, KA)" = "1cmt_oral",
                "2 compartments, oral (CL, V, Q, V2, KA)" = "2cmt_oral",
                "1 compartment, IV (CL, V)" = "1cmt_iv",
                "2 compartments, IV (CL, V, Q, V2)" = "2cmt_iv")

pkd_struct_pars <- function(model, tlag = FALSE) {
  p <- c("CL", "V"); if (grepl("^2cmt", model)) p <- c(p, "Q", "V2")
  if (grepl("oral", model)) { p <- c(p, "KA"); if (isTRUE(tlag)) p <- c(p, "TLAG") }
  p }
pkd_is_oral <- function(model) grepl("oral", model)

# ---- regimen: data frame time, amt, dur (0 = bolus or oral) ---------------------------------------------------
# n doses every ii hours from 'start'; ss = TRUE adds enough earlier doses to be at steady state at 'start'
pkd_regimen <- function(dose, ii = 24, n = 1, dur = 0, start = 0, ss = FALSE, t_half = NULL) {
  n <- max(1L, as.integer(n)); tt <- start + (seq_len(n) - 1) * ii
  if (isTRUE(ss) && n >= 1 && ii > 0) { th <- if (is.null(t_half) || !is.finite(t_half)) 10 * ii else t_half
    npre <- min(400L, ceiling(8 * th / ii)); tt <- c(start - rev(seq_len(npre)) * ii, tt) }
  data.frame(time = tt, amt = rep(dose, length.out = length(tt)), dur = dur) }
# a regimen typed as text: "0:100, 24:100, 48:100" (time:amount[:duration]); returns NULL if not readable
pkd_regimen_text <- function(txt) {
  it <- trimws(unlist(strsplit(txt %||% "", "[,;\n]+"))); it <- it[nzchar(it)]; if (!length(it)) return(NULL)
  m <- do.call(rbind, lapply(strsplit(it, ":"), function(z) { z <- suppressWarnings(as.numeric(z)); c(z[1], z[2], if (length(z) > 2) z[3] else 0) }))
  if (any(!is.finite(m[, 1:2]))) return(NULL)
  data.frame(time = m[, 1], amt = m[, 2], dur = ifelse(is.finite(m[, 3]), m[, 3], 0)) }
if (!exists("%||%", mode = "function")) `%||%` <- function(a, b) if (is.null(a)) b else a

# ---- unit response of the central compartment to a unit IV bolus: sum_i c_i exp(-lam_i t) -----------------------
# P: data frame / list of parameter vectors (one value per subject)
pkd_unit <- function(P, model) {
  CL <- P$CL; V <- P$V; k <- CL / V
  if (grepl("^1cmt", model)) return(list(c = matrix(1 / V, ncol = 1), lam = matrix(k, ncol = 1)))
  k12 <- P$Q / V; k21 <- P$Q / P$V2; s <- k + k12 + k21; disc <- sqrt(pmax(s^2 - 4 * k * k21, 0))
  a <- (s + disc) / 2; b <- (s - disc) / 2; b <- pmin(b, a * (1 - 1e-9))
  list(c = cbind((a - k21) / (V * (a - b)), (k21 - b) / (V * (a - b))), lam = cbind(a, b)) }

# concentrations: matrix n_subjects x length(t); P = data frame with CL, V (, Q, V2, KA, TLAG, F), one row per subject
pkd_conc_mat <- function(t, reg, P, model) {
  P <- as.list(P); ns <- length(P$CL); nt <- length(t)
  u <- pkd_unit(P, model); oral <- pkd_is_oral(model)
  Fb <- if (!is.null(P$F)) P$F else rep(1, ns); Fb <- rep(Fb, length.out = ns)
  tl <- if (oral && !is.null(P$TLAG)) rep(P$TLAG, length.out = ns) else rep(0, ns)
  out <- matrix(0, ns, nt)
  for (j in seq_len(nrow(reg))) {
    tau <- outer(-tl, t - reg$time[j], "+")              # ns x nt: time since the dose (after the lag)
    pos <- tau > 0; if (!any(pos)) next; tau[!pos] <- 0
    for (i in seq_len(ncol(u$c))) {
      ci <- u$c[, i]; li <- u$lam[, i]
      if (oral) { ka <- P$KA; d <- ka - li; d[abs(d) < 1e-8 * ka] <- 1e-8 * ka[abs(d) < 1e-8 * ka]
        out <- out + pos * (Fb * reg$amt[j] * ci * ka / d) * (exp(-li * tau) - exp(-ka * tau))
      } else if (reg$dur[j] > 0) { R <- reg$amt[j] / reg$dur[j]; tin <- pmin(tau, reg$dur[j])
        out <- out + pos * (R * ci / li) * (1 - exp(-li * tin)) * exp(-li * (tau - tin))
      } else out <- out + pos * (reg$amt[j] * ci) * exp(-li * tau)
    } }
  out }
pkd_conc <- function(t, reg, p, model) as.vector(pkd_conc_mat(t, reg, as.data.frame(as.list(p)), model))

# terminal half-life of typical values (for steady state and default sampling windows)
pkd_thalf <- function(p, model) { u <- pkd_unit(as.data.frame(as.list(p)), model); log(2) / min(u$lam) }

# ---- NCA of many profiles at once (rows = profiles, values <= lloq or NA = not quantifiable) --------------------
pkd_nca_mat <- function(t, C, lloq = 0, lambda = TRUE, c0 = TRUE) {
  if (c0 && t[1] > 0) { t <- c(0, t); C <- cbind(0, C) }       # extravascular: concentration 0 at the dose time
  C[!is.finite(C) | C <= lloq] <- 0; nt <- ncol(C); n <- nrow(C)
  cmax <- apply(C, 1, max); tmax <- t[max.col(C, ties.method = "first")]
  q <- C > 0; last <- ifelse(rowSums(q) > 0, max.col(q * matrix(seq_len(nt), n, nt, byrow = TRUE), ties.method = "last"), 0)
  c1 <- C[, -nt, drop = FALSE]; c2 <- C[, -1, drop = FALSE]; dt <- matrix(diff(t), n, nt - 1, byrow = TRUE)
  lin <- (c1 + c2) / 2 * dt
  logd <- ifelse(c2 < c1 & c2 > 0 & c1 > 0, (c1 - c2) / log(c1 / c2) * dt, lin)
  seg <- ifelse(c2 < c1, logd, lin); seg[col(seg) >= last] <- 0
  auct <- rowSums(seg)
  # lambda_z from the last 3 quantifiable points
  lz <- rep(NA_real_, n); clast <- rep(NA_real_, n)
  for (r in if (lambda) which(last >= 3) else integer(0)) { k <- (last[r] - 2):last[r]; y <- C[r, k]; if (all(y > 0)) {
      b <- -stats::cov(t[k], log(y)) / stats::var(t[k]); if (is.finite(b) && b > 0) { lz[r] <- b; clast[r] <- y[3] } } }
  aucinf <- auct + clast / lz
  cmax[cmax <= 0] <- NA; auct[auct <= 0] <- NA
  data.frame(Cmax = cmax, Tmax = tmax, AUClast = auct, AUCinf = aucinf, lambda_z = lz) }

# ---- the BE statistics ------------------------------------------------------------------------------------------
# intra-subject contrast (2x2 crossover TR/RT and 4-period replicate TRTR/RTRT): d = mean log T - mean log R of a
# subject; the period effects cancel in the average of the 2 sequences. Vectorised over trials (rows).
#   d: matrix trials x subjects, seq: 1/2 per subject (NA d = subject dropped)
pkd_tost_contrast <- function(d, seq, alpha = 0.05, lim = c(0.8, 1.25)) {
  s1 <- seq == 1; s2 <- seq == 2
  n1 <- rowSums(is.finite(d[, s1, drop = FALSE])); n2 <- rowSums(is.finite(d[, s2, drop = FALSE]))
  m1 <- rowMeans(d[, s1, drop = FALSE], na.rm = TRUE); m2 <- rowMeans(d[, s2, drop = FALSE], na.rm = TRUE)
  ss <- rowSums((d[, s1, drop = FALSE] - m1)^2, na.rm = TRUE) + rowSums((d[, s2, drop = FALSE] - m2)^2, na.rm = TRUE)
  df <- n1 + n2 - 2; s2p <- ss / pmax(df, 1)
  est <- (m1 + m2) / 2; se <- sqrt(s2p / 4 * (1 / n1 + 1 / n2)); tq <- stats::qt(1 - alpha, pmax(df, 1))
  lo <- est - tq * se; hi <- est + tq * se
  data.frame(gmr = exp(est), lo = exp(lo), hi = exp(hi), be = lo >= log(lim[1]) & hi <= log(lim[2]) & df > 0, df = df) }
# parallel groups: log values of the T group vs the R group (pooled variance t interval)
pkd_tost_parallel <- function(yT, yR, alpha = 0.05, lim = c(0.8, 1.25)) {
  nT <- rowSums(is.finite(yT)); nR <- rowSums(is.finite(yR)); mT <- rowMeans(yT, na.rm = TRUE); mR <- rowMeans(yR, na.rm = TRUE)
  ss <- rowSums((yT - mT)^2, na.rm = TRUE) + rowSums((yR - mR)^2, na.rm = TRUE); df <- nT + nR - 2
  se <- sqrt(ss / pmax(df, 1) * (1 / nT + 1 / nR)); est <- mT - mR; tq <- stats::qt(1 - alpha, pmax(df, 1))
  data.frame(gmr = exp(est), lo = exp(est - tq * se), hi = exp(est + tq * se),
             be = est - tq * se >= log(lim[1]) & est + tq * se <= log(lim[2]) & df > 0, df = df) }

# ---- individual parameters ------------------------------------------------------------------------------------
# spec: list(model, tlag, theta = c(CL=, V=, KA=, ...), omega = c(CL = variance, ...), iov = c(CL=, KA=, F=, ...),
#            ratio = c(F = T/R ratio, KA = T/R ratio, CL = ..., V = ...), add = SD, prop = SD)
pkd_draw_eta <- function(n, omega) { if (!length(omega)) return(NULL)
  m <- vapply(names(omega), function(k) stats::rnorm(n, 0, sqrt(max(omega[[k]], 0))), numeric(n)); matrix(m, n, dimnames = list(NULL, names(omega))) }
pkd_ind_pars <- function(spec, eta, kappa = NULL, form = "R", ratio = spec$ratio) {
  n <- if (is.null(eta)) 1 else nrow(eta); th <- spec$theta
  P <- lapply(pkd_struct_pars(spec$model, spec$tlag), function(k) rep(th[[k]], n)); names(P) <- pkd_struct_pars(spec$model, spec$tlag)
  P$F <- rep(1, n)
  for (k in intersect(colnames(eta), names(P))) P[[k]] <- P[[k]] * exp(eta[, k])
  if (!is.null(kappa)) for (k in intersect(colnames(kappa), names(P))) P[[k]] <- P[[k]] * exp(kappa[, k])
  if (form == "T") for (k in intersect(names(ratio), names(P))) P[[k]] <- P[[k]] * ratio[[k]]
  as.data.frame(P) }
pkd_add_error <- function(C, add = 0, prop = 0) {
  e <- C * (1 + matrix(stats::rnorm(length(C), 0, prop), nrow(C))) + matrix(stats::rnorm(length(C), 0, add), nrow(C)); e }

# ---- clinical trial simulation of a BE study -------------------------------------------------------------------
# design: "2x2" (TR/RT), "2x2x4" (TRTR/RTRT, full replicate), "parallel"; n_grid: numbers of subjects (total);
# times: sampling times after each dose (single dose per period, or the regimen 'reg' given per period);
# ratio_sd: SD of log(F ratio) between trials (uncertainty of the formulation effect -> "assurance")
pkd_be_sim <- function(spec, reg, times, design = "2x2", n_grid = c(12, 24, 36, 48), nsim = 500, alpha = 0.05,
                       lim = c(0.8, 1.25), lloq = 0, ratio_sd = 0, metrics = c("AUClast", "Cmax"), seed = 1, progress = NULL) {
  set.seed(seed); nmax <- max(n_grid); n_grid <- sort(unique(n_grid))
  per <- switch(design, "2x2" = list(c("T", "R"), c("R", "T")), "2x2x4" = list(c("T", "R", "T", "R"), c("R", "T", "R", "T")),
                parallel = list("T", "R"))
  sq <- rep(1:2, length.out = nmax)                      # alternate sequences: the first n subjects are balanced
  res <- list(); keep <- list(); ex <- NULL
  for (r in seq_len(nsim)) {
    if (!is.null(progress) && r %% 25 == 0) progress(r / nsim)
    rat <- spec$ratio; if (ratio_sd > 0 && !is.null(rat[["F"]])) rat[["F"]] <- rat[["F"]] * exp(stats::rnorm(1, 0, ratio_sd))
    eta <- pkd_draw_eta(nmax, spec$omega)
    np <- length(per[[1]]); L <- array(NA_real_, c(nmax, np, length(metrics)))
    for (k in seq_len(np)) {
      kap <- pkd_draw_eta(nmax, spec$iov)
      for (s in 1:2) { w <- which(sq == s); if (!length(w)) next
        P <- pkd_ind_pars(spec, eta[w, , drop = FALSE], if (!is.null(kap)) kap[w, , drop = FALSE], per[[s]][k], rat)
        C <- pkd_add_error(pkd_conc_mat(times, reg, P, spec$model), spec$add, spec$prop)
        nc <- pkd_nca_mat(times, C, lloq, lambda = "AUCinf" %in% metrics)
        for (m in seq_along(metrics)) L[w, k, m] <- log(nc[[metrics[m]]])
        if (r == 1 && k <= 2) ex <- rbind(ex, data.frame(ID = rep(w, each = length(times)), PERIOD = k, SEQ = s, FORM = per[[s]][k],
                                                         TIME = rep(times, length(w)), DV = as.vector(t(C)))) } }
    for (m in seq_along(metrics)) {
      if (design == "parallel") keep[[metrics[m]]] <- rbind(keep[[metrics[m]]], ifelse(sq == 1, L[, 1, m], NA), ifelse(sq == 2, L[, 1, m], NA))
      else { isT <- t(vapply(1:nmax, function(i) per[[sq[i]]] == "T", logical(np)))
        isT <- matrix(isT, nmax, np)
        d <- rowMeans(ifelse(isT, L[, , m], NA), na.rm = TRUE) - rowMeans(ifelse(!isT, L[, , m], NA), na.rm = TRUE)
        keep[[metrics[m]]] <- rbind(keep[[metrics[m]]], d) } } }
  # TOST for every number of subjects (the first n subjects of each simulated trial)
  out <- NULL; est <- NULL
  for (n in n_grid) { ok <- NULL
    for (m in metrics) { X <- keep[[m]]
      tt <- if (design == "parallel") { yT <- X[seq(1, nrow(X), 2), seq_len(n), drop = FALSE]; yR <- X[seq(2, nrow(X), 2), seq_len(n), drop = FALSE]
          pkd_tost_parallel(yT, yR, alpha, lim) } else pkd_tost_contrast(X[, seq_len(n), drop = FALSE], sq[seq_len(n)], alpha, lim)
      out <- rbind(out, data.frame(N = n, metric = m, power = mean(tt$be, na.rm = TRUE), gmr_median = stats::median(tt$gmr, na.rm = TRUE)))
      est <- rbind(est, data.frame(N = n, metric = m, trial = seq_len(nrow(tt)), tt))
      ok <- if (is.null(ok)) tt$be else ok & tt$be }
    out <- rbind(out, data.frame(N = n, metric = "all", power = mean(ok, na.rm = TRUE), gmr_median = NA)) }
  list(power = out, trials = est, example = ex, design = design, nsim = nsim, times = times) }

# analytic power of the classic TOST (2x2 crossover) from a within-subject CV and a true GMR (shifted t approximation,
# within 1 % of the exact Owen formula for usual sizes); parallel: cv = total CV
pkd_power_cv <- function(n, cv, gmr, alpha = 0.05, lim = c(0.8, 1.25), design = "2x2") {
  s2 <- log(cv^2 + 1); se <- if (design == "parallel") sqrt(s2 * 4 / n) else sqrt(s2 * 2 / n)
  if (design == "2x2x4") se <- sqrt(s2 / n); df <- pmax(n - 2, 1); tq <- stats::qt(1 - alpha, df); d <- log(gmr)
  pmax(0, stats::pt((log(lim[2]) - d) / se - tq, df) + stats::pt((d - log(lim[1])) / se - tq, df) - 1) }
# the same from a standard error of log(GMR) (model-based: SE from the Fisher information), normal approximation
pkd_power_se <- function(se, gmr, alpha = 0.05, lim = c(0.8, 1.25)) { z <- stats::qnorm(1 - alpha); d <- log(gmr)
  pmax(0, stats::pnorm((log(lim[2]) - d) / se - z) + stats::pnorm((d - log(lim[1])) / se - z) - 1) }

# ---- model-based BE power (Fisher information): the formulation effect is estimated by a population model fitted
# to ALL the concentrations of a (possibly sparse) crossover / parallel study. SE(log AUC ratio) = SE(bF); SE(log Cmax
# ratio) by the delta method on the typical profiles. Power of the TOST on these SEs (normal approximation).
pkd_cmax_ratio <- function(spec, reg, tmax = NULL) {
  tt <- seq(0, tmax %||% (max(reg$time) + 5 * pkd_thalf(spec$theta, spec$model)), length.out = 800)
  pR <- pkd_ind_pars(spec, NULL, NULL, "R"); pT <- pkd_ind_pars(spec, NULL, NULL, "T")
  max(pkd_conc_mat(tt, reg, pT, spec$model)) / max(pkd_conc_mat(tt, reg, pR, spec$model)) }
pkd_mb_power <- function(spec, reg, times, design = "2x2", n_grid = c(12, 24, 36, 48), alpha = 0.05, lim = c(0.8, 1.25)) {
  forms <- switch(design, "2x2" = list(c("T", "R"), c("R", "T")), "2x2x4" = list(c("T", "R", "T", "R"), c("R", "T", "R", "T")), parallel = list("T", "R"))
  occ <- list(R = pkd_occ_deriv(spec, reg, times, "R"), T = pkd_occ_deriv(spec, reg, times, "T"))
  M1 <- pkd_fim(spec, lapply(forms, function(s) list(n = 1 / length(forms), occs = lapply(s, function(f) occ[[f]]))), be = TRUE)
  if (is.null(M1)) return(NULL)
  fx <- pkd_fim_params(spec, TRUE)$fixed; C1 <- tryCatch(solve(M1[fx, fx]), error = function(e) NULL); if (is.null(C1)) return(NULL)
  # gradient of log(Cmax ratio) w.r.t. the fixed effects (log typical values, bF, bKA)
  g0 <- log(pkd_cmax_ratio(spec, reg)); h <- 1e-4
  gr <- vapply(fx, function(k) { s1 <- spec; s2 <- spec
    if (k %in% names(spec$theta)) { s1$theta[[k]] <- s1$theta[[k]] * exp(h); s2$theta[[k]] <- s2$theta[[k]] * exp(-h) }
    else { r <- sub("^b", "", k); s1$ratio[[r]] <- s1$ratio[[r]] * exp(h); s2$ratio[[r]] <- s2$ratio[[r]] * exp(-h) }
    (log(pkd_cmax_ratio(s1, reg)) - log(pkd_cmax_ratio(s2, reg))) / (2 * h) }, 0)
  se1 <- c(AUC = if ("bF" %in% fx) sqrt(C1["bF", "bF"]) else NA, Cmax = sqrt(drop(t(gr) %*% C1 %*% gr)))
  gmr <- c(AUC = unname(spec$ratio[["F"]] %||% 1), Cmax = exp(g0))
  out <- do.call(rbind, lapply(n_grid, function(n) { se <- se1 / sqrt(n); pw <- pkd_power_se(se, gmr, alpha, lim)
    data.frame(N = n, metric = c("AUC", "Cmax", "all"), SE_log_ratio = c(se, NA), true_ratio = c(gmr, NA),
               power = c(pw, max(0, pw[1] + pw[2] - 1))) }))     # 'all': lower bound (Bonferroni-like)
  list(power = out, se1 = se1, gmr = gmr, rse = pkd_rse(spec, M1 * max(n_grid))) }

# ---- BE test of real data: NCA per subject and period, then ANOVA (log scale) and the 90 % CI -------------------
# d: data frame with the columns named in cols (id, time, dv, form, period [, seq]); ref / test: the codes of form
pkd_be_test <- function(d, cols, ref, test, alpha = 0.05, lim = c(0.8, 1.25), lloq = 0, metrics = c("AUClast", "AUCinf", "Cmax")) {
  g <- function(k) d[[cols[[k]]]]
  per <- if (!is.null(cols$period) && nzchar(cols$period)) g("period") else stats::ave(seq_len(nrow(d)), g("id"), g("form"), FUN = function(z) 1)
  key <- paste(g("id"), per, g("form"), sep = "\r"); ks <- unique(key)
  nca <- do.call(rbind, lapply(ks, function(k) { w <- which(key == k); o <- order(g("time")[w]); w <- w[o]
    tt <- as.numeric(g("time")[w]); y <- as.numeric(g("dv")[w]); ok <- is.finite(tt) & !is.na(y); tt <- tt[ok]; y <- y[ok]
    if (length(tt) < 2) return(NULL)
    r <- pkd_nca_mat(tt, matrix(y, 1), lloq)
    data.frame(ID = g("id")[w[1]], PERIOD = per[w[1]], FORM = as.character(g("form")[w[1]]), r, check.names = FALSE) }))
  nca$FORM <- ifelse(nca$FORM == as.character(test), "T", ifelse(nca$FORM == as.character(ref), "R", NA)); nca <- nca[!is.na(nca$FORM), ]
  if (!is.null(cols$seq) && nzchar(cols$seq)) nca$SEQ <- d[[cols$seq]][match(nca$ID, d[[cols$id]])]
  else nca$SEQ <- stats::ave(seq_len(nrow(nca)), nca$ID, FUN = function(i) paste(nca$FORM[i][order(nca$PERIOD[i])], collapse = ""))
  crossover <- any(tapply(nca$FORM, nca$ID, function(z) length(unique(z)) > 1))
  tab <- NULL
  for (m in metrics) { x <- nca[is.finite(nca[[m]]) & nca[[m]] > 0, ]; if (nrow(x) < 4) next
    x$y <- log(x[[m]]); x$FORM <- factor(x$FORM, c("R", "T"))
    if (crossover) { x <- x[x$ID %in% names(which(tapply(x$FORM, x$ID, function(z) all(c("R", "T") %in% z)))), ]
      fit <- stats::lm(y ~ factor(SEQ) + factor(ID) + factor(PERIOD) + FORM, data = x) } else fit <- stats::lm(y ~ FORM, data = x)
    cf <- stats::coef(summary(fit)); if (!"FORMT" %in% rownames(cf)) next
    est <- cf["FORMT", 1]; se <- cf["FORMT", 2]; df <- fit$df.residual; tq <- stats::qt(1 - alpha, df); mse <- sum(fit$residuals^2) / df
    lo <- est - tq * se; hi <- est + tq * se
    tab <- rbind(tab, data.frame(metric = m, n_subjects = length(unique(x$ID)), GMR = exp(est), CI_low = exp(lo), CI_high = exp(hi),
                                 CV_percent = 100 * sqrt(exp(mse) - 1), cv_type = if (crossover) "within-subject" else "total",
                                 df = df, BE = lo >= log(lim[1]) & hi <= log(lim[2]))) }
  list(nca = nca, table = tab, crossover = crossover) }

# ---- population Fisher information matrix (FO, block diagonal) ---------------------------------------------------
# Per occasion: the typical prediction f and its derivatives G = d f / d log(parameter) on a time vector; computed
# once (on the candidate grid), then any design only picks rows -> fast optimisation.
pkd_occ_deriv <- function(spec, reg, times, form = "R", h = 1e-4) {
  p0 <- pkd_ind_pars(spec, NULL, NULL, form); f <- as.vector(pkd_conc_mat(times, reg, p0, spec$model))
  ks <- pkd_struct_pars(spec$model, spec$tlag)
  G <- vapply(ks, function(k) { pu <- p0; pd <- p0; pu[[k]] <- pu[[k]] * exp(h); pd[[k]] <- pd[[k]] * exp(-h)
    (as.vector(pkd_conc_mat(times, reg, pu, spec$model)) - as.vector(pkd_conc_mat(times, reg, pd, spec$model))) / (2 * h) }, numeric(length(times)))
  G <- matrix(G, length(times), dimnames = list(NULL, ks))
  if (pkd_is_oral(spec$model)) G <- cbind(G, F = f)            # d f / d log F = f
  list(f = f, G = G, form = form, times = times) }

# the parameters estimated with a design (names) and their kind
pkd_fim_params <- function(spec, be = FALSE) {
  fx <- pkd_struct_pars(spec$model, spec$tlag); if (be) fx <- c(fx, intersect(c("bF", "bKA"), paste0("b", names(spec$ratio))))
  okp <- c(pkd_struct_pars(spec$model, spec$tlag), if (pkd_is_oral(spec$model)) "F")
  om <- intersect(names(spec$omega)[spec$omega > 0], okp); iv <- intersect(names(spec$iov)[spec$iov > 0], okp)
  sg <- c(if (spec$add > 0) "sig_add", if (spec$prop > 0) "sig_prop")
  list(fixed = fx, omega = om, iov = iv, sigma = sg,
       all = c(fx, if (length(om)) paste0("om_", om), if (length(iv)) paste0("iov_", iv), sg)) }

# FIM of ONE subject: occs = list of pkd_occ_deriv results restricted to the subject's sampling times
pkd_fim_subject <- function(spec, occs, be = FALSE) {
  pr <- pkd_fim_params(spec, be)
  f <- unlist(lapply(occs, `[[`, "f")); n <- length(f); if (!n) return(NULL)
  G <- do.call(rbind, lapply(occs, `[[`, "G")); occ_id <- rep(seq_along(occs), vapply(occs, function(o) length(o$f), 1L))
  isT <- rep(vapply(occs, function(o) o$form == "T", TRUE), vapply(occs, function(o) length(o$f), 1L))
  J <- G[, setdiff(pr$fixed, c("bF", "bKA")), drop = FALSE]
  if ("bF" %in% pr$fixed) J <- cbind(J, bF = G[, "F"] * isT)
  if ("bKA" %in% pr$fixed) J <- cbind(J, bKA = G[, "KA"] * isT)
  dV <- list()
  for (k in pr$omega) dV[[paste0("om_", k)]] <- tcrossprod(G[, k])
  for (k in pr$iov) { M <- matrix(0, n, n); for (o in unique(occ_id)) { w <- occ_id == o; M[w, w] <- tcrossprod(G[w, k]) }; dV[[paste0("iov_", k)]] <- M }
  if (spec$add > 0) dV$sig_add <- diag(n)
  if (spec$prop > 0) dV$sig_prop <- diag(f^2, n)
  V <- diag(spec$add^2 + spec$prop^2 * f^2, n)
  for (k in pr$omega) V <- V + spec$omega[[k]] * dV[[paste0("om_", k)]]
  for (k in pr$iov) V <- V + spec$iov[[k]] * dV[[paste0("iov_", k)]]
  Vi <- tryCatch(solve(V), error = function(e) NULL); if (is.null(Vi)) return(NULL)
  Mf <- crossprod(J, Vi %*% J)
  A <- lapply(dV, function(D) Vi %*% D); nv <- length(A); Mv <- matrix(0, nv, nv, dimnames = list(names(dV), names(dV)))
  for (a in seq_len(nv)) for (b in a:nv) Mv[a, b] <- Mv[b, a] <- 0.5 * sum(A[[a]] * t(A[[b]]))
  M <- matrix(0, length(pr$all), length(pr$all), dimnames = list(pr$all, pr$all))
  M[colnames(J), colnames(J)] <- Mf; if (nv) M[names(dV), names(dV)] <- Mv
  M }

# population FIM of a design: groups = list(list(n = subjects, occs = list of occasion derivative lists)), each
# occasion restricted to the group's times
pkd_fim <- function(spec, groups, be = FALSE) {
  M <- NULL; for (g in groups) { m <- pkd_fim_subject(spec, g$occs, be); if (is.null(m)) return(NULL); M <- if (is.null(M)) g$n * m else M + g$n * m }
  M }
pkd_sub_occ <- function(o, idx) list(f = o$f[idx], G = o$G[idx, , drop = FALSE], form = o$form, times = o$times[idx])

# expected precision: SE and RSE % (fixed structural: RSE of the parameter = SE of its log x 100; formulation
# effects bF/bKA: SE of the log ratio; omega, iov, sigma: RSE of the variance)
pkd_rse <- function(spec, M) {
  C <- tryCatch(solve(M), error = function(e) NULL); nm <- rownames(M)
  if (is.null(C)) return(data.frame(parameter = nm, value = NA, SE = NA, RSE_percent = NA))
  se <- sqrt(pmax(diag(C), 0))
  val <- vapply(nm, function(k) { if (k %in% names(spec$theta)) spec$theta[[k]] else if (k == "bF") log(spec$ratio[["F"]] %||% 1)
      else if (k == "bKA") log(spec$ratio[["KA"]] %||% 1) else if (startsWith(k, "om_")) spec$omega[[sub("om_", "", k)]]
      else if (startsWith(k, "iov_")) spec$iov[[sub("iov_", "", k)]] else if (k == "sig_add") spec$add^2 else spec$prop^2 }, 0)
  rse <- ifelse(nm %in% names(spec$theta), 100 * se, ifelse(nm %in% c("bF", "bKA"), NA, 100 * se / val))
  data.frame(parameter = nm, value = signif(val, 4), SE = signif(se, 3), RSE_percent = round(rse, 1), row.names = NULL) }

# singular FIM (some parameter not estimable with the design: e.g. fewer distinct times than parameters) -> -Inf;
# tested on the scale-free matrix M_ij / sqrt(M_ii M_jj)
pkd_logdet <- function(M) { if (is.null(M) || any(!is.finite(M))) return(-Inf); s <- sqrt(pmax(diag(M), 0)); if (any(s <= 0)) return(-Inf)
  if (rcond(M / outer(s, s)) < 1e-11) return(-Inf); r <- tryCatch(determinant(M, logarithm = TRUE), error = function(e) NULL)
  if (is.null(r) || r$sign <= 0 || !is.finite(r$modulus)) -Inf else as.numeric(r$modulus) }
# D criterion (log det of the whole FIM) or Ds (only the parameters of interest: log det of the inverse of their
# block of the inverse FIM)
pkd_crit <- function(M, interest = NULL) {
  if (is.null(M)) return(-Inf); if (is.null(interest) || !length(interest) || all(rownames(M) %in% interest)) return(pkd_logdet(M))
  C <- tryCatch(solve(M), error = function(e) NULL); if (is.null(C)) return(-Inf); w <- rownames(M) %in% interest
  -pkd_logdet(C[w, w, drop = FALSE]) }

# ---- optimal sampling times ---------------------------------------------------------------------------------
# cand: candidate times (the grid, already restricted to the windows); nsamp: samples per patient; sizes: patients
# per group; min_gap: minimum time between 2 samples of a patient; fixed: times every patient has (counted in nsamp);
# draws: list of specs (robust ED design: the mean criterion over parameter draws); interest: Ds parameters
# Strata: cand may be a LIST (one vector of allowed times per group, e.g. group 1 at 1, 3, 5 h and group 2 at 4, 6, 8 h)
# and nsamp a vector (samples per patient of each group). A group with as many allowed times as samples is fixed (only
# evaluated); a group with more allowed times than samples is optimised within its own set.
pkd_optimize <- function(spec, reg, cand, nsamp, sizes, min_gap = 0, fixed = numeric(0), interest = NULL,
                         draws = NULL, nstart = 5, max_sweep = 30, seed = 1, progress = NULL) {
  set.seed(seed); specs <- if (length(draws)) draws else list(spec)
  G <- length(sizes); candL <- if (is.list(cand)) cand else rep(list(cand), G)
  if (length(candL) != G) stop("Give one set of allowed times per group.")
  fixed <- sort(unique(fixed)); cand <- sort(unique(c(unlist(candL), fixed)))
  D <- lapply(specs, function(s) pkd_occ_deriv(s, reg, cand, "R"))
  fi <- match(fixed, cand); ns <- rep_len(round(nsamp), G); nfree <- ns - length(fi)
  if (any(nfree < 0)) stop("More fixed times than samples per patient.")
  allow <- lapply(candL, function(cg) setdiff(match(sort(unique(round(cg, 6))), round(cand, 6)), fi))
  for (g in seq_len(G)) if (length(allow[[g]]) < nfree[g])
    stop(sprintf("Group %d: %d sample(s) to place but only %d allowed time(s) (after the LLOQ and the fixed times).", g, nfree[g], length(allow[[g]])))
  crit <- function(des) { v <- vapply(seq_along(specs), function(k) {
      gr <- lapply(seq_len(G), function(g) list(n = sizes[g], occs = list(pkd_sub_occ(D[[k]], sort(c(fi, des[[g]]))))))
      pkd_crit(pkd_fim(specs[[k]], gr), interest) }, 0); if (any(!is.finite(v))) -Inf else mean(v) }
  feas <- function(idx, j) all(abs(cand[j] - cand[idx]) >= min_gap - 1e-9)
  start_group <- function(g) { for (attempt in 1:50) { s <- integer(0)
      for (q in seq_len(nfree[g])) { ok <- allow[[g]][vapply(allow[[g]], function(j) !(j %in% c(fi, s)) && feas(c(fi, s), j), TRUE)]
        if (!length(ok)) break; s <- c(s, if (length(ok) == 1) ok else sample(ok, 1)) }
      if (length(s) == nfree[g]) return(sort(s)) }
    stop(sprintf("Group %d: the constraints leave no room (fewer samples, a smaller minimum time between samples or more allowed times).", g)) }
  start_design <- function() lapply(seq_len(G), start_group)
  best <- NULL; bestv <- -Inf; nev <- 0
  for (st in seq_len(nstart)) {
    des <- start_design(); v <- crit(des); tries <- 0
    while (!is.finite(v) && tries < 20) { des <- start_design(); v <- crit(des); tries <- tries + 1 }
    for (sw in seq_len(max_sweep)) { improved <- FALSE
      for (g in seq_len(G)) for (q in seq_len(nfree[g])) {
        others <- c(fi, des[[g]][-q]); cj <- allow[[g]][vapply(allow[[g]], function(j) !(j %in% others) && feas(others, j), TRUE)]
        for (j in cj) { if (j == des[[g]][q]) next; d2 <- des; d2[[g]][q] <- j; v2 <- crit(d2); nev <- nev + 1
          if (v2 > v + 1e-10) { des <- d2; v <- v2; improved <- TRUE } }
        des[[g]] <- sort(des[[g]]) }
      if (!is.null(progress)) progress((st - 1 + sw / max_sweep) / nstart)
      if (!improved) break }
    if (v > bestv) { best <- des; bestv <- v }
    if (all(lengths(allow) == nfree)) break }                     # every group fixed: nothing to optimise
  times <- lapply(best, function(s) cand[sort(c(fi, s))])
  list(times = times, sizes = sizes, crit = bestv, evaluations = nev, fixed_group = lengths(allow) == nfree) }

# FIM of a design given as times per group (any times, not only the grid)
pkd_design_fim <- function(spec, reg, times, sizes) {
  gr <- lapply(seq_along(times), function(g) list(n = sizes[g], occs = list(pkd_occ_deriv(spec, reg, sort(times[[g]]), "R"))))
  pkd_fim(spec, gr) }
# D-efficiency of design B relative to A (> 1: B better); p = number of parameters
pkd_deff <- function(MA, MB, interest = NULL) { p <- if (length(interest)) length(interest) else nrow(MA)
  exp((pkd_crit(MB, interest) - pkd_crit(MA, interest)) / p) }

# sampling windows: mean D-efficiency when each sample is taken uniformly within +/- w of its optimal time
pkd_window_eff <- function(spec, reg, times, sizes, widths = c(0.25, 0.5, 1, 2), nrep = 100, interest = NULL, lo = -Inf, hi = Inf, seed = 1) {
  set.seed(seed); M0 <- pkd_design_fim(spec, reg, times, sizes)
  do.call(rbind, lapply(widths, function(w) { e <- vapply(seq_len(nrep), function(r) {
      tj <- lapply(times, function(tt) pmin(pmax(tt + stats::runif(length(tt), -w, w), lo), hi))
      pkd_deff(M0, pkd_design_fim(spec, reg, tj, sizes), interest) }, 0)
    data.frame(window = w, mean_efficiency = mean(e), worst_5pct = unname(stats::quantile(e, 0.05))) })) }

# candidate grid: windows "0-24; 144-168" and/or single times "1, 3, 5", step, and the LLOQ (no sample where the
# typical concentration is below it)
pkd_grid <- function(windows, step, spec = NULL, reg = NULL, lloq = 0) {
  w <- trimws(unlist(strsplit(gsub("\\s*-\\s*", "-", windows %||% ""), "[;,\n ]+"))); w <- w[nzchar(w)]
  g <- unlist(lapply(w, function(z) { a <- suppressWarnings(as.numeric(strsplit(z, "-(?=[0-9.])", perl = TRUE)[[1]]))
    if (length(a) == 1 && is.finite(a)) return(a)
    if (length(a) != 2 || any(!is.finite(a)) || a[2] < a[1]) return(NULL); seq(a[1], a[2], by = step) }))
  g <- sort(unique(round(g, 6)))
  if (length(g) && lloq > 0 && !is.null(spec)) { f <- pkd_conc(g, reg, c(spec$theta), spec$model); g <- g[f >= lloq] }
  g }
pkd_parse_times <- function(txt) { v <- suppressWarnings(as.numeric(trimws(unlist(strsplit(txt %||% "", "[,; \n]+"))))); sort(v[is.finite(v)]) }

# ---- model-based BE from a fit: CI of the AUC and Cmax ratios from the estimates and their covariance -----------
# est: named estimates (typical values and the formulation effects), cov: their covariance (same names; may be NULL)
# map: list(CL = "tvCl", V = "tvV", KA = "tvKa", ...); effects: list(F = "dFdFORM", KA = ...) and form = "log" (ratio =
# exp(theta)) or "lin" (ratio = 1 + theta); reg, times: the profile used for Cmax
pkd_mbbe <- function(model, est, cov, map, effects, eff_form = "log", reg, alpha = 0.05, lim = c(0.8, 1.25), nsamp = 2000, seed = 1) {
  set.seed(seed); nm <- names(est)
  draw <- matrix(est, nsamp, length(est), byrow = TRUE, dimnames = list(NULL, nm))
  if (!is.null(cov)) { u <- intersect(nm, rownames(cov)); u <- u[is.finite(diag(cov)[u]) & diag(cov)[u] > 0]   # estimated (not frozen)
    R <- if (length(u)) tryCatch(chol(cov[u, u, drop = FALSE]), error = function(e) NULL)
    if (!is.null(R)) draw[, u] <- draw[, u, drop = FALSE] + matrix(stats::rnorm(nsamp * length(u)), nsamp) %*% R }
  tt <- seq(0, max(reg$time) + 72, length.out = 600)
  one <- function(v) {
    p <- list(); for (k in names(map)) if (nzchar(map[[k]] %||% "")) p[[k]] <- v[[map[[k]]]]
    rat <- vapply(names(effects), function(k) { th <- v[[effects[[k]]]]; if (eff_form == "log") exp(th) else 1 + th }, 0)
    pT <- p; for (k in names(rat)) if (k == "F") pT$F <- (p$F %||% 1) * rat[[k]] else if (!is.null(pT[[k]])) pT[[k]] <- pT[[k]] * rat[[k]]
    cR <- pkd_conc(tt, reg, unlist(p), model); cT <- pkd_conc(tt, reg, unlist(pT), model)
    a <- function(c) sum(diff(tt) * (c[-1] + c[-length(c)]) / 2)
    auc_r <- (pT$F %||% 1) / (p$F %||% 1) * p$CL / pT$CL           # exact for linear PK: AUC = F dose / CL
    c(AUC = auc_r, AUC_numeric = a(cT) / a(cR), Cmax = max(cT) / max(cR)) }
  pt <- one(est); sm <- t(apply(draw, 1, one))
  q <- function(x, p) unname(stats::quantile(x, p, na.rm = TRUE))
  out <- data.frame(metric = c("AUC", "Cmax"), ratio = c(pt[["AUC"]], pt[["Cmax"]]),
                    CI_low = c(q(sm[, "AUC"], alpha), q(sm[, "Cmax"], alpha)), CI_high = c(q(sm[, "AUC"], 1 - alpha), q(sm[, "Cmax"], 1 - alpha)))
  out$BE <- out$CI_low >= lim[1] & out$CI_high <= lim[2]
  out$se_log <- c(stats::sd(log(sm[, "AUC"])), stats::sd(log(sm[, "Cmax"])))
  list(table = out, draws = sm, profile = list(t = tt)) }

# read the estimates of an RsNLME fit folder (theta.csv, thetaCovariance.csv, omega.csv)
pkd_read_fit <- function(dir) {
  th <- utils::read.csv(file.path(dir, "theta.csv"), check.names = FALSE, stringsAsFactors = FALSE)
  est <- stats::setNames(as.numeric(th$Estimate), th$Parameter); se <- stats::setNames(suppressWarnings(as.numeric(th$Stderr)), th$Parameter)
  cov <- NULL; cf <- file.path(dir, "thetaCovariance.csv")
  if (file.exists(cf)) { cc <- utils::read.csv(cf, check.names = FALSE, stringsAsFactors = FALSE); pn <- names(cc)[-1]
    m <- suppressWarnings(as.matrix(sapply(cc[, -1, drop = FALSE], as.numeric))); m <- matrix(m, nrow(cc), dimnames = list(pn[seq_len(nrow(cc))], pn))
    m[is.na(m)] <- 0; m <- m + t(m) - diag(diag(m)); cov <- m }
  om <- NULL; of <- file.path(dir, "omega.csv")
  if (file.exists(of)) { o <- readLines(of, warn = FALSE); o <- strsplit(o, ","); hdr <- o[[1]][-(1:2)]
    rows <- o[vapply(o, function(z) length(z) > 2 && z[2] %in% hdr, TRUE)][seq_along(hdr)]
    om <- stats::setNames(vapply(seq_along(hdr), function(i) suppressWarnings(as.numeric(rows[[i]][i + 2])), 0), hdr) }
  list(est = est, se = se, cov = cov, omega = om) }
# guess which fit parameter is which PK parameter (RsNLME names: tvCl / tvCL, tvV, tvKa, tvCl2 / tvQ, tvV2, tvTlag)
pkd_guess_map <- function(nm) { f <- function(p) { x <- nm[grepl(p, nm, ignore.case = TRUE)]; if (length(x)) x[1] else "" }
  list(CL = f("^tvCl$"), V = f("^tvV$"), KA = f("^tvKa$"), Q = f("^tv(Cl2|Q)$"), V2 = f("^tvV2$"), TLAG = f("^tvTlag$")) }

# ---- examples (run in RStudio after source()) -------------------------------------------------------------------
pkd_example_spec <- function() list(model = "1cmt_oral", tlag = FALSE, theta = c(CL = 5, V = 50, KA = 1.2),
  omega = c(CL = 0.09, V = 0.04, KA = 0.16), iov = c(CL = 0.01, KA = 0.04, F = 0.01), ratio = c(F = 0.95, KA = 1.25), add = 0.01, prop = 0.1)
pkd_example_be <- function() { sp <- pkd_example_spec(); reg <- pkd_regimen(100)
  pkd_be_sim(sp, reg, c(0.25, 0.5, 1, 1.5, 2, 3, 4, 6, 8, 12, 24, 36, 48), "2x2", c(12, 24, 36), nsim = 200)$power }
pkd_example_dopt <- function() { sp <- pkd_example_spec(); sp$iov <- c(); sp$ratio <- c(); reg <- pkd_regimen(100)
  r <- pkd_optimize(sp, reg, pkd_grid("0-24", 0.5), nsamp = 4, sizes = 50, min_gap = 1); r$times }
#<<< QC whole file
