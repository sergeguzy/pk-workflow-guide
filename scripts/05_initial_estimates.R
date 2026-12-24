###############################################################################################
#  QC STEP 05 - Initial estimates
#
#  Does:      Starting values from the NCA (CL, V, Ka from Tmax), Michaelis-Menten starting
#             values, predicted curves over the observed data, sliders.
#  Input:     The NCA results of step 04
#  Output:    preview_*.png, the starting values written in the .mdl
#  Check:     The predicted curve against the known 1 / 2 / 3 compartment solutions
#             (functions fm_pred, fm_pred_abs, fm_pred_iv)
#
#  Source:    03_mdl_to_mmdl/step3_make_mmdl_from_mdl.R (copied word for word; do not edit
#             here)
#
#  Functions: fm_mm_table, fm_mm_regression, fm_mm_setup, fm_pred, fm_pred_ode,
#             fm_pred_abs, fm_pred_iv, fm_par_specs, fm_tlag_label, fm_tune_gen,
#             .portable_env, fm_tune_abs, fm_route_obs, fm_preview, nca_ka_tmax,
#             fm_strip_peel, fm_strip, fm_strip_all, fm_strip_row, fm_qc_files,
#             fm_qc_start, fm_qc_models, fm_strip_get, fm_strip_mean, fm_strip_obs,
#             fm_periph_init, fm_transit_curve, fm_transit_dist, fm_transit_prefit,
#             fm_transit_qc, fm_transit_say, fm_fixefs, fm_set_fixefs, fm_slider_spec,
#             fm_engine_preview, fm_pml_to_r, fm_fast_sim, fm_tune_custom
###############################################################################################

#>>> QC piece S07: lines 2072-2167 of step3_make_mmdl_from_mdl.R

# NCA clearance per dose level vs average concentration per dose level:
#   both : CL = CLbase + Vmax / (Km + Cavg)        mm : CL = Vmax / (Km + Cavg)
#   Km fixed at the overall average concentration (km0) -> linear regression on x = 1 / (Km + Cavg)
#   Km estimated -> nonlinear least squares, started from the fixed-Km solution
#   Generic: dose levels = the amounts in the NCA (dosepoint column), whatever the strata are.
fm_mm_table <- function(N, clc) {
  ob <- N$obs[is.finite(N$obs$.y) & N$obs$.y > 0, , drop = FALSE]
  if (!nrow(ob)) return(NULL)
  ob$.amt <- signif(ob$.dose, 4)
  src <- if (isTRUE(N$sparse)) N$pooled else N$ind
  ac <- grep("^Amount_", names(src), value = TRUE)[1]
  if (is.na(ac) || !clc %in% names(src)) return(NULL)
  src$.amt <- signif(eda_num(src[[ac]]), 4)
  lv <- sort(unique(src$.amt[is.finite(src$.amt) & src$.amt > 0]))
  tb <- do.call(rbind, lapply(lv, function(a) {
    cl <- eda_num(src[[clc]][src$.amt == a]); cl <- cl[is.finite(cl) & cl > 0]
    y <- ob$.y[ob$.amt == a]
    if (!length(cl) || !length(y)) return(NULL)
    data.frame(Dose = a, N_profiles = length(cl), CL = exp(mean(log(cl))), Cavg = mean(y))
  }))
  if (is.null(tb) || !nrow(tb)) return(NULL)
  attr(tb, "km0") <- mean(ob$.y)
  tb
}

fm_mm_regression <- function(tb, elim, km_fixed, km0) {
  x <- tb$CL; C <- tb$Cavg; n <- nrow(tb)
  # for a given Km the model is linear in (CLbase, Vmax): least squares, CLbase >= 0 (else through the origin)
  fit_fixed <- function(Km) {
    z <- 1 / (Km + C)
    if (elim == "both") {
      cf <- unname(stats::coef(stats::lm(x ~ z)))
      if (is.finite(cf[1]) && cf[1] >= 0) return(list(Cl = cf[1], Vmax = cf[2], Km = Km))
    }
    list(Cl = 0, Vmax = sum(z * x) / sum(z * z), Km = Km)
  }
  ssr <- function(Km) { r <- fit_fixed(Km); sum((x - r$Cl - r$Vmax / (Km + C))^2) }
  r <- fit_fixed(km0); r$how <- sprintf("Km fixed at the average concentration (%s), linear regression", signif(km0, 4))
  np <- if (elim == "both") 3L else 2L
  if (!km_fixed) {
    if (n < np) {
      cat(sprintf("   only %d dose level(s): Km cannot be estimated (needs >= %d) -> Km fixed at %s\n", n, np, signif(km0, 4)))
    } else {
      # Km estimated: profile least squares (grid over 6 decades around km0, then refined)
      g <- km0 * 10^seq(-3, 3, length.out = 241)
      s <- vapply(g, ssr, numeric(1))
      i <- which.min(s)
      op <- tryCatch(stats::optimize(function(lk) ssr(exp(lk)), log(g[c(max(1, i - 1), min(length(g), i + 1))])), error = function(e) NULL)
      km <- if (!is.null(op)) exp(op$minimum) else g[i]
      r <- fit_fixed(km); r$how <- "Km estimated with Vmax (least squares)"
      if (i %in% c(1L, length(g)))
        cat(sprintf("   note: the best Km is at the edge of the search range (%s) - the data barely inform Km; consider fixing it\n", signif(km, 4)))
    }
  }
  r$pred <- r$Cl + r$Vmax / (r$Km + C)
  r
}

# asks Km fixed / estimated, runs the regression, prints it; NULL -> fallback starting values
fm_mm_setup <- function(N, clc, elim, out_dir) {
  elim <- fm_elim_of(elim)
  hr(sprintf("INITIAL ESTIMATES OF THE NONLINEAR ELIMINATION (%s)", fm_elim_short(elim)))
  tb <- fm_mm_table(N, clc)
  if (is.null(tb) || nrow(tb) < 2L) {
    cat("Fewer than 2 dose levels in the NCA -> no regression possible.\n",
        "Fallback: Km = average concentration, Vmax from the NCA clearance at C = Km.\n", sep = "")
    return(NULL)
  }
  km0 <- attr(tb, "km0")
  cat(sprintf("Model:  CL = %sVmax / (Km + Cavg)   (one point per dose level; Cavg = average observed concentration at that dose)\n",
              if (elim == "both") "CLbase + " else ""))
  cat(sprintf("Proposed Km = average concentration across all doses = %s\n", signif(km0, 4)))
  km_fixed <- startsWith(ask_choice("Km in this regression:",
                                    c(sprintf("Fixed at the average concentration (%s)", signif(km0, 4)), "Estimated (with Vmax)"),
                                    sprintf("Fixed at the average concentration (%s)", signif(km0, 4))), "Fixed")
  r <- fm_mm_regression(tb, elim, km_fixed, km0)
  tb$CL_predicted <- r$pred
  show <- tb; show[-1:-2] <- lapply(show[-1:-2], signif, 4)
  cat("\n"); print(show, row.names = FALSE)
  cat(sprintf("\n   %s:  %sVmax = %s, Km = %s\n", r$how, if (elim == "both") sprintf("CLbase = %s, ", signif(r$Cl, 4)) else "",
              signif(r$Vmax, 4), signif(r$Km, 4)))
  if (!is.finite(r$Vmax) || r$Vmax <= 0) {
    cat("   Vmax <= 0: the clearance does not decrease with the concentration (no sign of saturation)\n",
        "   -> fallback starting values (Km = average concentration, Vmax from the NCA clearance).\n", sep = "")
    return(NULL)
  }
  if (elim == "both" && (!is.finite(r$Cl) || r$Cl <= 0)) {
    r$Cl <- 0.1 * min(tb$CL)
    cat(sprintf("   CLbase <= 0 -> CLbase set to 10%% of the lowest clearance (%s)\n", signif(r$Cl, 4)))
  }
  f <- file.path(out_dir, sprintf("nonlinear_elimination_initial_estimates_%s.csv", if (elim == "both") "lin_mm" else "mm"))
  utils::write.csv(cbind(tb, CLbase = r$Cl, Vmax = r$Vmax, Km = r$Km, Km_fixed = km_fixed), f, row.names = FALSE)
  cat("   written:", f, "\n")
  r
}
#<<< QC piece S07
#>>> QC piece S09: lines 2202-2509 of step3_make_mmdl_from_mdl.R

# typical concentration, 1 compartment: closed form if linear, else numerical (RK4)
fm_pred <- function(t, amt, dur, ev, V, Cl, Ka, F, elim = "linear", Vmax = NA, Km = NA) {
  if (fm_elim_of(elim) != "linear") return(fm_pred_ode(t, amt, dur, ev, V, Cl, Ka, F, elim, Vmax, Km))
  k <- Cl / V
  if (ev) {
    if (abs(Ka - k) < 1e-8) Ka <- Ka * 1.0001
    return(pmax(F * amt * Ka / (V * (Ka - k)) * (exp(-k * t) - exp(-Ka * t)), 0))
  }
  if (is.finite(dur) && dur > 0) {
    R <- amt / dur
    return(ifelse(t <= dur, R / (k * V) * (1 - exp(-k * t)),
                  R / (k * V) * (1 - exp(-k * dur)) * exp(-k * (t - dur))))
  }
  amt / V * exp(-k * t)
}

# 1 compartment with nonlinear elimination: RK4 on the time grid (sub-steps for accuracy)
fm_pred_ode <- function(t, amt, dur, ev, V, Cl, Ka, F, elim, Vmax, Km) {
  elim <- fm_elim_of(elim)
  cl <- if (elim == "mm") 0 else Cl
  vm <- if (elim == "linear") 0 else Vmax
  rate <- if (!ev && is.finite(dur) && dur > 0) amt / dur else 0
  f <- function(tt, y) {
    C <- y[2] / V
    inp <- if (rate > 0 && tt < dur) rate else 0
    c(-Ka * y[1], Ka * y[1] + inp - cl * C - vm * C / (Km + C))
  }
  y <- c(0, 0)
  if (ev) y[1] <- F * amt else if (rate == 0) y[2] <- amt
  o <- order(t); ts <- t[o]; out <- numeric(length(ts)); tc <- 0
  for (i in seq_along(ts)) {
    nst <- max(1L, ceiling((ts[i] - tc) / max(ts[length(ts)] / 2000, 1e-9)))
    h <- (ts[i] - tc) / nst
    if (h > 0) for (s in seq_len(nst)) {
      k1 <- f(tc, y); k2 <- f(tc + h / 2, y + h / 2 * k1); k3 <- f(tc + h / 2, y + h / 2 * k2); k4 <- f(tc + h, y + h * k3)
      y <- pmax(y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4), 0); tc <- tc + h
    }
    out[i] <- y[2] / V
  }
  res <- numeric(length(t)); res[o] <- out
  res
}

# typical concentration after ONE extravascular dose, any absorption (first / chain / transit),
# 1-3 compartments, any elimination: RK4; the transit chain enters Aa as the gamma density of its stages
fm_pred_abs <- function(t, amt, est, ncmt = 1L, elim = "linear", abs = NULL, F = 1, iv = FALSE, dur = 0) {
  if (iv) return(fm_pred_iv(t, amt, est, ncmt, elim, dur))
  elim <- fm_elim_of(elim); ab <- fm_abs_of(abs)
  if (ab$type == "first" && isTRUE(ab$lag)) {           # first-order + lag time: the same profile shifted by Tlag
    tl <- if (is.null(est$Tlag)) 0 else as.numeric(est$Tlag)[1]; if (!is.finite(tl) || tl < 0) tl <- 0
    ab$lag <- FALSE; p <- fm_pred_abs(pmax(t - tl, 0), amt, est, ncmt, elim, ab, F)
    p[t <= tl] <- 0; return(p)
  }
  m <- fm_abs_stages(ab, est); ktr <- if (m > 0) m / est$MTT else 0
  V <- est$V; Ka <- est$Ka
  cl <- if (elim == "mm") 0 else est$Cl; vm <- if (elim == "linear") 0 else est$Vmax; km <- if (elim == "linear") 1 else est$Km
  per <- if (ncmt >= 2) 2:ncmt else integer(0)
  Vp <- vapply(per, function(j) est[[paste0("V", j)]], 0); Clp <- vapply(per, function(j) est[[paste0("Cl", j)]], 0)
  inp <- function(tt) if (m <= 0 || tt <= 0) 0 else F * amt * exp(m * log(ktr) + (m - 1) * log(tt) - ktr * tt - lgamma(m))
  # Weibull release sites: amount released in each step = dose x F_i x (S_i(t) - S_i(t + h)), S = exp(-(t/a)^b)
  # (exact for any shape, also b < 1), given to the central compartment as a constant rate during the step
  # split first-order sites: the same with S_i(t) = exp(-Ka_i t)  (Weibull with b = 1, a = 1 / Ka_i)
  # distributed delay (delayInfCpt): the same, with S_i(t) = 1 - CDF of the delay distribution
  #   gamma: mean MDT_i, shape n_i = Ntr_i + 1 (rate n_i / MDT_i); inverse Gaussian: mean MDT_i, lambda = n_i x MDT_i
  #   (both have CV = 1 / sqrt(n_i), the CV of a transit chain of n_i stages)
  weib <- ab$type %in% c("weibull", "split", "delay"); wrate <- 0
  if (weib) {
    k <- as.integer(ab$k)
    if (ab$type == "delay") {
      ig <- fm_dly_dist(ab) == "InverseGaussian"
      D <- lapply(seq_len(k), function(i) { mu <- max(as.numeric(est[[paste0("MDT", i)]]), 1e-9)
        n <- max(as.numeric(est[[paste0("Ntr", i)]]) + 1, 1e-6); list(mu = mu, n = n) })
      Fw <- if (k == 1) 1 else fm_weib_fracs(est$logitF1, if (k == 3) est$dlogitF2 else NULL)
      Sw <- function(tt) sum(vapply(seq_len(k), function(i) { d <- D[[i]]
        Fw[i] * (1 - if (tt <= 0) 0 else if (ig) fm_pig(tt, d$mu, d$n * d$mu) else stats::pgamma(tt, shape = d$n, rate = d$n / d$mu)) }, 0))
    } else {
    W <- lapply(seq_len(k), function(i) if (ab$type == "split") c(b = 1, a = 1 / est[[paste0("Ka", i)]]) else
      fm_weib_ab(est[[paste0("Ntr", i)]], est[[paste0("Ktr", i)]]))
    Fw <- if (k == 1) 1 else fm_weib_fracs(est$logitF1, if (k == 3) est$dlogitF2 else NULL)
    Lw <- fm_weib_lags(est, k, ab$lag)                     # site i starts releasing at Lw[i]
    Sw <- function(tt) sum(vapply(seq_len(k), function(i) Fw[i] * exp(-(max(tt - Lw[i], 0) / W[[i]][["a"]])^W[[i]][["b"]]), 0))
    }
  }
  f <- function(tt, y) {                                 # y = Aa, A1, A2, A3
    C <- y[2] / V; Cp <- if (length(per)) y[2 + seq_along(per)] / Vp else numeric(0)
    dist <- if (length(per)) Clp * (C - Cp) else numeric(0)
    if (weib) return(c(0, wrate - cl * C - vm * C / (km + C) - sum(dist), dist))
    c(inp(tt) - Ka * y[1], Ka * y[1] - cl * C - vm * C / (km + C) - sum(dist), dist)
  }
  y <- c(if (m > 0 || weib) 0 else F * amt, 0, rep(0, length(per)))
  o <- order(t); ts <- t[o]; out <- numeric(length(ts)); tc <- 0
  h0 <- max(ts[length(ts)] / 3000, 1e-6)
  for (i in seq_along(ts)) {
    nst <- max(1L, ceiling((ts[i] - tc) / h0)); h <- (ts[i] - tc) / nst
    if (h > 0) for (s in seq_len(nst)) {
      if (weib) wrate <- F * amt * (Sw(tc) - Sw(tc + h)) / h
      k1 <- f(tc, y); k2 <- f(tc + h / 2, y + h / 2 * k1); k3 <- f(tc + h / 2, y + h / 2 * k2); k4 <- f(tc + h, y + h * k3)
      y <- pmax(y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4), 0); tc <- tc + h
    }
    out[i] <- y[2] / V
  }
  res <- numeric(length(t)); res[o] <- out
  res
}

# typical concentration after ONE IV dose (bolus, or infusion of duration dur), 1-3 compartments, any elimination
fm_pred_iv <- function(t, amt, est, ncmt = 1L, elim = "linear", dur = 0) {
  elim <- fm_elim_of(elim); V <- est$V
  cl <- if (elim == "mm") 0 else est$Cl; vm <- if (elim == "linear") 0 else est$Vmax; km <- if (elim == "linear") 1 else est$Km
  per <- if (ncmt >= 2) 2:ncmt else integer(0)
  Vp <- vapply(per, function(j) est[[paste0("V", j)]], 0); Clp <- vapply(per, function(j) est[[paste0("Cl", j)]], 0)
  rate <- if (is.finite(dur) && dur > 0) amt / dur else 0
  f <- function(tt, y) {                                 # y = A1, A2, A3
    C <- y[1] / V; Cp <- if (length(per)) y[1 + seq_along(per)] / Vp else numeric(0)
    dist <- if (length(per)) Clp * (C - Cp) else numeric(0)
    c((if (rate > 0 && tt < dur) rate else 0) - cl * C - vm * C / (km + C) - sum(dist), dist)
  }
  y <- c(if (rate > 0) 0 else amt, rep(0, length(per)))
  o <- order(t); ts <- t[o]; out <- numeric(length(ts)); tc <- 0
  h0 <- max(ts[length(ts)] / 3000, 1e-6)
  for (i in seq_along(ts)) {
    nst <- max(1L, ceiling((ts[i] - tc) / h0)); h <- (ts[i] - tc) / nst
    if (h > 0) for (s in seq_len(nst)) {
      k1 <- f(tc, y); k2 <- f(tc + h / 2, y + h / 2 * k1); k3 <- f(tc + h / 2, y + h / 2 * k2); k4 <- f(tc + h, y + h * k3)
      y <- pmax(y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4), 0); tc <- tc + h
    }
    out[i] <- y[1] / V
  }
  res <- numeric(length(t)); res[o] <- out
  res
}

# slider settings of the structural parameters (rows = pars; lin, min, max, step; log sliders in log10 units)
#   ntr_min: lowest Ntr_i of a multi-site model (-0.9 for the Weibull; 0 for a distributed delay, whose shape >= 1)
fm_par_specs <- function(pars, est, tmax, ntr_min = -0.9) t(vapply(pars, function(p) { v <- as.numeric(est[[p]])
    if (p == "F") return(c(lin = 1, min = 0.01, max = 0.99, step = 0.01))
    if (p == "Ntr") return(c(lin = 1, min = 0, max = max(30, ceiling(3 * v)), step = 0.1))
    if (p == "dlogitF2") return(c(lin = 1, min = 0, max = max(8, ceiling(v)), step = 0.05))
    if (grepl("^Ntr[0-9]", p)) return(c(lin = 1, min = ntr_min, max = max(30, ceiling(3 * v)), step = 0.1))
    if (grepl("^Tlag[0-9]", p)) { hi <- signif(max(tmax / 3, 3 * v, 0.1), 2); return(c(lin = 1, min = 0, max = hi, step = signif(hi / 300, 2))) }
    fm_slider_spec(v, if (grepl("logit", p)) -Inf else 0, Inf, p) }, numeric(4)))
fm_tlag_label <- function(p) { i <- as.integer(sub("Tlag", "", p))
  if (i == 1) "Tlag1 - lag time of site 1 (site 1 starts at Tlag1)" else
    sprintf("Tlag%d - extra lag of site %d (site %d starts at Tlag1 + ... + Tlag%d, after site %d)", i, i, i, i, i - 1) }

# SLIDERS at every level (first model, more compartments, nonlinear elimination): every structural parameter
# of the model, live curve of every route (IV / oral) and dose against the data, the model code next to it.
# route_obs = list(<dose point> = first-dose profiles) as made by fm_route_obs. Console: est unchanged (NULL).
fm_tune_gen <- function(ctx, M, est, ncmt, elim, route_obs, yscale, tag, what = "") {
  bd <- getOption("pkwf.bridge_dir"); if (is.null(bd) || !length(route_obs)) return(NULL)
  elim <- fm_elim_of(elim); ab <- fm_abs_of(M$abs); oral <- !is.na(M$ev)
  pars <- c("V", if (elim != "mm") "Cl", if (elim != "linear") c("Vmax", "Km"),
            if (ncmt >= 2) unlist(lapply(2:ncmt, function(j) paste0(c("V", "Cl"), j))),
            if (oral && ab$type %in% c("chain", "transit")) "MTT", if (oral && ab$type == "transit") "Ntr",
            if (oral && ab$type %in% c("weibull", "split")) fm_site_pars(ab) else if (oral) "Ka", if (isTRUE(M$bio)) "F")
  pars <- pars[vapply(pars, function(p) !is.null(est[[p]]) && is.finite(as.numeric(est[[p]])), logical(1))]
  lab <- c(V = "V (central volume)", Cl = "Cl (clearance)", Vmax = "Vmax (maximum elimination rate)", Km = "Km (concentration at Vmax/2)",
           V2 = "V2 (1st peripheral volume)", Cl2 = "Cl2 (1st inter-compartmental clearance)",
           V3 = "V3 (2nd peripheral volume)", Cl3 = "Cl3 (2nd inter-compartmental clearance)",
           Ka = "Ka (absorption rate)", MTT = "MTT (mean transit time)", Ntr = "Ntr (transit compartments - 1)",
           F = "bio (bioavailability of the oral dose, 0 - 1)", logitF1 = "logitF1 (logit of fraction 1)", dlogitF2 = "dlogitF2 (2nd cumulative logit increment >= 0)")
  lb <- function(p) if (!is.na(lab[p])) lab[[p]] else if (grepl("^Ntr[0-9]", p)) paste0(p, " - Weibull ", sub("Ntr", "", p), ": n - 1") else
    if (grepl("^Ktr[0-9]", p)) paste0(p, " - Weibull ", sub("Ktr", "", p), ": rate") else
    if (grepl("^Ka[0-9]", p)) paste0(p, " - absorption rate of site ", sub("Ka", "", p)) else
    if (grepl("^Tlag[0-9]", p)) fm_tlag_label(p) else p
  # observed profiles and the dosing of each route / dose: panel "<route> <dose>"
  S <- ctx$S; obs <- NULL; keys <- NULL
  for (nm in names(route_obs)) { o <- route_obs[[nm]]; if (is.null(o) || !nrow(o)) next
    ivr <- identical(nm, M$iv)
    durs <- if (ivr && isTRUE(M$inf)) eda_num(S$data[[M$durcol]][o$.dose_row]) else rep(0, nrow(o))
    obs <- rbind(obs, data.frame(id = paste(nm, o$.id, o$.dose_no), dose = paste(nm, signif(o$.dose, 4)), t = o$.tad_nca, y = o$.y))
    k <- unique(data.frame(route = nm, iv = ivr, amt = o$.dose, dur = durs))
    keys <- rbind(keys, stats::aggregate(dur ~ route + iv + amt, data = k, FUN = stats::median)) }
  if (is.null(obs)) return(NULL)
  tmax <- max(obs$t, na.rm = TRUE) * 1.05
  sp <- fm_par_specs(pars, est, tmax, ntr_min = if (fm_abs_of(M$abs)$type == "delay") 0 else -0.9)
  env <- .portable_env(c("fm_pred_abs", "fm_mdl_lines"),
                       list(M2 = M, ncmt = ncmt, elim = elim, keys = keys, tmax = tmax, est0 = est))
  pf <- function(par) { e <- est0; for (n in names(par)) e[[n]] <- par[[n]]; tg <- seq(0, tmax, length.out = 250)
    do.call(rbind, lapply(seq_len(nrow(keys)), function(i) data.frame(dose = paste(keys$route[i], signif(keys$amt[i], 4)), t = tg,
      p = fm_pred_abs(tg, keys$amt[i], e, ncmt, elim, M2$abs, if (isTRUE(M2$bio)) e$F else 1, iv = keys$iv[i], dur = keys$dur[i])))) }
  cf <- function(par) { e <- est0; for (n in names(par)) e[[n]] <- par[[n]]; fm_mdl_lines(M2, e, ncmt, elim) }
  environment(pf) <- env; environment(cf) <- env
  tf <- file.path(bd, sprintf("tune_%s.rds", gsub("[^A-Za-z0-9]", "", tag)))
  saveRDS(list(title = paste("Initial estimates -", if (nzchar(what)) what else fm_lab(list(ncmt = ncmt, elim = elim, abs = M$abs))),
               params = data.frame(name = pars, label = vapply(pars, lb, ""), value = vapply(pars, function(p) as.numeric(est[[p]]), 0),
                                   lin = sp[, "lin"] == 1, min = sp[, "min"], max = sp[, "max"], step = sp[, "step"], stringsAsFactors = FALSE),
               obs = obs, pred = pf, code = cf, yscale = yscale, resp = M$resp), tf)
  .S3$tune <- tf; on.exit(.S3$tune <- NULL, add = TRUE)
  .S3$qkey <- paste0("tune: ", tag)
  ans <- .read_line(sprintf("Accept the initial estimates (%s) [values]: ", if (nzchar(what)) what else tag))
  .S3$tune <- NULL
  kv <- strsplit(strsplit(ans, ";", fixed = TRUE)[[1]], "=", fixed = TRUE)
  for (x in kv) if (length(x) == 2 && trimws(x[1]) %in% pars && is.finite(suppressWarnings(as.numeric(x[2])))) est[[trimws(x[1])]] <- as.numeric(x[2])
  if (isTRUE(M$bio)) est$F <- min(max(est$F, 1e-4), 0.9999)
  cat("Accepted initial estimates:", paste(sprintf("%s = %s", pars, signif(vapply(pars, function(p) as.numeric(est[[p]]), 0), 4)), collapse = ", "), "\n")
  est
}

# copy functions (and what they use) into one environment so they work in ANOTHER R process (the app)
.portable_env <- function(fun_names, data = list()) {
  e <- new.env(parent = globalenv()); todo <- fun_names; done <- character(0)
  while (length(todo)) {
    f <- todo[1]; todo <- todo[-1]; if (f %in% done) next; done <- c(done, f)
    if (f %in% c("writeLines", "cat", "file.copy", ".pkwf_rec")) next    # the app runner's file-recording wrappers stay behind
    if (!exists(f, envir = globalenv(), inherits = FALSE)) next
    x <- get(f, envir = globalenv())
    if (is.environment(x)) next
    if (is.function(x)) {
      g <- codetools::findGlobals(x)
      todo <- c(todo, setdiff(g[vapply(g, exists, logical(1), envir = globalenv(), inherits = FALSE)], done))
      environment(x) <- e
    }
    assign(f, x, envir = e)
  }
  for (n in names(data)) assign(n, data[[n]], envir = e)
  e
}

# play with the initial estimates of an absorption model and see the curve (same philosophy as Phoenix):
#   in the app: sliders + live curve + the model code, then "Accept the new estimates";
#   in the console: preview plot, then type new values until accepted
fm_tune_abs <- function(ctx, est, ncmt, elim, abs, obs, yscale, tag) {
  M2 <- ctx$M; M2$abs <- abs; ab <- fm_abs_of(abs)
  F0 <- if (isTRUE(M2$bio)) est$F else 1
  weib <- ab$type %in% c("weibull", "split", "delay"); dly <- ab$type == "delay"
  pars <- c(if (ab$type %in% c("chain", "transit")) "MTT", if (ab$type == "transit") "Ntr",
            if (weib) fm_site_pars(ab) else "Ka", if (ab$type == "first" && isTRUE(ab$lag)) "Tlag", "V", if (fm_elim_of(elim) != "mm") "Cl")
  lab <- c(MTT = "MTT (mean transit time)", Tlag = "Tlag (lag time: absorption starts Tlag after each dose)", Ntr = "Ntr (transit compartments - 1, fractional)", Ka = "Ka (absorption rate)",
           V = "V (central volume)", Cl = "Cl (clearance)",
           stats::setNames(sprintf("MDT%d - pathway %d: MEAN delay time", 1:3, 1:3), paste0("MDT", 1:3)),
           stats::setNames(if (dly) sprintf("Ntr%d - pathway %d: shape n - 1 (CV of the delay = 1 / sqrt(n))", 1:3, 1:3) else
                             sprintf("Ntr%d - Weibull %d: n - 1 (shape b = (Ntr + 1)^0.543)", 1:3, 1:3), paste0("Ntr", 1:3)),
           stats::setNames(sprintf("Ktr%d - Weibull %d: rate (MTT = (Ntr + 1) / Ktr)", 1:3, 1:3), paste0("Ktr", 1:3)),
           stats::setNames(sprintf("Ka%d - first-order absorption rate of site %d", 1:3, 1:3), paste0("Ka", 1:3)),
           logitF1 = if (weib && ab$k == 3) "logitF1 - 1st cumulative logit = logit(F1)" else "logitF1 - fraction of site 1, logit domain (0 = 50 %)",
           dlogitF2 = "dlogitF2 - 2nd cumulative logit increment, logit(F1 + F2) - logit(F1) >= 0",
           stats::setNames(vapply(paste0("Tlag", 1:3), fm_tlag_label, ""), paste0("Tlag", 1:3)))
  doses <- sort(unique(obs$.dose)); tmax <- max(obs$.tad_nca, na.rm = TRUE) * 1.05
  sp <- fm_par_specs(pars, est, tmax, ntr_min = if (dly) 0 else -0.9)
  pred_df <- function(est) do.call(rbind, lapply(doses, function(d) {
    tg <- seq(0, tmax, length.out = 250)
    data.frame(dose = d, t = tg, p = fm_pred_abs(tg, d, est, ncmt, elim, abs, F0))
  }))
  code_of <- function(est) fm_mdl_lines(M2, est, ncmt, elim)
  bd <- getOption("pkwf.bridge_dir")
  if (!is.null(bd)) {
    # ---- app: one interactive "tune" question
    env <- .portable_env(c("fm_pred_abs", "fm_mdl_lines"),
                         list(M2 = M2, ncmt = ncmt, elim = elim, abs = abs, F0 = F0, doses = doses, tmax = tmax, est0 = est))
    pf <- function(par) { e <- est0; for (n in names(par)) e[[n]] <- par[[n]]
      do.call(rbind, lapply(doses, function(d) { tg <- seq(0, tmax, length.out = 250)
        data.frame(dose = d, t = tg, p = fm_pred_abs(tg, d, e, ncmt, elim, abs, F0)) })) }
    cf <- function(par) { e <- est0; for (n in names(par)) e[[n]] <- par[[n]]; fm_mdl_lines(M2, e, ncmt, elim) }
    environment(pf) <- env; environment(cf) <- env
    tf <- file.path(bd, sprintf("tune_%s.rds", tag))
    saveRDS(list(title = sprintf("Initial estimates - %s (%d compartment%s, %s elimination)", fm_abs_short(abs), ncmt,
                                 if (ncmt > 1) "s" else "", fm_elim_short(elim)),
                 params = data.frame(name = pars, label = unname(lab[pars]), value = vapply(pars, function(p) as.numeric(est[[p]]), 0),
                                     lin = sp[, "lin"] == 1, min = sp[, "min"], max = sp[, "max"], step = sp[, "step"],
                                     stringsAsFactors = FALSE),
                 obs = data.frame(id = paste(obs$.id, obs$.dose_no), dose = obs$.dose, t = obs$.tad_nca, y = obs$.y),
                 pred = pf, code = cf, yscale = yscale, resp = M2$resp), tf)
    .S3$tune <- tf
    on.exit(.S3$tune <- NULL, add = TRUE)     # ALWAYS cleared - also when you go Back from this question
    .S3$qkey <- paste0("tune: ", fm_abs_short(abs))
    ans <- .read_line(sprintf("Accept the initial estimates of the %s model [values]: ", fm_abs_short(abs)))
    .S3$tune <- NULL
    kv <- strsplit(strsplit(ans, ";", fixed = TRUE)[[1]], "=", fixed = TRUE)
    for (x in kv) if (length(x) == 2 && trimws(x[1]) %in% pars && is.finite(suppressWarnings(as.numeric(x[2])))) est[[trimws(x[1])]] <- as.numeric(x[2])
    cat("Accepted initial estimates:", paste(sprintf("%s = %s", pars, signif(vapply(pars, function(p) est[[p]], 0), 4)), collapse = ", "), "\n")
    return(est)
  }
  # ---- console: preview, then new values until accepted
  k <- 0L
  repeat {
    k <- k + 1L
    cat("\nInitial estimates of the", fm_abs_short(abs), "model:\n")
    for (p in pars) cat(sprintf("   %-44s = %s\n", lab[[p]], signif(est[[p]], 5)))
    cat("\nAbsorption part of the model code:\n"); cl <- code_of(est)
    cat(paste0("   ", grep("transit|delayInfCpt|Ktr|MDT|Dn[123]|Aabs|Atr|deriv\\(|MTT|Ntr|Ka|logit|F[123] =|Lag|tlag|dosepoint", cl, value = TRUE)), sep = "\n")
    if (weib && ab$k >= 2) { fr <- fm_weib_fracs(est$logitF1, if (ab$k == 3) est$dlogitF2 else NULL)
      cat("   fractions of the dose:", paste(sprintf("F%d = %.1f %%", seq_along(fr), 100 * fr), collapse = ", "), "\n") }
    if (requireNamespace("ggplot2", quietly = TRUE)) {
      pr <- pred_df(est); o <- data.frame(id = paste(obs$.id, obs$.dose_no), dose = obs$.dose, t = obs$.tad_nca, y = obs$.y)
      mn <- stats::aggregate(y ~ dose + t, data = transform(o, t = signif(t, 2)), FUN = mean)
      for (lg in c(FALSE, TRUE)[c(yscale %in% c("Linear", "Both"), yscale %in% c("Log", "Both"))]) {
        p <- ggplot2::ggplot() +
          ggplot2::geom_line(data = if (lg) o[o$y > 0, ] else o, ggplot2::aes(t, y, group = id), colour = "grey75", alpha = 0.6) +
          ggplot2::geom_point(data = if (lg) mn[mn$y > 0, ] else mn, ggplot2::aes(t, y), size = 2) +
          ggplot2::geom_line(data = if (lg) pr[pr$p > 0, ] else pr, ggplot2::aes(t, p), colour = "red", linewidth = 1.1) +
          ggplot2::facet_wrap(~ paste("dose", dose), scales = "free_y") + ggplot2::theme_bw(base_size = 11) +
          ggplot2::labs(title = paste0(fm_abs_short(abs), " - initial estimates", if (lg) " (log)" else ""), x = "Time after dose", y = M2$resp,
                        caption = "grey = individuals, black = observed mean, red = predicted typical profile")
        if (lg) p <- p + ggplot2::scale_y_log10()
        suppressMessages(suppressWarnings(ggplot2::ggsave(file.path(ctx$mdir, sprintf("preview_abs_%s_%02d%s.png", tag, k, if (lg) "_log" else "")),
                                                          p, width = 11, height = 5.5, dpi = 130)))
        suppressMessages(suppressWarnings(print(p)))
      }
      cat("   preview plot in", ctx$mdir, "\n")
    }
    if (ask_yn("Accept these initial estimates?", TRUE)) break
    cat("Enter the new values (Enter = keep):\n")
    for (p in pars) est[[p]] <- ask_number(paste0("  ", lab[[p]]), signif(est[[p]], 5),
                                           min = if (p %in% c("Ntr", "dlogitF2") || grepl("^Tlag", p)) 0 else if (grepl("^Ntr[0-9]", p)) -0.9 else if (p == "logitF1") -Inf else 1e-12)  }
  est
}
#<<< QC piece S09
#>>> QC piece S12: lines 2921-2978 of step3_make_mmdl_from_mdl.R

# observed first-dose profiles of one route, restricted to the chosen stratum when possible
fm_route_obs <- function(S, ob, rt, routes, st, src) {
  P <- nca_profiles(S, ob, rt, routes, TRUE)
  o <- P$obs
  if (is.null(o) || !nrow(o)) return(NULL)
  if (length(st)) {
    lab <- do.call(paste, c(lapply(st, function(s) paste(s, "=", o[[s]])), sep = ", "))
    if (any(lab == src)) { o <- o[lab == src, , drop = FALSE]; attr(o, "where") <- src } else attr(o, "where") <- "all strata"
  } else attr(o, "where") <- "all"
  o
}

fm_preview <- function(S, M, est, route_obs, yscale, out_dir, tag, elim = "linear") {
  elim <- fm_elim_of(elim)
  if (!requireNamespace("ggplot2", quietly = TRUE)) return(invisible(NULL))
  bin_t <- function(x) { u <- sort(unique(x)); g <- cumsum(c(TRUE, diff(u) > pmax(0.15 * u[-1], 1e-6)))
                         stats::ave(x, g[match(x, u)], FUN = stats::median) }
  obs_l <- list(); mean_l <- list(); pred_l <- list()
  for (nm in names(route_obs)) {
    o <- route_obs[[nm]]; if (is.null(o)) next
    ev <- !identical(nm, "A1")
    pan <- sprintf("%s  (%s, first dose, %s)", nm, if (ev) "absorption" else if (M$inf) "IV infusion" else "IV bolus", attr(o, "where"))
    o$.pan <- pan; o$.grp <- paste(o$.id, o$.dose_no); o$.xn <- bin_t(o$.tad_nca)
    obs_l[[nm]] <- o[, c(".pan", ".grp", ".tad_nca", ".y")]
    mm <- stats::aggregate(.y ~ .xn, data = o, FUN = function(v) c(m = mean(v), s = stats::sd(v)))
    mean_l[[nm]] <- data.frame(.pan = pan, .xn = mm$.xn, m = mm$.y[, "m"], s = mm$.y[, "s"])
    tg <- seq(0, max(o$.tad_nca) * 1.05, length.out = 300)
    key <- unique(o[, c(".id", ".dose_no", ".dose", ".dose_row")])
    durs <- if (M$inf && !ev) eda_num(S$data[[M$durcol]][key$.dose_row]) else rep(0, nrow(key))
    pr <- rowMeans(vapply(seq_len(nrow(key)), function(i)
      fm_pred(tg, key$.dose[i], durs[i], ev, est$V, est$Cl, est$Ka, if (M$bio) est$F else 1,
              elim, if (is.null(est$Vmax)) NA else est$Vmax, if (is.null(est$Km)) NA else est$Km), numeric(length(tg))))
    pred_l[[nm]] <- data.frame(.pan = pan, t = tg, p = pr)
  }
  if (!length(obs_l)) return(invisible(NULL))
  O <- do.call(rbind, obs_l); MN <- do.call(rbind, mean_l); PR <- do.call(rbind, pred_l)
  ttl <- sprintf("1-compartment (%s elimination), initial estimates: V = %s%s%s%s%s", fm_elim_short(elim), signif(est$V, 3),
                 if (elim != "mm") paste0(", Cl = ", signif(est$Cl, 3)) else "",
                 if (elim != "linear") paste0(", Vmax = ", signif(est$Vmax, 3), ", Km = ", signif(est$Km, 3)) else "",
                 if (!is.na(M$ev)) paste0(", Ka = ", signif(est$Ka, 3)) else "", if (M$bio) paste0(", bio = ", signif(est$F, 3)) else "")
  for (lg in c(FALSE, TRUE)[c(yscale %in% c("Linear", "Both"), yscale %in% c("Log", "Both"))]) {
    oo <- if (lg) O[O$.y > 0, ] else O; mm <- if (lg) MN[MN$m > 0, ] else MN; pp <- if (lg) PR[PR$p > 0, ] else PR
    p <- ggplot2::ggplot() +
      ggplot2::geom_line(data = oo, ggplot2::aes(.tad_nca, .y, group = .grp), colour = "grey75", alpha = 0.6) +
      ggplot2::geom_errorbar(data = mm, ggplot2::aes(.xn, ymin = pmax(m - s, if (lg) m / 10 else -Inf), ymax = m + s), width = 0) +
      ggplot2::geom_point(data = mm, ggplot2::aes(.xn, m), size = 2.2) +
      ggplot2::geom_line(data = pp, ggplot2::aes(t, p), colour = "red", linewidth = 1.1) +
      ggplot2::facet_wrap(~.pan, scales = "free") + ggplot2::theme_bw(base_size = 11) +
      ggplot2::labs(title = paste0(ttl, if (lg) "  (log)" else ""), x = "Time after dose", y = M$resp,
                    caption = "black = observed mean (SD), grey = individual profiles, red = predicted typical profile")
    if (lg) p <- p + ggplot2::scale_y_log10()
    suppressMessages(suppressWarnings(ggplot2::ggsave(file.path(out_dir, sprintf("preview_%s%s.png", tag, if (lg) "_log" else "")),
                                                      p, width = 5 + 4.5 * length(obs_l), height = 5.5, dpi = 130)))
    suppressMessages(suppressWarnings(print(p)))
  }
  invisible(NULL)
}
#<<< QC piece S12
#>>> QC piece S14: lines 3027-3184 of step3_make_mmdl_from_mdl.R

# Ka of an extravascular dose from the NCA: 1-compartment oral, tmax = ln(a/b)/(a - b) with b = lambda_z (slowest rate)
# -> a = the faster rate (uniroot, per profile; geometric mean). Usual case ka = a; FLIP-FLOP (ka < k, not identifiable
# without IV data): ka = lambda_z. Returns c(ka, ka_flipflop) or NULL. Used by the step-by-step model and the Model builder.
nca_ka_tmax <- function(tmax, lambda_z) {
  tm <- suppressWarnings(as.numeric(tmax)); lz <- suppressWarnings(as.numeric(lambda_z))
  if (!length(tm) || length(tm) != length(lz)) return(NULL)
  a <- mapply(function(t, b) { if (!is.finite(t) || !is.finite(b) || t <= 0 || b <= 0) return(NA_real_)
    t <- min(t, 0.98 / b)                                    # tmax >= 1/lambda_z is impossible for 1 compartment (noise / 2 compartments)
    tryCatch(stats::uniroot(function(x) log(x / b) / (x - b) - t, c(b * (1 + 1e-6), b * 1e4))$root, error = function(e) NA_real_) }, tm, lz)
  g <- function(v) { v <- v[is.finite(v) & v > 0]; if (length(v)) signif(exp(mean(log(v))), 4) else NA_real_ }
  r <- c(g(a), g(lz)); if (all(is.finite(r))) r else NULL }

# ---- CURVE STRIPPING (method of residuals): starting values of the peripheral compartments (V2, Cl2, V3, Cl3) ----
# The mean profile after the peak is a sum of exponentials. The slowest one is the straight line through the last points of
# log(concentration); it is subtracted, the residuals give the next one. Every division of the points into phases is tried
# (last phase >= 3 points, the others >= 2); the one closest to the data (log scale) is kept.
# C(t) = sum(B_i exp(-l_i t)) after a bolus -> V = D / sum(B); k21 (k31) = the zeros of the transfer function; k10, k12 (k13);
# Cl2 = k12 V, V2 = Cl2 / k21 (Cl3, V3 the same). ORAL: B_i = A_i (Ka - l_i) / Ka; infusion of length T: B_i = A_i l_i T / (exp(l_i T) - 1).
# Any value negative, zero, not finite or absurd (below 1 % or above 100 times V / Cl) -> ok = FALSE: the caller uses the backup rule (V2 = V3 = V, Cl2 = Cl3 = Cl).
fm_strip_peel <- function(t, y, nexp) {
  n <- length(t); best <- NULL; ln <- function(i, v) { f <- stats::lm.fit(cbind(1, t[i]), log(v)); unname(f$coefficients) }
  if (n < 2 * nexp + 1) return(NULL)
  sp <- if (nexp == 2) lapply(3:(n - 2), function(a) c(n - a, 0)) else
    unlist(lapply(3:(n - 4), function(a) lapply(2:(n - a - 2), function(b) c(n - a, n - a - b))), recursive = FALSE)
  for (s in sp) {                                          # points 1..s2 | s2+1..s1 | s1+1..n (fast | middle | slow)
    ends <- c(n, s[seq_len(nexp - 1)], 0); r <- y; A <- L <- numeric(0)
    for (j in seq_len(nexp)) { i <- (ends[j + 1] + 1):ends[j]; if (any(r[i] <= 0)) break
      cf <- ln(i, r[i]); if (!all(is.finite(cf)) || cf[2] >= 0) break
      A <- c(A, exp(cf[1])); L <- c(L, -cf[2]); r <- r - exp(cf[1] + cf[2] * t) }
    if (length(L) < nexp || any(diff(L) <= 0.2 * L[-nexp])) next              # each phase clearly faster than the one after it
    p <- colSums(A * exp(-outer(L, t))); sse <- sum((log(y) - log(p))^2)
    if (is.null(best) || sse < best$sse) best <- list(A = A, L = L, sse = sse) }
  best }
# t = time after the dose, y = mean concentration, dose = its dose; ka = absorption rate (NA = IV); tinf = infusion time
fm_strip <- function(t, y, dose, nper = 1, ka = NA, tinf = 0) {
  no <- function(w) list(ok = FALSE, why = w); w <- is.finite(t) & is.finite(y) & y > 0; t <- t[w]; y <- y[w]; o <- order(t); t <- t[o]; y <- y[o]
  if (length(t) < 5 || !is.finite(dose) || dose <= 0) return(no("fewer than 5 mean concentrations"))
  pk <- t[which.max(y)]; i <- if (is.finite(ka)) t > pk else t >= max(pk, tinf); nexp <- nper + 1
  if (sum(i) < 2 * nexp + 1) return(no(sprintf("%d points after the peak, %d needed", sum(i), 2 * nexp + 1)))
  b <- fm_strip_peel(t[i], y[i], nexp); if (is.null(b)) return(no(sprintf("no %d separate phases after the peak", nexp)))
  l <- b$L; B <- b$A
  if (is.finite(ka)) { if (any(ka <= l)) return(no("a phase as fast as the absorption")); B <- B * (ka - l) / ka }
  if (is.finite(tinf) && tinf > 0) B <- B * l * tinf / (exp(l * tinf) - 1)
  V <- dose / sum(B)
  if (nper == 1) k <- (B[1] * l[2] + B[2] * l[1]) / sum(B) else {
    p <- c(B[1] * l[2] * l[3] + B[2] * l[1] * l[3] + B[3] * l[1] * l[2], B[1] * (l[2] + l[3]) + B[2] * (l[1] + l[3]) + B[3] * (l[1] + l[2]), sum(B))
    k <- polyroot(p); if (any(abs(Im(k)) > 1e-6 * Mod(k))) return(no("complex rate constants")); k <- sort(-Re(k), decreasing = TRUE) }   # fast tissue first
  k10 <- prod(l) / prod(k)
  k1 <- if (nper == 1) sum(l) - k - k10 else vapply(1:2, function(j) -prod(l - k[j]) / ((k[3 - j] - k[j]) * k[j]), 0)
  v <- c(V = V, Cl = k10 * V); for (j in seq_len(nper)) v[paste0(c("V", "Cl"), j + 1)] <- c(k1[j] * V / k[j], k1[j] * V)
  if (!all(is.finite(v)) || any(v <= 0)) return(no(paste("negative or impossible:", paste(names(v)[!is.finite(v) | v <= 0], collapse = ", "))))
  rr <- c(v[grepl("^V.", names(v))] / v[["V"]], v[grepl("^Cl.", names(v))] / v[["Cl"]]); if (any(rr < 0.01 | rr > 100)) return(no("values out of proportion (noise)"))
  list(ok = TRUE, why = "", par = signif(v, 4), lambda = rev(l), rms = sqrt(b$sse / sum(i))) }
# 1 and 2 peripheral compartments of one mean profile -> c(V2, Cl2 [2 compartments], V2.3, Cl2.3, V3, Cl3 [3 compartments]); NA = not possible
fm_strip_all <- function(t, y, dose, ka = NA, tinf = 0) {
  a <- fm_strip(t, y, dose, 1, ka, tinf); b <- fm_strip(t, y, dose, 2, ka, tinf); g <- function(s, n) if (s$ok) s$par[[n]] else NA_real_
  structure(c(V2 = g(a, "V2"), Cl2 = g(a, "Cl2"), V2.3 = g(b, "V2"), Cl2.3 = g(b, "Cl2"), V3 = g(b, "V3"), Cl3 = g(b, "Cl3")),
            why = c(if (!a$ok) paste("V2, Cl2:", a$why), if (!b$ok) paste("V3, Cl3:", b$why)), fits = list(a, b)) }
# everything one stripping gave, one row of curve_stripping.csv (recomputed by QC_THIS_RUN.R): the volumes and clearances of the 2- and
# 3-compartment curve, the slopes (fast to slow, 1/h) and the distance to the mean profile (root mean square of the log differences)
fm_strip_row <- function(stratum, route, dose, ka, tlag, tinf, sp) { r <- data.frame(Stratum = stratum, Route = route, Dose = dose, Ka = ka, Tlag = tlag, Tinf = tinf, stringsAsFactors = FALSE)
  for (n in 2:3) { a <- attr(sp, "fits")[[n - 1L]]; ok <- isTRUE(a$ok)
    for (p in c("V", "Cl", "V2", "Cl2", if (n == 3) c("V3", "Cl3"))) r[[sprintf("%s_%dcmt", p, n)]] <- if (ok) a$par[[p]] else NA_real_
    r[[sprintf("Slopes_%dcmt", n)]] <- if (ok) paste(signif(a$lambda, 6), collapse = "; ") else ""; r[[sprintf("RMS_%dcmt", n)]] <- if (ok) signif(a$rms, 4) else NA_real_ }
  r$Note <- paste(attr(sp, "why"), collapse = "; "); r }
# files next to the fits for an independent check: curve_stripping.csv + mean_profiles.csv, and the script QC_THIS_RUN.R itself
fm_qc_files <- function(dir, strip = NULL, prof = NULL) try({
  if (!is.null(strip)) utils::write.csv(strip, file.path(dir, "curve_stripping.csv"), row.names = FALSE)
  if (!is.null(prof)) utils::write.csv(prof, file.path(dir, "mean_profiles.csv"), row.names = FALSE)
  q <- getOption("pkwf.qc_script", ""); if (length(q) == 1L && nzchar(q) && file.exists(q)) file.copy(q, file.path(dir, "QC_THIS_RUN.R"), overwrite = TRUE) }, silent = TRUE)
# initial_estimates.csv (step by step models): every starting value of a fit and where it comes from. m = the fitted model, e = the values it
# started from, ref = the model before it, rules = list(parameter = list(value, rule)) proposed by the app; another value = set by the user
fm_qc_start <- function(dir, m, e, ref = NULL, rules = list()) try({ f <- file.path(dir, "initial_estimates.csv"); lab <- fm_lab(m)
  ini <- utils::read.csv(file.path(m$fit_dir, "iniest.csv"), stringsAsFactors = FALSE); p <- intersect(sub("^tv", "", ini$parameter), names(e))
  eq <- function(a, b) length(a) == 1L && length(b) == 1L && isTRUE(abs(a - b) <= 1e-6 * abs(b))
  ru <- vapply(p, function(x) if (eq(e[[x]], rules[[x]][[1]])) rules[[x]][[2]] else if (!is.null(ref) && eq(e[[x]], ref$est[[x]])) paste("value of", fm_lab(ref)) else "set by the user", "")
  new <- data.frame(Model = lab, Parameter = p, Start = vapply(p, function(x) as.numeric(e[[x]]), 0), Rule = ru, stringsAsFactors = FALSE)
  old <- if (file.exists(f)) utils::read.csv(f, stringsAsFactors = FALSE); utils::write.csv(rbind(old[old$Model != lab, ], new), f, row.names = FALSE) }, silent = TRUE)
# structural_models.csv: the models fitted step by step, each with its likelihood ratio test (the choice is the user's)
fm_qc_models <- function(dir, models) try({ rf <- vapply(models, function(m) m$lrt$ref_fit %||% "", ""); fd <- vapply(models, function(m) m$fit_dir, ""); k <- match(rf, fd)
  g <- function(f, d) vapply(models, function(m) as.numeric(if (is.null(m$lrt)) d else f(m$lrt)), 0)
  x <- data.frame(Step = seq_along(models), Model = vapply(models, fm_lab, ""), `Compared with` = ifelse(is.na(k), "", vapply(models, fm_lab, "")[k]),
    Test = ifelse(is.na(k), "", "LRT"), NPar = vapply(models, function(m) as.numeric(m$npar), 0), `-2LL` = round(vapply(models, function(m) as.numeric(m$ofv), 0), 3), dOFV = round(-g(function(l) l$d, NA), 3),
    df = g(function(l) l$df, NA), p = signif(g(function(l) l$p, NA), 4), RetCode = NA, Decision = "chosen by the user", Fit = basename(fd), check.names = FALSE, stringsAsFactors = FALSE)
  utils::write.csv(x[!duplicated(x$Fit), ], file.path(dir, "structural_models.csv"), row.names = FALSE) }, silent = TRUE)
# starting value of a NEW peripheral compartment k (2, 3) of a model with ncmt compartments: c(V, Cl) from the stripping, or NULL
# (NULL = the backup rule). has2 = V2 and Cl2 already known (from a fit); then only V3 and Cl3 are taken.
fm_strip_get <- function(s, k, ncmt, has2 = FALSE) { if (is.null(s)) return(NULL)
  n <- if (k == 3) c("V3", "Cl3") else if (k == 2 && ncmt >= 3 && !has2 && is.finite(s["V3"])) c("V2.3", "Cl2.3") else c("V2", "Cl2")
  if (k == 3 && !is.finite(s["V3"])) return(NULL); v <- unname(s[n]); if (all(is.finite(v)) && all(v > 0)) stats::setNames(v, c("V", "Cl")) else NULL }
# mean profile of several subjects / doses: concentrations at the median dose, mean per time (times within 10 % together)
fm_strip_mean <- function(t, y, dose) { w <- is.finite(t) & is.finite(y) & is.finite(dose) & dose > 0 & t >= 0; t <- t[w]; y <- y[w]; dose <- dose[w]
  if (!length(t)) return(NULL); D <- stats::median(dose); y <- y * D / dose; u <- sort(unique(t)); g <- cumsum(c(TRUE, diff(u) > pmax(0.1 * u[-1], 1e-6)))[match(t, u)]
  list(t = unname(tapply(t, g, stats::median)), y = unname(tapply(y, g, mean)), dose = D) }
# the stripping of the step by step models: first-dose profiles of the IV dose point (else the oral one, with the starting Ka)
fm_strip_obs <- function(S, M, route_obs, ka) {
  nm <- if (!is.na(M$iv) && !is.null(route_obs[[M$iv]])) M$iv else if (!is.na(M$ev) && !is.null(route_obs[[M$ev]])) M$ev else return(NULL)
  o <- route_obs[[nm]]; p <- fm_strip_mean(o$.tad_nca, o$.y, o$.dose); if (is.null(p)) return(NULL); iv <- identical(nm, M$iv)
  ti <- if (iv && isTRUE(M$inf)) stats::median(eda_num(S$data[[M$durcol]][unique(o$.dose_row)]), na.rm = TRUE) else 0
  if (!iv && !is.finite(ka)) return(NULL)
  ti <- if (is.finite(ti)) ti else 0; ka <- if (iv) NA_real_ else ka; sp <- fm_strip_all(p$t, p$y, p$dose, ka, ti)
  structure(sp, row = fm_strip_row("NCA stratum", if (iv) "iv" else "oral", p$dose, ka, 0, ti, sp),
            prof = data.frame(Stratum = "NCA stratum", Dose = p$dose, Time = p$t, Mean = p$y, stringsAsFactors = FALSE)) }
# starting V and Cl of the peripheral compartment k of a k-compartment model: the stripping, else the backup rule
# V2 = V3 = V and Cl2 = Cl3 = Cl (V, Cl = the values the new model starts from)
fm_periph_init <- function(est, k, strip) { v <- fm_strip_get(strip, k, k, has2 = k == 3)
  if (!is.null(v)) return(list(V = v[["V"]], Cl = v[["Cl"]], how = "from curve stripping"))
  list(V = est$V, Cl = est$Cl, from = "", how = "= V, Cl: curve stripping not possible") }

# ---- PRE-FIT OF THE TRANSIT STATEMENT: Ntr, Ktr and Ka fitted to the mean first-dose profile just before the NLME fit, so the engine
#      starts near the solution. V, Cl (V2, Cl2 ...) keep the values of the model before. Only the SHAPE of the curve is used: the height of
#      each stratum is free (a wrong V or F does not move Ntr, Ktr, Ka) and Cl may move by a factor of 0.5 to 2 (a wrong slope neither);
#      that factor is not kept: the model starts from the Cl of the model before.
# typical curve after one oral dose of 1 at the times t: transit input = gamma density with Ntr + 1 stages of rate Ktr -> Aa -> (Ka) ->
# 1 - 3 compartments (sum of exponentials); each step of the time grid is solved exactly for its (constant) input
fm_transit_curve <- function(t, e, ngrid = 1500L) {
  k <- which(vapply(2:3, function(j) !is.null(e[[paste0("V", j)]]) && !is.null(e[[paste0("Cl", j)]]), TRUE)) + 1L; V <- e[["V"]]
  Vp <- vapply(k, function(j) as.numeric(e[[paste0("V", j)]]), 0); Qp <- vapply(k, function(j) as.numeric(e[[paste0("Cl", j)]]), 0)
  if (length(k)) { M <- diag(c(-(e[["Cl"]] + sum(Qp)) / V, -Qp / Vp)); M[1, -1] <- Qp / Vp; M[-1, 1] <- Qp / V
    g <- eigen(M); l <- -Re(g$values); w <- Re(g$vectors[1, ] * solve(g$vectors)[, 1]) } else { l <- e[["Cl"]] / V; w <- 1 }
  h <- max(t) / ngrid; x <- (0:ngrid) * h; m <- e[["Ntr"]] + 1; ka <- e[["Ka"]]
  rel <- diff(stats::pgamma(x, m, e[["Ktr"]]))                                               # dose released to Aa in each step
  one <- function(k, u) as.numeric(stats::filter(u * (1 - exp(-k * h)) / (k * h), exp(-k * h), method = "recursive"))   # amount at the end of each step
  aa <- one(ka, rel); abso <- pmax(rel - diff(c(0, aa)), 0)                                  # absorbed in each step
  y <- c(0, colSums(w * do.call(rbind, lapply(l, one, u = abso))) / V); stats::approx(x, y, t)$y }
# prof = data.frame(Stratum, Time, Mean); est = list(V, Cl, V2, Cl2 ..., Ka, Ntr, Ktr = the values of the rule). Distance = root mean square of
# log(mean + 1 % of the peak) - log(curve + 1 % of the peak), one free height per stratum.
fm_transit_dist <- function(prof, est) { r <- unlist(lapply(split(prof, prof$Stratum), function(p) {
  y <- p$Mean / max(p$Mean); f <- fm_transit_curve(p$Time, est); if (!all(is.finite(f)) || max(f) <= 0) return(rep(10, length(y)))
  d <- function(a) log(y + 0.01) - log(exp(a) * f / max(f) + 0.01); d(stats::optimize(function(a) sum(d(a)^2), c(-1.5, 1.5))$minimum) })); sqrt(mean(r^2)) }
# -> list(ok, par = c(Ntr, Ktr, Ka), clf = the factor on Cl, before, after, why); not ok = the values of the rule stay
fm_transit_prefit <- function(prof, est) {
  no <- function(w) list(ok = FALSE, why = w); need <- c("V", "Cl", "Ka", "Ntr", "Ktr"); v <- suppressWarnings(as.numeric(unlist(lapply(need, function(n) est[[n]] %||% NA))))
  if (length(v) != 5L || !all(is.finite(v)) || any(v[-4] <= 0) || v[4] < 0) return(no("no usable starting values"))
  if (!is.data.frame(prof)) return(no("no mean profile")); prof <- prof[is.finite(prof$Time) & is.finite(prof$Mean) & prof$Time > 0 & prof$Mean >= 0, ]
  prof <- do.call(rbind, Filter(function(p) nrow(p) >= 5 && max(p$Mean) > 0, split(prof, prof$Stratum))); if (is.null(prof)) return(no("fewer than 5 mean concentrations"))
  # q = log of the mean transit time MTT = (Ntr + 1) / Ktr, of the number of stages Ntr + 1, of Ka and of the factor on Cl
  un <- function(q) { e <- est; e$Ntr <- exp(q[2]) - 1; e$Ktr <- exp(q[2] - q[1]); e$Ka <- exp(q[3]); e$Cl <- est$Cl * exp(q[4]); e }
  lo <- c(log(0.5 * min(prof$Time)), log(1), log(1e-3), log(0.5)); hi <- c(log(max(prof$Time)), log(31), log(50), log(2))
  ob <- function(q) if (any(q < lo | q > hi)) 10 + sum(pmax(lo - q, 0) + pmax(q - hi, 0)) else tryCatch(fm_transit_dist(prof, un(q)), error = function(e) 10)
  q0 <- c(log((est$Ntr + 1) / est$Ktr), log(est$Ntr + 1), log(est$Ka), 0); b0 <- tryCatch(fm_transit_dist(prof, est), error = function(e) NA_real_); if (!is.finite(b0)) return(no("the curve cannot be computed"))
  best <- NULL; for (m in unique(c(q0[2], log(c(2, 5, 12))))) { q <- pmin(pmax(c(q0[1], m, q0[3], 0), lo + 1e-6), hi - 1e-6)
    r <- stats::optim(q, ob, control = list(maxit = 800, reltol = 1e-7)); if (is.null(best) || r$value < best$value) best <- r }
  best <- stats::optim(best$par, ob, control = list(maxit = 800, reltol = 1e-9)); e <- un(best$par); p <- c(Ntr = signif(e$Ntr, 4), Ktr = signif(e$Ktr, 4), Ka = signif(e$Ka, 4))
  cf <- signif(exp(best$par[4]), 4); a1 <- fm_transit_dist(prof, utils::modifyList(est, c(as.list(p), Cl = est$Cl * cf)))
  if (!is.finite(a1) || a1 >= b0) return(no("not closer to the mean profile than the rule"))
  if (best$par[1] < lo[1] + 0.01) return(no("the delay is too short for the sampling times"))
  if (any(best$par[1:3] > hi[1:3] - 0.01) || best$par[3] < lo[3] + 0.01) return(no("Ntr, Ktr or Ka at the edge of the possible values"))
  if (abs(best$par[4]) > log(2) - 0.01) return(no("the elimination of the model before does not follow the mean profile"))
  list(ok = TRUE, par = p, clf = cf, before = signif(b0, 4), after = signif(a1, 4), why = "", prof = prof) }
# transit_prefit.csv + transit_profile.csv: the values of the rule, those of the pre-fit and the mean profile (checked by QC_THIS_RUN.R)
fm_transit_qc <- function(dir, label, est, r) if (isTRUE(r$ok)) try({ p <- intersect(c("V", "Cl", "V2", "Cl2", "V3", "Cl3"), names(est))
  utils::write.csv(cbind(data.frame(Model = label), as.data.frame(lapply(est[p], as.numeric)), data.frame(Cl_factor = r$clf, Ntr_rule = est$Ntr, Ktr_rule = est$Ktr, Ka_rule = est$Ka,
    Ntr = r$par[["Ntr"]], Ktr = r$par[["Ktr"]], Ka = r$par[["Ka"]], Distance_rule = r$before, Distance = r$after)), file.path(dir, "transit_prefit.csv"), row.names = FALSE)
  utils::write.csv(r$prof[, c("Stratum", "Time", "Mean")], file.path(dir, "transit_profile.csv"), row.names = FALSE) }, silent = TRUE)
fm_transit_say <- function(est, r) cat(if (isTRUE(r$ok)) sprintf("Pre-fit on the mean profile: Ntr %s -> %s, Ktr %s -> %s, Ka %s -> %s (distance to the profile %s -> %s)\n",
  signif(est$Ntr, 4), r$par[["Ntr"]], signif(est$Ktr, 4), r$par[["Ktr"]], signif(est$Ka, 4), r$par[["Ka"]], r$before, r$after) else sprintf("Pre-fit on the mean profile not used (%s): the values of the rule stay\n", r$why))
#<<< QC piece S14
#>>> QC piece S18: lines 3844-3856 of step3_make_mmdl_from_mdl.R

# ---- sliders for EDITED code: the curve is drawn by the NLME engine (any model) ---------------------------
# fixef lines of a model block -> data.frame(name, lower, value, upper, freeze)
fm_fixefs <- function(l) {
  l <- sub("#.*$", "", l)
  pat <- "fixef\\(\\s*([A-Za-z_][A-Za-z0-9_]*)\\s*(\\(\\s*freeze\\s*\\))?\\s*=\\s*c\\(([^,()]*),([^,()]*),([^,()]*)\\)\\s*\\)"
  m <- regmatches(l, gregexpr(pat, l, perl = TRUE)); m <- unlist(m)
  if (!length(m)) return(data.frame(name = character(0), lower = numeric(0), value = numeric(0), upper = numeric(0), freeze = logical(0)))
  p <- regmatches(m, regexec(pat, m, perl = TRUE))
  num <- function(x) suppressWarnings(as.numeric(trimws(x)))
  data.frame(name = vapply(p, `[`, "", 2), lower = num(vapply(p, `[`, "", 4)), value = num(vapply(p, `[`, "", 5)),
             upper = num(vapply(p, `[`, "", 6)), freeze = nzchar(vapply(p, `[`, "", 3)), stringsAsFactors = FALSE)
}
#<<< QC piece S18
#>>> QC piece S20: lines 4060-5047 of step3_make_mmdl_from_mdl.R

# set the initial value of the fixefs named in par (named numeric / list) in a model text
fm_set_fixefs <- function(l, par) {
  for (nm in names(par)) {
    pat <- sprintf("fixef\\(\\s*%s\\s*=\\s*c\\(([^,()]*),([^,()]*),([^,()]*)\\)\\s*\\)", nm)
    l <- sub(pat, sprintf("fixef(%s = c(\\1, %s, \\3))", nm, fm_fmt(as.numeric(par[[nm]]))), l, perl = TRUE)
  }
  l
}
# slider settings of a fixef: log scale (value / 20 .. x 20) for a positive value without a negative bound,
# else linear (logit, Ntr, effects ...); always inside the bounds of the code
fm_slider_spec <- function(v, lo, hi, nm) {
  lin <- !is.finite(v) || v <= 0 || grepl("logit|Ntr", nm) || (is.finite(lo) && lo < 0)
  if (lin) { w <- max(5, 3 * abs(v)); a <- v - w; b <- v + w
    if (is.finite(lo)) a <- max(a, lo); if (is.finite(hi)) b <- min(b, hi)
    return(c(lin = 1, min = signif(a, 3), max = signif(b, 3), step = signif((b - a) / 400, 2))) }
  a <- v / 20; b <- v * 20; if (is.finite(lo) && lo > 0) a <- max(a, lo); if (is.finite(hi)) b <- min(b, hi)
  c(lin = 0, min = round(log10(a), 3), max = round(log10(b), 3), step = 0.002)
}
# typical prediction (PRED) of a model at the given fixef values: NLME engine, 0 iterations, 1 core.
# Runs in the APP process (portable); returns data.frame(dose, t, p) = mean PRED per dose group and time
fm_engine_preview <- function(par, tmpl, data_file, wroot) {
  dir.create(wroot, showWarnings = FALSE, recursive = TRUE)
  k <- 1L; while (dir.exists(file.path(wroot, sprintf("p%03d", k)))) k <- k + 1L
  wd <- file.path(wroot, sprintf("p%03d", k)); dir.create(wd)
  l <- tmpl; i1 <- which(l == "##MODEL")[1]; j <- grep("^##", l); i2 <- j[j > i1][1]; if (is.na(i2)) i2 <- length(l) + 1L
  l[(i1 + 1L):(i2 - 1L)] <- fm_set_fixefs(l[(i1 + 1L):(i2 - 1L)], par)
  l <- l[seq_len(i2 - 1L)]                                                   # drop ESTARGS / SIMARGS / TABLES
  l <- sub("^##DATA .*$", paste0("##DATA ", basename(data_file)), l)
  ode <- regmatches(paste(tmpl, collapse = " "), regexpr("ODE=[A-Za-z]+", paste(tmpl, collapse = " ")))
  l <- c(l, "", "##ESTARGS", paste("sort=FALSE method=FOCE-ELS numIterations=0 stdErr=None", if (length(ode)) ode else "ODE=DVERK"), "")
  file.copy(data_file, wd); mf <- file.path(wd, "preview.mmdl"); writeLines(l, mf)
  hj <- file.path(wd, "host.json")
  writeLines(c("{", '  "profile_name": "local",', '  "hostname": "localhost",', '  "os": "Windows",', '  "parallel_mode": "None",', '  "cores_number": "1"', "}"), hj)
  owd <- setwd(wd); on.exit(setwd(owd), add = TRUE)
  utils::capture.output(suppressMessages(try(Certara.RsNLME::run_metamodel(mf, nlme_hostPath = hj), silent = TRUE)))
  fd <- list.dirs(wd, recursive = FALSE); fd <- fd[file.exists(file.path(fd, "residuals.csv"))][1]
  if (is.na(fd)) {
    ef <- list.files(wd, "^err[0-9]*\\.txt$|compilelog\\.txt$", recursive = TRUE, full.names = TRUE)
    msg <- unique(unlist(lapply(ef, readLines, warn = FALSE))); stop(paste(c("the engine gave no prediction:", utils::head(msg[nzchar(msg)], 4)), collapse = "\n"))
  }
  r <- utils::read.csv(file.path(fd, "residuals.csv")); d <- tryCatch(utils::read.csv(file.path(fd, "doses.csv")), error = function(e) NULL)
  # every response (ObsName) is kept: column resp; the observed data of the run go along (attribute "obs")
  rs <- if ("ObsName" %in% names(r)) as.character(r$ObsName) else "obs"
  t <- if ("TAD" %in% names(r) && any(is.finite(r$TAD))) r$TAD else r$IVAR
  dl <- if (!is.null(d) && nrow(d)) { d1 <- d[!duplicated(d$ID), ]; stats::setNames(d1$amt, d1$ID) } else NULL
  dose <- if (!is.null(dl)) unname(dl[as.character(r$ID)]) else rep(1, nrow(r))
  dose[is.na(dose)] <- 0
  out <- stats::aggregate(p ~ resp + dose + t, data = data.frame(resp = rs, dose = dose, t = signif(t, 4), p = r$PRED), FUN = mean)
  out <- out[order(out$resp, out$dose, out$t), ]
  attr(out, "obs") <- data.frame(id = as.character(r$ID), dose = dose, t = t, y = r$DV, resp = rs, stringsAsFactors = FALSE)
  attr(out, "rows") <- data.frame(ID = r$ID, IVAR = r$IVAR, resp = rs, PRED = r$PRED, stringsAsFactors = FALSE)   # to check the fast R curve
  out
}
# ---- FAST curve of a PML model in R (typical values, eta = 0), so the curve follows the sliders LIVE --------------
# Reads the PML text: assignments, deriv, sequence{} initial values, dosepoint (tlag, bioavail, duration, rate,
# doafter resets), stparm, fixef, error / observe (epsilon = 0), covariates (first value per subject).
# Anything else (closed forms, delay(), LL(), ...) -> stop() -> the NLME engine draws the curve.
# Self-contained (base R only): its closures are saved for the app process.
# Returns list(curve = function(par) -> data.frame(resp, dose, t, p) + attr "obs", check = function(rows) -> max % diff)
# strat: a dataset column -> one panel per (dosing group x value of that column); the value may change with time
# (e.g. OCC: each occasion its own panel, time since the first dose of that occasion); a continuous column
# (more than 6 values) is cut in 3 groups (tertiles)
# PML (C-like) expression -> R for the fast curve: cond ? a : b -> ifelse(cond, a, b) (any nesting, inside parentheses too;
# vectorized, so the band of simulated subjects works), && -> &, || -> | (vectorized). C precedence: the ternary is the lowest
# operator, right-associative: x > 0 ? 1 : y > 0 ? 2 : 3 = ifelse(x > 0, 1, ifelse(y > 0, 2, 3)); c ? a : b + 1 -> else = b + 1.
fm_pml_to_r <- function(s) {
  tern <- function(s) { if (!grepl("?", s, fixed = TRUE)) return(s)
    ch <- strsplit(s, "")[[1]]; n <- length(ch); op <- c("(", "[", "{"); cl <- c(")", "]", "}"); d <- 0L; q <- 0L
    for (i in seq_len(n)) { if (ch[i] %in% op) d <- d + 1L else if (ch[i] %in% cl) d <- d - 1L else if (ch[i] == "?" && d == 0L) { q <- i; break } }
    pc <- function(a, b) if (b >= a) paste(ch[a:b], collapse = "") else ""
    if (q > 0L) { d <- 0L; k <- 0L; cp <- 0L                         # the ':' of this '?' (skipping nested ? : pairs)
      for (i in seq.int(q + 1L, length.out = max(0L, n - q))) { c1 <- ch[i]
        if (c1 %in% op) d <- d + 1L else if (c1 %in% cl) d <- d - 1L
        else if (d == 0L && c1 == "?") k <- k + 1L else if (d == 0L && c1 == ":") { if (k == 0L) { cp <- i; break } else k <- k - 1L } }
      if (!cp) stop("'?' without its ':' in: ", s, call. = FALSE)
      return(sprintf("ifelse(%s, %s, %s)", trimws(tern(pc(1L, q - 1L))), trimws(tern(pc(q + 1L, cp - 1L))), trimws(tern(pc(cp + 1L, n))))) }
    out <- character(0); i <- 1L                                    # no ternary at this level: look inside the parentheses
    while (i <= n) { if (ch[i] == "(") { d <- 1L; j <- i + 1L
        while (j <= n && d > 0L) { if (ch[j] == "(") d <- d + 1L else if (ch[j] == ")") d <- d - 1L; j <- j + 1L }
        out <- c(out, "(", tern(pc(i + 1L, j - 2L)), ")"); i <- j } else { out <- c(out, ch[i]); i <- i + 1L } }
    paste(out, collapse = "") }
  if (is.null(s) || !length(s)) return(s)
  vapply(s, function(x) if (is.na(x)) x else gsub("||", "|", gsub("&&", "&", tern(x), fixed = TRUE), fixed = TRUE), "", USE.NAMES = FALSE)
}
fm_fast_sim <- function(model, map, data, max_groups = 12L, ngrid = 250L, strat = NULL) {
  stp <- function(...) stop(paste0(...), call. = FALSE)
  x <- paste(model, collapse = "\n"); x <- gsub("/\\*.*?\\*/", " ", x, perl = TRUE); x <- gsub("(#|//)[^\n]*", "", x)
  i1 <- regexpr("\\{", x)[1]; i2 <- max(gregexpr("\\}", x)[[1]]); if (i1 < 0 || i2 <= i1) stp("no model block")
  ch <- strsplit(substr(x, i1 + 1L, i2 - 1L), "")[[1]]; st <- character(0); cur <- character(0); dp <- 0L; db <- 0L
  for (c1 in ch) {
    if (c1 == "(") dp <- dp + 1L else if (c1 == ")") dp <- dp - 1L else if (c1 == "{") db <- db + 1L else if (c1 == "}") db <- db - 1L
    if ((c1 == "\n" || c1 == ";") && dp == 0L && db == 0L) { st <- c(st, paste(cur, collapse = "")); cur <- character(0) } else cur <- c(cur, c1) }
  st <- trimws(c(st, paste(cur, collapse = ""))); st <- st[nzchar(st)]
  splitc <- function(s) { cc <- strsplit(s, "")[[1]]; out <- character(0); cu <- character(0); d <- 0L
    for (c1 in cc) { if (c1 %in% c("(", "{")) d <- d + 1L; if (c1 %in% c(")", "}")) d <- d - 1L
      if (c1 == "," && d == 0L) { out <- c(out, paste(cu, collapse = "")); cu <- character(0) } else cu <- c(cu, c1) }
    trimws(c(out, paste(cu, collapse = ""))) }
  inner <- function(s) sub("^[A-Za-z_][A-Za-z0-9_]*\\s*\\((.*)\\)\\s*$", "\\1", s)
  eqs <- function(s) { m <- regexpr("(?<![=<>!])=(?!=)", s, perl = TRUE)[1]; if (m < 0) stp("no '=' in: ", s)
    c(trimws(substr(s, 1L, m - 1L)), trimws(gsub("\\s+", " ", substr(s, m + 1L, nchar(s))))) }
  fixfz <- character(0); der <- list(); defs <- list(); stparm <- list(); fixv <- list(); epsn <- character(0); obs <- list(); covs <- character(0)
  dose <- list(); init <- list(); ranef_txt <- character(0)
  # COUNT responses: cnt[[obs]] = the cumulative-hazard state restarted at 0 after each count observation of the subject
  # (count(): a hidden state cumhaz__<obs> with deriv = the hazard; LL(): the state of lpois / lnegbin and its doafter reset);
  # the prediction = the expected count of the interval (x (1 - zprob) when zero-inflated), shown at the count times only
  cnt <- list()
  # CATEGORICAL responses (multi(obs, ilogit, L1, ..., LK) or the LL form with P_k = ilogit(L_k)): shown in the LOGIT domain,
  # one pseudo-response per cumulative logit "obs: logit P(>= k)" (prediction = L_k of the typical subject); the data =
  # the empirical (corrected) logits of each stratum x time, ln((y + 0.5) / (n - y + 0.5)), y = number of level >= k
  catr <- list(); fixlo <- list(); fixhi <- list()
  cat_nm <- function(o, k, K) sprintf("%s: logit P(%s %d)", o, if (k < K) ">=" else "=", k)
  # TIME-TO-EVENT responses (event(obs, hazard) or the LL form with deriv(cumhaz = hazard)): one pseudo-response
  # "obs: survival S(t)" = exp(- cumulative hazard since time 0) (FIRST event: never restarted); the prediction shown is the
  # POPULATION survival (mean of exp(-H) over simulated subjects when the model has random effects); the data = the
  # Kaplan-Meier of the first event of each stratum (event = the first record with a code other than 0)
  tte <- list(); tte_nm <- function(o) sprintf("%s: survival S(t)", o)
  # continuous-time MARKOV process (the builder's fit form): LL(O, log((O == c1) * S1 + (O == c2) * S2 ...), doafter = {S1 = (ONow == c1); ...})
  # -> mkv = list(o, codes, states); not a curve: observed vs predicted transition proportions P(j | i, interval) (mk_cells)
  mkv <- NULL
  # DISTRIBUTED DELAY delayInfCpt(A, MeanDelayTime, ParamRelatedToShape, out = ..., dist = Gamma | Weibull | InverseGaussian):
  # the dose does not arrive as a bolus but spread over time. The exact input rate into A at time t is
  # sum over the past doses of amount x f(t - t_dose), f = the density of the delay (mean = MeanDelayTime, shape n =
  # ParamRelatedToShape + 1 for Gamma / Weibull, = ParamRelatedToShape for InverseGaussian, where lambda = n x mean).
  # So the curve keeps deriv(A) = that input + the out = ... part, and the doses of A become delayed inputs (see sim()).
  # transit(A, MTT, Ntr, max = , out = ): Ntr + 1 stages at the rate (Ntr + 1) / MTT = the Gamma delay of mean MTT, shape Ntr + 1.
  dlyc <- list()
  for (s in st) {
    kw <- if (grepl("^[A-Za-z_][A-Za-z0-9_]*\\s*\\(", s)) sub("\\s*\\(.*$", "", s) else if (grepl("^sequence\\s*\\{", s)) "sequence" else ""
    if (kw == "deriv") { a <- eqs(inner(s)); der[[a[1]]] <- a[2] }
    # urinecpt(A0 = rate): a cumulative (urine) compartment = deriv(A0 = rate) for the curve (its options are ignored)
    else if (kw == "urinecpt") { a <- eqs(splitc(inner(s))[1]); der[[a[1]]] <- a[2] }
    else if (kw == "delayInfCpt") { p <- splitc(inner(s))
      if (length(p) < 3) stp("delayInfCpt needs the compartment, the mean delay time and the shape parameter")
      cm <- p[1]; dsx <- "Gamma"; outx <- "0"
      for (q in p[-(1:3)]) { a <- eqs(q)
        if (a[1] == "dist") dsx <- gsub("[\"' ]", "", a[2])
        else if (a[1] == "out") outx <- a[2]
        else stp("delayInfCpt option ", a[1], ": drawn by the NLME engine") }
      if (!dsx %in% c("Gamma", "Weibull", "InverseGaussian")) stp("delayInfCpt dist ", dsx, ": not supported by the fast curve")
      dlyc[[cm]] <- list(mdt = p[2], sh = p[3], dist = dsx)
      der[[cm]] <- sprintf("fm_dly_in__(t, dly_t__%s, dly_a__%s, (%s), (%s), \"%s\") + (%s)", cm, cm, p[2], p[3], dsx, outx) }
    else if (kw == "transit") { p <- splitc(inner(s))
      if (length(p) < 3) stp("transit needs the compartment, the mean transit time and the number of stages")
      cm <- p[1]; outx <- "0"
      for (q in p[-(1:3)]) { a <- eqs(q); if (a[1] == "out") outx <- a[2] else if (a[1] != "max") stp("transit option ", a[1], ": drawn by the NLME engine") }
      dlyc[[cm]] <- list(mdt = p[2], sh = p[3], dist = "Gamma")
      der[[cm]] <- sprintf("fm_dly_in__(t, dly_t__%s, dly_a__%s, (%s), (%s), \"Gamma\") + (%s)", cm, cm, p[2], p[3], outx) }
    else if (kw %in% c("dosepoint", "dosepoint1")) { p <- splitc(inner(s)); o <- list(cmt = p[1])
      for (q in p[-1]) { a <- eqs(q)
        if (a[1] %in% c("idosevar", "infdosevar", "infratevar", "dosevar")) next      # names of the dose variables (Phoenix): no effect on the curve
        if (!a[1] %in% c("tlag", "bioavail", "duration", "rate", "doafter")) stp("dosepoint option ", a[1]); o[[a[1]]] <- a[2] }
      dose[[length(dose) + 1L]] <- o }
    else if (kw == "stparm") for (q in splitc(inner(s))) { a <- eqs(q); stparm[[a[1]]] <- a[2] }
    else if (kw == "fixef") for (q in splitc(inner(s))) { a <- eqs(q); n <- sub("\\s*\\(.*$", "", a[1]); v <- a[2]
      if (grepl("^c\\s*\\(", v)) { pp <- splitc(inner(v)); v <- if (length(pp) == 3) pp[2] else pp[1]
        if (length(pp) == 3) { fixlo[[n]] <- suppressWarnings(as.numeric(pp[1])); fixhi[[n]] <- suppressWarnings(as.numeric(pp[3])) } }
      if (grepl("\\(\\s*freeze\\s*\\)", a[1])) fixfz <- c(fixfz, n)           # frozen: never fitted by the fast fits
      fixv[[n]] <- suppressWarnings(as.numeric(v)) }
    else if (kw == "error") for (q in splitc(inner(s))) epsn <- c(epsn, sub("\\s*\\(.*$", "", eqs(q)[1]))
    else if (kw == "observe") { p <- splitc(inner(s)); a <- eqs(p[1]); obs[[a[1]]] <- a[2]
      if (any(grepl("^(dobefore|doafter)\\s*=", p[-1]))) stp("observe() with dobefore / doafter code: drawn by the NLME engine") }
    else if (kw %in% c("covariate", "fcovariate", "interpolate")) covs <- c(covs, gsub("[()* ]", "", splitc(inner(s))))
    else if (kw == "ranef") ranef_txt <- c(ranef_txt, inner(s))
    else if (kw == "sequence") { b <- sub("^sequence\\s*\\{(.*)\\}\\s*$", "\\1", s)
      if (grepl("(^|[^A-Za-z0-9_])(sleep|while|if|for)\\s*\\(", b)) stp("a procedure block (sequence with sleep / if / while): drawn by the NLME engine")
      for (q in trimws(unlist(strsplit(b, "[;\n]")))) if (nzchar(q)) { a <- eqs(q); init[[a[1]]] <- a[2] } }
    else if (kw == "" && grepl("^[A-Za-z_][A-Za-z0-9_]*\\s*=[^=]", s)) { a <- eqs(s); defs[[a[1]]] <- a[2] }
    else if (kw %in% c("double", "real")) next
    else if (kw == "count") { p <- splitc(inner(s)); o <- p[1]; cs <- paste0("cumhaz__", o); der[[cs]] <- p[2]; zp <- NULL
      nores <- FALSE
      for (q in p[-(1:2)]) { if (identical(trimws(q), "noreset")) { nores <- TRUE; next }; a <- eqs(q); if (a[1] == "zprob") zp <- a[2] }
      # noreset: the cumulative count since time 0 (the state is never restarted; the curve still shows the count times)
      obs[[o]] <- if (is.null(zp)) cs else sprintf("(1 - (%s)) * %s", zp, cs); cnt[[o]] <- if (nores) paste0("noreset:", cs) else cs }
    else if (kw == "event") { p <- splitc(inner(s)); o <- p[1]; cs <- paste0("cumhaz__", o); der[[cs]] <- p[2]   # options (dropout, interval) ignored
      nm <- tte_nm(o); obs[[nm]] <- sprintf("exp(-%s)", cs); tte[[nm]] <- list(o = o, st = cs) }
    else if (kw == "LL" && grepl(sprintf("\\(\\s*%s\\s*==\\s*1\\s*\\)\\s*\\*\\s*\\(\\s*log\\s*\\(", splitc(inner(s))[1]), splitc(inner(s))[2])) {
      # time-to-event LL form: (obs == 1) * (log(hazard ...) - cumhaz) + (obs == 0) * (- cumhaz) + ...  -> the cumulative-hazard state
      p <- splitc(inner(s)); o <- p[1]
      m1 <- regmatches(p[2], regexec(sprintf("\\(\\s*%s\\s*==\\s*0\\s*\\)\\s*\\*\\s*\\(\\s*-\\s*([A-Za-z_][A-Za-z0-9_]*)\\s*\\)", o), p[2]))[[1]]
      if (!length(m1)) stp("time-to-event LL() not understood by the fast curve")
      nm <- tte_nm(o); obs[[nm]] <- sprintf("exp(-%s)", m1[2]); tte[[nm]] <- list(o = o, st = m1[2]) }
    # (the first visit adds nothing when the start state is the observed one: (seen_O == 1 ? log(...) : 0))
    else if (kw == "LL" && length(p_ <- sub("^\\(\\s*seen_\\w+\\s*==\\s*1\\s*\\?\\s*(log\\s*\\(.*\\))\\s*:\\s*0\\s*\\)$", "\\1", splitc(inner(s)))) >= 3 && grepl(sprintf("^log\\s*\\(\\s*\\(\\s*%s\\s*==", p_[1]), p_[2]) &&
             any(grepl("^doafter\\s*=.*==", p_[-(1:2)]))) {
      o <- p_[1]; mm <- regmatches(p_[2], gregexpr(sprintf("\\(\\s*%s\\s*==\\s*(-?[0-9.]+)\\s*\\)\\s*\\*\\s*([A-Za-z_][A-Za-z0-9_]*)", o), p_[2]))[[1]]
      if (length(mm) < 2) stp("Markov LL() not understood by the fast curve")
      mkv <- list(o = o, codes = sub(sprintf("^\\(\\s*%s\\s*==\\s*(-?[0-9.]+).*$", o), "\\1", mm), states = sub("^.*\\*\\s*([A-Za-z_][A-Za-z0-9_]*)$", "\\1", mm)) }
    else if (kw == "multi") { p <- splitc(inner(s)); o <- p[1]; L <- p[-(1:2)]; L <- L[!grepl("^[A-Za-z_]+\\s*=[^=]", L)]
      if (!grepl("logit", p[2])) stp("multi() with the link ", p[2], ": only ilogit in the fast curve")
      K <- length(L); for (k in seq_len(K)) { nm <- cat_nm(o, k, K); obs[[nm]] <- L[k]; catr[[nm]] <- list(o = o, k = k, K = K) } }
    else if (kw == "LL" && grepl(sprintf("\\(\\s*%s\\s*==\\s*0\\s*\\)", splitc(inner(s))[1]), splitc(inner(s))[2])) {
      # categorical LL form: (obs == 0) * (1 - P1) + (obs == 1) * (P1 - P2) + ... + (obs == K) * PK  -> P_k = P(obs >= k)
      p <- splitc(inner(s)); o <- p[1]; ll <- p[2]; Pk <- character(0)
      for (k in 1:30) { m1 <- regmatches(ll, regexec(sprintf("\\(\\s*%s\\s*==\\s*%d\\s*\\)\\s*\\*\\s*\\(?\\s*([A-Za-z_][A-Za-z0-9_]*)", o, k), ll))[[1]]
        if (!length(m1)) break; Pk <- c(Pk, m1[2]) }
      if (!length(Pk)) stp("categorical LL() not understood by the fast curve")
      K <- length(Pk); for (k in seq_len(K)) { nm <- cat_nm(o, k, K); obs[[nm]] <- sprintf("logit(%s)", Pk[k]); catr[[nm]] <- list(o = o, k = k, K = K) } }
    else if (kw == "LL") { p <- splitc(inner(s)); o <- p[1]; ll <- p[2]
      m1 <- regmatches(ll, regexec("\\b(lpois|lnegbin)\\s*\\(\\s*([^,]+),", ll))[[1]]
      if (!length(m1)) stp("LL() other than lpois / lnegbin: not supported by the fast curve")
      mu <- trimws(m1[3]); zp <- regmatches(ll, regexec("^log\\s*\\(\\s*([A-Za-z_][A-Za-z0-9_]*)\\s*\\*\\s*\\(", ll))[[1]]
      obs[[o]] <- if (length(zp)) sprintf("(1 - %s) * (%s)", zp[2], mu) else mu
      rs <- ""; for (q in p[-(1:2)]) { a <- eqs(q); if (a[1] == "doafter") rs <- sub("^\\{\\s*([A-Za-z_][A-Za-z0-9_]*)\\s*=.*$", "\\1", a[2]) }
      cnt[[o]] <- rs }
    else stp("statement not supported by the fast curve: ", substr(s, 1, 40))
  }
  # categorical-only model without compartments and doses (IRT with a disease progression in time only): one dummy state
  if (!length(der) && !length(dose) && length(obs) && length(catr) && all(names(obs) %in% names(catr))) der[["zz_none"]] <- "0"
  # (no dosepoint is fine for a categorical, time-to-event, count or Markov response driven by a covariate or by time only)
  if (!length(der) || (!length(obs) && is.null(mkv)) || (!length(dose) && !length(catr) && !length(tte) && !length(cnt) && is.null(mkv))) stp("needs deriv, observe and dosepoint")
  if (!is.null(mkv) && !all(mkv$states %in% names(der))) stp("Markov states without deriv: ", paste(setdiff(mkv$states, names(der)), collapse = ", "))
  # PML conditional expressions (cond ? a : b, &&, ||) -> R (ifelse, &, |)
  tr <- function(L) lapply(L, fm_pml_to_r)
  der <- tr(der); defs <- tr(defs); stparm <- tr(stparm); obs <- tr(obs); init <- tr(init)
  dose <- lapply(dose, function(o) { for (k in setdiff(names(o), "cmt")) o[[k]] <- fm_pml_to_r(o[[k]]); o })
  allx <- c(unlist(der), unlist(defs), unlist(stparm), unlist(obs), unlist(init), unlist(lapply(dose, unlist)))
  if (any(grepl("\\?|\\bsleep\\b|\\btransit\\b|\\bdelay|\\bLL\\b|\\bcfMicro|\\bcfMacro", allx))) stp("construct not supported by the fast curve")
  ids <- function(e) { tk <- regmatches(e, gregexpr("[A-Za-z_][A-Za-z0-9_.]*\\s*\\(?", e))[[1]]; unique(trimws(tk[!grepl("\\($", tk)])) }
  topo <- function(L, known) { out <- character(0); left <- names(L)
    for (k in seq_len(length(L) + 1L)) { ok <- left[vapply(left, function(n) all(intersect(ids(L[[n]]), setdiff(names(L), n)) %in% out), TRUE)]
      out <- c(out, ok); left <- setdiff(left, ok); if (!length(left)) break }
    if (length(left)) stp("circular definitions: ", paste(left, collapse = ", ")); out }
  states <- names(der)
  # dose doafter code: only resets of states are applied by the fast curve; anything else (real variables) -> the engine
  for (d in dose) if (!is.null(d$doafter)) for (q in trimws(unlist(strsplit(sub("^\\{(.*)\\}$", "\\1", d$doafter), "[;,\n]")))) if (nzchar(q))
    if (!eqs(q)[1] %in% states) stp("doafter code setting ", eqs(q)[1], " (not a state): drawn by the NLME engine")
  # mapping (model name = dataset column) and the per-subject data
  mp <- do.call(rbind, lapply(strsplit(map, "=", fixed = TRUE), function(z) data.frame(m = trimws(z[1]), col = trimws(z[2]), stringsAsFactors = FALSE)))
  mcol <- function(n) { k <- mp$col[mp$m == n]; if (length(k)) k[1] else NA_character_ }
  ocol <- function(o) if (!is.null(catr[[o]])) mcol(catr[[o]]$o) else if (!is.null(tte[[o]])) mcol(tte[[o]]$o) else mcol(o)   # pseudo-responses read their column
  idc <- mcol("id"); tc <- mcol("time"); if (is.na(idc) || is.na(tc) || !all(c(idc, tc) %in% names(data))) stp("id / time not mapped")
  for (d in dose) if (is.na(mcol(d$cmt)) || !mcol(d$cmt) %in% names(data)) stp("dose point ", d$cmt, " not mapped")
  lmp <- tolower(mp$m)
  if (any(lmp %in% c("ss", "reset"))) stp("steady state / reset not supported by the fast curve")
  if (any(lmp %in% c("addl", "ii"))) {        # ADDL / II: the additional doses written out as dose rows (same curve as the engine)
    nm_ <- function(v) suppressWarnings(as.numeric(as.character(v)))
    ac <- mcol(mp$m[lmp == "addl"][1]); ic <- mcol(mp$m[lmp == "ii"][1])
    if (is.na(ac) || is.na(ic) || !all(c(ac, ic) %in% names(data))) stp("ADDL needs II (dosing interval) mapped")
    nA <- nm_(data[[ac]]); nI <- nm_(data[[ic]]); w <- which(is.finite(nA) & nA > 0 & is.finite(nI) & nI > 0)
    if (length(w)) { if (sum(nA[w]) > 2e5) stp("too many additional doses for the fast curve")
      ex <- data[rep(w, nA[w]), , drop = FALSE]; k <- unlist(lapply(nA[w], seq_len))
      ex[[tc]] <- nm_(ex[[tc]]) + k * rep(nI[w], nA[w])
      dcs <- unique(vapply(dose, function(d) mcol(d$cmt), ""))
      for (o in setdiff(unique(vapply(names(obs), ocol, "")), c(dcs, NA))) if (o %in% names(ex)) ex[[o]] <- NA
      if (!is.null(mkv) && !is.na(mcol(mkv$o)) && mcol(mkv$o) %in% names(ex)) ex[[mcol(mkv$o)]] <- NA
      if ("MDV" %in% mp$m && mcol("MDV") %in% names(ex)) ex[[mcol("MDV")]] <- 1
      ex[[ac]] <- 0; data[[ac]][w] <- 0
      data <- rbind(data, ex); ih <- match(data[[idc]], unique(data[[idc]]))
      data <- data[order(ih, nm_(data[[tc]])), , drop = FALSE] }
    mp <- mp[!lmp %in% c("addl", "ii"), , drop = FALSE] }
  for (o in names(obs)) if (is.na(ocol(o)) || !ocol(o) %in% names(data)) stp("observation ", if (!is.null(catr[[o]])) catr[[o]]$o else if (!is.null(tte[[o]])) tte[[o]]$o else o, " not mapped")
  num <- function(v) suppressWarnings(as.numeric(as.character(v)))
  D <- data.frame(id = data[[idc]], t = num(data[[tc]]), stringsAsFactors = FALSE)
  dcols <- unique(vapply(dose, function(d) mcol(d$cmt), ""))
  for (k in dcols) D[[paste0("d_", k)]] <- num(data[[k]])
  for (o in names(obs)) D[[paste0("o_", o)]] <- num(data[[ocol(o)]])
  if (!is.null(mkv)) { k <- mcol(mkv$o); if (is.na(k) || !k %in% names(data)) stp("Markov response ", mkv$o, " not mapped"); D$mk_y <- num(data[[k]]) }
  if ("MDV" %in% mp$m) { mdv <- num(data[[mcol("MDV")]]); for (o in names(obs)) D[[paste0("o_", o)]][mdv %in% 1] <- NA
    if (!is.null(mkv)) D$mk_y[mdv %in% 1] <- NA }
  cvv <- list(); for (cv in covs) { k <- mcol(cv); if (is.na(k) || !k %in% names(data)) stp("covariate ", cv, " not mapped"); cvv[[cv]] <- num(data[[k]]) }
  sv <- NULL
  if (identical(strat, ".first")) {          # stratum = the amount of the FIRST dose of each subject (dose escalation: 20 then 40 ...)
    am <- Reduce(`+`, lapply(dcols, function(k) { a <- D[[paste0("d_", k)]]; ifelse(is.na(a) | a <= 0, 0, a) }))
    f1 <- vapply(split(seq_len(nrow(D)), D$id), function(w) { w <- w[am[w] > 0]; if (!length(w)) return(NA_real_)
      t1 <- min(D$t[w], na.rm = TRUE); sum(am[w][D$t[w] == t1]) }, 0)
    sv <- ifelse(is.na(f1[as.character(D$id)]), NA, paste("first dose", signif(f1[as.character(D$id)], 4))); strat <- NULL }
  if (!is.null(strat) && nzchar(strat)) { if (!strat %in% names(data)) stp("stratification column ", strat, " not in the dataset")
    x0 <- data[[strat]]; xn <- num(x0)
    # a column constant within each subject with up to 40 values (DOSE, ARM ...) -> one stratum per value (the user picks the
    # values shown); a continuous one (more values, or changing within the subject: WT, AGE, CRCL ...) -> tertiles
    nu <- length(unique(xn[!is.na(xn)])); cst <- all(vapply(split(xn, D$id), function(v) length(unique(v[!is.na(v)])) <= 1L, TRUE))
    sv <- if (sum(!is.na(xn)) == sum(!is.na(x0)) && nu > 6 && !(cst && nu <= 40)) {          # continuous -> tertiles
      q <- unique(stats::quantile(xn, c(1 / 3, 2 / 3), na.rm = TRUE, names = FALSE)); b <- findInterval(xn, q, left.open = TRUE) + 1L
      lb <- c(sprintf("<= %s", signif(q[1], 3)), if (length(q) > 1) sprintf("%s - %s", signif(q[1], 3), signif(q[2], 3)), sprintf("> %s", signif(q[length(q)], 3)))
      ifelse(is.na(xn), NA, paste(strat, lb[b])) } else ifelse(is.na(x0), NA, paste(strat, as.character(x0)))
    for (s in unique(D$id)) { w <- which(D$id == s); v <- sv[w]                                  # carried forward within the subject
      for (k in seq_along(v)[-1]) if (is.na(v[k])) v[k] <- v[k - 1L]; if (is.na(v[1])) v[is.na(v)] <- v[!is.na(v)][1]; sv[w] <- v } }
  rm(data)
  # a stratification column constant within each subject (DOSE, ARM, SEX ...) -> one panel per VALUE (not per dosing
  # pattern x value: individualized doses, e.g. mg/kg, would give one panel per subject); time-varying (OCC) -> pattern x value
  sconst <- !is.null(sv) && all(vapply(split(sv, D$id), function(v) length(unique(v[!is.na(v)])) <= 1L, TRUE))
  sid <- unique(D$id); lab <- character(0); seg <- NULL
  for (s in sid) { w <- which(D$id == s); r <- D[w, , drop = FALSE]; pieces <- character(0)
    for (k in dcols) { a <- r[[paste0("d_", k)]]; ww <- which(!is.na(a) & a > 0); if (!length(ww)) next
      kn <- mp$m[mp$col == k & mp$m %in% vapply(dose, function(d) d$cmt, "")][1]; if (is.na(kn)) kn <- k     # label = dose point name
      u <- unique(signif(a[ww], 4)); pieces <- c(pieces, paste0(kn, " ", paste(u, collapse = ","), if (length(ww) > 1) paste0(" x", length(ww)) else "")) }
    lab[as.character(s)] <- if (length(pieces)) paste(pieces, collapse = " + ") else "no dose"
    vv <- if (is.null(sv)) rep("", length(w)) else sv[w]
    for (v in unique(vv[!is.na(vv)])) { iw <- which(vv == v); tw <- r$t[iw]
      dt <- unlist(lapply(dcols, function(k) { a <- r[[paste0("d_", k)]][iw]; tw[!is.na(a) & a > 0] }))
      org <- if (length(dt)) min(dt) else if (is.null(sv)) min(r$t, na.rm = TRUE) else min(tw, na.rm = TRUE)
      seg <- rbind(seg, data.frame(s = as.character(s), v = v, key = if (nzchar(v)) (if (sconst) v else paste0(lab[as.character(s)], " | ", v)) else lab[as.character(s)],
                                   org = org, tmax = if (is.null(sv)) max(r$t, na.rm = TRUE) else max(tw, na.rm = TRUE), stringsAsFactors = FALSE)) } }
  if (!length(catr) && !length(tte) && is.null(mkv)) seg <- seg[lab[seg$s] != "no dose", , drop = FALSE]     # categorical / TTE: the placebo stratum stays (baseline)
  # ALL groups, in numeric order of the first number of the label (dose); curve(par, only) simulates the groups chosen
  # (none chosen = the first max_groups), so many dose levels stay fast
  groups <- unique(seg$key)
  g1 <- suppressWarnings(as.numeric(sub("^[^0-9]*([0-9]+(\\.[0-9]+)?).*$", "\\1", groups))); groups <- groups[order(is.na(g1), g1, groups)]
  pick <- function(only) { gi <- if (length(only)) which(groups %in% only) else integer(0); if (!length(gi)) gi <- seq_len(min(length(groups), max_groups)); gi }
  rep_seg <- seg[match(groups, seg$key), , drop = FALSE]
  # time to event: the curve runs to the LAST follow-up of the stratum (the representative subject may have stopped early)
  if (length(tte)) rep_seg$tmax <- as.numeric(tapply(seg$tmax - seg$org, seg$key, max)[groups]) + rep_seg$org
  rep_id <- stats::setNames(rep_seg$s, groups)
  # helpers of the PML language
  fenv <- new.env(parent = baseenv())
  local({ ilogit <- function(x) 1 / (1 + exp(-x)); logit <- function(p) log(p / (1 - p)); pow <- function(a, b) a^b; lgamm <- function(x) lgamma(x)
    phi <- function(x) stats::pnorm(x); iprobit <- function(x) stats::pnorm(x); probit <- function(p) stats::qnorm(p); sigma <- function() 1
    # input rate of a distributed-delay compartment at time tt: sum over the past doses (times td, amounts am) of
    # amount x f(tt - t_dose); mean = mdt, shape n (sh + 1 for Gamma / Weibull, sh itself for the inverse Gaussian)
    fm_dly_in__ <- function(tt, td, am, mdt, sh, dist) {
      if (!length(td) || !is.finite(mdt) || mdt <= 0) return(0)
      x <- tt - td; w <- which(x > 0); if (!length(w)) return(0)
      n <- if (dist == "InverseGaussian") sh else sh + 1; if (!is.finite(n) || n <= 0) return(0)
      x <- x[w]
      d <- if (dist == "Gamma") stats::dgamma(x, shape = n, rate = n / mdt)
           else if (dist == "Weibull") stats::dweibull(x, n, mdt / gamma(1 + 1 / n))
           else { lam <- n * mdt; sqrt(lam / (2 * pi * x^3)) * exp(-lam * (x - mdt)^2 / (2 * mdt^2 * x)) }
      sum(am[w] * d) }
    # the same for simulated subjects: td, am = matrices subjects x doses; mdt, sh = one value per subject
    fm_dly_inv__ <- function(tt, td, am, mdt, sh, dist) {
      if (!length(td)) return(0)
      N <- nrow(td); x <- tt - td; m <- matrix(rep_len(mdt, N), N, ncol(td)); n <- matrix(rep_len(if (dist == "InverseGaussian") sh else sh + 1, N), N, ncol(td))
      w <- which(x > 0 & is.finite(m) & m > 0 & is.finite(n) & n > 0); out <- matrix(0, N, ncol(td)); if (!length(w)) return(rep(0, N))
      x <- x[w]; m <- m[w]; n <- n[w]
      out[w] <- am[w] * (if (dist == "Gamma") stats::dgamma(x, shape = n, rate = n / m)
           else if (dist == "Weibull") stats::dweibull(x, n, m / gamma(1 + 1 / n))
           else { lam <- n * m; sqrt(lam / (2 * pi * x^3)) * exp(-lam * (x - m)^2 / (2 * m^2 * x)) })
      rowSums(out) } }, envir = fenv)
  dorder <- topo(defs, c(states, "t", names(stparm), names(fixv), covs, epsn))
  P <- function(e) parse(text = gsub("\\*\\*", "^", e), keep.source = FALSE)[[1]]
  dex <- lapply(defs[dorder], P); dder <- lapply(der, P); dobs <- lapply(obs, P); dst <- lapply(stparm, P); dini <- lapply(init, P)
  # parameters of one subject (eta = 0): fixef values -> covariates -> stparm (in dependency order)
  sub_env <- function(par, s, eta = NULL) { e <- new.env(parent = fenv)
    for (n in names(fixv)) assign(n, if (!is.null(par[[n]])) as.numeric(par[[n]]) else fixv[[n]], envir = e)
    for (n in epsn) assign(n, 0, envir = e)
    w <- which(D$id == s)
    for (cv in covs) { v <- cvv[[cv]][w]; v <- v[!is.na(v)]; assign(cv, if (length(v)) v[1] else 0, envir = e) }
    for (n in unique(unlist(lapply(stparm, ids)))) if (!exists(n, envir = e, inherits = FALSE) && !n %in% c(names(stparm), names(defs), states, "t") &&
                                                      !exists(n, envir = fenv)) assign(n, 0, envir = e)        # random effects
    if (!is.null(eta)) { for (k in colnames(eta)) assign(k, eta[, k], envir = e)    # simulated subjects: one value per subject (vectors)
      assign("max", pmax, envir = e); assign("min", pmin, envir = e); assign("N_", nrow(eta), envir = e) }
    left <- names(stparm)
    for (k in seq_len(length(left) + 1L)) { for (n in left) { v <- tryCatch(eval(dst[[n]], e), error = function(err) NULL)
        if (!is.null(v)) { assign(n, v, envir = e); left <- setdiff(left, n) } }; if (!length(left)) break }
    if (length(left)) stp("stparm not computable: ", paste(left, collapse = ", "))
    e }
  ns <- length(states)
  # count responses: the count times of subject s (the intervals end there) and the states restarted at 0 there
  cnt_times <- function(s, o) { w <- which(D$id == s & !is.na(D[[paste0("o_", o)]])); round(D$t[w], 9) }
  cnt_resets <- function(s) { out <- list(); for (o in names(cnt)) { j <- match(cnt[[o]], states); if (is.na(j)) next
      out[[length(out) + 1L]] <- list(j = j, t = cnt_times(s, o)) }; out }
  # definitions that depend neither on the time nor on a compartment: computed once per curve, not at every step
  dcst <- local({ k <- character(0); for (n in dorder) { u <- ids(defs[[n]]); if (!any(c(states, "t") %in% u) && all(intersect(u, names(defs)) %in% k)) k <- c(k, n) }; k })
  simE <- new.env(parent = fenv); simF <- NULL                      # the equations are compiled once; each curve puts its values in simE
  # states = TRUE: list(Y = every state at tout (after the doses at that time), rhs = the compiled derivatives, e = the
  # parameter environment) instead of the predictions (Markov: the transition rates at any time from the PK states)
  sim <- function(par, s, tout, nst = 1500, states_out = FALSE) {
    e <- sub_env(par, s); r <- D[D$id == s, , drop = FALSE]
    fx <- function(tt, y) { assign("t", tt, envir = e); for (i in seq_len(ns)) assign(states[i], y[i], envir = e)
      for (n in names(dex)) assign(n, eval(dex[[n]], e), envir = e); e }
    for (n in dcst) assign(n, eval(dex[[n]], e), envir = e); dvar <- setdiff(dorder, dcst)
    # the equations as ONE compiled R function (much faster than evaluating statement by statement)
    head <- paste0("t <- tt; ", paste0(states, " <- y[", seq_len(ns), "L]", collapse = "; "), "; ",
                   if (length(dvar)) paste0(dvar, " <- (", gsub("\\*\\*", "^", unlist(defs[dvar])), ")", collapse = "; ") else "")
    mk <- function(args, res) { g <- eval(parse(text = sprintf("function(%s) { %s; %s }", args, head, res), keep.source = FALSE)[[1]])
      environment(g) <- if (states_out) e else simE; compiler::cmpfun(g) }
    if (states_out || is.null(simF)) {
    rhs <- mk("tt, y, rate", paste0("c(", paste0("(", gsub("\\*\\*", "^", unlist(der)), ")", collapse = ", "), ") + rate"))
    ofun <- mk("tt, y", if (length(obs)) paste0("c(", paste0("(", gsub("\\*\\*", "^", unlist(obs)), ")", collapse = ", "), ")") else "numeric(0)")
    if (!states_out) simF <<- list(rhs = rhs, ofun = ofun) } else { rhs <- simF$rhs; ofun <- simF$ofun }
    y <- numeric(ns); names(y) <- states
    if (length(dini)) { fx(0, y); for (n in names(dini)) if (n %in% states) y[n] <- eval(dini[[n]], e) }
    # dose events: bolus (time, state, amount), infusions (start, end, state, rate), resets (time, assignments)
    bol <- NULL; inf <- NULL; rst <- list(); dlt <- list(); dla <- list()
    for (cm in names(dlyc)) { dlt[[cm]] <- numeric(0); dla[[cm]] <- numeric(0) }
    for (d in dose) { k <- mcol(d$cmt); a <- r[[paste0("d_", k)]]; w <- which(!is.na(a) & a > 0); if (!length(w)) next
      j <- match(d$cmt, states); if (is.na(j)) stp("dose into ", d$cmt, " which is not a deriv state")
      for (i in w) { fx(r$t[i], y)
        lg <- if (!is.null(d$tlag)) as.numeric(eval(P(d$tlag), e)) else 0; f <- if (!is.null(d$bioavail)) as.numeric(eval(P(d$bioavail), e)) else 1
        ta <- r$t[i] + lg; am <- a[i] * f
        du <- if (!is.null(d$duration)) as.numeric(eval(P(d$duration), e)) else if (!is.null(d$rate)) am / as.numeric(eval(P(d$rate), e)) else 0
        # a dose into a distributed-delay compartment: not a bolus, it enters spread over time (fm_dly_in__)
        if (!is.null(dlyc[[d$cmt]])) { if (du > 0) stp("an infusion into the distributed-delay compartment ", d$cmt, ": drawn by the NLME engine")
          dlt[[d$cmt]] <- c(dlt[[d$cmt]], ta); dla[[d$cmt]] <- c(dla[[d$cmt]], am) }
        else if (du > 0) inf <- rbind(inf, c(ta, ta + du, j, am / du)) else bol <- rbind(bol, c(ta, j, am))
        if (!is.null(d$doafter)) rst[[length(rst) + 1L]] <- list(t = ta + du, a = trimws(unlist(strsplit(sub("^\\{(.*)\\}$", "\\1", d$doafter), "[;,\n]")))) } }
    cl <- function(M, k) if (is.null(M)) numeric(0) else M[, k]
    # the delayed doses of this subject, read by fm_dly_in__ through the environment of the compiled derivatives
    for (cm in names(dlyc)) { assign(paste0("dly_t__", cm), dlt[[cm]], envir = e); assign(paste0("dly_a__", cm), dla[[cm]], envir = e) }
    if (!states_out) list2env(as.list(e, all.names = TRUE), envir = simE)
    cres <- cnt_resets(s)
    bt <- c(cl(bol, 1), cl(inf, 1), cl(inf, 2), vapply(rst, function(z) z$t, 0), unlist(lapply(cres, `[[`, "t")), unlist(dlt))
    t0 <- min(c(0, bt, tout)); grid <- sort(unique(round(c(t0, tout, bt), 9))); h <- max(diff(range(grid)) / nst, 1e-4)
    out <- matrix(NA_real_, length(grid), ns); rate <- numeric(ns); tp <- grid[1]
    for (g in seq_along(grid)) { tg <- grid[g]
      if (g > 1L && tg > tp) { n <- ceiling((tg - tp) / h); dt <- (tg - tp) / n; tt <- tp
        for (k in seq_len(n)) { k1 <- rhs(tt, y, rate); k2 <- rhs(tt + dt / 2, y + dt / 2 * k1, rate); k3 <- rhs(tt + dt / 2, y + dt / 2 * k2, rate)
          k4 <- rhs(tt + dt, y + dt * k3, rate); y <- y + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4); tt <- tt + dt } }
      if (!is.null(bol)) for (i in which(abs(bol[, 1] - tg) < 1e-8)) y[bol[i, 2]] <- y[bol[i, 2]] + bol[i, 3]
      if (!is.null(inf)) { for (i in which(abs(inf[, 1] - tg) < 1e-8)) rate[inf[i, 3]] <- rate[inf[i, 3]] + inf[i, 4]
                           for (i in which(abs(inf[, 2] - tg) < 1e-8)) rate[inf[i, 3]] <- rate[inf[i, 3]] - inf[i, 4] }
      for (z in rst) if (abs(z$t - tg) < 1e-8) for (q in z$a) if (nzchar(q)) { a2 <- eqs(q); fx(tg, y); if (a2[1] %in% states) y[a2[1]] <- eval(P(a2[2]), e) }
      out[g, ] <- y
      for (cr in cres) if (any(abs(cr$t - tg) < 1e-8)) y[cr$j] <- 0       # count: the interval ends (prediction taken BEFORE the restart)
      tp <- tg }
    # predictions of every response at the requested times
    keep <- match(round(tout, 9), grid)
    if (states_out) { Y <- out[keep, , drop = FALSE]; colnames(Y) <- states; return(list(Y = Y, rhs = rhs, e = e)) }
    pr <- t(vapply(keep, function(g) as.numeric(ofun(grid[g], out[g, ])), numeric(length(dobs))))
    if (length(dobs) == 1L) pr <- matrix(pr, ncol = 1L)
    colnames(pr) <- names(dobs); pr
  }
  # observed data (time since the first dose of the subject, one panel per dosing group)
  # categorical: times of each stratum pooled into at most 25 bins (label = median time), as in tab 7
  cbin <- function(t, key) { out <- t; for (g in unique(key)) { w <- which(key == g); u <- sort(unique(t[w])); if (length(u) <= 25L) next
      br <- unique(stats::quantile(t[w], seq(0, 1, length.out = 26L), names = FALSE)); b <- findInterval(t[w], br, rightmost.closed = TRUE, all.inside = TRUE)
      out[w] <- stats::ave(t[w], b, FUN = stats::median) }; out }
  # time to event: TEV[[o]][[stratum]][[subject]] = list(ev = event times since the stratum origin, end = last record);
  # event number k: every subject with at least k - 1 events, its clock RESET to 0 at its (k-1)-th event (k = 1: time 0);
  # gap = time to its k-th event (event) or to its last record (censored)
  TEV <- list()
  tte_gaps <- function(o, key, k) { L <- TEV[[o]][[key]]; if (is.null(L)) return(NULL)
    g <- do.call(rbind, lapply(L, function(z) { ne <- length(z$ev); if (ne < k - 1L) return(NULL)
      st <- if (k == 1L) 0 else z$ev[k - 1L]
      if (ne >= k) c(st, z$ev[k] - st, 1) else c(st, z$end - st, 0) }))
    if (is.null(g)) NULL else data.frame(start = g[, 1], gap = g[, 2], d = g[, 3]) }
  # event numbers of a time-to-event response: k, the subjects at risk (>= k - 1 events) and the subjects with event k,
  # over all strata; k up to the largest number of events of a subject
  tte_n <- function(o = names(TEV)[1]) { L <- unlist(TEV[[o]], recursive = FALSE); if (!length(L)) return(NULL)
    ne <- vapply(L, function(z) length(z$ev), 0L); K <- max(ne, 1L)
    data.frame(k = seq_len(K), at_risk = vapply(seq_len(K), function(k) sum(ne >= k - 1L), 0L),
               events = vapply(seq_len(K), function(k) sum(ne >= k), 0L)) }
  km_rows <- function(o, k) do.call(rbind, lapply(names(TEV[[o]]), function(key) { g <- tte_gaps(o, key, k); if (is.null(g) || !nrow(g)) return(NULL)
    u <- sort(unique(g$gap[g$d == 1])); S <- 1; st <- c(0, 1)
    for (tk in u) { nr <- sum(g$gap >= tk); dd <- sum(g$gap == tk & g$d == 1); S1 <- S * (1 - dd / nr)
      st <- rbind(st, c(tk, S), c(tk, S1)); S <- S1 }
    st <- rbind(st, c(max(g$gap), S))
    data.frame(id = paste("KM", key), dose = key, t = st[, 1], y = st[, 2], resp = o, n = nrow(g), v = NA_real_, stringsAsFactors = FALSE) }))
  ob <- do.call(rbind, lapply(names(obs), function(o) { y <- D[[paste0("o_", o)]]; w <- which(!is.na(y)); if (!length(w)) return(NULL)
    s <- as.character(D$id[w]); v <- if (is.null(sv)) rep("", length(w)) else sv[w]
    j <- match(paste(s, v), paste(seg$s, seg$v)); ok <- !is.na(j)
    if (!is.null(catr[[o]])) { k <- catr[[o]]$k; key <- seg$key[j[ok]]; tt <- cbin(D$t[w][ok] - seg$org[j[ok]], key); yy <- y[w][ok]
      A <- do.call(rbind, lapply(split(seq_along(yy), list(key, tt), drop = TRUE), function(r) { n <- length(r); yk <- sum(yy[r] >= k)
        data.frame(id = paste("stratum", key[r[1]]), dose = key[r[1]], t = tt[r[1]], y = log((yk + 0.5) / (n - yk + 0.5)), resp = o,
                   n = n, v = 1 / (yk + 0.5) + 1 / (n - yk + 0.5), stringsAsFactors = FALSE) }))
      return(A[order(A$dose, A$t), , drop = FALSE]) }
    if (!is.null(tte[[o]])) {     # the events of every subject (TEV), then the Kaplan-Meier of the FIRST event per stratum
      key <- seg$key[j[ok]]; tt <- D$t[w][ok] - seg$org[j[ok]]; yy <- y[w][ok]; sj <- s[ok]
      TEV[[o]] <<- lapply(split(seq_along(yy), key), function(r) lapply(split(r, sj[r]), function(q) { q <- q[order(tt[q])]
        n_ev <- ifelse(yy[q] < 0, -yy[q], ifelse(yy[q] > 0, 1, 0))          # 1 / 2 = one event, -n = n events at that record
        list(ev = rep(tt[q], n_ev), end = max(tt[q])) }))
      return(km_rows(o, 1L)) }
    data.frame(id = s[ok], dose = seg$key[j[ok]], t = D$t[w][ok] - seg$org[j[ok]], y = y[w][ok], resp = o, n = NA_real_, v = NA_real_, stringsAsFactors = FALSE) }))
  if (!is.null(ob)) ob <- ob[ob$dose %in% groups, , drop = FALSE]
  # ev = event number of the time-to-event responses (1 = first event; k = time since each subject's (k-1)-th event)
  curve <- function(par, only = NULL, ev = 1L) { gi <- pick(only); ev <- if (is.null(ev) || !length(ev) || !is.finite(ev[1])) 1L else max(1L, as.integer(ev[1]))
    if (!length(obs)) { res <- data.frame(resp = character(0), dose = character(0), t = numeric(0), p = numeric(0), stringsAsFactors = FALSE)   # Markov only: mk_cells
      attr(res, "obs") <- NULL; attr(res, "groups") <- groups; attr(res, "tte_ev") <- ev; return(res) }
    res <- do.call(rbind, lapply(gi, function(i) { s <- rep_id[[i]]; t1 <- rep_seg$org[i]; tl <- rep_seg$tmax[i]
      tw <- D$t[D$id == s]; tw <- tw[tw >= t1 & tw <= tl]
      tg <- sort(unique(c(seq(t1, tl, length.out = ngrid), tw)))
      pr <- sim(par, s, tg)
      HL <- if (length(tte)) tte_H(par, s, tg, pr) else NULL
      do.call(rbind, lapply(colnames(pr), function(o) {
        if (!is.null(tte[[o]])) { P <- tte_surv(HL[[o]], tg, t1, o, groups[i], ev); if (is.null(P)) return(NULL)
          return(data.frame(resp = rep(o, nrow(P)), dose = rep(groups[i], nrow(P)), t = P$u, p = P$S, stringsAsFactors = FALSE)) }
        k <- if (o %in% names(cnt)) which(round(tg, 9) %in% cnt_times(s, o)) else seq_along(tg)
        data.frame(resp = rep(o, length(k)), dose = rep(groups[i], length(k)), t = tg[k] - t1, p = pr[k, o], stringsAsFactors = FALSE) })) }))
    obs_k <- if (is.null(ob) || ev == 1L || !length(tte)) ob else rbind(ob[!ob$resp %in% names(tte), , drop = FALSE], do.call(rbind, lapply(names(tte), km_rows, k = ev)))
    attr(res, "obs") <- if (is.null(obs_k)) obs_k else obs_k[obs_k$dose %in% groups[gi], , drop = FALSE]; attr(res, "groups") <- groups
    attr(res, "tte_ev") <- ev; res }
  # cumulative hazard H of every time-to-event response at the times tg: a matrix time x subject (etas drawn from the
  # omegas; one column = the typical subject when there is no random effect); pr = the typical predictions (exp(-H))
  tte_H <- function(par, s, tg, pr = NULL, n = 100L) { eta <- tte_eta(n)
    A <- if (!is.null(eta)) tryCatch(simv(par, s, tg, eta), error = function(e) NULL) else NULL
    if (is.null(pr)) pr <- sim(par, s, tg)
    stats::setNames(lapply(names(tte), function(o) { S <- if (is.null(A)) matrix(pr[, o], ncol = 1L) else A[, , o, drop = FALSE][, , 1]
      -log(pmax(matrix(S, nrow = length(tg)), 1e-300)) }), names(tte)) }
  # population survival of event number ev in stratum key: event 1 = mean over subjects of exp(-H(t)); event k = the subjects
  # with at least k - 1 events, each restarted at its own (k-1)-th event time s_i: mean over subjects and etas of
  # exp(-(H(s_i + u) - H(s_i))), u = time since that event (the hazard keeps its dependence on time and exposure)
  tte_surv <- function(H, tg, t1, o, key, ev) { if (is.null(H)) return(NULL)
    if (ev == 1L) return(data.frame(u = tg - t1, S = rowMeans(exp(-H))))
    g <- tte_gaps(o, key, ev); if (is.null(g) || !nrow(g)) return(NULL)
    u <- seq(0, max(g$gap, 1e-6), length.out = 200L); acc <- numeric(length(u))
    for (j in seq_len(ncol(H))) { f <- stats::approxfun(tg - t1, H[, j], rule = 2)
      for (si in g$start) acc <- acc + exp(-(f(si + u) - f(si))) }
    data.frame(u = u, S = acc / (ncol(H) * nrow(g))) }
  # engine rows (ID, IVAR, resp, PRED) -> max relative difference in % (representative subjects)
  check <- function(rows, par = list()) { d <- 0
    for (s in rep_id[pick(NULL)]) { rr <- rows[as.character(rows$ID) == s, , drop = FALSE]; if (!nrow(rr)) next
      pr <- sim(par, s, sort(unique(rr$IVAR)))
      p <- pr[cbind(match(round(rr$IVAR, 9), round(sort(unique(rr$IVAR)), 9)), match(rr$resp, colnames(pr)))]
      sc <- max(abs(rr$PRED), na.rm = TRUE) * 1e-3
      d <- max(d, 100 * abs(p - rr$PRED) / pmax(abs(rr$PRED), sc), na.rm = TRUE) }
    d }
  # ---- simulated subjects (band): every subject's etas drawn from the omega matrix, all subjects solved TOGETHER
  # (states = matrix subjects x states, the same RK4; parameters = one value per subject)
  om <- fm_ranef_omega(ranef_txt)
  simv <- function(par, s, tout, eta) {
    N <- nrow(eta); e <- sub_env(par, s, eta); r <- D[D$id == s, , drop = FALSE]
    rl <- function(v) rep_len(as.numeric(v), N)
    fx <- function(tt, y) { assign("t", tt, envir = e); for (i in seq_len(ns)) assign(states[i], y[, i], envir = e)
      for (n in names(dex)) assign(n, eval(dex[[n]], e), envir = e); e }
    head <- paste0("t <- tt; ", paste0(states, " <- y[, ", seq_len(ns), "L]", collapse = "; "), "; ",
                   if (length(defs)) paste0(dorder, " <- (", gsub("\\*\\*", "^", unlist(defs[dorder])), ")", collapse = "; ") else "")
    mk <- function(args, res) { g <- eval(parse(text = sprintf("function(%s) { %s; %s }", args, head, res), keep.source = FALSE)[[1]])
      environment(g) <- e; compiler::cmpfun(g) }
    rhs <- mk("tt, y, rate", paste0("cbind(", paste0("rep_len(", gsub("\\*\\*", "^", unlist(der)), ", N_)", collapse = ", "), ") + rate"))
    ofun <- mk("tt, y", paste0("cbind(", paste0("rep_len(", gsub("\\*\\*", "^", unlist(obs)), ", N_)", collapse = ", "), ")"))
    y <- matrix(0, N, ns)
    if (length(dini)) { fx(0, y); for (n in names(dini)) if (n %in% states) y[, match(n, states)] <- rl(eval(dini[[n]], e)) }
    bol <- NULL; inf <- NULL; rst <- list(); dlt <- list(); dla <- list()
    assign("fm_dly_in__", get("fm_dly_inv__", envir = fenv), envir = e)
    for (d in dose) { k <- mcol(d$cmt); a <- r[[paste0("d_", k)]]; w <- which(!is.na(a) & a > 0); if (!length(w)) next
      j <- match(d$cmt, states); if (is.na(j)) stp("dose into ", d$cmt, " which is not a deriv state")
      for (i in w) { fx(r$t[i], y)
        lg <- if (!is.null(d$tlag)) rl(eval(P(d$tlag), e)) else rep(0, N); f <- if (!is.null(d$bioavail)) rl(eval(P(d$bioavail), e)) else rep(1, N)
        ta <- r$t[i] + lg; am <- a[i] * f
        du <- if (!is.null(d$duration)) rl(eval(P(d$duration), e)) else if (!is.null(d$rate)) am / rl(eval(P(d$rate), e)) else rep(0, N)
        if (!is.null(dlyc[[d$cmt]])) { if (any(du > 0)) stp("an infusion into the distributed-delay compartment ", d$cmt, ": drawn by the NLME engine")
          dlt[[d$cmt]] <- cbind(dlt[[d$cmt]], ta); dla[[d$cmt]] <- cbind(dla[[d$cmt]], am); next }
        ib <- which(!(du > 0)); ii <- which(du > 0)
        if (length(ib)) bol <- rbind(bol, cbind(round(ta[ib], 9), j, am[ib], ib))
        if (length(ii)) inf <- rbind(inf, cbind(round(ta[ii], 9), round(ta[ii] + du[ii], 9), j, am[ii] / du[ii], ii))
        if (!is.null(d$doafter)) rst[[length(rst) + 1L]] <- list(t = round(ta + du, 9), a = trimws(unlist(strsplit(sub("^\\{(.*)\\}$", "\\1", d$doafter), "[;,\n]")))) } }
    cl <- function(M, k) if (is.null(M)) numeric(0) else M[, k]
    for (cm in names(dlyc)) { assign(paste0("dly_t__", cm), dlt[[cm]], envir = e); assign(paste0("dly_a__", cm), dla[[cm]], envir = e) }
    cres <- cnt_resets(s)
    bt <- c(cl(bol, 1), cl(inf, 1), cl(inf, 2), unlist(lapply(rst, function(z) z$t)), unlist(lapply(cres, `[[`, "t")), round(as.numeric(unlist(dlt)), 9))
    bt <- bt[is.finite(bt)]
    tr <- round(tout, 9); grid <- sort(unique(c(min(c(0, bt, tr)), tr, bt))); h <- max(diff(range(grid)) / 1000, 1e-4)
    res <- array(NA_real_, c(length(tout), N, length(dobs))); rate <- matrix(0, N, ns); tp <- grid[1]
    for (g in seq_along(grid)) { tg <- grid[g]
      if (g > 1L && tg > tp) { n <- ceiling((tg - tp) / h); dt <- (tg - tp) / n; tt <- tp
        for (k in seq_len(n)) { k1 <- rhs(tt, y, rate); k2 <- rhs(tt + dt / 2, y + dt / 2 * k1, rate); k3 <- rhs(tt + dt / 2, y + dt / 2 * k2, rate)
          k4 <- rhs(tt + dt, y + dt * k3, rate); y <- y + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4); tt <- tt + dt } }
      if (!is.null(bol)) for (i in which(bol[, 1] == tg)) y[bol[i, 4], bol[i, 2]] <- y[bol[i, 4], bol[i, 2]] + bol[i, 3]
      if (!is.null(inf)) { for (i in which(inf[, 1] == tg)) rate[inf[i, 5], inf[i, 3]] <- rate[inf[i, 5], inf[i, 3]] + inf[i, 4]
                           for (i in which(inf[, 2] == tg)) rate[inf[i, 5], inf[i, 3]] <- rate[inf[i, 5], inf[i, 3]] - inf[i, 4] }
      for (z in rst) { js <- which(z$t == tg); if (!length(js)) next; fx(tg, y)
        for (q in z$a) if (nzchar(q)) { a2 <- eqs(q); if (a2[1] %in% states) y[js, match(a2[1], states)] <- rl(eval(P(a2[2]), e))[js] } }
      ko <- which(tr == tg); if (length(ko)) { pr <- ofun(tg, y); for (o in seq_along(dobs)) for (kk in ko) res[kk, , o] <- pr[, o] }
      for (cr in cres) if (any(abs(cr$t - tg) < 1e-8)) y[, cr$j] <- 0     # count: restart after the prediction
      tp <- tg }
    dimnames(res) <- list(NULL, NULL, names(dobs)); res }
  # time to event: the POPULATION survival of a stratum = the mean of exp(-H) over n subjects whose etas are drawn from
  # the omegas (the same random numbers every time: a slider moves the curve smoothly); NULL when there is no random effect
  tte_eta <- local({ cache <- NULL; function(n = 100L) {
    if (!is.null(cache) && nrow(cache) == n) return(cache)
    O <- om; if (!length(O) || !nrow(O)) return(NULL)
    ev <- eigen(O, symmetric = TRUE); L <- ev$vectors %*% diag(sqrt(pmax(ev$values, 0)), nrow(O))
    if (exists(".Random.seed", envir = globalenv())) { os <- get(".Random.seed", envir = globalenv()); on.exit(assign(".Random.seed", os, envir = globalenv())) }
    set.seed(11L); e <- matrix(stats::rnorm(n * nrow(O)), n) %*% t(L); colnames(e) <- rownames(O); cache <<- e; e } })
  tte_pop <- function(par, s, tg, n = 100L) { eta <- tte_eta(n); if (is.null(eta)) return(NULL)
    A <- tryCatch(simv(par, s, tg, eta), error = function(e) NULL); if (is.null(A)) return(NULL)
    vapply(names(tte), function(o) rowMeans(A[, , o, drop = FALSE][, , 1], na.rm = TRUE), numeric(length(tg))) }
  # band(par, omd): 5 - 95 % (q) of n simulated subjects per stratum; omd = new omega VARIANCES (named by eta; the
  # correlations of a block are kept); the same random numbers every time (seed) so moving a slider changes the band smoothly
  band <- function(par, omd = NULL, n = 200L, q = c(0.05, 0.95), seed = 1L, ng = ngrid, only = NULL) { gi <- pick(only)
    O <- om; if (!length(O)) stp("no random effect (ranef) in the model")
    for (k in intersect(names(omd), rownames(O))) { v <- suppressWarnings(as.numeric(omd[[k]])); if (!length(v) || !is.finite(v) || v < 0) next
      o0 <- O[k, k]; if (o0 > 0) { f <- sqrt(v / o0); O[k, ] <- O[k, ] * f; O[, k] <- O[, k] * f } else O[k, k] <- v }
    ev <- eigen(O, symmetric = TRUE); L <- ev$vectors %*% diag(sqrt(pmax(ev$values, 0)), nrow(O))
    if (exists(".Random.seed", envir = globalenv())) { os <- get(".Random.seed", envir = globalenv()); on.exit(assign(".Random.seed", os, envir = globalenv())) }
    set.seed(seed); eta <- matrix(stats::rnorm(n * nrow(O)), n) %*% t(L); colnames(eta) <- rownames(O)
    res <- do.call(rbind, lapply(gi, function(i) { s <- rep_id[[i]]; t1 <- rep_seg$org[i]; tl <- rep_seg$tmax[i]
      tw <- D$t[D$id == s]; tw <- tw[tw >= t1 & tw <= tl]                 # the same times as the typical curve (doses, samples)
      tg <- sort(unique(c(seq(t1, tl, length.out = ng), tw))); A <- simv(par, s, tg, eta); A[!is.finite(A)] <- NA
      do.call(rbind, lapply(dimnames(A)[[3]], function(o) { Q <- apply(A[, , o, drop = FALSE], 1, stats::quantile, probs = q, na.rm = TRUE, names = FALSE)
        k <- if (o %in% names(cnt)) which(round(tg, 9) %in% cnt_times(s, o)) else seq_along(tg)
        data.frame(resp = rep(o, length(k)), dose = rep(groups[i], length(k)), t = tg[k] - t1, lo = Q[1, k], hi = Q[2, k], stringsAsFactors = FALSE) })) }))
    attr(res, "n") <- n; attr(res, "q") <- q; res }
  # ---- time to event: SIMULATION and Kaplan-Meier VPC ------------------------------------------------------------
  # every subject of the data (its own doses, covariates and follow-up), nrep replicates, new etas per subject and replicate;
  # time grid every dt (= the precision of the simulated event times, e.g. 1 hour); at the start and after each event a
  # uniform random number U; the event happens at the first grid time where the survival since the previous event,
  # exp(-(H(t) - H(previous event))), falls below U; then the survival restarts with a new U (no frailty beyond the etas).
  # dropout = TRUE (simulation only): the subject stops at its first event. Censoring: the subject's last record.
  # Returns the simulated events: a list per stratum of a list per replicate of a list per subject (ev, end)
  tte_simulate <- function(par, o = names(tte)[1], nrep = 100L, dt = NULL, dropout = FALSE, seed = 1L, only = NULL, omd = NULL) {
    if (!length(tte)) stp("no time-to-event response")
    gi <- pick(only); keys <- intersect(groups[gi], names(TEV[[o]]))
    O <- om; if (length(O)) for (k in intersect(names(omd), rownames(O))) { v <- suppressWarnings(as.numeric(omd[[k]])); if (!length(v) || !is.finite(v) || v < 0) next
      o0 <- O[k, k]; if (o0 > 0) { f <- sqrt(v / o0); O[k, ] <- O[k, ] * f; O[, k] <- O[, k] * f } else O[k, k] <- v }
    L <- if (length(O)) { ev <- eigen(O, symmetric = TRUE); ev$vectors %*% diag(sqrt(pmax(ev$values, 0)), nrow(O)) } else NULL
    if (exists(".Random.seed", envir = globalenv())) { os <- get(".Random.seed", envir = globalenv()); on.exit(assign(".Random.seed", os, envir = globalenv())) }
    set.seed(seed)
    stats::setNames(lapply(keys, function(key) { subs <- TEV[[o]][[key]]
      res <- lapply(seq_len(nrep), function(r) list())
      # follow-up of the simulation: a subject whose LAST record is an event (first-event data: the record stops at the event)
      # was not censored there - it is followed to the end of the study (the longest follow-up of its stratum); otherwise the
      # simulated subjects would be censored at the observed event times and the simulated Kaplan-Meier would level off
      # too high. A censored subject keeps its own censoring time (its last record)
      tend <- max(vapply(subs, function(z) z$end, 0))
      for (sname in names(subs)) { z <- subs[[sname]]; org <- seg$org[match(paste(sname, key), paste(seg$s, seg$key))]; if (is.na(org)) org <- 0
        if (length(z$ev) && abs(max(z$ev) - z$end) < 1e-9 * max(1, z$end)) z$end <- tend
        st <- if (is.null(dt) || !is.finite(dt) || dt <= 0) max(z$end / 500, 1e-3) else dt
        tg <- org + seq(0, z$end, by = st); if (max(tg) < org + z$end) tg <- c(tg, org + z$end)
        eta <- if (!is.null(L)) { e <- matrix(stats::rnorm(nrep * nrow(O)), nrep) %*% t(L); colnames(e) <- rownames(O); e } else NULL
        S <- if (is.null(eta)) { p <- sim(par, sname, tg)[, o]; matrix(p, length(tg), nrep) } else simv(par, sname, tg, eta)[, , o]
        H <- -log(pmax(matrix(S, nrow = length(tg)), 1e-300))
        for (r in seq_len(nrep)) { h <- H[, r]; evt <- numeric(0); h0 <- 0
          repeat { E <- -log(stats::runif(1))                 # exp(-(H - h0)) < U  <=>  H - h0 > -log(U)
            k <- which(h - h0 > E)[1]; if (is.na(k)) break
            evt <- c(evt, tg[k] - org); h0 <- h[k]; if (dropout) break }
          res[[r]][[sname]] <- list(ev = evt, end = z$end) } }
      res }), keys) }
  # Kaplan-Meier of event number k from a list of subjects (ev, end): times u -> S(u)
  km_of <- function(L, k, u) { g <- do.call(rbind, lapply(L, function(z) { ne <- length(z$ev); if (ne < k - 1L) return(NULL)
      st <- if (k == 1L) 0 else z$ev[k - 1L]; if (ne >= k) c(z$ev[k] - st, 1) else c(z$end - st, 0) }))
    if (is.null(g)) return(rep(NA_real_, length(u)))
    tk <- sort(unique(g[g[, 2] == 1, 1])); S <- cumprod(vapply(tk, function(x) 1 - sum(g[, 1] == x & g[, 2] == 1) / sum(g[, 1] >= x), 0))
    out <- if (length(tk)) c(1, S)[findInterval(u, tk) + 1L] else rep(1, length(u)); out[u > max(g[, 1])] <- NA; out }
  # the VPC: observed Kaplan-Meier of event number ev per stratum against the 5 % / 50 % / 95 % of the simulated ones;
  # also the number of events per subject (observed vs simulated median and 90 % interval)
  # SIM: the result of tte_simulate() to reuse (one simulation for every event number)
  tte_vpc <- function(par, o = names(tte)[1], ev = 1L, nrep = 100L, dt = NULL, dropout = FALSE, seed = 1L, only = NULL, omd = NULL, q = c(0.05, 0.5, 0.95), SIM = NULL) {
    ev <- max(1L, as.integer(ev)); if (is.null(SIM)) SIM <- tte_simulate(par, o, nrep, dt, dropout, seed, only, omd) else nrep <- length(SIM[[1]])
    band <- do.call(rbind, lapply(names(SIM), function(key) { obs <- TEV[[o]][[key]]
      u <- seq(0, max(vapply(obs, `[[`, 0, "end")), length.out = 150L)
      K <- vapply(SIM[[key]], km_of, numeric(length(u)), k = ev, u = u); if (all(is.na(K))) return(NULL)
      Q <- apply(matrix(K, nrow = length(u)), 1, stats::quantile, probs = q, na.rm = TRUE, names = FALSE)
      data.frame(resp = o, dose = key, t = u, lo = Q[1, ], md = Q[2, ], hi = Q[3, ], stringsAsFactors = FALSE) }))
    nev <- do.call(rbind, lapply(names(SIM), function(key) { ob <- vapply(TEV[[o]][[key]], function(z) length(z$ev), 0L)
      K <- max(c(ob, 1L)); sm <- vapply(SIM[[key]], function(R) tabulate(pmin(vapply(R, function(z) length(z$ev), 0L), K) + 1L, K + 1L) / length(R), numeric(K + 1L))
      Q <- apply(matrix(sm, nrow = K + 1L), 1, stats::quantile, probs = q, names = FALSE)
      data.frame(dose = key, events = 0:K, observed = tabulate(ob + 1L, K + 1L) / length(ob), lo = Q[1, ], md = Q[2, ], hi = Q[3, ], stringsAsFactors = FALSE) }))
    kmo <- km_rows(o, ev); kmo <- kmo[kmo$dose %in% names(SIM), , drop = FALSE]
    structure(list(band = band, obs = kmo, nev = nev), ev = ev, nrep = nrep, dt = dt, dropout = dropout, resp = o) }
  # ---- categorical: the CONTINUOUS fit of the logits (deck: the semi-continuous model on the empirical logits), every other
  # parameter (PK) fixed at par: weighted least squares, weight = 1 / variance of each corrected logit, the typical subject of
  # each stratum (its doses -> its average exposure). free = fixef names to estimate; default: the fixed effects reached by
  # the logits and NOT by any other observation (PK)
  reach <- function(ex) { seen <- character(0); todo <- unique(unlist(lapply(ex, ids)))
    while (length(todo)) { n <- todo[1]; todo <- todo[-1]; if (n %in% seen) next; seen <- c(seen, n)
      nx <- if (n %in% names(defs)) defs[[n]] else if (n %in% states) der[[n]] else if (n %in% names(stparm)) stparm[[n]] else NULL
      if (!is.null(nx)) todo <- c(todo, setdiff(ids(nx), seen)) }
    setdiff(intersect(seen, names(fixv)), fixfz) }
  cat_free <- if (length(catr)) { other <- setdiff(names(obs), names(catr))
    setdiff(reach(obs[names(catr)]), if (length(other)) reach(c(obs[other], unlist(lapply(dose, function(d) unlist(d[-1]))))) else character(0)) } else character(0)
  # PK PRE-FIT (before the logits): the typical curve of each stratum fitted to the observations of the continuous responses
  # (not categorical, not count) of that stratum, least squares on the log scale (positive data); free = the fixed effects
  # those responses reach (the PK), the categorical ones excluded
  pk_obs <- setdiff(names(obs), c(names(catr), names(cnt), names(tte)))
  pk_free <- if (length(pk_obs)) setdiff(reach(c(obs[pk_obs], unlist(lapply(dose, function(d) unlist(d[-1]))))), c(cat_free, epsn)) else character(0)
  pk_free <- pk_free[!grepl("(Stdev|StDev|SD)$", pk_free)]     # residual error SDs (e.g. tvCMultStdev): not in the typical curve
  # covariate effects (dCldWT, dVdSEX1 ...): one typical subject per stratum cannot estimate them - kept at their values
  if (length(covs)) pk_free <- pk_free[!vapply(pk_free, function(n) any(grepl(paste0("^d[A-Za-z0-9_]+d(", paste(covs, collapse = "|"), ")[0-9]*$"), n)), TRUE)]
  # resp = the PK responses only (PK/PD: the PD response is continuous too but is fitted after, by pd_fit); the free
  # parameters are then those these responses (and the doses) reach
  free_of <- function(ro) { fr <- setdiff(reach(c(obs[ro], unlist(lapply(dose, function(d) unlist(d[-1]))))), c(cat_free, epsn))
    fr <- fr[!grepl("(Stdev|StDev|SD)$", fr)]
    if (length(covs)) fr <- fr[!vapply(fr, function(n) any(grepl(paste0("^d[A-Za-z0-9_]+d(", paste(covs, collapse = "|"), ")[0-9]*$"), n)), TRUE)]
    fr }
  # integration steps of the fits below: 400 over the whole curve is too coarse for a long study with a fast absorption (28 days:
  # 1.65 h per step; Ka = 2 /h then blows up and the fit never left its starting values). The steps are doubled (at most 3200)
  # until the curves at the starting values no longer change (2 %)
  nst4 <- function(pp, bys) { bys <- bys[!vapply(bys, is.null, TRUE)]; bys <- bys[unique(round(seq(1, length(bys), length.out = min(3L, length(bys)))))]
    cv <- function(n) unlist(lapply(bys, function(b) { p <- tryCatch(sim(pp, b$s, b$tu + b$t1, nst = n), error = function(e) NULL); if (is.null(p)) NA_real_ else as.vector(p) }))
    n <- 400; a <- cv(n); while (n < 3200) { b <- cv(2 * n); ok <- length(a) == length(b) && all(is.finite(a) == is.finite(b)) && { k <- is.finite(b); any(k) && all(abs(a[k] - b[k]) <= 0.02 * (abs(b[k]) + 0.01 * max(abs(b[k])))) }
      if (ok) break; n <- 2 * n; a <- b }; n }
  pk_fit <- function(par, only = NULL, free = NULL, maxit = 200L, resp = NULL) {
    if (!length(pk_obs) || is.null(ob)) stp("no continuous (PK) response")
    ro <- if (length(resp)) intersect(resp, pk_obs) else pk_obs; if (!length(ro)) stp("no such continuous response: ", paste(resp, collapse = ", "))
    gi <- pick(only); oc <- ob[ob$resp %in% ro & is.finite(ob$y) & ob$y > 0 & ob$t > 0 & ob$dose %in% groups[gi], , drop = FALSE]
    if (!nrow(oc)) stp("no positive PK observation in the strata shown")
    oc$v <- 1; oc$y <- log(oc$y)
    gfit(par, oc, intersect(if (length(free)) free else if (length(resp)) free_of(ro) else pk_free, names(fixv)), maxit, logp = TRUE) }
  # PK/PD: the PD response(s) resp fitted with every other parameter (the PK) fixed at par: least squares of the typical curve
  # of each stratum on the LINEAR scale, residuals scaled by the variance of each response. search = TRUE: first a coarse scan
  # of every PD parameter (positive ones x 10^(-2 ... 2), others +- 2 units), 2 sweeps, then the local fit (as the time-to-event
  # search). Quality r2 = 1 - SS(residual) / SS(total) of the stratum x time MEANS (times binned into 20 quantile bins when a
  # stratum has more than 40 distinct times): the typical curve should follow the mean response; good = r2 >= 0.6
  pd_free_of <- function(resp) { other <- setdiff(names(obs), resp)
    fr <- setdiff(reach(obs[resp]), c(if (length(other)) reach(c(obs[other], unlist(lapply(dose, function(d) unlist(d[-1]))))) else character(0), epsn))
    fr[!grepl("(Stdev|StDev|SD)$", fr)] }
  pd_fit <- function(par, resp, only = NULL, free = NULL, maxit = 200L, search = TRUE, sweeps = 2L) {
    if (is.null(ob)) stp("no observation")
    gi <- pick(only); oc <- ob[ob$resp %in% resp & is.finite(ob$y) & ob$dose %in% groups[gi], , drop = FALSE]
    if (!nrow(oc)) stp("no observation of ", paste(resp, collapse = ", "))
    free <- setdiff(intersect(if (length(free)) free else pd_free_of(resp), names(fixv)), fixfz); if (!length(free)) stp("no PD parameter to estimate")
    vy <- tapply(oc$y, oc$resp, stats::var); oc$v <- pmax(as.numeric(vy[oc$resp]), 1e-12)
    # cells for the quality: stratum x time (bins when > 40 times)
    oc$cell <- NA_character_
    for (g in unique(paste(oc$resp, oc$dose))) { w <- which(paste(oc$resp, oc$dose) == g); tu <- unique(oc$t[w])
      tb <- if (length(tu) > 40L) { br <- unique(stats::quantile(oc$t[w], seq(0, 1, length.out = 21))); as.character(cut(oc$t[w], br, include.lowest = TRUE)) } else as.character(oc$t[w])
      oc$cell[w] <- paste(g, tb) }
    val <- function(nm) if (!is.null(par[[nm]])) as.numeric(par[[nm]]) else fixv[[nm]]
    x0 <- vapply(free, val, 0); lo <- vapply(free, function(nm) { v <- fixlo[[nm]]; if (is.null(v) || !is.finite(v)) -Inf else v }, 0)
    hi <- vapply(free, function(nm) { v <- fixhi[[nm]]; if (is.null(v) || !is.finite(v)) Inf else v }, 0)
    lo2 <- ifelse(is.finite(lo), lo + 1e-8 * pmax(1, abs(lo)), lo)
    # logit-scale parameters (logitImax ...): kept within -7 ... 7 (0.001 ... 0.999), else the additive steps of the scan run
    # off onto the flat plateau (logit 50 = 1.000) where nothing changes any more
    lgt <- grepl("logit", sub("^tv", "", free), ignore.case = TRUE); lo2[lgt] <- pmax(lo2[lgt], -7); hi[lgt] <- pmin(hi[lgt], 7)
    x0 <- pmin(pmax(x0, lo2), hi)
    bys <- lapply(which(groups %in% unique(oc$dose)), function(i) { z <- oc[oc$dose == groups[i], , drop = FALSE]
      list(s = rep_id[[i]], t1 = rep_seg$org[i], tu = sort(unique(z$t)), z = z) })
    nS <- nst4(utils::modifyList(as.list(par), as.list(stats::setNames(x0, free))), bys)
    pred <- function(x) { pp <- par; pp[free] <- as.list(x)
      out <- rep(NA_real_, nrow(oc))
      for (b in bys) { pr <- tryCatch(sim(pp, b$s, b$tu + b$t1, nst = nS), error = function(e) NULL); if (is.null(pr)) return(NULL)
        w <- which(oc$dose == b$z$dose[1]); out[w] <- pr[cbind(match(oc$t[w], b$tu), match(oc$resp[w], colnames(pr)))] }
      out }
    obj <- function(x) { p <- pred(x); if (is.null(p) || any(!is.finite(p))) return(1e10); s2 <- sum((p - oc$y)^2 / oc$v); if (is.finite(s2)) s2 else 1e10 }
    r2f <- function(x) { p <- pred(x); if (is.null(p) || any(!is.finite(p))) return(NA_real_)
      mo <- tapply(oc$y, oc$cell, mean); mp <- tapply(p, oc$cell, mean); rs <- names(mo)
      rr <- vapply(strsplit(rs, " "), `[`, "", 1); gm2 <- tapply(oc$y, oc$resp, mean)[rr]
      sst <- sum((mo - gm2)^2); if (sst <= 0) return(NA_real_); 1 - sum((mo - mp[rs])^2) / sst }
    s0 <- obj(x0); xs <- x0; ss <- s0; nev <- 1L
    if (isTRUE(search)) {
      pos <- is.finite(lo) & lo >= 0
      for (sw in seq_len(sweeps)) { s_before <- ss
        for (k in seq_along(xs)) {
          cand <- if (pos[k]) xs[k] * 10^c(-2, -1.5, -1, -0.5, -0.25, 0.25, 0.5, 1, 1.5, 2)
                  else if (lgt[k]) xs[k] + c(-3, -2, -1, -0.5, -0.25, 0.25, 0.5, 1, 2, 3)
                  else xs[k] + c(-2, -1, -0.5, -0.25, 0.25, 0.5, 1, 2) * max(1, abs(xs[k]))
          cand <- unique(pmin(pmax(cand, lo2[k]), hi[k]))
          for (v in cand) { x <- xs; x[k] <- v; s <- obj(x); nev <- nev + 1L; if (is.finite(s) && s < ss) { ss <- s; xs <- x } } }
        if (s_before - ss < 1e-3 * max(ss, 1e-8)) break } }
    r <- stats::optim(xs, obj, method = "L-BFGS-B", lower = lo2, upper = hi, control = list(maxit = maxit, parscale = pmax(abs(xs), 1e-3)))
    if (!is.finite(r$value) || r$value > ss) r <- list(par = xs, value = ss, convergence = 1L)
    r2 <- r2f(r$par); r20 <- r2f(x0)
    list(par = stats::setNames(r$par, free), start = stats::setNames(x0, free), searched = stats::setNames(xs, free), wsse = r$value, wsse0 = s0,
         wsse_search = ss, n = nrow(oc), conv = r$convergence, r2 = r2, r2_start = r20, good = is.finite(r2) && r2 >= 0.6, evals = nev) }
  logit_fit <- function(par, only = NULL, free = NULL, maxit = 200L) {
    if (!length(catr) || is.null(ob)) stp("no categorical response")
    gi <- pick(only); oc <- ob[ob$resp %in% names(catr) & is.finite(ob$y) & ob$dose %in% groups[gi], , drop = FALSE]
    if (!nrow(oc)) stp("no categorical observation in the strata shown")
    gfit(par, oc, intersect(if (length(free)) free else cat_free, names(fixv)), maxit) }
  # time to event: the hazard parameters fitted to the Kaplan-Meier of each stratum (least squares on S(t) at the KM steps),
  # the prediction = the population survival (mean over simulated subjects) or the typical one without random effects;
  # every other parameter (PK) fixed at par. free = fixef names; default: those reached by the hazard and NOT by any other response
  tte_free <- if (length(tte)) { other <- setdiff(names(obs), names(tte))
    setdiff(reach(obs[names(tte)]), c(if (length(other)) reach(c(obs[other], unlist(lapply(dose, function(d) unlist(d[-1]))))) else character(0), epsn)) } else character(0)
  # SEARCH (search = TRUE, the default): a local fit from a poor start stays on a flat region (the survival stays at 1, or
  # falls to 0 before the first Kaplan-Meier step: the SSE does not change with the parameters). So first a coarse scan, one
  # parameter at a time, of its value x 10^(-3 ... 3) (positive parameters; others +- 3 units), 2 sweeps, each keeping the
  # best value - then the local fit from the best point. good = the root mean square distance between the predicted and the
  # observed Kaplan-Meier <= 0.08 (else: no good region found -> the user moves the sliders himself)
  tte_fit <- function(par, only = NULL, free = NULL, maxit = 100L, n = 40L, search = TRUE, sweeps = 2L) {
    if (!length(tte) || is.null(ob)) stp("no time-to-event response")
    gi <- pick(only); oc <- ob[ob$resp %in% names(tte) & is.finite(ob$y) & ob$dose %in% groups[gi], , drop = FALSE]
    if (!nrow(oc)) stp("no time-to-event observation in the strata shown")
    free <- setdiff(intersect(if (length(free)) free else tte_free, names(fixv)), fixfz); if (!length(free)) stp("no hazard parameter to estimate")
    val <- function(nm) if (!is.null(par[[nm]])) as.numeric(par[[nm]]) else fixv[[nm]]
    x0 <- vapply(free, val, 0); lo <- vapply(free, function(nm) { v <- fixlo[[nm]]; if (is.null(v) || !is.finite(v)) -Inf else v }, 0)
    hi <- vapply(free, function(nm) { v <- fixhi[[nm]]; if (is.null(v) || !is.finite(v)) Inf else v }, 0)
    lo2 <- ifelse(is.finite(lo), lo + 1e-8 * pmax(1, abs(lo)), lo); x0 <- pmin(pmax(x0, lo2), hi)
    bys <- lapply(which(groups %in% unique(oc$dose)), function(i) { z <- oc[oc$dose == groups[i], , drop = FALSE]
      list(s = rep_id[[i]], t1 = rep_seg$org[i], tu = sort(unique(z$t)), z = z) })
    obj <- function(x) { pp <- par; pp[free] <- as.list(x); s2 <- 0
      for (b in bys) { tg <- b$tu + b$t1
        pr <- tryCatch({ P2 <- tte_pop(pp, b$s, tg, n); if (is.null(P2)) { P1 <- sim(pp, b$s, tg, nst = 400); P1[, names(tte), drop = FALSE] } else P2 },
                       error = function(e) NULL)
        if (is.null(pr)) return(1e10); pr <- matrix(pr, ncol = length(tte), dimnames = list(NULL, names(tte)))
        p <- pr[cbind(match(b$z$t, b$tu), match(b$z$resp, colnames(pr)))]
        if (any(!is.finite(p))) return(1e10); s2 <- s2 + sum((p - b$z$y)^2) }
      s2 }
    s0 <- obj(x0); xs <- x0; ss <- s0; nev <- 1L
    if (isTRUE(search)) {
      pos <- is.finite(lo) & lo >= 0
      for (sw in seq_len(sweeps)) { s_before <- ss
        for (k in seq_along(xs)) {
          cand <- if (pos[k]) xs[k] * 10^c(-3, -2, -1.5, -1, -0.5, -0.25, 0.25, 0.5, 1, 1.5, 2, 3)
                  else xs[k] + c(-3, -2, -1, -0.5, -0.25, 0.25, 0.5, 1, 2, 3) * max(1, abs(xs[k]))
          cand <- unique(pmin(pmax(cand, lo2[k]), hi[k]))
          for (v in cand) { x <- xs; x[k] <- v; s <- obj(x); nev <- nev + 1L; if (is.finite(s) && s < ss) { ss <- s; xs <- x } } }
        if (s_before - ss < 1e-3 * max(ss, 1e-8)) break } }
    r <- stats::optim(xs, obj, method = "L-BFGS-B", lower = lo2, upper = hi, control = list(maxit = maxit, parscale = pmax(abs(xs), 1e-3)))
    if (!is.finite(r$value) || r$value > ss) r <- list(par = xs, value = ss, convergence = 1L)
    rmse <- sqrt(r$value / nrow(oc))
    list(par = stats::setNames(r$par, free), start = stats::setNames(x0, free), searched = stats::setNames(xs, free), wsse = r$value, wsse0 = s0,
         wsse_search = ss, n = nrow(oc), conv = r$convergence, rmse = rmse, good = is.finite(rmse) && rmse <= 0.08, evals = nev) }
  # many parameters (more than 10: several routes, split doses ...): Levenberg-Marquardt least squares, a few iterations where the
  # general optimiser needs hundreds. Positive parameters move on the log scale (at most a factor e^1.5 per iteration), logits stay
  # within -7 ... 7; stops when the sum of squares changes by less than 0.01 % twice, or after 90 s (the best point is kept)
  gfit_lm <- function(par, free, x0, lo, hi, bys, pfloor, logp, maxit, tmax = 90) {
    lgt <- grepl("logit", free, ignore.case = TRUE); ps <- !lgt & lo >= 0 & x0 > 0
    lo[lgt] <- pmax(lo[lgt], -7); hi[lgt] <- pmin(hi[lgt], 7)
    lt <- ifelse(ps, log(pmax(lo, x0 * 1e-6)), lo); ht <- ifelse(ps, log(pmin(hi, x0 * 1e6)), hi); names(lt) <- names(ht) <- free
    un <- function(z) ifelse(ps, exp(z), z); nS <- nst4(utils::modifyList(as.list(par), as.list(stats::setNames(x0, free))), bys)
    res <- function(z) { pp <- par; pp[free] <- as.list(un(z)); out <- numeric(0)
      for (b in bys) { pr <- tryCatch(sim(pp, b$s, b$tu + b$t1, nst = nS), error = function(e) NULL); if (is.null(pr)) return(NULL)
        p <- pr[cbind(match(b$z$t, b$tu), match(b$z$resp, colnames(pr)))]; if (any(!is.finite(p))) return(NULL)
        if (logp) p <- log(pmax(p, pfloor)); out <- c(out, (p - b$z$y) / sqrt(b$z$v)) }
      out }
    z <- pmin(pmax(ifelse(ps, log(x0), x0), lt), ht); r0 <- res(z); if (is.null(r0)) stp("the curve cannot be computed at the starting values")
    ss <- s0 <- sum(r0^2); lam <- 0.01; small <- 0L; conv <- 1L; clock <- proc.time()[["elapsed"]]
    for (it in seq_len(maxit)) {
      J <- vapply(seq_along(z), function(j) { d <- if (z[j] + 1e-4 > ht[j]) -1e-4 else 1e-4; q <- z; q[j] <- q[j] + d; a <- res(q); if (is.null(a)) numeric(length(r0)) else (a - r0) / d }, r0)
      A <- crossprod(J); g <- drop(crossprod(J, r0)); moved <- FALSE; was <- ss
      for (k in 1:8) { st <- tryCatch(solve(A + lam * diag(pmax(diag(A), 1e-6 * max(diag(A)), 1e-12), length(z)), -g), error = function(e) NULL)
        if (!is.null(st)) { q <- pmin(pmax(z + pmin(pmax(st, -1.5), 1.5), lt), ht); a <- res(q)
          if (!is.null(a) && sum(a^2) < ss) { z <- q; r0 <- a; ss <- sum(a^2); lam <- max(lam / 5, 1e-8); moved <- TRUE; break } }
        lam <- lam * 5 }
      small <- if ((was - ss) < 1e-4 * was) small + 1L else 0L
      if (!moved || small >= 2L) { conv <- 0L; break }
      if (proc.time()[["elapsed"]] - clock > tmax) break }
    list(par = stats::setNames(un(z), free), start = stats::setNames(x0, free), wsse = ss, wsse0 = s0, n = length(r0), conv = conv) }
  # weighted least squares of the typical curve of each stratum on the rows oc (dose, t, y, resp, v); logp: log(prediction)
  gfit <- function(par, oc, free, maxit, logp = FALSE) {
    free <- setdiff(free, fixfz); if (!length(free)) stp("no parameter to estimate (all frozen?)")
    gi <- which(groups %in% unique(oc$dose))
    val <- function(n) if (!is.null(par[[n]])) as.numeric(par[[n]]) else fixv[[n]]
    x0 <- vapply(free, val, 0); lo <- vapply(free, function(n) { v <- fixlo[[n]]; if (is.null(v) || !is.finite(v)) -Inf else v }, 0)
    hi <- vapply(free, function(n) { v <- fixhi[[n]]; if (is.null(v) || !is.finite(v)) Inf else v }, 0)
    lo2 <- ifelse(is.finite(lo), lo + 1e-8 * pmax(1, abs(lo)), lo); x0 <- pmin(pmax(x0, lo2), hi)
    bys <- lapply(gi, function(i) { z <- oc[oc$dose == groups[i], , drop = FALSE]; if (!nrow(z)) return(NULL)
      list(s = rep_id[[i]], t1 = rep_seg$org[i], tu = sort(unique(z$t)), z = z) }); bys <- bys[!vapply(bys, is.null, TRUE)]
    # log scale: a prediction of 0 (before a lag time, before the first dose) is floored at 1 % of the smallest observation
    # (a large but finite residual that moves Tlag below that time) instead of rejecting the whole curve
    pfloor <- if (logp) exp(min(oc$y)) * 0.01 else 0
    nS <- if (length(free) > 10L && maxit > 0L) 400 else nst4(utils::modifyList(as.list(par), as.list(stats::setNames(x0, free))), bys)
    obj <- function(x) { pp <- par; pp[free] <- as.list(x); s2 <- 0
      for (b in bys) { pr <- tryCatch(sim(pp, b$s, b$tu + b$t1, nst = nS), error = function(e) NULL); if (is.null(pr)) return(1e10)
        p <- pr[cbind(match(b$z$t, b$tu), match(b$z$resp, colnames(pr)))]
        if (logp) { if (any(!is.finite(p))) return(1e10); p <- log(pmax(p, pfloor)) }
        s2 <- s2 + sum((p - b$z$y)^2 / b$z$v) }
      if (is.finite(s2)) s2 else 1e10 }
    if (length(free) > 10L && maxit > 0L) return(gfit_lm(par, free, x0, lo2, hi, bys, pfloor, logp, maxit))
    s0 <- obj(x0)
    r <- stats::optim(x0, obj, method = "L-BFGS-B", lower = lo2, upper = hi, control = list(maxit = maxit, parscale = pmax(abs(x0), 0.1)))
    list(par = stats::setNames(r$par, free), start = stats::setNames(x0, free), wsse = r$value, wsse0 = s0, n = nrow(oc), conv = r$convergence) }
  # ---- continuous-time MARKOV process: initial estimates on the PROPORTION scale -------------------------------------
  # observed: every pair of consecutive records of a subject (stratum, state i at t0, state j at t1); per stratum x from-state
  # i x interval: n = subjects in i at t0, P_obs(j | i) = the fraction of them in j at t1, for EVERY pair (i, j).
  # predicted: the typical subject of the stratum (its doses -> its PK, etas 0); the state probabilities start at 1 in i at t0
  # (= the doafter reset of the fit PML) and are carried to t1 with the rates of each time (they may depend on C):
  # dP/dt = P Q(t), Q[i, ] = the derivatives of the states with the state compartments at 1 in i and 0 elsewhere.
  # Different intervals (missed visits, other schedules): predicted per interval and averaged over the pairs of a cell;
  # more than 40 distinct intervals in a stratum -> cells = 25 quantile bins of t1
  MKG <- NULL                                                      # Markov strata: key, representative subject, its origin
  mk_pairs <- if (!is.null(mkv)) local({ y <- D$mk_y; w <- which(is.finite(y) & is.finite(D$t))
    if (!length(w)) stp("no observed state of ", mkv$o)
    v <- if (is.null(sv)) rep("", length(w)) else sv[w]; s <- as.character(D$id[w]); j <- match(paste(s, v), paste(seg$s, seg$v))
    X <- data.frame(s = s, key = seg$key[j], v = v, t = D$t[w] - seg$org[j], y = y[w], stringsAsFactors = FALSE)
    X <- X[!is.na(X$key), , drop = FALSE]
    # strata of the transitions: subjects who stop early (dropout) have fewer doses than the others -> another dosing
    # pattern, but the doses after their last record cannot change their intervals: a subject joins the stratum of a
    # subject (same value of the stratification column) whose doses BEGIN with all of its own doses up to its last record;
    # that longest subject is the representative (its doses -> the PK of the stratum)
    am <- Reduce(`+`, lapply(dcols, function(k) { a <- D[[paste0("d_", k)]]; ifelse(is.na(a) | a <= 0, 0, a) }), 0)
    dl <- function(sn, org, tend) { w <- which(D$id == sn & am > 0 & D$t <= org + tend + 1e-9); if (!length(w)) return(character(0))
      o <- order(D$t[w]); paste(signif(D$t[w][o] - org, 6), signif(am[w][o], 6)) }
    subj <- unique(X[, c("s", "v")]); subj$org <- seg$org[match(paste(subj$s, subj$v), paste(seg$s, seg$v))]
    subj$tend <- vapply(seq_len(nrow(subj)), function(k) max(X$t[X$s == subj$s[k] & X$v == subj$v[k]]), 0)
    subj$doses <- lapply(seq_len(nrow(subj)), function(k) dl(subj$s[k], subj$org[k], subj$tend[k]))
    subj$all <- lapply(seq_len(nrow(subj)), function(k) dl(subj$s[k], subj$org[k], Inf))
    subj$rep <- NA_character_
    for (vv in unique(subj$v)) { w <- which(subj$v == vv); w <- w[order(-subj$tend[w], -lengths(subj$all[w]))]; reps <- integer(0)
      for (k in w) { hit <- reps[vapply(reps, function(r) { a <- subj$doses[[k]]; b <- subj$all[[r]]; length(a) <= length(b) && identical(a, b[seq_along(a)]) }, TRUE)]
        if (length(hit)) subj$rep[k] <- subj$s[hit[1]] else { reps <- c(reps, k); subj$rep[k] <- subj$s[k] } } }
    rk <- match(paste(subj$rep, subj$v), paste(seg$s, seg$v))
    subj$key <- ifelse(nzchar(subj$v) & sconst, subj$v, seg$key[rk]); subj$rorg <- seg$org[rk]
    MKG <<- unique(data.frame(key = subj$key, s = subj$rep, org = subj$rorg, stringsAsFactors = FALSE))
    MKG <<- MKG[!duplicated(MKG$key), , drop = FALSE]
    X$key <- subj$key[match(paste(X$s, X$v), paste(subj$s, subj$v))]
    X <- X[order(match(X$s, unique(X$s)), X$t), , drop = FALSE]; n <- nrow(X)
    if (n < 2) stp("fewer than 2 observed states")
    k <- which(X$s[-n] == X$s[-1] & X$key[-n] == X$key[-1] & X$t[-1] > X$t[-n])
    P <- data.frame(key = X$key[k], t0 = round(X$t[k], 6), t1 = round(X$t[k + 1L], 6), from = X$y[k], to = X$y[k + 1L], stringsAsFactors = FALSE)
    P$cell <- NA_character_; P$tc <- NA_real_
    for (g in unique(P$key)) { w <- which(P$key == g); iv <- paste(P$t0[w], P$t1[w])
      if (length(unique(iv)) <= 40L) { P$cell[w] <- iv; P$tc[w] <- P$t1[w] }
      else { br <- unique(stats::quantile(P$t1[w], seq(0, 1, length.out = 26L), names = FALSE)); b <- findInterval(P$t1[w], br, rightmost.closed = TRUE, all.inside = TRUE)
        P$cell[w] <- paste("bin", b); P$tc[w] <- stats::ave(P$t1[w], b, FUN = stats::median) } }
    P }) else NULL
  mk_K <- if (!is.null(mkv)) length(mkv$states) else 0L
  mk_J <- if (!is.null(mkv)) match(mkv$states, states) else integer(0)
  mk_cd <- if (!is.null(mkv)) as.numeric(mkv$codes) else numeric(0)
  # transition matrices of the intervals ints (t0, t1 since the stratum origin) for the typical subject of group i:
  # array [interval, from, to]; attr "absorbing" = states nobody leaves (no rate out of them)
  # cache (an environment): the PK trajectory of each stratum kept between calls (the pre-fit moves only the transition
  # parameters, which the PK does not depend on)
  mk_vrhs <- local({ cache <- NULL; function() { if (!is.null(cache)) return(cache)
    head <- paste0("t <- tt; ", paste0(states, " <- y[, ", seq_len(ns), "L]", collapse = "; "), "; ",
                   if (length(defs)) paste0(dorder, " <- (", gsub("\\*\\*", "^", unlist(defs[dorder])), ")", collapse = "; ") else "")
    cache <<- paste0("function(tt, y) { ", head, "; cbind(", paste0("rep_len(", gsub("\\*\\*", "^", unlist(der[mkv$states])), ", N_)", collapse = ", "), ") }"); cache } })
  mk_tp <- function(par, i, ints, maxg = 1200L, cache = NULL, qbar = FALSE) { s <- MKG$s[i]; org <- MKG$org[i]; K <- mk_K
    a <- org + ints$t0; b <- org + ints$t1; ck <- paste(c(i, range(a), range(b), nrow(ints), sum(a), sum(b)), collapse = " ")
    T <- if (!is.null(cache)) cache[[ck]] else NULL
    if (is.null(T)) { lo <- min(a); hi <- max(b); dmin <- max(min(b - a), 1e-9); ng <- min(maxg, max(200L, ceiling((hi - lo) / (dmin / 8))))
      grid <- sort(unique(round(c(seq(lo, hi, length.out = ng + 1L), a, b), 9))); mid <- (grid[-1] + grid[-length(grid)]) / 2
      tq <- sort(unique(round(c(grid, mid), 9))); Y <- sim(par, s, tq, nst = 2000, states_out = TRUE)$Y
      T <- list(grid = grid, mid = mid, tq = tq, Y = Y); if (!is.null(cache)) assign(ck, T, envir = cache) }
    grid <- T$grid; mid <- T$mid; tq <- T$tq
    # the rates at every time of tq, all start states at once (vectorized derivatives of the state compartments)
    e <- sub_env(par, s); nq <- length(tq); assign("N_", nq, envir = e)
    vr <- eval(parse(text = mk_vrhs(), keep.source = FALSE)[[1]]); environment(vr) <- e
    QA <- array(0, c(nq, K, K))
    for (ii in seq_len(K)) { Yi <- T$Y; Yi[, mk_J] <- 0; Yi[, mk_J[ii]] <- 1; QA[, ii, ] <- vr(tq, Yi) }
    if (any(!is.finite(QA))) stp("transition rates not finite with these values")
    if (qbar) return(apply(QA, c(2, 3), mean))                     # the rates averaged over the observation period
    ig <- match(round(grid, 9), tq); im <- match(round(mid, 9), tq)
    ia <- match(round(a, 9), grid); ib <- match(round(b, 9), grid); out <- array(NA_real_, c(nrow(ints), K, K))
    # each grid step: P <- P expm(Q(mid) dt) (exponential midpoint: stable for any rate, exact while the rates are constant)
    expm <- function(A) { s <- max(0L, ceiling(log2(max(1, max(rowSums(abs(A)))))) + 1L); B <- A / 2^s; E <- diag(nrow(A)); T <- E
      for (k in 1:12) { T <- T %*% B / k; E <- E + T }; for (i in seq_len(s)) E <- E %*% E; E }
    EX <- lapply(seq_along(mid), function(g) expm(matrix(QA[im[g], , ], K) * (grid[g + 1L] - grid[g])))
    for (g0 in unique(ia)) { w <- which(ia == g0); Pm <- diag(K)
      for (g in g0:(max(ib[w]) - 1L)) { Pm <- Pm %*% EX[[g]]; for (r in w[ib[w] == g + 1L]) out[r, , ] <- Pm } }
    out[] <- pmin(pmax(out, 0), 1)
    attr(out, "absorbing") <- vapply(seq_len(K), function(ii) max(-QA[, ii, ii]) < 1e-12, TRUE)
    out }
  # one row per stratum x from-state i x cell x to-state j: n (subjects in i), nto (of them in j), obs = nto / n, pred
  # (absorbing from-states left out: nobody leaves them)
  mk_cells <- function(par, only = NULL, cache = NULL) { if (is.null(mkv)) stp("no Markov response")
    gi <- if (length(only) && any(MKG$key %in% only)) which(MKG$key %in% only) else seq_len(nrow(MKG)); res <- NULL
    gi <- gi[order(suppressWarnings(as.numeric(sub("^[^0-9]*([0-9]+(\\.[0-9]+)?).*$", "\\1", MKG$key[gi]))), MKG$key[gi])]
    for (i in gi) { P <- mk_pairs[mk_pairs$key == MKG$key[i], , drop = FALSE]; if (!nrow(P)) next
      iv <- unique(P[, c("t0", "t1")]); A <- mk_tp(par, i, iv, cache = cache); ab <- attr(A, "absorbing")
      r <- match(paste(P$t0, P$t1), paste(iv$t0, iv$t1)); fi <- match(P$from, mk_cd); ti <- match(P$to, mk_cd)
      ok <- !is.na(fi) & !is.na(ti); ok[ok] <- !ab[fi[ok]]; if (!any(ok)) next
      P <- P[ok, , drop = FALSE]; r <- r[ok]; fi <- fi[ok]; ti <- ti[ok]
      cl <- split(seq_len(nrow(P)), paste(fi, P$cell), drop = TRUE)
      res <- rbind(res, do.call(rbind, lapply(cl, function(w) { n <- length(w)
        data.frame(dose = MKG$key[i], from = mkv$codes[fi[w[1]]], to = mkv$codes, t = stats::median(P$tc[w]), t0 = stats::median(P$t0[w]), n = n,
                   nto = vapply(seq_len(mk_K), function(j) sum(ti[w] == j), 0), obs = vapply(seq_len(mk_K), function(j) sum(ti[w] == j) / n, 0),
                   pred = vapply(seq_len(mk_K), function(j) mean(A[cbind(r[w], fi[w], j)]), 0), stringsAsFactors = FALSE) }))) }
    if (is.null(res)) stp("no transition between two records in the strata shown")
    rownames(res) <- NULL; res[order(res$dose, res$from, res$t, res$to), , drop = FALSE] }
  # the transition parameters: the fixed effects reached by the state derivatives and NOT by the PK (other states, responses, doses)
  mk_free <- if (!is.null(mkv)) { oth <- setdiff(states, mkv$states)
    setdiff(reach(der[mkv$states]), c(reach(c(der[oth], obs, unlist(lapply(dose, function(d) unlist(d[-1]))))), epsn)) } else character(0)
  # pre-fit of the transition parameters (PK fixed at par): the proportions fitted by their multinomial deviance
  # G2 = 2 sum n P_obs log(P_obs / P_pred) over every cell and to-state (near the optimum the same weighting as the
  # chi-square sum n (P_obs - P_pred)^2 / P_pred, but it stays finite far from it: robust from poor starting values);
  # Nelder-Mead restarted until it no longer improves; positive parameters on the log scale
  mk_fit <- function(par, only = NULL, free = NULL, maxit = 400L) {
    free <- setdiff(intersect(if (length(free)) free else mk_free, names(fixv)), fixfz); if (!length(free)) stp("no transition parameter to estimate")
    val <- function(nm) if (!is.null(par[[nm]])) as.numeric(par[[nm]]) else fixv[[nm]]
    x0 <- vapply(free, val, 0); lo <- vapply(free, function(nm) { v <- fixlo[[nm]]; if (is.null(v) || !is.finite(v)) -Inf else v }, 0)
    hi <- vapply(free, function(nm) { v <- fixhi[[nm]]; if (is.null(v) || !is.finite(v)) Inf else v }, 0)
    pos <- is.finite(lo) & lo >= 0; x0[pos] <- pmax(x0[pos], 1e-8); u0 <- ifelse(pos, log(x0), x0)
    tr <- function(u) pmin(ifelse(pos, exp(u), pmax(u, lo)), hi); nc <- 0L; cache <- new.env()
    obj <- function(u) { pp <- par; pp[free] <- as.list(tr(u))
      C <- tryCatch(mk_cells(pp, only, cache = cache), error = function(e) NULL); if (is.null(C) || !nrow(C)) return(1e10); nc <<- nrow(C)
      k <- C$nto > 0; v <- 2 * sum(C$nto[k] * log(C$obs[k] / pmin(pmax(C$pred[k], 1e-12), 1))); if (is.finite(v)) v else 1e10 }
    s0 <- obj(u0)
    # stage 1 (data time scale): the model rates averaged over the observation period matched to the rates of the data
    # (matrix logarithm of the pooled observed transition matrix over the typical interval; else transitions / time at
    # risk), log scale; the fit of the proportions starts from the better of this point and the current values
    # (very fast rates both ways reach equilibrium within each interval: a ridge where only their ratio matters)
    gi <- if (length(only) && any(MKG$key %in% only)) which(MKG$key %in% only) else seq_len(nrow(MKG))
    Pp <- mk_pairs[mk_pairs$key %in% MKG$key[gi], , drop = FALSE]; fi <- match(Pp$from, mk_cd); ti <- match(Pp$to, mk_cd); okp <- !is.na(fi) & !is.na(ti)
    N <- matrix(0, mk_K, mk_K); for (k in which(okp)) N[fi[k], ti[k]] <- N[fi[k], ti[k]] + 1
    dtp <- stats::median(Pp$t1 - Pp$t0); Qe <- NULL
    if (all(rowSums(N) > 0 | diag(N) == 0)) { Pe <- N / pmax(rowSums(N), 1); diag(Pe)[rowSums(N) == 0] <- 1
      ev <- tryCatch(eigen(Pe), error = function(e) NULL)
      if (!is.null(ev) && all(abs(Im(ev$values)) < 1e-10) && all(Re(ev$values) > 1e-6)) {
        L <- Re(ev$vectors %*% diag(log(Re(ev$values)), mk_K) %*% solve(ev$vectors)) / dtp; L0 <- L; diag(L0) <- 0; if (all(L0 > -1e-8)) Qe <- pmax(L0, 0) } }
    if (is.null(Qe)) { tr_ <- vapply(seq_len(mk_K), function(i) sum((Pp$t1 - Pp$t0)[okp & fi == i]), 0); Qe <- N / pmax(tr_, 1e-12); diag(Qe) <- 0 }
    qcache <- new.env()
    qbar <- function(u) { pp <- par; pp[free] <- as.list(tr(u)); Reduce(`+`, lapply(gi, function(i) {
      P <- mk_pairs[mk_pairs$key == MKG$key[i], , drop = FALSE]; mk_tp(pp, i, unique(P[, c("t0", "t1")]), cache = qcache, qbar = TRUE) })) / length(gi) }
    Q0 <- tryCatch(qbar(u0), error = function(e) NULL)
    if (!is.null(Q0)) { pat <- which(row(Q0) != col(Q0) & (abs(Q0) > 0 | Qe > 0), arr.ind = TRUE)
      if (nrow(pat)) { qobj <- function(u) { Q <- tryCatch(qbar(u), error = function(e) NULL); if (is.null(Q)) return(1e10)
          v <- sum((log(pmax(Q[pat], 0) + 1e-6) - log(Qe[pat] + 1e-6))^2); if (is.finite(v)) v else 1e10 }
        # smooth objective: BFGS converges in many dimensions (4 states = 12 rates) where Nelder-Mead stalls; the better of both
        q1 <- if (length(u0) == 1L) list(par = stats::optimize(qobj, c(u0 - 8, u0 + 8))$minimum) else {
          qa <- tryCatch(stats::optim(u0, qobj, method = "BFGS", control = list(maxit = 500L)), error = function(e) NULL)
          qb <- stats::optim(if (is.null(qa)) u0 else qa$par, qobj, method = "Nelder-Mead", control = list(maxit = 600L))
          if (!is.null(qa) && qa$value < qb$value) qa else qb }
        s1 <- obj(q1$par); if (is.finite(s1) && s1 < s0) u0 <- q1$par } }
    s_start <- obj(u0)
    # small ridge (0.1 per squared log unit) toward the starting point: a direction the data cannot determine (e.g. Emax and
    # EC50 with one dose level: only their ratio) stays near its start instead of drifting to absurd values; negligible for
    # the parameters the proportions do determine. The value reported is the deviance without it.
    us <- u0; objr <- function(u) obj(u) + 0.1 * sum((u - us)^2)
    r <- if (length(u0) == 1L) { o <- stats::optimize(obj, c(u0 - 6, u0 + 6), tol = 1e-4); list(par = o$minimum, value = o$objective, convergence = 0L) }
         else { r <- list(par = u0, value = objr(u0), convergence = 1L)
           # BFGS first (smooth deviance, fast in many dimensions), then Nelder-Mead restarts to polish / escape a kink
           rb <- tryCatch(stats::optim(u0, objr, method = "BFGS", control = list(maxit = 200L, reltol = 1e-10)), error = function(e) NULL)
           if (!is.null(rb) && is.finite(rb$value) && rb$value < r$value) r <- rb
           for (k in 1:6) { r2 <- stats::optim(r$par, objr, method = "Nelder-Mead", control = list(maxit = maxit, reltol = 1e-8))
             gain <- r$value - r2$value; r <- r2; if (gain < 1e-3 * max(1, abs(r2$value)) && r2$convergence == 0) break }
           r }
    list(par = stats::setNames(tr(r$par), free), start = stats::setNames(x0, free), wsse = obj(r$par), wsse0 = s0, n = nc, conv = r$convergence) }
  invisible(curve(list()))                                        # fails here (-> engine) if something cannot be computed
  if (!is.null(mkv)) invisible(mk_cells(list()))
  list(curve = curve, check = check, band = band, omega = om, groups = groups, cats = names(catr), cat_free = cat_free, logit_fit = logit_fit,
       pk_obs = pk_obs, pk_free = pk_free, pk_fit = pk_fit, pd_fit = pd_fit, pd_free_of = pd_free_of, free_of = free_of,ttes = names(tte), tte_free = tte_free, tte_fit = tte_fit, tte_n = tte_n, tte_simulate = tte_simulate, tte_vpc = tte_vpc,
       mkv = mkv, mk_cells = mk_cells, mk_free = mk_free, mk_fit = mk_fit,
       typ = function(par, s, times) sim(par, s, times))            # the typical curve of subject s (its doses) at any times (search of the starting values)
}
#<<< QC piece S20
#>>> QC piece S22: lines 5090-5149 of step3_make_mmdl_from_mdl.R

# play with the initial values of EDITED code: sliders for every fixef that is not frozen, curve drawn by
# the engine on request; the accepted values are written into the edited file
fm_tune_custom <- function(ef, res, ctx, obs0 = NULL) {          # obs0: observed data when there is no fit yet
  txt <- readLines(ef, warn = FALSE); i1 <- which(txt == "##MODEL")[1]; j <- grep("^##", txt); i2 <- j[j > i1][1]
  if (is.na(i1)) return(invisible(FALSE)); if (is.na(i2)) i2 <- length(txt) + 1L
  fx <- fm_fixefs(txt[(i1 + 1L):(i2 - 1L)]); fx <- fx[!fx$freeze & is.finite(fx$value), , drop = FALSE]
  if (!nrow(fx)) { cat("  no fixef to tune (all frozen?)\n"); return(invisible(FALSE)) }
  bd <- getOption("pkwf.bridge_dir")
  if (is.null(bd)) { cat("  (console: change the values in the fixef lines of the file; the engine preview is in the app)\n"); return(invisible(FALSE)) }
  sp <- t(vapply(seq_len(nrow(fx)), function(i) fm_slider_spec(fx$value[i], fx$lower[i], fx$upper[i], fx$name[i]), numeric(4)))
  # observed data: from the fit before the edit (DV, time after dose, dose per subject)
  fd <- res$fit_dir; r <- tryCatch(utils::read.csv(file.path(fd, "residuals.csv")), error = function(e) NULL)
  d <- tryCatch(utils::read.csv(file.path(fd, "doses.csv")), error = function(e) NULL)
  obs <- if (!is.null(obs0)) obs0 else if (is.null(r)) data.frame(id = character(0), dose = numeric(0), t = numeric(0), y = numeric(0)) else {
    dl <- if (!is.null(d) && nrow(d)) { d1 <- d[!duplicated(d$ID), ]; stats::setNames(d1$amt, d1$ID) } else NULL
    data.frame(id = as.character(r$ID), dose = if (!is.null(dl)) unname(dl[as.character(r$ID)]) else 1,
               t = if ("TAD" %in% names(r) && any(is.finite(r$TAD))) r$TAD else r$IVAR, y = r$DV,
               resp = if ("ObsName" %in% names(r)) as.character(r$ObsName) else ctx$r, stringsAsFactors = FALSE) }
  wroot <- file.path(Sys.getenv("TEMP", tempdir()), sprintf("pkprev_%d", Sys.getpid()))     # short path (260-character limit)
  env <- .portable_env(c("fm_engine_preview", "fm_set_fixefs"), list(tmpl = txt, data_file = normalizePath(ctx$S$path, winslash = "/"), wroot = wroot))
  pf <- function(par) fm_engine_preview(par, tmpl, data_file, wroot)
  cf <- function(par) { l <- tmpl; i1 <- which(l == "##MODEL")[1]; j <- grep("^##", l); i2 <- j[j > i1][1]; if (is.na(i2)) i2 <- length(l) + 1L
    fm_set_fixefs(l[(i1 + 1L):(i2 - 1L)], par) }
  environment(pf) <- env; environment(cf) <- env
  # FAST curve: the model computed in R (live with the sliders), checked once against the NLME engine at the start values
  fast <- NULL; mapl <- grep("^##MAP", txt, value = TRUE)
  if (length(mapl)) {
    fast <- tryCatch(fm_fast_sim(txt[(i1 + 1L):(i2 - 1L)], strsplit(trimws(sub("^##MAP", "", mapl[1])), "\\s+")[[1]], ctx$S$data),
                     error = function(e) { cat("  (live R curve not possible here:", conditionMessage(e), "-> the NLME engine draws the curve)\n"); NULL })
    if (!is.null(fast)) {
      cat("  checking the live R curve against the NLME engine (once, about 10 s) ...\n")
      dif <- tryCatch(fast$check(attr(fm_engine_preview(list(), txt, normalizePath(ctx$S$path, winslash = "/"), wroot), "rows")),
                      error = function(e) { cat("  (engine check failed:", conditionMessage(e), ")\n"); NA })
      if (is.na(dif) || dif > 2) { cat(sprintf("  the R curve differs from the engine (%s %%) -> the NLME engine draws the curve\n", signif(dif, 3))); fast <- NULL }
      else cat(sprintf("  live R curve = NLME engine at the start values (max difference %s %%): the curve follows the sliders\n", signif(dif, 2)))
    }
  }
  if (!is.null(fast)) { pf <- fast$curve; obs <- attr(pf(list()), "obs") }
  tf <- file.path(bd, sprintf("tune_edit_%s.rds", gsub("[^A-Za-z0-9]", "", tools::file_path_sans_ext(basename(ef)))))
  saveRDS(list(title = paste(if (is.null(res)) "Initial estimates of the model -" else "Initial estimates of the edited code -", basename(ef),
                             if (is.null(fast)) "(curve drawn by the NLME engine)" else "(live curve; time since the first dose)"),
               params = data.frame(name = fx$name, label = sprintf("%s  [bounds %s .. %s]", fx$name,
                                     ifelse(is.finite(fx$lower), signif(fx$lower, 4), "-inf"), ifelse(is.finite(fx$upper), signif(fx$upper, 4), "+inf")),
                                   value = fx$value, lin = sp[, "lin"] == 1, min = sp[, "min"], max = sp[, "max"], step = sp[, "step"],
                                   stringsAsFactors = FALSE),
               obs = obs, pred = pf, code = cf, engine = is.null(fast), yscale = "Log", resp = ctx$r,
               xlab = if (is.null(fast)) "Time after dose" else "Time since the first dose"), tf)
  .S3$tune <- tf; on.exit(.S3$tune <- NULL, add = TRUE)
  .S3$qkey <- paste0("tune: ", basename(ef))
  ans <- .read_line(sprintf("Accept the initial estimates of the %s %s [values]: ", if (is.null(res)) "model" else "edited code", basename(ef)))
  .S3$tune <- NULL
  kv <- strsplit(strsplit(ans, ";", fixed = TRUE)[[1]], "=", fixed = TRUE)
  par <- list(); for (x in kv) if (length(x) == 2 && trimws(x[1]) %in% fx$name && is.finite(suppressWarnings(as.numeric(x[2])))) par[[trimws(x[1])]] <- as.numeric(x[2])
  if (length(par)) {
    txt[(i1 + 1L):(i2 - 1L)] <- fm_set_fixefs(txt[(i1 + 1L):(i2 - 1L)], par); writeLines(txt, ef)
    cat("Accepted initial estimates:", paste(sprintf("%s = %s", names(par), signif(unlist(par), 4)), collapse = ", "), "\n")
  }
  invisible(TRUE)
}
#<<< QC piece S22
