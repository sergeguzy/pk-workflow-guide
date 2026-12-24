###############################################################################################
#  QC STEP 06 - Structural model: compartments, absorption, elimination, residual error
#
#  Does:      Writes the PML model code and leads the choice of the model: 1, 2 or 3
#             compartments, absorption, linear or nonlinear elimination.
#  Input:     The starting values of step 05, the choices of the user
#  Output:    Model files (.mdl)
#  Check:     The PML code written for each model (function fm_mdl_lines); the order of the
#             tests (function run_first_model)
#
#  Source:    03_mdl_to_mmdl/step3_make_mmdl_from_mdl.R (copied word for word; do not edit
#             here)
#
#  Functions: fm_geo, fm_fmt, fm_elim_of, fm_elim_flux, fm_elim_short, fm_elim_tag, fm_lab,
#             fm_abs_of, fm_abs_tag, fm_abs_short, fm_dly_dist, fm_dly_fam, fm_dly_name,
#             fm_dly_sites, fm_dly_pars, fm_abs_stages, fm_ktr_start, fm_split_sites,
#             fm_split_pars, fm_sites_of, fm_site_pars, fm_abs_nested, fm_weib_sites,
#             fm_weib_pars, fm_weib_lags, fm_dp_map, fm_pig, fm_weib_ab, fm_weib_fracs,
#             fm_weib_logits, fm_pml_gamma, fm_ask_elim, fm_elim_init, fm_add_sd0,
#             fm_err_lines, fm_err_txt, fm_fix_ode, fm_absorption_phase, fm_custom_lines,
#             fm_mdl_lines, run_first_model, pkwf_root, pkwf_project_home,
#             pkwf_final_dataset, fm_custom_start, fm_code_names, fm_newpar_default,
#             fm_complete_params, fm_graph_file, fm_offer_edit, fm_edit_file
###############################################################################################

#>>> QC piece S06: lines 1895-2071 of step3_make_mmdl_from_mdl.R

# ----------------------------------------------------------------------------
# FIRST MODEL: 1 compartment, initial estimates from the NCA
#   A1 = central (IV dosepoint, infusion if a duration column is used),
#   Aa = depot with first-order absorption (Ka) and bioavailability in the
#   logit domain (bio = ilogit(logitbio)); residual error chosen by the user (Mixed by default).
#   Preview of the typical profile vs the observed mean -> change estimates
#   (the .mdl is rewritten) -> fit of the whole dataset -> GOF.
# ----------------------------------------------------------------------------
FM_ALPHA <- 0.001   # significance level of the likelihood ratio test between models

fm_geo <- function(v) { v <- v[is.finite(v) & v > 0]; if (length(v)) exp(mean(log(v))) else NA }
fm_fmt <- function(v) format(signif(v, 6), scientific = FALSE, trim = TRUE)

# ---- elimination from the central compartment (asked for EACH 1 / 2 / 3 compartment model) ----
#   linear : Cl * C                          (first order)
#   both   : Cl * C + Vmax * C / (Km + C)    (first order + Michaelis-Menten in parallel)
#   mm     : Vmax * C / (Km + C)             (Michaelis-Menten only)
FM_ELIM <- c(linear = "Linear only            (Cl * C)",
             both   = "Linear + nonlinear     (Cl * C + Vmax * C / (Km + C))",
             mm     = "Nonlinear only         (Michaelis-Menten: Vmax * C / (Km + C))")
fm_elim_of    <- function(e) if (is.null(e) || !length(e) || is.na(e[1]) || !nzchar(e[1])) "linear" else e[1]
fm_elim_flux  <- function(e) switch(fm_elim_of(e), linear = "Cl * C", mm = "Vmax * C / (Km + C)", both = "(Cl * C + Vmax * C / (Km + C))")
fm_elim_short <- function(e) switch(fm_elim_of(e), linear = "linear", mm = "Michaelis-Menten", both = "linear + Michaelis-Menten")
fm_elim_tag   <- function(e) switch(fm_elim_of(e), linear = "", mm = "_mm", both = "_lin_mm")
# label of a fitted model (models without $elim, e.g. a new response, keep the plain label)
fm_lab <- function(m) {
  if (isTRUE(m$custom$drawn)) return(sprintf("drawn model %s (%d compartment%s)", m$custom$name, m$ncmt, if (isTRUE(m$ncmt > 1)) "s" else ""))
  base <- sprintf("%d compartment%s", m$ncmt, if (isTRUE(m$ncmt > 1)) "s" else "")
  base <- if (is.null(m$elim)) base else paste0(base, ", ", fm_elim_short(m$elim), " elimination")
  if (!is.null(m$abs) && fm_abs_of(m$abs)$type != "first") base <- paste0(base, ", ", fm_abs_short(m$abs))
  if (!is.null(m$custom)) base <- paste0(base, ", edited code")
  base
}

# ---- ABSORPTION of the extravascular (oral) dose ------------------------------------------------
#   first   : dose -> Aa -> (Ka) -> central                                      (default)
#   chain   : dose -> n transit compartments (rate Ktr = n / MTT) -> Aabs -> (Ka) -> central
#   transit : PML transit statement: dose -> Ntr + 1 transit stages, Ktr = (Ntr + 1) / MTT -> Aa -> (Ka)
#             (Ntr estimated, may be fractional; checked with the NLME engine: transit(Ntr = 4) is identical
#              to an explicit chain of 5 compartments with Ktr = 5 / MTT)
#   MTT = mean transit time through the chain in all three cases, so its value is comparable.
#   weibull : the oral dose is split over k = 2 (double) or 3 (triple) release sites, each a Weibull release
#             straight into the central compartment (no Ka). Parametrized like a transit chain:
#                n_i = Ntr_i + 1 , Ktr_i  (MTT_i = n_i / Ktr_i)
#             and the classical Weibull parameters are computed from them (reported after the fit):
#                shape b_i = n_i^0.543  (same CV of the release time as a chain of n_i stages)
#                scale a_i = MTT_i / Gamma(1 + 1/b_i)  (same mean release time)
#             release hazard h_i = (b_i/a_i) * (tad/a_i)^(b_i - 1), tad = time after the last dose
#             fractions in the logit domain (always >= 0 and sum to 1):
#                double: F1 = ilogit(logitF1), F2 = 1 - F1                  (start logitF1 = 0 = 50 %)
#                triple: 2 cumulative logits CL1 = logitF1 <= CL2 = logitF1 + dlogitF2 (dlogitF2 >= 0)
#                        F1 = ilogit(CL1), F2 = ilogit(CL2) - ilogit(CL1), F3 = 1 - ilogit(CL2)
#             with an IV route too: each fraction x the bioavailability (bio * F_i).
#             The same dose column feeds every site (##MAP Aa=Aa AaW2=Aa ...; checked with the NLME engine).
#   split   : SPLIT of the oral dose over k = 2 or 3 absorption sites (depots Aa, AaS2, AaS3), each with its own
#             first-order rate Ka1, Ka2, Ka3 into the central compartment; same fractions (logit / cumulative
#             logits) and the same optional lag times per site (site i starts at Tlag1 + ... + Tlagi) as the
#             Weibull. First-order depots + dose point tlag work as they are for multiple doses (no clock needed).
#   delay   : DISTRIBUTED DELAY of the absorption (PML delayInfCpt, as in Phoenix). The dose arrives in the central
#             compartment spread out over time: the delay of each molecule is drawn from a distribution with
#                mean delay time MDT_i  and  shape n_i = Ntr_i + 1
#             so the spread is the same as a chain of n_i transit stages (CV = 1 / sqrt(n_i)) and MDT is comparable
#             with the MTT of the transit models. dist = Gamma (Ntr = 0 is the ordinary first-order absorption) or
#             InverseGaussian (its shape argument is n_i itself, written Dn_i = Ntr_i + 1).
#             k = 2 / 3 parallel pathways split the SAME dose, with the same logit fractions as the Weibull; the
#             central compartment is then written in k pieces (A1, AcD2, AcD3) with C = (A1 + AcD2 + ...) / V and
#             all the elimination / distribution on the first piece (exactly as in the Phoenix example; checked
#             against the exact convolution with the NLME engine: agreement to 0.0003 % of the peak).
fm_abs_of    <- function(a) if (is.null(a) || is.null(a$type)) list(type = "first") else a
fm_abs_tag   <- function(a) { a <- fm_abs_of(a); switch(a$type, first = if (isTRUE(a$lag)) "_lag" else "", chain = sprintf("_tr%d", as.integer(a$n)), transit = "_transit",
  weibull = paste0("_weib", as.integer(a$k), if (isTRUE(a$lag)) "lag" else ""),
  delay = paste0("_", fm_dly_fam(a), as.integer(a$k)),
  split = paste0("_split", as.integer(a$k), if (isTRUE(a$lag)) "lag" else "")) }
fm_abs_short <- function(a) { a <- fm_abs_of(a); switch(a$type, first = if (isTRUE(a$lag)) "first-order absorption with a lag time (Tlag)" else "first-order absorption",
  split  = sprintf("first-order absorption split over %d sites (Ka1..Ka%d%s)", as.integer(a$k), as.integer(a$k),
                    if (isTRUE(a$lag)) ", a lag time per site" else ""),
  chain   = sprintf("%d transit compartment%s + first-order absorption", as.integer(a$n), if (a$n > 1) "s" else ""),
  transit = "transit statement (estimated number of transit compartments) + first-order absorption",
  weibull = if (a$k == 1) sprintf("Weibull absorption (1 release site%s)", if (isTRUE(a$lag)) ", lag time" else "") else
            sprintf("%s Weibull absorption (%d release sites%s)", if (a$k == 3) "triple" else "double", as.integer(a$k),
                    if (isTRUE(a$lag)) ", a lag time per site" else ""),
  delay = sprintf("%s%s delay absorption (%d pathway%s, MDT and Ntr each)", if (a$k == 3) "triple " else if (a$k == 2) "double " else "",
                  fm_dly_name(a), as.integer(a$k), if (a$k > 1) "s" else "")) }
# the distribution of a distributed delay: "Gamma" (default) or "InverseGaussian"
fm_dly_dist <- function(a) { d <- fm_abs_of(a)$dist; if (is.null(d) || !nzchar(d)) "Gamma" else d }
fm_dly_fam  <- function(a) if (fm_dly_dist(a) == "InverseGaussian") "ig" else "gam"
fm_dly_name <- function(a) if (fm_dly_dist(a) == "InverseGaussian") "inverse Gaussian" else "gamma"
# the pieces of the central compartment, one per pathway (the first IS the central compartment)
fm_dly_sites <- function(k) c("A1", if (k >= 2) paste0("AcD", 2:k))
# parameters of a distributed delay with k pathways
fm_dly_pars  <- function(k) c(as.vector(rbind(paste0("MDT", 1:k), paste0("Ntr", 1:k))), if (k >= 2) "logitF1", if (k == 3) "dlogitF2")
fm_abs_stages <- function(a, est) { a <- fm_abs_of(a)                        # number of stages of the chain
  switch(a$type, first = 0, chain = as.numeric(a$n), transit = as.numeric(est$Ntr) + 1, weibull = 0, delay = 0, split = 0) }
# starting transit rate: a chain of N transit compartments: Ktr = N x Ka; the transit statement: the Ktr of the last chain fitted
# (cand = the models fitted so far; Ktr = N / MTT) with Ntr = N - 1 (at least 0.5), else Ntr = 3 and Ktr = (Ntr + 1) x Ka
fm_ktr_start <- function(abs, est, cand = list()) {
  ka <- suppressWarnings(as.numeric(est$Ka)[1]); if (!length(ka) || !is.finite(ka) || ka <= 0) ka <- NA_real_
  if (abs$type == "chain") return(list(N = abs$n, Ktr = abs$n * ka, Ntr = NULL, rule = "MTT = N / Ktr, Ktr = N x Ka", how = sprintf("(= %d x Ka, Ka = %s)", abs$n, signif(ka, 4))))
  p <- Filter(function(m) fm_abs_of(m$abs)$type == "chain", cand); p <- if (length(p)) p[[length(p)]]
  k <- if (!is.null(p) && isTRUE(is.finite(p$est$MTT) && p$est$MTT > 0)) p$abs$n / p$est$MTT else NA_real_
  if (is.finite(k)) { n <- max(p$abs$n - 1, 0.5); return(list(N = n + 1, Ktr = k, Ntr = n, rule = "MTT = (Ntr + 1) / Ktr, Ktr of the last chain", how = sprintf("(= the fitted Ktr of the model with %d transit compartment%s)", p$abs$n, if (p$abs$n > 1) "s" else ""))) }
  list(N = 4, Ktr = 4 * ka, Ntr = 3, rule = "MTT = (Ntr + 1) / Ktr, Ktr = (Ntr + 1) x Ka", how = sprintf("(= (Ntr + 1) x Ka, Ka = %s)", signif(ka, 4))) }
# split absorption: depots (Aa, AaS2, AaS3) and parameters (Ka_i, Tlag_i, fractions)
fm_split_sites <- function(ev, k) c(ev, if (k >= 2) paste0(ev, "S", 2:k))
fm_split_pars  <- function(k, lag = FALSE) c(paste0("Ka", seq_len(k)), if (lag) paste0("Tlag", seq_len(k)), "logitF1", if (k == 3) "dlogitF2")
# sites (dose compartments) and parameters of a multi-site absorption (Weibull or split)
fm_sites_of <- function(ev, ab) if (ab$type == "weibull") fm_weib_sites(ev, ab$k) else if (ab$type == "split") fm_split_sites(ev, ab$k) else
  if (ab$type == "delay") fm_dly_sites(ab$k) else ev
fm_site_pars <- function(ab) if (ab$type == "weibull") fm_weib_pars(ab$k, isTRUE(ab$lag)) else if (ab$type == "delay") fm_dly_pars(ab$k) else
  fm_split_pars(ab$k, isTRUE(ab$lag))
# is the absorption of model a nested in that of model b?  first in chain / transit; chain(n) in transit (Ntr = n - 1)
# (Weibull models: not nested in the others -> compared with the AIC)
fm_abs_nested <- function(aa, ab) { ta <- fm_abs_of(aa)$type; tb <- fm_abs_of(ab)$type
  la <- isTRUE(fm_abs_of(aa)$lag); lb <- isTRUE(fm_abs_of(ab)$lag)
  ka <- as.integer(fm_abs_of(aa)$k %||% 0); kb <- as.integer(fm_abs_of(ab)$k %||% 0)
  (ta == "first" && tb == "first" && !la && lb) ||                      # first-order in first-order + Tlag (Tlag = 0)
  (ta == "first" && !la && tb %in% c("chain", "transit")) || (ta == "chain" && tb == "transit") ||
  # distributed delay: 1 pathway nested in 2 nested in 3 (a fraction set to 0 / 1), same distribution;
  # the first-order absorption is the gamma delay with Ntr = 0 (NOT a special case of the inverse Gaussian)
  (ta == "delay" && tb == "delay" && identical(fm_dly_dist(aa), fm_dly_dist(ab)) && ka < kb) ||
  (ta == "first" && !la && tb == "delay" && fm_dly_dist(ab) == "Gamma" && kb == 1) }
# release sites (dose compartments) of a Weibull absorption: Aa, AaW2, AaW3
fm_weib_sites <- function(ev, k) c(ev, if (k >= 2) paste0(ev, "W", 2:k))
# parameters of a Weibull absorption with k sites
#   (lag = TRUE: + Tlag1 .. Tlagk; site i starts at Tlag1 + ... + Tlagi, so each site starts after the previous one)
fm_weib_pars <- function(k, lag = FALSE) c(as.vector(rbind(paste0("Ntr", 1:k), paste0("Ktr", 1:k))), if (lag) paste0("Tlag", 1:k),
                                           if (k >= 2) "logitF1", if (k == 3) "dlogitF2")
# cumulative lag time of each site from the Tlag increments (0 without lags)
fm_weib_lags <- function(est, k, lag) if (!isTRUE(lag)) rep(0, k) else
  cumsum(vapply(seq_len(k), function(i) { x <- est[[paste0("Tlag", i)]]; if (is.null(x) || !is.finite(x)) 0 else max(x, 0) }, 0))
# dataset mapping of the dose points (+ the extra Weibull sites, fed by the same dose column)
fm_dp_map <- function(ctx, M = ctx$M) {
  ab <- fm_abs_of(M$abs)
  if (ab$type == "delay" && !is.na(M$ev)) {               # the pieces of the central compartment are the dose points:
    other <- setdiff(ctx$dp, M$ev)                                          # the oral dose column feeds every one of them
    return(c(if (length(other)) paste0(other, "=", other), paste0(fm_dly_sites(as.integer(ab$k)), "=", M$ev))) }
  c(paste0(ctx$dp, "=", ctx$dp),
    if (ab$type %in% c("weibull", "split") && !is.na(M$ev) && ab$k >= 2) { s <- fm_sites_of(M$ev, ab)[-1]; paste0(s, "=", M$ev) })
}
# CDF of the inverse Gaussian distribution (mean mu, shape parameter lambda; variance mu^3 / lambda)
fm_pig <- function(x, mu, lambda) { x <- pmax(x, 0); s <- sqrt(lambda / pmax(x, 1e-12))
  p <- stats::pnorm(s * (x / mu - 1)) + exp(pmin(2 * lambda / mu, 700)) * stats::pnorm(-s * (x / mu + 1))
  ifelse(x <= 0, 0, pmin(pmax(p, 0), 1)) }
# classical Weibull parameters from (Ntr, Ktr):  b = (Ntr + 1)^0.543,  a = MTT / Gamma(1 + 1/b)
fm_weib_ab <- function(ntr, ktr) { n <- ntr + 1; b <- n^0.543; c(n = n, MTT = n / ktr, b = b, a = (n / ktr) / gamma(1 + 1 / b)) }
# fractions from the logit parameters (double: 1 logit; triple: 2 cumulative logits, d = increment >= 0)
fm_weib_fracs <- function(l1, d = NULL) { il <- function(x) 1 / (1 + exp(-x)); F1 <- il(l1)
  if (is.null(d) || !length(d) || is.na(d)) return(c(F1, 1 - F1)); F12 <- il(l1 + max(d, 0)); c(F1, F12 - F1, 1 - F12) }
# initial cumulative logits from initial fractions F1, F2 (F3 = 1 - F1 - F2)
fm_weib_logits <- function(F1, F2 = NULL) { lg <- function(p) log(p / (1 - p))
  if (is.null(F2)) return(c(logitF1 = lg(F1))); c(logitF1 = lg(F1), dlogitF2 = lg(F1 + F2) - lg(F1)) }
# PML expression of Gamma(1 + 1/b) (Stirling series after a shift of 5; error < 1e-8)
fm_pml_gamma <- function(b) { z <- sprintf("(1 + 1/%s)", b); w <- sprintf("(6 + 1/%s)", b)
  sprintf("exp((%1$s - 0.5)*log(%1$s) - %1$s + 0.918938533204673 + 1/(12*%1$s) - 1/(360*%1$s^3) + 1/(1260*%1$s^5) - log(%2$s*(%2$s+1)*(%2$s+2)*(%2$s+3)*(%2$s+4)))", w, z) }
fm_ask_elim <- function(ncmt, default = "linear") {
  ch <- ask_choice(sprintf("Elimination from the central compartment of the %d-compartment model:", ncmt),
                   unname(FM_ELIM), FM_ELIM[[fm_elim_of(default)]])
  names(FM_ELIM)[match(ch, FM_ELIM)]
}
# starting values of Vmax / Km (and Cl) when the model has a nonlinear part and they are not known yet:
#   init = result of fm_mm_regression (CL per dose vs average concentration per dose), else the fallback
#   fallback: Km = km0 (average concentration);  mm: Vmax = 2 * Cl * Km;  both: Cl / 2 and Vmax = Cl * Km
#   (= the same elimination rate as Cl * C at C = Km)
fm_elim_init <- function(est, elim, km0, init = NULL) {
  elim <- fm_elim_of(elim)
  if (elim == "linear") return(est)
  if (!is.null(est$Vmax) && is.finite(est$Vmax) && !is.null(est$Km) && is.finite(est$Km)) return(est)   # known from a previous fit
  if (!is.null(init)) {
    est$Vmax <- init$Vmax; est$Km <- init$Km
    if (elim == "both") est$Cl <- init$Cl
    return(est)
  }
  est$Km <- km0
  if (elim == "mm") est$Vmax <- 2 * est$Cl * est$Km else { est$Vmax <- est$Cl * est$Km; est$Cl <- est$Cl / 2 }
  est
}
#<<< QC piece S06
#>>> QC piece S08: lines 2168-2201 of step3_make_mmdl_from_mdl.R
# ---- residual error of the parent (first model, kept for all its models) ----
#   prop : CObs = C + CEps * sqrt(tiny^2 + C^2)   CEps = proportional SD (tiny constant avoids a zero variance at C = 0)
#   add  : CObs = C + CEps                        CEps = additive SD
#   comb : CObs = C + CEps * sqrt(1 + C^2 * (CMultStdev/sigma())^2)   CEps = additive SD, CMultStdev = proportional SD
FM_ERR <- c(prop = "Proportional", add = "Additive", comb = "Mixed (additive + proportional)")
# proposed initial additive SD: 10th percentile of the positive observations (robust to LLOQ / floor values)
fm_add_sd0 <- function(y) { y <- y[is.finite(y) & y > 0]; if (!length(y)) return(1)
  signif(max(min(y), stats::quantile(y, 0.10, names = FALSE)), 3) }
fm_err_lines <- function(err, est) {
  err <- if (is.null(err) || !nzchar(err)) "comb" else err
  switch(err,
    prop = list(obs = c(sprintf("\terror(CEps = %s)                     # proportional SD", fm_fmt(est$prop)),
                        sprintf("\tobserve(CObs = C + CEps * sqrt(%s + C^2))   # proportional error (tiny constant avoids a zero variance)",
                                fm_fmt(if (is.null(est$tiny)) 1e-12 else est$tiny^2))), st = NULL, fx = NULL),
    add  = list(obs = c(sprintf("\terror(CEps = %s)                     # additive SD", fm_fmt(est$add)),
                        "\tobserve(CObs = C + CEps)   # additive error"), st = NULL, fx = NULL),
    comb = list(obs = c(sprintf("\terror(CEps = %s)                     # additive SD", fm_fmt(est$add)),
                        "\tobserve(CObs = C + CEps * sqrt(1 + C^2 * (CMultStdev/sigma())^2))   # additive + proportional error"),
                st = "\tstparm(CMultStdev = tvCMultStdev)",
                fx = sprintf("\tfixef(tvCMultStdev = c(, %s, ))      # proportional SD", fm_fmt(est$prop))))
}
fm_err_txt <- function(err, est) switch(if (is.null(err)) "comb" else err,
  prop = sprintf("proportional, SD = %s", signif(est$prop, 4)),
  add  = sprintf("additive, SD = %s", signif(est$add, 4)),
  comb = sprintf("mixed, additive SD = %s + proportional SD = %s", signif(est$add, 4), signif(est$prop, 4)))

# a nonlinear model cannot use the MatrixExponent ODE solver
fm_fix_ode <- function(estargs, elim) {
  if (fm_elim_of(elim) != "linear" && grepl("ODE=MatrixExponent", estargs, fixed = TRUE)) {
    cat("   (nonlinear elimination: MatrixExponent cannot be used -> ODE solver set to DVERK)\n")
    estargs <- sub("ODE=MatrixExponent", "ODE=DVERK", estargs, fixed = TRUE)
  }
  estargs
}
#<<< QC piece S08
#>>> QC piece S10: lines 2510-2888 of step3_make_mmdl_from_mdl.R

# ---- ABSORPTION phase: after the number of compartments is agreed (base model), for an oral dose:
#      keep first-order / 1 transit compartment / n transit compartments / transit statement
fm_absorption_phase <- function(ctx, base, estargs, host, yscale) {
  M <- ctx$M
  if (is.na(M$ev)) return(list(base = base, ctx = ctx, new = list()))
  # observed profiles of the oral route (all doses, first dose), for the preview
  N <- ctx$nca$res[[ctx$r]]
  ob <- ctx$S$obs[ctx$S$obs$.resp == ctx$r, , drop = FALSE]
  obs <- if (!is.null(ctx$nca$routes[[M$ev]])) fm_route_obs(ctx$S, ob, ctx$nca$routes[[M$ev]], ctx$nca$routes, character(0), "All") else NULL
  if (is.null(obs) || !nrow(obs)) { cat("No observed profile of the oral route -> absorption kept as first-order.\n"); return(list(base = base, ctx = ctx, new = list())) }
  base$abs <- list(type = "first")
  cand <- list(base); new <- list()
  repeat {
    hr(sprintf("ABSORPTION - %s, oral dose into %s", fm_lab(list(ncmt = base$ncmt, elim = base$elim)), M$ev))
    if (length(cand) > 1L) fm_compare(cand)
    bestc <- fm_best(cand)
    fin <- vapply(cand, function(m) sprintf("Keep %s  (-2LL = %.2f, AIC = %.2f) -> next: the elimination", fm_abs_short(m$abs), m$ofv, m$aic), "")
    if (length(cand) > 1L) fin[bestc] <- paste0(fin[bestc], "   <- SUGGESTED")
    tst <- c(lag1  = "Add a lag time to the first-order absorption (Ka, Tlag: absorption starts Tlag after each dose)",
             one   = "Add 1 transit compartment              (dose -> 1 compartment, Ktr = 1/MTT -> Ka)",
             n     = "Add n transit compartments (you choose n) (Ktr = n/MTT, integer n)",
             trans = "Transit statement: number of transit compartments ESTIMATED (fractional)",
             weib1 = "Weibull: the whole dose released by 1 Weibull (Ntr, Ktr; no Ka)",
             weib2 = "Double Weibull: dose split over 2 release sites (Ntr, Ktr each; fraction F1 in the logit domain)",
             weib3 = "Triple Weibull: dose split over 3 release sites (Ntr, Ktr each; 2 cumulative logits for the fractions)",
             split2 = "Split first-order: dose split over 2 absorption sites (Ka1, Ka2; fraction F1 in the logit domain)",
             split3 = "Split first-order: dose split over 3 absorption sites (Ka1, Ka2, Ka3; 2 cumulative logits for the fractions)",
             # distributed delay (delayInfCpt, as in Phoenix): only without an IV dose point, because the pathways
             # ARE the central compartment (an IV dose would land in the same A1)
             gam1 = "Gamma delay (Phoenix delayInfCpt): the whole dose arrives spread out (MDT, Ntr; no Ka)",
             gam2 = "Double gamma delay: the same dose over 2 pathways (MDT, Ntr each; fraction F1 in the logit domain)",
             gam3 = "Triple gamma delay: the same dose over 3 pathways (MDT, Ntr each; 2 cumulative logits for the fractions)",
             ig1  = "Inverse Gaussian delay: the whole dose arrives spread out (MDT, Ntr; no Ka)",
             ig2  = "Double inverse Gaussian delay: 2 pathways (MDT, Ntr each; fraction F1 in the logit domain)",
             ig3  = "Triple inverse Gaussian delay: 3 pathways (MDT, Ntr each; 2 cumulative logits for the fractions)")
    if (!is.na(M$iv)) tst <- tst[!grepl("^(gam|ig)[123]$", names(tst))]
    opts <- c(fin, unname(tst), "Stop here")
    def <- if (length(cand) > 1L) opts[grep("SUGGESTED", opts)[1]] else opts[1]
    ch <- match(ask_choice(sprintf("Absorption of the oral dose (%s) - what next?", M$ev), opts, def), opts)
    if (opts[ch] == "Stop here") return(list(base = NULL, ctx = ctx, new = new))
    if (ch <= length(fin)) {
      chosen <- cand[[ch]]; M$abs <- chosen$abs; ctx$M <- M
      cat("\nAbsorption kept:", fm_abs_short(chosen$abs), "\n")
      return(list(base = chosen, ctx = ctx, new = new))
    }
    which <- names(tst)[ch - length(fin)]
    abs <- switch(which, lag1 = list(type = "first", lag = TRUE), one = list(type = "chain", n = 1L),
                  n = list(type = "chain", n = as.integer(ask_number("  Number of transit compartments n (integer)", 4, integer = TRUE, min = 1))),
                  trans = list(type = "transit"), weib1 = list(type = "weibull", k = 1L),
                  weib2 = list(type = "weibull", k = 2L), weib3 = list(type = "weibull", k = 3L),
                  split2 = list(type = "split", k = 2L), split3 = list(type = "split", k = 3L),
                  gam1 = list(type = "delay", k = 1L, dist = "Gamma"), gam2 = list(type = "delay", k = 2L, dist = "Gamma"),
                  gam3 = list(type = "delay", k = 3L, dist = "Gamma"), ig1 = list(type = "delay", k = 1L, dist = "InverseGaussian"),
                  ig2 = list(type = "delay", k = 2L, dist = "InverseGaussian"), ig3 = list(type = "delay", k = 3L, dist = "InverseGaussian"))
    if (abs$type %in% c("weibull", "split"))
      abs$lag <- if (abs$k == 1) ask_yn("A lag time (Tlag1 >= 0: the release starts Tlag1 after each dose)?", FALSE) else
        ask_yn(sprintf("A lag time per %s site? (site 1 starts at Tlag1, site 2 at Tlag1 + Tlag2%s; all >= 0)",
                       if (abs$type == "split") "absorption" else "Weibull",
                       if (abs$k == 3) ", site 3 at Tlag1 + Tlag2 + Tlag3" else ""), FALSE)
    # starting values: from the best fit so far. Transit models: Ktr = N x Ka for N transit compartments, computed again for
    # every N tried; transit statement: the Ktr of the last transit chain fitted (Ntr = N - 1), without one Ktr = (Ntr + 1) x Ka.
    # The model is written with MTT = N / Ktr. Without a usable Ka: MTT = half the time of the observed maximum
    e2 <- cand[[bestc]]$est; s0 <- NULL; pf <- NULL
    if (abs$type %in% c("chain", "transit")) { s0 <- fm_ktr_start(abs, e2, cand)
      if (!is.null(s0$Ntr)) e2$Ntr <- s0$Ntr
      if (is.finite(s0$Ktr)) { e2$MTT <- signif(s0$N / s0$Ktr, 4); cat(sprintf("Starting value: Ktr = %s /h %s -> MTT = %s h\n", signif(s0$Ktr, 4), s0$how, e2$MTT)) }
      else { mn <- stats::aggregate(.y ~ signif(.tad_nca, 2), data = obs, FUN = mean)
        e2$MTT <- signif(max(0.5 * mn[[1]][which.max(mn$.y)], 0.05), 3) } }
    # transit statement: Ntr, Ktr and Ka of the rule are moved to the mean first-dose profile before the fit
    if (abs$type == "transit" && fm_elim_of(base$elim) == "linear") { pr <- fm_strip_mean(obs$.tad_nca, obs$.y, obs$.dose); et <- e2; et$Ktr <- (e2$Ntr + 1) / e2$MTT
      et <- et[intersect(c("V", "Cl", if (base$ncmt >= 2) c("V2", "Cl2"), if (base$ncmt >= 3) c("V3", "Cl3"), "Ka", "Ntr", "Ktr"), names(et))]
      pf <- fm_transit_prefit(if (!is.null(pr)) data.frame(Stratum = "all doses", Time = pr$t, Mean = pr$y), et); fm_transit_say(et, pf)
      if (pf$ok) { e2$Ntr <- pf$par[["Ntr"]]; e2$Ka <- pf$par[["Ka"]]; e2$MTT <- signif((pf$par[["Ntr"]] + 1) / pf$par[["Ktr"]], 4)
        fm_transit_qc(ctx$mdir, fm_lab(list(ncmt = base$ncmt, elim = base$elim, abs = abs)), et, pf) } }
    if (abs$type == "first" && isTRUE(abs$lag) && (is.null(e2$Tlag) || !is.finite(e2$Tlag))) {
      # starting lag time: the time of the first observation with a concentration above 1 % of the maximum, x 0.5 (else 0.1 x tmax)
      mn <- stats::aggregate(.y ~ signif(.tad_nca, 2), data = obs, FUN = mean); tt <- mn[[1]]
      t1 <- suppressWarnings(min(tt[tt > 0 & mn$.y > 0.01 * max(mn$.y)]))
      e2$Tlag <- signif(if (is.finite(t1)) 0.5 * t1 else max(0.1 * tt[which.max(mn$.y)], 0.01), 2)
    }
    if (abs$type == "split") {
      # starting values: Ka of the sites from fast to slow around the Ka of the base fit (x 2, / 3, / 10)
      # (a previous split fit gives its estimates instead); lags and fractions as for the Weibull
      k <- abs$k; mn <- stats::aggregate(.y ~ signif(.tad_nca, 2), data = obs, FUN = mean)
      tmx <- max(mn[[1]][which.max(mn$.y)], 0.05)
      ka0 <- if (!is.null(e2$Ka) && is.finite(e2$Ka)) e2$Ka else signif(log(2) / (tmx / 2), 3)
      mult <- if (k == 2) c(2, 1 / 3) else c(2, 1 / 3, 1 / 10)
      for (i in seq_len(k)) {
        if (is.null(e2[[paste0("Ka", i)]]) || !is.finite(e2[[paste0("Ka", i)]])) e2[[paste0("Ka", i)]] <- signif(ka0 * mult[i], 3)
        if (isTRUE(abs$lag) && (is.null(e2[[paste0("Tlag", i)]]) || !is.finite(e2[[paste0("Tlag", i)]])))
          e2[[paste0("Tlag", i)]] <- signif(tmx * if (i == 1) 0.1 else 0.25, 2)
      }
      if (k == 2) for (p in "Ka3") e2[[p]] <- NULL
      if (!isTRUE(abs$lag)) for (i in 1:3) e2[[paste0("Tlag", i)]] <- NULL
      if (k == 2) { if (is.null(e2$logitF1) || !is.null(e2$dlogitF2)) e2$logitF1 <- 0; e2$dlogitF2 <- NULL
      } else {
        cat("\nInitial fractions of the dose (they become 2 cumulative logits, so F1 + F2 + F3 = 1, none negative):\n")
        f1 <- ask_number("  Initial fraction F1 (site 1, fast)", 0.33, min = 0.01, max = 0.98)
        f2 <- ask_number("  Initial fraction F2 (site 2)", signif(min(0.33, (1 - f1) / 2), 2), min = 0.005, max = 0.99 - f1)
        lg <- fm_weib_logits(f1, f2); e2$logitF1 <- unname(lg["logitF1"]); e2$dlogitF2 <- unname(lg["dlogitF2"])
        cat(sprintf("  -> F3 = %.2f;  logitF1 = %.3f, dlogitF2 = %.3f\n", 1 - f1 - f2, e2$logitF1, e2$dlogitF2))
      }
    }
    if (abs$type == "weibull") {
      # starting values: release sites from fast to slow around the time of the observed maximum (tmx):
      #   double: MTT 0.5 x tmx and 3 x tmx; triple: 0.5, 2 and 6 x tmx; Ntr = 1, 2, 3 (shape b = 1.46, 1.82, 2.12)
      # (a previous Weibull fit with the same number of sites gives its estimates instead)
      k <- abs$k; mn <- stats::aggregate(.y ~ signif(.tad_nca, 2), data = obs, FUN = mean)
      tmx <- max(mn[[1]][which.max(mn$.y)], 0.05)
      mtt <- tmx * (if (k == 1) 0.7 else if (k == 2) c(0.5, 3) else c(0.5, 2, 6))     # single: MTT 0.7 x tmx
      for (i in seq_len(k)) {
        if (is.null(e2[[paste0("Ntr", i)]]) || !is.finite(e2[[paste0("Ntr", i)]])) e2[[paste0("Ntr", i)]] <- i
        if (is.null(e2[[paste0("Ktr", i)]]) || !is.finite(e2[[paste0("Ktr", i)]])) e2[[paste0("Ktr", i)]] <- signif((e2[[paste0("Ntr", i)]] + 1) / mtt[i], 3)
        # lag times: Tlag1 = 0.1 x tmx; each later site starts 0.25 x tmx after the previous one (change them with the sliders)
        if (isTRUE(abs$lag) && (is.null(e2[[paste0("Tlag", i)]]) || !is.finite(e2[[paste0("Tlag", i)]])))
          e2[[paste0("Tlag", i)]] <- signif(tmx * if (i == 1) 0.1 else 0.25, 2)
      }
      if (!isTRUE(abs$lag)) for (i in 1:3) e2[[paste0("Tlag", i)]] <- NULL
      if (k == 1) { e2$logitF1 <- NULL; e2$dlogitF2 <- NULL                         # single: the whole dose, no fraction
      } else if (k == 2) {
        if (is.null(e2$logitF1) || !is.null(e2$dlogitF2)) e2$logitF1 <- 0          # always proposed: 0 = 50 %
        e2$dlogitF2 <- NULL
      } else {
        cat("\nInitial fractions of the dose (they become 2 cumulative logits, so F1 + F2 + F3 = 1, none negative):\n")
        f1 <- ask_number("  Initial fraction F1 (Weibull 1, fast)", 0.33, min = 0.01, max = 0.98)
        f2 <- ask_number("  Initial fraction F2 (Weibull 2)", signif(min(0.33, (1 - f1) / 2), 2), min = 0.005, max = 0.99 - f1)
        lg <- fm_weib_logits(f1, f2); e2$logitF1 <- unname(lg["logitF1"]); e2$dlogitF2 <- unname(lg["dlogitF2"])
        cat(sprintf("  -> F3 = %.2f;  logitF1 = %.3f, dlogitF2 = %.3f\n", 1 - f1 - f2, e2$logitF1, e2$dlogitF2))
      }
    }
    if (abs$type == "delay") {
      # starting values: mean delay time around the time of the observed maximum (tmx), the pathways from fast to
      #   slow (single: 0.7 x tmx; double: 0.5 and 3 x tmx; triple: 0.5, 2 and 6 x tmx), shape n = 2 (Ntr = 1)
      #   - the same rule as the Weibull, so the two families start from the same spread
      k <- abs$k; mn <- stats::aggregate(.y ~ signif(.tad_nca, 2), data = obs, FUN = mean)
      tmx <- max(mn[[1]][which.max(mn$.y)], 0.05)
      mdt <- tmx * (if (k == 1) 0.7 else if (k == 2) c(0.5, 3) else c(0.5, 2, 6))
      for (i in seq_len(k)) {
        if (is.null(e2[[paste0("MDT", i)]]) || !is.finite(e2[[paste0("MDT", i)]])) e2[[paste0("MDT", i)]] <- signif(mdt[i], 3)
        if (is.null(e2[[paste0("Ntr", i)]]) || !is.finite(e2[[paste0("Ntr", i)]]) || e2[[paste0("Ntr", i)]] < 0) e2[[paste0("Ntr", i)]] <- 1
      }
      for (i in 1:3) e2[[paste0("Tlag", i)]] <- NULL
      if (k == 1) { e2$logitF1 <- NULL; e2$dlogitF2 <- NULL                        # single: the whole dose, no fraction
      } else if (k == 2) {
        if (is.null(e2$logitF1) || !is.null(e2$dlogitF2)) e2$logitF1 <- 0          # always proposed: 0 = 50 %
        e2$dlogitF2 <- NULL
      } else {
        cat("\nInitial fractions of the dose (they become 2 cumulative logits, so F1 + F2 + F3 = 1, none negative):\n")
        f1 <- ask_number("  Initial fraction F1 (pathway 1, fast)", 0.33, min = 0.01, max = 0.98)
        f2 <- ask_number("  Initial fraction F2 (pathway 2)", signif(min(0.33, (1 - f1) / 2), 2), min = 0.005, max = 0.99 - f1)
        lg <- fm_weib_logits(f1, f2); e2$logitF1 <- unname(lg["logitF1"]); e2$dlogitF2 <- unname(lg["dlogitF2"])
        cat(sprintf("  -> F3 = %.2f;  logitF1 = %.3f, dlogitF2 = %.3f\n", 1 - f1 - f2, e2$logitF1, e2$dlogitF2))
      }
      cat(sprintf("\nMean delay time%s: %s h (shape n = Ntr + 1 = 2, so the CV of the delay is %.0f %%).\n",
                  if (k > 1) "s" else "", paste(signif(mdt, 3), collapse = ", "), 100 / sqrt(2)))
    }
    ei <- e2; e2 <- fm_tune_abs(ctx, e2, base$ncmt, base$elim, abs, obs, yscale, gsub("[^a-z0-9]", "", fm_abs_tag(abs)))
    if (!ask_yn("Same estimation settings as the previous fit?", TRUE)) estargs <- ask_estargs(ode_default = "DVERK")
    ctx2 <- ctx; ctx2$M$abs <- abs
    lab <- fm_lab(list(ncmt = base$ncmt, elim = base$elim, abs = abs))
    hr(paste("FIT OF THE WHOLE DATASET -", lab))
    nw <- fm_fit(ctx2, e2, base$ncmt, estargs, host, base$elim)
    if (is.null(nw)) { cat("The fit of the", lab, "model failed.\n"); next }
    nw$lrt <- fm_lrt_ref(cand, base, nw)
    nw <- fm_show_gof(nw, lab)
    if (!is.null(s0)) s0 <- if (is.finite(s0$Ktr) && isTRUE(all.equal(ei$Ka, e2$Ka))) s0$rule else "a default"
    fm_qc_start(ctx$mdir, nw, e2, cand[[bestc]], c(if (isTRUE(pf$ok)) { x <- "pre-fit on the mean profile"; list(MTT = list(ei$MTT, x), Ntr = list(ei$Ntr, x), Ka = list(ei$Ka, x)) } else if (!is.null(s0)) list(MTT = list(ei$MTT, s0), Ntr = list(ei$Ntr, "N - 1 of the last chain (at least 0.5), else 3")),
      lapply(ei[setdiff(names(ei), c("MTT", "Ntr", names(cand[[bestc]]$est)))], function(v) list(v, "computed from the time of the peak and Ka"))))
    cand[[length(cand) + 1L]] <- nw; new[[length(new) + 1L]] <- nw
  }
}

# EDITED model code (the user changed the .mmdl after a fit): the code is used as it is; only the initial
# values are updated from the estimates of the latest fit (est$th: fixef + error SD; est$om: ranef diag)
fm_custom_lines <- function(custom, est) {
  l <- custom$model; th <- est$th; om <- est$om
  if (length(th)) {
    pat <- "fixef\\(\\s*([A-Za-z_][A-Za-z0-9_]*)\\s*=\\s*c\\(([^,()]*),([^,()]*),([^,()]*)\\)\\s*\\)"
    for (i in grep(pat, l, perl = TRUE)) {
      m <- regmatches(l[i], regexec(pat, l[i], perl = TRUE))[[1]]
      if (length(m) == 5 && !is.na(th[m[2]]))
        l[i] <- sub(m[1], sprintf("fixef(%s = c(%s, %s, %s))", m[2], m[3], fm_fmt(th[[m[2]]]), m[5]), l[i], fixed = TRUE)
    }
    pe <- "error\\(\\s*([A-Za-z_][A-Za-z0-9_]*)\\s*=\\s*([-0-9.eE+]+)\\s*\\)"
    for (i in grep(pe, l, perl = TRUE)) {
      m <- regmatches(l[i], regexec(pe, l[i], perl = TRUE))[[1]]
      if (length(m) == 3 && !is.na(th[m[2]])) l[i] <- sub(m[1], sprintf("error(%s = %s)", m[2], fm_fmt(th[[m[2]]])), l[i], fixed = TRUE)
    }
  }
  if (length(om)) {
    pr <- "ranef\\(\\s*diag\\(([^)]*)\\)\\s*=\\s*c\\(([^)]*)\\)\\s*\\)"
    for (i in grep(pr, l, perl = TRUE)) {
      m <- regmatches(l[i], regexec(pr, l[i], perl = TRUE))[[1]]
      et <- trimws(strsplit(m[2], ",")[[1]])
      if (length(et) && all(et %in% names(om)))
        l[i] <- sub(m[1], sprintf("ranef(diag(%s) = c(%s))", paste(et, collapse = ", "), paste(fm_fmt(om[et]), collapse = ", ")), l[i], fixed = TRUE)
    }
  }
  l
}

fm_mdl_lines <- function(M, est, ncmt = 1L, elim = "linear") {
  if (!is.null(M$custom)) return(fm_custom_lines(M$custom, est))       # edited code: used as it is
  ev <- M$ev; iv <- M$iv; bio <- M$bio; elim <- fm_elim_of(elim)
  ab <- if (!is.na(ev)) fm_abs_of(M$abs) else list(type = "first")
  per <- if (ncmt >= 2) 2:ncmt else integer(0)                # peripheral compartments
  dist <- paste0(vapply(per, function(j) sprintf(" - Cl%d * (C - C%d)", j, j), ""), collapse = "")
  elim_rhs <- switch(elim, linear = "- Cl * C", mm = "- Vmax * C / (Km + C)", both = "- Cl * C - Vmax * C / (Km + C)")
  # absorption lines: the compartment feeding the central one (Ka * ...) and its equations
  aa <- if (ab$type == "chain") "Aabs" else ev
  abs_lines <- if (is.na(ev)) NULL else switch(ab$type,
    first   = c(sprintf("\t# first-order absorption from %s (Ka)%s", ev, if (bio) ", bioavailability in the logit domain" else ""),
                if (isTRUE(ab$lag)) "\t# lag time: each dose reaches the depot Tlag after its dose time (dose point tlag)",
                sprintf("\tderiv(%s = - Ka * %s)", ev, ev)),
    chain   = { n <- as.integer(ab$n); tr <- c(ev, if (n >= 2) paste0("Atr", 2:n))
                c(sprintf("\t# absorption: dose into %s -> %d transit compartment%s (Ktr = %d / MTT) -> Aabs -> first-order (Ka)",
                          ev, n, if (n > 1) "s" else "", n),
                  sprintf("\tderiv(%s = - Ktr * %s)", ev, ev),
                  if (n >= 2) vapply(2:n, function(j) sprintf("\tderiv(%s = Ktr * (%s - %s))", tr[j], tr[j - 1], tr[j]), ""),
                  sprintf("\tderiv(Aabs = Ktr * %s - Ka * Aabs)", tr[n]),
                  sprintf("\tKtr = %d / MTT", n)) },
    transit = c(sprintf("\t# absorption: transit statement, dose into %s -> Ntr + 1 stages (Ktr = (Ntr + 1) / MTT) -> %s -> first-order (Ka)", ev, ev),
                sprintf("\ttransit(%s, MTT, Ntr, max = 50, out = - Ka * %s)", ev, ev)),
    weibull = { k <- as.integer(ab$k); s <- fm_weib_sites(ev, k); lag <- isTRUE(ab$lag)
                c(if (k == 1) sprintf("\t# absorption: %s - the whole oral dose goes to %s,", fm_abs_short(ab), s) else
                    sprintf("\t# absorption: %s - the oral dose is split over %d release sites (%s),", fm_abs_short(ab), k, paste(s, collapse = ", ")),
                  "\t# released straight into the central compartment with a Weibull hazard (no Ka).",
                  "\t# Parameters as in a transit chain: n = Ntr + 1, Ktr (MTT = n / Ktr);",
                  "\t# classical Weibull: shape b = n^0.543, scale a = MTT / Gamma(1 + 1/b)",
                  "\t# multiple doses: tad_i = time since the last dose reached site i (reset by its dose point, after its lag);",
                  "\t# the hazard uses tad_i, so the release restarts with every dose",
                  if (lag) c(if (k == 1) "\t# lag time: the release starts Lag1 = Tlag1 after each dose" else
                               "\t# lag times: site 1 starts at Lag1 = Tlag1, site 2 at Lag2 = Tlag1 + Tlag2 (always after site 1)",
                             if (k == 3) "\t#            site 3 at Lag3 = Lag2 + Tlag3 (always after site 2)",
                             sprintf("\tLag%d = %s", seq_len(k), vapply(seq_len(k), function(i) if (i == 1) "Tlag1" else sprintf("Lag%d + Tlag%d", i - 1, i), ""))),
                  unlist(lapply(seq_len(k), function(i) c(
                    sprintf("\tderiv(tad%1$d = 1)                       # time since the last dose reached site %1$d", i),
                    sprintf("\tn%1$d = Ntr%1$d + 1", i),
                    sprintf("\tb%1$d = n%1$d^0.543                     # Weibull %1$d shape", i),
                    sprintf("\ta%1$d = (n%1$d / Ktr%1$d) / %2$s   # Weibull %1$d scale", i, fm_pml_gamma(sprintf("b%d", i))),
                    sprintf("\th%1$d = (b%1$d / a%1$d) * (max(tad%1$d, 1e-6) / a%1$d)^(b%1$d - 1)", i),
                    sprintf("\tderiv(%s = - h%d * %s)", s[i], i, s[i])))),
                  if (k == 1) NULL
                  else if (k == 2) c("\t# fractions of the dose: logit domain, F1 + F2 = 1",
                                "\tF1 = ilogit(logitF1)", "\tF2 = 1 - F1")
                  else c("\t# fractions of the dose: 2 cumulative logits CL1 <= CL2 (dlogitF2 >= 0)",
                         "\t#   -> F1, F2, F3 >= 0 and F1 + F2 + F3 = 1",
                         "\tCL1 = logitF1                         # logit(F1)",
                         "\tCL2 = logitF1 + dlogitF2              # logit(F1 + F2)",
                         "\tF1 = ilogit(CL1)", "\tF2 = ilogit(CL2) - ilogit(CL1)", "\tF3 = 1 - ilogit(CL2)")) },
    delay   = { k <- as.integer(ab$k); s <- fm_dly_sites(k); ig <- fm_dly_dist(ab) == "InverseGaussian"
                c(sprintf("\t# absorption: %s (PML delayInfCpt, as in Phoenix).", fm_abs_short(ab)),
                  sprintf("\t# The dose arrives in the central compartment spread out over time: the delay of each molecule is drawn"),
                  sprintf("\t# from a %s distribution with MEAN delay time MDT_i and shape n_i = Ntr_i + 1, so its CV is", fm_dly_name(ab)),
                  "\t# 1 / sqrt(n_i): the same spread as a chain of n_i transit stages (MDT is comparable with the MTT of those models).",
                  if (!ig) "\t# Gamma: delayInfCpt takes the shape MINUS ONE (= Ntr); Ntr = 0 is the ordinary first-order absorption."
                  else "\t# Inverse Gaussian: delayInfCpt takes the shape itself (Dn = Ntr + 1).",
                  "\t# delayInfCpt handles multiple doses itself (every dose is spread out the same way: no dose clock needed).",
                  if (k >= 2) c(sprintf("\t# %d parallel pathways share the SAME dose: the central compartment is written in %d pieces (%s),",
                                        k, k, paste(s, collapse = ", ")),
                                "\t# C = the sum / V, and all the elimination (and distribution) is written on the first piece - exactly",
                                "\t# as in the Phoenix 2-pathway example; only the total has to be right (checked with the NLME engine)."),
                  if (ig) sprintf("\tDn%1$d = Ntr%1$d + 1                      # shape of pathway %1$d", seq_len(k)),
                  if (k == 1) NULL
                  else if (k == 2) c("\t# fractions of the dose: logit domain, F1 + F2 = 1",
                                "\tF1 = ilogit(logitF1)", "\tF2 = 1 - F1")
                  else c("\t# fractions of the dose: 2 cumulative logits CL1 <= CL2 (dlogitF2 >= 0)",
                         "\t#   -> F1, F2, F3 >= 0 and F1 + F2 + F3 = 1",
                         "\tCL1 = logitF1                         # logit(F1)",
                         "\tCL2 = logitF1 + dlogitF2              # logit(F1 + F2)",
                         "\tF1 = ilogit(CL1)", "\tF2 = ilogit(CL2) - ilogit(CL1)", "\tF3 = 1 - ilogit(CL2)")) },
    split   = { k <- as.integer(ab$k); s <- fm_split_sites(ev, k); lag <- isTRUE(ab$lag)
                c(sprintf("\t# absorption: %s -", fm_abs_short(ab)),
                  sprintf("\t# the oral dose is split over %d depots (%s), each absorbed first-order (Ka1..Ka%d) into the central compartment.", k, paste(s, collapse = ", "), k),
                  "\t# multiple doses: every dose is split the same way (dose point bioavail = fraction, tlag = lag of the site)",
                  if (lag) c("\t# lag times: site 1 starts at Lag1 = Tlag1, site 2 at Lag2 = Tlag1 + Tlag2 (always after site 1)",
                             if (k == 3) "\t#            site 3 at Lag3 = Lag2 + Tlag3 (always after site 2)",
                             sprintf("\tLag%d = %s", seq_len(k), vapply(seq_len(k), function(i) if (i == 1) "Tlag1" else sprintf("Lag%d + Tlag%d", i - 1, i), ""))),
                  sprintf("\tderiv(%s = - Ka%d * %s)", s, seq_len(k), s),
                  if (k == 2) c("\t# fractions of the dose: logit domain, F1 + F2 = 1", "\tF1 = ilogit(logitF1)", "\tF2 = 1 - F1")
                  else c("\t# fractions of the dose: 2 cumulative logits CL1 <= CL2 (dlogitF2 >= 0)",
                         "\t#   -> F1, F2, F3 >= 0 and F1 + F2 + F3 = 1",
                         "\tCL1 = logitF1                         # logit(F1)",
                         "\tCL2 = logitF1 + dlogitF2              # logit(F1 + F2)",
                         "\tF1 = ilogit(CL1)", "\tF2 = ilogit(CL2) - ilogit(CL1)", "\tF3 = 1 - ilogit(CL2)")) })
  spl <- ab$type == "split"; ks <- if (spl) as.integer(ab$k) else 0L
  ssites <- if (spl) fm_split_sites(ev, ks) else character(0)
  weib <- ab$type == "weibull"; kw <- if (weib) as.integer(ab$k) else 0L
  wsites <- if (weib) fm_weib_sites(ev, kw) else character(0)
  dly <- ab$type == "delay"; kd <- if (dly) as.integer(ab$k) else 0L    # distributed delay: the dose points are
  dsites <- if (dly) fm_dly_sites(kd) else character(0)                 # the pieces of the central compartment
  msite <- weib || spl || dly; nsite <- max(kw, ks, kd)         # multi-site absorption: Lag / fraction parameters
  a1_in <- if (is.na(ev) || dly) "" else if (weib) paste0(paste(sprintf("h%d * %s", seq_len(kw), wsites), collapse = " + "), " ") else
    if (spl) paste0(paste(sprintf("Ka%d * %s", seq_len(ks), ssites), collapse = " + "), " ") else paste0("Ka * ", aa, " ")
  ev_dose <- if (is.na(ev)) NULL else if (dly) vapply(seq_len(kd), function(i)
      sprintf("\tdosepoint(%s%s)", dsites[i], if (kd >= 2) sprintf(", bioavail = (%sF%d)", if (bio) "bio * " else "", i) else
                if (bio) ", bioavail = (bio)" else ""), "") else if (spl) vapply(seq_len(ks), function(i)
      sprintf("\tdosepoint(%s, %sbioavail = (%sF%d))", ssites[i], if (isTRUE(ab$lag)) sprintf("tlag = (Lag%d), ", i) else "",
              if (bio) "bio * " else "", i), "") else if (weib) vapply(seq_len(kw), function(i)
      sprintf("\tdosepoint(%s, %s%sdoafter = {tad%d = 0})", wsites[i], if (isTRUE(ab$lag)) sprintf("tlag = (Lag%d), ", i) else "",
              if (kw >= 2) sprintf("bioavail = (%sF%d), ", if (bio) "bio * " else "", i) else if (bio) "bioavail = (bio), " else "", i), "") else
    { flag <- ab$type == "first" && isTRUE(ab$lag)
      args <- c(if (flag) "tlag = (Tlag)", if (bio) "bioavail = (bio)")
      if (length(args)) sprintf("\tdosepoint(%s, %s)", ev, paste(args, collapse = ", ")) else sprintf("\tdosepoint(%s)", ev) }
  # random effects: on Cl (linear, linear + MM) or on Vmax (MM only); Km (and Vmax in linear + MM) without eta
  om <- est$om; etas <- c("nV", if (elim == "mm") "nVmax" else "nCl", if (!is.na(ev) && !msite) "nKa",
                          if (ab$type %in% c("chain", "transit")) "nMTT", if (weib) paste0("nKtr", seq_len(kw)), if (spl) paste0("nKa", seq_len(ks)),
                          if (dly) paste0("nMDT", seq_len(kd)))
  wv <- function(n, d) { x <- est[[n]]; if (is.null(x) || !is.finite(x)) d else x }
  omv <- vapply(etas, function(e) if (!is.null(om) && !is.na(om[e])) om[[e]] else 0.1, numeric(1))
  c("test(){",
    sprintf("\t# %d-compartment model, %s elimination%s", ncmt,
            switch(elim, linear = "first-order (Cl)", mm = "Michaelis-Menten (Vmax, Km)", both = "first-order (Cl) + Michaelis-Menten (Vmax, Km)"),
            if (ncmt == 1) " - initial estimates from the NCA" else sprintf(" - initial estimates from the %d-compartment fit", ncmt - 1)),
    abs_lines,
    # the distributed delay replaces deriv(A1): the dose into each piece arrives after the delay; everything that
    # leaves the central compartment (elimination, distribution) is written in the out = of the first piece
    if (dly) c(sprintf("\tdelayInfCpt(%s, MDT1, %s, out = %s%s, dist = %s)", dsites[1], if (fm_dly_dist(ab) == "InverseGaussian") "Dn1" else "Ntr1",
                       sub("^ ", "", paste0(elim_rhs, dist)), "", fm_dly_dist(ab)),
               if (kd >= 2) sprintf("\tdelayInfCpt(%s, MDT%d, %s, dist = %s)", dsites[-1], 2:kd,
                                    if (fm_dly_dist(ab) == "InverseGaussian") paste0("Dn", 2:kd) else paste0("Ntr", 2:kd), fm_dly_dist(ab)))
    else sprintf("\tderiv(A1 = %s%s%s)", a1_in, elim_rhs, dist),
    vapply(per, function(j) sprintf("\tderiv(A%d = Cl%d * (C - C%d))", j, j, j), ""),
    if (dly && kd >= 2) sprintf("\tC = (%s) / V", paste(dsites, collapse = " + ")) else "\tC = A1 / V",
    vapply(per, function(j) sprintf("\tC%d = A%d / V%d", j, j, j), ""),
    if (!is.na(iv)) (if (M$inf) "\tdosepoint(A1, duration = (Dur))" else "\tdosepoint(A1)"),
    ev_dose,
    if (M$inf) "\tcovariate(Dur)                       # IV infusion duration",
    fm_err_lines(M$err, est)$obs,
    if (bio) "\tbio = ilogit(logitbio)",
    "\tstparm(V = tvV * exp(nV))",
    if (elim != "mm") "\tstparm(Cl = tvCl * exp(nCl))",
    if (elim == "mm") "\tstparm(Vmax = tvVmax * exp(nVmax))",
    if (elim == "both") "\tstparm(Vmax = tvVmax)",
    if (elim != "linear") "\tstparm(Km = tvKm)",
    if (!is.na(ev) && !msite) "\tstparm(Ka = tvKa * exp(nKa))",
    if (!is.na(ev) && ab$type == "first" && isTRUE(ab$lag)) "\tstparm(Tlag = tvTlag)",
    if (spl) sprintf("\tstparm(Ka%1$d = tvKa%1$d * exp(nKa%1$d))", seq_len(ks)),
    if (ab$type %in% c("chain", "transit")) "\tstparm(MTT = tvMTT * exp(nMTT))",
    if (ab$type == "transit") "\tstparm(Ntr = tvNtr)",
    if (weib) unlist(lapply(seq_len(kw), function(i) c(sprintf("\tstparm(Ntr%1$d = tvNtr%1$d)", i),
                                                      sprintf("\tstparm(Ktr%1$d = tvKtr%1$d * exp(nKtr%1$d))", i)))),
    if (dly) unlist(lapply(seq_len(kd), function(i) c(sprintf("\tstparm(MDT%1$d = tvMDT%1$d * exp(nMDT%1$d))", i),
                                                      sprintf("\tstparm(Ntr%1$d = tvNtr%1$d)", i)))),
    if (msite && isTRUE(ab$lag)) sprintf("\tstparm(Tlag%1$d = tvTlag%1$d)", seq_len(nsite)),
    if (msite && nsite >= 2) "\tstparm(logitF1 = tvlogitF1)",
    if (msite && nsite == 3) "\tstparm(dlogitF2 = tvdlogitF2)",
    vapply(per, function(j) sprintf("\tstparm(V%d = tvV%d)\n\tstparm(Cl%d = tvCl%d)", j, j, j, j), ""),
    if (bio) "\tstparm(logitbio = tvlogitbio)",
    fm_err_lines(M$err, est)$st,
    sprintf("\tfixef(tvV = c(, %s, ))", fm_fmt(est$V)),
    if (elim != "mm") sprintf("\tfixef(tvCl = c(, %s, ))", fm_fmt(est$Cl)),
    if (elim != "linear") sprintf("\tfixef(tvVmax = c(0, %s, ))", fm_fmt(est$Vmax)),
    if (elim != "linear") sprintf("\tfixef(tvKm = c(0, %s, ))", fm_fmt(est$Km)),
    if (!is.na(ev) && !msite) sprintf("\tfixef(tvKa = c(, %s, ))", fm_fmt(est$Ka)),
    if (!is.na(ev) && ab$type == "first" && isTRUE(ab$lag)) sprintf("\tfixef(tvTlag = c(0, %s, ))      # lag time (>= 0)", fm_fmt(wv("Tlag", 0.1))),
    if (spl) vapply(seq_len(ks), function(i) sprintf("\tfixef(tvKa%d = c(0, %s, ))       # absorption rate of site %d", i,
                                                     fm_fmt(wv(paste0("Ka", i), 1)), i), ""),
    if (ab$type %in% c("chain", "transit")) sprintf("\tfixef(tvMTT = c(0, %s, ))", fm_fmt(est$MTT)),
    if (ab$type == "transit") sprintf("\tfixef(tvNtr = c(0, %s, 49))", fm_fmt(est$Ntr)),
    if (weib) unlist(lapply(seq_len(kw), function(i) c(
      sprintf("\tfixef(tvNtr%d = c(-0.9, %s, 49))       # Weibull %d: n - 1 (shape b = (Ntr + 1)^0.543)", i, fm_fmt(wv(paste0("Ntr", i), i)), i),
      sprintf("\tfixef(tvKtr%d = c(0, %s, ))", i, fm_fmt(wv(paste0("Ktr", i), 1)))))),
    if (dly) unlist(lapply(seq_len(kd), function(i) c(
      sprintf("\tfixef(tvMDT%d = c(0, %s, ))       # pathway %d: MEAN delay time", i, fm_fmt(wv(paste0("MDT", i), 1)), i),
      sprintf("\tfixef(tvNtr%d = c(0, %s, 49))       # pathway %d: shape n - 1 (CV of the delay = 1 / sqrt(n))", i,
              fm_fmt(wv(paste0("Ntr", i), 1)), i)))),
    if (msite && isTRUE(ab$lag)) vapply(seq_len(nsite), function(i) sprintf("\tfixef(tvTlag%d = c(0, %s, ))      # %s", i,
      fm_fmt(wv(paste0("Tlag", i), 0.01)), if (i == 1) "lag time of site 1" else sprintf("extra lag of site %d after site %d (>= 0)", i, i - 1)), ""),
    if (msite && nsite >= 2) sprintf("\tfixef(tvlogitF1 = c(, %s, ))      # logit(F1)%s", fm_fmt(wv("logitF1", 0)), if (nsite == 2) " (0 = 50 %)" else ""),
    if (msite && nsite == 3) sprintf("\tfixef(tvdlogitF2 = c(0, %s, ))     # logit(F1 + F2) - logit(F1) >= 0", fm_fmt(wv("dlogitF2", log(2) * 2))),
    vapply(per, function(j) sprintf("\tfixef(tvV%d = c(, %s, ))\n\tfixef(tvCl%d = c(, %s, ))", j, fm_fmt(est[[paste0("V", j)]]),
                                    j, fm_fmt(est[[paste0("Cl", j)]])), ""),
    if (bio) sprintf("\tfixef(tvlogitbio = c(, %s, ))", fm_fmt(log(est$F / (1 - est$F)))),
    fm_err_lines(M$err, est)$fx,
    sprintf("\tranef(diag(%s) = c(%s))", paste(etas, collapse = ", "), paste(fm_fmt(omv), collapse = ", ")),
    "}")
}
#<<< QC piece S10
#>>> QC piece S15: lines 3185-3620 of step3_make_mmdl_from_mdl.R
run_first_model <- function(S, nca, yscale) {
  # extravascular: the Ka proposed from Tmax and lambda_z, per response and NCA stratum, shown under the NCA table
  if (identical(nca$type, "Extravascular")) for (r0 in names(nca$res)) { N0 <- nca$res[[r0]]
    tab <- if (isTRUE(N0$sparse)) { p0 <- N0$pooled
      if (all(c("Tmax", "Lambda_z", "Stratum") %in% names(p0))) lapply(split(p0, p0$Stratum), function(x) nca_ka_tmax(x$Tmax, x$Lambda_z)) else NULL
    } else { i0 <- N0$ind
      if (all(c("Tmax", "Lambda_z") %in% names(i0))) {
        lb <- if (length(N0$st)) do.call(paste, c(lapply(N0$st, function(s) paste(s, "=", i0[[s]])), sep = ", ")) else rep("All", nrow(i0))
        c(list(All = nca_ka_tmax(i0$Tmax, i0$Lambda_z)), if (length(N0$st)) lapply(split(i0, lb), function(x) nca_ka_tmax(x$Tmax, x$Lambda_z)))
      } else NULL }
    tab <- Filter(Negate(is.null), tab)
    if (length(tab)) {
      cat(sprintf("\nKa proposed from Tmax and lambda_z (%s, 1 compartment, geometric mean): the starting Ka of the model\n", r0))
      for (s in names(tab)) cat(sprintf("  %-22s Ka = %-8s /h   (flip-flop alternative: Ka = %s /h)\n", s, format(tab[[s]][1]), format(tab[[s]][2])))
    } }
  hr("MODEL - initial estimates from the NCA")
  if (!ask_yn(paste0("Build a model now? (next you choose: step by step from the NCA (1 -> 2 -> 3 compartments ...), ",
                     "or a model from the Model builder / library)"), TRUE)) return(invisible(NULL))
  dp <- S$dosepoints[S$dosepoints %in% names(S$data)]
  if (!length(dp)) {
    cat("The model needs the dosepoint columns of an RsNLME dataset (step 2, e.g. A1 / Aa) -> stopping here.\n")
    return(invisible(NULL))
  }
  resps <- names(nca$res)
  r <- if (length(resps) > 1L) ask_choice("Which response do you model (the parent)?", resps, resps[1]) else resps[1]
  N <- nca$res[[r]]; ind <- N$ind
  clc <- if ("CL" %in% names(ind)) "CL" else "CL_F"; vc <- if ("Vz" %in% names(ind)) "Vz" else "Vz_F"
  lv <- levels(N$obs$.str)
  src <- if (length(lv) > 1L) ask_choice(sprintf("Take CL and V from which NCA stratum of %s (%s, %s)?", r, nca$route$label,
                                                 if (nca$first_only) "first dose" else "all doses"), lv, lv[1]) else lv[1]
  if (N$sparse) {
    pr <- N$pooled[N$pooled$Stratum == src, , drop = FALSE]
    cl0 <- pr[[clc]][1]; v0 <- pr[[vc]][1]; how <- "naive pooled NCA"
    kr <- if (all(c("Tmax", "Lambda_z") %in% names(pr))) pr else NULL
  } else {
    lab <- if (length(N$st)) do.call(paste, c(lapply(N$st, function(s) paste(s, "=", ind[[s]])), sep = ", ")) else rep("All", nrow(ind))
    ii <- lab == src
    cl0 <- fm_geo(ind[[clc]][ii]); v0 <- fm_geo(ind[[vc]][ii]); how <- sprintf("geometric mean of %d individual NCA", sum(ii & is.finite(ind[[clc]])))
    kr <- if (all(c("Tmax", "Lambda_z") %in% names(ind))) ind[ii, , drop = FALSE] else NULL
  }
  if (!is.finite(cl0) || !is.finite(v0)) { cat("CL / V could not be computed for", src, "-> stopping here.\n"); return(invisible(NULL)) }
  cat(sprintf("\nFrom the NCA (%s, %s, %s): %s = %s, %s = %s\n", src, nca$route$label, how, clc, signif(cl0, 4), vc, signif(v0, 4)))
  # extravascular: Ka from Tmax and lambda_z (the same as for the Model builder); otherwise Ka = 1
  ka0 <- 1
  if (identical(nca$type, "Extravascular") && !is.null(kr)) { kk <- nca_ka_tmax(kr$Tmax, kr$Lambda_z)
    if (!is.null(kk)) { ka0 <- kk[1]
      cat(sprintf("From the NCA: Ka = %s /h from Tmax and lambda_z (absorption faster than elimination). Flip-flop alternative (not identifiable without IV): Ka = %s, V = %s\n",
                  format(kk[1]), format(kk[2]), format(signif(cl0 / kk[1], 4)))) } }

  durcol <- eda_find(names(S$data), c("DUR", "Dur", "DURATION", "TINF"))
  iv <- if ("A1" %in% dp) "A1" else NA_character_
  ev <- setdiff(dp, "A1"); ev <- if (length(ev)) ev[1] else NA_character_
  inf <- !is.na(iv) && nzchar(durcol) && any(eda_num(S$data[[durcol]][is.finite(eda_num(S$data[[iv]])) & eda_num(S$data[[iv]]) > 0]) > 0, na.rm = TRUE)
  M <- list(iv = iv, ev = ev, bio = !is.na(iv) && !is.na(ev), inf = inf, durcol = durcol, resp = r)
  cat("Model: 1 compartment;", if (!is.na(iv)) paste0("A1 = IV", if (inf) paste0(" infusion (duration column ", durcol, ")") else " bolus") else "",
      if (!is.na(ev)) paste0(if (!is.na(iv)) "; " else "", ev, " = first-order absorption (Ka)", if (M$bio) ", bioavailability in the logit domain" else ""), "\n")
  # how the model is built: step by step (generated models) or a model drawn in the Model builder / any PML .mdl
  how_opts <- c("Step by step from the NCA: 1 -> 2 -> 3 compartments, absorption, elimination (sliders at each level)",
                "Use a model drawn in the Model builder (or any PML .mdl file): sliders, parameter settings, fit, GOF, VPC")
  if (!is.null(.S3$tr_preset)) how_opts[2] <- paste0("Use the model translated from NONMEM (", basename(.S3$tr_preset$mdl), "): sliders, parameter settings, fit, GOF, VPC")
  cust <- identical(ask_choice("How do you want to build the model?", how_opts, how_opts[if (is.null(.S3$tr_preset)) 1 else 2]), how_opts[2])
  yo <- S$obs$.y[S$obs$.resp == r & S$obs$.y > 0]
  # residual error model (kept for all the models of this response): mixed (default), proportional or additive.
  # Proposed additive SD = 10th percentile of the observed values (not the smallest value: that is often an
  # LLOQ / floor value repeated many times, and an additive SD started there can stay stuck)
  add0 <- fm_add_sd0(yo)
  if (!cust) {
    emix <- sprintf("Mixed: additive + proportional  (proposed: additive SD = %s, proportional SD = 0.3)", add0)
    errc <- ask_choice(sprintf("Residual error model of %s:", r),
                       c(emix, "Proportional  (proposed SD = 0.3)",
                         sprintf("Additive  (proposed SD = %s)", add0)),
                       emix)
    M$err <- c("prop", "add", "comb")[match(substr(errc, 1, 3), c("Pro", "Add", "Mix"))]
  } else M$err <- "comb"                   # the drawn model has its own error model (its error line is used as it is)
  est <- list(V = v0, Cl = cl0, Ka = ka0, F = 0.5, prop = 0.3, add = add0,
              tiny = signif(0.001 * stats::median(yo), 2), err = M$err)
  if (!cust) {
    if (M$err != "add")  est$prop <- ask_number("  Proportional SD", 0.3, min = 1e-12)
    if (M$err != "prop") est$add  <- ask_number(sprintf("  Additive SD (10th percentile of %s = %s, smallest = %s)", r, add0, signif(min(yo), 3)), add0, min = 1e-12)
    cat("Residual error:", fm_err_txt(M$err, est), "\n")
  }

  stem <- tools::file_path_sans_ext(basename(S$path))
  mb <- if (!is.null(S$base)) S$base else dirname(S$path)
  mdir <- .s3_dir(paste0("models|", mb), function() {      # keyed by the folder (Back + another folder: the new one)
    i <- 1L
    repeat { m <- file.path(mb, sprintf("models_%s_%02d", stem, i)); if (!dir.exists(m)) break; i <- i + 1L }
    m
  })
  mdir <- normalizePath(mdir, winslash = "/")
  try({ hf <- file.path(pkwf_project_home(), "report_folders.txt")   # folders the app's Report tab offers (of the current project)
        dir.create(dirname(hf), showWarnings = FALSE, recursive = TRUE)
        writeLines(utils::head(unique(c(mdir, if (file.exists(hf)) readLines(hf, warn = FALSE))), 50), hf) }, silent = TRUE)
  # the number of compartments is searched with LINEAR elimination; the elimination (keep linear /
  # add nonlinear / nonlinear only) is proposed once the number of compartments is agreed (phase 2).
  # nonlinear part -> regression of the NCA CL per dose level (done once per type)
  km0 <- signif(mean(N$obs$.y[is.finite(N$obs$.y) & N$obs$.y > 0]), 4)   # fallback Km = average concentration
  mmc <- new.env()
  mm_init <- function(elim) {
    elim <- fm_elim_of(elim); if (elim == "linear") return(NULL)
    if (!exists(elim, envir = mmc, inherits = FALSE)) assign(elim, list(r = fm_mm_setup(N, clc, elim, mdir)), envir = mmc)
    get(elim, envir = mmc)$r
  }
  elim1 <- "linear"
  mname <- paste0(stem, "_1cmt", fm_elim_tag(elim1))
  mdl_file <- file.path(mdir, paste0(mname, ".mdl"))

  # observed first-dose profiles per route (same stratum as the NCA source when possible)
  ob <- S$obs[S$obs$.resp == r, , drop = FALSE]
  blq <- eda_find(names(ob), c("BLQ", "BQL", "CENS")); if (nzchar(blq)) ob <- ob[!(eda_num(ob[[blq]]) %in% 1), , drop = FALSE]
  route_obs <- list()
  for (nm in c(iv, ev)[!is.na(c(iv, ev))]) if (!is.null(nca$routes[[nm]]))
    route_obs[[nm]] <- fm_route_obs(S, ob, nca$routes[[nm]], nca$routes, N$st, src)
  # the SLIDERS (every level: first model, more compartments, nonlinear elimination, drawn model) show EVERY dose
  # group, one panel per dose - not only the NCA stratum CL and V come from (route_obs: the console previews)
  route_all <- list()
  for (nm in names(route_obs)) route_all[[nm]] <- fm_route_obs(S, ob, nca$routes[[nm]], nca$routes, character(0), "All")

  # peripheral compartments: starting values from the curve stripping of the mean first-dose profile (same data as the NCA)
  strip0 <- tryCatch(fm_strip_obs(S, M, route_obs, est$Ka), error = function(e) NULL); est_nca <- est
  fm_qc_files(mdir, attr(strip0, "row"), attr(strip0, "prof"))
  # app: sliders + live curve of every route and dose (console: the preview / type-the-values loop below)
  if (!cust && !is.null(getOption("pkwf.bridge_dir"))) {
    ctx0 <- list(S = S, M = M, mdir = mdir)
    e1 <- fm_tune_gen(ctx0, M, est, 1L, elim1, route_all, yscale, "first_1cmt", "first model, 1 compartment, linear elimination (from the NCA)")
    if (!is.null(e1)) { est <- e1; writeLines(fm_mdl_lines(M, est, 1L, elim1), mdl_file) }
  }
  k <- 0L
  repeat {
    if (cust) break                                                              # drawn model: its own sliders below
    if (!is.null(getOption("pkwf.bridge_dir")) && length(route_obs)) break      # the sliders above replaced this loop
    k <- k + 1L
    writeLines(fm_mdl_lines(M, est, 1L, elim1), mdl_file)
    cat("\nInitial estimates (written to ", basename(mdl_file), "; ", fm_elim_short(elim1), " elimination):\n", sep = "")
    cat(sprintf("   V   = %s\n", signif(est$V, 5)))
    if (elim1 != "mm") cat(sprintf("   Cl  = %s\n", signif(est$Cl, 5)))
    if (elim1 != "linear") cat(sprintf("   Vmax = %s\n   Km   = %s\n", signif(est$Vmax, 5), signif(est$Km, 5)))
    if (!is.na(ev)) cat(sprintf("   Ka  = %s\n", signif(est$Ka, 5)))
    if (M$bio) cat(sprintf("   bio = %s   (logitbio = %s)\n", signif(est$F, 4), signif(log(est$F / (1 - est$F)), 4)))
    cat("   residual error:", fm_err_txt(M$err, est), "\n")
    fm_preview(S, M, est, route_obs, yscale, mdir, sprintf("%02d", k), elim1)
    cat("   preview plot (observed mean vs predicted typical profile) in", mdir, "\n")
    if (ask_yn("Accept these initial estimates?", TRUE)) break
    cat("Enter the new values (Enter = keep):\n")
    est$V  <- ask_number("  V",  signif(est$V, 5),  min = 1e-12)
    if (elim1 != "mm") est$Cl <- ask_number("  Cl", signif(est$Cl, 5), min = 1e-12)
    if (elim1 != "linear") { est$Vmax <- ask_number("  Vmax", signif(est$Vmax, 5), min = 1e-12)
                             est$Km   <- ask_number("  Km",   signif(est$Km, 5),   min = 1e-12) }
    if (!is.na(ev)) est$Ka <- ask_number("  Ka", signif(est$Ka, 5), min = 1e-12)
    if (M$bio) repeat { est$F <- ask_number("  bio (between 0 and 1)", signif(est$F, 4), min = 1e-6); if (est$F < 1) break
                        cat("  -> bio must be < 1\n") }
  }

  # ---- fit the whole dataset, compare 1 -> 2 -> 3 compartments ----------------
  if (!requireNamespace("Certara.RsNLME", quietly = TRUE)) { cat("Certara.RsNLME is not installed -> cannot fit here.\n"); return(invisible(NULL)) }
  ctx <- list(S = S, M = M, dp = dp, r = r, src = src, nca = nca, mdir = mdir, stem = stem)
  if (cust) {                                   # ---- model drawn in the Model builder (or any PML .mdl)
    cs <- fm_custom_start(ctx, est, route_all, strip0)
    if (is.null(cs)) return(invisible(list(dir = mdir, est = est)))
    ctx <- cs$ctx
  }
  estargs <- ask_estargs(ode_default = if (cust || elim1 != "linear") "DVERK" else "MatrixExponent")
  host <- ask_cores()
  hr(if (cust) paste("FIT OF THE WHOLE DATASET -", basename(ctx$M$custom$file)) else "FIT OF THE WHOLE DATASET - 1 compartment, linear elimination")
  cur <- if (cust) fm_fit(ctx, list(err = M$err), cs$ncmt, estargs, host, "linear", mname = cs$mname,
                          desc = paste("model drawn in the Model builder:", basename(ctx$M$custom$file), "(step 3)")) else
    fm_fit(ctx, est, 1L, estargs, host, "linear")
  if (is.null(cur)) return(invisible(list(dir = mdir, mdl = mdl_file, est = est)))
  models <- list(cur)
  cur <- fm_show_gof(cur, fm_lab(cur)); models[[1]] <- cur
  fin_txt <- function(m) sprintf("%s  (-2LL = %.2f, AIC = %.2f%s)", fm_lab(m), m$ofv, m$aic,
                                 if (!is.null(m$lrt)) sprintf(", p vs %s = %s", m$lrt$ref_lab, format.pval(m$lrt$p, digits = 3)) else "")
  final <- NULL; base <- NULL
  if (cust) final <- cur                       # drawn model: no step-by-step phases -> its fit is the final model
  if (!cust) { fm_qc_models(mdir, models)
    fm_qc_start(mdir, cur, est, NULL, list(V = list(est_nca$V, "the NCA"), Cl = list(est_nca$Cl, "the NCA"), Ka = list(est_nca$Ka, "the NCA (Tmax and lambda_z)")))
    if (is.null(strip0)) cat("\nCurve stripping: no usable mean profile -> V2 = V3 = V, Cl2 = Cl3 = Cl\n") else {
    sg <- function(n, v) if (is.finite(strip0[[v]])) sprintf("%s = %s, Cl%s = %s", v, strip0[[v]], n, strip0[[paste0("Cl", n)]]) else NULL
    s2 <- sg(2, "V2"); s3 <- sg(3, "V3")
    cat("\nCurve stripping of the mean profile (starting values of the peripheral compartments): ", paste(c(s2, s3), collapse = "; "), "\n", sep = "")
    for (w in attr(strip0, "why")) cat("   not possible for", w, "-> backup: V2 = V3 = V, Cl2 = Cl3 = Cl\n") } }
  # ---- PHASE 1: number of compartments (linear elimination) -----------------
  if (!cust) repeat {
    n <- cur$ncmt
    best <- fm_best(models)    # simplest model unless the LRT says the next one is significantly better
    if (length(models) > 1L) fm_compare(models)
    pin <- if (n < 3) fm_periph_init(cur$est, n + 1L, strip0) else NULL
    test_lab <- if (n < 3) sprintf("Test %d compartments  (V%d = %s, Cl%d = %s %s; other parameters from the %d-compartment fit)",
                                   n + 1, n + 1, signif(pin$V, 3), n + 1, signif(pin$Cl, 3), pin$how, n) else NULL
    fin_lab <- vapply(models, function(m) sprintf("Keep %d compartment%s  %s -> next: the elimination (keep linear / add nonlinear / nonlinear only)",
                                                  m$ncmt, if (m$ncmt > 1) "s" else "", sub("^[^(]*", "", fin_txt(m))), "")
    # 1 compartment: test 2 first (default); later: the models, then the next test
    # suggestion: next test if the last model was significantly better (p < FM_ALPHA), else the best model
    if (n > 1) {
      if (best == length(models) && !is.null(test_lab)) test_lab <- paste0(test_lab, "   <- SUGGESTED")
      else fin_lab[best] <- paste0(fin_lab[best], "   <- SUGGESTED")
    }
    opts <- if (n == 1) c(test_lab, fin_lab, "Stop here") else c(fin_lab, test_lab, "Stop here")
    def <- if (n == 1) opts[1] else opts[grep("SUGGESTED", opts)[1]]
    ch <- match(ask_choice(sprintf("Number of compartments - what next? (fitted: %s)", paste0(vapply(models, `[[`, 1L, "ncmt"), "C", collapse = ", ")), opts, def), opts)
    if (!is.null(test_lab) && identical(opts[ch], test_lab)) {
      e2 <- cur$est
      e2[[paste0("V", n + 1)]] <- pin$V; e2[[paste0("Cl", n + 1)]] <- pin$Cl
      e3 <- fm_tune_gen(ctx, M, e2, n + 1L, "linear", route_all, yscale, sprintf("cmt%d", n + 1),
                        sprintf("%d compartments, linear elimination (other parameters from the %d-compartment fit)", n + 1, n))
      if (!is.null(e3)) e2 <- e3
      if (!ask_yn("Same estimation settings as the previous fit?", TRUE)) estargs <- ask_estargs()
      hr(sprintf("FIT OF THE WHOLE DATASET - %d compartments, linear elimination", n + 1))
      nw <- fm_fit(ctx, e2, n + 1L, estargs, host, "linear")
      if (is.null(nw)) { cat("The", n + 1, "compartment fit failed - you stay with", n, "compartment(s).\n"); next }
      nw$lrt <- fm_lrt_ref(models, cur, nw)
      nw <- fm_show_gof(nw, fm_lab(nw))
      ru <- if (is.null(pin$from)) "curve stripping" else NULL
      fm_qc_start(mdir, nw, e2, cur, stats::setNames(list(list(pin$V, ru %||% paste0("backup rule: = V", pin$from)), list(pin$Cl, ru %||% paste0("backup rule: = Cl", pin$from))), paste0(c("V", "Cl"), n + 1)))
      models[[length(models) + 1L]] <- nw; fm_qc_models(mdir, models)
      cur <- nw
      next
    }
    if (opts[ch] == "Stop here") break
    base <- models[[match(opts[ch], fin_lab)]]
    break
  }
  # ---- PHASE 1b: absorption of the oral dose (first-order / transit compartments / transit statement) ----
  if (!is.null(base) && !is.na(M$ev)) {
    ab <- fm_absorption_phase(ctx, base, estargs, host, yscale)
    base <- ab$base; ctx <- ab$ctx; M <- ctx$M
    models <- c(models, ab$new); fm_qc_models(mdir, models)
  }
  # ---- PHASE 2: elimination of the agreed number of compartments --------------
  #   keep linear / linear + Michaelis-Menten / Michaelis-Menten only; starting values of the
  #   nonlinear part from the regression CL = [CLbase +] Vmax / (Km + Cavg) on the NCA dose levels
  if (!is.null(base)) {
    nb <- base$ncmt
    cand <- list(base)
    repeat {
      hr(sprintf("ELIMINATION - %d compartment%s", nb, if (nb > 1) "s" else ""))
      if (length(cand) > 1L) fm_compare(cand)
      bestc <- fm_best(cand)
      left <- setdiff(c("both", "mm"), vapply(cand, function(m) fm_elim_of(m$elim), ""))
      tst <- c(both = sprintf("Add a nonlinear part        -> test %d compartment%s, linear + Michaelis-Menten elimination", nb, if (nb > 1) "s" else ""),
               mm   = sprintf("Nonlinear only              -> test %d compartment%s, Michaelis-Menten elimination", nb, if (nb > 1) "s" else ""))[left]
      fin <- vapply(cand, function(m) paste0(if (fm_elim_of(m$elim) == "linear" && length(cand) == 1L) "Keep linear elimination     -> " else "",
                                             "Final model = ", fin_txt(m), " -> all GOF + VPC + final .mdl/.mmdl"), "")
      if (length(cand) > 1L) fin[bestc] <- paste0(fin[bestc], "   <- SUGGESTED")
      opts <- c(fin, unname(tst), "Stop here")
      def <- if (length(cand) > 1L) opts[grep("SUGGESTED", opts)[1]] else opts[1]
      ch <- match(ask_choice(sprintf("Elimination of the %d-compartment model:", nb), opts, def), opts)
      if (opts[ch] == "Stop here") break
      if (ch <= length(fin)) { final <- cand[[ch]]; break }
      elim_new <- names(tst)[ch - length(fin)]
      e2 <- ei <- fm_elim_init(base$est, elim_new, km0, mm_init(elim_new))   # peripheral / other parameters from the linear fit
      cat("\nStarting values:", if (elim_new == "both") sprintf("Cl = %s,", signif(e2$Cl, 4)) else "",
          sprintf("Vmax = %s, Km = %s\n", signif(e2$Vmax, 4), signif(e2$Km, 4)))
      if (is.null(base$custom)) {
        Mb <- M; if (!is.null(base$abs)) Mb$abs <- base$abs
        e3 <- fm_tune_gen(ctx, Mb, e2, nb, elim_new, route_all, yscale, paste0("elim_", elim_new, nb), fm_lab(list(ncmt = nb, elim = elim_new, abs = base$abs)))
        if (!is.null(e3)) e2 <- e3
      }
      if (!ask_yn("Same estimation settings as the previous fit? (MatrixExponent is switched to DVERK automatically)", TRUE))
        estargs <- ask_estargs(ode_default = "DVERK")
      lab <- fm_lab(list(ncmt = nb, elim = elim_new))
      hr(paste("FIT OF THE WHOLE DATASET -", lab))
      nw <- fm_fit(ctx, e2, nb, estargs, host, elim_new)
      if (is.null(nw)) { cat("The fit of the", lab, "model failed.\n"); next }
      nw$lrt <- fm_lrt_ref(cand, base, nw)
      nw <- fm_show_gof(nw, lab)
      cand[[length(cand) + 1L]] <- nw
      models[[length(models) + 1L]] <- nw; fm_qc_models(mdir, models)
      fm_qc_start(mdir, nw, e2, base, list(Vmax = list(ei$Vmax, "regression of the clearance on the concentration (NCA)"), Km = list(ei$Km, "regression of the clearance on the concentration (NCA)"),
                                           Cl = list(ei$Cl, "regression of the clearance on the concentration (NCA)")))
    }
  }
  repeat {
    if (is.null(final)) break
    # ---- final model ---------------------------------------------------------
    cmt_txt <- fm_lab(final)
    # FINAL_MODEL folder = final .mdl + .mmdl (final estimates as initial values) + the dataset -> open it in Pirana
    fdir <- file.path(mdir, "FINAL_MODEL"); dir.create(fdir, showWarnings = FALSE)
    file.copy(S$path, fdir, overwrite = TRUE)
    Mf <- M; Mf$custom <- final$custom; if (!is.null(final$abs)) Mf$abs <- final$abs     # edited code / absorption of the final model
    writeLines(fm_mdl_lines(Mf, final$est, final$ncmt, final$elim), file.path(fdir, basename(final$mdl)))
    mm <- readLines(final$mmdl, warn = FALSE)
    i1 <- which(mm == "##MODEL"); i2 <- which(mm == "##ESTARGS")
    mm <- c(mm[seq_len(i1)], fm_mdl_lines(Mf, final$est, final$ncmt, final$elim), "", mm[i2:length(mm)])
    mm <- sub("^##DATA .*$", paste0("##DATA ", basename(S$path)), mm)
    mm <- sub("^##Description: (.*)$", "##Description: FINAL \\1 - initial values = final estimates", mm)
    writeLines(mm, file.path(fdir, basename(final$mmdl)))
    hr(sprintf("FINAL MODEL: %s", cmt_txt))
    fm_final_box(fdir, final, S, cmt_txt)
    if (ask_yn("All GOF plots of the final model?", TRUE))
      final <- fm_show_gof(final, paste("FINAL -", cmt_txt), all = TRUE)
    final <- fm_final_extras(final, S$data, S$id, S$time, host, yscale, fdir, paste("FINAL", r, "-", cmt_txt),
                             excl = c(dp, unique(S$obs$.resp)),      # dosepoints / observations are never strata
                             model_files = list(mmdl = file.path(fdir, basename(final$mmdl)), mdl = file.path(fdir, basename(final$mdl))), inplace = TRUE,
                             final_dir = fdir)
    cat("\nFINAL MODEL (", cmt_txt, "):\n   folder for Pirana: ", fdir,
        "\n      ", basename(final$mdl), " + ", basename(final$mmdl), " + ", basename(S$path),
        "\n   fit: ", final$fit_dir,
        if (!is.null(final$gof_dir)) paste0("\n   GOF: ", final$gof_dir),
        if (!is.null(final$par_file)) paste0("\n   parameters: ", final$par_file),
        if (!is.null(final$vpc_dir)) paste0("\n   VPC: ", final$vpc_dir), "\n", sep = "")
    if (interactive() && !isTRUE(.S3$muted) && .Platform$OS.type == "windows") try(shell.exec(fdir), silent = TRUE)
    break
  }
  invisible(list(dir = mdir, models = models, final = final, ctx = ctx, host = host, estargs = estargs))
}

# ---- a model drawn in the Model builder (or any PML .mdl / .mmdl) ---------------------------------------
# picks the file, maps its dosepoints / observations / covariates to the dataset columns, offers the NCA
# V and Cl, sliders (curve drawn by the NLME engine), and returns ctx with M$custom set (+ ncmt, mname)
# the folder of the app's current project (PK_workflow/projects/<name>, from current_project.txt), else PK_workflow
# the workflow folder chosen when PK_workflow_app.R installed it (PKWF_HOME from the app, else the remembered choice), else Documents/PK_workflow
pkwf_root <- function() {
  h <- Sys.getenv("PKWF_HOME"); if (nzchar(h)) return(normalizePath(h, winslash = "/", mustWork = FALSE))
  pf <- tryCatch(file.path(tools::R_user_dir("PKworkflow", "config"), "location.txt"), error = function(e) "")
  if (nzchar(pf) && file.exists(pf)) { p <- trimws(readLines(pf, warn = FALSE)[1]); if (length(p) && !is.na(p) && dir.exists(p)) return(p) }
  file.path(normalizePath("~", winslash = "/", mustWork = FALSE), "PK_workflow")
}
pkwf_project_home <- function() {
  root <- pkwf_root(); cf <- file.path(root, "current_project.txt")
  n <- if (file.exists(cf)) trimws(readLines(cf, warn = FALSE)[1]) else ""
  if (!length(n) || is.na(n) || !nzchar(n)) return(root)
  lf <- file.path(root, "project_locations.txt")            # projects saved in another folder (chosen at creation)
  if (file.exists(lf)) { l <- strsplit(readLines(lf, warn = FALSE, encoding = "UTF-8"), "\t", fixed = TRUE)
    for (x in l) if (length(x) >= 2 && identical(x[1], n) && dir.exists(x[2])) return(x[2]) }
  if (dir.exists(file.path(root, "projects", n))) file.path(root, "projects", n) else root
}
# the FINAL dataset of the project (chosen in the app: "to use for fitting or simulating"): used without asking. "" = none
pkwf_final_dataset <- function() { if (is.null(getOption("pkwf.bridge_dir"))) return(""); f <- file.path(pkwf_project_home(), "final_dataset.json"); if (!file.exists(f)) return("")
  x <- tryCatch(jsonlite::fromJSON(f, simplifyVector = TRUE), error = function(e) NULL); if (is.null(x$path) || !file.exists(x$path)) return("")
  cat("Final dataset of the project:", x$path, "\n   (to use another one: 'Final dataset' at the top of the app)\n")
  if (!identical(unname(tools::md5sum(x$path)), x$md5)) cat("   WARNING: this file was changed on the disk after you chose it.\n")
  x$path }
fm_custom_start <- function(ctx, est, route_obs, strip = NULL) {
  S <- ctx$S; cols <- names(S$data)
  home <- pkwf_root()
  mbd <-file.path(pkwf_project_home(), "model_builder"); lib <- file.path(home, "model_library")   # my models: of the project; library: shared
  lst <- function(d) { x <- if (dir.exists(d)) list.files(d, "\\.(mdl|mmdl)$", full.names = TRUE) else character(0); x[order(file.info(x)$mtime, decreasing = TRUE)] }
  fl <- lst(lib); fl <- fl[order(basename(fl))]                       # library: alphabetical; my models: newest first
  fs <- c(lst(mbd), fl)
  lab <- c(paste("My models:", basename(lst(mbd))), if (length(fl)) paste("Library:", gsub("_", " ", sub("\\.(mdl|mmdl)$", "", basename(fl)))))
  other <- "Another PML file (.mdl / .mmdl) - choose it"
  f <- if (!is.null(.S3$tr_preset$mdl) && file.exists(.S3$tr_preset$mdl)) {      # translated from NONMEM: that model
    cat("Model translated from NONMEM:", normalizePath(.S3$tr_preset$mdl, winslash = "/"), "\n"); .S3$tr_preset$mdl
  } else if (length(fs)) {
    cat("My models:", mbd, "\nLibrary:  ", lib, "\n")
    a <- ask_choice("Which model (your models newest first, then the library)?", c(lab, other), lab[1])
    if (a == other) "" else fs[match(a, lab)]
  } else { cat("No model saved in", mbd, "yet (Model builder tab: draw it, then 'Save').\n"); "" }
  if (!nzchar(f)) f <- ask_file("Choose the PML model file (.mdl or .mmdl)", c("mdl", "mmdl", "txt"), if (dir.exists(mbd)) mbd else NULL, "PML model")
  if (!length(f) || !nzchar(f) || !file.exists(f)) { cat("No model file -> stopping here.\n"); return(NULL) }
  txt <- readLines(f, warn = FALSE)
  i1 <- which(trimws(txt) == "##MODEL")[1]
  if (!is.na(i1)) { j <- grep("^##", txt); i2 <- j[j > i1][1]; if (is.na(i2)) i2 <- length(txt) + 1L; txt <- txt[(i1 + 1L):(i2 - 1L)] }
  txt <- txt[cumsum(nzchar(trimws(txt))) > 0]
  if (!any(grepl("\\{", txt))) { cat("This file has no PML model block ( name(){ ... } ) -> stopping here.\n"); return(NULL) }
  txt <- txt[!grepl("^\\s*# mg_model ", txt)]          # the builder's drawing (one long comment line) stays in the library file
  code <- sub("#.*$", "", txt)
  grab <- function(pat) unique(unlist(lapply(regmatches(code, gregexpr(pat, code, perl = TRUE)), function(x) sub(pat, "\\1", x, perl = TRUE))))
  dps  <- grab("dosepoint2?\\(\\s*([A-Za-z_][A-Za-z0-9_]*)")
  obsn <- grab("observe\\(\\s*([A-Za-z_][A-Za-z0-9_]*)\\s*=")
  covs <- unique(trimws(gsub("[()*]", "", unlist(strsplit(grab("(?:f?covariate|interpolate)\\(([^;]*?)\\)\\s*$"), ",")))))
  covs <- covs[nzchar(covs)]
  if (!length(dps) || !length(obsn)) { cat("The model needs at least one dosepoint and one observe statement -> stopping here.\n"); return(NULL) }
  cat("\nModel:", basename(f), "\n   dose points:", paste(dps, collapse = ", "), "  observations:", paste(obsn, collapse = ", "),
      if (length(covs)) paste("  covariates:", paste(covs, collapse = ", ")) else "", "\n")
  # mapping: same name in the dataset, else asked
  dcols <- unique(c(ctx$dp, S$dosepoints[S$dosepoints %in% cols]))
  pick <- function(q, opts, def) if (length(opts) == 1L) opts else ask_choice(q, opts, def)
  map <- c(paste0("id=", S$id), paste0("time=", S$time))
  # '# dosecol X = Y' (written by the builder): the dose point X reads the dataset column of Y (e.g. a dose split
  # over 2 absorption sites: both dose points read the same column)
  hint <- regmatches(txt, regexec("#\\s*dosecol\\s+([A-Za-z_][A-Za-z0-9_]*)\\s*=\\s*([A-Za-z_][A-Za-z0-9_]*)", txt))
  hint <- do.call(rbind, lapply(hint[lengths(hint) == 3], function(x) data.frame(dp = x[2], col = x[3], stringsAsFactors = FALSE)))
  dmap <- character(0)
  for (d in dps) { h <- if (!is.null(hint)) hint$col[hint$dp == d][1] else NA
    cl <- if (d %in% cols) d else if (!is.na(h) && h %in% cols) h else if (!is.na(h) && !is.na(dmap[h])) dmap[[h]] else
      pick(sprintf("Which dataset column holds the doses of the dose point %s?", d), dcols, dcols[1])
    dmap[d] <- cl; map <- c(map, paste0(d, "=", cl)) }
  # responses: same name in the dataset; else the response of this step-3 run (first observe), else asked among
  # the responses of the dataset not used yet
  resp_cols <- unique(c(ctx$r, setdiff(unique(as.character(S$obs$.resp)), ctx$r)))
  used <- intersect(obsn, cols)
  for (k in seq_along(obsn)) { o <- obsn[k]
    left <- setdiff(resp_cols[resp_cols %in% cols], used)
    cl <- if (o %in% cols) o else if (k == 1L && !ctx$r %in% used) ctx$r else
      pick(sprintf("Which dataset column holds the observations %s?", o), c(left, setdiff(cols, left)), if (length(left)) left[1] else cols[1])
    used <- c(used, cl); map <- c(map, paste0(o, "=", cl)) }
  if (length(obsn) > 1) cat("Several responses: they are fitted SIMULTANEOUSLY (one -2LL, one residual error per response).\n")
  for (cv in covs) { cl <- if (cv %in% cols) cv else if (tolower(cv) %in% c("dur", "duration") && nzchar(ctx$M$durcol)) ctx$M$durcol else
      pick(sprintf("Which dataset column is the covariate %s?", cv), cols, cols[1])
    map <- c(map, paste0(cv, "=", cl)) }
  mdv <- eda_find(cols, "MDV"); if (nzchar(mdv) && !any(startsWith(map, "MDV="))) map <- c(map, paste0("MDV=", mdv))
  cat("Mapping:", paste(map, collapse = "  "), "\n")
  # NCA values for the central volume and the clearance (when the model has tvV / tvCl)
  fx <- fm_fixefs(txt); nca <- list()
  nmv <- fx$name[tolower(fx$name) == "tvv"][1]; nmc <- fx$name[tolower(fx$name) == "tvcl"][1]   # tvCL / TVV of a translated model too
  if (!is.na(nmv) && is.finite(est$V)) nca[[nmv]] <- signif(est$V, 4)
  if (!is.na(nmc) && is.finite(est$Cl)) nca[[nmc]] <- signif(est$Cl, 4)
  # its peripheral compartments (tvV2 / tvCl2 or tvQ, tvV3 / tvCl3 or tvQ3): from the curve stripping; not possible = the backup rule
  # V2 = V3 = V, Cl2 = Cl3 = Cl (a model translated from NONMEM keeps its own peripheral values)
  if (is.null(.S3$tr_preset)) { lw <- tolower(fx$name); n3 <- "tvv3" %in% lw
    for (k in 2:3) { p <- c(match(paste0("tvv", k), lw), stats::na.omit(match(paste0(c("tvcl", "tvq", if (k == 2) "tvq"), c(k, k, if (k == 2) "")), lw))[1])
      v <- if (!anyNA(p)) fm_strip_get(strip, k, if (n3) 3L else 2L)
      if (is.null(v) && !anyNA(p) && isTRUE(is.finite(est$V)) && isTRUE(is.finite(est$Cl))) v <- c(V = est$V, Cl = est$Cl)
      if (!is.null(v)) { nca[[fx$name[p[1]]]] <- signif(v[["V"]], 4); nca[[fx$name[p[2]]]] <- signif(v[["Cl"]], 4) } } }
  if (length(nca) && ask_yn(sprintf("Start %s from the NCA?", paste(sprintf("%s = %s", names(nca), unlist(nca)), collapse = ", ")), TRUE))
    txt <- fm_set_fixefs(txt, nca)
  # working copy next to the dataset in the models folder (the sliders write the accepted values into it)
  nm <- gsub("[^A-Za-z0-9_]", "_", tools::file_path_sans_ext(basename(f)))
  mname <- fm_short_mname(paste0("drawn_", nm), ctx$mdir)       # the models folder already carries the dataset name
  wf <- file.path(ctx$mdir, paste0(mname, "_start.mmdl"))
  writeLines(c(paste0("##DATA ", basename(S$path)), "", paste0("##MAP  ", paste(map, collapse = " ")), "", "##MODEL", txt, "",
               "##ESTARGS", "sort=FALSE method=FOCE-ELS ODE=DVERK", ""), wf)
  if (!identical(tolower(normalizePath(dirname(S$path), winslash = "/")), tolower(ctx$mdir))) file.copy(S$path, ctx$mdir, overwrite = TRUE)
  if (!is.null(getOption("pkwf.bridge_dir")) && ask_yn("Play with the initial estimates (sliders; curve drawn by the NLME engine)?", TRUE)) {
    obs0 <- NULL
    for (r0 in names(route_obs)) { o <- route_obs[[r0]]; if (is.null(o) || !nrow(o)) next
      obs0 <- rbind(obs0, data.frame(id = paste(r0, o$.id, o$.dose_no), dose = o$.dose, t = o$.tad_nca, y = o$.y)) }
    if (is.null(obs0)) obs0 <- data.frame(id = character(0), dose = numeric(0), t = numeric(0), y = numeric(0))
    fm_tune_custom(wf, NULL, ctx, obs0)
    w <- readLines(wf, warn = FALSE); j1 <- which(w == "##MODEL")[1]; j <- grep("^##", w); j2 <- j[j > j1][1]
    txt <- w[(j1 + 1L):(j2 - 1L)]; txt <- txt[seq_len(max(which(nzchar(trimws(txt)))))]
  }
  # compartments = the states, not the dose clocks (tad_*) and not the absorption depots (a dose point whose
  # equation only loses drug, e.g. deriv(Aa = -Ka * Aa)): ADVAN2 = 1 compartment, as NONMEM counts it
  dl <- grep("^\\s*deriv\\(\\s*[A-Za-z_][A-Za-z0-9_]*\\s*=", code, value = TRUE); dl <- dl[!grepl("^\\s*deriv\\(\\s*tad_", dl)]
  dnm <- sub("^\\s*deriv\\(\\s*([A-Za-z_][A-Za-z0-9_]*)\\s*=.*$", "\\1", dl)
  rhs <- trimws(sub("\\)\\s*(#.*)?$", "", sub("^[^=]*=", "", dl)))
  dps <- unlist(regmatches(code, gregexpr("dosepoint1?\\(\\s*[A-Za-z_][A-Za-z0-9_]*", code)))
  dps <- sub("^dosepoint1?\\(\\s*", "", dps)
  depot <- dnm %in% dps & startsWith(rhs, "-") & !grepl("\\+", rhs)
  ncmt <- max(1L, sum(!depot))
  ctx$M$custom <- list(model = txt, map = map, file = f, drawn = TRUE, name = nm, obs_cols = unique(used))
  list(ctx = ctx, ncmt = ncmt, mname = mname)
}
#<<< QC piece S15
#>>> QC piece S17: lines 3713-3843 of step3_make_mmdl_from_mdl.R

# ---- EDITED code: new structural parameters -------------------------------------------------------------
# names USED in the code that nothing defines (no assignment, state, stparm, covariate, error, observe ...) ->
# new structural parameters; stparm(X = tvX ...) without fixef(tvX ...) -> missing fixef; n<X> etas used in a
# stparm but in no ranef -> missing random effect. Returns list(new, nofx, noeta, stparm).
FM_PML_WORDS <- c("deriv", "dosepoint", "dosepoint2", "urinecpt", "transit", "observe", "multi", "LL", "count", "ordinal", "event",
                  "error", "stparm", "fixef", "ranef", "covariate", "fcovariate", "interpolate", "sequence", "sleep", "diag", "block", "same",
                  "c", "exp", "log", "log10", "sqrt", "abs", "min", "max", "ilogit", "logit", "sin", "cos", "tan", "pow", "lgamm", "lgamma",
                  "sigma", "if", "else", "probit", "iprobit", "floor", "ceil", "phi", "t", "freeze", "delay", "delayInfCpt", "gammaDistrib",
                  "secondary", "real", "double", "int", "return", "dobefore", "doafter", "cfMicro", "cfMacro", "cfMacro1", "strip", "test")
fm_code_names <- function(body) {
  l <- sub("#.*$", "", body); l <- l[!grepl("^\\s*ranef\\s*\\(", l)]
  eta <- unique(unlist(regmatches(sub("#.*$", "", body)[grepl("^\\s*ranef\\s*\\(", body)],
                                  gregexpr("\\bn[A-Za-z0-9_]+\\b", sub("#.*$", "", body)[grepl("^\\s*ranef\\s*\\(", body)]))))
  x <- paste(l, collapse = " ; ")
  x <- gsub("(?<![A-Za-z0-9_.])[0-9]*\\.?[0-9]+([eE][-+]?[0-9]+)?", " ", x, perl = TRUE)          # numbers
  tok <- regmatches(x, gregexpr("[A-Za-z_][A-Za-z0-9_]*\\s*(==|=|\\()?", x))[[1]]
  nm <- trimws(sub("\\s*(==|=|\\()$", "", tok))
  def <- unique(nm[grepl("[^=]=$", tok) | grepl("^[A-Za-z_][A-Za-z0-9_]*=$", gsub("\\s", "", tok))])   # X = ... (assignment / argument name)
  fun <- unique(nm[grepl("\\($", tok)])
  first <- function(fn) unique(unlist(lapply(regmatches(x, gregexpr(sprintf("\\b%s\\s*\\(\\s*([A-Za-z_][A-Za-z0-9_]*)", fn), x, perl = TRUE)),
                                                function(z) sub(sprintf("^%s\\s*\\(\\s*", fn), "", z, perl = TRUE))))
  states <- unique(c(first("transit"), first("dosepoint2?"), first("deriv"), first("urinecpt")))
  covs <- unique(unlist(lapply(regmatches(x, gregexpr("\\b(f?covariate|interpolate)\\s*\\(([^)]*)\\)", x, perl = TRUE)),
                               function(z) trimws(unlist(strsplit(gsub("^[a-z]+\\s*\\(|\\)$|\\*|\\(|\\)", "", z), ","))))))
  st <- unique(sub("^stparm\\s*\\(\\s*([A-Za-z_][A-Za-z0-9_]*).*$", "\\1", regmatches(x, gregexpr("stparm\\s*\\(\\s*[A-Za-z_][A-Za-z0-9_]*", x))[[1]]))
  fxn <- fm_fixefs(body)$name
  used <- setdiff(unique(nm), c(def, fun, states, covs, eta, fxn, FM_PML_WORDS))
  stu <- regmatches(x, gregexpr("stparm\\s*\\([^;]*", x))[[1]]
  nofx <- st[vapply(st, function(p) any(grepl(sprintf("\\btv%s\\b", p), stu)) && !paste0("tv", p) %in% fxn, logical(1))]
  noeta <- intersect(grep("^n[A-Za-z0-9_]+$", used, value = TRUE), unlist(regmatches(stu, gregexpr("\\bn[A-Za-z0-9_]+\\b", stu))))
  new <- setdiff(used, c(paste0("tv", st), noeta))
  list(new = new, nofx = nofx, noeta = noeta, stparm = st)
}
# proposed settings of a new parameter from its name: initial value, bounds, random effect
fm_newpar_default <- function(p) {
  r <- function(v, lo, up, eta) list(value = v, lower = lo, upper = up, eta = eta)
  if (grepl("^Ntr", p)) r(3, 0, 49, FALSE) else if (grepl("^(logit|dlogit)", p)) r(0, NA, NA, FALSE) else
  if (grepl("^(Tlag|Lag|tlag)", p)) r(0.5, 0, NA, FALSE) else if (grepl("^MTT", p)) r(2, 0, NA, TRUE) else
  if (grepl("^(Ktr|Ka|ka|k[0-9])", p)) r(1, 0, NA, TRUE) else if (grepl("^V", p)) r(10, 0, NA, TRUE) else
  if (grepl("^(Cl|CL|Q)", p)) r(1, 0, NA, TRUE) else if (grepl("^(D|Dur)[0-9]*$", p)) r(1, 0, NA, FALSE) else r(1, 0, NA, FALSE)
}
# after editing: list the structural parameters added by the edit and complete the code of the new ones
# (stparm + fixef [+ ranef]), so they appear in the initial estimates (sliders) and the edited model fits
fm_complete_params <- function(ef, old_body = character(0)) {
  txt <- readLines(ef, warn = FALSE); i1 <- which(txt == "##MODEL")[1]; if (is.na(i1)) return(invisible(FALSE))
  j <- grep("^##", txt); i2 <- j[j > i1][1]; if (is.na(i2)) i2 <- length(txt) + 1L
  body <- txt[(i1 + 1L):(i2 - 1L)]; K <- fm_code_names(body)
  summ <- function(b) if (length(old_body)) { old <- fm_code_names(old_body)$stparm; now <- fm_code_names(b)$stparm
    a <- setdiff(now, old); g <- setdiff(old, now)
    if (length(a)) cat("\nStructural parameters ADDED by your edit:", paste(a, collapse = ", "), "(they are in the initial estimates)\n")
    if (length(g)) cat("Structural parameters REMOVED by your edit:", paste(g, collapse = ", "), "\n") }
  if (!length(K$new) && !length(K$nofx) && !length(K$noeta)) { summ(body); return(invisible(TRUE)) }
  hr("NEW STRUCTURAL PARAMETERS IN THE EDITED CODE")
  if (length(K$new)) cat("Used in the code but defined nowhere:", paste(K$new, collapse = ", "),
                         "\n(an unknown name = a new parameter; a typo of an existing name: answer No and fix it in the code)\n")
  if (length(K$nofx)) cat("stparm without a fixef (typical value):", paste(K$nofx, collapse = ", "), "\n")
  if (length(K$noeta)) cat("random effects used in a stparm but in no ranef:", paste(K$noeta, collapse = ", "), "\n")
  if (!ask_yn("Add them to the model (stparm + fixef, random effect if you want), so they get initial estimates?", TRUE)) return(invisible(FALSE))
  add <- character(0); etas <- character(0); om <- numeric(0)
  for (p in K$new) { d <- fm_newpar_default(p)
    v <- ask_number(sprintf("  Initial value of %s", p), d$value, min = if (is.finite(d$lower)) d$lower else -Inf, max = if (is.finite(d$upper)) d$upper else Inf)
    e <- ask_yn(sprintf("  Random effect (between-subject variability) on %s?", p), d$eta)
    pos <- is.finite(d$lower) && d$lower >= 0
    add <- c(add, if (e && pos) sprintf("\tstparm(%s = tv%s * exp(n%s))", p, p, p) else if (e) sprintf("\tstparm(%s = tv%s + n%s)", p, p, p) else sprintf("\tstparm(%s = tv%s)", p, p),
             sprintf("\tfixef(tv%s = c(%s, %s, %s))", p, if (is.finite(d$lower)) fm_fmt(d$lower) else "", fm_fmt(v), if (is.finite(d$upper)) fm_fmt(d$upper) else ""))
    if (e) { etas <- c(etas, paste0("n", p)); om <- c(om, 0.1) } }
  for (p in K$nofx) { d <- fm_newpar_default(p)
    v <- ask_number(sprintf("  Initial value of tv%s (typical %s)", p, p), d$value)
    add <- c(add, sprintf("\tfixef(tv%s = c(%s, %s, %s))", p, if (is.finite(d$lower)) fm_fmt(d$lower) else "", fm_fmt(v), if (is.finite(d$upper)) fm_fmt(d$upper) else "")) }
  for (n in K$noeta) { etas <- c(etas, n); om <- c(om, 0.1) }
  if (length(etas)) {                    # new random effects: into the existing ranef(...) (one ranef statement), else a new one
    dg <- sprintf("diag(%s) = c(%s)", paste(etas, collapse = ", "), paste(fm_fmt(om), collapse = ", "))
    rk <- grep("^\\s*ranef\\s*\\(.*\\)\\s*(#.*)?$", body)
    if (length(rk)) { r <- rk[length(rk)]; cm <- if (grepl("#", body[r])) sub("^[^#]*", "", body[r]) else ""
      code <- sub("\\s*(#.*)?$", "", body[r]); body[r] <- paste0(sub("\\)$", "", code), ", ", dg, ")", if (nzchar(cm)) paste0("   ", cm) else "")
      cat("Random effect(s) added to the ranef statement:", paste(etas, collapse = ", "), "\n")
    } else add <- c(add, sprintf("\tranef(%s)", dg)) }
  k <- max(which(trimws(body) == "}")); body <- append(body, c("\t# --- parameters added for the edited code (step 3) ---", add), after = k - 1L)
  writeLines(c(txt[seq_len(i1)], body, if (i2 <= length(txt)) txt[i2:length(txt)]), ef)
  cat("Added to", basename(ef), ":\n", paste0("   ", trimws(add), "\n"), sep = "")
  summ(body)
  invisible(TRUE)
}

# the drawing of a custom model: <file>.drawing (edited in the Model builder from tab 3), or the .mdl / .mmdl drawn there
fm_graph_file <- function(...) { for (f in c(...)) { if (!length(f) || is.na(f)) next; g <- sub("\\.[A-Za-z]+$", ".drawing", f); if (file.exists(g)) return(normalizePath(g, winslash = "/"))
    if (file.exists(f) && any(grepl("^\\s*# mg_(model|graph_before_edit) ", readLines(f, warn = FALSE)))) return(normalizePath(f, winslash = "/")) }
  "" }

# after a fit: edit its .mmdl (model code, mapping, estimation settings) and fit the edited code;
# the edited model REPLACES this one (it is compared, can be chosen, carries on into the covariate
# search and the FINAL folder). Proposed initial values = the estimates of this fit.
fm_offer_edit <- function(ctx, res, ncmt, estargs, host, elim, mname) {
  repeat {
    if (!ask_yn("Edit the code of this model (.mmdl) and fit it again?", FALSE)) return(res)
    src <- c(file.path(res$fit_dir, "fitted_model.mmdl"), res$mmdl); src <- src[file.exists(src)][1]
    txt <- readLines(src, warn = FALSE)
    i1 <- which(txt == "##MODEL")[1]; i2 <- grep("^##(ESTARGS|SIMARGS|TABLES)", txt); i2 <- i2[i2 > i1][1]
    if (is.na(i1)) { cat("  no ##MODEL block in", src, "\n"); return(res) }
    if (is.na(i2)) i2 <- length(txt) + 1L
    body <- fm_custom_lines(list(model = txt[(i1 + 1L):(i2 - 1L)]), res$est)             # initial values = estimates
    txt <- c(txt[seq_len(i1)], body, if (i2 <= length(txt)) txt[i2:length(txt)])
    base_nm <- sub("_edit[0-9]+$", "", mname); k <- 1L
    while (file.exists(file.path(ctx$mdir, sprintf("%s_edit%02d.mmdl", base_nm, k)))) k <- k + 1L
    ef <- file.path(ctx$mdir, sprintf("%s_edit%02d.mmdl", base_nm, k))
    writeLines(txt, ef)
    if (!fm_edit_file(ef, fm_lab(res), fm_graph_file(res$custom$file, ctx$M$custom$file))) next
    fm_complete_params(ef, body)                                  # new names in the code -> structural parameters (stparm, fixef, ranef)
    if (!is.null(getOption("pkwf.bridge_dir")) &&
        ask_yn("Play with the initial estimates of the edited code (sliders; curve drawn by the NLME engine)?", TRUE))
      fm_tune_custom(ef, res, ctx)
    new <- readLines(ef, warn = FALSE)
    j1 <- which(new == "##MODEL")[1]; j2 <- grep("^##", new); j2 <- j2[j2 > j1][1]; if (is.na(j2)) j2 <- length(new) + 1L
    if (is.na(j1)) { cat("  the edited file has no ##MODEL line - not fitted\n"); next }
    ml <- grep("^##MAP", new, value = TRUE); ea <- which(grepl("^##ESTARGS", new))
    custom <- list(model = new[(j1 + 1L):(j2 - 1L)],
                   map = if (length(ml)) strsplit(trimws(sub("^##MAP", "", ml[1])), "[[:space:]]+")[[1]] else NULL, file = ef)
    es <- if (length(ea) && ea[1] < length(new) && nzchar(trimws(new[ea[1] + 1L])) && !startsWith(new[ea[1] + 1L], "##")) new[ea[1] + 1L] else estargs
    ctx2 <- ctx; ctx2$M$custom <- custom
    e0 <- res$est; e0$th <- NULL; e0$om <- NULL                  # keep YOUR initial values for this fit
    lab <- paste0(fm_lab(res), if (is.null(res$custom)) ", edited code" else "")
    hr(paste("FIT OF THE EDITED CODE -", lab))
    nw <- fm_fit(ctx2, e0, ncmt, es, host, elim, mname = sprintf("%s_edit%02d", base_nm, k),
                 desc = paste0(lab, " (edited in step 3: ", basename(ef), ")"))
    if (is.null(nw)) { cat("The fit of the edited code failed - the model before the edit is kept.\n"); next }
    if (!is.null(res$lrt)) nw$lrt <- NULL
    cat(sprintf("\nEdited model: -2LL %.2f -> %.2f, AIC %.2f -> %.2f (before -> after the edit)\n", res$ofv, nw$ofv, res$aic, nw$aic))
    return(nw)
  }
}
#<<< QC piece S17
#>>> QC piece S23: lines 5150-5163 of step3_make_mmdl_from_mdl.R

# open a model file for editing: app = text box (question type "edit"); console = the RStudio editor
# graph = the file with the drawing of this model ("" = none): the app then edits it in the Model builder
fm_edit_file <- function(f, what = "", graph = "") {
  if (!is.null(getOption("pkwf.bridge_dir"))) {
    .S3$edit <- f; .S3$graph <- graph; on.exit({ .S3$edit <- NULL; .S3$graph <- NULL }, add = TRUE)
    .S3$qkey <- paste0("edit: ", basename(f))
    a <- .read_line(sprintf("Edit the code of %s, then fit it [ok]: ", what))
    return(!tolower(trimws(a)) %in% c("cancel", "no", "n"))
  }
  cat("\nThe code is in:", f, "\n   change it, SAVE it, then come back here.\n")
  if (rstudio_ok()) try(rstudioapi::navigateToFile(f), silent = TRUE) else try(utils::file.edit(f), silent = TRUE)
  ask_yn("Fit the edited file now?", TRUE)
}
#<<< QC piece S23
