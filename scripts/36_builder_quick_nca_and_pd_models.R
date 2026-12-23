###############################################################################################
#  QC STEP 36 - Model builder: quick NCA, PD models, average PK
#
#  Does:      Starting values from a quick NCA; direct and indirect response models; the PK
#             used by the automatic response routes.
#  Input:     Dataset and mapping
#  Output:    Starting values, PML code of the PD model
#  Check:     CL and V against script 04; the indirect response equations
#
#  Source:    06_shiny_app/model_graph.R (copied word for word; do not edit here)
#
#  Functions: mb_quick_nca, mb_quick_nca_ivpo, mg_strip_of, mg_strip_txt, mg_strip_say,
#             mb_add_pd, mg_auto_pk_start, mg_auto_seq_on
###############################################################################################

#>>> QC piece G07: lines 2388-2662 of model_graph.R

# ---- QUICK NCA of the data (moved here from model_builder.R: used by the builder AND by the automatic routes run in tab 3,
# which load this file only) - the average PK of every route (IV, oral, IV + oral, infusions)
# d: dataset (RsNLME format: dose column with the amounts on dose rows, response column), route "oral" / "iv"
# returns list(ok, tv = c(tvCl, tvV, tvKa), tab (per stratum), how (text), notes)
# othc = the dose column of the OTHER route (IV + oral crossover): each profile ends at the next dose of the other route
mb_quick_nca <- function(d, idc, tc, dosec, obsc, addlc = NA, iic = NA, strat = character(0), route = "oral", othc = NA, inf = FALSE) {
  num <- function(x) suppressWarnings(as.numeric(as.character(x)))
  id <- as.character(d[[idc]]); tt <- num(d[[tc]]); am <- num(d[[dosec]]); y <- num(d[[obsc]])
  oa <- if (!is.na(othc) && othc %in% names(d)) num(d[[othc]]) else rep(NA_real_, nrow(d))
  oth <- split(tt[is.finite(oa) & oa > 0], id[is.finite(oa) & oa > 0])          # dose times of the other route, per subject
  cut_at <- function(s, t0, t1) { o <- oth[[s]]; o <- o[o > t0]; if (length(o)) min(t1, o) else t1 }
  ad <- if (!is.na(addlc) && addlc %in% names(d)) num(d[[addlc]]) else rep(0, nrow(d)); ii <- if (!is.na(iic) && iic %in% names(d)) num(d[[iic]]) else rep(0, nrow(d))
  ad[!is.finite(ad)] <- 0; ii[!is.finite(ii)] <- 0
  dr <- which(is.finite(am) & am > 0 & is.finite(tt))
  if (!length(dr)) return(list(ok = FALSE, notes = "no dose amount found in the dose column"))
  # dose events per subject (ADDL / II expanded)
  ev <- do.call(rbind, lapply(dr, function(i) { k <- if (ad[i] > 0 && ii[i] > 0) 0:ad[i] else 0
    data.frame(id = id[i], t = tt[i] + k * ii[i], amt = am[i], ii = ii[i], stringsAsFactors = FALSE) }))
  ev <- ev[order(ev$id, ev$t), ]
  sub <- unique(ev$id)
  # stratum of each subject
  lab <- if (length(strat)) { s1 <- d[!duplicated(id), c(idc, strat), drop = FALSE]
    stats::setNames(apply(s1[, strat, drop = FALSE], 1, function(r) paste(paste0(strat, "=", trimws(r)), collapse = ", ")), as.character(s1[[idc]])) } else
    stats::setNames(rep("all subjects", length(sub)), sub)       # no strata: the data as they are, statistics across all subjects
  how <- if (length(strat)) paste("by", paste(strat, collapse = " and ")) else "all subjects together (no strata)"
  ob <- data.frame(id = id, t = tt, y = y, stringsAsFactors = FALSE)[is.finite(y) & is.finite(tt) & y > 0 & !(seq_len(nrow(d)) %in% dr) & !(is.finite(oa) & oa > 0), ]
  # time after the first / last dose, the profile window of each
  prof <- function(which) do.call(rbind, lapply(sub, function(s) { e <- ev[ev$id == s, ]; o <- ob[ob$id == s, ]; if (!nrow(o)) return(NULL)
    if (which == "first") { t0 <- e$t[1]; t1 <- if (nrow(e) > 1) e$t[2] else Inf } else { if (nrow(e) < 2) return(NULL); t0 <- e$t[nrow(e)]; t1 <- Inf }
    t1 <- cut_at(s, t0, t1)
    w <- o$t >= t0 & o$t < t1; if (!any(w)) return(NULL)
    data.frame(id = s, st = lab[[s]], tad = o$t[w] - t0, y = o$y[w], amt = if (which == "first") e$amt[1] else e$amt[nrow(e)],
               tau = if (nrow(e) > 1) diff(e$t)[1] else NA_real_, stringsAsFactors = FALSE) }))
  P1 <- prof("first"); PL <- prof("last")
  # DESCRIPTIVE STATISTICS of a stratum: concentrations dose-normalised to the median dose of the stratum (doses may differ),
  # then the mean per time point. NOMINAL times (the same times after the dose in most subjects): one point per time.
  # Otherwise (actual / scattered times) AUTOMATIC BINNING: as many bins as the typical number of samples per profile,
  # cut at the quantiles of the time after dose; each bin = mean concentration at the median time of the bin.
  times_of <- function(P) { tr <- signif(P$tad, 3); ns <- length(unique(P$id))
    shared <- tapply(P$id, tr, function(v) length(unique(v))); common <- names(shared)[shared >= max(2, 0.5 * ns)]
    nominal <- ns >= 2 && mean(as.character(tr) %in% common) >= 0.8
    if (nominal) return(list(bin = tr, how = sprintf("nominal times (%d)", length(unique(tr[as.character(tr) %in% common])))))
    nb <- max(4L, min(20L, round(stats::median(table(P$id)))))
    br <- unique(stats::quantile(P$tad, seq(0, 1, length.out = nb + 1L), names = FALSE))
    if (length(br) < 3) return(list(bin = tr, how = "times as they are"))
    list(bin = cut(P$tad, br, include.lowest = TRUE, labels = FALSE), how = sprintf("binned: %d bins (times differ between subjects)", length(br) - 1L)) }
  meanp <- function(P) { if (is.null(P) || !nrow(P)) return(NULL); dref <- stats::median(P$amt, na.rm = TRUE)
    if (is.finite(dref) && dref > 0) P$y <- P$y * dref / P$amt
    B <- times_of(P); P$bin <- B$bin
    a <- stats::aggregate(cbind(tad, y) ~ bin, data = P, FUN = mean); a$tad <- stats::aggregate(tad ~ bin, data = P, FUN = stats::median)$tad
    a$n <- stats::aggregate(y ~ bin, data = P, FUN = length)$y
    a <- a[order(a$tad), ]; a <- a[a$y > 0, c("tad", "y", "n")]; attr(a, "how") <- B$how; a }
  auc <- function(t, c) { if (length(t) < 2) return(NA_real_); s <- 0
    for (i in 2:length(t)) { dt <- t[i] - t[i - 1]; s <- s + if (c[i] < c[i - 1] && c[i] > 0) dt * (c[i - 1] - c[i]) / log(c[i - 1] / c[i]) else dt * (c[i] + c[i - 1]) / 2 }; s }
  lz <- function(t, c) { im <- which.max(c); best <- NULL; n <- length(t)
    for (k in 3:min(6, n - im)) { if (k < 3 || n - k + 1 <= im) next; j <- (n - k + 1):n; f <- stats::lm(log(c[j]) ~ t[j]); b <- -stats::coef(f)[[2]]
      r2 <- summary(f)$adj.r.squared; if (is.finite(b) && b > 0 && (is.null(best) || r2 > best$r2 - 1e-4)) best <- list(k = b, r2 = r2, n = k) }
    best }
  rows <- SP <- SR <- PR <- list()
  for (s in unique(lab)) {
    a1 <- meanp(P1[P1$st == s, , drop = FALSE]); aL <- meanp(PL[PL$st == s, , drop = FALSE])
    dose <- stats::median((if (!is.null(P1)) P1$amt[P1$st == s] else numeric(0)), na.rm = TRUE); tau <- if (!is.null(PL)) stats::median(PL$tau[PL$st == s], na.rm = TRUE) else NA
    if (is.null(a1) || nrow(a1) < 3) next
    tmax <- a1$tad[which.max(a1$y)]; cmax <- max(a1$y)
    # FIRST DOSE first (single or multiple dosing): terminal slope and AUCinf of the first-dose profile; the last dosing
    # interval (steady state) only when the first profile has no terminal phase or AUCinf is mostly extrapolated (> 30 %)
    L <- lz(a1$tad, a1$y); if (is.null(L) && !is.null(aL) && nrow(aL) >= 4) L <- lz(aL$tad, aL$y); k <- if (!is.null(L)) L$k else NA_real_
    t0 <- if (route == "oral") c(0, a1$tad) else a1$tad; c0 <- if (route == "oral") c(0, a1$y) else a1$y
    a1last <- auc(t0, c0); aucinf <- if (is.finite(k)) a1last + utils::tail(a1$y, 1) / k else NA_real_
    ext <- if (is.finite(aucinf) && aucinf > 0) 1 - a1last / aucinf else NA_real_
    auct <- NA_real_
    if (!(is.finite(ext) && ext <= 0.3) && !is.null(aL) && is.finite(tau) && tau > 0) { w <- aL$tad <= tau + 1e-8; if (sum(w) >= 4) { ct <- aL$y[w]; tw <- aL$tad[w]
      cpre <- if (tw[1] > 0) utils::tail(ct, 1) else numeric(0); auct <- auc(c(if (length(cpre)) 0, tw), c(cpre, ct)) } }
    cl <- if (is.finite(auct) && auct > 0) dose / auct else if (is.finite(aucinf) && aucinf > 0) dose / aucinf else NA_real_
    v <- if (is.finite(cl) && is.finite(k)) cl / k else NA_real_
    ka <- NA_real_; tlag <- 0
    if (route == "oral" && is.finite(k) && tmax > 0) {
      # a visible delay (concentrations below 5 % of Cmax at the first samples): lag = half the time of the first
      # concentration above 5 % of Cmax; Ka from the time from the lag to Tmax
      up <- a1$tad[a1$y > 0.05 * cmax & a1$tad > 0]; if (length(up) && min(up) > 0 && min(up) < tmax && any(a1$tad < min(up))) tlag <- 0.5 * min(up)
      # no visible delay: the lag models still need a starting value, and the only honest one the data
      # offers is the first time anything was measured - small, real, and never past the first sample
      if (tlag <= 0) { ft <- a1$tad[a1$tad > 0]; if (length(ft)) tlag <- min(ft, na.rm = TRUE) }
      f <- function(x) log(x / k) / (x - k) - (tmax - tlag)
      ka <- tryCatch(stats::uniroot(f, c(k * 1.001, 200))$root, error = function(e) NA_real_) }
    # CURVE STRIPPING of the same mean profile: V2, Cl2, V3, Cl3 (Ka and lag of this stratum; infusion: its end = the peak)
    sp <- if (route == "oral" && !is.finite(ka)) structure(stats::setNames(rep(NA_real_, 6), c("V2", "Cl2", "V2.3", "Cl2.3", "V3", "Cl3")), why = "V2, Cl2, V3, Cl3: no Ka", fits = list(NULL, NULL)) else
      mg_s3("fm_strip_all")(a1$tad - if (route == "oral") tlag else 0, a1$y, dose, if (route == "oral") ka else NA, if (route != "oral" && inf) tmax else 0)
    SP[[s]] <- as.numeric(sp); SR[[s]] <- mg_s3("fm_strip_row")(s, route, dose, ka, if (route == "oral") tlag else 0, if (route != "oral" && inf) tmax else 0, sp)
    PR[[s]] <- data.frame(Stratum = s, Dose = dose, Time = a1$tad, Mean = a1$y, N = a1$n, stringsAsFactors = FALSE)
    rows[[s]] <- data.frame(Stratum = s, Subjects = length(unique(P1$id[P1$st == s])), Dose = signif(dose, 4), Times = attr(a1, "how"), Cmax = signif(cmax, 3), Tmax = signif(tmax, 3),
                            lambda_z = signif(k, 3), `AUC basis` = if (is.finite(auct)) "last interval (steady state)" else sprintf("first dose, AUCinf (%.0f %% extrapolated)", 100 * ext),
                            CL = signif(cl, 3), V = signif(v, 3), Ka = signif(ka, 3), Tlag = signif(tlag, 2),
                            V2 = signif(sp[["V2"]], 3), Cl2 = signif(sp[["Cl2"]], 3), V3 = signif(sp[["V3"]], 3), Cl3 = signif(sp[["Cl3"]], 3), check.names = FALSE, stringsAsFactors = FALSE)
  }
  if (!length(rows)) return(list(ok = FALSE, how = how, notes = "fewer than 3 time points per profile: no NCA possible"))
  tab <- do.call(rbind, rows); rownames(tab) <- NULL
  md <- function(x) { x <- x[is.finite(x) & x > 0]; if (length(x)) signif(stats::median(x), 3) else NA_real_ }
  tv <- c(tvCl = md(tab$CL), tvV = md(tab$V), tvKa = if (route == "oral") md(tab$Ka) else NA_real_,
          tvTlag = if (route == "oral" && any(tab$Tlag > 0)) signif(stats::median(tab$Tlag), 2) else NA_real_)
  notes <- character(0)
  if (is.finite(tv[["tvTlag"]])) notes <- c(notes, sprintf("the lag-time models start from Tlag = %s h (half the time of the first concentration above 5 %% of Cmax where a delay is visible, else the first sampling time); Ka computed from Tmax - Tlag", tv[["tvTlag"]]))
  if (route == "oral" && !is.finite(tv[["tvKa"]])) { tv[["tvKa"]] <- 1; notes <- c(notes, "Ka could not be found from Tmax and lambda_z: Ka = 1 proposed") }
  list(ok = is.finite(tv[["tvCl"]]) && is.finite(tv[["tvV"]]), tv = tv, tab = tab, how = how, notes = notes,
       strip = stats::setNames(apply(do.call(rbind, SP), 2, function(x) { x <- x[is.finite(x)]; if (length(x)) signif(stats::median(x), 4) else NA_real_ }), c("V2", "Cl2", "V2.3", "Cl2.3", "V3", "Cl3")),
       strip_tab = do.call(rbind, c(SR, make.row.names = FALSE)), strip_prof = do.call(rbind, c(PR, make.row.names = FALSE)))
}

# IV + oral in the same study: the IV doses are the REFERENCE (CL, V from the IV profiles); the oral profiles give
# Ka, the lag and CL/F -> absolute bioavailability F = CL(IV) / (CL/F)(oral), dose-normalised by the NCA (CL = dose / AUC)
# (V2, Cl2, V3, Cl3: curve stripping of the IV profiles)
mb_quick_nca_ivpo <- function(d, idc, tc, ivc, poc, obsc, addlc = NA, iic = NA, strat = character(0), inf = FALSE) {
  iv <- mb_quick_nca(d, idc, tc, ivc, obsc, addlc, iic, strat, "iv", othc = poc, inf = inf)
  po <- mb_quick_nca(d, idc, tc, poc, obsc, addlc, iic, strat, "oral", othc = ivc)
  if (!isTRUE(iv$ok)) return(list(ok = FALSE, notes = c("IV profiles (the reference):", iv$notes)))
  notes <- c(iv$notes, po$notes); F <- NA_real_; ka <- NA_real_; tl <- NA_real_
  if (isTRUE(po$ok) || (!is.null(po$tv) && is.finite(po$tv[["tvCl"]]))) {
    F <- iv$tv[["tvCl"]] / po$tv[["tvCl"]]; ka <- po$tv[["tvKa"]]; tl <- po$tv[["tvTlag"]] }
  if (!is.finite(F)) { F <- 0.5; notes <- c(notes, "no usable oral profile: F = 0.5 proposed") }
  else if (F >= 0.98 || F <= 0.02) { notes <- c(notes, sprintf("F from the NCA = %.2f, outside (0.02, 0.98): set to %.2f", F, min(0.95, max(0.05, F)))); F <- min(0.95, max(0.05, F)) }
  if (!is.finite(ka)) ka <- 1
  tab <- rbind(cbind(Route = "IV (reference)", iv$tab), if (!is.null(po$tab)) cbind(Route = "oral", po$tab))
  list(ok = TRUE, tv = c(tvCl = iv$tv[["tvCl"]], tvV = iv$tv[["tvV"]], tvKa = ka, tvTlag = tl, F = signif(F, 3)), tab = tab,
       strip = iv$strip, strip_tab = iv$strip_tab, strip_prof = iv$strip_prof,
       how = iv$how, notes = c(notes, sprintf("F = CL(IV) / CL/F(oral) = %s / %s = %.2f", iv$tv[["tvCl"]], if (!is.null(po$tv)) po$tv[["tvCl"]] else "?", F))) }

# the quick NCA + curve stripping for the dose points of a drawn model m, whatever its route (mp = names of the dataset columns);
# NULL when a column is missing. The builder and the automatic routes take $strip (V2, Cl2, V3, Cl3) from it
mg_strip_of <- function(m, d, mp, obs, strata = character(0)) {
  col <- function(k) if (length(k) && !is.na(k) && k %in% names(mp) && isTRUE(mp[[k]] %in% names(d))) mp[[k]] else NA_character_
  if (!nrow(m$doses) || is.na(col("id")) || is.na(col("time")) || is.na(col(obs))) return(NULL)
  dcm <- m$doses$cmt; cen <- m$cmts$name[m$cmts$kind == "volume"]; ivc <- intersect(dcm, cen)[1]; poc <- setdiff(dcm, cen)[1]
  inf <- !is.na(ivc) && isTRUE(m$doses$inf[match(ivc, dcm)]); st <- intersect(strata, names(d)); a <- col(ivc); b <- col(poc)
  if (!is.na(a) && !is.na(b)) mb_quick_nca_ivpo(d, col("id"), col("time"), a, b, col(obs), col("ADDL"), col("II"), st, inf = inf)
  else if (!is.na(a)) mb_quick_nca(d, col("id"), col("time"), a, col(obs), col("ADDL"), col("II"), st, "iv", inf = inf)
  else if (!is.na(b)) mb_quick_nca(d, col("id"), col("time"), b, col(obs), col("ADDL"), col("II"), st, "oral") else NULL }
mg_strip_txt <- function(s) { if (is.null(s)) return("curve stripping not possible: V2 = V, Cl2 = Cl (V3, Cl3 = averages)")
  f <- function(k) if (is.finite(s[[paste0("V", k)]])) sprintf("V%d = %s, Cl%d = %s", k, s[[paste0("V", k)]], k, s[[paste0("Cl", k)]]) else
    sprintf("V%d, Cl%d: not possible (negative or too few points), %s", k, k, if (k == 2) "V2 = V, Cl2 = Cl" else "averages of the compartments before")
  paste("curve stripping:", f(2), "|", f(3)) }
mg_strip_say <- function(q) { cat("Starting values of the peripheral compartments -", mg_strip_txt(q$strip), "\n"); if (!is.null(q$strip_tab)) print(q$strip_tab, row.names = FALSE) }

# ---- PD MODELS (moved here from model_builder.R: the builder AND the automatic PK/PD route of tab 3 use them)
# ---- PD models (traditional), built from the usual pieces so that PML, diagram, sliders and fits need nothing special:
# DIRECT effect = an expression E (Expressions tab) + a response EObs = E
#   lin    E = E0 + Slope * C              loglin  E = E0 + Slope * log(1 + C)   (log(1 + C): C = 0 allowed)
#   emax   E = E0 + Emax * C / (EC50 + C)  or, inhibition, E = E0 * (1 - Imax * C / (IC50 + C))
#   sig    the same with the Hill coefficient Gam: C^Gam / (EC50^Gam + C^Gam)
# INDIRECT response (Jusko) = an amount compartment R with a production input and a loss, response RObs = R
#   1 inhibition of Kin   dR/dt = Kin * (1 - Imax*C/(IC50 + C)) - Kout * R
#   2 inhibition of Kout  dR/dt = Kin - Kout * (1 - Imax*C/(IC50 + C)) * R
#   3 stimulation of Kin  dR/dt = Kin * (1 + Emax*C/(EC50 + C)) - Kout * R
#   4 stimulation of Kout dR/dt = Kin - Kout * (1 + Emax*C/(EC50 + C)) * R
#   start "ss" (default) = at steady state: parameters R0 (baseline) and Kout, Kin = R0 * Kout, R(0) = R0
#   start "base" = baseline NOT at steady state: Kin, Kout and R0 all estimated, R(0) = R0 (R moves from R0 to Kin / Kout)
MB_PD_DIRECT <- c("Linear: E = E0 + Slope x C" = "lin", "Log-linear: E = E0 + Slope x log(1 + C)" = "loglin",
                  "Emax: E = E0 + Emax x C / (EC50 + C)" = "emax", "Sigmoid Emax (Hill coefficient Gam)" = "sig")
MB_PD_INDIRECT <- c("1 - inhibition of production (Kin)" = "1", "2 - inhibition of loss (Kout)" = "2",
                    "3 - stimulation of production (Kin)" = "3", "4 - stimulation of loss (Kout)" = "4")
mb_add_pd <- function(m, kind = "direct", model = "emax", drv = "C", inhib = FALSE, sigmoid = FALSE, start = "ss", sfx = "", c50 = 1, ecomp = FALSE) {
  if (nzchar(sfx) && !grepl("^[A-Za-z0-9_]+$", sfx)) return("The name suffix: letters, digits or _ only.")
  if (!drv %in% c(m$cmts$conc[nzchar(m$cmts$conc)], m$defs$name, m$cmts$name)) return(paste("Unknown driving concentration:", drv))
  c50 <- suppressWarnings(as.numeric(c50)); if (!length(c50) || !is.finite(c50) || c50 <= 0) c50 <- 1
  N <- function(x) paste0(x, sfx); C <- drv
  ecomp <- isTRUE(ecomp)                                                       # any PD model through an effect compartment: dCe/dt = ke0 x (C - Ce)
  if (ecomp) { ce <- N("Ce"); dup <- intersect(c(ce, N("ke0")), c(m$cmts$name, m$cmts$conc, m$defs$name, mg_params(m)$name))
    if (length(dup)) return(sprintf("%s already used in the model: give a name suffix.", paste(dup, collapse = ", ")))
    m <- mg_add_cmt(m, ce, kind = "amount"); m <- mg_add_flow(m, "", ce, "expr", expr = sprintf("%s * (%s - %s)", N("ke0"), drv, ce))
    m <- mg_set_par(m, N("ke0"), value = 0.3, lower = 0, eta = TRUE, omega = 0.1); C <- ce }
  if (kind == "dyn") return(mg_add_pdyn(m, model, C, sfx))                     # growth / tolerance / feedback (model_graph.R)
  ind <- kind == "indirect"
  if (ind) { inhib <- model %in% c("1", "2") } else if (model == "sig") sigmoid <- TRUE
  if (!ind && model %in% c("lin", "loglin")) { inhib <- FALSE; sigmoid <- FALSE }
  mx <- N(if (inhib) "Imax" else "Emax"); c5 <- N(if (inhib) "IC50" else "EC50"); g <- N("Gam")
  term <- if (sigmoid) sprintf("%s * %s^%s / (%s^%s + %s^%s)", mx, C, g, c5, g, C, g) else sprintf("%s * %s / (%s + %s)", mx, C, c5, C)
  if (!ind) {
    E <- N("E"); ob <- paste0(E, "Obs")
    ex <- switch(model, lin = sprintf("%s + %s * %s", N("E0"), N("Slope"), C), loglin = sprintf("%s + %s * log(1 + %s)", N("E0"), N("Slope"), C),
                 if (inhib) sprintf("%s * (1 - %s)", N("E0"), term) else sprintf("%s + %s", N("E0"), term))
    new <- c(E, ob); pars <- setdiff(mg_ids(ex), c(C, MG_RESERVED))
  } else {
    R <- N("R"); ob <- paste0(R, "Obs"); kin <- N("Kin"); kout <- N("Kout"); r0 <- N("R0")
    pin <- switch(model, "1" = sprintf("%s * (1 - %s)", kin, term), "3" = sprintf("%s * (1 + %s)", kin, term), kin)
    pout <- switch(model, "2" = sprintf("%s * (1 - %s) * %s", kout, term, R), "4" = sprintf("%s * (1 + %s) * %s", kout, term, R), sprintf("%s * %s", kout, R))
    new <- c(R, ob, if (start == "ss") kin); pars <- setdiff(mg_ids(c(pin, pout, r0)), c(C, R, if (start == "ss") kin, MG_RESERVED))
  }
  # inhibition: Imax = ilogit(logitImax) -> between 0 and 1 for every subject, even with a random effect on logitImax
  lim <- N("logitImax"); if (inhib && mx %in% pars) { pars <- c(setdiff(pars, mx), lim); new <- c(new, mx) }
  taken <- c(m$cmts$name, m$cmts$conc[nzchar(m$cmts$conc)], m$obs$name, m$defs$name, mg_params(m)$name)
  dup <- intersect(c(new, pars), taken)
  if (length(dup)) return(sprintf("%s already used in the model: give a name suffix (e.g. 2 -> %s).", paste(dup, collapse = ", "), paste0(dup[1], "2")))
  if (inhib && lim %in% pars) m <- mg_add_def(m, mx, sprintf("ilogit(%s)", lim))
  if (!ind) { m <- mg_add_def(m, E, ex); m <- mg_add_obs(m, ob, E, err = "add", sd = 0.1) }
  else {
    m <- mg_add_cmt(m, R, kind = "amount", init = r0)
    if (start == "ss") m <- mg_add_def(m, kin, sprintf("%s * %s", r0, kout))            # steady state at the start: Kin = R0 x Kout
    m <- mg_add_flow(m, "", R, "expr", expr = pin)
    m <- mg_add_flow(m, R, "elim", "expr", expr = pout)
    m <- mg_add_obs(m, ob, R, err = "add", sd = 0.1)
    m <- mg_set_par(m, kout, value = 0.1, lower = 0, eta = TRUE, omega = 0.1)
    m <- mg_set_par(m, r0, value = 1, lower = 0, eta = TRUE, omega = 0.1)
    if (start != "ss") m <- mg_set_par(m, kin, value = 0.1, lower = 0, eta = FALSE)
  }
  if (!ind) m <- mg_set_par(m, N("E0"), value = 1, eta = TRUE, omega = 0.1)
  if (!ind && model %in% c("lin", "loglin")) m <- mg_set_par(m, N("Slope"), value = 0.1, lower = -Inf, eta = FALSE)      # a slope can be negative
  if (ind || model %in% c("emax", "sig")) {
    m <- if (inhib) mg_set_par(m, lim, value = 0, eta = FALSE, omega = 0.1)     # logit 0 = Imax 0.5 (no bounds needed: ilogit keeps 0 - 1)
         else mg_set_par(m, mx, value = 1, lower = 0, eta = FALSE)
    m <- mg_set_par(m, c5, value = c50, lower = 0, eta = TRUE, omega = 0.1)
    if (sigmoid) m <- mg_set_par(m, g, value = 1, lower = 0.1, upper = 10, eta = FALSE) }
  m
}

# ---- THE AVERAGE PK of the automatic response routes (categorical, count, Markov, time to event): when the model has a PK
# part with mapped observations, its starting values come from the QUICK NCA of the data for the route of its dose points
# (IV, oral, IV + oral; infusions as their route), the same algorithm as the PK route: per stratum, the profiles of the first
# dose averaged (dose-normalised), CL = dose / AUC, V = CL / lambda_z, Ka from Tmax, Tlag, F = CL(IV) / CL/F(oral). Then each
# route fits the typical curve of every stratum to the PK data (fm_fast_sim()$pk_fit, "the average PK") and FIXES it while the
# PD part is automated. Returns the model (values set, or unchanged when the NCA is not possible) and prints the NCA table.
mg_auto_pk_start <- function(m, sdat, mp, pk_o, strata = character(0)) {
  if (!length(pk_o) || !nrow(m$doses)) return(m)
  dcm <- m$doses$cmt; cen <- m$cmts$name[m$cmts$kind == "volume"]
  ivc <- intersect(dcm, cen)[1]; poc <- setdiff(dcm, cen)[1]
  col <- function(k) if (!is.na(k) && k %in% names(mp) && isTRUE(mp[[k]] %in% names(sdat))) mp[[k]] else NA_character_
  route <- if (!is.na(col(ivc)) && !is.na(col(poc))) "ivoral" else if (!is.na(col(poc))) "oral" else if (!is.na(col(ivc))) "iv" else ""
  if (!nzchar(route)) { cat("Average PK: the dose column is not mapped - the PK values of the model are kept.\n"); return(m) }
  oc <- mp[[pk_o[1]]]; ad <- col("ADDL"); ii <- col("II"); st <- intersect(strata, names(sdat))
  r <- tryCatch(if (route == "ivoral") mb_quick_nca_ivpo(sdat, mp[["id"]], mp[["time"]], col(ivc), col(poc), oc, ad, ii, st)
                else mb_quick_nca(sdat, mp[["id"]], mp[["time"]], col(if (route == "iv") ivc else poc), oc, ad, ii, st, route),
                error = function(e) list(ok = FALSE, notes = conditionMessage(e)))
  lab <- c(iv = "IV", oral = "oral", ivoral = "IV + oral (IV = reference)")[[route]]
  if (!isTRUE(r$ok)) {
    why <- if (!is.null(r$tab) && "lambda_z" %in% names(r$tab) && all(!is.finite(r$tab$lambda_z))) "no terminal slope (lambda_z): fewer than 3 samples after Tmax in the profiles (sparse sampling)" else paste(r$notes, collapse = "; ")
    cat(sprintf("Average PK (%s): quick NCA not possible (%s) - the PK values of the model are kept and the PK pre-fit below refines them.\n", lab, why)); return(m) }
  cat(sprintf("Average PK, step 1 - quick NCA (%s dosing, profiles %s), the same algorithm as the automatic PK route:\n", lab, r$how))
  print(r$tab, row.names = FALSE); if (length(r$notes)) cat("  ", paste(r$notes, collapse = "; "), "\n")
  tv <- r$tv[intersect(names(r$tv), c("tvCl", "tvV", "tvKa"))]; tv <- tv[is.finite(tv) & tv > 0]
  m <- mg_carry(m, list(th = tv, strip = r$strip))
  if (is.finite(r$tv[["tvTlag"]] %||% NA) && r$tv[["tvTlag"]] > 0 && "Tlag" %in% mg_params(m)$name) m <- mg_set_par(m, "Tlag", value = r$tv[["tvTlag"]])
  f <- r$tv["F"]; if (length(f) && is.finite(f) && f > 0 && f < 1 && "logitF" %in% mg_params(m)$name) m <- mg_set_par(m, "logitF", value = signif(log(f / (1 - f)), 4))
  cat(sprintf("  starting values of the PK: %s%s. Step 2: the typical curve of each stratum fitted to the PK data (the average PK), then FIXED for the response.\n",
              paste(sprintf("%s = %s", sub("^tv", "", names(tv)), tv), collapse = ", "), if (length(f) && is.finite(f)) sprintf(", F = %s", f) else ""))
  m }

# ---- SEQUENTIAL AUTOMATIC ROUTES (A$seq): stage 1 = the PK alone in NLME (from the average PK values of the model m); its
# post hoc values then fix the PK per subject in EVERY later fit of the route (fm2_fit reads options(pkwf.seq_ipp)): the
# response stage estimates only the response parameters, the PK observations are not used again.
# Call mg_auto_seq_on(A, m, pk_o, mstr, data_file, rd) before the first response fit; it returns the options to restore.
mg_auto_seq_on <- function(A, m, pk_o, mstr, data_file, rd) {
  if (!isTRUE(A$seq) || !is.null(getOption("pkwf.seq_ipp")) || isTRUE(getOption("pkwf.seq_tried"))) return(NULL)
  options(pkwf.seq_tried = TRUE)                          # tried once per route (a failed PK stage is not retried at every fit)
  if (!length(pk_o)) { cat("Sequential fit asked, but there is no PK observation to fit first: the response is fitted alone (= the only stage).\n"); return(NULL) }
  l <- mg_pml(m); l[1] <- sub("^\\s*[A-Za-z_][A-Za-z0-9_]*\\s*\\(", "test(", l[1])
  hr(sprintf("SEQUENTIAL FIT - STAGE 1: the PK (%s) alone in NLME", paste(pk_o, collapse = ", ")))
  cat("Stage 2 (the response) then fixes the PK of each subject at its post hoc values; the PK observations are not used again.\n")
  G <- fm_seq_stage(l, pk_o, note = "SEQUENTIAL automatic route - STAGE 1: the PK alone")
  mk <- fm_seq_map(fm_map_parse(mstr), l, G)
  ea <- sub("method=[^ ]+", paste0("method=", if (G$has_eta) "FOCE-ELS" else "Naive-Pooled"), A$estargs)
  r <- tryCatch(fm2_fit(list(mdir = rd), "auto_stage1_PK", G$lines, paste0(names(mk), "=", mk), "Automatic route, sequential stage 1: the PK alone",
                        data_file, ea, A$host, list(), list()), error = function(e) { cat("   PK stage error:", conditionMessage(e), "\n"); NULL })
  if (is.null(r)) { cat("THE PK STAGE FAILED: the route goes on with the SIMULTANEOUS fit (PK and response together).\n"); return(NULL) }
  ph <- tryCatch(utils::read.csv(file.path(r$fit_dir, "posthoc.csv"), check.names = FALSE), error = function(e) NULL)
  pars <- intersect(G$stparms, names(ph))
  if (is.null(ph) || !length(pars)) { cat("The PK stage has no post hoc values: the route goes on with the SIMULTANEOUS fit.\n"); return(NULL) }
  cat(sprintf("PK stage: -2LL %s, RetCode %s -> fit %s\n", round(r$ofv, 3), r$ret, basename(r$fit_dir)))
  th <- tryCatch(utils::read.csv(file.path(r$fit_dir, "theta.csv"), check.names = FALSE), error = function(e) NULL)
  if (!is.null(th)) print(th[, intersect(c("Parameter", "Estimate", "Stderr"), names(th)), drop = FALSE], row.names = FALSE)
  try(fm_show_gof(list(fit_dir = r$fit_dir), "sequential stage 1 - the PK alone"), silent = TRUE)
  cat(sprintf("Fixed per subject in the response fits (post hoc of the PK stage): %s\n", paste(pars, collapse = ", ")))
  try(writeLines(c(sprintf("SEQUENTIAL automatic route: stage 1 = the PK alone (%s), fit %s", paste(pk_o, collapse = ", "), r$fit_dir),
                   sprintf("The response fits (fitmodel_auto_*) fix %s per subject at these post hoc values (columns of *_ipp.csv).", paste(pars, collapse = ", "))),
                 file.path(rd, "README_SEQUENTIAL.txt")), silent = TRUE)
  options(pkwf.seq_ipp = list(ph = ph, pars = pars, pk_obs = pk_o, idcol = A$idcol, tcol = A$tcol, fit = r$fit_dir))
}
#<<< QC piece G07
