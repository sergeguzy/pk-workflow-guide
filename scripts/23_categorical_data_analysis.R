###############################################################################################
#  QC STEP 23 - Ordered categorical data: exploratory analysis
#
#  Does:      Proportions and logits per category; starting values of the categorical
#             model. The end of the file is the app screen.
#  Input:     Dataset with a categorical response
#  Output:    Tables and plots on the screen, starting values
#  Check:     The proportions of one stratum recomputed by hand
#
#  Source:    06_shiny_app/cat_eda.R (copied word for word; do not edit here)
#
#  Functions: ce_num, ce_ilogit, ce_logit, ce_guess_cols, ce_subject_value, ce_time_bins,
#             ce_strata, %|na|%, ce_fit_cols, ce_fit_exposure, ce_labels, ce_long,
#             ce_start, ce_lagged_h, ce_start_latent, ce_sse, ce_delay, ce_pred_time,
#             ce_pred, ce_par_names, ce_par_table, ce_rhs, ce_multi_pml, CE_COL, ce_theme,
#             ce_plot_props, ce_plot_logit_time, ce_plot_logit_conc, ce_logit_data, ce_ui,
#             ce_server
###############################################################################################

#>>> QC whole file
# =============================================================================
# Ordered categorical (multi-level) data - exploratory analysis on the LOGIT scale
# (method of the course deck "Categorical responses with multi-level data", Part 2):
#   1) one binary column per cumulative level: level >= k  (k = 1 ... K; the top one is level = K)
#   2) proportions p = y / n in every stratum (panel column, e.g. DOSE, x time)
#   3) empirical logits ln(p / (1 - p))  ~ logit P(level >= k)  (undefined at p = 0 or 1)
#      or the corrected ln((y + 0.5) / (n - y + 0.5)) that keeps every stratum
#   4) the cumulative logit model on these logits (same right-hand sides as multi()):
#        logit P(level >= k) = a + ft + (shifts of the levels above k, each > 0)   ft = b * C / (C + ec50), b of any sign
#      fitted by weighted least squares (weight = 1 / var of the logit) -> starting values a, b, ec50, shifts
# Functions ce_*; no Shiny needed (ce_ui / ce_server at the end are the app tab).
# =============================================================================

ce_num <- function(v) suppressWarnings(as.numeric(as.character(v)))
ce_ilogit <- function(x) 1 / (1 + exp(-x))
ce_logit <- function(p) log(p / (1 - p))

# columns that look like ordered levels: few small whole numbers (2 to 12 values, >= 0)
ce_guess_cols <- function(d) {
  nm <- names(d); ok <- vapply(nm, function(n) { x <- ce_num(d[[n]]); x <- x[is.finite(x)]
    length(x) > 10 && all(x == round(x)) && min(x) >= 0 && length(unique(x)) %in% 2:12 }, TRUE)
  lev <- nm[ok]
  pref <- grepl("^(i?obs|cat|score|level|grade|resp|dv)", lev, ignore.case = TRUE)
  list(levels = c(lev[pref], lev[!pref]),
       id = nm[grepl("^(id|subj|subject|usubjid|ptno)$", nm, ignore.case = TRUE)][1],
       time = nm[grepl("^(time|tad|tim|t|hours?|days?|nomtime|ntime|tafd)$", nm, ignore.case = TRUE)][1],
       dose = nm[grepl("^(dose|dosing|dosegrp|dosegroup|arm|trt|group|cohort)$", nm, ignore.case = TRUE)][1],
       conc = nm[grepl("^(c|cobs|conc|cp|ipred|cpred|dv_?conc)$", nm, ignore.case = TRUE)][1])
}

# per-subject value of a stratification column: a value given only on some rows (e.g. AMT on the dose row) is carried
# to all rows of the subject (first non-missing, non-zero value); a column that changes within subjects stays as it is
ce_subject_value <- function(x, id) {
  xn <- ce_num(x); isn <- sum(is.finite(xn)) >= sum(!is.na(x) & nzchar(as.character(x))) * 0.99
  out <- x
  for (s in unique(id)) { w <- which(id == s); v <- x[w]
    good <- if (isn) is.finite(xn[w]) & xn[w] != 0 else !is.na(v) & nzchar(as.character(v))
    u <- unique(as.character(v[good]))
    if (length(u) == 1L) out[w] <- v[good][1] }
  out
}

# times -> strata: kept as they are when there are few nominal times, else pooled into at most nb bins
# (quantile bins; the label is the median time of the bin)
ce_time_bins <- function(t, nb = 25L) {
  u <- sort(unique(t[is.finite(t)])); if (length(u) <= nb) return(t)
  br <- unique(stats::quantile(t, seq(0, 1, length.out = nb + 1L), na.rm = TRUE, names = FALSE))
  g <- findInterval(t, br, rightmost.closed = TRUE, all.inside = TRUE)
  stats::ave(t, g, FUN = function(z) stats::median(z, na.rm = TRUE))
}

# the strata table: one row per (panel value, time bin) with n, counts y_k of level >= k, proportions, both logits,
# the variance of the corrected logit and the mean exposure; levels recoded 0 ... K when they are not (note returned)
# d: data; lev: level column; id, time; panel: stratification column (or NULL); conc: exposure column (or NULL)
# rows: optional rows of the level column (logical); crow: rows of the exposure (default: rows with a value)
# cval: optional exposure of EVERY row of d (e.g. IPRED of a PK fit interpolated at the times of d, ce_fit_exposure);
#       when given, the stratum exposure is its mean over the level rows of the stratum (exposure at the categorical times)
ce_strata <- function(d, lev, id, time, panel = NULL, conc = NULL, nb = 25L, rows = NULL, crow = NULL, cval = NULL) {
  y <- ce_num(d[[lev]]); tt <- ce_num(d[[time]]); ids <- d[[id]]
  pv <- if (!is.null(panel) && nzchar(panel)) ce_subject_value(d[[panel]], ids) else rep("all", nrow(d))
  r <- is.finite(y) & is.finite(tt); if (!is.null(rows)) r <- r & rows
  if ("MDV" %in% names(d)) r <- r & !(ce_num(d$MDV) %in% 1)
  if (!any(r)) stop("no level found in column ", lev, call. = FALSE)
  lv <- sort(unique(y[r])); note <- character(0)
  if (!identical(as.numeric(lv), as.numeric(seq_along(lv) - 1L))) {
    note <- sprintf("levels %s recoded 0 ... %d (multi() needs 0, 1, 2 ...)", paste(lv, collapse = ", "), length(lv) - 1L)
    y[r] <- match(y[r], lv) - 1L }
  K <- length(lv) - 1L; if (K < 1L) stop("only one level in column ", lev, call. = FALSE)
  tb <- ce_time_bins(tt, nb)
  key <- paste(pv, tb, sep = "\r")
  S <- unique(data.frame(panel = as.character(pv[r]), t = tb[r], key = key[r], stringsAsFactors = FALSE))
  pn <- ce_num(S$panel); S <- S[order(pn, S$panel, S$t), , drop = FALSE]                  # numeric panels in numeric order
  S$panel <- factor(S$panel, unique(S$panel))                                              # plots keep that order (0, 10, 30, 100)
  S$n <- as.integer(table(factor(key[r], S$key)))
  for (k in 0:K) S[[paste0("n", k)]] <- as.integer(table(factor(key[r & y == k], S$key)))   # count of each level
  for (k in 1:K) { yk <- as.integer(table(factor(key[r & y >= k], S$key)))
    S[[paste0("y", k)]] <- yk; p <- yk / S$n
    S[[paste0("p", k)]] <- p
    S[[paste0("raw", k)]] <- ifelse(p > 0 & p < 1, ce_logit(p), NA_real_)                   # empirical logit (NA at 0 / 1)
    S[[paste0("cor", k)]] <- log((yk + 0.5) / (S$n - yk + 0.5))                             # corrected, every stratum
    S[[paste0("var", k)]] <- 1 / (yk + 0.5) + 1 / (S$n - yk + 0.5) }                        # variance of the corrected logit
  S$C <- NA_real_
  if (!is.null(cval)) { cr <- r & is.finite(cval)
    if (any(cr)) { m <- tapply(cval[cr], key[cr], mean); S$C <- as.numeric(m[S$key]) }
  } else if (!is.null(conc) && nzchar(conc) && conc %in% names(d)) {
    cc <- ce_num(d[[conc]]); cr <- is.finite(cc) & is.finite(tt); if (!is.null(crow)) cr <- cr & crow
    if (any(cr)) { m <- tapply(cc[cr], key[cr], mean); S$C <- as.numeric(m[S$key])
      S$C[is.na(S$C) & S$t <= 0] <- 0 } }                                                    # before the first dose: C = 0
  # placebo: strata whose subjects never get a dose (AMT column) have exposure 0 (kept in the fit, they give the baseline)
  am <- names(d)[toupper(names(d)) == "AMT"][1]
  if (!is.na(am) && (any(is.finite(S$C)) || !is.null(cval))) { a <- ce_num(d[[am]]); a[!is.finite(a)] <- 0
    dosed <- ids %in% unique(ids[a > 0]); und <- tapply(!dosed[r], key[r], all)
    S$C[is.na(S$C) & as.logical(und[S$key])] <- 0 }
  attr(S, "K") <- K; attr(S, "levels") <- lv; attr(S, "note") <- note
  attr(S, "labels") <- ce_labels(K); S
}
`%|na|%` <- function(a, b) if (is.null(a) || is.na(a)) b else a
# columns of a PK fit table (RsNLME residuals.csv: ID, IVAR, IPRED, ObsName; or any table with ID, TIME and a prediction)
ce_fit_cols <- function(f) { nm <- names(f); g <- function(p) nm[grepl(p, nm, ignore.case = TRUE)][1]
  list(id = g("^(id|id1|subj|subject)$"), time = g("^(ivar|time|t)$"), pred = g("^ipred$") %|na|% g("^(c|conc|cp|cpred)$") %|na|% g("^pred$"),
       obs = if ("ObsName" %in% nm) "ObsName" else NA_character_) }
# exposure of every row of d from a PK fit: per subject, linear interpolation of the prediction in time
# (before the first fitted time: 0 at or before time 0, else the first value; after the last: the last value)
ce_fit_exposure <- function(d, id, time, f, fid, ftime, fpred, fobs = NULL, obsname = NULL) {
  if (!is.null(fobs) && !is.na(fobs) && !is.null(obsname) && nzchar(obsname)) f <- f[as.character(f[[fobs]]) == obsname, , drop = FALSE]
  ft <- ce_num(f[[ftime]]); fp <- ce_num(f[[fpred]]); fi <- as.character(f[[fid]]); ok <- is.finite(ft) & is.finite(fp)
  ft <- ft[ok]; fp <- fp[ok]; fi <- fi[ok]
  di <- as.character(d[[id]]); tt <- ce_num(d[[time]]); out <- rep(NA_real_, nrow(d))
  for (s in unique(di[di %in% fi])) { w <- which(di == s & is.finite(tt)); v <- which(fi == s)
    o <- order(ft[v]); x <- ft[v][o]; y <- fp[v][o]; u <- !duplicated(x); x <- x[u]; y <- y[u]
    out[w] <- if (length(x) == 1L) y else stats::approx(x, y, tt[w], rule = 2)$y
    out[w][tt[w] <= 0 & tt[w] < x[1]] <- 0 }
  out }
ce_labels <- function(K) stats::setNames(c(vapply(seq_len(K - 1L), function(k) sprintf("logit P(level ≥ %d)", k), ""),
                                           sprintf("logit P(level = %d)", K)), paste0("L", seq_len(K)))

# long table of the logits: one row per stratum x cumulative level
ce_long <- function(S, corrected = FALSE) { K <- attr(S, "K"); lab <- attr(S, "labels")
  do.call(rbind, lapply(seq_len(K), function(k) data.frame(panel = S$panel, t = S$t, C = S$C, n = S$n, k = k, lab = unname(lab[k]),
    p = S[[paste0("p", k)]], y = if (corrected) S[[paste0("cor", k)]] else S[[paste0("raw", k)]],
    raw = S[[paste0("raw", k)]], var = S[[paste0("var", k)]], stringsAsFactors = FALSE))) }

# starting values of the cumulative logit model from the empirical logits (weighted least squares, corrected logits):
#   L_k = a + sum_{j >= k, j < K} s_j + b * h(C)      h = C / (C + ec50) (emax) or C (linear)
# a = logit P(level = K) without drug; s_j = shift of level j (> 0, the deck's d, e ...); b = drug effect (< 0 = fewer high levels)
# without exposure: a and the shifts only, from the strata at the first time of each panel (before / at the dose)
ce_start <- function(S, form = c("emax", "linear")) {
  form <- match.arg(form); K <- attr(S, "K"); L <- ce_long(S, corrected = TRUE)
  L$w <- 1 / L$var
  X0 <- sapply(seq_len(K - 1L), function(j) as.numeric(L$k <= j))                 # shift j acts on the levels k <= j
  if (K == 1L) X0 <- matrix(0, nrow(L), 0)
  X0 <- matrix(X0, nrow(L)); colnames(X0) <- if (K > 1) paste0("s", seq_len(K - 1L)) else character(0)
  hasC <- any(is.finite(L$C) & L$C > 0)
  fitw <- function(h) { X <- cbind(a = 1, X0, if (!is.null(h)) cbind(mb = h)); ok <- stats::complete.cases(X) & is.finite(L$y)
    f <- stats::lm.wfit(X[ok, , drop = FALSE], L$y[ok], L$w[ok]); list(coef = f$coefficients, sse = sum(L$w[ok] * f$residuals^2), ok = ok) }
  res <- list(form = form, K = K, labels = attr(S, "labels"))
  if (!hasC) { t0 <- L$t <= stats::ave(L$t, L$panel, FUN = min)                     # baseline strata
    L2 <- L; L <- L[t0, , drop = FALSE]; X0 <- X0[t0, , drop = FALSE]
    f <- fitw(NULL); cf <- f$coef
    res$a <- unname(cf["a"]); res$s <- pmax(unname(cf[colnames(X0)]), 0.05); res$b <- NA; res$ec50 <- NA
    res$msg <- "no exposure column: a and the shifts from the first time of each stratum; b and ec50 need the concentration (PK)."
    return(res) }
  Ls <- L[is.finite(L$C), , drop = FALSE]; X0 <- X0[is.finite(L$C), , drop = FALSE]; L <- Ls
  if (form == "linear") { f <- fitw(L$C); cf <- f$coef; res$b <- unname(cf["mb"]); res$ec50 <- NA }
  else { cp <- L$C[L$C > 0]; grid <- exp(seq(log(min(cp) / 10), log(max(cp) * 10), length.out = 160))
    ss <- vapply(grid, function(e50) fitw(L$C / (L$C + e50))$sse, 0)
    e50 <- grid[which.min(ss)]; f <- fitw(L$C / (L$C + e50)); cf <- f$coef
    res$b <- unname(cf["mb"]); res$ec50 <- e50
    if (which.min(ss) >= length(grid) - 2L) res$msg <- "no saturation in the data: ec50 at the top of its range - consider the linear form b*C."
    if (which.min(ss) <= 2L) res$msg <- "the effect is already maximal at the lowest concentrations: ec50 poorly defined." }
  res$a <- unname(cf["a"]); res$s <- unname(cf[colnames(X0)])
  if (any(res$s <= 0, na.rm = TRUE)) { res$msg <- c(res$msg, "a shift came out <= 0 (levels too close / few data): set to 0.05, check the plot.")
    res$s <- pmax(res$s, 0.05) }
  res$sign <- if (isTRUE(res$b < 0)) "b < 0: the drug lowers the levels (fewer high levels as the exposure rises)" else if (isTRUE(res$b > 0)) "b > 0: the drug raises the levels" else NULL
  res
}

# LATENT variable (deck Part 4): dR/dt = kin*(1 - C/(C + ec50)) - kin*R, R(0) = 1, ft = DE*(1 - R)
# -> 1 - R = H follows h = C/(C + ec50) with first-order rate kin: H' = kin*(h - H)  (C = stratum mean, linear in time)
# grid over (ec50, kin); a, DE and the shifts by weighted least squares -> starting values + the weighted SSE (vs direct)
ce_lagged_h <- function(S, ec50, kin, nfine = 1500L) {
  out <- rep(NA_real_, nrow(S))
  for (pn in unique(S$panel)) { w <- which(S$panel == pn & is.finite(S$C)); if (length(w) < 2L) next
    tt <- S$t[w]; o <- order(tt); w <- w[o]; tt <- tt[o]; cc <- S$C[w]
    tg <- seq(min(tt), max(tt), length.out = nfine); dt <- tg[2] - tg[1]
    h <- stats::approx(tt, cc / (cc + ec50), tg, rule = 2)$y; h[!is.finite(h)] <- 0
    al <- exp(-kin * dt)
    H <- as.numeric(stats::filter((1 - al) * h, al, method = "recursive", init = 0))
    out[w] <- stats::approx(tg, H, tt, rule = 2)$y }
  out }
ce_start_latent <- function(S) {
  K <- attr(S, "K"); if (all(!is.finite(S$C))) return(NULL)
  L <- ce_long(S, corrected = TRUE); L$w <- 1 / L$var
  X0 <- matrix(sapply(seq_len(K - 1L), function(j) as.numeric(L$k <= j)), nrow(L))
  span <- diff(range(S$t)); cp <- S$C[is.finite(S$C) & S$C > 0]; if (!length(cp) || span <= 0) return(NULL)
  eg <- exp(seq(log(min(cp)), log(max(cp) * 5), length.out = 30)); kg <- exp(seq(log(0.2 / span), log(200 / span), length.out = 30))
  idx <- match(paste(L$panel, L$t), paste(S$panel, S$t))
  fitw <- function(H) { X <- cbind(1, X0, H[idx]); ok <- stats::complete.cases(X) & is.finite(L$y)
    f <- stats::lm.wfit(X[ok, , drop = FALSE], L$y[ok], L$w[ok]); list(cf = f$coefficients, sse = sum(L$w[ok] * f$residuals^2)) }
  best <- list(sse = Inf)
  for (e50 in eg) for (kin in kg) { f <- fitw(ce_lagged_h(S, e50, kin, 600L)); if (is.finite(f$sse) && f$sse < best$sse) best <- c(f, list(ec50 = e50, kin = kin)) }
  f <- fitw(ce_lagged_h(S, best$ec50, best$kin)); cf <- unname(f$cf)
  list(form = "latent", K = K, labels = attr(S, "labels"), a = cf[1], s = pmax(cf[1L + seq_len(K - 1L)], 0.05), DE = cf[K + 1L], b = cf[K + 1L],
       ec50 = best$ec50, kin = best$kin, sse = f$sse, kin_edge = best$kin >= max(kg) * 0.99 || best$kin <= min(kg) * 1.01)
}
# weighted SSE of a direct start (for the comparison with the latent model)
ce_sse <- function(S, st) { L <- ce_long(S, corrected = TRUE); L <- L[is.finite(L$C) & is.finite(L$y), ]
  ft <- if (st$form == "linear") st$b * L$C else st$b * L$C / (L$C + st$ec50)
  sh <- vapply(L$k, function(k) if (k < st$K) sum(st$s[k:(st$K - 1L)]) else 0, 0)
  sum((L$y - (st$a + sh + ft))^2 / L$var) }
# delay check: the latent model fits the logits better than the direct model (weighted SSE drop > 3.84 = chi-square 1 df, 5 %)
ce_delay <- function(S, dir, lat) { if (is.null(lat) || is.null(dir) || is.na(dir$b)) return(NULL)
  sd <- ce_sse(S, dir); dl <- sd - lat$sse
  list(sse_direct = sd, sse_latent = lat$sse, drop = dl, delay = dl > 3.84 && !lat$kin_edge,
       t_half = log(2) / lat$kin) }
# predicted logits over time for each stratum (overlay on the logits-vs-time plot)
ce_pred_time <- function(S, st) { K <- st$K; if (all(!is.finite(S$C))) return(NULL)
  ft <- if (identical(st$form, "latent")) st$DE * ce_lagged_h(S, st$ec50, st$kin) else if (st$form == "linear") st$b * S$C else st$b * S$C / (S$C + st$ec50)
  do.call(rbind, lapply(seq_len(K), function(k) data.frame(panel = S$panel, t = S$t, k = k, lab = unname(st$labels[k]),
    y = st$a + (if (k < K) sum(st$s[k:(K - 1L)]) else 0) + ft, stringsAsFactors = FALSE))) }

# the predicted logits of a start (for the overlay): C grid -> long table
ce_pred <- function(st, C) {
  h <- if (is.na(st$b)) 0 else if (st$form == "linear") C else C / (C + st$ec50)
  ft <- if (is.na(st$b)) 0 else st$b * h
  do.call(rbind, lapply(seq_len(st$K), function(k) data.frame(C = C, k = k, lab = unname(st$labels[k]),
    y = st$a + (if (k < st$K) sum(st$s[k:(st$K - 1L)]) else 0) + ft, stringsAsFactors = FALSE)))
}

# the parameter table in the deck's notation (a, b, ec50, d, e ...) and the PML of the continuous model and of multi()
ce_par_names <- function(K) { nm <- c("d", "e", "f", "g", "h", "j", "k", "l", "m", "n", "o")
  if (K - 1L > length(nm)) paste0("s", seq_len(K - 1L)) else nm[seq_len(K - 1L)] }
ce_par_table <- function(st) { K <- st$K; sn <- ce_par_names(K)
  # deck order: shift added for P(>= K-1) is d, then e for P(>= K-2) ... (s_j acts on levels <= j: s_{K-1} = d)
  sh <- rev(st$s)
  if (identical(st$form, "latent")) return(data.frame(
    Parameter = c("a", "DE", "ec50", "Kin", sn),
    Start = signif(c(st$a, st$DE, st$ec50, st$kin, sh), 4),
    Meaning = c(sprintf("baseline logit of P(level = %d) (no drug)", K), "drug effect at full inhibition of R: ft = DE*(1 - R)",
                "concentration giving half inhibition of the production of R", sprintf("turnover rate of R (kout = Kin; delay half-life %s)", signif(log(2) / st$kin, 3)),
                vapply(seq_len(K - 1L), function(i) sprintf("shift > 0 added for P(level ≥ %d)", K - i), "")), stringsAsFactors = FALSE))
  data.frame(
    Parameter = c("a", if (!is.na(st$b)) "b", if (!is.na(st$ec50)) "ec50", sn),
    Start = signif(c(st$a, if (!is.na(st$b)) st$b, if (!is.na(st$ec50)) st$ec50, sh), 4),
    Meaning = c(sprintf("baseline logit of P(level = %d) (no drug)", K),
                if (!is.na(st$b)) "drug effect: largest shift of the logits", if (!is.na(st$ec50)) "concentration giving half of b",
                vapply(seq_len(K - 1L), function(i) sprintf("shift > 0 added for P(level ≥ %d)", K - i), "")),
    stringsAsFactors = FALSE) }
ce_rhs <- function(K, form = "emax", cname = "C") { sn <- ce_par_names(K)
  ft <- if (form == "latent") "ft" else if (form == "linear") sprintf("b*%s", cname) else sprintf("b*%s/(%s + ec50)", cname, cname)
  vapply(seq_len(K), function(k) { add <- if (k < K) paste0(" + ", paste(sn[seq_len(K - k)], collapse = " + ")) else ""
    sprintf("a + %s%s", ft, add) }, "") }   # rhs[k] = logit P(level >= k)
ce_multi_pml <- function(K, lev = "iObs", form = "emax", cname = "C") { r <- ce_rhs(K, form, cname)
  m <- sprintf("multi(%s, ilogit, %s)", lev, paste(r, collapse = ", "))
  if (form != "latent") return(m)
  c(sprintf("deriv(R = Kin*(1 - %s/(%s + ec50)) - kout*R)   # latent variable, production inhibited by the drug", cname, cname),
    "sequence { R = Kin/kout }                    # = 1: ft = 0 before the dose", "kout = Kin", "ft = DE*(1 - R)", m) }

# ---- plots (ggplot2) ----------------------------------------------------------------------------
CE_COL <- function(K) { base <- c("#22884C", "#003366", "#C58B00", "#6A3D9A", "#B03A2E", "#1F77B4", "#8C564B", "#E377C2", "#17BECF", "#7F7F7F", "#BCBD22")
  stats::setNames(c(base[seq_len(K - 1L)], "#FA4616"), ce_labels(K)) }
ce_theme <- function() ggplot2::theme_bw(base_size = 13) + ggplot2::theme(legend.position = "top", legend.title = ggplot2::element_blank(),
  strip.text = ggplot2::element_text(face = "bold", size = 12), strip.background = ggplot2::element_rect(fill = "#e8eef5"))

# 1) observed proportion of each level (stacked), x = time, one panel per stratum
ce_plot_props <- function(S, xlab = "Time") { K <- attr(S, "K"); lv <- attr(S, "levels")
  ob <- do.call(rbind, lapply(0:K, function(k) data.frame(panel = S$panel, t = S$t, p = S[[paste0("n", k)]] / S$n, k = paste("Level", k))))
  ob$k <- factor(ob$k, rev(paste("Level", 0:K)))
  pal <- grDevices::colorRampPalette(c("#9DB4CF", "#003366", "#C58B00", "#FA4616"))(K + 1L)
  ggplot2::ggplot(ob, ggplot2::aes(t, p, fill = k)) + ggplot2::geom_area(position = "stack", colour = "white", linewidth = 0.3) +
    ggplot2::facet_wrap(~panel) + ggplot2::scale_fill_manual(values = stats::setNames(rev(pal), levels(ob$k))) +
    ggplot2::labs(x = xlab, y = "Observed proportion", caption = if (length(attr(S, "note"))) attr(S, "note")) + ce_theme()
}
# 2) empirical logits vs time (x = undefined logit, p = 0 or 1, drawn at the edge), with the mean exposure above
ce_plot_logit_time <- function(S, corrected = FALSE, xlab = "Time", show_n = TRUE, st = NULL) {
  K <- attr(S, "K"); L <- ce_long(S, corrected); L$lab <- factor(L$lab, ce_labels(K))
  lim <- max(abs(L$y[is.finite(L$y)]), 3) * 1.08; L$undef <- !is.finite(L$y)
  L$yp <- ifelse(L$undef, ifelse(L$p <= 0, -lim, lim), L$y)
  g <- ggplot2::ggplot(L, ggplot2::aes(t, yp, colour = lab)) +
    ggplot2::geom_line(data = L[!L$undef, ], ggplot2::aes(y = y, group = lab), linewidth = 0.9) +
    ggplot2::geom_point(data = L[!L$undef, ], ggplot2::aes(y = y), size = 1.8) +
    ggplot2::geom_point(data = L[L$undef, ], shape = 4, size = 3, stroke = 1.3) +
    ggplot2::facet_wrap(~panel) + ggplot2::scale_colour_manual(values = CE_COL(K)) +
    ggplot2::coord_cartesian(ylim = c(-lim, lim) * 1.03) +
    ggplot2::labs(x = xlab, y = if (corrected) "Empirical logit  ln((y+0.5)/(n-y+0.5))" else "Empirical logit  ln(p/(1-p))",
                  caption = paste0(if (!corrected) "x = proportion 0 or 1: no logit (tick 'corrected' to keep every stratum). " else "",
                                   sprintf("%d strata, n per stratum %s", nrow(S), paste(unique(range(S$n)), collapse = "-")),
                                   if (!is.null(st)) "  Dashed = model at the starting values.")) + ce_theme()
  if (!is.null(st) && !is.na(st$b)) { pr <- ce_pred_time(S, st)
    if (!is.null(pr)) { pr$lab <- factor(pr$lab, ce_labels(K)); pr <- pr[order(pr$panel, pr$k, pr$t), ]
      g <- g + ggplot2::geom_line(data = pr, ggplot2::aes(t, y, colour = lab, group = lab), linetype = "dashed", linewidth = 0.8, inherit.aes = FALSE) } }
  if (all(!is.finite(S$C))) return(g)
  gc <- ggplot2::ggplot(S[is.finite(S$C), ], ggplot2::aes(t, C)) + ggplot2::geom_line(colour = "grey45", linewidth = 0.9) +
    ggplot2::geom_point(colour = "grey45", size = 1.6) + ggplot2::facet_wrap(~panel, scales = "free_y") +
    ggplot2::labs(x = NULL, y = "Mean exposure") + ce_theme()
  if (requireNamespace("patchwork", quietly = TRUE)) return(patchwork::wrap_plots(gc, g, ncol = 1, heights = c(1, 2.2)))
  g
}
# 3) empirical logit vs mean exposure (the exposure-response on the logit scale): parallel curves = one drug effect
# (proportional odds); a loop in time order (arrows) = the logits lag behind C -> a latent (indirect response) variable
ce_plot_logit_conc <- function(S, st = NULL, corrected = TRUE, logx = TRUE, path = TRUE) {
  K <- attr(S, "K"); L <- ce_long(S, corrected); L <- L[is.finite(L$C) & is.finite(L$y), , drop = FALSE]
  if (!nrow(L)) return(NULL)
  L$lab <- factor(L$lab, ce_labels(K)); L <- L[order(L$panel, L$k, L$t), ]
  C0 <- max(min(L$C[L$C > 0]) / 2, max(L$C) / 1e4); L$Cx <- if (logx) pmax(L$C, C0) else L$C   # below Cmax/10000 = at the left edge
  g <- ggplot2::ggplot(L, ggplot2::aes(Cx, y, colour = lab))
  if (path) g <- g + ggplot2::geom_path(ggplot2::aes(group = interaction(panel, lab)), alpha = 0.45,
                                        arrow = grid::arrow(length = grid::unit(0.12, "cm"), type = "closed"))
  g <- g + ggplot2::geom_point(ggplot2::aes(shape = panel), size = 2.1)
  if (!is.null(st) && !is.na(st$b) && !identical(st$form, "latent")) { cg <- if (logx) exp(seq(log(C0), log(max(L$C)), length.out = 200)) else seq(0, max(L$C), length.out = 200)
    pr <- ce_pred(st, cg); pr$lab <- factor(pr$lab, ce_labels(K))
    g <- g + ggplot2::geom_line(data = pr, ggplot2::aes(C, y, colour = lab), linewidth = 1.1, linetype = "dashed", inherit.aes = FALSE) }
  if (logx) g <- g + ggplot2::scale_x_log10()
  g + ggplot2::scale_colour_manual(values = CE_COL(K)) +
    ggplot2::labs(x = paste0("Mean exposure of the stratum", if (logx) " (log scale; C below Cmax/10000, incl. 0, drawn at the left edge)" else ""),
                  y = "Empirical logit", shape = "Stratum",
                  caption = paste("Arrows follow time. Dashed = cumulative logit model at the starting values.",
                                  "Parallel curves = one drug effect shifted by the level gaps; a loop = delay (latent variable / indirect response).")) +
    ce_theme() + ggplot2::guides(shape = ggplot2::guide_legend(nrow = 1))
}

# the continuous-model dataset of the deck (slide 19): one row per stratum, id = stratum, logit columns, mean exposure
ce_logit_data <- function(S, corrected = FALSE) { K <- attr(S, "K")
  out <- data.frame(id = match(S$panel, unique(S$panel)), stratum = S$panel, time = S$t, n = S$n, Cmean = S$C)
  for (k in seq_len(K)) out[[sprintf("logitlevel%d", k)]] <- signif(if (corrected) S[[paste0("cor", k)]] else S[[paste0("raw", k)]], 6)
  out }

# ---- Shiny tab ----------------------------------------------------------------------------------
ce_ui <- function(id) { ns <- NS(id)
  bslib::layout_sidebar(
    sidebar = bslib::sidebar(width = 360, title = "Categorical data (multi-level)",
      div(class = "small text-muted", "Ordered levels (0, 1, 2 ...) seen on the LOGIT scale: proportions of level ≥ k by stratum ",
          "(panel column x time) -> empirical logits ~ logit P(level ≥ k) -> starting values of the cumulative logit model."),
      fileInput(ns("file"), "Dataset (csv)", accept = c(".csv", ".txt"), buttonLabel = "Load ..."),
      textInput(ns("path"), "or paste its path", "", placeholder = "e.g. C:/data/pain_scores.csv"),
      uiOutput(ns("cols")),
      numericInput(ns("nb"), "Time strata (at most; more nominal times are pooled)", 25, min = 3, max = 200, step = 1),
      checkboxInput(ns("cor"), "Corrected logits ln((y+0.5)/(n-y+0.5)): keep the strata with p = 0 or 1", FALSE),
      radioButtons(ns("form"), "Drug effect ft (starting values)", c("Automatic: direct, or latent when the logits lag behind C" = "auto",
                   "Direct Emax: b*C/(C + ec50)" = "emax", "Direct linear: b*C" = "linear", "Latent variable: ft = DE*(1 - R), R = indirect response" = "latent")),
      uiOutput(ns("dl_ui"))),
    bslib::navset_card_tab(
      bslib::nav_panel("Proportions", uiOutput(ns("msg1")), plotOutput(ns("p_prop"), height = "auto")),
      bslib::nav_panel("Logits vs time", checkboxInput(ns("ovl"), "Show the model at the starting values (dashed)", TRUE), plotOutput(ns("p_lt"), height = "auto")),
      bslib::nav_panel("Logits vs exposure", uiOutput(ns("msg3")), plotOutput(ns("p_lc"), height = "auto"),
                       checkboxInput(ns("logx"), "Log exposure axis", TRUE)),
      bslib::nav_panel("Starting values", uiOutput(ns("st_ui"))),
      bslib::nav_panel("Strata table", DT::DTOutput(ns("tab")))))
}
# to_mb: reactiveVal shared with the Model builder: the button sends the starting values there (parameters of the categorical response)
ce_server <- function(id, to_mb = NULL, final = NULL) moduleServer(id, function(input, output, session) { ns <- session$ns
  src <- reactiveVal(NULL)                                   # the last one chosen: uploaded file or pasted path
  observeEvent(input$file, src(input$file$datapath))
  fd_last <- NULL                                            # the final dataset of the project: proposed here (another file can still be loaded)
  if (!is.null(final)) observe({ p <- final()$path; s <- isolate(src()); if (length(p) && file.exists(p) && (is.null(s) || identical(s, fd_last))) { fd_last <<- p; src(p); updateTextInput(session, "path", value = p) } })
  observeEvent(input$path, { p <- trimws(gsub("\\\\", "/", gsub('"', "", input$path %||% ""))); if (nzchar(p) && file.exists(p)) src(p) })
  dat <- reactive({ if (!is.null(final)) final(); f <- src(); req(f)     # read again when the final dataset is confirmed after a change on the disk
    d <- utils::read.csv(f, check.names = FALSE, na.strings = c("", " ", ".", "NA"), stringsAsFactors = FALSE)
    names(d) <- trimws(names(d)); d[, nzchar(names(d)), drop = FALSE] })
  output$cols <- renderUI({ d <- dat(); g <- ce_guess_cols(d); nm <- names(d)
    tagList(selectInput(ns("lev"), "Level column (0, 1, 2 ...)", c(g$levels, setdiff(nm, g$levels)), g$levels[1]),
      div(class = "d-flex gap-2", div(style = "flex: 1;", selectInput(ns("id"), "ID", nm, g$id %||% nm[1])),
          div(style = "flex: 1;", selectInput(ns("time"), "Time", nm, g$time %||% nm[2]))),
      selectInput(ns("panel"), "Panel = stratum (e.g. dose group)", c("(none)" = "", nm), g$dose %||% ""),
      radioButtons(ns("csrc"), "Exposure (mean per stratum)", c("Observed column of this dataset" = "col", "Previous PK fit (IPRED)" = "fit"), "col", inline = TRUE),
      conditionalPanel(sprintf("input['%s'] == 'col'", ns("csrc")),
        selectInput(ns("conc"), "Exposure column (concentration, optional)", c("(none)" = "", nm), g$conc %||% "")),
      conditionalPanel(sprintf("input['%s'] == 'fit'", ns("csrc")),
        fileInput(ns("ffile"), "PK fit table (residuals.csv of the fit, or any table ID, TIME, IPRED)", accept = c(".csv", ".txt"), buttonLabel = "Load ..."),
        textInput(ns("fpath"), "or paste its path", "", placeholder = "e.g. C:/project/runs/pk_fit/residuals.csv"),
        uiOutput(ns("fcols"))),
      div(class = "d-flex gap-2", div(style = "flex: 1;", selectInput(ns("fcol"), "Level rows only where", c("(all rows)" = "", nm), "")),
          div(style = "flex: 1;", textInput(ns("fval"), "equals", "")))) })
  # exposure from a previous PK fit: IPRED interpolated at the times of the categorical observations
  fsrc <- reactiveVal(NULL)
  observeEvent(input$ffile, fsrc(input$ffile$datapath))
  observeEvent(input$fpath, { p <- trimws(gsub("\\\\", "/", gsub('"', "", input$fpath %||% ""))); if (nzchar(p) && file.exists(p)) fsrc(p) })
  fdat <- reactive({ f <- fsrc(); req(f); x <- utils::read.csv(f, check.names = FALSE, na.strings = c("", " ", ".", "NA"), stringsAsFactors = FALSE)
    names(x) <- trimws(names(x)); x })
  output$fcols <- renderUI({ f <- fdat(); g <- ce_fit_cols(f); nm <- names(f)
    tagList(div(class = "d-flex gap-2", div(style = "flex: 1;", selectInput(ns("f_id"), "ID", nm, g$id %||% nm[1])),
                div(style = "flex: 1;", selectInput(ns("f_t"), "Time", nm, g$time %||% nm[2])),
                div(style = "flex: 1;", selectInput(ns("f_p"), "Prediction", nm, g$pred %||% nm[3]))),
      if (!is.na(g$obs)) selectInput(ns("f_o"), "Observation (ObsName) of the PK", unique(as.character(f[[g$obs]])),
                                     { u <- unique(as.character(f[[g$obs]])); u[grepl("^c", u, ignore.case = TRUE)][1] %||% u[1] }),
      div(class = "small text-muted", "Per subject, the prediction is interpolated linearly at the times of the categorical observations, then averaged per stratum.")) })
  cfit <- reactive({ if (!identical(input$csrc, "fit")) return(NULL); d <- dat(); f <- tryCatch(fdat(), error = function(e) NULL)
    if (is.null(f) || is.null(input$f_id) || !all(c(input$f_id, input$f_t, input$f_p) %in% names(f))) return(NULL)
    ce_fit_exposure(d, input$id, input$time, f, input$f_id, input$f_t, input$f_p, if ("ObsName" %in% names(f)) "ObsName", input$f_o) })
  S <- reactive({ d <- dat(); req(input$lev, input$id, input$time)
    rows <- if (nzchar(input$fcol %||% "")) as.character(d[[input$fcol]]) == trimws(input$fval %||% "") else NULL
    tryCatch(ce_strata(d, input$lev, input$id, input$time, input$panel, if (identical(input$csrc, "fit")) NULL else input$conc,
                       nb = input$nb %||% 25L, rows = rows, cval = cfit()),
             error = function(e) structure(list(msg = conditionMessage(e)), class = "cefail")) })
  # direct (Emax and linear) and latent starts; the delay check decides in "automatic"
  fits <- reactive({ s <- S(); req(!inherits(s, "cefail"))
    dir <- tryCatch(ce_start(s, "emax"), error = function(e) NULL); lin <- tryCatch(ce_start(s, "linear"), error = function(e) NULL)
    lat <- if (any(is.finite(s$C))) withProgress(message = "Latent variable model on the logits ...", tryCatch(ce_start_latent(s), error = function(e) NULL)) else NULL
    list(emax = dir, linear = lin, latent = lat, delay = tryCatch(ce_delay(s, dir, lat), error = function(e) NULL)) })
  st <- reactive({ f <- fits(); fm <- input$form %||% "auto"
    if (fm == "auto") fm <- if (isTRUE(f$delay$delay)) "latent" else "emax"
    f[[fm]] %||% f$emax })
  hh <- function(s) 160 + 260 * ceiling(length(unique(s$panel)) / 3)
  output$msg1 <- renderUI({ s <- S(); if (inherits(s, "cefail")) div(class = "alert alert-warning", s$msg) else
    div(class = "small text-muted", sprintf("%d levels (0 ... %d), %d strata (panel x time), %d observations.", attr(s, "K") + 1L, attr(s, "K"), nrow(s), sum(s$n)),
        if (length(attr(s, "note"))) tags$b(" ", attr(s, "note"))) })
  output$p_prop <- renderPlot({ s <- S(); req(!inherits(s, "cefail")); ce_plot_props(s, input$time) }, height = function() { s <- S(); if (inherits(s, "cefail")) 100 else hh(s) })
  output$p_lt <- renderPlot({ s <- S(); req(!inherits(s, "cefail")); ce_plot_logit_time(s, isTRUE(input$cor), input$time, st = if (isTRUE(input$ovl)) st()) },
                            height = function() { s <- S(); if (inherits(s, "cefail")) 100 else hh(s) * (if (any(is.finite(s$C))) 1.5 else 1) })
  output$msg3 <- renderUI({ s <- S(); req(!inherits(s, "cefail")); if (all(!is.finite(s$C)))
    div(class = "alert alert-info small", "Choose an exposure column (observed concentration, or IPRED / C of a PK fit) to see the logits against exposure.") })
  output$p_lc <- renderPlot({ s <- S(); req(!inherits(s, "cefail")); p <- ce_plot_logit_conc(s, st(), corrected = TRUE, logx = isTRUE(input$logx)); req(p); p }, height = 560)
  output$st_ui <- renderUI({ x <- st(); req(x); s <- S(); K <- x$K; dl <- fits()$delay
    tagList(div(class = "small text-muted mb-2", "Weighted least squares on the corrected empirical logits (weight = 1 / variance of each logit, every stratum kept): ",
                "the same right-hand sides as the categorical model, so these values start multi()."),
      if (!is.null(dl)) div(class = paste("alert small py-1 px-2", if (dl$delay) "alert-warning" else "alert-success"),
        if (dl$delay) HTML(sprintf("<b>The logits lag behind the concentration</b>: the latent variable model (indirect response, deck Part 4) fits the logits better than the direct model (weighted SSE %s vs %s, drop %s > 3.84). Delay half-life about %s (time units of the data).",
                                   signif(dl$sse_latent, 4), signif(dl$sse_direct, 4), signif(dl$drop, 3), signif(dl$t_half, 3)))
        else HTML(sprintf("<b>No clear delay</b>: the direct model is enough (weighted SSE direct %s, latent %s).", signif(dl$sse_direct, 4), signif(dl$sse_latent, 4)))),
      div(class = "small fw-bold", switch(x$form, latent = "Latent variable model", linear = "Direct linear model", "Direct Emax model")),
      tableOutput(ns("st_tab")),
      if (!is.null(to_mb)) div(class = "mb-2", actionButton(ns("to_mb"), "Use these starting values in the Model builder", class = "btn-primary btn-sm", icon = icon("share")),
        div(class = "small text-muted", "Sets a, b (DE), ec50, Kin and the shifts of the categorical response of the Model builder (add it first in Responses > Categorical).")),
      if (length(x$msg)) div(class = "alert alert-warning small", HTML(paste(x$msg, collapse = "<br>"))),
      if (!is.null(x$sign)) div(class = "alert alert-info small", x$sign),
      div(class = "small fw-bold mt-2", "Cumulative logits (the deck's model)"),
      tags$pre(paste(sprintf("%s = %s", ce_labels(K), ce_rhs(K, x$form)), collapse = "\n")),
      div(class = "small fw-bold", "PML of the categorical observation"),
      tags$pre(paste(ce_multi_pml(K, input$lev, x$form), collapse = "\n"))) })
  output$st_tab <- renderTable(ce_par_table(st()), digits = 4)
  if (!is.null(to_mb)) observeEvent(input$to_mb, { x <- st(); req(x); tb <- ce_par_table(x)
    to_mb(list(vals = stats::setNames(tb$Start, tb$Parameter), lev = input$lev, form = x$form, K = x$K, when = Sys.time()))
    showNotification("Starting values sent: open 4 Model builder (Parameters tab shows them).", type = "message", duration = 6) })
  output$tab <- DT::renderDT({ s <- S(); req(!inherits(s, "cefail")); K <- attr(s, "K")
    v <- c("panel", "t", "n", paste0("n", 0:K), paste0("p", 1:K), paste0("raw", 1:K), paste0("cor", 1:K), "C")
    x <- s[, v]; for (k in grep("^(p|raw|cor)", v, value = TRUE)) x[[k]] <- signif(x[[k]], 4); x$C <- signif(x$C, 4)
    DT::datatable(x, rownames = FALSE, options = list(pageLength = 25, scrollX = TRUE)) })
  # the logit dataset is made as soon as the strata exist; the button shows only then (no dataset -> nothing to download)
  output$dl_ui <- renderUI({ s <- tryCatch(S(), error = function(e) NULL)
    if (is.null(s) || inherits(s, "cefail")) return(div(class = "small text-muted", "The logit dataset of the continuous model is made automatically once a dataset is loaded and stratified."))
    tagList(downloadButton(ns("dl"), "Download the logit dataset (continuous model)", class = "btn-sm btn-outline-primary"),
            div(class = "small text-muted mt-1", sprintf("%d strata (panel x time)%s, one row each: logits, n, mean exposure.", nrow(s),
                                                      if (all(!is.finite(s$C))) ", no exposure yet" else ""))) })
  output$dl <- downloadHandler(filename = function() "empirical_logits.csv",
    content = function(file) { s <- S(); req(!inherits(s, "cefail")); utils::write.csv(ce_logit_data(s, isTRUE(input$cor)), file, row.names = FALSE, na = ".") })
})
#<<< QC whole file
