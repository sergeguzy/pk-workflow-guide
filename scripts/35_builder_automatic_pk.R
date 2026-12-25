###############################################################################################
#  QC STEP 35 - Model builder: automatic PK route
#
#  Does:      Structural models in order, tests of random effects against covariates,
#             covariate search, final run, report.
#  Input:     Dataset, mapping, the choices of the Automatic tab
#  Output:    Fit folders, final model, report
#  Check:     The decision at each stage: -2LL, degrees of freedom, p-value
#
#  Source:    06_shiny_app/model_graph.R (copied word for word; do not edit here)
#
#  Functions: mg_carry, mg_est_of, mg_spec_start, mg_spec_back, mg_start_rows,
#             mg_auto_covs, mg_auto_screen, mg_auto_gof_strata, mg_auto_ladder,
#             mg_abs_variant, mg_abs_init, mg_auto_dose_strat, mg_auto_run, mg_auto_report
###############################################################################################

#>>> QC piece G06: lines 1929-2620 of model_graph.R
mg_carry <- function(m, est) {
  th <- est$th; if (is.null(th)) th <- numeric(0); pv <- mg_params(m); cfx <- mg_cov_model(m, pv)$fx$name; known <- character(0)
  for (n in names(th)) { b <- sub("^tv", "", n); v <- unname(th[[n]]); if (!is.finite(v)) next
    if (n %in% cfx) m <- mg_set_par(m, n, value = v)
    else if (startsWith(n, "tv") && b %in% pv$name) { m <- mg_set_par(m, b, value = v); known <- c(known, b) }
    else if (length(o <- which(mg_msd(m$obs$name) == b))) m$obs$psd[o] <- v
    else if (length(o <- which(mg_pow_name(m$obs$name) == b))) m <- mg_set_oopt(m, m$obs$name[o], pow = signif(v, 6))   # estimated power exponent
    else if (length(o <- which(mg_eps(m$obs$name) == n))) { if (m$obs$err[o] %in% c("prop", "log", "pow")) m$obs$psd[o] <- v else m$obs$sd[o] <- v } }
  new <- which(!pv$name %in% known & ((pv$role == "volume" & grepl("^V[0-9]+$", pv$name)) | (pv$role == "dist" & grepl("^(Cl|Q)[0-9]*$", pv$name))))
  kk <- suppressWarnings(as.integer(sub("^\\D+", "", pv$name[new]))); kk[!is.finite(kk)] <- 2L
  kn0 <- known
  for (j in order(kk)) { i <- new[j]; k <- kk[j]
    if (!is.null(sv <- mg_strip_val(est$strip, pv, new, i, k, kn0))) { m <- mg_set_par(m, pv$name[i], value = sv); known <- c(known, pv$name[i]); next }
    src <- if (pv$role[i] == "volume") "V" else "Cl"; if (!src %in% known) next
    cur <- mg_params(m); m <- mg_set_par(m, pv$name[i], value = signif(cur$value[match(src, cur$name)], 4)); known <- c(known, pv$name[i]) }
  om <- est$om; for (e in names(om)) { p <- sub("^n", "", e); if (p %in% pv$name && is.finite(om[[e]]) && om[[e]] > 0) m <- mg_set_par(m, p, omega = om[[e]]) }
  m
}
# initial values of a drawn model, written like the estimates of a fit (for mg_carry)
mg_est_of <- function(m) { pv <- mg_params(m)
  list(th = stats::setNames(pv$value, paste0("tv", pv$name)), om = stats::setNames(pv$omega[pv$eta], paste0("n", pv$name[pv$eta]))) }

# starting values of a model made of its components (spec = its components, from = the components of the model it starts from, NULL = a
# ladder model or the first model): its absorption parameters carry the number of the route (Ka1, TlagR1, KtrR1 ...), so the values
# of the same route under the usual names (Ka, Tlag, logitF) are taken, and the owner's rules apply per route: N transit
# compartments Ktr = N x Ka, transit statement Ktr = 2 x Ka (Ntr 1; after a fitted chain its Ktr and Ntr = N - 1, at least 0.5),
# Weibull Ktr = Ka (Ntr 0), distributed delay MDT = 1 / Ka; the parts of a split: Ka, Ka / 4, Ka / 16.
# Returns est with these values added + rule = where each one comes from
mg_spec_start <- function(m, est, spec, from = NULL) {
  th <- est$th; if (is.null(th)) th <- numeric(0); om <- est$om; pn <- mg_params(m)$name; rule <- character(0)
  g <- function(n) { v <- suppressWarnings(unname(th[paste0("tv", n)])); if (length(v) && is.finite(v)) v else NA_real_ }
  put <- function(n, v, why, force = FALSE) if (n %in% pn && length(v) && is.finite(v) && (force || !is.finite(g(n)))) { th[paste0("tv", n)] <<- signif(v, 4); rule[n] <<- why }
  omg <- function(n, o) if (n %in% pn && !paste0("n", n) %in% names(om) && paste0("n", o) %in% names(om)) om[paste0("n", n)] <<- om[[paste0("n", o)]]
  R <- spec$routes; evs <- which(vapply(R, function(r) identical(r$type, "ev"), TRUE)); one <- length(evs) == 1L
  for (i in evs) { r <- R[[i]]; ev <- match(i, evs); k <- r$split; K <- paste0("Ka", ev); pre <- paste0("R", i); fr <- if (is.null(from)) NULL else from$routes[[i]]
    ka <- g(K); src <- K; if (!is.finite(ka) && one) { ka <- g("Ka"); src <- "Ka" }
    if (!is.finite(ka) && identical(fr$delay, "weibull")) { src <- paste0("Ktr", pre); ka <- g(src) }
    if (one) { put(paste0(pre, "logitF"), g("logitF"), "value of logitF"); omg(K, "Ka") }
    for (p in seq_len(k)) { sf <- paste0(pre, if (k > 1L) paste0("p", p) else ""); div <- 4^(p - 1L)
      put(paste0("Tlag", sf), if (is.finite(g(paste0("Tlag", pre)))) g(paste0("Tlag", pre)) else if (one) g("Tlag") else NA_real_, "lag time of the route")
      if (!is.finite(ka) || ka <= 0) next
      kp <- ka / div; by <- if (div > 1) paste0(src, " / ", div) else src
      put(if (p == 1L) K else paste0(K, "S", p), kp, paste("=", by))
      if (identical(r$delay, "none") || (identical(fr$delay, r$delay) && identical(fr$split, k))) next           # the same delay: its fitted values stay
      Kt <- paste0("Ktr", sf); Nt <- paste0("Ntr", sf)
      if (grepl("^tr[123]$", r$delay)) { n <- as.integer(sub("tr", "", r$delay)); put(Kt, n * kp, paste(n, "x", by), TRUE) }
      else if (r$delay == "transit") { nc <- if (identical(fr$split, k) && grepl("^tr[123]$", fr$delay %||% "")) as.integer(sub("tr", "", fr$delay)) else NA_integer_
        if (!is.na(nc) && is.finite(g(Kt))) { put(Kt, g(Kt), "fitted Ktr of the chain", TRUE); put(Nt, max(nc - 1, 0.5), "N - 1 of that chain (at least 0.5)", TRUE) }
        else { put(Kt, 2 * kp, paste("(Ntr + 1) x", by), TRUE); put(Nt, 1, "1", TRUE) } }
      else if (r$delay == "weibull") { put(Kt, kp, paste("=", by), TRUE); put(Nt, 0, "0 (first-order release)", TRUE) }
      else { put(paste0("MDT", sf), 1 / kp, paste("1 /", by), TRUE); put(Nt, 1, "1", TRUE) } } }
  est$th <- th; est$om <- om; est$rule <- rule; est }
# the way back: a ladder model that starts from a model made of its components takes its Ka1, lag time and F under the usual names
mg_spec_back <- function(est, spec) { th <- est$th; R <- spec$routes; ev <- which(vapply(R, function(r) identical(r$type, "ev"), TRUE)); if (length(ev) != 1L) return(est)
  for (z in list(c("Ka", "Ka1"), c("Tlag", paste0("TlagR", ev)), c("logitF", paste0("R", ev, "logitF")))) { a <- paste0("tv", z); if (!a[1] %in% names(th) && a[2] %in% names(th)) th[a[1]] <- th[[a[2]]]
    if (!paste0("n", z[1]) %in% names(est$om) && paste0("n", z[2]) %in% names(est$om)) est$om[paste0("n", z[1])] <- est$om[[paste0("n", z[2])]] }
  est$th <- th; est }

# the starting values of one model of the automatic route and the rule each one comes from (initial_estimates.csv, for QC)
mg_start_rows <- function(m, est, lab, from, abs, ntr, last_ktr, same_ab) { pv <- mg_params(m); th <- est$th; has <- paste0("tv", pv$name) %in% names(th)
  per <- grepl("^(V|Cl|Q)[0-9]+$", pv$name) & !has; w <- which(has); has[w] <- abs(pv$value[w] - th[paste0("tv", pv$name[w])]) <= 1e-6 * abs(pv$value[w]) + 1e-12; s <- unlist(est$strip)
  rule <- ifelse(has, paste("value of", from), ifelse(per, ifelse(pv$value %in% s, "curve stripping", paste("backup rule: =", ifelse(pv$role == "volume", "V", "Cl"))), "default"))
  if (abs %in% c("tr1", "tr2", "tr3", "transit") && !same_ab) { lk <- is.finite(last_ktr) && last_ktr > 0
    rule[pv$name == "Ktr"] <- switch(abs, tr1 = "1 x Ka", tr2 = "2 x Ka", tr3 = "3 x Ka", if (lk) sprintf("fitted Ktr of the chain with %d transit compartment(s)", ntr) else "(Ntr + 1) x Ka")
    rule[pv$name == "Ntr"] <- if (lk) "N - 1 of that chain (at least 0.5)" else "1" }
  mg_df(Model = lab, Parameter = pv$name, Start = pv$value, Rule = rule) }

# subject covariates of a dataset (one value per subject, numeric, valid PML name): proposed type
# continuous (> 6 values) / categorical (2-6 values), centre = median, reference level = the most frequent
mg_auto_covs <- function(d, idcol, excl = character(0)) {
  st <- if (exists("EDA_STRUCT")) EDA_STRUCT else c("ID", "TIME", "MDV", "EVID", "CMT", "AMT", "RATE", "DUR", "ADDL", "II", "SS", "DV", "DVID", "BLQ", "LLOQ")
  tl <- if (exists("EDA_TIMELIKE")) EDA_TIMELIKE else "^(N?TA?D|N?TIME|DAY|DATE|VISIT)$"
  cand <- setdiff(names(d), c(idcol, excl))
  cand <- cand[!toupper(cand) %in% st & !grepl(tl, toupper(cand)) & make.names(cand) == cand & !cand %in% MG_RESERVED &
               !grepl("_NM$|^RATE|^DUR|^AMT|^PH_|^MDV|^EVID|^CMT|^DVID|ORIG|OBS$|^A[0-9a]+$", toupper(cand))]
  id <- as.character(d[[idcol]])
  out <- lapply(cand, function(cc) { v <- suppressWarnings(as.numeric(as.character(d[[cc]]))); ok <- is.finite(v)
    if (!any(ok) || mean(ok) < 0.5) return(NULL)
    if (any(tapply(v[ok], id[ok], function(z) length(unique(z))) > 1)) return(NULL)        # changes within a subject: not a subject covariate
    per <- tapply(v[ok], id[ok], function(z) z[1]); if (length(per) < length(unique(id))) return(NULL)   # every subject needs a value
    u <- sort(unique(per)); if (length(u) < 2) return(NULL)
    tb <- table(per)
    mg_df(name = cc, type = if (length(u) > 6) "cont" else "cat", center = format(signif(stats::median(per), 4), scientific = FALSE, trim = TRUE),
          levels = if (length(u) <= 12) paste(u, collapse = ",") else "", ref = names(tb)[which.max(tb)],
          summary = if (length(u) > 6) sprintf("median %s (%s - %s)", signif(stats::median(per), 3), signif(min(per), 3), signif(max(per), 3))
                    else paste(sprintf("%s: n=%d", names(tb), as.integer(tb)), collapse = ", ")) })
  out <- do.call(rbind, out)
  if (is.null(out)) return(mg_df(name = character(0), type = character(0), center = character(0), levels = character(0), ref = character(0), summary = character(0), design = logical(0)))
  # design variables (dose, arm, study, period ...): offered, but not ticked by default
  out$design <- grepl("DOSE|ROUTE|ADM|FORM|STUD|GRP|GROUP|ARM|TRT|COHORT|PERIOD|SEQ|VISIT|DAY|OCC", toupper(out$name)); out
}

# ETA versus covariates, with a test: continuous = linear regression (slope = 0), categorical = one-way ANOVA
mg_auto_screen <- function(fit_dir, d, idcol, covs, alpha = 0.01) {
  f <- file.path(fit_dir, "Eta.csv"); if (!file.exists(f)) return(NULL)
  et <- utils::read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
  if ("Scenario" %in% names(et)) et <- et[et$Scenario == et$Scenario[1], , drop = FALSE]
  idc <- intersect(c("ID", idcol, "ID1", "ID5"), names(et))[1]; if (is.na(idc)) return(NULL)
  en <- setdiff(names(et), c("Scenario", "ID", "ID1", "ID2", "ID3", "ID4", "ID5", idcol)); en <- en[!grepl("_shrinkage$|IOV[0-9]*$", en)]
  id <- as.character(d[[idcol]]); ids <- as.character(et[[idc]])
  rows <- list()
  for (k in seq_len(nrow(covs))) { cc <- covs$name[k]; v <- suppressWarnings(as.numeric(as.character(d[[cc]]))); ok <- is.finite(v)
    per <- tapply(v[ok], id[ok], function(z) z[1]); x <- unname(per[ids])
    for (e in en) { y <- suppressWarnings(as.numeric(et[[e]])); g <- is.finite(x) & is.finite(y); if (sum(g) < 5) next
      if (covs$type[k] == "cont") { fit <- stats::lm(y[g] ~ x[g]); s <- summary(fit)$coefficients
        p <- if (nrow(s) >= 2) s[2, 4] else NA; stat <- if (nrow(s) >= 2) sprintf("slope %s (t = %.2f)", signif(s[2, 1], 3), s[2, 3]) else ""
        test <- "linear regression, H0: slope = 0" }
      else { fg <- factor(x[g]); if (nlevels(fg) < 2) next
        a <- stats::anova(stats::lm(y[g] ~ fg)); p <- a[["Pr(>F)"]][1]; stat <- sprintf("F = %.2f (df %d, %d)", a[["F value"]][1], a$Df[1], a$Df[2])
        test <- if (nlevels(fg) == 2) "ANOVA (= t-test), H0: same mean" else "one-way ANOVA, H0: same mean in every group" }
      rows[[length(rows) + 1L]] <- mg_df(ETA = e, Parameter = sub("^n", "", e), Covariate = cc, Type = if (covs$type[k] == "cont") "continuous" else "categorical",
                                         Test = test, Statistic = stat, p = signif(p, 4), Selected = is.finite(p) & p < alpha) } }
  if (!length(rows)) return(NULL)
  out <- do.call(rbind, rows); out[order(out$p), , drop = FALSE]
}

# GOF by stratum (categorical covariates kept): observed vs PRED and CWRES vs time, one panel per level
mg_auto_gof_strata <- function(fit_dir, d, idcol, strata, out_dir) {
  f <- file.path(fit_dir, "residuals.csv"); if (!length(strata) || !file.exists(f) || !requireNamespace("ggplot2", quietly = TRUE)) return(invisible(NULL))
  r <- utils::read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
  idc <- intersect(c("ID5", "ID", "ID1", idcol), names(r))[1]; if (is.na(idc)) return(invisible(NULL))
  for (cc in intersect(c("IVAR", "PRED", "DV", "CWRES"), names(r))) r[[cc]] <- suppressWarnings(as.numeric(r[[cc]]))
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE); id <- as.character(d[[idcol]]); out <- character(0)
  for (s in strata) { per <- tapply(d[[s]], id, function(z) z[!is.na(z)][1]); r$.str <- paste(s, "=", per[as.character(r[[idc]])])
    q <- r[is.finite(r$DV) & is.finite(r$PRED), , drop = FALSE]
    g1 <- ggplot2::ggplot(q, ggplot2::aes(PRED, DV)) + ggplot2::geom_point(alpha = 0.35, colour = "grey25") +
      ggplot2::geom_abline(slope = 1, intercept = 0, colour = "blue") + ggplot2::geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = "red") +
      ggplot2::facet_wrap(~.str) + ggplot2::theme_bw(base_size = 11) + ggplot2::labs(title = paste("Observed vs PRED by", s), x = "PRED", y = "Observed")
    g2 <- ggplot2::ggplot(q, ggplot2::aes(IVAR, CWRES)) + ggplot2::geom_point(alpha = 0.35, colour = "grey25") +
      ggplot2::geom_hline(yintercept = 0, colour = "blue") + ggplot2::geom_hline(yintercept = c(-2, 2), colour = "blue", linetype = "dashed") +
      ggplot2::geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = "red") +
      ggplot2::facet_wrap(~.str) + ggplot2::theme_bw(base_size = 11) + ggplot2::labs(title = paste("CWRES vs time by", s), x = "Time")
    fl <- file.path(out_dir, sprintf("GOF_by_%s_panel.png", s))          # *_panel.png: picked up by the report
    if (requireNamespace("gridExtra", quietly = TRUE)) { g <- gridExtra::arrangeGrob(g1, g2, ncol = 1)
      suppressMessages(suppressWarnings(ggplot2::ggsave(fl, g, width = 11, height = 10, dpi = 110))) }
    else suppressMessages(suppressWarnings(ggplot2::ggsave(fl, g1, width = 11, height = 6, dpi = 110)))
    suppressMessages(suppressWarnings(print(g1))); out <- c(out, fl) }
  cat("   GOF by", paste(strata, collapse = ", "), ":", paste(basename(out), collapse = ", "), "\n")
  invisible(out)
}

# the models the automatic route can test (tag-driven). kind "cmt": number of compartments (ncmt) + lag time
# (abs "first" / "lag"); kind "abs": an absorption model (oral bolus only), put on the number of compartments of
# the best model so far. New standard models: add a row here (and to MG_TEMPLATES / mg_abs_variant).
MG_ABS_LAB <- c(first = "", lag = " + lag time", tr1 = " + 1 transit compartment", tr2 = " + 2 transit compartments", tr3 = " + 3 transit compartments",
                transit = " + transit statement (Ntr, Ktr)", weib1 = " + Weibull absorption", weib2 = " + double Weibull absorption",
                weib3 = " + triple Weibull absorption",
                gam1 = " + gamma delay absorption", gam2 = " + double gamma delay absorption", gam3 = " + triple gamma delay absorption",
                ig1 = " + inverse Gaussian delay absorption", ig2 = " + double inverse Gaussian delay absorption",
                ig3 = " + triple inverse Gaussian delay absorption")
MG_ABS_TAG <- c(first = "", lag = "_tlag", tr1 = "_tr1", tr2 = "_tr2", tr3 = "_tr3", transit = "_transit", weib1 = "_weib1", weib2 = "_weib2", weib3 = "_weib3",
                gam1 = "_gam1", gam2 = "_gam2", gam3 = "_gam3", ig1 = "_ig1", ig2 = "_ig2", ig3 = "_ig3")
mg_auto_ladder <- function(route = "oral", inf = FALSE) {
  n <- 1:3; lab <- function(k, ab) sprintf("%d compartment%s%s", k, if (k > 1) "s" else "", MG_ABS_LAB[[ab]])
  if (route == "iv") return(mg_df(id = paste0(n, "c"), kind = "cmt", ncmt = n, lag = FALSE, abs = "first", label = vapply(n, lab, "", ab = "first")))
  ab <- rep(c("first", "lag"), 3); k <- rep(n, each = 2)
  L <- mg_df(id = paste0(k, "c", MG_ABS_TAG[ab]), kind = "cmt", ncmt = k, lag = ab == "lag", abs = ab, label = mapply(lab, k, ab))
  if (isTRUE(inf) || route == "ivoral") return(L)   # oral infusion / IV + oral (lag on the oral dose): the traditional models only
  ab2 <- c("tr1", "tr2", "tr3", "transit", "weib1", "weib2", "weib3", "gam1", "gam2", "gam3", "ig1", "ig2", "ig3")
  rbind(L, mg_df(id = paste0("abs", MG_ABS_TAG[ab2]), kind = "abs", ncmt = NA_integer_, lag = FALSE, abs = ab2,
                 label = c("Absorption: 1 transit compartment (Ktr)", "Absorption: 2 transit compartments (Ktr)", "Absorption: 3 transit compartments (Ktr)",
                           "Absorption: transit statement (Ntr and Ktr estimated)", "Absorption: Weibull",
                           "Absorption: double Weibull (same dose split over 2 sites)", "Absorption: triple Weibull (same dose split over 3 sites)",
                           "Absorption: gamma delay (Phoenix delayInfCpt)", "Absorption: double gamma delay (same dose, 2 pathways)",
                           "Absorption: triple gamma delay (same dose, 3 pathways)", "Absorption: inverse Gaussian delay (Phoenix delayInfCpt)",
                           "Absorption: double inverse Gaussian delay (same dose, 2 pathways)",
                           "Absorption: triple inverse Gaussian delay (same dose, 3 pathways)")))
}

# absorption variant of an oral (extravascular bolus) PK model m (dose into Aa, Aa -> A1 first-order Ka):
#   tr1 / tr2 / tr3 : 1 / 2 / 3 transit compartments before the depot: dose -> At1 (-> At2 -> At3) -> Aa -> A1, rate Ktr each
#   transit   : PML transit statement: dose -> Ntr + 1 stages, MTT = (Ntr + 1) / Ktr -> Aa -> (Ka) -> A1
#   weib1/2/3 : the dose (SAME dose column) split over 1 / 2 / 3 release sites (Aa, AaW2, AaW3), each released
#               straight into A1 with a Weibull hazard (no Ka): n = Ntr + 1, shape b = n^0.543,
#               scale a = (n / Ktr) / Gamma(1 + 1/b), clock = time since the last dose (restarts at every dose);
#               fractions in the logit domain (double: logitF1; triple: 2 cumulative logits, dlogitF2 >= 0).
#               Ntr = 0 -> b = 1: a first-order release with rate Ktr (= first-order absorption, Ka = Ktr).
mg_abs_variant <- function(m, abs) {
  if (abs %in% c("first", "lag")) return(m)
  dk <- which(m$doses$cmt == "Aa")[1]; if (is.na(dk)) stop("no oral dose point (Aa) in the model")
  col <- m$doses$col[dk]; if (!nzchar(col)) col <- "Aa"
  m$doses$lag[dk] <- ""
  if (abs %in% c("tr1", "tr2", "tr3")) { n <- as.integer(sub("tr", "", abs)); tc <- paste0("At", seq_len(n))
    for (x in tc) m <- mg_add_cmt(m, x, "amount")
    m$doses$cmt[dk] <- tc[1]; m$doses$col[dk] <- col
    for (j in seq_len(n)) m <- mg_add_flow(m, tc[j], if (j < n) tc[j + 1L] else "Aa", "k", par = "Ktr")
    m <- mg_set_par(m, "Ktr", value = 1, lower = 0)
  } else if (abs == "transit") {
    m <- mg_add_def(m, "MTT", "(Ntr + 1) / Ktr")
    m$trans <- rbind(mg_trans(m), mg_df(cmt = "Aa", mtt = "MTT", ntr = "Ntr"))
    m <- mg_set_par(m, "Ntr", value = 1, lower = 0, upper = 49); m <- mg_set_par(m, "Ktr", value = 1, lower = 0)
  } else if (grepl("^weib[123]$", abs)) { k <- as.integer(sub("weib", "", abs)); s <- c("Aa", if (k >= 2) paste0("AaW", 2:k))
    m$flows <- m$flows[!(m$flows$from == "Aa" & m$flows$to == "A1"), , drop = FALSE]
    m$doses <- m$doses[-dk, , drop = FALSE]
    for (x in s[-1]) m <- mg_add_cmt(m, x, "amount")
    if (k == 2) { m <- mg_add_def(m, "WF1", "ilogit(logitF1)"); m <- mg_add_def(m, "WF2", "1 - WF1") }
    if (k == 3) { m <- mg_add_def(m, "WF1", "ilogit(logitF1)"); m <- mg_add_def(m, "WF2", "ilogit(logitF1 + dlogitF2) - WF1")
      m <- mg_add_def(m, "WF3", "1 - ilogit(logitF1 + dlogitF2)") }
    for (i in seq_len(k)) {
      m <- mg_add_def(m, paste0("Wn", i), sprintf("Ntr%d + 1", i))
      m <- mg_add_def(m, paste0("Wb", i), sprintf("Wn%d^0.543", i))
      m <- mg_add_def(m, paste0("Wa", i), sprintf("(Wn%1$d / Ktr%1$d) / %2$s", i, mg_pml_gamma(paste0("Wb", i))))
      m <- mg_add_def(m, paste0("Wh", i), sprintf("(Wb%1$d / Wa%1$d) * (max(tad_%2$s, 1e-6) / Wa%1$d)^(Wb%1$d - 1)", i, s[i]))
      m <- mg_add_flow(m, s[i], "A1", "expr", expr = sprintf("Wh%d * %s", i, s[i]))
      m <- mg_add_dose(m, s[i], bio = if (k >= 2) paste0("WF", i) else "", clock = TRUE, col = col)
      m <- mg_set_par(m, paste0("Ntr", i), value = 0, lower = -0.9, upper = 49)
      m <- mg_set_par(m, paste0("Ktr", i), value = 1, lower = 0, eta = TRUE, omega = 0.1) }
    if (k >= 2) m <- mg_set_par(m, "logitF1", value = 0)
    if (k == 3) m <- mg_set_par(m, "dlogitF2", value = 1.386, lower = 0)
  } else if (grepl("^(gam|ig)[123]$", abs)) { k <- as.integer(sub("^[a-z]+", "", abs)); fam <- sub("[123]$", "", abs)
    dist <- if (fam == "gam") "Gamma" else "InverseGaussian"
    s <- c("A1", if (k >= 2) paste0("AcD", 2:k))
    fp <- mg_flow_pars(m); ka <- which(m$flows$from == "Aa" & m$flows$to == "A1")       # no depot and no Ka: the dose
    keep <- setdiff(seq_len(nrow(m$flows)), ka); fl <- m$flows[keep, , drop = FALSE]; fpk <- fp[keep]   # arrives in A1 after the delay
    # 2 / 3 pathways: the central compartment is split in pieces (A1, AcD2, AcD3), its concentration is the sum
    # (Phoenix: the elimination and the distribution are written on the first piece; only the SUM has to be right)
    if (k >= 2) { v <- m$cmts$vol[m$cmts$name == "A1"]; cc <- m$cmts$conc[m$cmts$name == "A1"]
      for (i in seq_len(nrow(fl))) if (fl$type[i] %in% c("cl", "dist") && fl$from[i] == "A1") {
        fl$expr[i] <- if (fl$type[i] == "cl") sprintf("%s * %s", fpk[[i]][1], cc)
                      else sprintf("%s * (%s - %s)", fpk[[i]][1], cc, m$cmts$conc[match(fl$to[i], m$cmts$name)])
        fl$type[i] <- "expr"; fl$par[i] <- "" } }
    m$flows <- fl; m$cmts <- m$cmts[m$cmts$name != "Aa", , drop = FALSE]; m$doses <- m$doses[-dk, , drop = FALSE]
    if (k >= 2) { m$cmts$kind[m$cmts$name == "A1"] <- "amount"; m$cmts$vol[m$cmts$name == "A1"] <- ""; m$cmts$conc[m$cmts$name == "A1"] <- ""
      for (x in s[-1]) m <- mg_add_cmt(m, x, "amount")
      m <- mg_add_def(m, cc, sprintf("(%s) / %s", paste(s, collapse = " + "), v))     # C = (A1 + AcD2 + ...) / V
      m <- mg_set_par(m, v, value = 10, lower = 0, eta = TRUE, omega = 0.1)
      for (p in unique(unlist(fpk))) if (nzchar(p)) m <- mg_set_par(m, p, value = 1, lower = 0, eta = p %in% c("Cl", "Clo"), omega = 0.1)
      if (k == 2) { m <- mg_add_def(m, "DF1", "ilogit(logitF1)"); m <- mg_add_def(m, "DF2", "1 - DF1") }
      if (k == 3) { m <- mg_add_def(m, "DF1", "ilogit(logitF1)"); m <- mg_add_def(m, "DF2", "ilogit(logitF1 + dlogitF2) - DF1")
        m <- mg_add_def(m, "DF3", "1 - ilogit(logitF1 + dlogitF2)") } }
    for (i in seq_len(k)) {
      # Gamma / Weibull: the shape argument is the shape MINUS ONE (= Ntr, as in a transit chain of Ntr + 1 stages);
      # inverse Gaussian: the shape itself, and Dn = Ntr + 1 gives the SAME spread (CV = 1 / sqrt(Ntr + 1)) as the chain
      if (fam == "ig") m <- mg_add_def(m, paste0("Dn", i), sprintf("Ntr%d + 1", i))
      m <- mg_add_dly(m, s[i], paste0("MDT", i), if (fam == "gam") paste0("Ntr", i) else paste0("Dn", i), dist)
      m <- mg_add_dose(m, s[i], bio = if (k >= 2) paste0("DF", i) else "", col = s[1])   # the SAME dose column feeds every pathway
      m <- mg_set_par(m, paste0("Ntr", i), value = 1, lower = 0, upper = 49)
      m <- mg_set_par(m, paste0("MDT", i), value = 1, lower = 0, eta = TRUE, omega = 0.1) }
    if (k >= 2) m <- mg_set_par(m, "logitF1", value = 0)
    if (k == 3) m <- mg_set_par(m, "dlogitF2", value = 1.386, lower = 0)
  } else stop("unknown absorption model: ", abs)
  m
}
# initial values of the absorption parameters of a candidate (after mg_carry with the estimates est of the model
# it starts from): N transit compartments: Ktr = N x Ka of that model, computed again for every N; the transit statement
# takes the Ktr of the last chain fitted (last_ktr, ntr = its N) with Ntr = N - 1 (at least 0.5); no chain fitted: Ntr = ntr,
# Ktr = (Ntr + 1) x Ka. keep = the model it starts from has the same absorption: its fitted values stay. Weibull: a new site i starts from site i-1 (same Ntr,
# Ktr / 5), the first from Ntr = 0, Ktr = Ka (= the first-order absorption); new fractions shared out.
mg_abs_init <- function(m, abs, est, ntr = 1, last_ktr = NA, keep = FALSE) {
  th <- est$th; if (is.null(th)) th <- numeric(0)
  g <- function(n) { v <- suppressWarnings(unname(th[paste0("tv", n)])); if (length(v) && is.finite(v)) v else NA_real_ }
  ka <- g("Ka"); if (!is.finite(ka)) ka <- g("Ktr1"); if (!is.finite(ka)) ka <- 1
  if (abs %in% c("tr1", "tr2", "tr3", "transit") && !(keep && is.finite(g("Ktr")))) {
    if (abs == "transit") { lk <- is.finite(last_ktr) && last_ktr > 0; nt <- if (lk) max(ntr - 1, 0.5) else ntr
      m <- mg_set_par(m, "Ntr", value = nt); kt <- if (lk) last_ktr else (nt + 1) * ka }
    else kt <- c(tr1 = 1, tr2 = 2, tr3 = 3)[[abs]] * ka
    m <- mg_set_par(m, "Ktr", value = signif(kt, 4)) }
  if (grepl("^weib[123]$", abs)) { k <- as.integer(sub("weib", "", abs)); pv <- mg_params(m)
    val <- function(n) pv$value[pv$name == n][1]
    for (i in seq_len(k)) if (!is.finite(g(paste0("Ktr", i)))) {
      nt <- if (i == 1) 0 else val(paste0("Ntr", i - 1)); kt <- if (i == 1) ka else val(paste0("Ktr", i - 1)) / 5
      m <- mg_set_par(m, paste0("Ntr", i), value = signif(nt, 4)); m <- mg_set_par(m, paste0("Ktr", i), value = signif(kt, 4)); pv <- mg_params(m) }
    lg <- function(p) log(p / (1 - p)); il <- function(x) 1 / (1 + exp(-x))
    if (k == 2 && !is.finite(g("logitF1"))) m <- mg_set_par(m, "logitF1", value = 0)
    if (k == 3 && !is.finite(g("dlogitF2"))) { f1 <- if (is.finite(g("logitF1"))) il(g("logitF1")) else 0.5
      F1 <- 0.8 * f1; F12 <- 0.8                                        # the third site gets 20 % of the dose
      if (!is.finite(g("logitF1"))) { F1 <- 1 / 3; F12 <- 2 / 3 }
      m <- mg_set_par(m, "logitF1", value = signif(lg(F1), 4)); m <- mg_set_par(m, "dlogitF2", value = signif(lg(F12) - lg(F1), 4)) } }
  # gamma / inverse Gaussian delay: a new pathway starts 3 x slower than the one before (shape Ntr + 1 = 2)
  if (grepl("^(gam|ig)[123]$", abs)) { k <- as.integer(sub("^[a-z]+", "", abs))
    # mean delay time: 1 / Ka of the model it starts from (the mean absorption time), each later pathway 3 x slower
    md <- if (is.finite(ka) && ka > 0) 1 / ka else 1
    for (i in seq_len(k)) if (!is.finite(g(paste0("MDT", i)))) {
      m <- mg_set_par(m, paste0("MDT", i), value = signif(md * 3^(i - 1), 4))
      if (!is.finite(g(paste0("Ntr", i)))) m <- mg_set_par(m, paste0("Ntr", i), value = 1) }
    lg <- function(p) log(p / (1 - p)); il <- function(x) 1 / (1 + exp(-x))
    if (k == 2 && !is.finite(g("logitF1"))) m <- mg_set_par(m, "logitF1", value = 0)
    if (k == 3 && !is.finite(g("dlogitF2"))) { m <- mg_set_par(m, "logitF1", value = signif(lg(1 / 3), 4))
      m <- mg_set_par(m, "dlogitF2", value = signif(lg(2 / 3) - lg(1 / 3), 4)) } }
  m
}

# THE DOSE LEVEL AS A STRATUM (no covariate needed): of the columns that are constant within a
# subject (cand), the one that follows the dose the subject received - so the GOF and the VPC of the
# final model can be split by dose level even when the covariate search kept nothing (or never ran).
# Generic: no column name is guessed. A column qualifies when its value per subject and the total
# dose per subject are in one-to-one correspondence; of those, one whose values ARE the doses
# (DOSE = 50, 150, 400) is preferred over a code for the same thing (ARM = 1, 2, 3).
mg_auto_dose_strat <- function(d, idcol, dosecols, cand) {
  cand <- intersect(cand, names(d)); dosecols <- intersect(dosecols, names(d))
  if (!length(cand) || !length(dosecols) || is.null(d[[idcol]])) return(character(0))
  id <- as.character(d[[idcol]])
  num <- function(x) { v <- suppressWarnings(as.numeric(as.character(x))); v[!is.finite(v)] <- 0; v }
  tot <- rowSums(as.data.frame(lapply(dosecols, function(cc) num(d[[cc]]))))
  per <- tapply(tot, id, sum); per <- per[is.finite(per) & per > 0]
  if (length(unique(per)) < 2 || length(unique(per)) > 12) return(character(0))
  one <- function(s) { v <- tapply(as.character(d[[s]]), id, function(z) { z <- z[!is.na(z)]; if (length(z)) z[1] else NA_character_ })[names(per)]
    if (anyNA(v)) return(NULL); v }
  ok <- Filter(Negate(is.null), stats::setNames(lapply(cand, function(s) {
    v <- one(s); if (is.null(v)) return(NULL)
    if (length(unique(v)) == length(unique(per)) && length(unique(paste(v, per))) == length(unique(v))) v else NULL }), cand))
  if (!length(ok)) return(character(0))
  dref <- sort(unique(as.numeric(per)))
  isdose <- vapply(ok, function(v) { x <- suppressWarnings(as.numeric(v))
    !anyNA(x) && isTRUE(all.equal(sort(unique(x)), dref)) }, TRUE)
  names(ok)[if (any(isdose)) which(isdose)[1] else 1L]
}

mg_auto_run <- function(spec_file) {
  A <- readRDS(spec_file); rd <- A$rd; old <- options(pkwf.auto = TRUE); on.exit(options(old), add = TRUE)
  if (identical(A$what, "cat")) return(mg_auto_cat_run(A))              # ordered categorical score: its own route
  if (identical(A$what, "count")) return(mg_auto_cnt_run(A))            # count data: the rate approximation
  if (identical(A$what, "markov")) return(mg_auto_mkv_run(A))           # continuous-time Markov: the transition proportions
  if (identical(A$what, "tte")) return(mg_auto_tte_run(A))              # time to event: the Kaplan-Meier search
  if (identical(A$what, "list")) return(mg_auto_list_run(A))            # the user's own list: any responses together
  if (identical(A$what, "chain")) return(mg_auto_chain_run(A))          # the PK and its covariates, then all the responses
  if (identical(A$what, "pkpd")) return(mg_auto_pkpd_run(A))            # PK/PD: the average PK, then the Emax / indirect response
  status <- function(...) { x <- paste0(...); writeLines(c(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), x), file.path(rd, "auto_status.txt")); hr(paste("AUTOMATIC ROUTE -", x))
    if (!is.null(A$top)) writeLines(c(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), paste("stage 1, PK:", x)), file.path(A$top, "auto_status.txt")) }        # one part of a longer run: its status there too
  sdat <- utils::read.csv(A$data_file, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA", "."))
  cur <- A$m; dkey <- cur$doses$cmt[1]
  # the map of a candidate model: id, time, its dose point, its response(s), the optional columns, its covariates
  # DM = the columns of the best model once the search is over: its final fit and its covariate search must read the same doses
  DM <- NULL
  mapof <- function(m, dmap = DM) { mp <- A$map; dcol <- mp[[dkey]]
    mp <- mp[!names(mp) %in% c(cur$doses$cmt, cur$obs$name, cur$covs$name, A$covs$name)]   # not the covariates of the builder model: each model maps its own
    # a dose point of the builder model (IV + oral: A1 and Aa) keeps its own column; a new one (Weibull sites) = the first dose column
    # dmap (candidates from the components): the column of EVERY dose point, worked out in the app. It is needed
    # because such a candidate may rename a dose point while still reading the same column - a route with transit
    # compartments doses into AtR1_1 instead of Aa1 - and because with several routes the fallback below would give
    # them all the first dose column, silently turning three routes into one.
    for (dc in m$doses$cmt) mp[dc] <- if (!is.null(dmap) && dc %in% names(dmap)) dmap[[dc]]
                                      else if (dc %in% cur$doses$cmt && dc %in% names(A$map)) A$map[[dc]] else dcol
    for (o in cur$obs$name) mp[o] <- A$map[[o]]
    u <- names(mg_cov_model(m)$decl); if (length(u)) mp[setdiff(u, names(mp))] <- setdiff(u, names(mp))
    paste0(names(mp), "=", mp) }
  mk <- function(ncmt, ab) { m <- mg_tpl_pk(ncmt, A$route, "cl", isTRUE(A$inf), ab == "lag", po_inf = isTRUE(A$po_inf)); m <- mg_abs_variant(m, ab)
    m$obs <- cur$obs; m$obs$pred <- "C"; m$covs <- A$covdecl; m }
  # transit statement / Weibull clock / own rates / Michaelis-Menten: not a linear system -> no MatrixExponent
  # transit statement: AutoDetect (switches to a stiff solver when the stages get fast; DVERK alone hits its step limit)
  ea_of <- function(m) if (nrow(mg_trans(m)) || nrow(mg_dly(m))) sub("ODE=(MatrixExponent|DVERK)", "ODE=AutoDetect", A$estargs)
    else if (any(m$doses$clock) || any(m$flows$type %in% c("expr", "mm"))) sub("ODE=MatrixExponent", "ODE=DVERK", A$estargs, fixed = TRUE) else A$estargs
  fitm <- function(m, mname, desc, est, dir = rd, data = A$data_file, ea = NULL, dmap = NULL) {
    l <- mg_pml(m); l[1] <- sub("^\\s*[A-Za-z_][A-Za-z0-9_]*\\s*\\(", "test(", l[1])
    r <- tryCatch(fm2_fit(list(mdir = dir), mname, l, mapof(m, dmap), desc, data, ea %||% ea_of(m), A$host, est, list()),
                  error = function(e) { cat("   fit error:", conditionMessage(e), "\n"); NULL })
    if (!is.null(r)) { r$model <- r$model0 <- m; r$fit_dir <- normalizePath(r$fit_dir, winslash = "/") }
    r }
  lrt <- function(small, big) { d <- small$ofv - big$ofv; df <- big$npar - small$npar
    list(d = d, df = df, p = if (is.finite(d) && is.finite(df) && df > 0) (if (d > 0) stats::pchisq(d, df, lower.tail = FALSE) else 1) else NA_real_) }
  LOG <- list(); REF <- list()            # REF: fit folder -> fit folder it was compared with (report)
  addlog <- function(step, cand, ref, test, t, decision) {
    LOG[[length(LOG) + 1L]] <<- mg_df(Step = step, Model = cand$label, `Compared with` = if (is.null(ref)) "" else ref$label, Test = test,
                                      NPar = if (is.null(cand$fit)) NA else cand$fit$npar, `-2LL` = if (is.null(cand$fit)) NA else round(cand$fit$ofv, 3),
                                      dOFV = if (is.null(cand$fit) || is.null(ref$fit)) NA else round(cand$fit$ofv - ref$fit$ofv, 3), df = if (is.null(t)) NA else t$df, p = if (is.null(t)) NA else signif(t$p, 4),
                                      RetCode = if (is.null(cand$fit)) NA else cand$fit$ret, Decision = decision, Fit = if (is.null(cand$fit)) "FAILED" else basename(cand$fit$fit_dir))
    names(LOG[[length(LOG)]]) <<- c("Step", "Model", "Compared with", "Test", "NPar", "-2LL", "dOFV", "df", "p", "RetCode", "Decision", "Fit")
    if (!is.null(cand$fit) && !is.null(ref$fit)) REF[[cand$fit$fit_dir]] <<- ref$fit$fit_dir }
  L <- A$ladder
  if (is.null(L$kind)) { L$kind <- "cmt"; L$abs <- ifelse(L$lag, "lag", "first") }          # spec of an earlier version
  labof <- function(n, ab) sprintf("%d compartment%s%s", n, if (n > 1) "s" else "", MG_ABS_LAB[[ab]])
  last_tr <- 1L; last_ktr <- NA_real_     # transit compartments and Ktr of the last chain fitted -> start of the transit statement
  # peripheral compartments: starting values from the curve stripping of the mean first-dose profile
  qn <- tryCatch(mg_strip_of(cur, sdat, A$map, cur$obs$name[1], A$strata %||% character(0)), error = function(e) NULL); STRIP <- qn$strip
  mg_strip_say(qn); START <- NULL
  fm_qc_files(rd, qn$strip_tab, qn$strip_prof)      # curve_stripping.csv, mean_profiles.csv, QC_THIS_RUN.R (the check of this run)
  # a fit that did not minimise (RetCode > 3) can sit at a nonsense set of estimates and still have the
  # better likelihood; its numbers must NOT become the starting values of everything after it (a lag-time
  # model at V = 2.6 L and Ka = 0.07 /h makes the next model fight for its whole iteration budget).
  # It may still win the comparison - that is the likelihood's business - but the next model starts from
  # the values the data gave us (the quick NCA) instead.
  # a candidate the built-in ladder cannot express (3 routes, a split dose, a saturable peripheral ...): the model
  # was BUILT IN THE APP from the components of the Guided panel and travels in the spec file ready to fit, because
  # this process sources model_graph.R only - it has no model_spec.R and must not need one.
  run1s <- function(e, from) { lab <- e$label
    status(sprintf("structural model: %s", lab))
    bad_from <- !is.null(from) && !is.null(from$fit) && isTRUE(is.finite(from$fit$ret) && from$fit$ret > 3)
    if (bad_from) cat(sprintf("   (%s did not minimise (RetCode %s): its estimates are not carried over - starting from the values of the data)\n",
                              from$label, from$fit$ret))
    est <- if (is.null(from) || bad_from) A$est0 else from$fit$est
    est$strip <- STRIP
    m <- e$model
    if (is.null(m)) { cat("   this model could not be built from its components\n")
      return(list(label = lab, ncmt = NA_integer_, abs = "spec", lag = FALSE, fit = NULL, spec = e$spec)) }
    m$obs <- cur$obs; m$obs$pred <- "C"; m$covs <- A$covdecl      # the response and its error model: the builder's
    est <- mg_spec_start(m, est, e$spec, if (is.null(from) || bad_from) NULL else from$spec)
    m <- mg_carry(m, est)
    SR <- mg_start_rows(m, est, lab, if (is.null(from) || bad_from) "the NCA" else from$label, "first", last_tr, last_ktr, FALSE); if (!is.null(A$nca)) SR$Rule[SR$Rule == "value of the NCA" & !SR$Parameter %in% A$nca] <- "value set in the builder"
    i <- match(names(est$rule), SR$Parameter); SR$Rule[i] <- unname(est$rule); START <<- rbind(START, SR)
    utils::write.csv(START, file.path(rd, "initial_estimates.csv"), row.names = FALSE)
    f <- fitm(m, paste0("auto_", gsub("[^A-Za-z0-9]+", "_", e$id)),
              paste0("Automatic route: ", lab, if (!is.null(from)) paste0(" (initial values from ", from$label, ")") else ""), est,
              dmap = e$dmap)
    list(label = lab, id = e$id, ncmt = e$ncmt %||% NA_integer_, abs = "spec", lag = FALSE, fit = f, spec = e$spec, dmap = e$dmap) }
  run1 <- function(n, ab, from) { lab <- labof(n, ab)
    status(sprintf("structural model: %s", lab))
    bad_from <- !is.null(from) && !is.null(from$fit) && isTRUE(is.finite(from$fit$ret) && from$fit$ret > 3)
    if (bad_from) cat(sprintf("   (%s did not minimise (RetCode %s): its estimates are not carried over - starting from the values of the data)\n",
                              from$label, from$fit$ret))
    est <- if (is.null(from) || bad_from) A$est0 else from$fit$est
    if (!is.null(from) && !bad_from && !is.null(from$spec)) est <- mg_spec_back(est, from$spec)
    est$strip <- STRIP; same_ab <- !is.null(from) && !bad_from && identical(from$abs, ab)
    m <- mg_abs_init(mg_carry(mk(n, ab), est), ab, est, ntr = last_tr, last_ktr = last_ktr, keep = same_ab)
    SR <- mg_start_rows(m, est, lab, if (is.null(from) || bad_from) "the NCA" else from$label, ab, last_tr, last_ktr, same_ab); if (!is.null(A$nca)) SR$Rule[SR$Rule == "value of the NCA" & !SR$Parameter %in% A$nca] <- "value set in the builder"
    # transit statement: Ntr, Ktr and Ka of the rule are moved to the mean first-dose profile before the fit (fm_transit_prefit, step 3)
    if (ab == "transit" && !same_ab && A$route == "oral" && !isTRUE(A$inf)) { pv <- mg_params(m); et <- as.list(stats::setNames(pv$value, pv$name)); et <- et[intersect(c("V", "Cl", "V2", "Cl2", "V3", "Cl3", "Ka", "Ntr", "Ktr"), names(et))]
      pf <- tryCatch(mg_s3("fm_transit_prefit")(qn$strip_prof, et), error = function(e) list(ok = FALSE, why = conditionMessage(e))); mg_s3("fm_transit_say")(et, pf)
      if (isTRUE(pf$ok)) { for (p in names(pf$par)) { m <- mg_set_par(m, p, value = pf$par[[p]]); SR$Start[SR$Parameter == p] <- pf$par[[p]]; SR$Rule[SR$Parameter == p] <- "pre-fit on the mean profile" }
        mg_s3("fm_transit_qc")(rd, lab, et, pf) } }
    START <<- rbind(START, SR)
    utils::write.csv(START, file.path(rd, "initial_estimates.csv"), row.names = FALSE)
    f <- fitm(m, paste0("auto_", n, "c", MG_ABS_TAG[[ab]]), paste0("Automatic route: ", lab, if (!is.null(from)) paste0(" (initial values from ", from$label, ")") else ""), est)
    if (!is.null(f) && ab %in% c("tr1", "tr2", "tr3")) { last_tr <<- as.integer(sub("tr", "", ab)); last_ktr <<- unname(f$est$th["tvKtr"]) }
    list(label = lab, ncmt = n, abs = ab, lag = ab == "lag", fit = f) }
  # nesting: a model is nested in another with as many or more compartments and an absorption that contains it
  # (first-order in every other absorption; transit chain in the transit statement; Weibull k in Weibull k + 1, k + 2)
  #   (a gamma delay with Ntr = 0 is the first-order absorption; the inverse Gaussian is not nested in it)
  nest_abs <- function(a, b) identical(a, b) || (a == "first" && !grepl("^ig", b)) || (a %in% c("tr1", "tr2", "tr3") && b == "transit") ||
                                 (a == "weib1" && b %in% c("weib2", "weib3")) || (a == "weib2" && b == "weib3") ||
                                 (a == "gam1" && b %in% c("gam2", "gam3")) || (a == "gam2" && b == "gam3") ||
                                 (a == "ig1" && b %in% c("ig2", "ig3")) || (a == "ig2" && b == "ig3")
  # A candidate built from the components (kind "spec") knows its own structure, which the two axes below cannot
  # describe. The app worked out which of those are restrictions of which (mspec_nested) and put the answer in
  # A$nest, a logical matrix over the spec ids - this process has no model_spec.R to ask. A spec candidate against
  # a built-in rung is never called nested: they are compared by AIC, as the engine already does for a Weibull
  # against an inverse Gaussian.
  nested <- function(s, b) {
    if (!is.null(s$spec) || !is.null(b$spec)) {
      if (is.null(s$id) || is.null(b$id) || is.null(A$nest)) return(FALSE)
      if (!(s$id %in% rownames(A$nest)) || !(b$id %in% colnames(A$nest))) return(FALSE)
      return(isTRUE(A$nest[s$id, b$id])) }
    s$ncmt <= b$ncmt && nest_abs(s$abs, b$abs) && !(s$ncmt == b$ncmt && identical(s$abs, b$abs)) }
  # nested bigger model: kept if the LRT is significant; nested smaller model: kept if NOT significantly worse;
  # not nested (or the same number of parameters): kept if its AIC is lower
  # optional (box ticked in the Automatic tab): a bigger model accepted by the LRT is still rejected when one of its NEW
  # parameters is poorly estimated (relative standard error above the limit, or no standard error)
  rse_bad <- function(best, cand) { if (!isTRUE(A$rse_on)) return(character(0))
    th <- function(f) tryCatch(utils::read.csv(file.path(f$fit_dir, "theta.csv"), check.names = FALSE, stringsAsFactors = FALSE), error = function(e) NULL)
    tb <- th(best$fit); tc <- th(cand$fit); if (is.null(tc)) return(character(0))
    new <- tc[!tc$Parameter %in% (tb$Parameter %||% character(0)), , drop = FALSE]; if (!nrow(new)) return(character(0))
    se <- suppressWarnings(as.numeric(new$Stderr)); est <- suppressWarnings(as.numeric(new$Estimate))
    if (all(!is.finite(se))) { cat("   (RSE check: no standard errors in this fit - not applied)\n"); return(character(0)) }
    rse <- 100 * se / abs(est); bad <- !is.finite(rse) | rse > A$rse_max
    if (any(bad)) sprintf("%s RSE %s", sub("^tv", "", new$Parameter[bad]), ifelse(is.finite(rse[bad]), paste0(round(rse[bad]), " %"), "not estimable")) else character(0) }
  decide <- function(best, cand) {
    if (nested(best, cand)) { t <- lrt(best$fit, cand$fit)
      if (is.finite(t$p)) { ok <- t$p < A$a_str; rb <- if (ok) rse_bad(best, cand) else character(0)
        if (length(rb)) return(list(t = t, ok = FALSE, how = sprintf("LRT significant but %s > %s %%", paste(rb, collapse = ", "), A$rse_max)))
        return(list(t = t, ok = ok, how = if (isTRUE(A$rse_on)) "LRT + RSE" else "LRT")) } }
    if (nested(cand, best)) { t <- lrt(cand$fit, best$fit); if (is.finite(t$p)) return(list(t = t, ok = !(t$p < A$a_str), how = "LRT, simpler model")) }
    list(t = NULL, ok = isTRUE(cand$fit$aic < best$fit$aic), how = "not nested: AIC") }
  famof <- function(ab) if (ab %in% c("tr1", "tr2", "tr3", "transit")) "transit" else if (grepl("^weib", ab)) "Weibull" else
    if (grepl("^gam", ab)) "gamma delay" else if (grepl("^ig", ab)) "inverse Gaussian delay" else "first-order"
  step <- 0L; best <- NULL; fatal <- FALSE
  try1 <- function(n, ab, what, acc = "ACCEPTED", rej = "REJECTED", sp = NULL) {
    step <<- step + 1L; cand <- if (is.null(sp)) run1(n, ab, best) else run1s(sp, best)
    if (is.null(cand$fit)) { addlog(step, cand, best, what, NULL, paste("FIT FAILED", if (nzchar(rej)) sub("^REJECTED", "", rej)))
      if (is.null(best)) fatal <<- TRUE; return(FALSE) }
    if (is.null(best)) { addlog(step, cand, NULL, "first model", NULL, "starting model"); best <<- cand; return(TRUE) }
    dd <- decide(best, cand)
    # a winner that did not minimise is still reported as the winner - the likelihood is the likelihood -
    # but the trail says so, because this is the one a human has to look at before believing it
    warn <- if (dd$ok && isTRUE(is.finite(cand$fit$ret) && cand$fit$ret > 3)) sprintf(" - CHECK IT: minimisation problem (RetCode %s)", cand$fit$ret) else ""
    addlog(step, cand, best, sprintf("%s (%s)", what, dd$how), dd$t, paste0(if (dd$ok) acc else rej, warn))
    cat(sprintf("\n-> %s vs %s: %s\n", cand$label, best$label, if (dd$ok) acc else rej))
    if (dd$ok) best <<- cand
    cat(sprintf("-> best model so far: %s\n", best$label))
    structure(isTRUE(dd$ok), lrt = !is.null(dd$t)) }
  # ---- 1. structural models, in the order chosen
  #   compartment rows: per number of compartments the lag time choice of the best model first, then the other
  #   variant; more compartments not kept -> no more compartments. Once an absorption model (transit / Weibull)
  #   is the best, more compartments are tried with that absorption.
  #   absorption rows: on the number of compartments of the best model; rejected -> the next models of the same
  #   family (transit: 1, 2, 3 compartments, statement; Weibull: single, double, triple) are not tested
  done_n <- integer(0); cmt_stop <- FALSE; fam_stop <- character(0)
  for (i in seq_len(nrow(L))) { r <- L[i, , drop = FALSE]
    if (identical(r$kind, "spec")) {
      # a model from the components, tested at this point of the ladder like any other candidate: it is compared
      # with the best so far (LRT when A$nest says one restricts the other, else AIC) and becomes the best when it
      # wins. It does not stop the compartment ladder and belongs to no absorption family - it is one more model.
      e <- A$spec_models[[r$id]]
      if (is.null(e)) { cat("\n(", r$label, ": not tested, its model is missing from the run specification)\n"); next }
      e$id <- r$id; e$label <- r$label; e$ncmt <- r$ncmt
      try1(NA_integer_, "spec", paste("from the components:", r$label), sp = e)
      if (fatal) { status("STOPPED: the first model could not be fitted"); return(invisible(NULL)) }
      next }
    if (r$kind == "cmt") { n <- r$ncmt
      if (n %in% done_n) next
      if (cmt_stop) { cat("\n(", labof(n, r$abs), ": not tested, a model with fewer compartments was kept)\n"); next }
      done_n <- c(done_n, n)
      if (is.null(best) || famof(best$abs) == "first-order") {
        want <- L$abs[L$kind == "cmt" & L$ncmt == n]
        a1 <- if (is.null(best)) want[1] else if (best$abs %in% want) best$abs else want[1]
        more <- !is.null(best) && n > best$ncmt
        ok <- try1(n, a1, if (is.null(best)) "first model" else if (more) "more compartments" else "fewer compartments",
                   rej = if (more) "REJECTED -> no more compartments" else "REJECTED")
        if (fatal) { status("STOPPED: the first model could not be fitted"); return(invisible(NULL)) }
        if (!ok && more) { cmt_stop <- TRUE; next }
        for (a2 in setdiff(want, a1)) if (best$ncmt == n)
          try1(n, a2, if (a2 == "lag") "add lag time" else "remove lag time",
               acc = if (a2 == "lag") "ACCEPTED" else "ACCEPTED (lag time not needed)", rej = if (a2 == "lag") "REJECTED" else "REJECTED (lag time needed)")
      } else {
        more <- n > best$ncmt
        ok <- try1(n, best$abs, if (more) "more compartments" else "fewer compartments", rej = if (more) "REJECTED -> no more compartments" else "REJECTED")
        if (!ok && more) cmt_stop <- TRUE }
    } else { ab <- r$abs; fam <- famof(ab)
      if (fam %in% fam_stop) { cat("\n(", r$label, ": not tested, an earlier", fam, "model was rejected)\n"); next }
      n <- if (is.null(best)) 1L else best$ncmt
      fam_left <- any(L$kind[-seq_len(i)] == "abs" & vapply(L$abs[-seq_len(i)], famof, "") == fam)
      ok <- try1(n, ab, paste("absorption:", sub("^ \\+ ", "", MG_ABS_LAB[[ab]])), rej = "REJECTED")
      if (fatal) { status("STOPPED: the first model could not be fitted"); return(invisible(NULL)) }
      # a family stops only after a NESTED rejection (LRT: the bigger model of the family brings nothing);
      # a model that only lost on AIC (not nested) does not stop the next models of its family
      if (!ok && isTRUE(attr(ok, "lrt"))) { fam_stop <- c(fam_stop, fam)
        if (fam_left) LOG[[length(LOG)]]$Decision <- sprintf("REJECTED -> no further %s model", fam) } }
  }
  if (is.null(best)) { status("STOPPED: no structural model could be fitted"); return(invisible(NULL)) }
  lg_df <- do.call(rbind, LOG); utils::write.csv(lg_df, file.path(rd, "auto_structural_models.csv"), row.names = FALSE)
  hr("STRUCTURAL MODELS - summary"); print(lg_df, row.names = FALSE, right = FALSE)
  base <- best$fit; base$label <- best$label; DM <- best$dmap
  cat(sprintf("\nBEST STRUCTURAL MODEL (base model): %s, -2LL = %.3f\n", best$label, base$ofv))
  excl <- unname(unlist(A$map[!names(A$map) %in% c(cur$covs$name, A$covs$name)]))
  base <- fm_show_gof(base, paste("BASE MODEL -", best$label))
  try(fm_eta_cov(base$fit_dir, sdat, A$idcol, base$gof_dir, excl = excl, model_file = base$mmdl))
  # ---- 2. ETA versus covariates: tests
  status("ETA versus covariates: regression / ANOVA")
  scr <- if (nrow(A$covs)) mg_auto_screen(base$fit_dir, sdat, A$idcol, A$covs, A$a_eta) else NULL
  if (!is.null(scr)) { utils::write.csv(scr, file.path(rd, "auto_eta_covariate_screening.csv"), row.names = FALSE)
    cat(sprintf("\nETA versus covariates (selected if p < %s):\n", A$a_eta)); print(scr[, c("ETA", "Covariate", "Type", "Statistic", "p", "Selected")], row.names = FALSE, right = FALSE) }
  else cat("\nNo ETA / covariate to screen.\n")
  pv <- mg_params(best$fit$model); cand <- if (!is.null(scr)) unique(scr[scr$Selected & scr$Parameter %in% pv$name, c("Parameter", "Covariate"), drop = FALSE]) else NULL
  fin <- base; fin_model <- best$fit$model; kept <- rels <- character(0); scm_dir <- NULL; frow <- NULL
  # ---- 3. SCM on the relations with a trend
  if (!is.null(cand) && nrow(cand)) {
    status(sprintf("covariate search (SCM) on %d relation(s): %s", nrow(cand), paste(paste0(cand$Parameter, "-", cand$Covariate), collapse = ", ")))
    scm_dir <- file.path(rd, "scm"); dir.create(scm_dir, showWarnings = FALSE); file.copy(A$data_file, scm_dir, overwrite = TRUE)
    bm <- mg_carry(best$fit$model, base$est)
    cands <- mg_df(par = cand$Parameter, cov = cand$Covariate, form = ifelse(A$covs$type[match(cand$Covariate, A$covs$name)] == "cat", "cat", "power"), expr = "", init = NA_real_)
    sf <- file.path(scm_dir, "scm_spec.rds")
    saveRDS(list(m = bm, cands = cands, map = mapof(bm), data_file = normalizePath(file.path(scm_dir, basename(A$data_file)), winslash = "/"), estargs = ea_of(bm),
                 host = A$host, rd = normalizePath(scm_dir, winslash = "/"), afwd = A$afwd, abwd = A$abwd, stem = paste("automatic", best$label), base_fit = base), sf)
    res <- mg_scm_run(sf)
    if (!is.null(res) && length(res$rels)) {
      kept <- vapply(res$rels, function(r) r$cov, ""); rels <- vapply(res$rels, function(r) paste0(r$par, "-", r$cov), ""); fm <- res$final$model %||% bm
      status(paste("final model:", best$label, "+", paste(vapply(res$rels, function(r) paste0(r$par, "-", r$cov), ""), collapse = ", ")))
      f2 <- fitm(mg_carry(fm, res$final$est), "auto_final", paste0("Automatic route: FINAL MODEL = ", best$label, " + ",
                 paste(vapply(res$rels, function(r) paste0(r$par, "-", r$cov), ""), collapse = ", ")), res$final$est)
      if (!is.null(f2)) { fin <- f2; fin$label <- "final covariate model"; fin_model <- fm; REF[[f2$fit_dir]] <- base$fit_dir; t2 <- lrt(base, f2)
        frow <- stats::setNames(mg_df(Step = 0L, Model = paste(best$label, "+", paste(rels, collapse = ", ")), `Compared with` = best$label, Test = "covariate search (SCM)", NPar = f2$npar, `-2LL` = round(f2$ofv, 3), dOFV = round(f2$ofv - base$ofv, 3),
          df = t2$df, p = signif(t2$p, 4), RetCode = f2$ret, Decision = "PK MODEL FOUND", Fit = basename(f2$fit_dir)), c("Step", "Model", "Compared with", "Test", "NPar", "-2LL", "dOFV", "df", "p", "RetCode", "Decision", "Fit")) }
      else cat("The final refit failed: the SCM final fit is used.\n")
    } else cat("\nNo covariate relation kept by the SCM: the final model is the base model.\n")
  } else cat(sprintf("\nNo ETA-covariate trend with p < %s: no covariate search; the final model is the base model.\n", A$a_eta))
  # ---- 3b. THE FINAL REFIT. The search deliberately runs with a small iteration cap: a structural
  # comparison is decided by hundreds of likelihood points, not by the last decimal of a parameter.
  # But the model that WON must not be left standing where a short search happened to stop - that is
  # how a correct structure ends up with a central volume that is half what it should be. So the
  # winner is fitted again, from its own estimates, with ten times the iterations (at least 500).
  # Only when the covariate search has not already produced a final fit of its own.
  if (identical(fin$fit_dir, base$fit_dir)) {
    nit <- suppressWarnings(as.integer(sub(".*numIterations=([0-9]+).*", "\\1", A$estargs)))
    big <- max(500L, if (is.finite(nit)) 10L * nit else 500L)
    status("final model: refitting the chosen structure properly")
    cat(sprintf("\nFINAL REFIT of %s: the search used %s iterations, the final model gets %s.\n",
                best$label, if (is.finite(nit)) nit else "the default", big))
    f3 <- fitm(mg_carry(fin_model, base$est), "auto_final",
               paste0("Automatic route: FINAL MODEL = ", best$label, " (refitted after the search, ", big, " iterations)"),
               base$est, ea = sub("numIterations=[0-9]+", paste0("numIterations=", big), ea_of(fin_model)))
    if (!is.null(f3) && is.finite(f3$ofv)) {
      cat(sprintf("   -2LL %.3f -> %.3f, RetCode %s -> %s\n", base$ofv, f3$ofv, base$ret, f3$ret))
      fin <- f3; fin$label <- paste(best$label, "(final refit)"); REF[[f3$fit_dir]] <- base$fit_dir
      LOG[[length(LOG) + 1L]] <- stats::setNames(
        mg_df(Step = length(LOG) + 1L, Model = paste(best$label, "- final refit"), `Compared with` = best$label,
              Test = sprintf("refit of the chosen model (%s iterations)", big), NPar = f3$npar, `-2LL` = round(f3$ofv, 3),
              dOFV = round(f3$ofv - base$ofv, 3), df = NA, p = NA, RetCode = f3$ret,
              Decision = if (isTRUE(is.finite(f3$ret) && f3$ret > 3)) "FINAL MODEL - CHECK IT: minimisation problem" else "FINAL MODEL",
              Fit = basename(f3$fit_dir)),
        c("Step", "Model", "Compared with", "Test", "NPar", "-2LL", "dOFV", "df", "p", "RetCode", "Decision", "Fit"))
      lg_df <- do.call(rbind, LOG); utils::write.csv(lg_df, file.path(rd, "auto_structural_models.csv"), row.names = FALSE)
    } else cat("   the refit failed: the model from the search is used as the final model.\n")
  }
  # ---- 4. final model: GOF (+ by categorical covariate kept), ETA vs covariates, SE table, VPC by the categorical covariates kept
  status("final model: GOF, VPC, FINAL folder")
  strata <- intersect(unique(kept), A$covs$name[A$covs$type == "cat"])
  scols <- setdiff(names(sdat), c(A$idcol, A$tcol, unname(unlist(A$map))))
  scols <- Filter(function(n) { x <- sdat[[n]]; ok <- !is.na(x); if (!any(ok)) return(FALSE)
    all(tapply(as.character(x[ok]), sdat[[A$idcol]][ok], function(v) length(unique(v))) == 1) && length(unique(x[ok])) %in% 2:12 }, scols)
  # nothing categorical kept (or no covariate search at all): split the GOF and the VPC by dose level
  if (!length(strata)) { ds <- tryCatch(mg_auto_dose_strat(sdat, A$idcol, unname(unlist(A$map[intersect(names(A$map), cur$doses$cmt)])), scols),
                                        error = function(e) character(0))
    if (!length(ds)) ds <- grep("^dose(_?grp|_?group|_?level|_?lvl)?$", scols, ignore.case = TRUE, value = TRUE)[1]     # a column named DOSE (DOSEGRP ...)
    ds <- ds[!is.na(ds)]
    if (length(ds)) { strata <- ds; cat("   no categorical covariate kept: the GOF and the VPC are split by the dose level (column", ds, ")\n") } }
  # ONCE THE MODEL IS FOUND: the user is asked (tab 3) for the GOF and which VPC; unticked in the Automatic tab = the defaults
  # (GOF by the categorical covariates kept or the dose level, VPC linear + log, 200 replicates)
  G <- list(gof = "yes", gof_by = strata, vpc = "VPC", vpc_by = strata, yscale = "Both", nrep = 200L)
  if (isTRUE(A$ask_final)) {
    hr(sprintf("MODEL FOUND: %s - choose the goodness-of-fit plots and the VPC", if (length(kept)) paste(best$label, "+ covariates") else best$label))
    cat("Columns that can stratify (one value per subject, 2 - 12 values):", if (length(scols)) paste(scols, collapse = ", ") else "none", "\n")
    old_a <- options(pkwf.auto = FALSE)
    G <- tryCatch({
      g <- ask_choice("Goodness-of-fit plots of the final model:", c("Standard GOF plots", "Standard GOF plots + by stratum", "No more GOF plots"),
                      if (length(strata)) "Standard GOF plots + by stratum" else "Standard GOF plots")
      can <- if (length(scols)) paste0("\n  Possible: ", paste(scols, collapse = ", "), "  (one value per subject, 2 - 12 values; several = combined)") else
        "\n  (no column has one value per subject with 2 - 12 values: no stratum possible)"
      gb <- if (startsWith(g, "Standard GOF plots +")) ask_names(paste0("  Stratify the GOF by (comma-separated)", can), paste(strata, collapse = ", "), allowed = scols) else character(0)
      v <- ask_choice("VPC of the final model:", c("VPC", "Prediction-corrected VPC (pcVPC: doses or covariates differ within a time bin)", "VPC and pcVPC", "No VPC"), "VPC")
      vb <- if (v != "No VPC") ask_names(paste0("  Stratify the VPC by (comma-separated, blank = none)", can), paste(strata, collapse = ", "), allowed = scols) else character(0)
      ys <- if (v != "No VPC") ask_choice("  VPC y axis:", c("Both", "Linear", "Log"), "Both") else "Both"
      nr <- if (v != "No VPC") as.integer(ask_number("  VPC replicates", 200, integer = TRUE, min = 20, max = 2000)) else 200L
      list(gof = if (startsWith(g, "No")) "no" else "yes", gof_by = gb, vpc = sub(" \\(.*$", "", v), vpc_by = vb, yscale = ys, nrep = nr)
    }, error = function(e) { cat("   (question not answered:", conditionMessage(e), "- the defaults are used)\n"); G })
    options(old_a)
    cat(sprintf("-> GOF: %s%s; VPC: %s%s, y %s, %d replicates\n", G$gof, if (length(G$gof_by)) paste0(" by ", paste(G$gof_by, collapse = " + ")) else "",
                G$vpc, if (length(G$vpc_by)) paste0(" by ", paste(G$vpc_by, collapse = " + ")) else "", G$yscale, G$nrep)) }
  fdir <- file.path(rd, "FINAL_MODEL"); dir.create(fdir, showWarnings = FALSE)
  if (!identical(fin$fit_dir, base$fit_dir) && G$gof == "yes") { fin <- fm_show_gof(fin, "FINAL MODEL")
    try(fm_eta_cov(fin$fit_dir, sdat, A$idcol, fin$gof_dir, excl = excl, model_file = fin$mmdl)) }
  if (is.null(fin$gof_dir)) fin$gof_dir <- base$gof_dir
  if (G$gof == "yes" && length(G$gof_by)) try(mg_auto_gof_strata(fin$fit_dir, sdat, A$idcol, G$gof_by, fin$gof_dir))
  fin$par_file <- tryCatch(fm_param_table(fin$fit_dir, fdir), error = function(e) NULL)
  vpc1 <- function(pc) tryCatch(fm_vpc(fin, sdat, A$idcol, A$tcol, G$vpc_by, A$host, G$yscale, label = "final model (automatic route)", nrep = G$nrep, pc = pc),
                                error = function(e) { cat("VPC error:", conditionMessage(e), "\n"); NULL })
  fin$vpc_dir <- if (G$vpc == "No VPC") NULL else if (G$vpc == "VPC") vpc1(FALSE) else if (G$vpc == "Prediction-corrected VPC") vpc1(TRUE) else { x <- vpc1(FALSE); vpc1(TRUE); x }
  strata <- unique(c(G$gof_by, G$vpc_by))
  fm_finalize(fdir, fin)
  for (x in c(fin$mmdl, fin$mdl, A$data_file)) if (!is.null(x) && file.exists(x)) file.copy(x, fdir, overwrite = TRUE)
  mmf <- file.path(fdir, basename(fin$mmdl)); if (file.exists(mmf)) writeLines(sub("^##DATA .*$", paste0("##DATA ", basename(A$data_file)), readLines(mmf, warn = FALSE)), mmf)
  file.copy(file.path(rd, c("auto_structural_models.csv", "auto_eta_covariate_screening.csv")), fdir, overwrite = TRUE)
  RES <- list(ladder = lg_df, screen = scr, base = base$fit_dir, base_label = best$label, final = fin$fit_dir, kept = kept, strata = strata,
              ref = REF, final_dir = normalizePath(fdir, winslash = "/"), scm_dir = scm_dir, t = Sys.time(),
              model = mg_carry(fin$model, fin$est), map = { x <- mapof(fin$model); stats::setNames(sub("^[^=]*=", "", x), sub("=.*$", "", x)) }, rels = rels, final_row = frow)
  saveRDS(RES, file.path(rd, "auto_result.rds"))
  # ---- 5. report
  if (!isTRUE(A$no_report)) status("report (Word + HTML)")
  rep <- if (isTRUE(A$no_report)) NULL else tryCatch(mg_auto_report(A, RES), error = function(e) { cat("REPORT ERROR:", conditionMessage(e), "\n"); NULL })
  if (!is.null(rep)) { RES$report <- rep; saveRDS(RES, file.path(rd, "auto_result.rds")) }
  status(if (!is.null(rep)) paste("DONE - report:", rep$docx) else if (isTRUE(A$no_report)) "DONE" else "DONE (no report: see the log)")
  # where everything is (a text file in the run folder; also shown at the top of the Automatic tab)
  try(writeLines(c(sprintf("AUTOMATIC RUN %s - finished %s", basename(rd), format(Sys.time(), "%Y-%m-%d %H:%M")), "",
    "ALL the results of this run are in this folder:", paste0("  ", normalizePath(rd, winslash = "\\")), "",
    "REPORT (Word + HTML):", if (!is.null(rep)) paste0("  ", normalizePath(c(rep$docx, rep$html), winslash = "\\")) else "  (not made: see the log in tab 3)",
    "  (the report folder also holds a copy of the supporting documents)", "",
    "FINAL MODEL:", paste0("  ", normalizePath(RES$final_dir, winslash = "\\"), "   (model .mdl/.mmdl, data, parameter table, decision tables)"), "",
    "Base model: ", paste0("  ", best$label), "Covariates kept:", paste0("  ", if (length(kept)) paste(unique(kept), collapse = ", ") else "none"), "",
    "OTHER FILES IN THIS FOLDER:",
    "  auto_structural_models.csv       the structural models in the order tested, tests and decisions",
    "  QC_THIS_RUN.R                    CHECK OF THIS RUN: open it in RStudio, click Source -> PASS / FAIL (no app, no engine needed)",
    "  initial_estimates.csv            every starting value and the rule it comes from; curve_stripping.csv: V2, Cl2, V3, Cl3",
    if (file.exists(file.path(rd, "transit_prefit.csv"))) "  transit_prefit.csv               Ntr, Ktr, Ka of the transit statement: values of the rule and after the pre-fit on the mean profile",
    "  auto_eta_covariate_screening.csv every ETA versus every covariate (regression / ANOVA) and the candidates",
    "  scm\\                             the covariate search (scm_log.csv = every SCM fit and p-value)",
    "  fitmodel_auto_*                  every fit (theta, omega, residuals, Overall.csv ...)",
    "  GOF_* / VPC_*                    goodness-of-fit plots and the VPC (by the categorical covariates kept)",
    "  auto_*.mdl / auto_*.mmdl         the model files (open them in the Model builder or in Pirana)"),
    file.path(rd, "READ_ME_RESULTS.txt")), silent = TRUE)
  hr("AUTOMATIC ROUTE - DONE")
  cat("Structural models :", file.path(rd, "auto_structural_models.csv"), "\n")
  cat("Base model        :", best$label, "\n")
  cat("Covariates kept   :", if (length(kept)) paste(unique(kept), collapse = ", ") else "none", "\n")
  cat("FINAL folder      :", RES$final_dir, "\n")
  if (!is.null(rep)) cat("Report            :", rep$docx, "\n                    ", rep$html, "\n")
  invisible(RES)
}

# the report of the automatic route: every model of the route in the development table (with the model it was
# compared with), the screening table, the SCM, the final model; supporting documents if given
mg_auto_report <- function(A, RES) {
  if (!exists("pkr_report", mode = "function")) source(A$pkr_file, encoding = "UTF-8", local = globalenv())
  fits <- pkr_scan(A$rd); if (!length(fits)) stop("no fit found in ", A$rd)
  tab <- pkr_table(fits, alpha = A$a_str); dirs <- tolower(vapply(fits, `[[`, "", "dir"))
  ix <- function(d) match(tolower(normalizePath(d, winslash = "/", mustWork = FALSE)), dirs)
  lad <- RES$ladder; lad_dirs <- file.path(A$rd, lad$Fit[lad$Fit != "FAILED"])
  inc <- unique(stats::na.omit(c(vapply(lad_dirs, ix, 0L), ix(RES$final))))
  tab$Include <- seq_len(nrow(tab)) %in% inc; tab$Reference <- NA_integer_; tab$Role <- ""
  for (d in names(RES$ref)) { i <- ix(d); j <- ix(RES$ref[[d]]); if (is.finite(i) && is.finite(j)) tab$Reference[i] <- j }
  fi <- ix(RES$final); bi <- ix(RES$base)
  if (is.finite(fi)) tab$Role[fi] <- "Final"; if (is.finite(bi) && !identical(bi, fi)) tab$Role[bi] <- "Base"
  tab <- pkr_recompute(tab, fits, A$a_str)
  docs <- Filter(Negate(is.null), lapply(A$docs, function(d) { x <- tryCatch(pkr_doc_read(d$path, d$name), error = function(e) NULL); if (!is.null(x)) x$role <- d$role %||% x$role; x }))
  meta <- list(author = A$author %||% Sys.getenv("USERNAME", ""), docs = lapply(A$docs, function(d) list(name = d$name, path = d$path, role = d$role)))
  if (length(docs)) { F <- pkr_doc_fields(docs); for (k in c("title", "drug", "study", "intro", "objectives", "design", "plan")) if (!is.null(F[[k]])) meta[[k]] <- F[[k]] }
  for (k in c("title", "drug", "study")) if (nzchar(A[[k]] %||% "")) meta[[k]] <- A[[k]]
  # the automatic routes of the other responses: a title that says what was modelled (not "pharmacokinetic")
  tl <- c(cat = "Population analysis of a categorical score", count = "Population analysis of count data", markov = "Population continuous-time Markov analysis",
          tte = "Population time-to-event analysis", pkpd = "Population pharmacokinetic-pharmacodynamic analysis",
          list = "Population analysis of the pharmacokinetics and the responses", chain = "Population analysis of the pharmacokinetics and the responses")
  if (!nzchar(A$title %||% "") && isTRUE(RES$what %in% names(tl)))
    meta$title <- paste0(tl[[RES$what]], if (nzchar(meta$drug %||% "")) paste0(" of ", meta$drug) else "", if (nzchar(meta$study %||% "")) paste0(" - study ", meta$study) else "")
  meta$auto <- list(ladder = RES$ladder, screen = RES$screen, a_str = A$a_str, a_eta = A$a_eta, afwd = A$afwd, abwd = A$abwd, strata = RES$strata)
  pkr_report(tab, fits, meta, roots = A$rd, out_dir = file.path(A$rd, paste0("REPORT_", format(Sys.time(), "%Y%m%d_%H%M%S"))), alpha = A$a_str)
}
#<<< QC piece G06
