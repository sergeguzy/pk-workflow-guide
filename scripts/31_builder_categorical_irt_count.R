###############################################################################################
#  QC STEP 31 - Model builder: categorical, item response and count responses
#
#  Does:      Writes the probability model of ordered categories, of questionnaire items
#             and of counts.
#  Input:     The settings of the response
#  Output:    PML code of the response
#  Check:     The formula of each distribution and drug effect
#
#  Source:    06_shiny_app/model_graph.R (copied word for word; do not edit here)
#
#  Functions: mg_cat, mg_cat_names, mg_cat_effect, mg_cat_default_logits, mg_cat_logits,
#             mg_cat_pml, mg_add_cat, mg_cat_map, mg_cat_recode, mg_add_tte_severity,
#             mg_sev_bad_rows, mg_irt, mg_has_irt, mg_irt_items, mg_irt_pn, mg_irt_dnames,
#             mg_irt_expr, mg_irt_set_pars, mg_add_irt, mg_drop_irt, mg_irt_set_d,
#             mg_irt_check, isTRUE_v, mg_cnt, mg_has_count, mg_cnt_names, mg_cnt_factors,
#             mg_cnt_default_hazard, mg_cnt_hazard, mg_cnt_pml, mg_add_count, mg_drop_count
###############################################################################################

#>>> QC piece G02: lines 216-503 of model_graph.R
mg_cat <- function(m) { x <- m$cat; if (is.null(x) || !is.data.frame(x)) return(mg_empty()$cat)
  if (!"logits" %in% names(x)) x$logits <- rep("", nrow(x)); x$logits[is.na(x$logits)] <- ""     # models saved before the logit windows
  if (!"form" %in% names(x)) x$form <- rep("multi", nrow(x)); x$form[is.na(x$form) | !x$form %in% c("multi", "LL")] <- "multi"
  if (!"given" %in% names(x)) x$given <- rep("", nrow(x)); x$given[is.na(x$given)] <- ""
  x[x$obs %in% m$obs$name[m$obs$err == "cat"], , drop = FALSE] }
# parameter / variable names of categorical response i (suffix _<base> when there are several categorical responses)
mg_cat_names <- function(m, o) { C <- mg_cat(m); k <- match(o, C$obs); K <- C$nlev[k] - 1L
  sfx <- if (nrow(C) > 1L) paste0("_", sub("Obs$", "", o)) else ""
  sh <- c("d", "e", "f", "g", "h", "j", "k", "l", "m", "n", "o"); sh <- if (K - 1L > length(sh)) paste0("s", seq_len(K - 1L)) else sh[seq_len(max(K - 1L, 0L))]
  list(K = K, a = paste0("a", sfx), b = paste0(if (identical(C$eff[k], "latent")) "DE" else "b", sfx), ec50 = paste0("ec50", sfx),
       kin = paste0("Kin", sfx), sh = paste0(sh, sfx), ft = paste0("ft", sfx), gam = paste0("gam", sfx), eff = C$eff[k]) }
# drug-effect shapes of a categorical response (logit scale; X = the exposure):
#   emax      b * X / (X + ec50), b of any sign        emax_inc / emax_dec: + / - b * X / (X + ec50), b > 0
#   hill_inc / hill_dec: + / - b * X^gam / (X^gam + ec50^gam), b > 0, gam > 0 (sigmoid Emax)
#   linear    b * X        latent  b * (1 - X) (latent indirect response)        expr  X        none  no drug effect
MG_CAT_EFF <- c("Emax, either direction" = "emax", "Emax: the drug raises the score" = "emax_inc", "Emax: the drug lowers the score (inhibition)" = "emax_dec",
                "Sigmoid Emax (Hill): raises the score" = "hill_inc", "Sigmoid Emax (Hill): lowers the score" = "hill_dec", "Linear" = "linear", "No drug effect" = "none")
# the PML of a categorical response: multi(obs, ilogit, logit P(>=1), ..., logit P(=K)), one cumulative logit per level above 0
# DEFAULT (saturable effect of the plasma exposure, b of any sign):
#   logit P(level = K)   = a + b*C/(C + ec50)
#   logit P(level >= K-1) = a + b*C/(C + ec50) + d          d > 0
#   logit P(level >= K-2) = a + b*C/(C + ec50) + d + e      e > 0 ...  (every added shift > 0: the cumulative logits stay ordered)
# the user may rewrite each logit (Responses tab, one window per level): m$cat$logits
mg_cat_effect <- function(N, drv) { X <- if (grepl("^[A-Za-z_][A-Za-z0-9_]*$", drv)) drv else sprintf("(%s)", drv)
  hl <- function(sg) sprintf("%s%s * %s^%s / (%s^%s + %s^%s)", sg, N$b, X, N$gam, X, N$gam, N$ec50, N$gam)
  switch(N$eff, emax = , emax_inc = sprintf("%s * %s / (%s + %s)", N$b, X, X, N$ec50), emax_dec = sprintf("-%s * %s / (%s + %s)", N$b, X, X, N$ec50),
         hill_inc = hl(""), hill_dec = hl("-"), linear = sprintf("%s * %s", N$b, X),
         latent = sprintf("%s * (1 - %s)", N$b, X), expr = X, none = "", X) }
mg_cat_default_logits <- function(m, o, drv) { N <- mg_cat_names(m, o); K <- N$K; ft <- mg_cat_effect(N, drv)
  vapply(seq_len(K), function(k) paste0(N$a, if (startsWith(ft, "-")) paste0(" - ", substring(ft, 2)) else if (nzchar(ft)) paste0(" + ", ft) else "",
                                       if (k < K) paste0(" + ", paste(N$sh[seq_len(K - k)], collapse = " + ")) else ""), "") }
mg_cat_logits <- function(m, o, drv) { C <- mg_cat(m); k <- match(o, C$obs); K <- C$nlev[k] - 1L
  u <- if (!is.na(k) && nzchar(C$logits[k] %||% "")) trimws(strsplit(C$logits[k], "|", fixed = TRUE)[[1]]) else character(0)
  if (length(u) == K && all(nzchar(u))) u else mg_cat_default_logits(m, o, drv) }
# form "LL": the same likelihood written out (P_k = P(obs >= k) = ilogit(logit k); P(obs = 0) = 1 - P_1,
# P(obs = k) = P_k - P_k+1, P(obs = K) = P_K) and simulate = {u = unif(); obs = (u < P_1) + ... + (u < P_K)}
# (engine-checked 2026-12-08 on a 3-level dataset: same -2LL as multi())
mg_cat_pml <- function(m, o, drv) { lg <- mg_cat_logits(m, o, drv); K <- length(lg)
  C <- mg_cat(m); k0 <- match(o, C$obs); form <- if (is.na(k0)) "multi" else C$form[k0]
  P <- paste0("P", seq_len(K), "_", o); u <- paste0("u_", o)
  pr <- c(sprintf("(%s == 0) * (1 - %s)", o, P[1]),
          if (K > 1) vapply(seq_len(K - 1L), function(k) sprintf("(%s == %d) * (%s - %s)", o, k, P[k], P[k + 1L]), ""),
          sprintf("(%s == %d) * %s", o, K, P[K]))
  ll <- c(vapply(seq_len(K), function(k) sprintf("\t%s = ilogit(%s)          # P(%s >= %d)", P[k], lg[k], o, k), ""),
          sprintf("\treal(%s)", u),
          sprintf("\tLL(%s, log(%s),", o, paste(pr, collapse = " + ")),
          sprintf("\t   simulate = {%s = unif()", u),
          sprintf("\t               %s = %s})", o, paste(sprintf("(%s < %s)", u, P), collapse = " + ")))
  list(expr = lg, logits = lg, form = form, multi = sprintf("multi(%s, ilogit, %s)", o, paste(lg, collapse = ", ")), ll = ll, known = c(P, u)) }
# add a categorical response: levels = the distinct values of the data column (sorted); default starting values
# logits = NULL (default) or the K cumulative logits in multi() order (P(>=1) ... P(=K)); new names in them become parameters (> 0 by default)
mg_add_cat <- function(m, name, driver, levels, eff = "emax", logits = NULL, form = "multi", given = "") {
  if (!form %in% c("multi", "LL")) stop("form must be multi or LL", call. = FALSE)
  lv <- sort(unique(suppressWarnings(as.numeric(levels)))); lv <- lv[is.finite(lv)]
  if (length(logits) && length(logits) != length(lv) - 1L) stop(sprintf("%d levels need %d cumulative logits", length(lv), length(lv) - 1L), call. = FALSE)
  m$obs <- rbind(m$obs, mg_df(name = name, pred = driver, err = "cat", sd = NA_real_, psd = NA_real_))
  m$cat <- rbind(mg_cat(m)[mg_cat(m)$obs != name, , drop = FALSE],
                 mg_df(obs = name, nlev = length(lv), eff = eff, levels = paste(lv, collapse = ","), logits = paste(trimws(logits), collapse = " | "), form = form, given = given %||% ""))
  N <- mg_cat_names(m, name)
  if (eff == "latent") {   # deck Part 4: dR/dt = Kin*(1 - X/(X + ec50)) - Kin*R, R(0) = 1 (kout = Kin), ft = DE*(1 - R)
    Rn <- "R"; k <- 1L; while (Rn %in% c(m$cmts$name, m$defs$name, m$obs$name)) { k <- k + 1L; Rn <- paste0("R", k) }
    X <- if (grepl("^[A-Za-z_][A-Za-z0-9_]*$", driver)) driver else sprintf("(%s)", driver)
    m <- mg_add_cmt(m, Rn, "amount", init = "1")
    m <- mg_add_flow(m, "", Rn, "expr", expr = sprintf("%s * (1 - %s/(%s + %s))", N$kin, X, X, N$ec50))
    m <- mg_add_flow(m, Rn, "elim", "expr", expr = sprintf("%s * %s", N$kin, Rn))
    m$obs$pred[m$obs$name == name] <- Rn }
  m <- mg_set_par(m, N$a, value = 0, lower = -Inf, eta = FALSE)
  if (eff %in% c("emax", "linear", "latent")) m <- mg_set_par(m, N$b, value = 1, lower = -Inf, eta = FALSE)
  if (eff %in% c("emax_inc", "emax_dec", "hill_inc", "hill_dec")) m <- mg_set_par(m, N$b, value = 1, lower = 0, eta = FALSE)    # Emax = 1 to start
  if (eff %in% c("emax", "latent", "emax_inc", "emax_dec", "hill_inc", "hill_dec")) m <- mg_set_par(m, N$ec50, value = 1, lower = 0, eta = FALSE)
  if (eff %in% c("hill_inc", "hill_dec")) m <- mg_set_par(m, N$gam, value = 1, lower = 0, eta = FALSE)
  if (eff == "latent") m <- mg_set_par(m, N$kin, value = 0.05, lower = 0, eta = FALSE)
  for (s in N$sh) m <- mg_set_par(m, s, value = 1, lower = 0, eta = FALSE)
  m }
# data value <-> code of multi() (0, 1, 2 ...)
mg_cat_map <- function(m, o) { C <- mg_cat(m); k <- match(o, C$obs); if (is.na(k)) return(NULL)
  lv <- suppressWarnings(as.numeric(strsplit(C$levels[k], ",")[[1]])); data.frame(original = lv, code = seq_along(lv) - 1L) }
mg_cat_recode <- function(x, map) { v <- suppressWarnings(as.numeric(as.character(x))); out <- map$code[match(v, map$original)]
  out[is.na(v)] <- NA; out }
# SEVERITY of each event (graded event): a categorical response observed only on the event rows of time-to-event response ev,
# i.e. P(level | event). Default: logit P(highest) = a + drug effect + time trend bt * t (+ shifts), random effect on a;
# link = TRUE: random effects on the hazard h0 and on a in one block (frequent events <-> severe events, covariance estimated)
mg_add_tte_severity <- function(m, name, event, driver, levels, eff = "none", time_trend = TRUE, link = TRUE) {
  if (!event %in% m$obs$name[m$obs$err == "tte"]) stop("add the time-to-event response first", call. = FALSE)
  m <- mg_add_cat(m, name, driver, levels, eff = eff, given = event)
  N <- mg_cat_names(m, name); bt <- paste0("bt", sub("^a", "", N$a))
  if (time_trend) { lg <- mg_cat_default_logits(m, name, driver)
    lg <- sub(paste0("^", N$a), paste0(N$a, " + ", bt, " * t"), lg)
    m$cat$logits[m$cat$obs == name] <- paste(lg, collapse = " | ")
    m <- mg_set_par(m, bt, value = 0, lower = -Inf, eta = FALSE) }
  m <- mg_set_par(m, N$a, eta = TRUE, omega = 0.1)
  if (link) { h0 <- mg_tte_names(m, event)$h0
    m <- mg_set_par(m, h0, eta = TRUE, omega = 0.1)
    ob <- m$oblk %||% mg_empty()$oblk; b <- max(c(0L, suppressWarnings(as.integer(ob$block))), na.rm = TRUE) + 1L
    ob <- ob[!ob$par %in% c(h0, N$a), , drop = FALSE]; m$oblk <- rbind(ob, mg_df(par = c(h0, N$a), block = c(b, b))) }
  m }
# rows where a severity is given but there is no event (they should be missing): count, for the data check
mg_sev_bad_rows <- function(sev, ev) { s <- suppressWarnings(as.numeric(as.character(sev))); e <- suppressWarnings(as.numeric(as.character(ev)))
  sum(is.finite(s) & !(is.finite(e) & e == 1)) }

# ---- ITEM RESPONSE THEORY (IRT) --------------------------------------------------------------------------------
# The categorical response algorithm extended to several items driven by latent disease progressions:
#   ONE function (default): all the items share D = Dint + time term * drug factor
#   SEVERAL functions (e.g. Parkinson: motor items on D1, non-motor items on D2): each item is mapped to ONE of D1, D2 ...,
#   each Dk with its own form and parameters D1int, D1slope, D1T50, D1EC50, D1Emax / D2int ... (prefix = the name of Dk)
#   item j: multi(itemj, ilogit, ...) with the cumulative logits  a_j + b_j*Dk (+ d_j, + e_j ...)   (mg_add_cat, eff "linear")
# Between-subject variability ONLY in the D's: <D>int additive eta, <D>slope (and <D>EC50) log-normal etas; the items have no eta.
# <D>int (0) and <D>slope (0.1) are FROZEN for EVERY function: they set the location and the unit of that D
# (a_j + b_j*D = (a_j + b_j*c) + (b_j*s)*(D - c)/s, so D and its items cannot all be estimated); their omegas are estimated.
# time: linear  slope*t | emax  slope*t/(T50 + t) | exp  exp(slope*t) - 1 | expr (your own time term, any parameter names)
# drug: none | slope  time term * (1 - X/(X + EC50))  (the drug slows the progression, deck) | offset  - Emax*X/(X + EC50)
MG_IRT_TIME <- c("Linear: Dint + Dslope*t" = "linear", "Saturating: Dint + Dslope*t/(DT50 + t)" = "emax",
                 "Exponential: Dint + exp(Dslope*t) - 1" = "exp", "Your own time term" = "expr")
MG_IRT_DRUG <- c("No drug effect" = "none", "Drug slows the progression: time term x (1 - X/(X + DEC50))" = "slope",
                 "Drug offset: - DEmax*X/(X + DEC50)" = "offset")
MG_IRT_MAXD <- 6L                                       # at most 6 disease-progression functions
# m$irt: ONE ROW PER FUNCTION (D, its form, its items)
mg_irt <- function(m) { x <- m$irt; if (is.null(x) || !is.data.frame(x) || !nrow(x)) return(mg_df(D = character(0), time = character(0), texpr = character(0), drug = character(0), drv = character(0), items = character(0)))
  x }
mg_has_irt <- function(m) nrow(mg_irt(m)) > 0
mg_irt_items <- function(m) { x <- mg_irt(m); if (!nrow(x)) character(0) else intersect(unlist(lapply(x$items, mg_csv)), m$obs$name[m$obs$err == "cat"]) }
# the parameter names of a function: prefix = its name (D -> Dint, Dslope, DT50, DEC50, DEmax; D2 -> D2int, D2slope ...)
mg_irt_pn <- function(D = "D") stats::setNames(paste0(D, c("int", "slope", "T50", "EC50", "Emax")), c("int", "slope", "T50", "EC50", "Emax"))
# the names of K functions: one = D (as before), several = D1, D2 ...
mg_irt_dnames <- function(K, D = "D") if (K <= 1L) D else paste0(D, seq_len(K))
mg_irt_expr <- function(time = "linear", drug = "none", drv = "C", texpr = "", D = "D") { P <- mg_irt_pn(D)
  X <- if (grepl("^[A-Za-z_][A-Za-z0-9_]*$", drv)) drv else sprintf("(%s)", drv)
  tt <- switch(time, linear = sprintf("%s * t", P[["slope"]]), emax = sprintf("%s * t / (%s + t)", P[["slope"]], P[["T50"]]),
               exp = sprintf("(exp(%s * t) - 1)", P[["slope"]]),
               expr = if (nzchar(trimws(texpr))) sprintf("(%s)", trimws(texpr)) else sprintf("%s * t", P[["slope"]]), stop("unknown time term ", time, call. = FALSE))
  switch(drug, none = sprintf("%s + %s", P[["int"]], tt),
         slope = sprintf("%s + %s * (1 - %s / (%s + %s))", P[["int"]], tt, X, X, P[["EC50"]]),
         offset = sprintf("%s + %s - %s * %s / (%s + %s)", P[["int"]], tt, P[["Emax"]], X, X, P[["EC50"]]), stop("unknown drug effect ", drug, call. = FALSE)) }
# the parameters of one function (only those its form uses; existing ones are kept when keep = TRUE)
mg_irt_set_pars <- function(m, D, time, drug, texpr, ec50, keep = FALSE) { P <- mg_irt_pn(D)
  set <- function(m, n, ...) if (keep && n %in% m$pars$name) m else mg_set_par(m, n, ...)
  m <- set(m, P[["int"]], value = 0, lower = -Inf, eta = TRUE, freeze = TRUE, omega = 0.3)
  if (time != "expr" || grepl(sprintf("\\b%s\\b", P[["slope"]]), texpr)) m <- set(m, P[["slope"]], value = 0.1, lower = if (time == "exp") -Inf else 0, eta = TRUE, freeze = TRUE, omega = 0.3)
  if (time == "emax") m <- set(m, P[["T50"]], value = 5, lower = 0, eta = FALSE, freeze = FALSE)
  if (drug != "none") m <- set(m, P[["EC50"]], value = signif(ec50, 3), lower = 0, eta = TRUE, freeze = FALSE, omega = 0.3)
  if (drug == "offset") m <- set(m, P[["Emax"]], value = 1, lower = -Inf, eta = FALSE, freeze = FALSE)
  m }
# items = data columns (the responses get their names); levels = list of the distinct values of each item column;
# ONE function: time / drug / drv / texpr / ec50 as before (D = its name).
# SEVERAL functions: funs = list of K lists(time, drug, drv, texpr, ec50) and map = for each item the number 1..K of its
# function (D1 ... DK). A function without item is an error.
mg_add_irt <- function(m, items, levels, time = "linear", drug = "none", drv = "C", texpr = "", ec50 = 1, D = "D", funs = NULL, map = NULL) {
  items <- unique(as.character(items)); if (length(items) < 1) stop("choose at least one item", call. = FALSE)
  if (!is.list(levels)) levels <- rep(list(levels), length(items)); if (length(levels) != length(items)) stop("one set of levels per item", call. = FALSE)
  for (k in seq_along(items)) if (length(unique(stats::na.omit(suppressWarnings(as.numeric(levels[[k]]))))) < 2) stop(sprintf("item %s: fewer than 2 levels", items[k]), call. = FALSE)
  if (is.null(funs)) funs <- list(list(time = time, drug = drug, drv = drv, texpr = texpr, ec50 = ec50))
  K <- length(funs); if (K < 1L || K > MG_IRT_MAXD) stop(sprintf("1 to %d disease-progression functions", MG_IRT_MAXD), call. = FALSE)
  map <- if (is.null(map)) rep(1L, length(items)) else as.integer(map)
  if (length(map) != length(items) || any(is.na(map)) || any(map < 1L | map > K)) stop(sprintf("map each item to one function 1 to %d", K), call. = FALSE)
  empty <- setdiff(seq_len(K), map); Dn <- mg_irt_dnames(K, D)
  if (length(empty)) stop(sprintf("no item mapped to %s: map at least one item to each function, or use fewer functions", paste(Dn[empty], collapse = ", ")), call. = FALSE)
  m <- mg_drop_irt(m)
  if (any(Dn %in% c(m$cmts$name, m$obs$name, items))) stop(sprintf("the name %s is already used", paste(intersect(Dn, c(m$cmts$name, m$obs$name, items)), collapse = ", ")), call. = FALSE)
  g <- function(f, k, d) { v <- f[[k]]; if (is.null(v) || (length(v) == 1L && is.na(v))) d else v }
  rows <- NULL
  for (k in seq_len(K)) { f <- funs[[k]]; tk <- g(f, "time", "linear"); dk <- g(f, "drug", "none"); xk <- g(f, "drv", "C"); ek <- g(f, "texpr", "")
    m$defs <- rbind(m$defs[m$defs$name != Dn[k], , drop = FALSE], mg_df(name = Dn[k], expr = mg_irt_expr(tk, dk, xk, ek, Dn[k])))
    rows <- rbind(rows, mg_df(D = Dn[k], time = tk, texpr = ek, drug = dk, drv = xk, items = paste(items[map == k], collapse = ","))) }
  for (k in seq_along(items)) { o <- items[k]
    if (o %in% m$obs$name) { m$obs <- m$obs[m$obs$name != o, , drop = FALSE]; m$cat <- mg_cat(m)[mg_cat(m)$obs != o, , drop = FALSE] }
    m <- mg_add_cat(m, o, Dn[map[k]], levels[[k]], eff = "linear") }
  # item parameters: the names depend on the number of categorical responses -> set them once all items are in
  for (o in items) { N <- mg_cat_names(m, o)
    m <- mg_set_par(m, N$a, value = 0, lower = -Inf, eta = FALSE, freeze = FALSE)
    m <- mg_set_par(m, N$b, value = 1, lower = -Inf, eta = FALSE, freeze = FALSE)
    for (s in N$sh) m <- mg_set_par(m, s, value = 0.2, lower = 1e-4, eta = FALSE, freeze = FALSE) }
  # each disease progression: location and unit frozen, variability estimated (deck: tvintercept 0, tvslope 0.1, omega 0.3)
  for (k in seq_len(K)) { f <- funs[[k]]
    m <- mg_irt_set_pars(m, Dn[k], g(f, "time", "linear"), g(f, "drug", "none"), g(f, "texpr", ""), g(f, "ec50", 1)) }
  m$irt <- rows
  m }
# remove the IRT layer (the items and every D); the rest of the model stays
mg_drop_irt <- function(m) { x <- mg_irt(m); if (!nrow(x)) return(m)
  it <- unlist(lapply(x$items, mg_csv)); m$obs <- m$obs[!m$obs$name %in% it, , drop = FALSE]; m$cat <- mg_cat(m)[!mg_cat(m)$obs %in% it, , drop = FALSE]
  m$defs <- m$defs[!m$defs$name %in% x$D, , drop = FALSE]; m$irt <- NULL; m }
# change only the disease progression of function k (items and their parameters kept)
mg_irt_set_d <- function(m, time = "linear", drug = "none", drv = "C", texpr = "", ec50 = 1, k = 1L) { x <- mg_irt(m); if (!nrow(x)) stop("no IRT model", call. = FALSE)
  if (k < 1L || k > nrow(x)) stop(sprintf("no disease-progression function %d", k), call. = FALSE)
  Dk <- x$D[k]; m$defs$expr[m$defs$name == Dk] <- mg_irt_expr(time, drug, drv, texpr, Dk)
  m <- mg_irt_set_pars(m, Dk, time, drug, texpr, ec50, keep = TRUE)
  m$irt$time[k] <- time; m$irt$texpr[k] <- texpr; m$irt$drug[k] <- drug; m$irt$drv[k] <- drv; m }
# checks of the IRT layer (every function)
mg_irt_check <- function(m) { x <- mg_irt(m); E <- character(0); W <- character(0); if (!nrow(x)) return(list(E = E, W = W))
  it <- mg_irt_items(m); if (!length(it)) E <- c(E, "IRT: no item left (Responses tab)")
  fr <- m$pars$name[isTRUE_v(m$pars$freeze)]
  for (k in seq_len(nrow(x))) { Dk <- x$D[k]; P <- mg_irt_pn(Dk)
    if (!Dk %in% m$defs$name) E <- c(E, sprintf("IRT: the disease progression %s is missing (Expressions tab)", Dk))
    if (!length(intersect(mg_csv(x$items[k]), it))) E <- c(E, sprintf("IRT: no item left on %s (Responses tab)", Dk))
    if (!P[["int"]] %in% fr) W <- c(W, sprintf("IRT: %s is not frozen - the location of %s is then shared with the item intercepts a_j (unfreeze only after a first fit)", P[["int"]], Dk))
    if (P[["slope"]] %in% m$pars$name && !P[["slope"]] %in% fr) W <- c(W, sprintf("IRT: %s is not frozen - the unit of %s is then shared with the item slopes b_j (unfreeze only after a first fit)", P[["slope"]], Dk))
    if (x$drug[k] != "none" && !any(m$cmts$kind == "volume") && !nzchar(x$drv[k])) E <- c(E, sprintf("IRT: a drug effect on %s needs a driver X (C of the PK model)", Dk)) }
  list(E = E, W = W) }
isTRUE_v <- function(x) !is.na(x) & x %in% TRUE
# ---- COUNT responses (Phoenix count observation) ---------------------------------------------------------------
# The HAZARD RATE h(t) (events per unit of time) is the model; the expected count of an interval = the integral of h
# since the previous count observation of the subject (the cumulative hazard, restarted at 0 after each count).
#   count statement : count(Obs, hazard [, beta = beta, power = 1] [, zprob = Zp])  - Phoenix integrates and restarts
#   LL statement    : deriv(cumhaz = hazard); LL(Obs, lpois(cumhaz, Obs) | lnegbin(cumhaz, beta, 1, Obs), doafter = {cumhaz = 0},
#                     simulate = {Obs = rpois(cumhaz) ...})  - the same likelihood written out (engine-checked: same fit)
#   negative binomial: variance = mean * (1 + alpha * mean), alpha = exp(beta) (beta -> -Inf = Poisson); power fixed at 1
#   zero-inflated    : P(extra zero) = Zp = ilogit(logitZ)
# default hazard = h0 * time factor * drug factor (X = the driver):
MG_CNT_DRUG <- c("Emax with baseline: 1 + Emax*X/(X + EC50)" = "emax", "Emax, no baseline: X/(X + EC50)" = "emax0",
                 "Inhibition: 1 - Imax*X/(X + IC50)" = "imax", "Linear: 1 + Slope*X" = "lin", "Your expression: X is the drug factor" = "expr",
                 "None (no drug effect)" = "none")
MG_CNT_TIME <- c("None" = "none", "Exponential: exp(-k*t)  (k any sign; test k = 0)" = "exp",
                 "Placebo / disease: 1 + Pmax*(1 - exp(-kpl*t))" = "plac", "Your expression" = "expr")
MG_CNT_DIST <- c("Poisson (variance = mean)" = "pois", "Negative binomial (variance > mean: beta)" = "nb",
                 "Zero-inflated Poisson (extra zeros: Zp)" = "zip", "Zero-inflated negative binomial" = "zinb")
mg_cnt <- function(m) { x <- m$cnt; if (is.null(x) || !is.data.frame(x)) return(mg_empty()$cnt)
  for (cl in names(mg_empty()$cnt)) if (!cl %in% names(x)) x[[cl]] <- rep("", nrow(x))
  for (cl in names(x)) x[[cl]][is.na(x[[cl]])] <- ""
  x[x$obs %in% m$obs$name[m$obs$err == "count"], , drop = FALSE] }
mg_has_count <- function(m) any(m$obs$err == "count")
# names of count response o (suffix _<base> when there are several count responses)
mg_cnt_names <- function(m, o) { C <- mg_cnt(m); k <- match(o, C$obs)
  sfx <- if (nrow(C) > 1L) paste0("_", sub("Obs$", "", o)) else ""
  p <- function(x) paste0(x, sfx)
  list(sfx = sfx, h0 = p("h0"), Emax = p("Emax"), EC50 = p("EC50"), Imax = p("Imax"), IC50 = p("IC50"), Slope = p("Slope"),
       k = p("k"), Pmax = p("Pmax"), kpl = p("kpl"), beta = p("beta"), logitZ = p("logitZ"), Zp = p("Zp"),
       haz = p("hazard"), cum = p("cumhaz"),
       dist = if (is.na(k)) "pois" else C$dist[k], form = if (is.na(k)) "count" else C$form[k],
       reset = is.na(k) || !identical(C$reset[k], "no"),
       drug = if (is.na(k)) "emax" else C$drug[k], time = if (is.na(k)) "none" else C$time[k], texpr = if (is.na(k)) "" else C$texpr[k]) }
mg_cnt_factors <- function(N, drv) { X <- if (grepl("^[A-Za-z_][A-Za-z0-9_]*$", drv)) drv else sprintf("(%s)", drv)
  dr <- switch(N$drug, emax = sprintf("(1 + %s * %s / (%s + %s))", N$Emax, X, X, N$EC50), emax0 = sprintf("%s / (%s + %s)", X, X, N$EC50),
               imax = sprintf("(1 - %s * %s / (%s + %s))", N$Imax, X, X, N$IC50), lin = sprintf("(1 + %s * %s)", N$Slope, X), expr = X, none = "", "")
  tf <- switch(N$time, exp = sprintf("exp(-%s * t)", N$k), plac = sprintf("(1 + %s * (1 - exp(-%s * t)))", N$Pmax, N$kpl),
               expr = if (nzchar(trimws(N$texpr))) sprintf("(%s)", trimws(N$texpr)) else "", none = "", "")
  list(drug = dr, time = tf) }
mg_cnt_default_hazard <- function(m, o, drv) { N <- mg_cnt_names(m, o); f <- mg_cnt_factors(N, drv)
  paste(c(N$h0, f$time[nzchar(f$time)], f$drug[nzchar(f$drug)]), collapse = " * ") }
mg_cnt_hazard <- function(m, o, drv) { C <- mg_cnt(m); k <- match(o, C$obs)
  if (!is.na(k) && nzchar(trimws(C$hazard[k]))) trimws(C$hazard[k]) else mg_cnt_default_hazard(m, o, drv) }
# the PML lines of count response o; expr = the expressions that hold its parameters (for mg_params)
mg_cnt_pml <- function(m, o, drv) { N <- mg_cnt_names(m, o); h <- mg_cnt_hazard(m, o, drv)
  nb <- N$dist %in% c("nb", "zinb"); zi <- N$dist %in% c("zip", "zinb")
  lab <- switch(N$dist, pois = "Poisson", nb = "negative binomial", zip = "zero-inflated Poisson", zinb = "zero-inflated negative binomial")
  head <- c(if (N$reset) c(sprintf("\t# %s: COUNT response, %s. Hazard = events per unit of time; expected count of an interval = integral of the hazard", o, lab),
                           "\t#   since the previous count observation (restarted at 0 after each count observation)")
            else c(sprintf("\t# %s: CUMULATIVE COUNT response, %s (no reset). Hazard = events per unit of time; expected count = integral of the hazard", o, lab),
                   "\t#   since time 0 (each observation = the total number of events so far; never restarted)"),
            if (nb) sprintf("\t#   negative binomial: variance = mean * (1 + exp(%s) * mean); %s -> -infinity gives back the Poisson", N$beta, N$beta),
            if (zi) sprintf("\t#   zero-inflated: probability of an extra zero %s = ilogit(%s)", N$Zp, N$logitZ),
            sprintf("\t%s = %s", N$haz, h), if (zi) sprintf("\t%s = ilogit(%s)", N$Zp, N$logitZ))
  if (N$form == "LL") {
    lp <- if (nb) sprintf("lnegbin(%s, %s, 1, %s)", N$cum, N$beta, o) else sprintf("lpois(%s, %s)", N$cum, o)
    ll <- if (zi) sprintf("log(%s * (%s == 0) + (1 - %s) * exp(%s))", N$Zp, o, N$Zp, lp) else lp
    sim <- if (nb) sprintf("rnegbin(%s, %s, 1)", N$cum, N$beta) else sprintf("rpois(%s)", N$cum)
    if (zi) sim <- sprintf("%s * (unif() > %s)", sim, N$Zp)
    lines <- c(head, sprintf("\tderiv(%s = %s)                # cumulative hazard = expected count since %s", N$cum, N$haz,
                             if (N$reset) "the last count observation" else "time 0 (no doafter reset)"),
               sprintf("\tLL(%s, %s,", o, ll), if (N$reset) sprintf("\t   doafter = {%s = 0},", N$cum), sprintf("\t   simulate = {%s = %s})", o, sim))
  } else {
    opt <- c(if (nb) sprintf("beta = %s, power = 1", N$beta), if (zi) sprintf("zprob = %s", N$Zp), if (!N$reset) "noreset")
    lines <- c(head, sprintf("\tcount(%s, %s%s)", o, N$haz, if (length(opt)) paste0(", ", paste(opt, collapse = ", ")) else ""))
  }
  list(expr = c(h, if (nb) N$beta, if (zi) N$logitZ), lines = lines, known = c(N$haz, N$cum, N$Zp)) }
# add (or replace) a count response; starting values: Parameters tab (the count EDA gives them from the rates)
mg_add_count <- function(m, name, driver, dist = "pois", form = "count", drug = "emax", time = "none", texpr = "", hazard = "", reset = TRUE) {
  if (!dist %in% MG_CNT_DIST) stop("unknown count distribution ", dist, call. = FALSE)
  if (!mg_has_count(m)) m <- mg_tte_resuffix(m, to_sfx = TRUE)     # a TTE already there: its h0, EC50 ... become h0_EVENT ... (values kept)
  if (!form %in% c("count", "LL")) stop("form must be count or LL", call. = FALSE)
  drv <- if (drug == "none" || !nzchar(trimws(driver %||% ""))) "0" else trimws(driver)
  m$obs <- rbind(m$obs[m$obs$name != name, , drop = FALSE], mg_df(name = name, pred = drv, err = "count", sd = NA_real_, psd = NA_real_))
  m$cnt <- rbind(mg_cnt(m)[mg_cnt(m)$obs != name, , drop = FALSE],
                 mg_df(obs = name, dist = dist, form = form, drug = drug, time = time, texpr = texpr %||% "", hazard = trimws(hazard %||% ""), reset = if (isFALSE(reset)) "no" else "yes"))
  N <- mg_cnt_names(m, name)
  setp <- function(mm, n, ...) if (n %in% mm$pars$name) mm else mg_set_par(mm, n, ...)     # keep values already set (update)
  m <- setp(m, N$h0, value = 1, lower = 0, eta = TRUE)
  if (drug == "emax") { m <- setp(m, N$Emax, value = 1, lower = 0, eta = FALSE); m <- setp(m, N$EC50, value = 1, lower = 0, eta = FALSE) }
  if (drug == "emax0") m <- setp(m, N$EC50, value = 1, lower = 0, eta = FALSE)
  if (drug == "imax") { m <- setp(m, N$Imax, value = 0.5, lower = 0, upper = 1, eta = FALSE); m <- setp(m, N$IC50, value = 1, lower = 0, eta = FALSE) }
  if (drug == "lin") m <- setp(m, N$Slope, value = 0.1, lower = -Inf, eta = FALSE)
  if (time == "exp") m <- setp(m, N$k, value = 0.001, lower = -Inf, eta = FALSE)
  if (time == "plac") { m <- setp(m, N$Pmax, value = 0.5, lower = 0, eta = FALSE); m <- setp(m, N$kpl, value = 0.01, lower = 0, eta = FALSE) }
  if (dist %in% c("nb", "zinb")) m <- setp(m, N$beta, value = -1, lower = -Inf, eta = FALSE)
  if (dist %in% c("zip", "zinb")) m <- setp(m, N$logitZ, value = -2, lower = -Inf, eta = FALSE)
  m }
mg_drop_count <- function(m, o) { had <- mg_has_count(m); m$obs <- m$obs[m$obs$name != o, , drop = FALSE]
  if (is.data.frame(m$cnt)) m$cnt <- m$cnt[m$cnt$obs != o, , drop = FALSE]
  if (had && !mg_has_count(m)) m <- mg_tte_resuffix(m, to_sfx = FALSE)    # last count gone: h0_EVENT ... back to h0 ... (values kept)
  m }
#<<< QC piece G02
