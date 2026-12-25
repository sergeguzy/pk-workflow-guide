###############################################################################################
#  QC STEP 33 - Model builder: from the drawing to the PML code
#
#  Does:      Finds the parameters, adds the covariate effects, checks the model and writes
#             the PML (for the fit, and for the VPC of a Markov model); saves and reads the
#             drawing in the .mdl; makes the drawing from a PML text.
#  Input:     The model description of script 30
#  Output:    Model file (.mdl)
#  Check:     The PML of a known model (function mg_pml); errors and warnings (function
#             mg_check); a drawing is made from a text only when both give the same
#             equations (function mg_same_pml)
#
#  Source:    06_shiny_app/model_graph.R (copied word for word; do not edit here)
#
#  Functions: mg_pml_gamma, mg_ranef_main, mg_cov_used, mg_add_cov, mg_add_covrel, mg_lev,
#             mg_levtag, mg_cov_model, mg_idx, mg_add_cmt, mg_add_flow, mg_add_dose,
#             mg_add_obs, mg_add_def, mg_set_par, mg_flow_pars, mg_rate, mg_ids, mg_eps,
#             mg_msd, mg_params, mg_repl_cand, mg_replaced, mg_replace_par,
#             mg_unreplace_par, mg_check, mg_pml, mg_sec_lines, mg_sec_suggest, mg_to_json,
#             mg_from_json, mg_write, mg_pml_stat, mg_pml_values, mg_pml_frame,
#             mg_same_frame, mg_put_values, mg_same_values, mg_pml_rhs, mg_same_pml,
#             withr_seed, mg_from_pml, mg_from_text, mg_read, mg_read_edited
###############################################################################################

#>>> QC piece G04: lines 916-1651 of model_graph.R
# PML expression of Gamma(1 + 1/b) (Stirling series after a shift of 5; error < 1e-8), b = a name
mg_pml_gamma <- function(b) { z <- sprintf("(1 + 1/%s)", b); w <- sprintf("(6 + 1/%s)", b)
  sprintf("exp((%1$s - 0.5)*log(%1$s) - %1$s + 0.918938533204673 + 1/(12*%1$s) - 1/(360*%1$s^3) + 1/(1260*%1$s^5) - log(%2$s*(%2$s+1)*(%2$s+2)*(%2$s+3)*(%2$s+4)))", w, z) }
# the ranef() sections of the between-subject etas: diag(...) for the parameters alone, block(...) = c(lower triangle,
# row by row: var1; cov21, var2; cov31, cov32, var3 ...) for each block of 2 or more
mg_ranef_main <- function(m, pv, fmt = function(x) format(signif(x, 6), scientific = FALSE, trim = TRUE)) {
  e <- pv$name[pv$eta]; if (!length(e)) return(character(0))
  om <- stats::setNames(pv$omega[pv$eta], e)
  bl <- stats::setNames(rep(0L, length(e)), e); ob <- m$oblk %||% mg_empty()$oblk
  k <- match(e, ob$par); bl[!is.na(k)] <- as.integer(ob$block[k[!is.na(k)]]); bl[is.na(bl)] <- 0L
  for (b in unique(bl[bl > 0])) if (sum(bl == b) < 2L) bl[bl == b] <- 0L                   # a block of one = diagonal
  oc <- m$ocov %||% mg_empty()$ocov
  cv <- function(a, b) { i <- which((oc$a == a & oc$b == b) | (oc$a == b & oc$b == a)); if (length(i) && is.finite(oc$value[i[1]])) oc$value[i[1]] else 0 }
  out <- character(0)
  d <- e[bl == 0L]; if (length(d)) out <- sprintf("diag(%s) = c(%s)", paste0("n", d, collapse = ", "), paste(vapply(om[d], fmt, ""), collapse = ", "))
  for (b in sort(unique(bl[bl > 0]))) { p <- e[bl == b]
    v <- unlist(lapply(seq_along(p), function(i) c(vapply(seq_len(i - 1L), function(j) cv(p[i], p[j]), 0), om[[p[i]]])))
    out <- c(out, sprintf("block(%s) = c(%s)", paste0("n", p, collapse = ", "), paste(vapply(v, fmt, ""), collapse = ", "))) }
  out }
MG_COVFORM <- c(power = "power: (COV/center)^d", exp = "exponential: exp(d x (COV - center))", lin = "linear: (1 + d x (COV - center))",
                expr = "your own expression", cat = "categorical: exp(d_level) per level", iov = "occasion: IOV (one eta per occasion, same variance)")
# covariates of the model used directly in an expression (flow, driver, logit, hazard ...): declared even without a covariate relation
mg_cov_used <- function(m) { cv <- (m$covs %||% mg_empty()$covs)$name; if (!length(cv)) return(character(0))
  pr <- function(o) m$obs$pred[m$obs$name == o]
  ex <- c(m$flows$expr, m$flows$factor, m$doses$lag, m$doses$bio, m$doses$dur, m$obs$pred, m$defs$expr, m$cmts$init,   # initial values: sequence { A1 = ... WT ... }
          unlist(lapply(m$obs$name[m$obs$err == "cat"], function(o) mg_cat_pml(m, o, pr(o))$expr)),
          unlist(lapply(m$obs$name[m$obs$err == "tte"], function(o) mg_tte_hazard(m, o, pr(o)))),
          unlist(lapply(m$obs$name[m$obs$err == "count"], function(o) mg_cnt_hazard(m, o, pr(o)))))
  ex <- ex[!is.na(ex) & nzchar(ex)]; if (!length(ex)) return(character(0)); intersect(cv, mg_ids(ex)) }
mg_add_cov <- function(m, name, type = "cont", center = "", levels = "", ref = "") {
  m$covs <- rbind(m$covs %||% mg_empty()$covs, mg_df(name = name, type = type, center = as.character(center), levels = levels, ref = ref)); m }
mg_add_covrel <- function(m, par, cov, form = "power", expr = "", init = 0.04) {
  m$covrel <- rbind(m$covrel %||% mg_empty()$covrel, mg_df(par = par, cov = cov, form = form, expr = expr, init = init)); m }
mg_lev <- function(x) { v <- trimws(strsplit(x %||% "", ",")[[1]]); v[nzchar(v)] }
mg_levtag <- function(l) gsub("[^A-Za-z0-9]", "", sub("^-", "m", gsub("\\.", "p", l)))           # level -> part of a name
# the covariate model: per parameter the multiplicative factors / additive terms / occasion etas, the fixed effects
# (name, init, role), the ranef sections of the occasions, the covariates to declare
mg_cov_model <- function(m, pv = mg_params(m)) {
  cv <- m$covs %||% mg_empty()$covs; cr <- m$covrel %||% mg_empty()$covrel
  out <- list(fac = list(), add = list(), iov = list(), fx = mg_df(name = character(0), value = numeric(0)), ran = character(0), decl = character(0))
  if (!nrow(cr)) return(out)
  num <- function(x, d) { v <- suppressWarnings(as.numeric(x)); if (length(v) && is.finite(v)) v else d }
  addfx <- function(n, v) if (!n %in% out$fx$name) out$fx <<- rbind(out$fx, mg_df(name = n, value = v))
  for (i in seq_len(nrow(cr))) { p <- cr$par[i]; c0 <- cr$cov[i]; k <- match(c0, cv$name); if (is.na(k) || !p %in% pv$name) next
    role <- pv$role[pv$name == p]; addit <- isTRUE(pv$eta[pv$name == p]) && (grepl("^logit|^dlogit", p) || is.na(pv$lower[pv$name == p]) || pv$lower[pv$name == p] < 0)
    ctr <- num(cv$center[k], 1); cs <- format(signif(ctr, 6), scientific = FALSE, trim = TRUE)
    f <- cr$form[i]; dn <- paste0("d", p, "d", c0)
    if (f %in% c("power", "exp", "lin")) {
      wt <- grepl("^(WT|BW|WEIGHT|BODYW|BWT|WGT)", toupper(c0))
      addfx(dn, if (f == "power" && wt) (if (role == "volume") 1 else if (role %in% c("cle", "clf", "dist", "mm")) 0.75 else 0) else 0)
      if (addit) out$add[[p]] <- c(out$add[[p]], sprintf("%s * (%s - %s)", dn, c0, cs))
      else out$fac[[p]] <- c(out$fac[[p]], switch(f, power = sprintf("(%s/%s)^%s", c0, cs, dn), exp = sprintf("exp(%s * (%s - %s))", dn, c0, cs),
                                                 lin = sprintf("(1 + %s * (%s - %s))", dn, c0, cs))) }
    else if (f == "expr") { e <- trimws(cr$expr[i]); if (!nzchar(e)) next
      newp <- setdiff(mg_ids(e), c(cv$name, pv$name, MG_RESERVED, "t")); for (n in newp) addfx(n, 0)
      if (addit) out$add[[p]] <- c(out$add[[p]], sprintf("(%s)", e)) else out$fac[[p]] <- c(out$fac[[p]], sprintf("(%s)", e)) }
    else if (f == "cat") { lv <- setdiff(mg_lev(cv$levels[k]), cv$ref[k])
      for (l in lv) { n <- paste0(dn, mg_levtag(l)); addfx(n, 0)
        if (addit) out$add[[p]] <- c(out$add[[p]], sprintf("%s * (%s == %s)", n, c0, l)) else out$fac[[p]] <- c(out$fac[[p]], sprintf("exp(%s * (%s == %s))", n, c0, l)) } }
    else if (f == "iov") { lv <- mg_lev(cv$levels[k]); if (length(lv) < 2) next
      en <- paste0("n", p, "IOV", seq_along(lv))
      out$iov[[p]] <- c(out$iov[[p]], sprintf("(%s == %s) * %s", c0, lv, en))
      out$ran <- c(out$ran, sprintf("diag(%s) = c(%s)", en[1], format(signif(num(cr$init[i], 0.04), 6), scientific = FALSE, trim = TRUE)), sprintf("same(%s)", en[-1])) }
    out$decl <- union(out$decl, c0) }
  # your values (Parameters tab / sliders) override the default initial values
  out$fx$default <- out$fx$value; out$fx$freeze <- rep(FALSE, nrow(out$fx))
  if (nrow(out$fx) && nrow(m$pars)) for (j in seq_len(nrow(out$fx))) { i <- match(out$fx$name[j], m$pars$name)
    if (!is.na(i) && is.finite(m$pars$value[i])) out$fx$value[j] <- m$pars$value[i]
    if (!is.na(i) && isTRUE(m$pars$freeze[i])) out$fx$freeze[j] <- TRUE }      # frozen effect (e.g. at 0 = base model)
  out$decl <- vapply(out$decl, function(c0) { k <- match(c0, cv$name)
    if (cv$type[k] == "cont") sprintf("\tcovariate(%s)", c0) else sprintf("\tfcovariate(%s())", c0) }, "")
  out
}

# ---- building helpers (also used by the UI) ---------------------------------------------------------
mg_idx <- function(n) if (grepl("^A[0-9]+$", n)) sub("^A", "", n) else n            # A2 -> 2, M1 -> M1
mg_add_cmt <- function(m, name, kind = "volume", vol = NULL, conc = NULL, init = "") {
  if (is.null(vol))  vol  <- if (kind != "volume") "" else if (name == "A1") "V" else paste0("V", mg_idx(name))
  if (is.null(conc)) conc <- if (kind != "volume") "" else if (name == "A1") "C" else paste0("C", mg_idx(name))
  m$cmts <- rbind(m$cmts, mg_df(name = name, kind = kind, vol = vol, conc = conc, init = init)); m }
mg_add_flow <- function(m, from, to, type, par = "", expr = "", factor = "") {
  m$flows <- rbind(m$flows, mg_df(from = from, to = to, type = type, par = par, expr = expr, factor = factor)); m }
# dur = zero-order input with an ESTIMATED duration (expression, e.g. D1); inf = duration read from the dataset column Dur
mg_add_dose <- function(m, cmt, inf = FALSE, lag = "", bio = "", clock = FALSE, col = cmt, dur = "") {
  m$doses <- rbind(m$doses, mg_df(cmt = cmt, inf = inf, lag = lag, bio = bio, clock = clock, col = col, dur = dur)); m }
mg_add_obs <- function(m, name, pred, err = "comb", sd = 0.1, psd = 0.3) {
  m$obs <- rbind(m$obs, mg_df(name = name, pred = pred, err = err, sd = sd, psd = psd)); m }
mg_add_def <- function(m, name, expr) { m$defs <- rbind(m$defs, mg_df(name = name, expr = expr)); m }
mg_set_par <- function(m, name, value = NA, eta = NA, lower = NA, upper = NA, freeze = NA, omega = NA) {
  p <- m$pars; i <- match(name, p$name)
  if (is.na(i)) { p <- rbind(p, mg_df(name = name, value = NA_real_, eta = NA, lower = NA_real_, upper = NA_real_, freeze = NA, omega = NA_real_)); i <- nrow(p) }
  if (!is.na(value)) p$value[i] <- value; if (!is.na(eta)) p$eta[i] <- eta; if (!is.na(lower)) p$lower[i] <- lower
  if (!is.na(upper)) p$upper[i] <- upper; if (!is.na(freeze)) p$freeze[i] <- freeze; if (!is.na(omega)) p$omega[i] <- omega
  m$pars <- p; m }

# ---- parameter names of the flows (Phoenix-like, unique) ---------------------------------------------
mg_flow_pars <- function(m) {
  f <- m$flows; out <- vector("list", nrow(f)); used <- character(0)
  given <- unlist(strsplit(f$par[nzchar(f$par)], "[,[:space:]]+"))
  un <- function(x) { y <- x; k <- 2L; while (y %in% c(used, given)) { y <- paste0(x, "_", k); k <- k + 1L }; used <<- c(used, y); y }
  for (i in seq_len(nrow(f))) {
    if (nzchar(f$par[i])) { out[[i]] <- trimws(strsplit(f$par[i], "[,[:space:]]+")[[1]]); next }
    a <- f$from[i]; b <- f$to[i]; ia <- mg_idx(a); ib <- if (b == "elim") "0" else mg_idx(b)
    out[[i]] <- switch(f$type[i],
      k    = un(if (grepl("^Aa", a)) paste0("Ka", sub("^Aa", "", a)) else paste0("k", ia, ib)),
      cl   = un(if (b == "elim") (if (a == "A1") "Cl" else paste0("Cl", ia)) else paste0("Clf", ib)),
      dist = un(if (a == "A1") paste0("Cl", ib) else if (b == "A1") paste0("Cl", ia) else paste0("Q", ia, ib)),
      mm   = { s <- if (b == "elim" && a == "A1") "" else paste0(ia, ib); c(un(paste0("Vmax", s)), un(paste0("Km", s))) },
      expr = character(0))
  }
  out
}
mg_rate <- function(m, i, fp = mg_flow_pars(m)) {
  f <- m$flows[i, ]; p <- fp[[i]]
  cf <- function(n) { x <- m$cmts$conc[m$cmts$name == n]; if (length(x) && nzchar(x)) x else n }   # amount-only: Michaelis-Menten on the amount
  switch(f$type, k = sprintf("%s * %s", p[1], f$from), cl = sprintf("%s * %s", p[1], cf(f$from)),
         mm = sprintf("%s * %s / (%s + %s)", p[1], cf(f$from), p[2], cf(f$from)),
         dist = sprintf("%s * (%s - %s)", p[1], cf(f$from), cf(f$to)), expr = sprintf("(%s)", f$expr))
}
mg_ids <- function(x) { x <- paste(x[nzchar(x)], collapse = " ; "); if (!nzchar(x)) return(character(0))
  x <- gsub("(?<![A-Za-z0-9_.])[0-9]*\\.?[0-9]+([eE][-+]?[0-9]+)?", " ", x, perl = TRUE)      # numbers (1e-6 is not a name 'e')
  tok <- regmatches(x, gregexpr("[A-Za-z_][A-Za-z0-9_]*\\s*\\(?", x))[[1]]
  unique(trimws(tok[!grepl("\\($", tok)])) }                       # names followed by '(' are functions
mg_eps <- function(o) paste0(sub("Obs$", "", o), "Eps")
mg_msd <- function(o) paste0(sub("Obs$", "", o), "MultStdev")

# all parameters with their settings (automatic + your settings in m$pars)
mg_params <- function(m) {
  fp <- mg_flow_pars(m); cm <- m$cmts
  role <- character(0); nm <- character(0)
  # a parameter REPLACED by an expression of the same name (Expressions tab, e.g. Cl = Cl0 * (1 + Emax*C/(EC50 + C))) is no
  # longer a structural parameter: the expression defines it; the names inside the expression become the parameters
  rep_role <- character(0)
  addp <- function(n, r) { rp <- n %in% m$defs$name; rep_role[n[rp]] <<- r; n <- n[!rp]
    new <- !n %in% nm; nm <<- c(nm, n[new]); role <<- c(role, rep(r, sum(new))) }
  for (i in seq_len(nrow(cm))) if (cm$kind[i] == "volume") addp(cm$vol[i], "volume")
  for (i in seq_along(fp)) if (length(fp[[i]])) { ty <- m$flows$type[i]
    addp(fp[[i]], switch(ty, k = if (grepl("^Ka", fp[[i]][1])) "ka" else "k", cl = if (m$flows$to[i] == "elim") "cle" else "clf",
                         dist = "dist", mm = "mm")) }
  co <- m$obs$name[m$obs$err == "cat"]; cc <- m$obs$name[m$obs$err == "count"]
  cp <- c(lapply(cc, function(o) mg_cnt_pml(m, o, m$obs$pred[m$obs$name == o])),
          lapply(m$obs$name[m$obs$err == "tte"], function(o) mg_tte_pml(m, o, m$obs$pred[m$obs$name == o])))
  known <- c(cm$name, cm$conc[nzchar(cm$conc)], m$defs$name, "t", paste0("tad_", m$doses$cmt[m$doses$clock]), m$covs$name,
             m$obs$name, mg_eps(m$obs$name), "Dur", unlist(lapply(cp, `[[`, "known")), mg_avar_names(m), mg_proc_vars(m), MG_PROC_WORDS,
             unlist(lapply(mg_mkv(m)$obs, function(o) c(mg_mkv_pml(m, o)$known, mg_mkv_pml(m, o, sim = TRUE)$known))))
  exprs <- c(unlist(lapply(mg_act_live(m)$code, mg_act_rhs)), mg_avar(m)$init, mg_proc(m)$code, m$flows$expr, m$flows$factor, m$doses$lag, m$doses$bio, m$doses$dur, m$obs$pred[!m$obs$err %in% c("count", "tte")], m$defs$expr, cm$init,
             mg_trans(m)$mtt, mg_trans(m)$ntr, mg_dly(m)$mdt, mg_dly(m)$shape,
             unlist(lapply(co, function(o) mg_cat_pml(m, o, m$obs$pred[m$obs$name == o])$expr)), unlist(lapply(cp, `[[`, "expr")))
  unk <- setdiff(mg_ids(exprs), c(known, nm, MG_RESERVED))
  # a parameter inside the expression that replaces Cl and whose name starts with Cl (Cl0, ClBase) keeps the role of Cl
  # (default eta, allometric exponent 0.75 for a clearance / 1 for a volume)
  for (r in names(rep_role)) { e <- m$defs$expr[m$defs$name == r][1]
    for (u in intersect(unk, mg_ids(e))) if (startsWith(u, r) && u != r) { addp(u, rep_role[[r]]); unk <- setdiff(unk, u) } }
  addp(unk, "custom")
  dv <- function(n, r) if (grepl("^logit|^dlogit", n)) 0 else switch(r, volume = 10, ka = 1, k = 0.1, cle = 1, clf = 1, dist = 1, mm = 1,
                                                                    custom = if (grepl("^Tlag", n)) 0.5 else 1)
  v1 <- cm$vol[cm$kind == "volume"][1]
  # default random effects: the first volume, absorption rates, elimination clearances (change them as you like)
  np <- length(nm)                      # 0 parameters (empty model): the columns stay of length 0
  p <- mg_df(name = nm, role = role, value = as.numeric(unlist(mapply(dv, nm, role, USE.NAMES = FALSE))),
             eta = role %in% c("ka", "cle") | (role == "volume" & (nm %in% v1 | (isTRUE(v1 %in% names(rep_role)) & startsWith(nm, v1 %||% "")))),
             lower = ifelse(grepl("^logit", nm), NA_real_, 0), upper = rep(NA_real_, np), freeze = rep(FALSE, np), omega = rep(0.1, np))
  if (any(p$role == "mm")) p$value[p$role == "mm" & grepl("^Vmax", p$name)] <- 10
  if (nrow(m$pars)) for (j in seq_len(nrow(m$pars))) { i <- match(m$pars$name[j], p$name); if (is.na(i)) next
    for (col in c("value", "eta", "lower", "upper", "freeze", "omega")) if (!is.na(m$pars[[col]][j])) p[[col]][i] <- m$pars[[col]][j] }
  # a bound of +-Inf (or +-1e300 after a save) = "no bound, on purpose" (NA = not set = the default)
  p$lower[!is.finite(p$lower) | abs(p$lower) >= 1e299] <- NA; p$upper[!is.finite(p$upper) | abs(p$upper) >= 1e299] <- NA
  # sequential PK/PD: the PK parameters given per subject (post hoc of the PK fit, a dataset column) are not estimated
  if (length(m$ipp)) p <- p[!p$name %in% m$ipp, , drop = FALSE]
  p
}
if (!exists("%||%")) `%||%` <- function(a, b) if (is.null(a) || !length(a) || is.na(a[1])) b else a

# ---- PARAMETER REPLACED BY AN EXPRESSION (Phoenix: connect your expression to the structural parameter) ----------------
# Rule: an expression (Expressions tab) with the SAME NAME as a parameter replaces it, e.g. Cl = Cl0 * (1 + Emax*C/(EC50 + C)):
# the flow keeps "- Cl * C", stparm(Cl) is gone, Cl0 / Emax / EC50 become the parameters. Works for every parameter:
# flow parameters and volumes by name; any other parameter (Tlag, F, Ntr, PD ...) through the opts key "repl" (the names
# replaced with the button, so the builder can still show them and put them back).
# mg_replaced(m): named character, parameter -> its expression
mg_repl_cand <- function(m) { fp <- mg_flow_pars(m); unique(c(m$cmts$vol[m$cmts$kind == "volume" & nzchar(m$cmts$vol)], unlist(fp), mg_csv(mg_opt(m, "repl")))) }
mg_replaced <- function(m) { if (!nrow(m$defs)) return(stats::setNames(character(0), character(0)))
  r <- intersect(m$defs$name, mg_repl_cand(m)); stats::setNames(m$defs$expr[match(r, m$defs$name)], r) }
# replace parameter p by the expression expr (default "p0": p0 takes the value, bounds, eta and omega of p, so the fit starts
# where it was); covariate relations of p move to the base parameter; the omega block / covariances of p move too
mg_replace_par <- function(m, p, expr = NULL) {
  pv <- mg_params(m); k <- match(p, pv$name); if (is.na(k)) stop(sprintf("%s is not a parameter of the model", p), call. = FALSE)
  base <- b0 <- paste0(p, if (grepl("[0-9]$", p)) "_0" else "0"); j <- 1L            # Cl -> Cl0, k12 -> k12_0
  while (base %in% c(pv$name, m$defs$name, m$cmts$name, m$cmts$conc, m$obs$name)) { j <- j + 1L; base <- paste0(b0, "_", j) }   # name taken: Cl0_2 ...
  e <- trimws(expr %||% ""); if (!nzchar(e)) e <- base
  if (p %in% mg_ids(e)) stop(sprintf("the expression of %s cannot use %s itself (use %s for its base value)", p, p, base), call. = FALSE)
  if (inherits(tryCatch(parse(text = e), error = function(x) x), "error")) stop(sprintf("not a valid expression: %s", e), call. = FALSE)
  m$defs <- rbind(m$defs[m$defs$name != p, , drop = FALSE], mg_df(name = p, expr = e))
  m <- mg_set_opt(m, "repl", paste(unique(c(mg_csv(mg_opt(m, "repl")), p)), collapse = ","))
  m <- mg_set_par(m, p, value = pv$value[k], eta = pv$eta[k], lower = if (is.na(pv$lower[k])) -Inf else pv$lower[k],
                  upper = if (is.na(pv$upper[k])) Inf else pv$upper[k], freeze = pv$freeze[k], omega = pv$omega[k])   # kept for "back to estimated"
  if (base %in% mg_ids(e)) {
    m <- mg_set_par(m, base, value = pv$value[k], eta = pv$eta[k], lower = if (is.na(pv$lower[k])) -Inf else pv$lower[k],
                    upper = if (is.na(pv$upper[k])) Inf else pv$upper[k], freeze = pv$freeze[k], omega = pv$omega[k])
    if (!is.null(m$covrel) && nrow(m$covrel)) m$covrel$par[m$covrel$par == p] <- base
    if (!is.null(m$oblk) && nrow(m$oblk)) m$oblk$par[m$oblk$par == p] <- base
    if (!is.null(m$ocov) && nrow(m$ocov)) { m$ocov$a[m$ocov$a == p] <- base; m$ocov$b[m$ocov$b == p] <- base } }
  m }
# back to an estimated (structural) parameter: the expression is removed; the settings p had before come back
mg_unreplace_par <- function(m, p) {
  e <- m$defs$expr[m$defs$name == p][1]; m$defs <- m$defs[m$defs$name != p, , drop = FALSE]
  m <- mg_set_opt(m, "repl", paste(setdiff(mg_csv(mg_opt(m, "repl")), p), collapse = ","))
  base <- grep(sprintf("^%s_?0(_[0-9]+)?$", p), mg_ids(e), value = TRUE)[1]
  if (!is.na(base) && !base %in% mg_params(m)$name) {        # the base parameter is gone: its covariates / omega block go back to p
    if (!is.null(m$covrel) && nrow(m$covrel)) m$covrel$par[m$covrel$par == base] <- p
    if (!is.null(m$oblk) && nrow(m$oblk)) m$oblk$par[m$oblk$par == base] <- p
    if (!is.null(m$ocov) && nrow(m$ocov)) { m$ocov$a[m$ocov$a == base] <- p; m$ocov$b[m$ocov$b == base] <- p } }
  m }

# ---- checks: returns list(errors, warnings) ----------------------------------------------------------
mg_check <- function(m) {
  E <- character(0); W <- character(0); cm <- m$cmts; f <- m$flows
  okname <- function(x) grepl("^[A-Za-z_][A-Za-z0-9_]*$", x)
  allnames <- c(cm$name, cm$conc[nzchar(cm$conc)], m$obs$name, m$defs$name)
  # no PK needed: IRT in time only, or only event / count / categorical responses driven by covariates or time (e.g. graded events)
  # no PK: only discrete responses, no compartment other than the clock of a time-free score (Tclock, automatic categorical route)
  nopk <- (mg_has_irt(m) && all(mg_irt(m)$drug == "none")) || (all(grepl("^Tclock", cm$name)) && nrow(m$obs) > 0 && all(m$obs$err %in% c("tte", "count", "cat")))
  if (!nrow(cm) && !nopk) E <- c(E, "no compartment")
  bad <- allnames[!okname(allnames)]; if (length(bad)) E <- c(E, paste("not a valid name:", paste(bad, collapse = ", ")))
  if (any(duplicated(allnames))) E <- c(E, paste("name used twice:", paste(unique(allnames[duplicated(allnames)]), collapse = ", ")))
  if (any(allnames %in% MG_RESERVED)) E <- c(E, paste("reserved name:", paste(intersect(allnames, MG_RESERVED), collapse = ", ")))
  vol <- cm$name[cm$kind == "volume"]
  for (i in seq_len(nrow(f))) { a <- f$from[i]; b <- f$to[i]; lab <- sprintf("flow %s -> %s", if (nzchar(a)) a else "(input)", b)
    if (nzchar(a) && !a %in% cm$name) E <- c(E, paste(lab, ": unknown compartment", a))
    if (b != "elim" && !b %in% cm$name) E <- c(E, paste(lab, ": unknown compartment", b))
    if (!nzchar(a) && f$type[i] != "expr") E <- c(E, paste(lab, ": an input term (no source compartment) needs your own rate expression"))
    if (f$type[i] %in% c("cl", "dist") && nzchar(a) && !a %in% vol) E <- c(E, paste(lab, ": a clearance / distribution flow needs a compartment WITH a volume (concentration); for an amount use a first-order rate, Michaelis-Menten or your own expression"))
    if (f$type[i] == "dist" && !b %in% vol) E <- c(E, paste(lab, ": a distribution flow links two compartments with a volume"))
    if (f$type[i] == "expr" && !nzchar(trimws(f$expr[i]))) E <- c(E, paste(lab, ": your own rate expression is empty"))
    if (nzchar(a) && a == b) E <- c(E, paste(lab, ": from and to are the same compartment")) }
  if (!nrow(m$doses) && !mg_has_markov(m) && !nopk) E <- c(E, "no dose point")
  kd <- mg_opt(m, "kind")                                    # the kind of model chosen first (Standard / Markov / Both)
  if (identical(kd, "std") && mg_has_markov(m)) E <- c(E, "the model is a Standard model but has a Markov process: choose 'Markov process' or 'Both' as the kind of model")
  if (identical(kd, "mkv") && length(ns <- setdiff(m$cmts$name, mg_mkv_states(m))))
    W <- c(W, sprintf("kind 'Markov process': %s %s not a state of the process (choose 'Both' for a standard model that drives the process)", paste(ns, collapse = ", "), if (length(ns) > 1) "are" else "is"))
  MK <- mg_mkv_check(m); E <- c(E, MK$errors); W <- c(W, MK$warnings); IR <- mg_irt_check(m); E <- c(E, IR$E); W <- c(W, IR$W); mks <- mg_mkv_states(m)
  if (!nrow(m$obs)) E <- c(E, "no response (observation)")
  for (i in seq_len(nrow(m$obs))) if (!nzchar(trimws(m$obs$pred[i])) && m$obs$err[i] != "markov" && !(m$obs$err[i] == "cat" && isTRUE(mg_cat(m)$eff[mg_cat(m)$obs == m$obs$name[i]] == "none")))
    E <- c(E, sprintf("response %s: no predicted value", m$obs$name[i]))
  CT <- mg_cat(m)
  for (o in m$obs$name[m$obs$err == "cat"]) { k <- match(o, CT$obs)
    if (is.na(k) || CT$nlev[k] < 2L) E <- c(E, sprintf("categorical response %s: its levels are unknown (choose its data column in the Responses tab)", o)) }
  CN <- mg_cnt(m)
  for (o in m$obs$name[m$obs$err == "count"]) { k <- match(o, CN$obs)
    if (is.na(k)) { E <- c(E, sprintf("count response %s: its settings are missing (add it again in the Responses tab)", o)); next }
    h <- mg_cnt_hazard(m, o, m$obs$pred[m$obs$name == o])
    if (inherits(tryCatch(parse(text = h), error = function(e) e), "error")) E <- c(E, sprintf("count response %s: the hazard is not a valid expression: %s", o, h))
    if (CN$time[k] == "expr" && !nzchar(trimws(CN$hazard[k])) && !nzchar(trimws(CN$texpr[k]))) W <- c(W, sprintf("count response %s: your time factor is empty (no time effect)", o)) }
  TT <- mg_tte(m)
  for (o in m$obs$name[m$obs$err == "tte"]) { k <- match(o, TT$obs)
    if (is.na(k)) { E <- c(E, sprintf("time-to-event response %s: its settings are missing (add it again in the Responses tab)", o)); next }
    h <- mg_tte_hazard(m, o, m$obs$pred[m$obs$name == o])
    if (inherits(tryCatch(parse(text = h), error = function(e) e), "error")) E <- c(E, sprintf("time-to-event response %s: the hazard is not a valid expression: %s", o, h))
    if (grepl("?", h, fixed = TRUE) && TT$form[k] == "LL") E <- c(E, sprintf("time-to-event response %s: no ternary ? : in the hazard of the LL form (the engine cannot compile it)", o))
    if (TT$time[k] == "expr" && !nzchar(trimws(TT$hazard[k])) && !nzchar(trimws(TT$texpr[k]))) W <- c(W, sprintf("time-to-event response %s: your time factor is empty (constant hazard)", o)) }
  OP <- mg_oopt(m)
  for (o in m$obs$name) { k <- match(o, OP$obs); if (is.na(k)) next; er <- m$obs$err[m$obs$name == o]
    if (nzchar(OP$bql[k]) && er %in% c("cat", "count", "tte", "markov")) E <- c(E, sprintf("response %s: BQL handling is for continuous responses only", o))
    if (nzchar(OP$bql[k]) && OP$bql[k] != "flag" && !isTRUE(suppressWarnings(as.numeric(OP$bql[k])) > 0))
      E <- c(E, sprintf("response %s: the fixed LLOQ must be a number > 0 (or use the BQL flag column)", o))
    if (er == "pow" && OP$powest[k] != "yes" && !is.finite(suppressWarnings(as.numeric(OP$pow[k])))) E <- c(E, sprintf("response %s: the exponent of the power error must be a number", o)) }
  # action code (dobefore / doafter)
  AX <- mg_act(m)
  for (i in seq_len(nrow(AX))) { lab <- sprintf("%s code of %s %s", if (AX$when[i] == "before") "dobefore" else "doafter", if (AX$on[i] == "dose") "dose point" else "response", AX$target[i])
    if (AX$on[i] == "obs" && AX$target[i] %in% m$obs$name[m$obs$err %in% c("cat", "count", "tte", "markov")]) { E <- c(E, paste(lab, ": only on continuous responses and dose points")); next }
    if (!(AX$target[i] %in% c(m$doses$cmt, m$obs$name))) { W <- c(W, paste(lab, ": its dose point / response no longer exists (ignored)")); next }
    for (s in trimws(unlist(strsplit(AX$code[i], ";")))) {
      if (!grepl("^[A-Za-z_][A-Za-z0-9_]*\\s*=[^=]", s)) { E <- c(E, sprintf("%s: '%s' is not an assignment (name = expression)", lab, s)); next }
      if (inherits(tryCatch(parse(text = sub("^[^=]*=", "", s)), error = function(e) e), "error")) E <- c(E, sprintf("%s: '%s' is not a valid expression", lab, s)) }
    bad <- intersect(mg_act_lhs(AX$code[i]), c(m$defs$name, cm$conc, m$obs$name, mg_params(m)$name, MG_RESERVED))
    if (length(bad)) E <- c(E, sprintf("%s: %s cannot be set here (an expression, response, parameter or reserved name); set a compartment or a new variable", lab, paste(bad, collapse = ", "))) }
  if (identical(mg_opt(m, "closed"), "yes") && nrow(cm) && nrow(m$doses)) { CF <- mg_cf(m)
    if (!CF$ok) W <- c(W, paste0(CF$why, " - written with differential equations (deriv) instead")) }
  TB <- mg_tabs(m); tv <- mg_tab_vars(m)
  for (i in seq_len(nrow(TB))) { r <- TB[i, ]; lab <- sprintf("output table %s", r$file)
    if (!grepl("^[A-Za-z0-9_.-]+\\.csv$", r$file)) E <- c(E, sprintf("%s: the file name must end in .csv (letters, digits, _ . -)", lab))
    tt <- suppressWarnings(as.numeric(mg_csv(r$times))); if (anyNA(tt)) E <- c(E, sprintf("%s: the times must be numbers", lab))
    if (!length(tt) && !length(mg_csv(r$covr)) && !length(mg_csv(r$dose)) && !length(mg_csv(r$obs)) && !identical(r$keep, "yes"))
      E <- c(E, sprintf("%s: say when the rows are written (times, covariate changes, doses, observations or one row per record)", lab))
    if (length(b <- setdiff(mg_csv(r$dose), m$doses$cmt))) W <- c(W, sprintf("%s: no dose point %s (left out)", lab, paste(b, collapse = ", ")))
    if (length(b <- setdiff(mg_csv(r$obs), m$obs$name))) W <- c(W, sprintf("%s: no response %s (left out)", lab, paste(b, collapse = ", ")))
    if (length(b <- setdiff(mg_csv(r$vars), tv))) E <- c(E, sprintf("%s: %s is not a variable of the model", lab, paste(b, collapse = ", ")))
    if (length(b <- setdiff(mg_csv(r$covr), (m$covs %||% mg_empty()$covs)$name))) E <- c(E, sprintf("%s: %s is not a declared covariate (Covariates tab)", lab, paste(b, collapse = ", ")))
    if (any(c("IRES", "Weight", "IWRES") %in% mg_csv(r$spec)) && !length(mg_csv(r$obs))) E <- c(E, sprintf("%s: IRES / Weight / IWRES need the rows at the observations (choose the responses)", lab)) }
  if (any(duplicated(TB$file))) E <- c(E, "two output tables have the same file name")
  PR <- mg_proc(m)
  for (i in seq_len(nrow(PR))) { lab <- sprintf("procedure %s", PR$name[i]); cd <- PR$code[i]
    if (!grepl("^[A-Za-z_][A-Za-z0-9_]*$", PR$name[i])) E <- c(E, sprintf("%s: the name must be letters, digits and _", lab))
    cnt <- function(ch) lengths(regmatches(cd, gregexpr(ch, cd, fixed = TRUE)))
    if (cnt("{") != cnt("}")) E <- c(E, sprintf("%s: the braces { } do not match", lab))
    if (cnt("(") != cnt(")")) E <- c(E, sprintf("%s: the parentheses ( ) do not match", lab))
    bad <- intersect(mg_proc_lhs(cd), c(m$defs$name, cm$conc, m$obs$name, mg_params(m)$name, MG_RESERVED))
    if (length(bad)) E <- c(E, sprintf("%s: %s cannot be set here (an expression, response, parameter or reserved name); set a compartment or a new variable", lab, paste(bad, collapse = ", ")))
    if (!length(mg_proc_lhs(cd))) W <- c(W, sprintf("%s: it sets nothing (no name = ... statement)", lab)) }
  if (any(duplicated(PR$name))) E <- c(E, "two procedures have the same name")
  if (length(b <- intersect(mg_proc_vars(m), c(m$covs$name)))) E <- c(E, sprintf("procedure: %s is a covariate (read from the data), it cannot be set", paste(b, collapse = ", ")))
  AV <- mg_avar(m)
  for (i in seq_len(nrow(AV))) if (inherits(tryCatch(parse(text = AV$init[i]), error = function(e) e), "error")) E <- c(E, sprintf("initial value of %s: not a valid expression", AV$name[i]))
  bd <- setdiff(m$doses$cmt, cm$name); if (length(bd)) E <- c(E, paste("dose into an unknown compartment:", paste(bd, collapse = ", ")))
  # reachability from the doses (and inputs)
  reach <- unique(c(m$doses$cmt, f$to[!nzchar(f$from)])); repeat { nw <- unique(c(reach, f$to[f$from %in% reach], f$from[f$type == "dist" & f$to %in% reach]))
    nw <- setdiff(nw, "elim"); if (length(nw) == length(reach)) break; reach <- nw }
  nr <- setdiff(cm$name, c(reach, mks)); if (length(nr)) W <- c(W, paste("nothing reaches", paste(nr, collapse = ", "), "(no dose, no flow in): it stays at its initial value"))
  used <- mg_ids(c(m$obs$pred, m$defs$expr, f$expr, mg_proc(m)$code))      # a procedure may empty it (Aa = Aa + Gb)
  for (n in setdiff(cm$name, mks)) { out <- f$from == n | (f$type == "dist" & f$to == n)
    if (!any(out) && !(n %in% used | cm$conc[cm$name == n] %in% used) ) W <- c(W, sprintf("%s has no flow out and is not used in a response: the drug accumulates there", n)) }
  # identifiability: an observed compartment WITH a volume that is never dosed -> its volume and the parameters of
  # the flows INTO it are not separately identifiable (only their ratio): fix the volume (e.g. = parent V) or the factor
  pv <- mg_params(m)
  for (i in which(cm$kind == "volume")) { n <- cm$name[i]
    if (n %in% m$doses$cmt) next
    obsd <- any(grepl(sprintf("\\b%s\\b", cm$conc[i]), m$obs$pred)) || any(grepl(sprintf("\\b%s\\b", n), m$obs$pred))
    # only a problem when the forming flow comes from a compartment that ALSO loses drug elsewhere (branching:
    # the fraction formed is unknown); depot -> central with a single way out keeps the mass (V = V/F, fine)
    src <- f$from[f$to == n & f$type != "dist" & nzchar(f$from)]
    formed <- any(vapply(src, function(s) sum(f$from == s & f$type != "dist") > 1, TRUE))
    if (obsd && formed && !isTRUE(pv$freeze[pv$name == cm$vol[i]]))
      W <- c(W, sprintf("%s is observed but never dosed: its volume %s and the flow(s) forming it are not separately identifiable (only their ratio) - freeze %s (e.g. at the parent volume) or set the fraction formed", n, cm$vol[i], cm$vol[i])) }
  # covariates
  cv <- m$covs %||% mg_empty()$covs; cr <- m$covrel %||% mg_empty()$covrel
  for (i in seq_len(nrow(cr))) { lab <- sprintf("covariate %s on %s", cr$cov[i], cr$par[i]); k <- match(cr$cov[i], cv$name)
    if (!cr$par[i] %in% pv$name) W <- c(W, paste(lab, ": the parameter no longer exists (ignored)"))
    if (is.na(k)) { E <- c(E, paste(lab, ": the covariate is not declared")); next }
    lv <- mg_lev(cv$levels[k])
    if (cr$form[i] %in% c("cat", "iov") && any(!is.finite(suppressWarnings(as.numeric(lv))))) E <- c(E, paste(lab, ": the levels must be numbers (recode the column, e.g. 0 / 1)"))
    if (cr$form[i] == "iov" && length(lv) < 2) E <- c(E, paste(lab, ": an occasion needs at least 2 levels"))
    if (cr$form[i] %in% c("power", "exp", "lin") && !is.finite(suppressWarnings(as.numeric(cv$center[k])))) W <- c(W, paste(lab, ": no center value (1 is used)")) }
  if (any(duplicated(paste(cr$par, cr$cov)))) W <- c(W, "the same covariate is put twice on a parameter")
  # parameters replaced by an expression; expressions that (through other expressions) use themselves
  RP <- mg_replaced(m)
  for (p in intersect(cr$par, names(RP))) E <- c(E, sprintf("covariate on %s: %s is replaced by an expression (%s = %s) - put the covariate on a parameter inside the expression (e.g. %s0) or write it in the expression",
                                                       p, p, p, RP[[p]], p))
  for (i in seq_len(nrow(m$defs))) { n <- m$defs$name[i]; ids <- mg_ids(m$defs$expr[i]); seen <- character(0)
    while (length(nw <- setdiff(ids, seen))) { seen <- c(seen, nw); ids <- unique(c(ids, mg_ids(m$defs$expr[m$defs$name %in% nw]))) }
    if (n %in% ids) E <- c(E, sprintf("expression %s = %s uses %s itself (directly or through another expression): a circular definition", n, m$defs$expr[i], n))
    if (inherits(tryCatch(parse(text = m$defs$expr[i]), error = function(e) e), "error")) E <- c(E, sprintf("expression %s: not a valid expression: %s", n, m$defs$expr[i])) }
  list(errors = unique(E), warnings = unique(W))
}

# ---- the PML -------------------------------------------------------------------------------------
# sim_dropout = TRUE: the SIMULATION copy (time to event: no event after the first one); the fitted model never has it
mg_pml <- function(m, name = "test", header = NULL, sim_dropout = FALSE, sim = FALSE) {
  cm <- m$cmts
  for (o in mg_mkv(m)$obs) { X <- mg_mkv_of(m, o); k <- match(X$states, cm$name)      # Markov: 1 in the start state, 0 elsewhere
    cm$init[k[!is.na(k)]] <- (if (identical(X$start, "obs")) sprintf("(%s == %s)", X$cov, X$codes)        # start = the state observed at the first record (conditional likelihood)
                              else ifelse(X$codes == X$start, "1", "0"))[!is.na(k)] }; f <- m$flows; fp <- mg_flow_pars(m); pv <- mg_params(m)
  fmt <- function(x) format(signif(x, 6), scientific = FALSE, trim = TRUE)
  terms <- stats::setNames(vector("list", nrow(cm)), cm$name)
  add <- function(n, s) terms[[n]] <<- c(terms[[n]], s)
  desc <- character(0)
  for (i in seq_len(nrow(f))) { a <- f$from[i]; b <- f$to[i]; r <- mg_rate(m, i, fp)
    fac <- trimws(f$factor[i]); arr <- if (nzchar(fac) && f$type[i] != "dist") sprintf("%s * %s", fac, r) else r
    if (nzchar(a)) add(a, paste("-", r)); if (b != "elim") add(b, paste("+", arr))
    desc <- c(desc, sprintf("\t#   %s -> %s : %s%s", if (nzchar(a)) a else "(input)", if (b == "elim") "elimination" else b,
                            switch(f$type[i], k = "first-order rate", cl = "clearance", mm = "Michaelis-Menten", dist = "distribution, both ways", expr = paste("rate =", f$expr[i])),
                            if (nzchar(fac) && f$type[i] != "dist") paste0(" (arrives x ", fac, ")") else "")) }
  tr <- mg_trans(m); dy <- mg_dly(m)
  der <- vapply(cm$name, function(n) { t <- terms[[n]]; t <- if (length(t)) sub("^\\+ ", "", paste(t, collapse = " ")) else "0"
    k <- match(n, tr$cmt); kd <- match(n, dy$cmt)
    if (!is.na(k)) sprintf("\ttransit(%s, %s, %s, max = 50, out = %s)       # dose -> %s + 1 transit stages (mean transit time %s) -> %s",
                           n, tr$mtt[k], tr$ntr[k], t, tr$ntr[k], tr$mtt[k], n)
    else if (!is.na(kd)) sprintf("\tdelayInfCpt(%s, %s, %s%s, dist = %s)       # the dose into %s arrives after a %s delay (mean %s)",
                                 n, dy$mdt[kd], dy$shape[kd], if (identical(t, "0")) "" else paste(", out =", t), dy$dist[kd], n, dy$dist[kd], dy$mdt[kd])
    else sprintf("\tderiv(%s = %s)", n, t) }, "")
  if (identical(mg_opt(m, "closed"), "yes")) { CF <- mg_cf(m)            # closed form: the PK deriv() replaced by one cfMicro()
    if (CF$ok) { k <- match(CF$central, names(der)); pk <- c(CF$central, CF$periph, CF$depot)
      der <- c(der[seq_len(k - 1L)][!names(der)[seq_len(k - 1L)] %in% pk], CF$line, der[-seq_len(k)][!names(der)[-seq_len(k)] %in% pk]) } }
  # IRT in time only (no compartment): the engine defines the model time t only in a model with a differential equation
  if (!length(der) && mg_has_irt(m)) der <- "\tderiv(Dtime = 1)                  # no compartment: one differential equation makes the model time t available"
  clk <- m$doses$cmt[m$doses$clock]
  AL <- mg_act_live(m); acode <- function(on, tg, w) { k <- which(AL$on == on & AL$target == tg & AL$when == w); if (length(k)) AL$code[k[1]] else "" }
  # dobefore / doafter options of a dose point or an observe(): ", dobefore = {...}, doafter = {...}" ("" when none)
  aopt <- function(on, tg, extra_after = "") { b <- acode(on, tg, "before"); a <- paste(c(extra_after[nzchar(extra_after)], acode(on, tg, "after")[nzchar(acode(on, tg, "after"))]), collapse = "; ")
    c(if (nzchar(b)) sprintf("dobefore = {%s}", b), if (nzchar(a)) sprintf("doafter = {%s}", a)) }
  dose <- vapply(seq_len(nrow(m$doses)), function(i) { d <- m$doses[i, ]
    o <- c(if (nzchar(d$lag)) sprintf("tlag = (%s)", d$lag), if (nzchar(d$bio)) sprintf("bioavail = (%s)", d$bio),
           if (nzchar(d$dur %||% "")) sprintf("duration = (%s)", d$dur) else if (isTRUE(d$inf)) "duration = (Dur)",
           aopt("dose", d$cmt, if (isTRUE(d$clock)) sprintf("tad_%s = 0", d$cmt) else ""))
    if (length(o)) sprintf("\tdosepoint(%s, %s)", d$cmt, paste(o, collapse = ", ")) else sprintf("\tdosepoint(%s)", d$cmt) }, "")
  # combined error: sigma() = SD of the epsilon of THAT observe() (engine-checked with several responses:
  # same -2LL as the explicit form), so the standard form works for any number of responses
  errl <- unlist(lapply(seq_len(nrow(m$obs)), function(i) { o <- m$obs[i, ]; e <- mg_eps(o$name); P <- o$pred
    pp <- if (grepl("^[A-Za-z_][A-Za-z0-9_]*$", P)) P else sprintf("(%s)", P)
    if (o$err == "cat") { cp <- mg_cat_pml(m, o$name, P); mp <- mg_cat_map(m, o$name); K <- nrow(mp) - 1L
      lab <- function(k) if (k == K) sprintf("P(%s = %s)", o$name, mp$original[k + 1L]) else sprintf("P(%s >= %s)", o$name, mp$original[k + 1L])
      return(c(sprintf("\t# %s: ordered categorical, %d levels coded 0 ... %d (data %s); no residual error",
                       o$name, nrow(mp), K, paste(sprintf("%s -> %d", mp$original, mp$code), collapse = ", ")),
               vapply(rev(seq_len(K)), function(k) sprintf("\t#   logit %s = %s", lab(k), cp$logits[k]), ""),
               { gv <- mg_cat(m)$given[match(o$name, mg_cat(m)$obs)]; if (length(gv) && !is.na(gv) && nzchar(gv)) c(
                 sprintf("\t#   SEVERITY of each event of %s: %s is observed only on the event rows (%s = 1), so this is", gv, o$name, gv),
                 sprintf("\t#   P(%s = level | event). Joint likelihood = time to event x severity given the event (no Markov assumption:", o$name),
                 "\t#   the severity does not depend on the previous severity). \"No event\" is the survival part of the time to event.") },
               if (identical(cp$form, "LL")) c("\t#   LL() written out: the same likelihood as multi(), with its own simulate block", cp$ll)
               else paste0("\t", cp$multi))) }
    if (o$err == "count") return(mg_cnt_pml(m, o$name, P)$lines)
    if (o$err == "tte") return(mg_tte_pml(m, o$name, P, dropout = sim_dropout)$lines)
    if (o$err == "markov") return(mg_mkv_pml(m, o$name, sim = sim)$lines)
    op <- mg_oopt_of(m, o$name)
    # BQL (M3): observe(..., bql) with the <Obs>BQL flag column mapped, or observe(..., bql = LLOQ) for one fixed limit
    bq <- if (identical(op$bql, "flag")) ", bql" else if (nzchar(op$bql) && is.finite(suppressWarnings(as.numeric(op$bql)))) paste0(", bql = ", op$bql) else ""
    bqc <- if (identical(op$bql, "flag")) sprintf("; BQL (M3): %sBQL = 1 below the LLOQ (the LLOQ in the observation column)", o$name)
           else if (nzchar(bq)) sprintf("; BQL (M3): censored below the LLOQ %s", op$bql) else ""
    ao <- aopt("obs", o$name); if (length(ao)) { bq <- paste0(bq, ", ", paste(ao, collapse = ", ")); bqc <- paste0(bqc, "; action code at each observation") }
    pw <- if (isTRUE(op$powest == "yes")) mg_pow_name(o$name) else { v <- suppressWarnings(as.numeric(op$pow)); fmt(if (is.finite(v)) v else 1) }
    switch(o$err,
      add  = c(sprintf("\terror(%s = %s)", e, fmt(o$sd)), sprintf("\tobserve(%s = %s + %s%s)                # additive error%s", o$name, pp, e, bq, bqc)),
      prop = c(sprintf("\terror(%s = %s)", e, fmt(o$psd)), sprintf("\tobserve(%s = %s * (1 + %s)%s)          # proportional error%s", o$name, pp, e, bq, bqc)),
      log  = c(sprintf("\terror(%s = %s)", e, fmt(o$psd)), sprintf("\tobserve(%s = %s * exp(%s)%s)           # log-additive error (exponential)%s", o$name, pp, e, bq, bqc)),
      # Phoenix power error: SD = sigma x prediction^power (power 1 = proportional, 0 = additive)
      pow  = c(sprintf("\terror(%s = %s)", e, fmt(o$psd)), sprintf("\tobserve(%s = %s + %s^(%s) * %s%s)      # power error: SD = %s x prediction^%s%s", o$name, pp, pp, pw, e, bq, e, pw, bqc)),
      c(sprintf("\terror(%s = %s)                    # additive SD", e, fmt(o$sd)),
        sprintf("\tobserve(%s = %s + %s * sqrt(1 + %s^2 * (%s/sigma())^2)%s)    # additive + proportional error%s", o$name, pp, e, pp, mg_msd(o$name), bq, bqc))) }))
  comb <- m$obs$name[m$obs$err == "comb"]
  pwe <- m$obs$name[m$obs$err == "pow"]; pwe <- pwe[vapply(pwe, function(o) identical(mg_oopt_of(m, o)$powest, "yes"), TRUE)]
  pwv <- vapply(pwe, function(o) { v <- suppressWarnings(as.numeric(mg_oopt_of(m, o)$pow)); if (is.finite(v)) v else 1 }, 0)
  CV <- mg_cov_model(m, pv)
  st <- vapply(seq_len(nrow(pv)), function(i) { n <- pv$name[i]
    fa <- CV$fac[[n]]; ad <- CV$add[[n]]; io <- CV$iov[[n]]
    addit <- grepl("^logit|^dlogit", n) || is.na(pv$lower[i]) || pv$lower[i] < 0           # can be negative -> additive eta / effects
    eta <- c(if (isTRUE(pv$eta[i])) paste0("n", n), io)
    if (addit && (isTRUE(pv$eta[i]) || length(ad) || length(io)))
      sprintf("\tstparm(%s = %s)", n, paste(c(paste0("tv", n), ad, eta), collapse = " + "))
    else sprintf("\tstparm(%s = %s)", n, paste(c(paste0("tv", n), fa, if (length(eta)) sprintf("exp(%s)", paste(eta, collapse = " + "))), collapse = " * ")) }, "")
  fx <- vapply(seq_len(nrow(pv)), function(i) { n <- pv$name[i]
    b <- function(x) if (is.na(x)) "" else fmt(x)
    sprintf("\tfixef(tv%s%s = c(%s, %s, %s))", n, if (isTRUE(pv$freeze[i])) "(freeze)" else "", b(pv$lower[i]), fmt(pv$value[i]), b(pv$upper[i])) }, "")
  eta <- pv$name[pv$eta]
  init <- cm$name[nzchar(cm$init)]
  c(sprintf("%s(){", name), header,
    "\t# drawn in the Model builder of the PK workflow app",
    sprintf("\t# compartments: %s", paste(sprintf("%s (%s)", cm$name, ifelse(cm$kind == "volume", paste("volume", cm$vol), "amount")), collapse = ", ")),
    if (length(desc)) c("\t# flows:", desc),
    sprintf("\t# responses: %s", paste(sprintf("%s = %s", m$obs$name, ifelse(m$obs$err == "cat", paste0("categorical (driver ", m$obs$pred, ")"),
                                                                            ifelse(m$obs$err == "count", paste0("count (driver ", m$obs$pred, ")"),
                                                                            ifelse(m$obs$err == "tte", paste0("time to event (driver ", m$obs$pred, ")"),
                                                                            ifelse(m$obs$err == "markov", "continuous-time Markov process", m$obs$pred))))), collapse = ", ")),
    if (sim && mg_has_markov(m)) "\t# SIMULATION version of the model (Markov: the states are drawn, not read from the data)",
    {dc <- m$doses[nzchar(m$doses$col) & m$doses$col != m$doses$cmt, , drop = FALSE]      # read by step 3 for the ##MAP
     if (nrow(dc)) sprintf("\t# dosecol %s = %s", dc$cmt, dc$col)},
    {cfp <- if (identical(mg_opt(m, "closed"), "yes")) { CF <- mg_cf(m); if (CF$ok) CF$periph } else character(0)   # closed form: no peripheral amounts
     vapply(which(cm$kind == "volume" & !cm$name %in% cfp), function(i) sprintf("\t%s = %s / %s", cm$conc[i], cm$name[i], cm$vol[i]), "")},
    if (nrow(m$defs)) { rpn <- names(mg_replaced(m))
      sprintf("\t%s = %s%s", m$defs$name, m$defs$expr, ifelse(m$defs$name %in% rpn, sprintf("                  # replaces the structural parameter %s", m$defs$name), "")) },
    if (length(clk)) sprintf("\tderiv(tad_%s = 1)                 # time since the last dose reached %s", clk, clk),
    der,
    {av <- mg_avar(m); av <- av[av$name %in% mg_avar_names(m), , drop = FALSE]
     if (nrow(av)) sprintf("\treal(%s)                  # variables set by the dobefore / doafter code", paste(av$name, collapse = ", "))},
    {sv <- mg_mkv_seen(m); if (length(sv)) sprintf("\treal(%s)                  # Markov: 0 before the first visit of the subject, 1 after it", paste(sv, collapse = ", "))},
    {av <- mg_avar(m); av <- av[av$name %in% mg_avar_names(m), , drop = FALSE]; sv <- mg_mkv_seen(m)
     if (length(init) || nrow(av)) c("\tsequence {", if (length(sv)) sprintf("\t\t%s = 0                  # no visit yet", sv), if (length(init)) sprintf("\t\t%s = %s                  # initial value", init, cm$init[match(init, cm$name)]),
                                     if (nrow(av)) sprintf("\t\t%s = %s                  # initial value (action variable)", av$name, av$init), "\t}")},
    {prv_ <- mg_proc_vars(m); if (length(prv_)) sprintf("\treal(%s)                  # variables set by the procedure blocks", paste(prv_, collapse = ", "))},
    {prc_ <- mg_proc(m); unlist(lapply(seq_len(nrow(prc_)), function(i) c(sprintf("\t# procedure %s (runs from time 0 for each subject; sleep() waits)", prc_$name[i]),
      "\tsequence {", paste0("\t\t", unlist(strsplit(prc_$code[i], "\n"))), "\t}")))},
    dose,
    if (any(m$doses$inf & !nzchar(m$doses$dur))) "\tcovariate(Dur)                      # infusion duration",
    if (length(CV$decl)) unname(CV$decl),
    {uc <- setdiff(mg_cov_used(m), mg_ids(unname(CV$decl)))       # a covariate used directly in an expression (hazard, logit, driver ...)
     if (length(uc)) vapply(uc, function(c0) if (identical(m$covs$type[match(c0, m$covs$name)], "cont")) sprintf("\tcovariate(%s)", c0)
                                              else sprintf("\tfcovariate(%s())", c0), "")},
    {tc <- setdiff(unique(unlist(lapply(mg_tabs(m)$covr, mg_csv))), mg_ids(unname(CV$decl)))     # a covariate only listed in an output table
     if (length(tc)) sprintf("\tcovariate(%s)                  # for the output table (rows when it changes)", tc)},
    if (length(m$ipp)) sprintf("\tcovariate(%s)                  # sequential PK/PD: individual %s from the PK fit (post hoc)", m$ipp, m$ipp),
    errl, st,
    if (length(comb)) sprintf("\tstparm(%s = tv%s)", mg_msd(comb), mg_msd(comb)),
    if (length(pwe)) sprintf("\tstparm(%s = tv%s)", mg_pow_name(pwe), mg_pow_name(pwe)),
    fx,
    if (nrow(CV$fx)) sprintf("\tfixef(%s%s = c(, %s, ))                # covariate effect%s", CV$fx$name, ifelse(CV$fx$freeze, "(freeze)", ""),
                             vapply(CV$fx$value, fmt, ""), ifelse(CV$fx$freeze, " (FROZEN)", "")),
    if (length(comb)) sprintf("\tfixef(tv%s = c(, %s, ))           # proportional SD of %s", mg_msd(comb), vapply(m$obs$psd[m$obs$err == "comb"], fmt, ""), comb),
    if (length(pwe)) sprintf("\tfixef(tv%s = c(0, %s, ))           # exponent of the power error of %s", mg_pow_name(pwe), vapply(pwv, fmt, ""), pwe),
    if (length(eta) || length(CV$ran)) sprintf("\tranef(%s)", paste(c(mg_ranef_main(m, pv, fmt), CV$ran), collapse = ", ")),
    if (!sim) mg_sec_lines(m, c(fx, if (nrow(CV$fx)) paste0("fixef(", CV$fx$name, " ="), if (length(comb)) paste0("fixef(tv", mg_msd(comb), " ="),
                                    if (length(pwe)) paste0("fixef(tv", mg_pow_name(pwe), " ="))),
    "}")
}
# secondary() lines of the model: only those whose names are all fixed effects of the model (a parameter removed since =
# the line is left out, with a comment)
mg_sec_lines <- function(m, fixef_lines) {
  S <- m$secs %||% mg_empty()$secs; S <- S[nzchar(S$name) & nzchar(S$expr), , drop = FALSE]; if (!nrow(S)) return(character(0))
  fe <- unique(sub("^\\s*fixef\\(\\s*([A-Za-z_][A-Za-z0-9_]*).*$", "\\1", fixef_lines))
  c("\t# secondary parameters: functions of the fixed effects (estimate and standard error after the fit, Secondary.csv)",
    vapply(seq_len(nrow(S)), function(i) { bad <- setdiff(mg_ids(S$expr[i]), c(fe, "pi"))
      if (length(bad)) sprintf("\t# secondary(%s = %s)   -- left out: %s not a fixed effect of the model", S$name[i], S$expr[i], paste(bad, collapse = ", "))
      else sprintf("\tsecondary(%s = %s)", S$name[i], S$expr[i]) }, ""))
}
# SUGGESTED secondary parameters from the structure of the model (typical values = the tv fixed effects): elimination rate
# constant and half-life (1 compartment), alpha / beta half-lives (2 compartments), Vss, AUC and (1 compartment, first-order
# absorption) Tmax and Cmax of one dose D (D = the most frequent dose of the data). Only parameters still estimated (not
# replaced by an expression) are used. Returns mg_df(name, expr).
mg_sec_suggest <- function(m, dose = NA) {
  out <- mg_empty()$secs; add <- function(n, e) out <<- rbind(out, mg_df(name = n, expr = e))
  pv <- tryCatch(mg_params(m), error = function(e) NULL); if (is.null(pv)) return(out)
  est <- pv$name[!pv$name %in% names(mg_replaced(m))]; tv <- function(p) paste0("tv", p)
  f <- m$flows; fp <- mg_flow_pars(m); cm <- m$cmts
  vol <- function(c0) { v <- cm$vol[match(c0, cm$name)]; if (length(v) && !is.na(v) && v %in% est) v else NA }
  # central = the volume compartment with the elimination (first-order rate or clearance)
  el <- which(f$to == "elim" & f$type %in% c("cl", "k") & cm$kind[match(f$from, cm$name)] == "volume")
  if (!length(el)) return(out)
  i <- el[1]; c1 <- f$from[i]; V <- vol(c1); P <- fp[[i]][1]; if (is.na(V) || !P %in% est) return(out)
  Cl <- if (f$type[i] == "cl") tv(P) else sprintf("%s * %s", tv(P), tv(V))                     # clearance
  k10 <- if (f$type[i] == "cl") sprintf("%s / %s", tv(P), tv(V)) else tv(P)
  dist <- which(f$type == "dist" & (f$from == c1 | f$to == c1))
  per <- vapply(dist, function(j) { o <- if (f$from[j] == c1) f$to[j] else f$from[j]; c(o, fp[[j]][1]) }, c("", ""))
  ok_d <- if (length(dist)) all(vapply(seq_len(ncol(per)), function(j) per[2, j] %in% est && !is.na(vol(per[1, j])), TRUE)) else TRUE
  mm <- any(f$type == "mm")
  if (!length(dist) && !mm) { add("Ke", k10); add("Thalf", sprintf("log(2) / (%s)", k10)) }
  if (length(dist) == 1L && ok_d && !mm) { Q <- tv(per[2, 1]); V2 <- tv(vol(per[1, 1]))
    S <- sprintf("(%s + %s / %s + %s / %s)", k10, Q, tv(V), Q, V2); P2 <- sprintf("(%s) * %s / %s", k10, Q, V2)
    add("Thalf_alpha", sprintf("log(2) / (0.5 * (%s + sqrt(%s^2 - 4 * %s)))", S, S, P2))
    add("Thalf_beta",  sprintf("log(2) / (0.5 * (%s - sqrt(%s^2 - 4 * %s)))", S, S, P2)) }
  if (length(dist) && ok_d) add("Vss", paste(c(tv(V), vapply(per[1, ], function(c0) tv(vol(c0)), "")), collapse = " + "))
  if (mm) return(out)
  if (is.finite(dose) && dose > 0) { D <- format(signif(dose, 6), scientific = FALSE, trim = TRUE); tag <- gsub("\\.", "p", D)
    add(paste0("AUC_", tag), sprintf("%s / (%s)", D, Cl))
    ka <- which(f$type == "k" & f$to == c1 & cm$kind[match(f$from, cm$name)] == "amount")
    if (!length(dist) && length(ka) && fp[[ka[1]]][1] %in% est) { Ka <- tv(fp[[ka[1]]][1]); ke <- sprintf("(%s)", k10)
      tm <- sprintf("(log(%s / %s) / (%s - %s))", Ka, ke, Ka, ke)
      add("Tmax", tm)
      add(paste0("Cmax_", tag), sprintf("%s / %s * %s / (%s - %s) * (exp(-%s * %s) - exp(-%s * %s))", D, tv(V), Ka, Ka, ke, ke, tm, Ka, tm)) } }
  out
}

# ---- save / open: the drawn model travels INSIDE the .mdl as one comment line (# mg_model {json}) ----------
mg_to_json <- function(m, pos = NULL) {
  if (nrow(m$pars)) { m$pars$lower[is.infinite(m$pars$lower)] <- -1e300; m$pars$upper[is.infinite(m$pars$upper)] <- 1e300 }
  as.character(jsonlite::toJSON(list(v = 1L, cmts = m$cmts, flows = m$flows, doses = m$doses, obs = m$obs, defs = m$defs, secs = m$secs %||% mg_empty()$secs,
                                     pars = m$pars, covs = m$covs %||% mg_empty()$covs, covrel = m$covrel %||% mg_empty()$covrel,
                                     oblk = m$oblk %||% mg_empty()$oblk, ocov = m$ocov %||% mg_empty()$ocov, trans = mg_trans(m), dly = mg_dly(m), cat = mg_cat(m), cnt = mg_cnt(m), tte = mg_tte(m), oopt = mg_oopt(m),
                                     act = mg_act(m), avar = mg_avar(m), proc = mg_proc(m), tabs = mg_tabs(m), opts = m$opts %||% mg_empty()$opts, mkv = mg_mkv(m), irt = mg_irt(m), pos = pos),
                                dataframe = "columns", na = "null", digits = NA)) }
mg_from_json <- function(s) {
  x <- jsonlite::fromJSON(s, simplifyVector = TRUE); m <- mg_empty()
  for (part in names(m)) { tm <- m[[part]]; d <- x[[part]]
    if (is.null(d) || !length(d) || all(lengths(d) == 0)) next
    n <- max(lengths(d)); out <- tm[rep(NA_integer_, n), , drop = FALSE]; rownames(out) <- NULL
    for (col in names(tm)) { v <- d[[col]]; if (is.null(v) || !length(v)) v <- rep(NA, n)
      v <- unlist(lapply(v, function(z) if (is.null(z)) NA else z))
      out[[col]] <- switch(class(tm[[col]])[1], character = ifelse(is.na(v), "", as.character(v)), numeric = suppressWarnings(as.numeric(v)),
                           logical = as.logical(v), v) }
    m[[part]] <- out }
  pos <- if (!is.null(x$pos) && length(x$pos$name)) mg_df(name = as.character(x$pos$name), x = as.numeric(x$pos$x), y = as.numeric(x$pos$y)) else NULL
  list(model = m, pos = pos)
}
mg_write <- function(m, file, pos = NULL, name = "test")
  writeLines(mg_pml(m, name, header = paste0("\t# mg_model ", mg_to_json(m, pos))), file)

# ---- FROM THE PML TEXT BACK TO THE DRAWING -------------------------------------------------------------
# Used when a model has no drawing (written by step 3) or when its text was edited: the statements are read (deriv, dosepoint,
# observe, name = expression, stparm, fixef, ranef diag, covariate, transit, secondary, sequence) and the drawing is made.
# It is used ONLY when the PML written from that drawing is the same model: every differential equation, dose option, initial
# value, parameter and observation is computed at 3 random points with both texts, and the values are compared (mg_same_pml).
# Anything else stops with the reason (a categorical response written by hand, a covariate in a stparm, a block of omegas ...).
mg_pml_stat <- function(txt) { l <- unlist(strsplit(paste(txt, collapse = "\n"), "\n", fixed = TRUE)); l <- trimws(sub("#.*$", "", l)); l <- l[nzchar(l)]
  o <- character(0); cur <- ""; dep <- function(x) lengths(regmatches(x, gregexpr("(", x, fixed = TRUE))) - lengths(regmatches(x, gregexpr(")", x, fixed = TRUE)))
  for (x in l) { cur <- trimws(paste(cur, x)); if (dep(cur) <= 0) { o <- c(o, cur); cur <- "" } }          # a statement on several lines = one
  c(o, if (nzchar(cur)) cur) }
# the numbers of a PML text: fixef (value, lower, upper), error SD, omegas of the diagonal ranef
mg_pml_values <- function(txt) { s <- mg_pml_stat(txt); num <- function(x) suppressWarnings(as.numeric(trimws(x)))
  fx <- NULL; er <- numeric(0); om <- numeric(0)
  pf <- "^fixef\\(\\s*(\\w+)\\s*(\\(\\s*freeze\\s*\\))?\\s*=\\s*c\\(([^,()]*),([^,()]*),([^,()]*)\\)\\s*\\)$"
  for (x in grep(pf, s, value = TRUE, perl = TRUE)) { m <- regmatches(x, regexec(pf, x, perl = TRUE))[[1]]
    fx <- rbind(fx, mg_df(name = m[2], value = num(m[5]), lower = num(m[4]), upper = num(m[6]), freeze = nzchar(m[3]))) }
  pe <- "^error\\(\\s*(\\w+)\\s*=\\s*([-0-9.eE+]+)\\s*\\)$"
  for (x in grep(pe, s, value = TRUE, perl = TRUE)) { m <- regmatches(x, regexec(pe, x, perl = TRUE))[[1]]; er[m[2]] <- num(m[3]) }
  for (x in grep("^ranef\\(", s, value = TRUE)) for (y in regmatches(x, gregexpr("diag\\([^()]*\\)\\s*=\\s*c\\([^()]*\\)", x))[[1]]) {
    n <- trimws(strsplit(sub("^diag\\(([^()]*)\\).*$", "\\1", y), ",")[[1]]); v <- num(strsplit(sub("^.*c\\(([^()]*)\\)$", "\\1", y), ",")[[1]])
    if (length(n) == length(v)) om[n] <- v }
  list(fx = if (is.null(fx)) mg_df(name = character(0), value = numeric(0), lower = numeric(0), upper = numeric(0), freeze = logical(0)) else fx, er = er, om = om) }
# the text without its numbers of fixef / error / omega diagonal: equal for two texts = the same model, other values
mg_pml_frame <- function(txt) { s <- gsub("\\s+", "", mg_pml_stat(txt)); s <- sub("^\\w+\\(\\)\\{$", "test(){", s)
  s <- sub("^(fixef\\(\\w+)(\\(freeze\\))?=.*$", "\\1)", s); s <- sub("^(error\\(\\w+)=[-0-9.eE+]+\\)$", "\\1)", s)
  k <- startsWith(s, "ranef("); s[k] <- gsub("(diag\\([^()]*\\))=c\\([^()]*\\)", "\\1", s[k]); sort(s) }
mg_same_frame <- function(a, b) identical(mg_pml_frame(a), mg_pml_frame(b))
# the values of a text into the model m (same parameter names)
mg_put_values <- function(m, txt, lower0 = character(0)) { V <- mg_pml_values(txt); pv <- mg_params(m); cfx <- mg_cov_model(m, pv)$fx$name
  for (i in seq_len(nrow(V$fx))) { n <- V$fx$name[i]; b <- sub("^tv", "", n); v <- V$fx$value[i]; if (!is.finite(v)) next
    if (n %in% cfx) m <- mg_set_par(m, n, value = v)
    else if (length(o <- which(mg_msd(m$obs$name) == b))) m$obs$psd[o] <- v
    else if (length(o <- which(mg_pow_name(m$obs$name) == b))) m <- mg_set_oopt(m, m$obs$name[o], pow = v)
    else if (b %in% pv$name) { lo <- V$fx$lower[i]; up <- V$fx$upper[i]; if (is.na(lo)) lo <- if (b %in% lower0) 0 else -Inf
      m <- mg_set_par(m, b, value = v, lower = lo, upper = if (is.na(up)) Inf else up, freeze = V$fx$freeze[i]) } }
  for (n in names(V$er)) if (length(o <- which(mg_eps(m$obs$name) == n))) { if (m$obs$err[o] %in% c("prop", "log", "pow")) m$obs$psd[o] <- V$er[[n]] else m$obs$sd[o] <- V$er[[n]] }
  for (n in names(V$om)) if (sub("^n", "", n) %in% pv$name) m <- mg_set_par(m, sub("^n", "", n), omega = V$om[[n]])
  m }
mg_same_values <- function(a, b, tol = 1e-4) { A <- mg_pml_values(a); B <- mg_pml_values(b)
  eq <- function(x, y) setequal(names(x), names(y)) && all(abs(x - y[names(x)]) <= tol * pmax(abs(x), 1e-12) | (is.na(x) & is.na(y[names(x)])))
  fr <- function(z) z$fx$name[z$fx$freeze]
  eq(stats::setNames(A$fx$value, A$fx$name), stats::setNames(B$fx$value, B$fx$name)) && eq(A$er, B$er) && eq(A$om, B$om) && setequal(fr(A), fr(B)) }
# the right-hand sides of a text, by kind, for the comparison
mg_pml_rhs <- function(txt) { s <- mg_pml_stat(txt); R <- list(); D <- list(); sq <- FALSE; put <- function(k, e) R[[k]] <<- e
  args <- function(x) { x <- sub("^\\w+\\((.*)\\)$", "\\1", x); ch <- strsplit(x, "")[[1]]; d <- cumsum((ch %in% c("(", "{")) - (ch %in% c(")", "}")))
    cut <- which(ch == "," & d == 0); trimws(substring(x, c(1, cut + 1), c(cut - 1, nchar(x)))) }
  rhs <- function(x) trimws(sub("^[^=]*=", "", x)); lhs <- function(x) trimws(sub("=.*$", "", x))
  for (x in s) {
    if (grepl("^\\w+\\s*\\(\\s*\\)\\s*\\{$", x)) next
    if (grepl("^sequence\\s*\\{", x)) { x <- trimws(sub("^sequence\\s*\\{", "", x)); sq <- TRUE; if (!nzchar(x)) next }
    if (x == "}") { sq <- FALSE; next }
    if (sq) { cl <- grepl("\\}$", x); for (y in trimws(strsplit(sub("\\}$", "", x), ";")[[1]])) if (nzchar(y)) put(paste("init", lhs(y)), rhs(y)); if (cl) sq <- FALSE; next }
    f <- if (grepl("^\\w+\\s*\\(.*\\)$", x) && !grepl("^\\w+\\s*=", x)) sub("^(\\w+).*$", "\\1", x) else "="
    if (f == "=") { if (!grepl("^\\w+\\s*=[^=]", x)) stop("not understood: ", x, call. = FALSE); D[[lhs(x)]] <- rhs(x); next }
    a <- args(x)
    if (f == "deriv") put(paste("deriv", lhs(a[1])), rhs(a[1]))
    else if (f %in% c("dosepoint", "dosepoint1")) { put(paste("dose", a[1]), "1"); for (y in a[-1]) put(paste("dose", a[1], lhs(y)), rhs(y)) }
    else if (f == "transit") { put(paste("transit mtt", a[1]), a[2]); put(paste("transit ntr", a[1]), a[3]); for (y in a[-(1:3)]) put(paste("transit", a[1], lhs(y)), rhs(y)) }
    else if (f == "delayInfCpt") { put(paste("delay mdt", a[1]), a[2]); put(paste("delay shape", a[1]), a[3])
      for (y in a[-(1:3)]) put(paste("delay", a[1], lhs(y)), if (identical(lhs(y), "dist")) "1" else rhs(y))
      put(paste("delay dist", a[1]), { dd <- a[-(1:3)][startsWith(a[-(1:3)], "dist")]; if (length(dd)) rhs(dd[1]) else "Gamma" }) }
    else if (f == "observe") { put(paste("observe", lhs(a[1])), rhs(a[1])); for (y in a[-1]) put(paste("observe", lhs(a[1]), y), "1") }
    else if (f == "stparm") put(paste("stparm", lhs(a[1])), rhs(a[1]))
    else if (f == "secondary") put(paste("secondary", lhs(a[1])), rhs(a[1]))
    else if (f %in% c("covariate", "fcovariate")) for (y in a) put(paste("cov", sub("\\(.*$", "", y)), "1")
    else if (!f %in% c("fixef", "error", "ranef")) stop(sprintf("the statement %s() is not drawn", f), call. = FALSE)
    if (f == "ranef" && grepl("block|same", x)) stop("a block of omegas is not read from the text", call. = FALSE) }
  list(R = R, D = D) }
mg_same_pml <- function(a, b) { A <- mg_pml_rhs(a); B <- mg_pml_rhs(b)
  # a covariate declared but used nowhere (a VPC stratum) and the proportional error with a tiny constant are not differences
  ids <- function(X) mg_ids(c(unlist(X$R), unlist(X$D)))
  drop <- function(X) { k <- names(X$R); X$R[!(startsWith(k, "cov ") & !sub("^cov ", "", k) %in% ids(X))] }
  RA <- drop(A); RB <- drop(B); if (!setequal(names(RA), names(RB))) return(sprintf("different statements: %s", paste(c(setdiff(names(RA), names(RB)), setdiff(names(RB), names(RA))), collapse = ", ")))
  nms <- setdiff(unique(c(ids(A), ids(B), "t")), union(names(A$D), names(B$D)))
  for (seed in 1:3) { v <- withr_seed(seed, stats::setNames(as.list(stats::runif(length(nms), 0.2, 2)), nms))
    val <- function(X, e) { en <- list2env(c(v, list(ilogit = stats::plogis, logit = stats::qlogis, sigma = function() 0.37, unif = function() 0.5)), parent = baseenv())
      for (n in names(X$D)) local({ q <- parse(text = X$D[[n]])[[1]]; delayedAssign(n, eval(q, en), assign.env = en) })
      if (grepl("^\\{", e)) { for (q in as.list(parse(text = gsub(";", "\n", sub("\\}\\s*$", "", sub("^\\{", "", e)))))) eval(q, en); return(sum(vapply(q[-1], function(z) if (is.name(z)) nchar(as.character(z)) * eval(z, en) else 0, 0))) }
      as.numeric(eval(parse(text = e)[[1]], en)) }
    for (k in names(RA)) { x <- tryCatch(val(A, RA[[k]]), error = function(e) NA); y <- tryCatch(val(B, RB[[k]]), error = function(e) NA)
      if (length(x) != 1L || length(y) != 1L || !is.finite(x) || !is.finite(y) || abs(x - y) > 1e-7 * max(1, abs(x))) return(paste("not the same:", k)) } }
  TRUE }
# a value computed with a fixed random seed, the user's own random numbers untouched
withr_seed <- function(seed, expr) { old <- get0(".Random.seed", globalenv(), inherits = FALSE); set.seed(seed)
  on.exit(if (is.null(old)) suppressWarnings(rm(".Random.seed", envir = globalenv())) else assign(".Random.seed", old, envir = globalenv())); force(expr) }

# the drawing of a PML text (or stop with the reason). old = the model it comes from: its output tables, options and declared
# covariates are kept.
mg_from_pml <- function(txt, old = NULL) {
  no <- function(...) stop(paste0(...), call. = FALSE)
  # names the builder writes its own way: the dose clocks (tad1 -> tad_<dose point>), the residual error (<Obs>Eps, <Obs>MultStdev)
  st <- mg_pml_stat(txt); ren <- function(a, b) st <<- gsub(sprintf("(?<![A-Za-z0-9_])%s(?![A-Za-z0-9_])", a), b, st, perl = TRUE)
  for (x in grep("^dosepoint", st, value = TRUE)) { c0 <- sub("^dosepoint1?\\(\\s*(\\w+).*$", "\\1", x)
    if (grepl("doafter\\s*=\\s*\\{\\s*\\w+\\s*=\\s*0\\s*\\}", x)) { k <- sub("^.*doafter\\s*=\\s*\\{\\s*(\\w+)\\s*=\\s*0\\s*\\}.*$", "\\1", x)
      if (any(grepl(sprintf("^deriv\\(\\s*%s\\s*=\\s*1\\s*\\)$", k), st)) && k != paste0("tad_", c0)) ren(k, paste0("tad_", c0)) } }
  ob <- grep("^observe\\(", st, value = TRUE); W <- "[A-Za-z_][A-Za-z0-9_]*"
  for (x in ob) { o <- sub("^observe\\(\\s*(\\w+).*$", "\\1", x); er <- sub("^error\\(\\s*(\\w+).*$", "\\1", grep("^error\\(", st, value = TRUE))
    e <- intersect(mg_ids(sub("^[^=]*=", "", x)), er); if (length(e) != 1L) no("the residual error of ", o, " is not one of the usual forms"); if (e != mg_eps(o)) ren(e, mg_eps(o))
    ms <- regmatches(x, regexec(sprintf("(%s)\\s*/\\s*sigma\\(\\)", W), x))[[1]]
    if (length(ms) == 2L && ms[2] != mg_msd(o)) { ren(ms[2], mg_msd(o)); ren(paste0("tv", ms[2]), paste0("tv", mg_msd(o))) } }
  P <- mg_pml_rhs(st); R <- P$R; D <- P$D; of <- function(k) { n <- names(R)[startsWith(names(R), paste0(k, " "))]; stats::setNames(R[n], substring(n, nchar(k) + 2L)) }
  m <- mg_empty(); der <- of("deriv"); clk <- grepl("^tad_", names(der)); ds <- names(der)[!clk]
  tz <- of("transit"); tc <- sub("^mtt ", "", grep("^mtt ", names(tz), value = TRUE)); for (c0 in tc) der[[c0]] <- tz[[paste(c0, "out")]]
  if (any(of("transit")[grepl(" max$", names(tz))] != "50")) no("a transit statement with another max than 50")
  # distributed delays (delayInfCpt): the compartment is a state like any other; its out = the rest of its equation
  dz <- of("delay"); dc <- sub("^mdt ", "", grep("^mdt ", names(dz), value = TRUE))
  for (c0 in dc) der[[c0]] <- dz[[paste(c0, "out")]] %||% "0"
  ds <- names(der)[!grepl("^tad_", names(der))]; if (!length(ds)) no("no differential equation")
  sp <- of("stparm"); par <- names(sp)
  conc <- list(); for (n in names(D)) { r <- gsub("\\s", "", D[[n]]); g <- regmatches(r, regexec(sprintf("^(%s)/(%s)$", W, W), r))[[1]]
    if (length(g) == 3L && g[2] %in% ds && g[3] %in% c(par, names(D)) && is.null(conc[[g[2]]])) conc[[g[2]]] <- c(n, g[3]) }
  ini <- of("init"); if (length(b <- setdiff(names(ini), ds))) no("initial value of ", b[1], ", which is not a compartment")
  for (n in ds) { v <- conc[[n]]; m <- mg_add_cmt(m, n, if (is.null(v)) "amount" else "volume", vol = v[2] %||% "", conc = v[1] %||% "", init = ini[[n]] %||% "") }
  D <- D[!names(D) %in% vapply(conc, `[`, "", 1L)]; for (n in names(D)) m <- mg_add_def(m, n, D[[n]])
  # each right-hand side as a sum of signed products; - x in one compartment and + x in another = an arrow
  un <- function(e) { while (is.call(e) && identical(e[[1]], as.name("("))) e <- e[[2]]; e }
  tm <- function(e, s = 1) { e <- un(e); f <- if (is.call(e)) as.character(e[[1]])[1] else ""
    if (f %in% c("+", "-") && length(e) == 3L) return(c(tm(e[[2]], s), tm(e[[3]], if (f == "-") -s else s)))
    if (f %in% c("+", "-") && length(e) == 2L) return(tm(e[[2]], if (f == "-") -s else s))
    if (f == "*") { A <- tm(e[[2]]); B <- tm(e[[3]]); if (length(A) > 1L || length(B) > 1L || A[[1]]$s < 0 || B[[1]]$s < 0)
      return(unlist(lapply(A, function(a) lapply(B, function(b) list(s = s * a$s * b$s, e = call("*", a$e, b$e)))), recursive = FALSE)) }
    if (f == "/") { A <- tm(e[[2]]); if (length(A) > 1L || A[[1]]$s < 0) return(lapply(A, function(a) list(s = s * a$s, e = call("/", a$e, e[[3]])))) }
    list(list(s = s, e = e)) }
  fac <- function(e) { e <- un(e); if (is.call(e) && identical(e[[1]], as.name("*"))) c(fac(e[[2]]), fac(e[[3]])) else paste(deparse(e, width.cutoff = 500L), collapse = "") }
  key <- function(e) paste(sort(fac(e)), collapse = " * "); T <- NULL
  for (n in ds) { e <- tryCatch(parse(text = der[[n]])[[1]], error = function(e) no("cannot read deriv(", n, ")"))
    for (z in tm(e)) if (!identical(z$e, 0)) T <- rbind(T, mg_df(c = n, s = z$s, k = key(z$e), x = paste(fac(z$e), collapse = " * "))) }
  cn <- function(n) { v <- conc[[n]]; if (is.null(v)) n else v[1] }
  used <- rep(FALSE, NROW(T)); F <- NULL; own <- function(n, k) any(c(n, cn(n)) %in% mg_ids(k))
  for (i in seq_len(NROW(T))) { if (used[i] || T$s[i] > 0) next; j <- which(!used & T$s > 0 & T$k == T$k[i] & T$c != T$c[i])
    if (length(j) && !own(T$c[i], T$k[i]) && any(vapply(T$c[j], own, NA, k = T$k[i]))) next       # - Q * C2 in A1 belongs to A2 -> A1 (taken from the other side)
    used[c(i, j[1][length(j) > 0])] <- TRUE; F <- rbind(F, mg_df(a = T$c[i], b = if (length(j)) T$c[j[1]] else "elim", x = T$x[i], k = T$k[i])) }
  for (i in which(!used)) { if (T$s[i] < 0) F <- rbind(F, mg_df(a = T$c[i], b = "elim", x = T$x[i], k = T$k[i])) else F <- rbind(F, mg_df(a = "", b = T$c[i], x = T$x[i], k = T$k[i])) }
  cls <- function(a, x) { if (!nzchar(a)) return(list("expr", "")); ff <- strsplit(x, " * ", fixed = TRUE)[[1]]; ff <- ff[nzchar(ff)]; ok <- function(p) p %in% c(par, names(D))
    if (length(ff) == 2L) { if (a %in% ff && ok(p <- setdiff(ff, a)[1] %||% "")) return(list("k", p)); if (cn(a) != a && cn(a) %in% ff && ok(p <- setdiff(ff, cn(a))[1] %||% "")) return(list("cl", p)) }
    g <- regmatches(x, regexec(sprintf("^(%s) \\* (%s)/\\((%s) \\+ (%s)\\)$", W, W, W, W), x))[[1]]
    if (length(g) == 5L && g[3] == cn(a) && g[5] == cn(a) && ok(g[2]) && ok(g[4])) return(list("mm", paste(g[2], g[4]))); list("expr", "") }
  F$type <- ""; F$par <- ""; for (i in seq_len(NROW(F))) { z <- cls(F$a[i], F$x[i]); F$type[i] <- z[[1]]; F$par[i] <- z[[2]] }
  done <- rep(FALSE, NROW(F))
  for (i in seq_len(NROW(F))) { if (done[i]) next; j <- which(!done & F$type == "cl" & F$a == F$b[i] & F$b == F$a[i] & F$par == F$par[i]); done[i] <- TRUE
    if (F$type[i] == "cl" && length(j)) { done[j[1]] <- TRUE; m <- mg_add_flow(m, F$a[i], F$b[i], "dist", par = F$par[i]) }
    else m <- mg_add_flow(m, F$a[i], F$b[i], F$type[i], par = F$par[i], expr = if (F$type[i] == "expr") F$x[i] else "") }
  if (length(tc)) m$trans <- mg_df(cmt = tc, mtt = vapply(tc, function(c0) tz[[paste("mtt", c0)]], ""), ntr = vapply(tc, function(c0) tz[[paste("ntr", c0)]], ""))
  if (length(dc)) m$dly <- mg_df(cmt = dc, mdt = vapply(dc, function(c0) dz[[paste("mdt", c0)]], ""),
                                 shape = vapply(dc, function(c0) dz[[paste("shape", c0)]], ""),
                                 dist = vapply(dc, function(c0) dz[[paste("dist", c0)]] %||% "Gamma", ""))
  z <- of("dose"); strip <- function(x) if (is.null(x)) "" else gsub("^\\((.*)\\)$", "\\1", x)
  for (n in names(z)[!grepl(" ", names(z))]) { g <- function(o) z[[paste(n, o)]]; du <- strip(g("duration")); af <- g("doafter"); cl <- !is.null(af) && grepl(sprintf("^\\{\\s*tad_%s\\s*=\\s*0\\s*\\}$", n), af)
    if ((!is.null(af) && !cl) || !is.null(g("dobefore"))) no("action code (dobefore / doafter) at the dose point ", n)
    m <- mg_add_dose(m, n, inf = identical(du, "Dur"), lag = strip(g("tlag")), bio = strip(g("bioavail")), clock = cl, dur = if (identical(du, "Dur")) "" else du) }
  z <- of("observe"); if (!length(z)) no("no observe() statement")
  if (any(grepl(" ", names(z)))) no("an option of observe() (BQL, action code)")
  for (o in names(z)) { x <- gsub("\\s", "", z[[o]]); E <- mg_eps(o); q <- function(s) gsub("([][().^*+/$|?{}\\\\])", "\\\\\\1", s); M <- mg_msd(o); pr <- NULL; er <- ""
    if (endsWith(x, paste0("*(1+", E, ")"))) { er <- "prop"; pr <- substr(x, 1, nchar(x) - nchar(E) - 5L) }
    else if (endsWith(x, sprintf("*exp(%s)", E))) { er <- "log"; pr <- substr(x, 1, nchar(x) - nchar(E) - 6L) }
    else if (endsWith(x, paste0("+", E))) { er <- "add"; pr <- substr(x, 1, nchar(x) - nchar(E) - 1L) }
    else { p <- strsplit(x, paste0("+", E, "*sqrt("), fixed = TRUE)[[1]]; if (length(p) == 2L) { pr <- p[1]
        if (identical(p[2], sprintf("1+%s^2*(%s/sigma())^2)", pr, M))) er <- "comb"
        else if (grepl(paste0("^[0-9.eE-]+\\+", q(pr), "\\^2\\)$"), p[2]) && as.numeric(sub("\\+.*$", "", sub("([eE])\\+", "\\1", p[2]))) <= 1e-6) er <- "prop" } }
    if (!nzchar(er)) no("the residual error of ", o, " is not one of the usual forms"); pr <- gsub("^\\((.*)\\)$", "\\1", pr)
    m <- mg_add_obs(m, o, pr, er) }
  for (n in names(of("secondary"))) m$secs <- rbind(m$secs, mg_df(name = n, expr = of("secondary")[[n]]))
  cv <- setdiff(names(of("cov")), "Dur"); oc <- old$covs
  for (n in cv) { k <- match(n, oc$name); if (!is.na(k)) m$covs <- rbind(m$covs, oc[k, , drop = FALSE]) else { ct <- any(grepl(sprintf("covariate\\(\\s*%s\\s*\\(\\)", n), st)); m <- mg_add_cov(m, n, if (ct) "cat" else "cont") } }
  # stparm: P = tvP | tvP * exp(nP) | tvP + nP; V keeps a lower bound of 0 when its random effect is exponential
  pv <- mg_params(m); lo0 <- character(0)
  if (length(b <- setdiff(pv$name, par))) no("no stparm for ", paste(b, collapse = ", ")); if (length(b <- setdiff(par, c(pv$name, mg_msd(m$obs$name))))) no("a parameter used nowhere: ", paste(b, collapse = ", "))
  for (n in par) { r <- gsub("\\s", "", sp[[n]]); f <- match(r, c(paste0("tv", n), sprintf("tv%s*exp(n%s)", n, n), sprintf("tv%s+n%s", n, n)))
    if (is.na(f)) no("the parameter ", n, " = ", sp[[n]], " (a covariate or your own form)")
    if (n %in% pv$name) m <- mg_set_par(m, n, eta = f > 1L, lower = if (f == 3L) -Inf else 0); if (f == 2L) lo0 <- c(lo0, n) }
  m <- mg_put_values(m, st, lo0)
  if (!is.null(old)) { m$tabs <- mg_tabs(old); if (is.data.frame(old$opts)) m$opts <- old$opts
    for (i in seq_len(nrow(m$doses))) { k <- match(m$doses$cmt[i], old$doses$cmt); if (!is.na(k)) m$doses$col[i] <- old$doses$col[k] }
    x <- setdiff(oc$name, m$covs$name); if (length(x)) m$covs <- rbind(m$covs, oc[oc$name %in% x, , drop = FALSE]) }
  # the proof: the PML of the drawing = the text
  new <- mg_pml(m); a <- st
  for (i in which(m$obs$err == "prop")) { o <- m$obs$name[i]; pp <- m$obs$pred[i]; if (!grepl("^\\w+$", pp)) pp <- sprintf("(%s)", pp)
    a[grepl(sprintf("^observe\\(\\s*%s\\s*=", o), a)] <- sprintf("observe(%s = %s * (1 + %s))", o, pp, mg_eps(o)) }
  ok <- mg_same_pml(a, new); if (!isTRUE(ok)) no(ok); if (!mg_same_values(a, new)) no("the initial values are not the same")
  m }
# TEXT -> MODEL: only values changed -> the old drawing with the new values; else the drawing made from the text
mg_from_text <- function(txt, old = NULL) {
  if (!is.null(old)) { op <- tryCatch(mg_pml(old), error = function(e) NULL)
    if (!is.null(op) && mg_same_frame(txt, op)) { m <- mg_put_values(old, txt); if (mg_same_values(txt, mg_pml(m))) return(m) } }
  mg_from_pml(txt, old) }
#<<< QC piece G04
#>>> QC piece G16: lines 4505-4515 of model_graph.R
# <- end of the search of the starting values


mg_read <- function(file) { l <- readLines(file, warn = FALSE); j <- grep("^\\s*# mg_model ", l, value = TRUE)
  if (!length(j)) return(NULL); mg_from_json(sub("^\\s*# mg_model ", "", j[1])) }
# a model edited by hand in the builder: its text (without the marker lines) + the last graphical model saved with it
# (NULL when the file has no such graph = written outside the builder)
mg_read_edited <- function(file) { l <- readLines(file, warn = FALSE); j <- grep("^\\s*# mg_graph_before_edit ", l, value = TRUE)
  if (!length(j)) return(NULL)
  g <- tryCatch(mg_from_json(sub("^\\s*# mg_graph_before_edit ", "", j[1])), error = function(e) NULL); if (is.null(g)) return(NULL)
  list(model = g$model, pos = g$pos, text = l[!grepl("^\\s*# (mg_graph_before_edit|edited by hand in the Model builder)", l)]) }
#<<< QC piece G16
