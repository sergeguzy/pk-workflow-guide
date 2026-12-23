###############################################################################################
#  QC STEP 32 - Model builder: time-to-event and Markov responses
#
#  Does:      Writes the hazard and likelihood of events, and the continuous-time Markov
#             model with its starting values and VPC.
#  Input:     The settings of the response, the dataset for the starting values
#  Output:    PML code of the response, starting values
#  Check:     Hazard and likelihood formulas; the transitions allowed
#
#  Source:    06_shiny_app/model_graph.R (copied word for word; do not edit here)
#
#  Functions: mg_tte_resuffix, mg_tte, mg_has_tte, mg_has_hazard, mg_tte_names,
#             mg_tte_factors, mg_tte_default_hazard, mg_tte_hazard, mg_tte_ll, mg_tte_pml,
#             mg_tte_codes_ok, mg_tte_first, mg_add_tte, mg_drop_tte, mg_mkv_seen,
#             mg_mkv_start, mg_mkv, mg_has_markov, mg_mkv_cov, mg_mkv_of, mg_mkv_states,
#             mg_add_markov, mg_drop_markov, mg_add_dropout, mg_kind, mg_new_markov,
#             mg_add_state, mg_expo_factor, mg_expo_start, mg_mkv_base, mg_mkv_drug,
#             mg_mkv_drug_of, mg_mkv_pml, mg_mkv_check, mg_mkv_init, mg_mkv_extend,
#             mg_mkv_sim_run, mg_mkv_vpc_sum
###############################################################################################

#>>> QC piece G03: lines 504-905 of model_graph.R
# the TTE names get the suffix _<base> as soon as there is also a count response (so they never collide with the count's h0,
# EC50 ...): rename the TTE parameters (and the names inside your own hazard / time factor) when a single TTE response
# gains (to_sfx = TRUE) or loses (FALSE) a count response next to it; the values, bounds and random effects are kept
mg_tte_resuffix <- function(m, to_sfx = TRUE) {
  T <- mg_tte(m); if (nrow(T) != 1L) return(m)
  o <- T$obs[1]; sfx <- paste0("_", sub("Obs$", "", o))
  base <- c("h0", "Emax", "EC50", "Imax", "IC50", "Slope", "Beta", "gam", "hazard", "cumhaz")
  from <- if (to_sfx) base else paste0(base, sfx); to <- if (to_sfx) paste0(base, sfx) else base
  P <- m$pars
  if (is.data.frame(P) && nrow(P)) for (i in seq_along(from)) { k <- which(P$name == from[i]); if (!length(k)) next
    P <- P[P$name != to[i], , drop = FALSE]; P$name[P$name == from[i]] <- to[i] }
  m$pars <- P
  sub_w <- function(s) { for (i in seq_along(from)) s <- gsub(sprintf("\\b%s\\b", from[i]), to[i], s, perl = TRUE); s }
  k <- which(m$tte$obs == o); if (length(k)) { m$tte$hazard[k] <- sub_w(m$tte$hazard[k]); m$tte$texpr[k] <- sub_w(m$tte$texpr[k]) }
  m }

# ---- TIME-TO-EVENT responses (Phoenix event observation) ----------------------------------------------------------
# The HAZARD h(t) (events per unit of time) is the model; survival S = exp(- cumulative hazard).
# Event column coding (one record = the interval since the previous record of the subject, or since time 0):
#    1 = event at that time (exact)                       log h(t) - dH
#    0 = no event since the previous record (censored)    - dH
#    2 = at least one event since the previous record     log(1 - exp(- dH))          (interval censored)
#   -n = exactly n events since the previous record       n log dH - dH - log n!      (= the count likelihood)
#   dH = the cumulative hazard since the previous record.
#   event statement : event(Obs, hazard)                - Phoenix integrates the hazard and restarts after each record
#   LL statement    : deriv(cumhaz = hazard); LL(Obs, <the 4 terms with indicators>, doafter = {cumhaz = 0})
#                     (engine-checked 2026-12-08: same -2LL as event(); a ternary ? : inside LL() does NOT compile in
#                     TDL5 26.9, so the terms are written as indicator products, + (Obs != k) keeps every unused log finite)
#   dropout (stop each subject at its first event) is a SIMULATION option only: never written in the fitted model
# default hazard = h0 * time factor * drug factor (X = the driver)
MG_TTE_DRUG <- c("Emax with baseline: 1 + Emax*X/(X + EC50)" = "emax", "Inhibition: 1 - Imax*X/(X + IC50)" = "imax",
                 "Proportional hazards: exp(Beta*X)" = "expo", "Linear: 1 + Slope*X" = "lin",
                 "Your expression: X is the drug factor" = "expr", "None (no drug effect)" = "none")
MG_TTE_TIME <- c("Constant hazard (exponential survival)" = "none", "Weibull: gam*t^(gam - 1)" = "weib",
                 "Gompertz: exp(gam*t)" = "gomp", "Your expression" = "expr")
mg_tte <- function(m) { x <- m$tte; if (is.null(x) || !is.data.frame(x)) return(mg_empty()$tte)
  for (cl in names(mg_empty()$tte)) if (!cl %in% names(x)) x[[cl]] <- rep("", nrow(x))
  for (cl in names(x)) x[[cl]][is.na(x[[cl]])] <- ""
  x[x$obs %in% m$obs$name[m$obs$err == "tte"], , drop = FALSE] }
mg_has_tte <- function(m) any(m$obs$err == "tte")
# a response without residual error whose likelihood is discrete (count, time to event): Laplacian / Naive-Pooled
mg_has_hazard <- function(m) any(m$obs$err %in% c("count", "tte", "markov"))
# names of time-to-event response o: suffix _<base> when there are several TTE responses or also a count response
# (so h0, EC50, hazard, cumhaz never collide with those of the count)
mg_tte_names <- function(m, o) { T <- mg_tte(m); k <- match(o, T$obs)
  sfx <- if (nrow(T) > 1L || mg_has_count(m)) paste0("_", sub("Obs$", "", o)) else ""
  p <- function(x) paste0(x, sfx)
  list(sfx = sfx, h0 = p("h0"), Emax = p("Emax"), EC50 = p("EC50"), Imax = p("Imax"), IC50 = p("IC50"), Slope = p("Slope"),
       Beta = p("Beta"), gam = p("gam"), haz = p("hazard"), cum = p("cumhaz"),
       form = if (is.na(k)) "event" else T$form[k], drug = if (is.na(k)) "emax" else T$drug[k],
       time = if (is.na(k)) "none" else T$time[k], texpr = if (is.na(k)) "" else T$texpr[k]) }
mg_tte_factors <- function(N, drv) { X <- if (grepl("^[A-Za-z_][A-Za-z0-9_]*$", drv)) drv else sprintf("(%s)", drv)
  dr <- switch(N$drug, emax = sprintf("(1 + %s * %s / (%s + %s))", N$Emax, X, X, N$EC50),
               imax = sprintf("(1 - %s * %s / (%s + %s))", N$Imax, X, X, N$IC50), expo = sprintf("exp(%s * %s)", N$Beta, X),
               lin = sprintf("(1 + %s * %s)", N$Slope, X), expr = X, none = "", "")
  # Weibull: t + 1e-6 keeps the hazard finite at t = 0 when gam < 1
  tf <- switch(N$time, weib = sprintf("%s * (t + 1e-6)^(%s - 1)", N$gam, N$gam), gomp = sprintf("exp(%s * t)", N$gam),
               expr = if (nzchar(trimws(N$texpr))) sprintf("(%s)", trimws(N$texpr)) else "", none = "", "")
  list(drug = dr, time = tf) }
mg_tte_default_hazard <- function(m, o, drv) { N <- mg_tte_names(m, o); f <- mg_tte_factors(N, drv)
  paste(c(N$h0, f$time[nzchar(f$time)], f$drug[nzchar(f$drug)]), collapse = " * ") }
mg_tte_hazard <- function(m, o, drv) { T <- mg_tte(m); k <- match(o, T$obs)
  if (!is.na(k) && nzchar(trimws(T$hazard[k]))) trimws(T$hazard[k]) else mg_tte_default_hazard(m, o, drv) }
# the LL expression of the 4 codes (indicator products; no ternary)
mg_tte_ll <- function(o, haz, cum) sprintf(paste0("(%1$s == 1) * (log(%2$s + (%1$s != 1)) - %3$s) + (%1$s == 0) * (- %3$s)",
                                                  " + (%1$s == 2) * log(1 - exp(- %3$s) + (%1$s != 2)) + (%1$s < 0) * lpois(%3$s, (%1$s < 0) * (- %1$s))"), o, haz, cum)
# the PML lines of time-to-event response o; expr = the expressions that hold its parameters (for mg_params)
mg_tte_pml <- function(m, o, drv, dropout = FALSE) { N <- mg_tte_names(m, o); h <- mg_tte_hazard(m, o, drv)
  head <- c(sprintf("\t# %s: TIME-TO-EVENT response. Hazard = events per unit of time; survival = exp(- cumulative hazard)", o),
            sprintf("\t#   %s = 1 event at that time, 0 no event since the previous record (censored), 2 at least one event since", o),
            "\t#   the previous record (interval censored), -n exactly n events since the previous record (count likelihood)",
            sprintf("\t%s = %s", N$haz, h))
  # simulation (VPC, simulation copy): LL form = at each record u = unif(), event when u < 1 - exp(- cumhaz) = the survival
  # since the previous record fell below 1 - u, then cumhaz restarts (the records = the time grid, e.g. every hour = 1 h
  # precision); dropout (SIMULATION COPY ONLY, never in the fitted model): no event after the first one
  # (event(): the dropout option of the engine; LL(): a flag state set after the first simulated event)
  drop <- isTRUE(dropout); dn <- paste0("dropped", N$sfx); un <- paste0("u_", o)
  lines <- if (N$form == "LL")
    c(head, sprintf("\tderiv(%s = %s)                # cumulative hazard since the previous %s record", N$cum, N$haz, o),
      if (drop) sprintf("\tderiv(%s = 0)                # dropout (simulation only): 1 after the first simulated event", dn),
      sprintf("\treal(%s)", un),
      sprintf("\tLL(%s, %s,", o, mg_tte_ll(o, N$haz, N$cum)),
      sprintf("\t   doafter = {%s = 0},", N$cum),
      sprintf("\t   simulate = {%s = unif()", un),
      sprintf("\t               %s = %s(%s < 1 - exp(- %s))%s})", o, if (drop) sprintf("(%s == 0) * ", dn) else "", un, N$cum,
              if (drop) sprintf("\n\t               %s = %s + %s", dn, dn, o) else ""))
  else c(head, sprintf("\tevent(%s, %s%s)", o, N$haz, if (drop) ", dropout" else ""))
  list(expr = h, lines = lines, known = c(N$haz, N$cum, if (drop) dn, un)) }
# event column check: 0 / 1 / 2 / negative whole numbers
mg_tte_codes_ok <- function(x) { x <- x[is.finite(x)]; length(x) > 0 && all(x == round(x)) && all(x <= 2) }
# first-event data of one subject from its records (t, code): event time = the first record with a code other than 0,
# otherwise censored at the last record
mg_tte_first <- function(t, y) { w <- which(is.finite(y)); if (!length(w)) return(NULL); t <- t[w]; y <- y[w]; o <- order(t); t <- t[o]; y <- y[o]
  e <- which(y != 0); if (length(e)) c(t = t[e[1]], ev = 1) else c(t = t[length(t)], ev = 0) }
# add (or replace) a time-to-event response; h0 = the crude event rate of the data when given
mg_add_tte <- function(m, name, driver, form = "event", drug = "emax", time = "none", texpr = "", hazard = "", h0 = NULL, tmax = NULL) {
  if (!form %in% c("event", "LL")) stop("form must be event or LL", call. = FALSE)
  if (!drug %in% MG_TTE_DRUG) stop("unknown drug factor ", drug, call. = FALSE)
  if (!time %in% MG_TTE_TIME) stop("unknown time factor ", time, call. = FALSE)
  drv <- if (drug == "none" || !nzchar(trimws(driver %||% ""))) "0" else trimws(driver)
  m$obs <- rbind(m$obs[m$obs$name != name, , drop = FALSE], mg_df(name = name, pred = drv, err = "tte", sd = NA_real_, psd = NA_real_))
  m$tte <- rbind(mg_tte(m)[mg_tte(m)$obs != name, , drop = FALSE],
                 mg_df(obs = name, form = form, drug = drug, time = time, texpr = texpr %||% "", hazard = trimws(hazard %||% "")))
  N <- mg_tte_names(m, name)
  setp <- function(mm, n, ...) if (n %in% mm$pars$name) mm else mg_set_par(mm, n, ...)     # keep values already set (update)
  hv <- if (length(h0) && is.finite(h0) && h0 > 0) signif(h0, 3) else 0.01
  m <- setp(m, N$h0, value = hv, lower = 0, eta = FALSE)
  if (drug == "emax") { m <- setp(m, N$Emax, value = 1, lower = 0, eta = FALSE); m <- setp(m, N$EC50, value = 1, lower = 0, eta = FALSE) }
  if (drug == "imax") { m <- setp(m, N$Imax, value = 0.5, lower = 0, upper = 1, eta = FALSE); m <- setp(m, N$IC50, value = 1, lower = 0, eta = FALSE) }
  if (drug == "expo") m <- setp(m, N$Beta, value = 0.1, lower = -Inf, eta = FALSE)
  if (drug == "lin") m <- setp(m, N$Slope, value = 0.1, lower = -Inf, eta = FALSE)
  if (time %in% c("weib")) m <- setp(m, N$gam, value = 1, lower = 0, eta = FALSE)
  if (time %in% c("gomp")) m <- setp(m, N$gam, value = 0, lower = -Inf, eta = FALSE)
  # new names of your time factor / hazard: a rate multiplied by t (kt * t, t * kt) starts at 1 / follow-up, a time t / T50
  # at the follow-up (so the factor changes over the study, not within an hour); others 1; no random effect
  tm <- if (length(tmax) && is.finite(tmax) && tmax > 0) tmax else NULL
  ex <- paste(c(if (time == "expr") texpr, hazard), collapse = " ")
  if (nzchar(trimws(ex))) { nm <- setdiff(unique(all.vars(tryCatch(parse(text = ex), error = function(e) expression()))),
                                          c("t", drv, "C", m$pars$name, m$cmts$name, m$defs$name, m$obs$name, m$covs$name, unlist(N)))
    for (n in nm) { pat <- function(p) grepl(sprintf(p, n), ex, perl = TRUE)
      rate <- pat("\\b%1$s\\s*\\*\\s*t\\b") || pat("\\bt\\s*\\*\\s*%1$s\\b"); per <- pat("\\bt\\s*/\\s*%1$s\\b")
      v <- if (!is.null(tm) && rate) signif(1 / tm, 2) else if (!is.null(tm) && per) signif(tm, 2) else 1
      m <- setp(m, n, value = v, lower = if (rate) -Inf else 0, eta = FALSE) } }
  m }
mg_drop_tte <- function(m, o) { m$obs <- m$obs[m$obs$name != o, , drop = FALSE]
  if (is.data.frame(m$tte)) m$tte <- m$tte[m$tte$obs != o, , drop = FALSE]; m }
# ---- CONTINUOUS-TIME MARKOV processes ---------------------------------------------------------------
# The states are compartments holding the PROBABILITY of each state (they add up to 1); the flows between them are the
# transition rates (rate = k * P(from)). Each observation contributes log P(observed state), then the compartments are reset
# to the observed state (1 in it, 0 elsewhere), so the next probability is conditional on the previous observed state.
# FIT: the observed state comes from the data (covariate cov = the same column as the response).
# SIMULATION: the state is drawn (u = unif()) from the probabilities and the reset uses the DRAWN state (s_<obs>).
# START = "obs" (the state observed at the first visit): the FIRST visit of a subject only sets the state and adds nothing to the
# likelihood (seen_<obs> = 0 before it, 1 after it); the transitions count from the second visit. Without this a first visit after
# time 0 would add log P(same state from time 0 to that visit), and the rates would come out too low.
mg_mkv_seen <- function(m) unlist(lapply(mg_mkv(m)$obs, function(o) if (identical(mg_mkv_of(m, o)$start, "obs")) paste0("seen_", o)))
# the start proposed for the data (id, time, y in the order of the visits): one fixed state only when every subject is seen in it AT TIME 0
mg_mkv_start <- function(id, time, y) { k <- !duplicated(id); f <- unique(y[k]); if (length(f) == 1L && all(time[k] <= 0)) format(f, trim = TRUE) else "obs" }
mg_mkv <- function(m) { x <- m$mkv; if (is.null(x) || !is.data.frame(x)) return(mg_empty()$mkv)
  for (cl in names(mg_empty()$mkv)) if (!cl %in% names(x)) x[[cl]] <- rep("", nrow(x))
  for (cl in names(x)) x[[cl]][is.na(x[[cl]])] <- ""
  x[x$obs %in% m$obs$name[m$obs$err == "markov"], , drop = FALSE] }
mg_has_markov <- function(m) any(m$obs$err == "markov")
mg_mkv_cov <- function(o) paste0(sub("Obs$", "", o), "Now")
# the settings of Markov response o: states, codes (numbers as text), start code, copy covariate, absorbing states
mg_mkv_of <- function(m, o) { X <- mg_mkv(m); k <- match(o, X$obs); if (is.na(k)) return(NULL)
  st <- mg_csv(X$states[k]); cd <- mg_csv(X$codes[k]); f <- m$flows
  list(obs = o, states = st, codes = cd, start = if (nzchar(X$start[k])) X$start[k] else cd[1],
       cov = if (nzchar(X$cov[k])) X$cov[k] else mg_mkv_cov(o),
       absorbing = st[!vapply(st, function(s) any(f$from == s & f$to != s), TRUE)]) }
mg_mkv_states <- function(m) unique(unlist(lapply(mg_mkv(m)$obs, function(o) mg_mkv_of(m, o)$states)))
# add (or replace) a Markov response: states = compartment names, codes = their values in the data (same order)
mg_add_markov <- function(m, name, states, codes, start = NULL, cov = NULL) {
  states <- trimws(states); codes <- trimws(as.character(codes))
  if (length(states) < 2L) stop("a Markov process needs at least 2 states", call. = FALSE)
  if (length(codes) != length(states)) stop("one code per state", call. = FALSE)
  m$obs <- rbind(m$obs[m$obs$name != name, , drop = FALSE], mg_df(name = name, pred = "", err = "markov", sd = NA_real_, psd = NA_real_))
  m$mkv <- rbind(mg_mkv(m)[mg_mkv(m)$obs != name, , drop = FALSE],
                 mg_df(obs = name, states = paste(states, collapse = ","), codes = paste(codes, collapse = ","),
                       start = if (length(start) && nzchar(start)) as.character(start) else codes[1], cov = cov %||% ""))
  m }
mg_drop_markov <- function(m, o) { m$obs <- m$obs[m$obs$name != o, , drop = FALSE]
  if (is.data.frame(m$mkv)) m$mkv <- m$mkv[m$mkv$obs != o, , drop = FALSE]; m }
# DROPOUT: a new absorbing state (amount compartment) with a ONE-WAY flow (first-order rate) from each state in from;
# it becomes a state of Markov response o with its code
mg_add_dropout <- function(m, o, from, name = "Drop", code = NULL) { X <- mg_mkv_of(m, o)
  if (is.null(X)) stop("no Markov response ", o, call. = FALSE)
  if (!name %in% m$cmts$name) m <- mg_add_cmt(m, name, kind = "amount")
  for (s in from) if (!any(m$flows$from == s & m$flows$to == name)) m <- mg_add_flow(m, s, name, "k")
  cd <- code %||% as.character(max(suppressWarnings(as.numeric(X$codes)), na.rm = TRUE) + 1)
  if (!name %in% X$states) m <- mg_add_markov(m, o, c(X$states, name), c(X$codes, cd), X$start, X$cov)
  m }
# ---- KIND OF MODEL (chosen first in the builder): "std" = compartments and flows (PK, PD ...); "mkv" = a continuous-time Markov
# process only (states + transition rates); "both" = a standard model that drives a Markov process (e.g. C in a transition rate).
# Same drawing, different algorithm: the Markov states are probabilities, reset to the observed state after each observation
# (fit) or to the drawn state (simulation). Stored in opts "kind"; without it, derived from the model.
MG_KINDS <- c("Standard model: compartments and flows (PK, PD, turnover ...)" = "std",
              "Continuous-time Markov process: states and transition rates" = "mkv",
              "Both: a standard model that drives a Markov process (e.g. concentration in a transition rate)" = "both")
mg_kind <- function(m) { k <- mg_opt(m, "kind"); if (k %in% MG_KINDS) return(k)
  if (!mg_has_markov(m)) return("std"); if (length(setdiff(m$cmts$name, mg_mkv_states(m)))) "both" else "mkv" }
# a NEW Markov process drawn graphically (no dataset needed): one amount compartment per state (codes = the values in the data,
# default 0, 1, 2 ...), transitions BOTH WAYS between the states (first-order rates: remove the impossible ones in the Flows tab),
# ONE-WAY into each absorbing state (dropout); obs = the name of the observed state (map it to the data column in the Data tab)
mg_new_markov <- function(m, obs, states, codes = NULL, start = NULL, absorbing = character(0)) {
  states <- trimws(states); states <- states[nzchar(states)]; codes <- if (length(codes)) trimws(as.character(codes)) else as.character(seq_along(states) - 1L)
  ok <- function(x) grepl("^[A-Za-z_][A-Za-z0-9_]*$", x)
  if (!ok(obs)) stop("the observed state needs a simple name (letters, digits, _), e.g. State", call. = FALSE)
  if (length(states) < 2L) stop("a Markov process needs at least 2 states", call. = FALSE)
  if (!all(ok(states))) stop("not a valid state name: ", paste(states[!ok(states)], collapse = ", "), call. = FALSE)
  if (anyDuplicated(states)) stop("two states have the same name", call. = FALSE)
  if (length(codes) != length(states) || anyNA(suppressWarnings(as.numeric(codes))) || anyDuplicated(codes)) stop("one different number (its value in the data) per state", call. = FALSE)
  if (obs %in% c(m$obs$name, m$cmts$name, m$defs$name, states)) stop(obs, " is already a name of the model", call. = FALSE)
  used <- intersect(states, m$cmts$name[m$cmts$kind != "amount" | m$cmts$name %in% c(m$doses$cmt, mg_mkv_states(m))])
  if (length(used)) stop(paste(used, collapse = ", "), " is already a compartment of the model (with a volume, a dose or another process)", call. = FALSE)
  absorbing <- intersect(absorbing, states); if (length(absorbing) == length(states)) stop("not every state can be absorbing", call. = FALSE)
  for (s in states) if (!s %in% m$cmts$name) m <- mg_add_cmt(m, s, kind = "amount")
  for (a in setdiff(states, absorbing)) for (b in states) if (a != b && !any(m$flows$from == a & m$flows$to == b)) m <- mg_add_flow(m, a, b, "k")
  m <- mg_add_markov(m, obs, states, codes, start %||% codes[1])
  for (p in unlist(mg_flow_pars(m)[which(m$flows$from %in% states & m$flows$to %in% states)])) if (!p %in% m$pars$name) m <- mg_set_par(m, p, value = 0.1, eta = FALSE)
  m }
# one more state of the Markov process obs: transitions both ways with every non-absorbing state (absorbing: one-way into it)
mg_add_state <- function(m, obs, name, code, absorbing = FALSE) { X <- mg_mkv_of(m, obs)
  if (is.null(X)) stop("no Markov process ", obs, call. = FALSE)
  name <- trimws(name); code <- trimws(as.character(code))
  if (!grepl("^[A-Za-z_][A-Za-z0-9_]*$", name)) stop("not a valid state name: ", name, call. = FALSE)
  if (name %in% c(m$cmts$name, m$obs$name, m$defs$name)) stop(name, " is already a name of the model", call. = FALSE)
  if (!is.finite(suppressWarnings(as.numeric(code))) || code %in% X$codes) stop("give the state a number not used yet (its value in the data)", call. = FALSE)
  m <- mg_add_cmt(m, name, kind = "amount"); live <- setdiff(X$states, X$absorbing)
  for (s in live) { m <- mg_add_flow(m, s, name, "k"); if (!absorbing) m <- mg_add_flow(m, name, s, "k") }
  m <- mg_add_markov(m, obs, c(X$states, name), c(X$codes, code), X$start, X$cov)
  for (p in unlist(mg_flow_pars(m)[which(m$flows$from == name | m$flows$to == name)])) if (!p %in% m$pars$name) m <- mg_set_par(m, p, value = 0.1, eta = FALSE)
  m }
# DRUG EFFECT on a transition from -> to: the flow becomes your own rate expression
#   baseline k<from><to> x drug factor x P(from), drug factor emax 1 + Emax*X/(EC50 + X) / imax 1 - Imax*X/(IC50 + X) /
#   expo exp(Beta*X) / lin 1 + Slope*X / none (back to the plain first-order rate); X = drv (C, Ce, any expression)
MG_MKV_DRUG <- c("Emax (increase): 1 + Emax*X/(EC50 + X)" = "emax", "Inhibition (decrease): 1 - Imax*X/(IC50 + X)" = "imax",
                 "Exponential: exp(Beta*X)" = "expo", "Linear: 1 + Slope*X" = "lin",
                 "Sigmoid Emax (increase): 1 + Emax*X^Gam/(EC50^Gam + X^Gam)" = "emaxh", "Sigmoid inhibition (decrease): 1 - Imax*X^Gam/(IC50^Gam + X^Gam)" = "imaxh",
                 "Log-linear: 1 + Slope*log(1 + X)" = "loglin", "Full inhibition (down to 0): 1 / (1 + X/IC50)" = "inv", "None (plain rate)" = "none")
# the drug factor of these forms and its parameters; N(name) = the name used in the model (one set per transition, or shared)
mg_expo_factor <- function(form, X, N = identity) { em <- N("Emax"); ec <- N("EC50"); im <- N("Imax"); ic <- N("IC50"); g <- N("Gam"); s <- N("Slope"); b <- N("Beta")
  switch(form,
    emax = list(fac = sprintf("(1 + %s * %s / (%s + %s))", em, X, ec, X), pars = c(Emax = em, EC50 = ec)),
    imax = list(fac = sprintf("(1 - %s * %s / (%s + %s))", im, X, ic, X), pars = c(Imax = im, IC50 = ic)),
    emaxh = list(fac = sprintf("(1 + %1$s * %2$s^%3$s / (%4$s^%3$s + %2$s^%3$s))", em, X, g, ec), pars = c(Emax = em, EC50 = ec, Gam = g)),
    imaxh = list(fac = sprintf("(1 - %1$s * %2$s^%3$s / (%4$s^%3$s + %2$s^%3$s))", im, X, g, ic), pars = c(Imax = im, IC50 = ic, Gam = g)),
    expo = list(fac = sprintf("exp(%s * %s)", b, X), pars = c(Beta = b)),
    lin = list(fac = sprintf("(1 + %s * %s)", s, X), pars = c(Slope = s)),
    loglin = list(fac = sprintf("(1 + %s * log(1 + %s))", s, X), pars = c(Slope = s)),
    inv = list(fac = sprintf("(1 / (1 + %s / %s))", X, ic), pars = c(IC50 = ic)),
    stop("unknown exposure effect ", form, call. = FALSE)) }
# their starting values and bounds; x0 = a typical exposure (EC50, IC50); slope = the start of Slope / Beta
mg_expo_start <- function(m, pars, x0 = 1, slope = 0) { for (k in names(pars)) if (!pars[[k]] %in% m$pars$name)
    m <- switch(k, Emax = mg_set_par(m, pars[[k]], value = 1, lower = 0, eta = FALSE), Imax = mg_set_par(m, pars[[k]], value = 0.5, lower = 0, upper = 1, eta = FALSE),
      EC50 = , IC50 = mg_set_par(m, pars[[k]], value = x0, lower = 0, eta = FALSE), Gam = mg_set_par(m, pars[[k]], value = 1, lower = 0.1, upper = 10, eta = FALSE),
      mg_set_par(m, pars[[k]], value = slope, lower = -Inf, eta = FALSE))
  m }
mg_mkv_base <- function(from, to) paste0("k", mg_idx(from), mg_idx(to))
mg_mkv_drug <- function(m, from, to, drv = "C", form = "emax", init = NULL) {
  i <- which(m$flows$from == from & m$flows$to == to); if (length(i) != 1L) stop(sprintf("no transition %s -> %s", from, to), call. = FALSE)
  if (!form %in% MG_MKV_DRUG) stop("unknown drug effect ", form, call. = FALSE)
  fp <- mg_flow_pars(m); k <- if (m$flows$type[i] == "k") fp[[i]][1] else mg_mkv_base(from, to)
  sf <- paste0(mg_idx(from), mg_idx(to)); X <- if (grepl("^[A-Za-z_][A-Za-z0-9_]*$", drv)) drv else sprintf("(%s)", drv)
  x0 <- if (length(init) && is.finite(init) && init > 0) signif(init, 2) else 1        # EC50 / IC50 start = the typical driver value
  if (form == "none") { m$flows$type[i] <- "k"; m$flows$expr[i] <- ""; m$flows$par[i] <- if (k != mg_mkv_base(from, to)) k else ""; return(m) }
  FA <- mg_expo_factor(form, X, function(n) paste0(n, sf))
  m$flows$type[i] <- "expr"; m$flows$par[i] <- ""; m$flows$expr[i] <- sprintf("%s * %s * %s", k, FA$fac, from)
  m <- mg_expo_start(m, FA$pars, x0); if (!k %in% m$pars$name) m <- mg_set_par(m, k, lower = 0)
  m }
# the drug effect of transition from -> to (form, driver) read back from its expression ("none" for a plain rate)
mg_mkv_drug_of <- function(m, from, to) { i <- which(m$flows$from == from & m$flows$to == to)
  if (length(i) != 1L || m$flows$type[i] != "expr") return(list(form = "none", drv = "C"))
  e <- m$flows$expr[i]; sf <- paste0(mg_idx(from), mg_idx(to))
  has <- function(n) grepl(paste0(n, sf), e, fixed = TRUE)
  form <- if (has("Emax")) (if (has("^Gam")) "emaxh" else "emax") else if (has("Imax")) (if (has("^Gam")) "imaxh" else "imax") else if (has("Beta")) "expo"
          else if (has("Slope")) (if (grepl(sprintf("Slope%s * log(1 + ", sf), e, fixed = TRUE)) "loglin" else "lin") else if (has("IC50")) "inv" else "own"
  new <- switch(form, emaxh = , imaxh = sprintf(".*[EI]max%s \\* (.*?)\\^Gam%s / .*", sf, sf), loglin = sprintf(".*Slope%s \\* log\\(1 \\+ (.*)\\)\\) \\* .*", sf),
                inv = sprintf(".*\\(1 / \\(1 \\+ (.*) / IC50%s\\)\\).*", sf), "")
  if (nzchar(new)) return(list(form = form, drv = gsub("^\\(|\\)$", "", sub(new, "\\1", e, perl = TRUE))))
  drv <- sub(sprintf(".*(EC50|IC50)%s \\+ (.*)\\)\\).*", sf), "\\2", e); if (identical(drv, e)) drv <- sub(sprintf(".*(Beta|Slope)%s \\* ([^)]*)\\).*", sf), "\\2", e)
  list(form = form, drv = if (identical(drv, e)) "C" else gsub("^\\(|\\)$", "", drv)) }
# the PML lines of Markov response o; sim = TRUE -> the SIMULATION version (state drawn, reset to the drawn state)
mg_mkv_pml <- function(m, o, sim = FALSE) { X <- mg_mkv_of(m, o); st <- X$states; cd <- X$codes; K <- length(st)
  cs <- X$cov; un <- paste0("u_", o); sn <- paste0("s_", o); obs0 <- identical(X$start, "obs"); se <- paste0("seen_", o)
  ll <- sprintf("log(%s)", paste(sprintf("(%s == %s) * %s", o, cd, st), collapse = " + "))
  if (obs0) ll <- sprintf("(%s == 1 ? %s : 0)", se, ll)                # the first visit adds nothing: it only sets the state
  src <- if (sim) sn else cs
  rs <- paste(c(sprintf("%s = (%s == %s)", st, src, cd), if (obs0) paste(se, "= 1")), collapse = "; ")
  head <- c(sprintf("\t# %s: continuous-time MARKOV process - states %s (the compartments hold the state probabilities, sum = 1)",
                    o, paste(sprintf("%s = %s", st, cd), collapse = ", ")),
            if (length(X$absorbing)) sprintf("\t#   absorbing (no way back, e.g. dropout): %s", paste(X$absorbing, collapse = ", ")),
            "\t#   each observation adds log P(observed state), then the compartments are reset to the observed state (1 in it, 0 elsewhere)",
            if (obs0) sprintf("\t#   the first visit of a subject only sets its state (%s = 0 before it): the likelihood starts at the second visit", se))
  if (!sim) return(list(known = c(cs, if (obs0) se), lines = c(head,
    sprintf("\t#   FIT version: the observed state is read from the data (%s = the same column as %s)", cs, o),
    sprintf("\tcovariate(%s)", cs),
    sprintf("\tLL(%s, %s,", o, ll),
    sprintf("\t   doafter = {%s})", rs))))
  # simulation: state k when cum(k-1) <= u < cum(k), cum = running sum of the probabilities in the code order
  cum <- vapply(seq_len(K), function(k) paste(st[seq_len(k)], collapse = " + "), "")
  draw <- vapply(seq_len(K), function(k) { lo <- if (k > 1L) sprintf("(%s >= %s)", un, if (k == 2L) cum[1] else sprintf("(%s)", cum[k - 1L])) else ""
    hi <- if (k < K) sprintf("(%s < %s)", un, if (k == 1L) cum[1] else sprintf("(%s)", cum[k])) else ""
    paste(c(cd[k], lo[nzchar(lo)], hi[nzchar(hi)]), collapse = " * ") }, "")
  draw <- draw[suppressWarnings(as.numeric(cd)) != 0]           # code 0 adds nothing
  dr <- if (length(draw)) paste(draw, collapse = " + ") else "0"
  if (obs0) dr <- sprintf("(%s == 1 ? %s : %s)", se, dr, cs)          # start = observed first state: the simulation reads it from the data too
  list(known = c(un, sn, if (obs0) c(cs, se)), lines = c(head,
    "\t#   SIMULATION version: the state is DRAWN from the probabilities (u = unif()) and the reset uses the drawn state",
    if (obs0) sprintf("\tcovariate(%s)                  # the first observed state only (start of each subject); the later states are drawn", cs),
    sprintf("\treal(%s, %s)", un, sn),
    sprintf("\tLL(%s, %s,", o, ll),
    sprintf("\t   simulate = {%s = unif()", un),
    sprintf("\t               %s = %s", o, dr),
    sprintf("\t               %s = %s},", sn, o),
    sprintf("\t   doafter = {%s})", rs))) }
# Markov checks (errors, warnings)
mg_mkv_check <- function(m) { E <- character(0); W <- character(0); f <- m$flows; cm <- m$cmts
  for (o in mg_mkv(m)$obs) { X <- mg_mkv_of(m, o); lab <- sprintf("Markov response %s", o)
    if (length(X$states) < 2L) { E <- c(E, paste(lab, ": needs at least 2 states")); next }
    if (length(b <- setdiff(X$states, cm$name))) { E <- c(E, sprintf("%s: no compartment %s", lab, paste(b, collapse = ", "))); next }
    if (length(X$codes) != length(X$states) || anyNA(suppressWarnings(as.numeric(X$codes)))) E <- c(E, paste(lab, ": one number (its value in the data) per state"))
    else if (anyDuplicated(X$codes)) E <- c(E, paste(lab, ": two states have the same code"))
    if (!X$start %in% c(X$codes, "obs")) E <- c(E, sprintf("%s: the start state %s is not one of the codes", lab, X$start))
    if (any(cm$kind[cm$name %in% X$states] == "volume")) E <- c(E, paste(lab, ": the states are probabilities: use amount compartments (no volume)"))
    fi <- which(f$from %in% X$states | f$to %in% X$states)
    for (i in fi) { fl <- sprintf("%s: flow %s -> %s", lab, if (nzchar(f$from[i])) f$from[i] else "(input)", f$to[i])
      if (!(f$from[i] %in% X$states && f$to[i] %in% X$states)) E <- c(E, paste(fl, ": a transition goes from a state to another state (probability is neither created nor lost)"))
      else if (!f$type[i] %in% c("k", "expr")) E <- c(E, paste(fl, ": use a first-order rate (or your own rate expression)"))
      else if (nzchar(trimws(f$factor[i]))) E <- c(E, paste(fl, ": no arrival factor on a transition"))
      else if (f$type[i] == "expr" && !f$from[i] %in% mg_ids(f$expr[i])) W <- c(W, paste(fl, sprintf(": the rate expression should be proportional to %s (probability moves at rate x P(%s))", f$from[i], f$from[i]))) }
    if (any(X$states %in% m$doses$cmt)) W <- c(W, paste(lab, ": a dose into a state compartment changes the probabilities (normally no dose point: the start state is set by the model)"))
    iso <- X$states[!vapply(X$states, function(s) any(f$from == s | f$to == s), TRUE)]
    if (length(iso)) W <- c(W, sprintf("%s: %s has no transition in or out", lab, paste(iso, collapse = ", ")))
    if (length(X$absorbing) == length(X$states)) E <- c(E, paste(lab, ": no transition between the states")) }
  if (anyDuplicated(unlist(lapply(mg_mkv(m)$obs, function(o) mg_mkv_of(m, o)$states)))) E <- c(E, "two Markov responses share a state compartment")
  list(errors = E, warnings = W) }
# INITIAL ESTIMATES from the data: the observed transition matrix P over the typical time between two records (dt),
# its matrix logarithm / dt = the generator Q (rates); a negative or complex result -> the crude rate
# (transitions i -> j) / (time spent in i). d = data.frame(id, time, y) of the observations of response o.
# Returns the named initial values of the rate parameters (first-order transitions only) and the count table.
mg_mkv_init <- function(m, o, d) { X <- mg_mkv_of(m, o); st <- X$states; cd <- as.numeric(X$codes); K <- length(st)
  d <- d[is.finite(d$y) & is.finite(d$time), , drop = FALSE]; d <- d[order(d$id, d$time), , drop = FALSE]
  n <- nrow(d); same <- c(d$id[-1] == d$id[-n], FALSE)
  a <- match(d$y[same], cd); b <- match(c(d$y[-1], NA)[same], cd); dt <- c(diff(d$time), NA)[same]
  ok <- !is.na(a) & !is.na(b) & is.finite(dt) & dt > 0; a <- a[ok]; b <- b[ok]; dt <- dt[ok]
  N <- matrix(0, K, K, dimnames = list(st, st)); if (!length(a)) return(list(values = numeric(0), counts = N, dt = NA))
  for (i in seq_along(a)) N[a[i], b[i]] <- N[a[i], b[i]] + 1
  h <- stats::median(dt); typ <- abs(dt - h) <= 0.25 * h
  Nt <- matrix(0, K, K); for (i in which(typ)) Nt[a[i], b[i]] <- Nt[a[i], b[i]] + 1
  P <- Nt / pmax(rowSums(Nt), 1); for (i in seq_len(K)) if (rowSums(Nt)[i] == 0) P[i, i] <- 1      # no data from a state (absorbing)
  Q <- tryCatch({ e <- eigen(P); if (any(abs(Im(e$values)) > 1e-8) || any(Re(e$values) <= 1e-6)) NULL
    else Re(e$vectors %*% diag(log(Re(e$values)), K) %*% solve(e$vectors)) / h }, error = function(e) NULL)
  ti <- vapply(seq_len(K), function(i) sum(dt[a == i]), 0)                                # time spent in each state (approx.)
  f <- m$flows; fp <- mg_flow_pars(m); out <- numeric(0)
  for (i in which(f$type %in% c("k", "expr") & f$from %in% st & f$to %in% st)) { ia <- match(f$from[i], st); ib <- match(f$to[i], st)
    p <- if (f$type[i] == "k") fp[[i]][1] else { b <- mg_mkv_base(f$from[i], f$to[i]); if (b %in% mg_ids(f$expr[i])) b else NA }   # drug effect: its baseline rate
    if (is.na(p)) next
    if (p %in% names(mg_replaced(m))) {                       # the rate is replaced by your expression: its base parameter (k12_0) gets the value
      b0 <- grep(sprintf("^%s_?0(_[0-9]+)?$", p), mg_ids(mg_replaced(m)[[p]]), value = TRUE)[1]; if (is.na(b0)) next; p <- b0 }
    v <- if (!is.null(Q) && Q[ia, ib] > 0) Q[ia, ib] else if (N[ia, ib] > 0 && ti[ia] > 0) N[ia, ib] / ti[ia] else 0.01 / h
    out[p] <- signif(v, 3) }
  list(values = out, counts = N, dt = h, method = if (is.null(Q)) "crude: transitions / time spent in the state" else "matrix logarithm of the observed transition matrix") }
# MARKOV VPC: the SIMULATION version of the model run by the NLME engine (##SIMARGS, simtbl at the observations of o) on the
# design of the data (same subjects, same records), nrep replicates with the parameter values of the model.
# map = the ##MAP line of the fit (the copy covariate is not needed); data_file = the dataset; wroot = a work folder.
# Returns data.frame(repl, id, time, y) = the simulated states
# ABSORBING states (dropout): after the record where a subject is seen in an absorbing state there is no record, but its state
# is known (it never leaves): the remaining visits of the design (the times of the data after its last record) are added with
# that state - for the VPC (observed proportions) and for the simulation design (a simulated subject may drop out earlier)
mg_mkv_extend <- function(d, idc, tc, yc, absorbing) { if (!length(absorbing) || !nrow(d)) return(d)
  y <- suppressWarnings(as.numeric(d[[yc]])); tt <- sort(unique(suppressWarnings(as.numeric(d[[tc]][is.finite(y)]))))
  add <- lapply(split(seq_len(nrow(d)), d[[idc]]), function(w) { w <- w[is.finite(y[w])]; if (!length(w)) return(NULL)
    l <- w[which.max(as.numeric(d[[tc]][w]))]; if (!y[l] %in% absorbing) return(NULL)
    nt <- tt[tt > as.numeric(d[[tc]][l])]; if (!length(nt)) return(NULL)
    r <- d[rep(l, length(nt)), , drop = FALSE]; r[[tc]] <- nt; r })
  add <- do.call(rbind, add[!vapply(add, is.null, TRUE)]); if (is.null(add)) return(d)
  out <- rbind(d, add); out[order(out[[idc]], as.numeric(out[[tc]])), , drop = FALSE] }
mg_mkv_sim_run <- function(m, o, data_file, map, wroot, nrep = 100, seed = 1234, method = NULL) {
  dir.create(wroot, showWarnings = FALSE, recursive = TRUE)
  k <- 1L; while (dir.exists(file.path(wroot, sprintf("sim%03d", k)))) k <- k + 1L
  wd <- file.path(wroot, sprintf("sim%03d", k)); dir.create(wd)
  X <- mg_mkv_of(m, o); if (!identical(X$start, "obs")) map <- gsub(sprintf("\\s%s=[^ ]+", X$cov), "", map)   # observed start: keep the covariate (first state)
  mc <- function(k) { r <- regmatches(map, regexpr(sprintf("(^|\\s)%s=[^ ]+", k), map)); if (length(r)) sub(".*=", "", r) else NA }
  D0 <- utils::read.csv(data_file, check.names = FALSE, na.strings = c(".", "NA", ""), stringsAsFactors = FALSE)
  ab <- suppressWarnings(as.numeric(X$codes[match(X$absorbing, X$states)]))
  if (length(ab) && all(!is.na(c(mc("id"), mc("time"), mc(o))))) {           # the design of the simulation: visits after a dropout added
    D1 <- mg_mkv_extend(D0, mc("id"), mc("time"), mc(o), ab)
    data_file <- file.path(wd, paste0(sub("\\.csv$", "", basename(data_file)), "_sim_design.csv"))
    utils::write.csv(D1, data_file, row.names = FALSE, na = ".", quote = FALSE) }
  meth <- method %||% (if (any(mg_params(m)$eta)) "Laplacian" else "Naive-Pooled")
  l <- c(sprintf("##DATA %s", basename(data_file)), "", map, "", "##MODEL", mg_pml(m, sim = TRUE), "",
         "##TABLES", sprintf('simtbl(file="mkv_sim.csv", obs(%s), %s, %s)', o, o, paste(X$states, collapse = ", ")), "",
         "##ESTARGS", sprintf("sort=FALSE method=%s numIterations=0 stdErr=None", meth), "",
         "##SIMARGS", sprintf("numReplicates=%d seed=%d sort=FALSE", as.integer(nrep), as.integer(seed)), "")
  if (dirname(normalizePath(data_file, mustWork = FALSE)) != normalizePath(wd)) file.copy(data_file, wd); mf <- file.path(wd, "markov_sim.mmdl"); writeLines(l, mf)
  hj <- file.path(wd, "host.json")
  writeLines(c("{", '  "profile_name": "local",', '  "hostname": "localhost",', sprintf('  "os": "%s",', if (.Platform$OS.type == "windows") "Windows" else "Linux"),
               '  "parallel_mode": "None",', '  "cores_number": "1"', "}"), hj)
  owd <- setwd(wd); on.exit(setwd(owd), add = TRUE)
  utils::capture.output(suppressMessages(try(Certara.RsNLME::run_metamodel(mf, nlme_hostPath = hj), silent = TRUE)))
  f <- list.files(wd, "^mkv_sim\\.csv$", recursive = TRUE, full.names = TRUE)[1]
  if (is.na(f) || file.size(f) < 100) {
    ef <- list.files(wd, "^err[0-9]*\\.txt$|compilelog\\.txt$", recursive = TRUE, full.names = TRUE)
    msg <- unique(unlist(lapply(ef, readLines, warn = FALSE))); stop(paste(c("the simulation gave no table:", utils::head(msg[nzchar(msg)], 4)), collapse = "\n"), call. = FALSE) }
  S <- utils::read.csv(f, check.names = FALSE); nm <- names(S)
  idc <- rev(grep("^id[0-9]", nm, value = TRUE)); idc <- idc[vapply(idc, function(c0) length(unique(S[[c0]])) > 1, TRUE)][1]
  if (is.na(idc)) idc <- grep("^id", nm, value = TRUE)[1]
  structure(data.frame(repl = S[[1]], id = S[[idc]], time = S$time, y = S[[o]]), dir = wd, mmdl = mf) }
# observed vs simulated proportion of subjects in each state per time (nominal times; > 25 distinct times -> 10 bins)
mg_mkv_vpc_sum <- function(obs, sim, codes) { codes <- as.numeric(codes)
  tt <- sort(unique(obs$time)); bin <- if (length(tt) > 25) { br <- unique(stats::quantile(obs$time, seq(0, 1, 0.1))); function(t) findInterval(t, br, all.inside = TRUE) } else function(t) match(signif(t, 6), signif(tt, 6))
  obs$b <- bin(obs$time); sim$b <- bin(sim$time); bt <- sort(unique(obs$b[is.finite(obs$b)]))
  tm <- vapply(bt, function(b) stats::median(obs$time[obs$b == b]), 0)
  out <- do.call(rbind, lapply(seq_along(codes), function(j) { c0 <- codes[j]
    po <- vapply(bt, function(b) mean(obs$y[obs$b == b] == c0), 0)
    ps <- do.call(rbind, lapply(split(sim, sim$repl), function(s) vapply(bt, function(b) { x <- s$y[s$b == b]; if (length(x)) mean(x == c0) else NA }, 0)))
    data.frame(state = c0, t = tm, obs = po, md = apply(ps, 2, stats::median, na.rm = TRUE),
               lo = apply(ps, 2, stats::quantile, 0.05, na.rm = TRUE), hi = apply(ps, 2, stats::quantile, 0.95, na.rm = TRUE)) }))
  tr <- function(id, y) { n <- length(y); o <- c(id[-1] == id[-n], FALSE); table(factor(y[o], codes), factor(c(y[-1], NA)[o], codes)) }
  so <- sim[order(sim$repl, sim$id, sim$time), ]
  list(prop = out, tobs = tr(obs$id, obs$y), tsim = tr(paste(so$repl, so$id), so$y)) }
#<<< QC piece G03
