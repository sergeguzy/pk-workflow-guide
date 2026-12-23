###############################################################################################
#  QC STEP 30 - Model builder: how a drawn model is stored
#
#  Does:      The model as tables: compartments, flows, doses, responses, expressions,
#             action code, output tables, options.
#  Input:     The drawing of the user
#  Output:    The model description used by all the scripts 31 to 46
#  Check:     The kinds of flow and their equations (top of the script)
#
#  Source:    06_shiny_app/model_graph.R (copied word for word; do not edit here)
#
#  Functions: mg_df, mg_empty, mg_opt, mg_set_opt, mg_cf, mg_oopt, mg_oopt_of, mg_set_oopt,
#             mg_pow_name, mg_act, mg_act_norm, mg_act_of, mg_set_act, mg_act_live,
#             mg_act_lhs, mg_act_rhs, mg_avar_names, mg_avar, mg_sync_avar, mg_set_avar,
#             mg_proc, mg_proc_norm, mg_proc_lhs, mg_set_proc, mg_proc_vars, mg_tabs,
#             mg_csv, mg_tab_vars, mg_table_lines, mg_bql_flag_obs, mg_has_bql, mg_trans,
#             mg_dly, mg_add_dly
###############################################################################################

#>>> QC piece G01: lines 1-225 of model_graph.R
###############################################################################
#  model_graph.R - GENERIC model description -> PML (core of the graphical builder)
#
#  A model is a graph, fully free:
#    cmts  : compartments, as many as you want, any name
#            kind "volume" (amount A, volume V, concentration C = A / V) or "amount" (depot, transit,
#            urine, effect / response state ...); optional initial value (e.g. kin / kout)
#    flows : any compartment -> any compartment or "elim"; from "" = a pure INPUT term (no source
#            compartment: effect compartment, turnover production ...)
#            type  k    first-order        rate = k * A_from
#                  cl   clearance          rate = Cl * C_from
#                  mm   Michaelis-Menten   rate = Vmax * C_from / (Km + C_from)
#                  dist distribution       rate = Q * (C_from - C_to)   (both ways)
#                  expr your own rate expression (any parameters / variables)
#            factor = arrival factor (e.g. molecular weight ratio): the target gets factor x rate
#    doses : dose points: compartment, infusion (duration column Dur), lag, bioavailability (expressions),
#            clock = TRUE -> tad_<cmt> = time since the last dose reached it (reset at each dose)
#    obs   : responses, as many as you want: observed variable name, PREDICTED value (expression),
#            residual error add / prop / comb / log
#    defs  : derived variables (name = expression), e.g. F1 = ilogit(logitF1), Lag2 = Tlag1 + Tlag2
#    pars  : parameter settings (initial value, random effect, bounds, freeze) - the parameters
#            themselves are found automatically (volumes, flow parameters, and every unknown name in
#            your expressions)
#  No package needed (base R only).
###############################################################################

mg_df <- function(...) data.frame(..., stringsAsFactors = FALSE)
MG_FUNS <- c("exp", "log", "log10", "sqrt", "abs", "min", "max", "ilogit", "logit", "sin", "cos", "pow", "lgamm", "sigma",
             "if", "else", "probit", "iprobit", "floor", "ceil", "phi")
MG_RESERVED <- c("t", MG_FUNS, "test", "deriv", "dosepoint", "observe", "error", "stparm", "fixef", "ranef", "covariate", "sequence")

# empty model
mg_empty <- function() list(
  cmts  = mg_df(name = character(0), kind = character(0), vol = character(0), conc = character(0), init = character(0)),
  flows = mg_df(from = character(0), to = character(0), type = character(0), par = character(0), expr = character(0), factor = character(0)),
  doses = mg_df(cmt = character(0), inf = logical(0), lag = character(0), bio = character(0), clock = logical(0), col = character(0), dur = character(0)),
  obs   = mg_df(name = character(0), pred = character(0), err = character(0), sd = numeric(0), psd = numeric(0)),
  defs  = mg_df(name = character(0), expr = character(0)),
  # SECONDARY parameters (PML secondary(), as in Phoenix): name = expression of the fixed effects (tvCl, tvV ...); the engine
  # gives their estimate and standard error (delta method) after the fit (Secondary.csv)
  secs  = mg_df(name = character(0), expr = character(0)),
  pars  = mg_df(name = character(0), value = numeric(0), eta = logical(0), lower = numeric(0), upper = numeric(0), freeze = logical(0), omega = numeric(0)),
  # covariates: type cont (continuous) / cat (categorical) / occ (occasion); center = reference value of a continuous
  # covariate (the median of the data when declared); levels = "0,1" (cat / occ); ref = reference level (cat)
  covs  = mg_df(name = character(0), type = character(0), center = character(0), levels = character(0), ref = character(0)),
  # parameter - covariate relationships: form power / exp / lin / expr (continuous), cat (one effect per level other
  # than the reference), iov (occasion: one eta per occasion sharing ONE variance = init)
  covrel = mg_df(par = character(0), cov = character(0), form = character(0), expr = character(0), init = numeric(0)),
  # omega (between-subject random effects) structure: oblk = block number of each parameter with an eta
  # (0 or absent = diagonal, alone; the same number >= 1 = one block with covariances; all in block 1 = full matrix);
  # ocov = initial covariance of two parameters of the same block (absent = 0)
  oblk  = mg_df(par = character(0), block = integer(0)),
  ocov  = mg_df(a = character(0), b = character(0), value = numeric(0)),
  # PML transit statement: the dose into cmt first goes through Ntr + 1 transit stages (mean transit time mtt),
  # deriv(cmt = ...) is written transit(cmt, mtt, ntr, max = 50, out = ...); mtt / ntr = expressions or parameters
  trans = mg_df(cmt = character(0), mtt = character(0), ntr = character(0)),
  # PML DISTRIBUTED DELAY (delayInfCpt, as in Phoenix): the dose into cmt arrives after a delay drawn from a
  # distribution - deriv(cmt = ...) is written delayInfCpt(cmt, mdt, shape, out = ..., dist = Gamma / InverseGaussian /
  # Weibull). mdt = MEAN delay time; shape = the shape argument of that distribution (Gamma and Weibull: the shape
  # MINUS ONE, >= 0; inverse Gaussian: the shape itself). mdt / shape = expressions or parameters.
  dly   = mg_df(cmt = character(0), mdt = character(0), shape = character(0), dist = character(0)),
  # CATEGORICAL responses (ordered levels, PML multi()): obs row with err = "cat", pred = the driver (e.g. C, Ce, R);
  # nlev = number of levels; eff = drug effect ft: emax b*X/(X+ec50) / linear b*X / expr (the driver IS ft) / none;
  # levels = the original values in the data, in order ("2,5,8" -> coded 0, 1, 2 for multi(); the run recodes the column);
  # logits = the cumulative logits written by the user, "|"-separated in multi() order (logit P(>=1) | ... | logit P(=K)); "" = default
  # form = "multi" (multi() statement: fits AND simulates) or "LL" (the same likelihood written out with LL() + simulate)
  # given = the event column when the categorical response is the SEVERITY of each event of that time-to-event response
  #   (observed only on the event rows: P(level | event), a conditional probability; "" = an ordinary categorical response)
  cat   = mg_df(obs = character(0), nlev = integer(0), eff = character(0), levels = character(0), logits = character(0), form = character(0), given = character(0)),
  # COUNT responses (Phoenix count observation): obs row with err = "count", pred = the driver X of the drug effect (C, Ce, an
  # expression; "0" = no drug effect); dist pois / nb (negative binomial) / zip / zinb (zero-inflated); form count (count statement)
  # or LL (LL statement written out); drug / time = the factors of the default hazard h0 * time factor * drug factor (mg_cnt_factors);
  # texpr = your time factor (time = "expr"); hazard = your whole hazard expression ("" = the default from the factors)
  cnt   = mg_df(obs = character(0), dist = character(0), form = character(0), drug = character(0), time = character(0),
                texpr = character(0), hazard = character(0), reset = character(0)),
  # TIME-TO-EVENT responses (Phoenix event observation): obs row with err = "tte", pred = the driver X ("0" = no drug effect);
  # form event (event statement) or LL (LL statement written out); drug / time = the factors of the default hazard
  # h0 * time factor * drug factor (mg_tte_factors); texpr = your time factor; hazard = your whole hazard ("" = the default)
  tte   = mg_df(obs = character(0), form = character(0), drug = character(0), time = character(0),
                texpr = character(0), hazard = character(0)),
  # OPTIONS of a continuous response (Phoenix): pow = exponent of the POWER error (err = "pow": observe(Obs = P + P^(pow) * Eps));
  # powest = "yes": the exponent is estimated (parameter <base>Power, start = pow); bql = below-quantification handling (M3,
  # censored likelihood): "" none, "flag" = observe(..., bql) with the column <Obs>BQL mapped (1 = below the LLOQ, the LLOQ in
  # the observation column), or a number = a fixed LLOQ observe(..., bql = 0.05)
  oopt  = mg_df(obs = character(0), pow = character(0), powest = character(0), bql = character(0)),
  # ACTION CODE (Phoenix dobefore / doafter): statements run just before / just after a dose (on = "dose", target = the dosed
  # compartment) or an observation (on = "obs", target = a continuous response), e.g. doafter = {Aurine = 0} (urine emptied after
  # each collection) or dobefore = {nDose = nDose + 1}; code = the statements, "; "-separated; one row per target x when
  act   = mg_df(on = character(0), target = character(0), when = character(0), code = character(0)),
  # VARIABLES set in the action code that are not compartments: real(x) + their initial value in sequence { x = init }
  avar  = mg_df(name = character(0), init = character(0)),
  # PROCEDURE BLOCKS (Phoenix procedure): free procedural code in its own sequence { } block, run for each subject from time 0;
  # sleep(dt) waits dt time units, then the code goes on (actions at clock times, not at doses / observations); if / else / while.
  # It may set compartments (A = A + x) and its own variables (declared real(), usable everywhere); new names = parameters.
  # code = the statements, one per line ("\n"-separated)
  proc  = mg_df(name = character(0), code = character(0)),
  # OUTPUT TABLES (Phoenix tables, written after the fit into the fit folder): file = csv name; rows at fixed times (times "0, 12, 24"),
  # when a covariate changes (covr), at each dose into (dose) / observation of (obs); vars = the model variables of the columns;
  # spec = special variables TAD, IRES, Weight, IWRES (the last 3 need obs); keep = "yes": one row per input record (mode = keep)
  tabs  = mg_df(file = character(0), times = character(0), covr = character(0), dose = character(0), obs = character(0),
                vars = character(0), spec = character(0), keep = character(0)),
  # MODEL OPTIONS (key / value): closed = "yes" -> the linear PK part written as a closed form cfMicro() instead of deriv()
  opts  = mg_df(key = character(0), value = character(0)),
  # CONTINUOUS-TIME MARKOV responses: obs row with err = "markov"; states = the compartments that hold the state probabilities
  # (amount compartments, comma-separated, in the order of codes = the values of each state in the data); the flows between
  # them are the transition rates (first-order rate or your own rate expression; a state with no flow out = absorbing, e.g.
  # DROPOUT); start = code of the state at time 0; cov = covariate mapped to the SAME data column as the response (the observed
  # state as a number inside the model, for the reset after each observation)
  mkv   = mg_df(obs = character(0), states = character(0), codes = character(0), start = character(0), cov = character(0)),
  # ITEM RESPONSE THEORY: one shared disease progression D (a definition) for the categorical items (mg_add_irt)
  irt = mg_df(D = character(0), time = character(0), texpr = character(0), drug = character(0), drv = character(0), items = character(0)))
mg_opt <- function(m, key) { x <- m$opts; if (is.null(x) || !is.data.frame(x) || !nrow(x)) return(""); v <- x$value[x$key == key]; if (length(v) && !is.na(v[1])) v[1] else "" }
mg_set_opt <- function(m, key, value) { x <- m$opts; if (is.null(x) || !is.data.frame(x)) x <- mg_empty()$opts
  x <- x[x$key != key, , drop = FALSE]; if (nzchar(value %||% "")) x <- rbind(x, mg_df(key = key, value = value)); m$opts <- x; m }
# CLOSED FORM (Phoenix cfMicro): the PK part = one central compartment with a volume, its elimination (clearance or rate), up to 2
# peripheral compartments (distribution flows) and at most one depot (first-order absorption) -> cfMicro(A1, ke, k12, k21, ..., first = (Aa = Ka));
# other compartments (effect compartment, PD, hazards) stay deriv() as long as they do not take drug out of the PK part.
# Returns list(ok, why, central, periph, depot, line) - line = the cfMicro statement
mg_cf <- function(m) { no <- function(why) list(ok = FALSE, why = why)
  cm <- m$cmts; f <- m$flows; fp <- mg_flow_pars(m); vol <- cm$name[cm$kind == "volume"]
  if (length(intersect(unlist(lapply(mg_proc(m)$code, mg_proc_lhs)), cm$name))) return(no("closed form: a procedure block sets a compartment"))
  el <- which(f$to == "elim" & f$from %in% vol & f$type %in% c("cl", "k"))
  cen <- unique(f$from[el]); cen <- cen[cen %in% c(m$doses$cmt, f$to[f$type == "k" & f$from %in% cm$name[cm$kind == "amount"]])]
  if (length(cen) != 1L) return(no("closed form: needs ONE central compartment with a volume, dosed (or absorbed from a depot), with a clearance or rate elimination"))
  ce <- which(f$from == cen & f$to == "elim"); if (length(ce) != 1L) return(no(sprintf("closed form: %s needs exactly one elimination (no parallel or Michaelis-Menten elimination)", cen)))
  di <- which(f$type == "dist" & (f$from == cen | f$to == cen)); pe <- ifelse(f$from[di] == cen, f$to[di], f$from[di])
  if (length(pe) > 2L) return(no("closed form: at most 2 peripheral compartments"))
  dep <- unique(f$from[f$to == cen & f$type == "k" & f$from %in% cm$name[cm$kind == "amount"]])
  if (length(dep) > 1L) return(no("closed form: at most one absorption depot"))
  pk <- c(cen, pe, dep)
  okf <- c(ce, di, which(f$from %in% dep & f$to == cen & f$type == "k"))
  bad <- setdiff(which(f$from %in% pk | f$to %in% pk), okf)
  if (length(bad)) return(no(sprintf("closed form: the flow %s -> %s is not part of a linear compartmental model", if (nzchar(f$from[bad[1]])) f$from[bad[1]] else "(input)", f$to[bad[1]])))
  if (any(nzchar(trimws(f$factor[okf])))) return(no("closed form: no arrival factor on the PK flows"))
  if (any(nzchar(cm$init[cm$name %in% pk]))) return(no("closed form: no initial amount in the PK compartments"))
  if (any(mg_trans(m)$cmt %in% pk)) return(no("closed form: no transit statement into the PK compartments"))
  if (any(mg_dly(m)$cmt %in% pk)) return(no("closed form: no distributed delay (delayInfCpt) into the PK compartments"))
  if (length(setdiff(m$doses$cmt[m$doses$cmt %in% pk], c(cen, dep)))) return(no("closed form: doses only into the central compartment or the depot"))
  if (any(unlist(lapply(mg_act_live(m)$code, mg_act_lhs)) %in% pk)) return(no("closed form: the action code sets a PK compartment"))
  # a PK parameter replaced by an expression may change with time / concentration: cfMicro needs constant parameters
  rpk <- intersect(names(mg_replaced(m)), c(unlist(fp[okf]), cm$vol[cm$name %in% pk]))
  if (length(rpk)) return(no(sprintf("closed form: %s is replaced by an expression (it may change over time)", paste(rpk, collapse = ", "))))
  pc <- cm$conc[cm$name %in% pe]; used <- mg_ids(c(m$obs$pred, m$defs$expr, f$expr, mg_act_live(m)$code))
  if (any(c(pe, pc[nzchar(pc)]) %in% used)) return(no("closed form: a peripheral compartment is used in a response or an expression (its amount is not available)"))
  V <- cm$vol[cm$name == cen]; ke <- if (f$type[ce] == "cl") sprintf("%s / %s", fp[[ce]][1], V) else fp[[ce]][1]
  kk <- unlist(lapply(seq_along(di), function(j) { p <- fp[[di[j]]][1]; c(sprintf("%s / %s", p, V), sprintf("%s / %s", p, cm$vol[cm$name == pe[j]])) }))
  ka <- if (length(dep)) fp[[which(f$from == dep & f$to == cen)]][1]
  line <- sprintf("\tcfMicro(%s, %s%s)        # closed form: %d compartment%s%s", cen, paste(c(ke, kk), collapse = ", "),
                  if (length(dep)) sprintf(", first = (%s = %s)", dep, ka) else "", 1L + length(pe), if (length(pe)) "s" else "", if (length(dep)) ", first-order absorption" else "")
  list(ok = TRUE, why = "", central = cen, periph = pe, depot = dep, line = line) }
# options of continuous responses (power exponent, BQL); one row per response that has some
mg_oopt <- function(m) { x <- m$oopt; if (is.null(x) || !is.data.frame(x)) return(mg_empty()$oopt)
  for (cl in names(mg_empty()$oopt)) if (!cl %in% names(x)) x[[cl]] <- rep("", nrow(x))
  for (cl in names(x)) x[[cl]][is.na(x[[cl]])] <- ""
  x[x$obs %in% m$obs$name, , drop = FALSE] }
mg_oopt_of <- function(m, o) { x <- mg_oopt(m); k <- match(o, x$obs)
  if (is.na(k)) list(pow = "", powest = "", bql = "") else as.list(x[k, c("pow", "powest", "bql")]) }
# set the options of response o (NULL = keep); pow: exponent of the power error, powest TRUE/FALSE, bql "" / "flag" / LLOQ number
mg_set_oopt <- function(m, o, pow = NULL, powest = NULL, bql = NULL) { x <- mg_oopt(m); k <- match(o, x$obs)
  if (is.na(k)) { x <- rbind(x, mg_df(obs = o, pow = "", powest = "", bql = "")); k <- nrow(x) }
  if (!is.null(pow)) x$pow[k] <- trimws(as.character(pow))
  if (!is.null(powest)) x$powest[k] <- if (isTRUE(powest) || identical(powest, "yes")) "yes" else ""
  if (!is.null(bql)) x$bql[k] <- trimws(as.character(bql))
  m$oopt <- x; m }
mg_pow_name <- function(o) paste0(sub("Obs$", "", o), "Power")
# ---- action code (dobefore / doafter) on dose points and observations
mg_act <- function(m) { x <- m$act; if (is.null(x) || !is.data.frame(x)) return(mg_empty()$act)
  for (cl in names(x)) x[[cl]][is.na(x[[cl]])] <- ""; x[nzchar(trimws(x$code)), , drop = FALSE] }
# the statements as one "; "-separated string (newlines or ; in the input)
mg_act_norm <- function(code) { s <- trimws(unlist(strsplit(gsub("[{}]", "", code %||% ""), "[;\n]"))); paste(s[nzchar(s)], collapse = "; ") }
mg_act_of <- function(m, on, target, when) { x <- mg_act(m); k <- which(x$on == on & x$target == target & x$when == when); if (length(k)) x$code[k[1]] else "" }
# set (code "" = remove) the before / after code of a dose point or a response (NULL = keep)
mg_set_act <- function(m, on, target, before = NULL, after = NULL) { x <- mg_act(m)
  for (w in c("before", "after")) { cd <- if (w == "before") before else after; if (is.null(cd)) next
    x <- x[!(x$on == on & x$target == target & x$when == w), , drop = FALSE]
    cd <- mg_act_norm(cd); if (nzchar(cd)) x <- rbind(x, mg_df(on = on, target = target, when = w, code = cd)) }
  m$act <- x; m <- mg_sync_avar(m); m }
# rows whose target still exists (a dose point / a continuous response)
mg_act_live <- function(m) { x <- mg_act(m)
  x[(x$on == "dose" & x$target %in% m$doses$cmt) | (x$on == "obs" & x$target %in% m$obs$name[!m$obs$err %in% c("cat", "count", "tte", "markov")]), , drop = FALSE] }
# left-hand sides / right-hand sides of the statements
mg_act_lhs <- function(code) { s <- trimws(unlist(strsplit(code, ";"))); s <- s[grepl("^[A-Za-z_][A-Za-z0-9_]*\\s*=[^=]", s)]; unique(sub("\\s*=.*$", "", s)) }
mg_act_rhs <- function(code) { s <- trimws(unlist(strsplit(code, ";"))); s <- s[grepl("=", s)]; sub("^[^=]*=", "", s) }
# the action variables: names set in the code that are not compartments (nor the dose clocks tad_<cmt>)
mg_avar_names <- function(m) { x <- mg_act_live(m); setdiff(unique(unlist(lapply(x$code, mg_act_lhs))), c(m$cmts$name, paste0("tad_", m$doses$cmt))) }
mg_avar <- function(m) { x <- m$avar; if (is.null(x) || !is.data.frame(x)) x <- mg_empty()$avar; x$init[is.na(x$init) | !nzchar(x$init)] <- "0"; x }
mg_sync_avar <- function(m) { x <- mg_avar(m); n <- mg_avar_names(m)
  m$avar <- rbind(x[x$name %in% n, , drop = FALSE], mg_df(name = setdiff(n, x$name), init = rep("0", length(setdiff(n, x$name))))); m }
mg_set_avar <- function(m, name, init) { m <- mg_sync_avar(m); k <- match(name, m$avar$name); if (!is.na(k)) m$avar$init[k] <- trimws(as.character(init)); m }
# ---- procedure blocks (Phoenix procedure = sequence { } code)
MG_PROC_WORDS <- c("if", "else", "while", "sleep", "for", "in")
mg_proc <- function(m) { x <- m$proc; if (is.null(x) || !is.data.frame(x)) return(mg_empty()$proc)
  for (cl in names(x)) x[[cl]][is.na(x[[cl]])] <- ""; x[nzchar(trimws(x$code)), , drop = FALSE] }
# the code cleaned: one statement per line, no blank lines, ";" kept inside a line
mg_proc_norm <- function(code) { s <- sub("\\s+$", "", unlist(strsplit(gsub("\r", "", code %||% ""), "\n"))); paste(s[nzchar(trimws(s))], collapse = "\n") }
# names assigned in the code (x = ..., not ==, <=, >=, !=)
mg_proc_lhs <- function(code) { r <- regmatches(code, gregexpr("(?<![A-Za-z0-9_.<>!=])[A-Za-z_][A-Za-z0-9_]*\\s*=(?!=)", code, perl = TRUE))[[1]]
  unique(trimws(sub("=$", "", r))) }
mg_set_proc <- function(m, name, code) { x <- mg_proc(m); x <- x[x$name != name, , drop = FALSE]
  code <- mg_proc_norm(code); if (nzchar(code)) x <- rbind(x, mg_df(name = name, code = code)); m$proc <- x; m }
# the procedure variables: names set by the procedures that are not compartments, nor action variables (declared once)
mg_proc_vars <- function(m) { x <- mg_proc(m); setdiff(unique(unlist(lapply(x$code, mg_proc_lhs))), c(m$cmts$name, mg_avar_names(m), MG_PROC_WORDS)) }
# responses with a BQL flag column (-> ##MAP <Obs>BQL=column) and with any BQL handling (-> Laplacian, not FOCE)
# ---- output tables
mg_tabs <- function(m) { x <- m$tabs; if (is.null(x) || !is.data.frame(x)) return(mg_empty()$tabs)
  for (cl in names(mg_empty()$tabs)) if (!cl %in% names(x)) x[[cl]] <- rep("", nrow(x))
  for (cl in names(x)) x[[cl]][is.na(x[[cl]])] <- ""; x }
mg_csv <- function(x) { v <- trimws(unlist(strsplit(x %||% "", "[,;[:space:]]+"))); v[nzchar(v)] }
# the model variables a table can list: compartments, concentrations, expressions, parameters, action variables
mg_tab_vars <- function(m) unique(c(m$cmts$name, m$cmts$conc[nzchar(m$cmts$conc)], m$defs$name, mg_params(m)$name, mg_avar_names(m), mg_proc_vars(m),
                                     paste0("tad_", m$doses$cmt[m$doses$clock])))
# table(file = "x.csv", time(...), covr(...), dose(...), obs(...), vars, specvar(...), mode = keep): the ##TABLES lines of the .mmdl
mg_table_lines <- function(m) { x <- mg_tabs(m)
  vapply(seq_len(nrow(x)), function(i) { r <- x[i, ]; f <- function(k, v) if (length(v)) sprintf("%s(%s)", k, paste(v, collapse = ", "))
    keep <- identical(r$keep, "yes")
    paste0("table(", paste(c(sprintf("file=\"%s\"", r$file), if (!keep) f("time", mg_csv(r$times)), f("covr", mg_csv(r$covr)), f("dose", intersect(mg_csv(r$dose), m$doses$cmt)),
                             f("obs", intersect(mg_csv(r$obs), m$obs$name)), if (length(mg_csv(r$vars))) paste(mg_csv(r$vars), collapse = ", "), f("specvar", mg_csv(r$spec)),
                             if (keep) "mode = keep"), collapse = ", "), ")") }, "") }
mg_bql_flag_obs <- function(m) { x <- mg_oopt(m); x$obs[x$bql == "flag" & x$obs %in% m$obs$name[!m$obs$err %in% c("cat", "count", "tte", "markov")]] }
mg_has_bql <- function(m) { x <- mg_oopt(m); any(nzchar(x$bql) & x$obs %in% m$obs$name[!m$obs$err %in% c("cat", "count", "tte", "markov")]) }
mg_trans <- function(m) { x <- m$trans; if (is.null(x) || !is.data.frame(x)) mg_empty()$trans else x }
MG_DIST <- c("Gamma", "InverseGaussian", "Weibull")        # distributions of delayInfCpt
mg_dly <- function(m) { x <- m$dly; if (is.null(x) || !is.data.frame(x)) mg_empty()$dly else x }
mg_add_dly <- function(m, cmt, mdt, shape, dist = "Gamma") {
  m$dly <- rbind(mg_dly(m), mg_df(cmt = cmt, mdt = mdt, shape = shape, dist = dist)); m }
#<<< QC piece G01
