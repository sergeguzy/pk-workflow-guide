###############################################################################################
#  QC STEP 19 - Translation NONMEM to RsNLME and back
#
#  Does:      Translates a control stream into PML and a model into a control stream, with
#             a report of what could not be translated.
#  Input:     NONMEM control stream and dataset, or .mdl and dataset
#  Output:    .mdl or .ctl, dataset, _translation_report.txt
#  Check:     Every E, U and W line of the translation report
#
#  Source:    03_mdl_to_mmdl/step3_make_mmdl_from_mdl.R (copied word for word; do not edit
#             here)
#
#  Functions: tr_new, tr_msg, tr_report, tr_recname, tr_nm_records, tr_f2r, tr_upper,
#             tr_nm_code, tr_vars, tr_subst, tr_ifelse, tr_simp, tr_num, tr_same,
#             tr_num_txt, tr_pml_expr, tr_ssa, tr_state, %or%, tr_label, tr_nm_theta,
#             tr_om_tokens, tr_nm_omega, tr_omega_value, tr_omega_fixed, tr_advan,
#             tr_nm2pml, tr_nm_est, tr_pml_statements, tr_split_args, tr_inner, tr_p2r_txt,
#             tr_p2r, tr_nm_num, tr_nm_expr, tr_nm_assign, tr_boolfix, tr_nm_hoist,
#             tr_wrap_nm, tr_pml2nm, tr_D, tr_parse_estargs, tr_parse_map, tr_read_csv,
#             tr_data_nm2rs, tr_nm_dose_cmts, tr_data_rs2nm, tr_write_nm, tr_read_nm,
#             tr_pml_set_final, tr_show_report, tr_mmdl_section, nm_import_route,
#             nm_export_route
###############################################################################################

#>>> QC piece S38: lines 7999-9320 of step3_make_mmdl_from_mdl.R

# ----------------------------------------------------------------------------
# 5b. NONMEM <-> RsNLME translator (start: a NONMEM control stream -> .mdl + dataset;
#     end: the final model -> a NONMEM control stream + dataset; E/U/W/I message codes)
# ----------------------------------------------------------------------------
###############################################################################
#  NONMEM <-> RsNLME TRANSLATOR
#    tr_nm2pml(ctl)           NONMEM control stream -> PML (.mdl) + report + dosing / observation map
#    tr_pml2nm(pml)           PML (.mdl)            -> NONMEM control stream + report + CMT map
#    tr_data_nm2rs(d, tr)     NONMEM dataset  -> RsNLME dataset (one column per dose point / response)
#    tr_data_rs2nm(d, tr, map) RsNLME dataset -> NONMEM dataset (ID TIME AMT CMT EVID MDV DV ...), CMT as in the .ctl
#  Every point that is not a plain translation is a MESSAGE with a code:
#    E-RSNLME-..  the NONMEM feature has NO equivalent in RsNLME   (NONMEM -> RsNLME)
#    E-NONMEM-..  the RsNLME feature has NO equivalent in NONMEM   (RsNLME -> NONMEM)
#    U-..         both have it, but this translator does not write it: to do by hand
#    W-..         translated, with a change or a point to check
#    I-..         information
#  Base R only.
###############################################################################

TR_CODES <- c(
  # ---- NONMEM -> RsNLME: no RsNLME equivalent
  "E-RSNLME-01" = "Verbatim Fortran code (lines starting with \"). RsNLME cannot run Fortran: rewrite this code in PML.",
  "E-RSNLME-02" = "Bayesian estimation (METHOD=BAYES or NUTS). RsNLME has no MCMC Bayesian estimation.",
  "E-RSNLME-03" = "Population mixture model ($MIX). RsNLME has no mixture for general models (only inside count likelihoods).",
  "E-RSNLME-04" = "Priors ($PRIOR, $THETAP, $OMEGAP ...). RsNLME has no prior distributions on the parameters.",
  "E-RSNLME-05" = "Nested random-effect levels ($LEVEL). RsNLME has subject (and occasion) random effects only.",
  "E-RSNLME-06" = "Differential-algebraic equations (ADVAN9 / ADVAN15). PML has no algebraic equation solver.",
  "E-RSNLME-07" = "User Fortran subroutines (OTHER=, $INFN, user PRED/ERROR files). RsNLME cannot call Fortran.",
  "E-RSNLME-09" = "NONMEM-only internal variables (COMRES, COM(), ICALL other than simulation, MIXNUM, IREP ...).",
  # ---- RsNLME -> NONMEM: no NONMEM equivalent
  "E-NONMEM-01" = "Gamma / inverse Gaussian / Weibull distributed delay (delay(), delayInfCpt()). NONMEM has no distributed delay.",
  "E-NONMEM-02" = "Linear interpolation of a covariate (interpolate()). NONMEM uses the value of the record only.",
  "E-NONMEM-03" = "QRPEM / IT2S-EM estimation method. NONMEM has no such method (closest: IMP / ITS).",
  "E-NONMEM-04" = "sequence{} code with sleep() (actions at times not in the data). NONMEM needs MTIME or extra records.",
  "E-NONMEM-05" = "The transit() statement with a non-integer number of compartments (analytic gamma input).",
  "E-NONMEM-06" = "A PML statement with no NONMEM counterpart.",
  # ---- both have it, not written by this translator
  "U-NM2PML-01" = "Control flow that is not IF/ELSE (DO loops, EXIT, RETURN): rewrite by hand.",
  "U-NM2PML-02" = "Model event times (MTIME, MNOW, MPAST): write a sequence{} block with sleep() in PML by hand.",
  "U-NM2PML-03" = "Residual error with this combination of EPS: rewrite with one epsilon per observation.",
  "U-NM2PML-04" = "This ADVAN / TRANS is not translated yet.",
  "U-NM2PML-05" = "A NONMEM function with no PML function here.",
  "U-NM2PML-06" = "A record that is not translated.",
  "U-NM2PML-07" = "Delay differential equations (ADVAN16-18).",
  "U-PML2NM-01" = "A PML statement that this translator does not write in NONMEM yet.",
  "U-PML2NM-02" = "A PML function with no NONMEM function here.",
  # ---- translated, check
  "W-01" = "A variable has no value when no IF branch applies (NONMEM keeps the value of the previous record): 0 is used.",
  "W-02" = "Estimation method mapped to the closest method of the other software.",
  "W-03" = "Exponential residual error: NONMEM linearizes it (proportional), RsNLME fits it on the log scale (LTBS).",
  "W-04" = "One EPS is shared by several observations: each observation gets its own residual error.",
  "W-05" = "Several observations: one response per value of the record type; the dataset gets one column per response.",
  "W-06" = "BLQ (M3) translated: the censoring flag becomes the <Obs>BQL column, the LOQ is in the observation column.",
  "W-07" = "Protective function (PEXP, PLOG ...) replaced by the plain function.",
  "W-08" = "Simulation-only code (ICALL.EQ.4, CALL SIMETA ...) left out.",
  "W-09" = "A random effect declared but not used: left out.",
  "W-10" = "Infusion: NONMEM uses Rn / Dn only for doses with RATE = -1 / -2; in RsNLME rate / duration apply to every dose of that dose point.",
  "W-11" = "Covariate effects written as plain code: the covariate search of RsNLME will not see them as structured effects.",
  "W-12" = "Integer / modulo arithmetic translated with floor(): check the sign convention.",
  "W-13" = "Reset / other events (EVID 2, 3, 4): check the dataset conversion.",
  "W-14" = "Standard errors mapped to the closest option.",
  "W-16" = "Transit absorption written with the Savic (2007) gamma input in $DES: each dose restarts the transit input (RsNLME adds up overlapping doses; same result when the transit input of a dose is over before the next dose).",
  "W-17" = "Action code (dobefore / doafter) written in $PK: the value changes at the dose / observation record and applies from that time on.",
  "W-18" = "Time to event: one record per event / censoring time (DV = 1 event, 0 censored); the survival is computed since the previous record of this event.",
  "W-19" = "Compartments set at an observation (doafter): written as dataset records after the observation (EVID=2 CMT=-k then CMT=k, then AMT=1 into the observed state); a dummy observation compartment is added.",
  "W-20" = paste("Nonparametric step: both run it after the parametric fit. NONMEM $NONPARAMETRIC <-> RsNLME numIterNonParametric (NPEM, here 500 iterations).",
                 "NONMEM puts the support points at the individual etas; Phoenix starts from them and moves their probabilities (and points) by EM:",
                 "the distributions are close, not identical. The parametric estimates are the same."),
  "W-15" = "ADVAN10 (Michaelis-Menten): concentration taken as A1/S1 (S1 = 1 when not set).",
  "I-01" = "Closed-form library model (ADVAN) written as differential equations: same model.",
  "I-02" = "Fixed effect bounds INF / -INF written as no bound.")

tr_new <- function() { e <- new.env(); e$msg <- data.frame(code = character(0), where = character(0), detail = character(0), stringsAsFactors = FALSE); e }
tr_msg <- function(tr, code, where = "", detail = "") {
  if (!nrow(tr$msg[tr$msg$code == code & tr$msg$where == where & tr$msg$detail == detail, ]))
    tr$msg[nrow(tr$msg) + 1L, ] <- c(code, where, detail)
  invisible(NULL) }
tr_report <- function(tr) {
  m <- tr$msg; if (!nrow(m)) return("No message: everything was translated directly.")
  ord <- order(match(substr(m$code, 1, 1), c("E", "U", "W", "I")), m$code)
  m <- m[ord, ]
  c(sprintf("%d message(s): %d error(s) (feature missing on the other side), %d to do by hand, %d warning(s), %d information",
            nrow(m), sum(substr(m$code, 1, 1) == "E"), sum(substr(m$code, 1, 1) == "U"), sum(substr(m$code, 1, 1) == "W"), sum(substr(m$code, 1, 1) == "I")),
    sprintf("%-12s %s%s%s", m$code, TR_CODES[m$code], ifelse(nzchar(m$where), paste0("  [", m$where, "]"), ""), ifelse(nzchar(m$detail), paste0("  ", m$detail), ""))) }

# =============================================================================
#  PART 1: NONMEM -> PML
# =============================================================================
TR_NM_RECORDS <- c("PROBLEM", "INPUT", "DATA", "SUBROUTINES", "MODEL", "PK", "DES", "ERROR", "PRED", "THETA", "OMEGA", "SIGMA",
                   "ESTIMATION", "ESTM", "COVARIANCE", "TABLE", "SIMULATION", "MIX", "PRIOR", "LEVEL", "ABBREVIATED", "INFN", "AES", "AESINITIAL",
                   "SCATTERPLOT", "MSFI", "NONPARAMETRIC", "ETAS", "PHIS", "THETAI", "THETAR", "THETAP", "THETAPV", "OMEGAP", "OMEGAPD", "SIGMAP",
                   "SIGMAPD", "SIZES", "ANNEAL", "DESIGN", "TTDF", "RCOV", "RCOVI", "FORMAT", "OLKJDF", "SLKJDF", "OVARF", "SVARF", "CHAIN",
                   "BIND", "CONTR", "COVR", "OMIT", "SUPER", "WARNINGS", "TOL", "FIND", "SUBS")
tr_recname <- function(nm) { nm <- toupper(nm)
  if (nm %in% TR_NM_RECORDS) return(switch(nm, ESTM = "ESTIMATION", SUBS = "SUBROUTINES", nm))
  if (nchar(nm) >= 3) { k <- TR_NM_RECORDS[startsWith(TR_NM_RECORDS, nm)]; if (length(k)) return(switch(k[1], ESTM = "ESTIMATION", k[1])) }
  nm }

# split a control stream into records: list(name, lines (code without comments), comments, lno)
tr_nm_records <- function(txt) {
  l <- unlist(strsplit(paste(txt, collapse = "\n"), "\r?\n")); l <- sub("^\ufeff", "", l)
  st <- grep("^\\s*\\$[A-Za-z]", l); recs <- list()
  for (i in seq_along(st)) { a <- st[i]; b <- if (i < length(st)) st[i + 1L] - 1L else length(l)
    first <- sub("^\\s*\\$", "", l[a]); nm <- sub("^([A-Za-z]+).*$", "\\1", first)
    body <- c(substring(first, nchar(nm) + 1L), if (b > a) l[(a + 1L):b])
    code <- sub(";.*$", "", body); com <- ifelse(grepl(";", body), sub("^[^;]*;", "", body), "")
    recs[[length(recs) + 1L]] <- list(name = tr_recname(nm), raw = toupper(nm), code = code, com = com, lno = a:b) }
  recs }

# ---- Fortran-like expression -> R language object -------------------------------------------------
TR_NM_FUN <- c(EXP = "exp", DEXP = "exp", LOG = "log", DLOG = "log", ALOG = "log", LOG10 = "log10", DLOG10 = "log10", ALOG10 = "log10",
               SQRT = "sqrt", DSQRT = "sqrt", ABS = "abs", DABS = "abs", SIN = "sin", COS = "cos", TAN = "tan", ASIN = "asin", ACOS = "acos",
               ATAN = "atan", SINH = "sinh", COSH = "cosh", TANH = "tanh", MIN = "min", MAX = "max", DMIN1 = "min", DMAX1 = "max", AMIN1 = "min", AMAX1 = "max",
               PHI = "phi", GAMLN = "lgamm", INT = "tr_int", MOD = "tr_mod", PEXP = "exp", PLOG = "log", PLOG10 = "log10", PSQRT = "sqrt", PDZ = "tr_id",
               PZR = "tr_id", PNP = "tr_id", PHE = "tr_id", PNGZ = "tr_id", PAL = "tr_id", PAR = "tr_id", SIGN = "tr_sign", FLOOR = "floor", CEILING = "ceiling")
tr_f2r <- function(s, tr = NULL, where = "") {
  s0 <- s; s <- trimws(s)
  s <- gsub("(?<![A-Za-z0-9_])([0-9]+\\.?[0-9]*|\\.[0-9]+)[dD]([+-]?[0-9]+)", "\\1e\\2", s, perl = TRUE)
  for (p in list(c("EQ", "=="), c("NE", "!="), c("GE", ">="), c("LE", "<="), c("GT", ">"), c("LT", "<"), c("AND", "&"), c("OR", "|"), c("NOT", "!")))
    s <- gsub(paste0("\\.", p[1], "\\."), paste0(" ", p[2], " "), s, ignore.case = TRUE)
  s <- gsub("/=", "!=", s, fixed = TRUE); s <- gsub("**", "^", s, fixed = TRUE)
  s <- gsub("\\b(THETA|ETA|EPS|ERR|A_0|A|DADT|MU)\\s*\\(\\s*([0-9]+)\\s*\\)", "\\1__\\2", s, ignore.case = TRUE, perl = TRUE)
  s <- gsub("\\bERR__", "EPS__", s, ignore.case = TRUE)
  # functions
  fn <- unique(regmatches(s, gregexpr("[A-Za-z_][A-Za-z0-9_]*(?=\\s*\\()", s, perl = TRUE))[[1]])
  for (f in fn) { F <- toupper(f)
    if (!is.na(TR_NM_FUN[F])) { s <- gsub(paste0("\\b", f, "(?=\\s*\\()"), TR_NM_FUN[[F]], s, perl = TRUE)
      if (F %in% c("PEXP", "PLOG", "PLOG10", "PSQRT", "PDZ", "PZR", "PNP", "PHE", "PNGZ", "PAL", "PAR") && !is.null(tr)) tr_msg(tr, "W-07", where, F)
      if (F %in% c("INT", "MOD") && !is.null(tr)) tr_msg(tr, "W-12", where, F)
    } else if (!is.null(tr)) tr_msg(tr, "U-NM2PML-05", where, f) }
  e <- tryCatch(str2lang(s), error = function(e) NULL)
  if (is.null(e)) stop(sprintf("cannot read the expression '%s'", s0))
  tr_upper(e) }
# NONMEM is case-insensitive: every name in upper case (functions excepted)
tr_upper <- function(e) {
  if (is.name(e)) { n <- as.character(e); if (nzchar(n)) return(as.name(toupper(n))); return(e) }
  if (is.call(e)) { for (i in seq_along(e)[-1]) if (!is.null(e[[i]])) e[[i]] <- tr_upper(e[[i]]); return(e) }
  e }

# ---- abbreviated code -> statement tree --------------------------------------------------------
# statement: list(type = "assign", lhs, rhs, line) | list(type = "if", conds = list(), bodies = list(), else_body, line)
#            | list(type = "skip", what, line)
tr_nm_code <- function(rec, tr) {
  lines <- rec$code; lno <- rec$lno
  # continuation: a line ending with & goes on the next line
  i <- 1L; L <- character(0); N <- integer(0)
  while (i <= length(lines)) { s <- lines[i]; n <- lno[i]
    while (grepl("&\\s*$", s) && i < length(lines)) { i <- i + 1L; s <- paste(sub("&\\s*$", "", s), lines[i]) }
    L <- c(L, s); N <- c(N, n); i <- i + 1L }
  raw <- L; L <- trimws(L)
  for (k in seq_along(L)) if (grepl("^\"", raw[k]) || grepl("^\"", L[k])) { tr_msg(tr, "E-RSNLME-01", sprintf("line %d", N[k]), trimws(raw[k])); L[k] <- "" }
  keep <- nzchar(L); L <- L[keep]; N <- N[keep]
  pos <- 1L
  match_paren <- function(s, from) { d <- 0L; for (j in from:nchar(s)) { ch <- substr(s, j, j); if (ch == "(") d <- d + 1L else if (ch == ")") { d <- d - 1L; if (d == 0L) return(j) } }; NA_integer_ }
  one <- function(s, n) {          # one simple statement (no block IF)
    S <- toupper(s)
    if (grepl("^CALL\\s+(SIMETA|SIMEPS|RANDOM)", S)) { tr_msg(tr, "W-08", sprintf("line %d", n), s); return(list(type = "skip", line = n)) }
    if (grepl("^CALL\\s+(SUPP|PASS|GETETA)", S)) return(list(type = "skip", line = n))
    if (grepl("^(EXIT|RETURN|DO\\b|DOWHILE|END\\s*DO|ENDDO|CONTINUE|GO\\s*TO)", S)) { tr_msg(tr, "U-NM2PML-01", sprintf("line %d", n), s); return(list(type = "skip", line = n)) }
    if (grepl("^(COMRES|COM\\s*\\()", S)) { tr_msg(tr, "E-RSNLME-09", sprintf("line %d", n), s); return(list(type = "skip", line = n)) }
    if (grepl("^MTIME|MNOW|MPAST", S)) { tr_msg(tr, "U-NM2PML-02", sprintf("line %d", n), s); return(list(type = "skip", line = n)) }
    m <- regmatches(s, regexec("^([A-Za-z_][A-Za-z0-9_]*(\\s*\\(\\s*[0-9]+\\s*\\))?)\\s*=(.*)$", s))[[1]]
    if (!length(m)) { tr_msg(tr, "U-NM2PML-06", sprintf("line %d", n), s); return(list(type = "skip", line = n)) }
    lhs <- toupper(gsub("\\s", "", m[2])); lhs <- sub("^(THETA|ETA|EPS|ERR|A_0|A|DADT|MU)\\(([0-9]+)\\)$", "\\1__\\2", lhs)
    list(type = "assign", lhs = lhs, rhs = tr_f2r(m[4], tr, sprintf("line %d", n)), line = n) }
  block <- function(stop_at) {      # reads statements until a token of stop_at (ELSE / ELSEIF / ENDIF)
    out <- list()
    while (pos <= length(L)) { s <- L[pos]; n <- N[pos]; S <- toupper(s)
      if (grepl("^(ELSE\\s*IF|ELSEIF)\\b", S) || grepl("^ELSE$", S) || grepl("^END\\s*IF$", S)) return(out)
      if (grepl("^IF\\s*\\(", S)) {
        j <- match_paren(s, regexpr("\\(", s)); cond <- substr(s, regexpr("\\(", s) + 1L, j - 1L); rest <- trimws(substring(s, j + 1L))
        if (toupper(rest) == "THEN") {                         # block IF
          pos <<- pos + 1L; conds <- list(tr_f2r(cond, tr, sprintf("line %d", n))); bodies <- list(block()); els <- NULL
          repeat { s2 <- L[pos]; S2 <- toupper(s2)
            if (is.na(s2)) break
            if (grepl("^(ELSE\\s*IF|ELSEIF)\\b", S2)) { j2 <- match_paren(s2, regexpr("\\(", s2))
              conds[[length(conds) + 1L]] <- tr_f2r(substr(s2, regexpr("\\(", s2) + 1L, j2 - 1L), tr, sprintf("line %d", N[pos])); pos <<- pos + 1L
              bodies[[length(bodies) + 1L]] <- block(); next }
            if (grepl("^ELSE$", S2)) { pos <<- pos + 1L; els <- block(); next }
            if (grepl("^END\\s*IF$", S2)) { pos <<- pos + 1L; break } }
          out[[length(out) + 1L]] <- list(type = "if", conds = conds, bodies = bodies, else_body = els, line = n)
        } else {                                               # one-line IF
          pos <<- pos + 1L
          out[[length(out) + 1L]] <- list(type = "if", conds = list(tr_f2r(cond, tr, sprintf("line %d", n))), bodies = list(list(one(rest, n))), else_body = NULL, line = n) }
        next }
      out[[length(out) + 1L]] <- one(s, n); pos <<- pos + 1L }
    out }
  block() }

# ---- R expression helpers ------------------------------------------------------------------------
tr_vars <- function(e) all.vars(e)
tr_subst <- function(e, map) {      # map: named list name -> language/symbol
  if (!length(map)) return(e)
  if (is.name(e)) { n <- as.character(e); if (nzchar(n) && !is.null(map[[n]])) return(map[[n]]); return(e) }
  if (is.call(e)) { for (i in seq_along(e)[-1]) if (!is.null(e[[i]])) e[[i]] <- tr_subst(e[[i]], map); return(e) }
  e }
tr_ifelse <- function(c, a, b) { if (identical(a, b)) return(a); as.call(list(as.name("ifelse"), c, a, b)) }
tr_simp <- function(e) {            # light simplification (after D() or substitution)
  if (!is.call(e)) return(e)
  for (i in seq_along(e)[-1]) e[[i]] <- tr_simp(e[[i]])
  f <- as.character(e[[1]]); num <- function(x) is.numeric(x) && length(x) == 1
  if (f == "(" && (is.name(e[[2]]) || num(e[[2]]))) return(e[[2]])
  if (length(e) == 3) { a <- e[[2]]; b <- e[[3]]
    if (f == "*") { if ((num(a) && a == 0) || (num(b) && b == 0)) return(0); if (num(a) && a == 1) return(b); if (num(b) && b == 1) return(a); if (num(a) && num(b)) return(a * b)
      if (num(a) && is.call(b) && identical(b[[1]], as.name("(")) && is.call(b[[2]])) b <- b[[2]]
      if (num(a) && is.call(b) && identical(b[[1]], as.name("*")) && length(b) == 3 && num(b[[2]])) return(tr_simp(call("*", a * b[[2]], b[[3]]))) }
    if (f == "+") { if (num(a) && a == 0) return(b); if (num(b) && b == 0) return(a); if (num(a) && num(b)) return(a + b) }
    if (f == "-") { if (num(b) && b == 0) return(a); if (num(a) && num(b)) return(a - b) }
    if (f == "/") { if (num(a) && a == 0) return(0); if (num(b) && b == 1) return(a) }
    if (f == "^") { if (num(b) && b == 1) return(a); if (num(b) && b == 0) return(1) } }
  if (length(e) == 2 && f == "-" && is.numeric(e[[2]])) return(-e[[2]])
  if (length(e) == 2 && f %in% c("exp", "log", "sqrt") && is.numeric(e[[2]]) && (e[[2]] == 0 || e[[2]] == 1)) return(switch(f, exp = exp(e[[2]]), log = log(e[[2]]), sqrt = sqrt(e[[2]])))
  if (f == "ifelse") { if (isTRUE(e[[2]])) return(e[[3]]); if (identical(e[[2]], FALSE)) return(e[[4]]); if (identical(e[[3]], e[[4]])) return(e[[3]]) }
  e }
# numeric evaluation with random values for every free variable (to compare two expressions)
tr_num <- function(e, vals) { f <- function(x) x
  env <- list2env(as.list(vals), parent = list2env(list(phi = stats::pnorm, lgamm = lgamma, tr_int = trunc, tr_mod = function(a, b) a %% b, tr_id = function(x) x,
                                                         tr_sign = function(a, b) abs(a) * sign(b), ifelse = ifelse, min = min, max = max, sigma = function() 0.7, ilogit = stats::plogis, iprobit = stats::pnorm), parent = baseenv()))
  tryCatch(as.numeric(eval(e, env)), error = function(e) NA_real_) }
tr_same <- function(a, b, vars = unique(c(tr_vars(a), tr_vars(b)))) {
  if (identical(a, b)) return(TRUE)
  ok <- TRUE; for (k in 1:3) { v <- stats::setNames(as.list(stats::runif(length(vars), 0.3, 2.5)), vars)
    x <- tr_num(a, v); y <- tr_num(b, v); if (!is.finite(x) || !is.finite(y) || abs(x - y) > 1e-8 * (1 + abs(x))) ok <- FALSE }
  ok }

# ---- R expression -> PML text --------------------------------------------------------------------
tr_num_txt <- function(x) { s <- if (x == round(x) && abs(x) < 1e15) format(x, scientific = FALSE) else format(signif(x, 12), digits = 12); gsub("e\\+", "e", s) }
tr_pml_expr <- function(e, prec = 0) {
  if (is.name(e)) return(as.character(e))
  if (is.numeric(e)) return(tr_num_txt(e))
  if (is.logical(e)) return(if (isTRUE(e)) "1" else "0")
  if (!is.call(e)) return(deparse(e))
  f <- as.character(e[[1]]); a <- as.list(e)[-1]
  P <- c("||" = 1, "|" = 1, "&&" = 2, "&" = 2, "==" = 3, "!=" = 3, "<" = 4, "<=" = 4, ">" = 4, ">=" = 4, "+" = 5, "-" = 5, "*" = 6, "/" = 6, "^" = 8)
  par <- function(s, p) if (p < prec) paste0("(", s, ")") else s
  if (f == "(") return(paste0("(", tr_pml_expr(a[[1]]), ")"))
  if (f == "ifelse") return(paste0("(", tr_pml_expr(a[[1]]), " ? ", tr_pml_expr(a[[2]]), " : ", tr_pml_expr(a[[3]]), ")"))
  if (f == "tr_int") return(sprintf("(%1$s >= 0 ? floor(%1$s) : ceil(%1$s))", tr_pml_expr(a[[1]], 9)))
  if (f == "tr_mod") return(sprintf("(%1$s - %2$s * floor(%1$s / %2$s))", tr_pml_expr(a[[1]], 6), tr_pml_expr(a[[2]], 7)))
  if (f == "tr_id") return(tr_pml_expr(a[[1]], prec))
  if (f == "tr_sign") return(sprintf("(%2$s >= 0 ? abs(%1$s) : -abs(%1$s))", tr_pml_expr(a[[1]]), tr_pml_expr(a[[2]])))
  if (f == "ceiling") f <- "ceil"
  if (length(a) == 1 && f %in% c("-", "+")) return(par(paste0(f, tr_pml_expr(a[[1]], 7)), 7))
  if (length(a) == 1 && f == "!") return(par(paste0("!", tr_pml_expr(a[[1]], 7)), 7))
  if (length(a) == 2 && !is.na(P[f])) { p <- P[[f]]; op <- switch(f, "&" = "&&", "|" = "||", f)
    l <- tr_pml_expr(a[[1]], if (f == "^") p + 1 else p); r <- tr_pml_expr(a[[2]], if (f %in% c("-", "/", "^")) p + 1 else p)
    sp <- if (f %in% c("*", "/", "^")) " " else " "
    return(par(paste0(l, sp, op, sp, r), p)) }
  paste0(f, "(", paste(vapply(a, tr_pml_expr, ""), collapse = ", "), ")") }

# ---- SSA: the statement tree -> one definition per version of each variable --------------------------
# defs: list of list(name, expr, block, line); cur: env var -> current versioned name
tr_ssa <- function(stmts, st, block, tr) {
  for (s in stmts) {
    if (s$type == "skip") next
    if (s$type == "assign") { rhs <- tr_subst(s$rhs, st$cur_map()); st$define(s$lhs, rhs, block, s$line); next }
    if (s$type == "if") {
      conds <- lapply(s$conds, function(c) tr_subst(c, st$cur_map()))
      before <- st$snapshot(); res <- list()
      bodies <- c(s$bodies, list(s$else_body))
      for (k in seq_along(bodies)) { st$restore(before); if (length(bodies[[k]])) tr_ssa(bodies[[k]], st, block, tr); res[[k]] <- st$snapshot() }
      st$restore(before)
      changed <- unique(unlist(lapply(res, function(r) names(r)[!vapply(names(r), function(v) identical(r[[v]], before[[v]]), NA)])))
      for (v in changed) {
        prev <- if (!is.null(before[[v]])) as.name(before[[v]]) else NULL
        val <- function(k) { r <- res[[k]][[v]]; if (!is.null(r)) as.name(r) else prev }
        e <- val(length(bodies))
        if (is.null(e)) { e <- 0; if (!v %in% c("F_FLAG", "Y") && !startsWith(v, "DADT__")) st$w01(v, s$line) }
        for (k in rev(seq_along(conds))) { a <- val(k); if (is.null(a)) a <- 0; e <- tr_ifelse(conds[[k]], a, e) }
        st$define(v, e, block, s$line) } } }
  invisible(NULL) }
tr_state <- function() {
  defs <- list(); cur <- list(); cnt <- list(); pend <- list()
  list(define = function(v, e, block, line) { if (!is.null(cur[[v]]) && identical(defs[[cur[[v]]]]$expr, e)) return(invisible(NULL))   # same definition again ($DES and $ERROR)
         k <- (cnt[[v]] %or% 0L) + 1L; cnt[[v]] <<- k; nm <- paste0(v, ".v", k)
         defs[[nm]] <<- list(var = v, name = nm, expr = e, block = block, line = line); cur[[v]] <<- nm },
       cur_map = function() lapply(cur, as.name), snapshot = function() cur, restore = function(s) cur <<- s,
       defs = function() defs, cur = function() cur, counts = function() cnt,
       w01 = function(v, line) pend[[length(pend) + 1L]] <<- list(v = v, line = line, name = paste0(v, ".v", (cnt[[v]] %or% 0L) + 1L)), pending = function() pend) }
`%or%` <- function(a, b) if (is.null(a)) b else a

# ---- $THETA / $OMEGA / $SIGMA ------------------------------------------------------------------
tr_label <- function(com) { com <- trimws(com); if (!nzchar(com)) return("")
  w <- regmatches(com, regexpr("[A-Za-z][A-Za-z0-9_]*", com)); if (!length(w)) "" else w }
tr_nm_theta <- function(recs, tr) {
  out <- data.frame(n = integer(0), low = numeric(0), init = numeric(0), up = numeric(0), fix = logical(0), label = character(0), stringsAsFactors = FALSE)
  for (r in recs) for (k in seq_along(r$code)) { s <- r$code[k]; lab <- tr_label(r$com[k])
    s <- gsub("(?<![A-Za-z0-9_])([0-9]+\\.?[0-9]*|\\.[0-9]+)[dD]([+-]?[0-9]+)", "\\1e\\2", s, perl = TRUE)
    toks <- regmatches(s, gregexpr("\\([^)]*\\)(\\s*[xX]\\s*[0-9]+)?|[-+]?[0-9.]+([eE][-+]?[0-9]+)?(\\s*[xX]\\s*[0-9]+)?|FIX(ED)?|-?INF", s, ignore.case = TRUE))[[1]]
    i <- 0L
    for (t in toks) {
      if (grepl("^FIX", t, ignore.case = TRUE)) { if (nrow(out)) out$fix[nrow(out)] <- TRUE; next }
      rep <- 1L; if (grepl("[xX]\\s*[0-9]+$", t)) { rep <- as.integer(sub(".*[xX]\\s*", "", t)); t <- sub("\\s*[xX]\\s*[0-9]+$", "", t) }
      fix <- grepl("FIX", t, ignore.case = TRUE); t <- gsub("FIX(ED)?", "", t, ignore.case = TRUE)
      v <- trimws(strsplit(gsub("[()]", "", t), ",")[[1]]); v <- v[seq_len(min(3, length(v)))]
      val <- function(x) { x <- toupper(trimws(x)); if (!nzchar(x) || x %in% c("-INF", "INF", "-1000000", "1000000")) { if (x %in% c("-INF", "INF")) tr_msg(tr, "I-02"); NA_real_ } else as.numeric(x) }
      lo <- NA; ini <- NA; up <- NA
      if (length(v) == 1) ini <- val(v[1]) else if (length(v) == 2) { lo <- val(v[1]); ini <- val(v[2]) } else { lo <- val(v[1]); ini <- val(v[2]); up <- val(v[3]) }
      for (q in seq_len(rep)) { i <- i + 1L
        out[nrow(out) + 1L, ] <- list(nrow(out) + 1L, lo, ini, up, fix, if (i == 1L) lab else "") } } }
  out }
# the numbers of an $OMEGA / $SIGMA text (upper case): "0.1 (0.2 FIX) (0.3)x2 0.4 FIX" -> v = 0.1 0.2 0.3 0.3 0.4, fix = F T F F T
tr_om_tokens <- function(s) {
  s <- gsub("\\b(DIAGONAL|DIAG|VARIANCE|COVARIANCE|STANDARD|SD|CORRELATION|CORR|CHOLESKY|CHOL|VALUES|UNINT|NOABORT)\\b", " ", s)
  s <- gsub("\\(\\s*([^()]*?)\\s*\\)\\s*X\\s*([0-9]+)", " \\1 #REP\\2 ", s)       # (v)xN
  s <- gsub("[(),]", " ", s); w <- strsplit(trimws(s), "\\s+")[[1]]; w <- w[nzchar(w)]
  v <- numeric(0); fx <- logical(0)
  for (t in w) {
    if (grepl("^FIX", t)) { if (length(fx)) fx[length(fx)] <- TRUE; next }
    if (grepl("^#REP[0-9]+$", t)) { n <- as.integer(sub("#REP", "", t)); v <- c(v, rep(v[length(v)], n - 1L)); fx <- c(fx, rep(fx[length(fx)], n - 1L)); next }
    x <- suppressWarnings(as.numeric(t)); if (is.finite(x)) { v <- c(v, x); fx <- c(fx, FALSE) } }
  list(v = v, fix = fx) }
# $OMEGA / $SIGMA -> list of sections: list(type = diag|block|same, idx = c(...), values, fix)
tr_nm_omega <- function(recs, tr) {
  secs <- list(); n <- 0L; labels <- character(0)
  for (r in recs) {
    s <- paste(r$code, collapse = " "); s <- gsub("(?<![A-Za-z0-9_])([0-9]+\\.?[0-9]*|\\.[0-9]+)[dD]([+-]?[0-9]+)", "\\1e\\2", s, perl = TRUE)
    labs <- vapply(r$com, tr_label, ""); labs <- labs[nzchar(labs)]
    S <- toupper(s)
    sd <- grepl("\\bSD\\b|STANDARD", S); corr <- grepl("CORR", S); chol <- grepl("CHOL", S)
    m <- regmatches(S, regexec("BLOCK\\s*\\(\\s*([0-9]+)\\s*\\)", S))[[1]]
    if (length(m)) { k <- as.integer(m[2]); idx <- n + seq_len(k)
      if (grepl("SAME", S)) { ns <- regmatches(S, regexec("SAME\\s*\\(\\s*([0-9]+)\\s*\\)", S))[[1]]; reps <- if (length(ns)) as.integer(ns[2]) else 1L
        for (q in seq_len(reps)) { idx <- n + seq_len(k); secs[[length(secs) + 1L]] <- list(type = "same", idx = idx, values = NULL, fix = FALSE); n <- n + k }
        next }
      vals <- tr_om_tokens(sub("BLOCK\\s*\\(\\s*[0-9]+\\s*\\)", "", S))$v
      vals <- vals[seq_len(k * (k + 1) / 2)]
      M <- matrix(0, k, k); M[upper.tri(M, diag = TRUE)] <- 0; ii <- 0L
      for (a in 1:k) for (b in 1:a) { ii <- ii + 1L; M[a, b] <- vals[ii]; M[b, a] <- vals[ii] }
      if (chol) { Lm <- M; Lm[upper.tri(Lm)] <- 0; M <- Lm %*% t(Lm) }
      else if (corr) { sdv <- if (sd) diag(M) else sqrt(diag(M)); C <- M; diag(C) <- 1; M <- diag(sdv, k) %*% C %*% diag(sdv, k) }   # correlations off the diagonal
      else if (sd) diag(M) <- diag(M)^2                                                                                        # SD on the diagonal
      v2 <- c(); for (a in 1:k) for (b in 1:a) v2 <- c(v2, M[a, b])
      secs[[length(secs) + 1L]] <- list(type = "block", idx = idx, values = v2, fix = grepl("FIX", S))
      labels <- c(labels, labs[seq_len(min(k, length(labs)))], rep("", max(0, k - length(labs)))); n <- n + k; next }
    # DIAGONAL / plain values: each value with its own FIX
    body <- sub("DIAG(ONAL)?\\s*\\(\\s*[0-9]+\\s*\\)", "", S)
    tk <- tr_om_tokens(body); vals <- tk$v; fx <- tk$fix
    if (sd) vals <- vals^2
    for (q in seq_along(vals)) secs[[length(secs) + 1L]] <- list(type = "diag", idx = n + q, values = vals[q], fix = fx[q])
    labels <- c(labels, labs[seq_len(min(length(vals), length(labs)))], rep("", max(0, length(vals) - length(labs)))); n <- n + length(vals) }
  list(secs = secs, n = n, labels = labels) }
tr_omega_value <- function(om, i, j = i) { for (s in om$secs) { if (s$type == "same" || !(i %in% s$idx && j %in% s$idx)) next
    if (s$type == "diag") return(s$values[1]); a <- match(max(i, j), s$idx); b <- match(min(i, j), s$idx); return(s$values[a * (a - 1) / 2 + b]) }
  # SAME: the values of the block it repeats
  for (q in seq_along(om$secs)) { s <- om$secs[[q]]; if (s$type != "same" || !(i %in% s$idx)) next
    p <- q - 1L; while (p >= 1 && om$secs[[p]]$type == "same") p <- p - 1L
    if (p < 1) return(NA_real_); b0 <- om$secs[[p]]; off <- s$idx[1] - b0$idx[1]
    return(tr_omega_value(om, i - off, j - off)) }
  if (i != j) 0 else NA_real_ }
tr_omega_fixed <- function(om, i) { for (s in om$secs) if (i %in% s$idx) return(isTRUE(s$fix)); FALSE }

# ---- ADVAN / TRANS library: the differential equations -------------------------------------------
# returns list(ncmt, names (cmt number -> PML amount), deriv = named list amount -> R expr, extra = list(name -> expr), needs = c(...), obs, depot)
tr_advan <- function(advan, trans, has, tr) {
  P <- function(x) as.name(x); E <- function(s) str2lang(s)
  k <- list(); ex <- list()
  setk <- function(nm, expr) ex[[nm]] <<- E(expr)
  K <- function(nm) if (has(nm)) nm else NULL
  pick <- function(...) { for (x in c(...)) if (has(x)) return(x); NA_character_ }
  if (advan %in% c(1, 2)) { c1 <- if (advan == 2) 2L else 1L
    if (trans == 2) setk("K_EL", sprintf("CL / %s", pick("V", paste0("V", c1)))) else if (has("K")) setk("K_EL", "K") else stop("ADVAN1/2: K or CL, V needed")
    if (advan == 1) return(list(ncmt = 1, names = c("A1"), deriv = list(A1 = E("-K_EL * A1")), extra = ex, depot = NA, central = 1L))
    return(list(ncmt = 2, names = c("Aa", "A1"), deriv = list(Aa = E("-KA * Aa"), A1 = E("KA * Aa - K_EL * A1")), extra = ex, depot = 1L, central = 2L)) }
  if (advan %in% c(3, 4)) { o <- if (advan == 4) 1L else 0L; vc <- if (advan == 4) "V2" else "V1"; vp <- if (advan == 4) "V3" else "V2"
    kc <- if (advan == 4) c("K23", "K32") else c("K12", "K21")
    if (trans == 4) { setk("K_EL", sprintf("CL / %s", pick(vc, "V"))); setk("K_CP", sprintf("Q / %s", pick(vc, "V"))); setk("K_PC", sprintf("Q / %s", vp)) }
    else if (trans == 3) { setk("K_EL", "CL / V"); setk("K_CP", "Q / V"); setk("K_PC", "Q / (VSS - V)") }
    else if (trans == 5) { setk("K_PC", "(AOB * BETA + ALPHA) / (AOB + 1)"); setk("K_EL", "ALPHA * BETA / K_PC"); setk("K_CP", "ALPHA + BETA - K_PC - K_EL") }
    else if (trans == 6) { setk("K_PC", kc[2]); setk("K_EL", sprintf("ALPHA * BETA / %s", kc[2])); setk("K_CP", sprintf("ALPHA + BETA - %s - K_EL", kc[2])) }
    else { setk("K_EL", "K"); setk("K_CP", kc[1]); setk("K_PC", kc[2]) }
    d <- list(A1 = E("- K_EL * A1 - K_CP * A1 + K_PC * A2"), A2 = E("K_CP * A1 - K_PC * A2"))
    if (advan == 4) return(list(ncmt = 3, names = c("Aa", "A1", "A2"), deriv = c(list(Aa = E("-KA * Aa"), A1 = E("KA * Aa - K_EL * A1 - K_CP * A1 + K_PC * A2")), d[2]), extra = ex, depot = 1L, central = 2L))
    return(list(ncmt = 2, names = c("A1", "A2"), deriv = d, extra = ex, depot = NA, central = 1L)) }
  if (advan %in% c(11, 12)) { a12 <- advan == 12
    vc <- if (a12) "V2" else "V1"; v2 <- if (a12) "V3" else "V2"; v3 <- if (a12) "V4" else "V3"; q2 <- if (a12) "Q3" else "Q2"; q3 <- if (a12) "Q4" else "Q3"
    kk <- if (a12) c("K23", "K32", "K24", "K42") else c("K12", "K21", "K13", "K31")
    if (trans == 4) { setk("K_EL", sprintf("CL / %s", vc)); setk("K_C2", sprintf("%s / %s", q2, vc)); setk("K_2C", sprintf("%s / %s", q2, v2)); setk("K_C3", sprintf("%s / %s", q3, vc)); setk("K_3C", sprintf("%s / %s", q3, v3)) }
    else if (trans == 1) { setk("K_EL", "K"); setk("K_C2", kk[1]); setk("K_2C", kk[2]); setk("K_C3", kk[3]); setk("K_3C", kk[4]) }
    else { tr_msg(tr, "U-NM2PML-04", sprintf("ADVAN%d TRANS%d", advan, trans)); stop(sprintf("ADVAN%d TRANS%d is not translated", advan, trans)) }
    d <- list(A1 = E("- K_EL * A1 - K_C2 * A1 + K_2C * A2 - K_C3 * A1 + K_3C * A3"), A2 = E("K_C2 * A1 - K_2C * A2"), A3 = E("K_C3 * A1 - K_3C * A3"))
    if (a12) { d$A1 <- E("KA * Aa - K_EL * A1 - K_C2 * A1 + K_2C * A2 - K_C3 * A1 + K_3C * A3")
      return(list(ncmt = 4, names = c("Aa", "A1", "A2", "A3"), deriv = c(list(Aa = E("-KA * Aa")), d), extra = ex, depot = 1L, central = 2L)) }
    return(list(ncmt = 3, names = c("A1", "A2", "A3"), deriv = d, extra = ex, depot = NA, central = 1L)) }
  if (advan == 10) { tr_msg(tr, "W-15"); setk("C_MM", if (has("S1")) "A1 / S1" else "A1")
    return(list(ncmt = 1, names = "A1", deriv = list(A1 = E("- VM * C_MM / (KM + C_MM)")), extra = ex, depot = NA, central = 1L)) }
  stop(sprintf("ADVAN%d is not a library model handled here", advan)) }

# ---- the translation -----------------------------------------------------------------------------
tr_nm2pml <- function(ctl, model_name = "nm_model", dose_cmts = NULL) {   # dose_cmts: the CMT values the dataset doses into
  tr <- tr_new(); recs <- tr_nm_records(ctl)
  get <- function(nm) Filter(function(r) r$name == nm, recs)
  codes_of <- function(nm) toupper(paste(unlist(lapply(get(nm), function(r) r$code)), collapse = " "))
  for (r in recs) {
    if (r$name == "MIX") tr_msg(tr, "E-RSNLME-03", "$MIX")
    if (r$name %in% c("PRIOR", "THETAP", "THETAPV", "OMEGAP", "OMEGAPD", "SIGMAP", "SIGMAPD")) tr_msg(tr, "E-RSNLME-04", paste0("$", r$raw))
    if (r$name == "LEVEL") tr_msg(tr, "E-RSNLME-05", "$LEVEL")
    if (r$name == "INFN") tr_msg(tr, "E-RSNLME-07", "$INFN")
    if (r$name == "NONPARAMETRIC") tr_msg(tr, "W-20", "$NONPARAMETRIC", "-> numIterNonParametric=500")
    if (r$name %in% c("AES", "AESINITIAL")) tr_msg(tr, "E-RSNLME-06", paste0("$", r$raw)) }
  # ---- $PROBLEM, $INPUT, $DATA
  pr <- get("PROBLEM"); prob <- if (length(pr)) trimws(paste(pr[[1]]$code, collapse = " ")) else ""
  inp <- unlist(lapply(get("INPUT"), function(r) strsplit(trimws(paste(r$code, collapse = " ")), "[ ,\t]+")[[1]])); inp <- inp[nzchar(inp)]
  RES <- c("ID", "TIME", "DV", "AMT", "RATE", "EVID", "MDV", "CMT", "SS", "II", "ADDL", "DATE", "DAT1", "DAT2", "DAT3", "L1", "L2", "PCMT", "CALL", "CONT")
  lab <- toupper(sub("=.*", "", inp)); itm <- toupper(ifelse(grepl("=", inp), sub(".*=", "", inp), lab))
  # NAME=DROP / DROP=NAME, CP=DV (label CP, data item DV)
  sw <- lab %in% RES & !itm %in% c(RES, "DROP", "SKIP") & grepl("=", inp); tmp <- lab[sw]; lab[sw] <- itm[sw]; itm[sw] <- tmp
  cols <- data.frame(label = lab, item = itm, stringsAsFactors = FALSE)
  cols$drop <- cols$item %in% c("DROP", "SKIP"); cols$reserved <- cols$item %in% RES
  datavars <- unique(c(cols$label[!cols$drop], cols$item[!cols$drop & cols$reserved]))
  dvnames <- unique(c("DV", cols$label[cols$item == "DV"]))
  if (any(cols$item %in% c("DATE", "DAT1", "DAT2", "DAT3") & !cols$drop)) tr_msg(tr, "W-13", "$INPUT", "date column: convert the dates to a time column")
  dat <- trimws(paste(unlist(lapply(get("DATA"), function(r) r$code)), collapse = " "))
  datafile <- if (nzchar(dat)) gsub("^[\"']|[\"']$", "", sub("^\\s*(\"[^\"]+\"|'[^']+'|[^ ]+).*$", "\\1", dat)) else ""
  # ---- $SUBROUTINES
  sub_s <- codes_of("SUBROUTINES")
  advan <- if (grepl("ADVAN", sub_s)) as.integer(sub(".*ADVAN\\s*([0-9]+).*", "\\1", sub_s)) else NA_integer_
  trans <- if (grepl("TRANS", sub_s)) as.integer(sub(".*TRANS\\s*([0-9]+).*", "\\1", sub_s)) else 1L
  if (grepl("OTHER\\s*=|\\bPRED\\s*=|\\bERROR\\s*=|\\bPK\\s*=|\\bDES\\s*=", sub_s)) tr_msg(tr, "E-RSNLME-07", "$SUBROUTINES", sub_s)
  if (isTRUE(advan %in% c(9, 15))) tr_msg(tr, "E-RSNLME-06", paste0("ADVAN", advan))
  if (isTRUE(advan %in% 16:18)) tr_msg(tr, "U-NM2PML-07", paste0("ADVAN", advan))
  if (isTRUE(advan %in% c(5, 7))) tr_msg(tr, "U-NM2PML-04", paste0("ADVAN", advan), "general linear model: write it with $DES (ADVAN13) first")
  # ---- $MODEL compartments
  mod <- codes_of("MODEL")
  comps <- regmatches(mod, gregexpr("COMP\\s*=?\\s*\\(([^)]*)\\)", mod))[[1]]
  cmt_names <- character(0); defdose <- NA_integer_; defobs <- NA_integer_
  for (q in seq_along(comps)) { inner <- sub("^COMP\\s*=?\\s*\\(", "", sub("\\)$", "", comps[q])); w <- strsplit(trimws(inner), "[ ,]+")[[1]]
    cmt_names <- c(cmt_names, if (grepl("^[A-Z][A-Z0-9_]*$", w[1]) && !w[1] %in% c("DEFDOSE", "DEFOBS", "DEFOBSERVATION", "DEFDOS")) w[1] else paste0("A", q))
    if (any(grepl("^DEFDOS", w))) defdose <- q; if (any(grepl("^DEFOBS", w))) defobs <- q }
  ncomp <- suppressWarnings(as.integer(sub(".*NCOMP(ARTMENTS)?\\s*=\\s*([0-9]+).*", "\\2", mod)))
  if (!length(comps) && isTRUE(is.finite(ncomp))) cmt_names <- paste0("A", seq_len(ncomp))
  # ---- $THETA, $OMEGA, $SIGMA
  th <- tr_nm_theta(get("THETA"), tr); om <- tr_nm_omega(get("OMEGA"), tr); sg <- tr_nm_omega(get("SIGMA"), tr)
  # ---- abbreviated code -> SSA definitions
  st <- tr_state()
  for (b in c("PK", "PRED", "DES", "ERROR")) for (r in get(b)) tr_ssa(tr_nm_code(r, tr), st, b, tr)
  defs <- st$defs(); cur <- st$cur(); cnt <- st$counts()
  if (!length(defs)) stop("no $PK / $PRED / $ERROR code found")
  is_pred <- length(get("PRED")) > 0
  icall_false <- function(e) { if (!is.call(e)) return(e); for (i in seq_along(e)[-1]) e[[i]] <- icall_false(e[[i]])
    if (identical(e[[1]], as.name("ifelse")) && "ICALL" %in% all.vars(e[[2]])) { tr_msg(tr, "W-08", "", "IF (ICALL ...)")
      v <- setdiff(all.vars(e[[2]]), "ICALL"); r <- tr_num(e[[2]], c(list(ICALL = 2), stats::setNames(as.list(rep(1, length(v))), v)))
      return(if (isTRUE(r == 1)) e[[3]] else e[[4]]) }
    e }
  for (n in names(defs)) defs[[n]]$expr <- tr_simp(icall_false(defs[[n]]$expr))
  if (any(vapply(defs, function(d) any(c("NEWIND", "IREP", "MIXNUM", "MIXEST", "IERPR") %in% all.vars(d$expr)), NA))) tr_msg(tr, "E-RSNLME-09", "", "NEWIND / IREP / MIXNUM")
  defnames <- names(defs)
  finalname <- function(nm) { v <- defs[[nm]]$var; k <- as.integer(sub(".*\\.v", "", nm)); if (k == cnt[[v]]) v else paste0(v, "_v", k) }
  # ---- names of THETA / ETA: comment label, else the variable they define
  theta_lab <- function(i) { l <- if (i <= nrow(th)) th$label[i] else ""
    if (!nzchar(l)) for (d in defs) if (identical(d$expr, as.name(paste0("THETA__", i)))) { l <- sub("^TV", "", d$var); break }
    if (!nzchar(l)) for (d in defs) { v <- all.vars(d$expr); if (paste0("THETA__", i) %in% v && sum(grepl("^THETA__", v)) == 1 && !any(grepl("^EPS__", v))) { l <- sub("^TV", "", d$var); break } }
    if (!nzchar(l)) l <- paste0("THETA", i); sub("^(tv|TV)(?=[A-Za-z])", "", gsub("[^A-Za-z0-9_]", "_", l), perl = TRUE) }
  eta_lab <- function(i) { l <- if (i <= length(om$labels)) om$labels[i] else ""
    l <- sub("^n(?=[A-Z])", "", sub("^(IIV|BSV|ETA|OMEGA|OM)_?", "", l, ignore.case = TRUE), perl = TRUE)
    if (!nzchar(l) || grepl("^[0-9]*$", l)) { l <- ""; for (d in defs) if (paste0("ETA__", i) %in% all.vars(d$expr)) { l <- sub("^TV", "", d$var); break } }
    if (!nzchar(l)) l <- paste0("ETA", i); gsub("[^A-Za-z0-9_]", "_", l) }
  uniq <- function(x) { for (i in seq_along(x)) if (i > 1 && x[i] %in% x[seq_len(i - 1)]) { k <- 2L; while (paste0(x[i], k) %in% x) k <- k + 1L; x[i] <- paste0(x[i], k) }; x }
  th_names <- uniq(paste0("tv", vapply(seq_len(nrow(th)), theta_lab, ""))); eta_names <- uniq(paste0("n", vapply(seq_len(om$n), eta_lab, "")))

  # ---- static (parameter) or dynamic (time / state / record) definitions
  DATAREC <- c("DV", "MDV", "EVID", "AMT", "CMT", "RATE", "F_FLAG", "Y", "TIME", "T", "F", dvnames)
  memo <- new.env()
  dyn <- function(nm) { if (!is.null(memo[[nm]])) return(memo[[nm]]); d <- defs[[nm]]; v <- all.vars(d$expr)
    r <- any(grepl("^(EPS|A)__", v)) || any(v %in% DATAREC) || d$block == "DES" || d$var %in% c("Y", "F_FLAG") || grepl("^(DADT|A_0)__", d$var)
    if (!r) for (x in intersect(v, defnames)) if (dyn(x)) { r <- TRUE; break }
    memo[[nm]] <- r; r }
  deps <- function(x) intersect(all.vars(defs[[x]]$expr), defnames)
  inline_ex <- function(e, stop) { repeat { v <- setdiff(intersect(all.vars(e), defnames), stop); if (!length(v)) return(tr_simp(e))
      e <- tr_subst(e, stats::setNames(lapply(v, function(x) defs[[x]]$expr), v)) } }
  struct_names <- c("CL", "V", "V1", "V2", "V3", "V4", "Q", "Q2", "Q3", "Q4", "KA", "K", "K12", "K21", "K13", "K31", "K23", "K32", "K24", "K42",
                    "VSS", "ALPHA", "BETA", "AOB", "VM", "KM", paste0("S", 1:9), paste0("ALAG", 1:9), paste0("F", 1:9), paste0("R", 1:9), paste0("D", 1:9))
  # what the model needs: Y, F_FLAG, DADT, A_0, the library parameters and the dosing parameters
  lib_par <- intersect(struct_names, names(cur))
  start <- unlist(c(cur[c("Y", "F_FLAG")], cur[grepl("^(DADT|A_0)__", names(cur))], cur[lib_par]))
  needed <- character(0); todo <- unname(start)
  while (length(todo)) { x <- todo[1]; todo <- todo[-1]; if (x %in% needed) next; needed <- c(needed, x); todo <- c(todo, deps(x)) }
  dynset <- needed[vapply(needed, dyn, NA)]
  proots <- unique(c(intersect(unlist(cur[lib_par]), needed[!vapply(needed, dyn, NA)]), unlist(lapply(dynset, function(x) Filter(function(y) !dyn(y), deps(x))))))
  # a static definition with THETA / ETA in its own expression -> stparm (its static dependencies inlined);
  # without -> plain code, and its static dependencies are looked at in turn (e.g. S2 = V2: code, V2: stparm)
  stp <- list(); code_expr <- list(); todo <- proots; seen <- character(0)
  while (length(todo)) { x <- todo[1]; todo <- todo[-1]; if (x %in% seen) next; seen <- c(seen, x)
    if (any(grepl("^(THETA|ETA)__", all.vars(defs[[x]]$expr)))) stp[[x]] <- inline_ex(defs[[x]]$expr, character(0))
    else { code_expr[[x]] <- defs[[x]]$expr; todo <- c(todo, Filter(function(y) !dyn(y), deps(x))) } }
  for (x in dynset) code_expr[[x]] <- defs[[x]]$expr
  code_order <- defnames[defnames %in% names(code_expr)]
  # THETA / ETA left in code -> one wrapper stparm each
  wrap <- list(); left <- unique(unlist(lapply(code_expr, all.vars))); left <- sort(left[grepl("^(THETA|ETA)__", left)])
  allvars <- unique(vapply(defs, `[[`, "", "var"))
  for (v in left) { i <- as.integer(sub(".*__", "", v)); wn <- if (startsWith(v, "THETA")) sub("^tv", "", th_names[i]) else paste0("E", sub("^n", "", eta_names[i]))
    while (wn %in% c(allvars, unlist(wrap))) wn <- paste0(wn, "_P")
    wrap[[v]] <- wn; stp[[paste0("__wrap_", wn)]] <- as.name(v) }
  if (any(grepl("^ETA__", left))) tr_msg(tr, "W-11", "", paste(unlist(wrap[grepl("^ETA__", names(wrap))]), collapse = ", "))
  # ---- name maps
  lib <- NULL
  if (isTRUE(advan %in% c(1:4, 10:12))) {
    lib <- tryCatch(tr_advan(advan, trans, function(nm) !is.null(cur[[nm]]), tr), error = function(e) { tr_msg(tr, "U-NM2PML-04", sprintf("ADVAN%d TRANS%d", advan, trans), conditionMessage(e)); NULL })
    if (!is.null(lib)) { cmt_names <- lib$names; tr_msg(tr, "I-01", sprintf("ADVAN%d TRANS%d", advan, trans)) } }
  ncm <- length(cmt_names)
  nm_map <- stats::setNames(lapply(defnames, function(x) as.name(finalname(x))), defnames)
  sym_map <- c(stats::setNames(lapply(th_names, as.name), sprintf("THETA__%d", seq_len(nrow(th)))),
               stats::setNames(lapply(eta_names, as.name), sprintf("ETA__%d", seq_len(om$n))),
               stats::setNames(lapply(cmt_names, as.name), sprintf("A__%d", seq_len(ncm))), list(T = as.name("t"), TIME = as.name("t")))
  # in code, THETA / ETA are their wrapper stparm; in a stparm, the fixef / ranef themselves
  full_map <- function(e, wrapped = TRUE) { e <- tr_subst(e, nm_map); if (wrapped) e <- tr_subst(e, lapply(wrap, as.name)); tr_subst(e, sym_map) }

  # ---- observations from Y
  if (is.null(cur[["Y"]])) stop("no Y found in $ERROR / $PRED")
  est_s <- codes_of("ESTIMATION")
  lik_all <- if (grepl("-2LL|-2LOGLIK", est_s)) 2 else if (grepl("LIKE", est_s)) 1 else 0
  expand_v <- function(e, v) { repeat { vv <- all.vars(e)[startsWith(all.vars(e), paste0(v, ".v"))]; if (!length(vv)) return(e)
      e <- tr_subst(e, stats::setNames(lapply(vv, function(x) defs[[x]]$expr), vv)) } }
  yexpr <- tr_simp(expand_v(as.name(cur[["Y"]]), "Y"))
  ffexpr <- if (!is.null(cur[["F_FLAG"]])) tr_simp(expand_v(as.name(cur[["F_FLAG"]]), "F_FLAG")) else 0
  leaves <- function(e, conds = list()) {
    if (is.call(e) && identical(e[[1]], as.name("ifelse"))) return(c(leaves(e[[3]], c(conds, list(list(c = e[[2]], v = TRUE)))), leaves(e[[4]], c(conds, list(list(c = e[[2]], v = FALSE))))))
    list(list(conds = conds, expr = e)) }
  spec <- function(e, conds) { if (!is.call(e)) return(e)
    if (identical(e[[1]], as.name("ifelse"))) for (k in conds) if (identical(e[[2]], k$c)) return(spec(if (k$v) e[[3]] else e[[4]], conds))
    for (i in seq_along(e)[-1]) e[[i]] <- spec(e[[i]], conds); tr_simp(e) }
  lv <- leaves(yexpr)
  for (i in seq_along(lv)) { ff <- spec(ffexpr, lv[[i]]$conds)
    lv[[i]]$kind <- if (isTRUE(ff == 2) || lik_all == 2) "m2ll" else if (isTRUE(ff == 1) || lik_all == 1) "lik" else "cont"
    lv[[i]]$blank <- identical(lv[[i]]$expr, 0) && length(lv[[i]]$conds) > 0 }
  lv <- Filter(function(L) !L$blank, lv)
  # BLQ (M3): a condition whose TRUE side is a likelihood with phi() and FALSE side continuous (or the reverse)
  allc <- unique(unlist(lapply(lv, function(L) lapply(L$conds, function(k) k$c)), recursive = FALSE))
  blq <- NULL
  for (c0 in allc) { side <- function(v) Filter(function(L) any(vapply(L$conds, function(k) identical(k$c, c0) && k$v == v, NA)), lv)
    a <- side(TRUE); b <- side(FALSE); isl <- function(S) length(S) && all(vapply(S, function(L) L$kind == "lik" && "phi" %in% all.names(L$expr), NA))
    isc <- function(S) length(S) && all(vapply(S, function(L) L$kind == "cont", NA))
    if (isl(a) && isc(b)) { blq <- list(c = c0, v = TRUE); break }; if (isl(b) && isc(a)) { blq <- list(c = c0, v = FALSE); break } }
  if (!is.null(blq)) { lv <- Filter(function(L) !any(vapply(L$conds, function(k) identical(k$c, blq$c) && k$v == blq$v, NA)), lv)
    tr_msg(tr, "W-06", "", paste("censored when", if (blq$v) tr_pml_expr(full_map(blq$c)) else paste0("!(", tr_pml_expr(full_map(blq$c)), ")"))) }
  # one observation per value of a record-type column (CMT, DVID ...): the TRUE conditions on a data column other than DV
  keyc <- function(k) { v <- all.vars(k$c); k$v && length(v) == 1 && v %in% setdiff(datavars, dvnames) && !(!is.null(blq) && identical(k$c, blq$c)) }
  sig <- vapply(lv, function(L) paste(vapply(Filter(keyc, L$conds), function(k) paste(deparse(k$c), collapse = ""), ""), collapse = " & "), "")
  groups <- unique(sig); obs <- list()
  for (g in groups) { Ls <- lv[sig == g]; L1 <- Ls[[1]]
    kc <- Filter(function(k) { v <- all.vars(k$c); length(v) == 1 && v %in% setdiff(datavars, dvnames) && !(!is.null(blq) && identical(k$c, blq$c)) }, L1$conds)
    if (!is.null(blq)) kc <- c(kc, list(list(c = blq$c, v = !blq$v)))
    e <- spec(yexpr, kc); kind <- if (any(vapply(Ls, function(L) L$kind != "cont", NA))) Ls[[which(vapply(Ls, function(L) L$kind != "cont", NA))[1]]]$kind else "cont"
    key <- Filter(keyc, L1$conds)
    # its records: the TRUE record-type conditions, else NOT(the FALSE ones) (the ELSE branch)
    allk <- Filter(function(k) { v <- all.vars(k$c); length(v) == 1 && v %in% setdiff(datavars, dvnames) && !(!is.null(blq) && identical(k$c, blq$c)) }, L1$conds)
    if (length(key)) allk <- key
    cond <- paste(vapply(allk, function(k) if (k$v) paste(deparse(k$c), collapse = "") else paste0("!(", paste(deparse(k$c), collapse = ""), ")"), ""), collapse = " & ")
    nm <- if (length(key) == 1 && is.call(key[[1]]$c) && identical(key[[1]]$c[[1]], as.name("==")) && is.numeric(key[[1]]$c[[3]]))
      paste0(all.vars(key[[1]]$c), format(key[[1]]$c[[3]])) else if (!length(key) && length(allk)) paste0(all.vars(allk[[1]]$c)[1], "other") else ""
    obs[[length(obs) + 1L]] <- list(name = nm, key = key, cond = cond, expr = e, kind = kind, blq = !is.null(blq)) }
  if (length(obs) > 1) { ok <- order(vapply(obs, function(o) { v <- suppressWarnings(as.numeric(sub("^[A-Za-z_]+", "", o$name))); if (is.na(v)) Inf else v }, 0)); obs <- obs[ok] }   # in the order of the record type (DVID 1, 2, ...)
  if (length(obs) == 1) obs[[1]]$name <- if (obs[[1]]$kind == "cont") "CObs" else "Obs"
  else { tr_msg(tr, "W-05"); nms <- vapply(obs, function(o) if (nzchar(o$name)) paste0("Obs_", o$name) else "", "")
    nms[!nzchar(nms) | duplicated(nms)] <- paste0("Obs", which(!nzchar(nms) | duplicated(nms))); for (i in seq_along(obs)) obs[[i]]$name <- nms[i] }

  # ---- residual error / likelihood of each observation
  sig_sd <- function(k) sqrt(tr_omega_value(sg, k)); sig_fix <- function(k) tr_omega_fixed(sg, k)
  fmt <- function(x) format(signif(x, 6), scientific = FALSE, drop0trailing = TRUE)
  err_lines <- character(0); obs_lines <- character(0); extra_stp <- character(0); extra_fix <- character(0); eps_used <- list(); obs_vars <- character(0)
  for (o in obs) { e <- o$expr; on <- o$name; bq <- if (isTRUE(o$blq)) ", bql" else ""
    obs_vars <- c(obs_vars, all.vars(e))
    if (o$kind != "cont") { ll <- if (o$kind == "lik") call("log", e) else tr_simp(call("*", -0.5, e))
      obs_lines <- c(obs_lines, sprintf("\tLL(%s, %s)", on, tr_pml_expr(full_map(tr_subst(ll, stats::setNames(rep(list(as.name(on)), length(dvnames)), dvnames)))))); next }
    epv <- sort(unique(grep("^EPS__", all.vars(e), value = TRUE)))
    if (!length(epv)) { tr_msg(tr, "U-NM2PML-03", on, "Y has no EPS"); next }
    for (k in epv) eps_used[[k]] <- c(eps_used[[k]], on)
    zero <- stats::setNames(rep(list(0), length(epv)), epv)
    M <- tr_simp(tr_subst(e, zero)); en <- if (on == "CObs") "CEps" else paste0(on, "Eps"); msd <- if (on == "CObs") "CMultStdev" else paste0(on, "MultStdev")
    g <- lapply(epv, function(k) tr_simp(tr_subst(tr_simp(tr_D(e, k)), zero)))
    vv <- all.vars(e)
    lin <- all(vapply(epv, function(k) { d <- tr_D(e, k); ok <- TRUE
      for (z in 1:2) { v0 <- stats::setNames(as.list(stats::runif(length(vv), 0.5, 1.5)), vv); a <- v0; a[[k]] <- 0.2; b <- v0; b[[k]] <- 0.9
        x1 <- tr_num(d, a); x2 <- tr_num(d, b); if (!isTRUE(abs(x1 - x2) < 1e-9 * (1 + abs(x1)))) ok <- FALSE }; ok }, NA))
    Mt <- tr_pml_expr(full_map(M)); ks <- as.integer(sub(".*__", "", epv))
    if (!lin && length(epv) == 1 && tr_same(e, call("*", M, call("exp", as.name(epv))))) {
      tr_msg(tr, "W-03", on); err_lines <- c(err_lines, sprintf("\terror(%s%s = %s)", en, if (sig_fix(ks)) "(freeze)" else "", fmt(sig_sd(ks))))
      obs_lines <- c(obs_lines, sprintf("\tobserve(%s = %s * exp(%s)%s)", on, tr_pml_expr(full_map(M), 6), en, bq)); next }
    if (!lin || length(epv) > 2) { tr_msg(tr, "U-NM2PML-03", on, tr_pml_expr(e)); next }
    if (length(epv) == 1) { g1 <- g[[1]]
      err_lines <- c(err_lines, sprintf("\terror(%s%s = %s)", en, if (sig_fix(ks)) "(freeze)" else "", fmt(sig_sd(ks))))
      rhs <- if (identical(g1, 1)) sprintf("%s + %s", Mt, en) else if (tr_same(g1, M)) sprintf("%s * (1 + %s)", tr_pml_expr(full_map(M), 6), en)
             else sprintf("%s + %s * %s", Mt, tr_pml_expr(full_map(g1), 6), en)
      obs_lines <- c(obs_lines, sprintf("\tobserve(%s = %s%s)", on, rhs, bq)); next }
    if (isTRUE(abs(tr_omega_value(sg, ks[1], ks[2])) > 0)) { tr_msg(tr, "U-NM2PML-03", on, "correlated EPS"); next }
    cj <- which(vapply(g, is.numeric, NA)); if (!length(cj)) { tr_msg(tr, "U-NM2PML-03", on, tr_pml_expr(e)); next }
    a <- cj[1]; b <- setdiff(1:2, a)
    # second EPS with SIGMA 1 FIX: its coefficient is the SD; |M| * P (or sqrt(M^2) * P) gives back the usual RsNLME form with P
    gb <- g[[b]]; if (is.name(gb) && !is.null(defs[[as.character(gb)]])) gb <- defs[[as.character(gb)]]$expr
    if (sig_fix(ks[b]) && isTRUE(abs(sig_sd(ks[b]) - 1) < 1e-12)) {
      err_lines <- c(err_lines, sprintf("\terror(%s%s = %s)", en, if (sig_fix(ks[a])) "(freeze)" else "", fmt(abs(g[[a]]) * sig_sd(ks[a]))))
      am <- function(x) is.call(x) && ((identical(x[[1]], as.name("abs")) && length(x) == 2) || (identical(x[[1]], as.name("sqrt")) && is.call(x[[2]]) && identical(x[[2]][[1]], as.name("^")) && identical(x[[2]][[3]], 2)))
      inner <- function(x) if (identical(x[[1]], as.name("abs"))) x[[2]] else x[[2]][[2]]
      if (is.call(gb) && identical(gb[[1]], as.name("*")) && (am(gb[[2]]) || am(gb[[3]]))) { X <- if (am(gb[[2]])) inner(gb[[2]]) else inner(gb[[3]]); P <- if (am(gb[[2]])) gb[[3]] else gb[[2]]
        obs_lines <- c(obs_lines, sprintf("\tobserve(%s = %s + %s * sqrt(1 + %s^2 * (%s / sigma())^2)%s)", on, Mt, en, tr_pml_expr(full_map(X), 9), tr_pml_expr(full_map(P), 9), bq)) }
      else obs_lines <- c(obs_lines, sprintf("\tobserve(%s = %s + %s * sqrt(1 + (%s / sigma())^2)%s)", on, Mt, en, tr_pml_expr(full_map(g[[b]])), bq))
      next }
    err_lines <- c(err_lines, sprintf("\terror(%s%s = %s)", en, if (sig_fix(ks[a])) "(freeze)" else "", fmt(abs(g[[a]]) * sig_sd(ks[a]))))
    gbt <- if (tr_same(g[[b]], M)) sprintf("%s^2", tr_pml_expr(full_map(M), 9)) else sprintf("(%s)^2", tr_pml_expr(full_map(g[[b]])))
    obs_lines <- c(obs_lines, sprintf("\tobserve(%s = %s + %s * sqrt(1 + %s * (%s / sigma())^2)%s)", on, Mt, en, gbt, msd, bq))
    extra_stp <- c(extra_stp, sprintf("\tstparm(%s = tv%s)", msd, msd))
    extra_fix <- c(extra_fix, sprintf("\tfixef(tv%s%s = c(0, %s, ))", msd, if (sig_fix(ks[b])) "(freeze)" else "", fmt(sig_sd(ks[b])))) }
  for (k in names(eps_used)) if (length(unique(eps_used[[k]])) > 1) tr_msg(tr, "W-04", sub("EPS__", "EPS(", paste0(k, ")")))
  # code needed by the observations / derivatives / dosing: the closure of their variables
  keep <- character(0); todo <- intersect(unique(c(obs_vars, unlist(lapply(cur[grepl("^(DADT|A_0)__", names(cur))], function(x) deps(x))),
                                                   unlist(cur[grepl("^(DADT|A_0)__", names(cur))]), unlist(cur[lib_par]))), defnames)
  while (length(todo)) { x <- todo[1]; todo <- todo[-1]; if (x %in% keep) next; keep <- c(keep, x); if (!x %in% names(stp)) todo <- c(todo, intersect(all.vars(code_expr[[x]] %or% defs[[x]]$expr), defnames)) }
  for (p in st$pending()) if (p$name %in% keep) tr_msg(tr, "W-01", sprintf("line %d", p$line), p$v)

  # ---- the PML
  out <- character(0); W <- function(...) out <<- c(out, ...)
  W(paste0(model_name, "() {"), sprintf("\t# translated from NONMEM by the PK workflow app (%s)", format(Sys.Date())))
  if (nzchar(prob)) W(paste0("\t# $PROBLEM ", prob))
  W(sprintf("\t# compartments: %s", if (ncm) paste(sprintf("CMT %d = %s", seq_len(ncm), cmt_names), collapse = ", ") else "none"))
  dose_cmt <- if (ncm) (if (!is.null(lib) || !is.finite(defdose)) 1L else defdose) else integer(0)
  for (n in 1:9) if (any(c(paste0("ALAG", n), paste0("F", n), paste0("R", n), paste0("D", n)) %in% names(cur))) dose_cmt <- c(dose_cmt, n)
  if (length(dose_cmts)) dose_cmt <- c(dose_cmt, as.integer(dose_cmts[is.finite(dose_cmts) & dose_cmts > 0]))
  dose_cmt <- sort(unique(dose_cmt[dose_cmt <= ncm]))
  write_code <- function(blocks) for (x in code_order) { d <- defs[[x]]
    if (!x %in% keep || !d$block %in% blocks || d$var %in% c("Y", "F_FLAG") || grepl("^(DADT|A_0)__", d$var)) next
    W(sprintf("\t%s = %s", finalname(x), tr_pml_expr(full_map(code_expr[[x]])))) }
  write_code(c("PK", "PRED", "DES"))
  if (!is.null(lib)) { for (n in names(lib$extra)) W(sprintf("\t%s = %s", n, tr_pml_expr(full_map(lib$extra[[n]]))))
    for (a in names(lib$deriv)) W(sprintf("\tderiv(%s = %s)", a, tr_pml_expr(full_map(lib$deriv[[a]]))))
  } else for (n in seq_len(ncm)) { v <- cur[[paste0("DADT__", n)]]
    W(sprintf("\tderiv(%s = %s)", cmt_names[n], if (!is.null(v)) tr_pml_expr(full_map(code_expr[[v]] %or% defs[[v]]$expr)) else "0")) }
  if (!ncm) W("\tderiv(Dtime = 1)                  # no compartment: one equation makes the model time t available")
  a0 <- names(cur)[startsWith(names(cur), "A_0__")]
  if (length(a0)) { W("\tsequence {"); for (v in a0) { n <- as.integer(sub(".*__", "", v)); W(sprintf("\t\t%s = %s", cmt_names[n], tr_pml_expr(full_map(defs[[cur[[v]]]]$expr)))) }; W("\t}") }
  for (n in dose_cmt) { op <- character(0)
    if (!is.null(cur[[paste0("ALAG", n)]])) op <- c(op, sprintf("tlag = ALAG%d", n))
    if (!is.null(cur[[paste0("F", n)]])) op <- c(op, sprintf("bioavail = F%d", n))
    if (!is.null(cur[[paste0("R", n)]])) { op <- c(op, sprintf("rate = R%d", n)); tr_msg(tr, "W-10", paste0("R", n)) }
    else if (!is.null(cur[[paste0("D", n)]])) { op <- c(op, sprintf("duration = D%d", n)); tr_msg(tr, "W-10", paste0("D", n)) }
    W(sprintf("\tdosepoint(%s%s)", cmt_names[n], if (length(op)) paste0(", ", paste(op, collapse = ", ")) else "")) }
  obs_c <- if (!is.null(lib)) lib$central else if (is.finite(defobs)) defobs else 1L
  usesF <- any(vapply(c(code_expr[intersect(names(code_expr), keep)], lapply(obs, `[[`, "expr")), function(e) "F" %in% all.vars(e), NA))
  if (usesF && ncm) W(sprintf("\tF = %s%s", cmt_names[obs_c], if (!is.null(cur[[paste0("S", obs_c)]])) sprintf(" / S%d", obs_c) else ""))
  write_code("ERROR"); W(err_lines, obs_lines)
  # stparm, covariates, fixef, ranef
  stp_keep <- names(stp)[startsWith(names(stp), "__wrap_") | names(stp) %in% keep]
  usedv <- unique(c(unlist(lapply(code_expr[intersect(names(code_expr), keep)], all.vars)), unlist(lapply(stp[stp_keep], all.vars)), obs_vars))
  covs <- setdiff(intersect(usedv, datavars), c("ID", "TIME", "AMT", "RATE", "EVID", "MDV", "SS", "II", "ADDL", "L1", "L2", "CMT", dvnames))
  for (x in stp_keep) W(sprintf("\tstparm(%s = %s)", if (startsWith(x, "__wrap_")) sub("^__wrap_", "", x) else finalname(x), tr_pml_expr(full_map(stp[[x]], wrapped = FALSE))))
  W(extra_stp)
  for (cv in covs) W(sprintf("\tcovariate(%s)", cv))
  used_all <- unique(unlist(lapply(c(stp[stp_keep], code_expr[intersect(names(code_expr), keep)]), all.vars)))
  for (i in seq_len(nrow(th))) { if (!paste0("THETA__", i) %in% used_all) next
    b <- function(x) if (is.na(x)) "" else fmt(x)
    W(sprintf("\tfixef(%s%s = c(%s, %s, %s))", th_names[i], if (th$fix[i]) "(freeze)" else "", b(th$low[i]), b(th$init[i]), b(th$up[i]))) }
  W(extra_fix)
  used_eta <- sort(unique(as.integer(sub("ETA__", "", grep("^ETA__", used_all, value = TRUE)))))
  for (i in setdiff(seq_len(om$n), used_eta)) tr_msg(tr, "W-09", paste0("ETA(", i, ")"))
  secs <- character(0)
  for (s in om$secs) { ids <- s$idx[s$idx %in% used_eta]; if (!length(ids)) next
    if (s$type == "same") { secs <- c(secs, sprintf("same(%s)", paste(eta_names[s$idx], collapse = ", "))); next }
    fz <- if (isTRUE(s$fix)) "(freeze)" else ""
    secs <- c(secs, if (s$type == "diag") sprintf("diag(%s)%s = c(%s)", eta_names[ids], fz, fmt(s$values))
                    else sprintf("block(%s)%s = c(%s)", paste(eta_names[s$idx], collapse = ", "), fz, paste(fmt(s$values), collapse = ", "))) }
  # consecutive diag() sections with the same freeze -> one diag()
  if (length(secs)) { m <- regmatches(secs, regexec("^diag\\(([^)]*)\\)(\\(freeze\\))? = c\\(([^)]*)\\)$", secs)); merged <- character(0); i <- 1L
    while (i <= length(secs)) { if (length(m[[i]])) { j <- i; nm <- m[[i]][2]; vv <- m[[i]][4]
        while (j < length(secs) && length(m[[j + 1L]]) && m[[j + 1L]][3] == m[[i]][3]) { j <- j + 1L; nm <- c(nm, m[[j]][2]); vv <- c(vv, m[[j]][4]) }
        merged <- c(merged, sprintf("diag(%s)%s = c(%s)", paste(nm, collapse = ", "), m[[i]][3], paste(vv, collapse = ", "))); i <- j + 1L }
      else { merged <- c(merged, secs[i]); i <- i + 1L } }
    W(sprintf("\tranef(%s)", paste(merged, collapse = ", "))) }
  W("}")
  # ---- estimation and the map for the dataset
  est <- tr_nm_est(est_s, codes_of("COVARIANCE"), length(get("COVARIANCE")) > 0, tr)
  if (length(get("NONPARAMETRIC"))) { est$numIterNonParametric <- 500L; est$estargs <- paste(est$estargs, "numIterNonParametric=500") }
  if ((any(vapply(obs, function(o) o$kind != "cont", NA)) || !is.null(blq)) && est$method %in% c("FOCE-ELS", "FOCE-LB", "FO")) {
    est$method <- "Laplacian"; est$estargs <- sub("method=[^ ]+", "method=Laplacian", est$estargs); tr_msg(tr, "W-02", "", "likelihood / BQL model: Laplacian") }
  obs_map <- do.call(rbind, lapply(obs, function(o) data.frame(name = o$name, kind = o$kind, cond = if (length(obs) > 1) o$cond else "", stringsAsFactors = FALSE)))
  structure(list(pml = out, report = tr_report(tr), messages = tr$msg, est = est,
                 dose_map = data.frame(cmt = dose_cmt, term = cmt_names[dose_cmt], stringsAsFactors = FALSE),
                 obs_map = obs_map, blq = if (!is.null(blq)) paste(deparse(blq$c), collapse = "") else "", blq_true = if (!is.null(blq)) blq$v else NA,
                 covariates = covs, cmt_names = cmt_names, datafile = datafile, input = cols, advan = advan, trans = trans), class = "tr_nm2pml") }

# $ESTIMATION / $COVARIANCE -> RsNLME settings
tr_nm_est <- function(s, cov_s, has_cov, tr) {
  m <- if (grepl("METHOD\\s*=\\s*(BAYES|NUTS)", s)) { tr_msg(tr, "E-RSNLME-02", "$ESTIMATION"); "FOCE-ELS" }
       else if (grepl("METHOD\\s*=\\s*SAEM", s)) { tr_msg(tr, "W-02", "SAEM", "-> QRPEM"); "QRPEM" }
       else if (grepl("METHOD\\s*=\\s*IMP", s)) { tr_msg(tr, "W-02", "IMP", "-> QRPEM"); "QRPEM" }
       else if (grepl("METHOD\\s*=\\s*ITS", s)) { tr_msg(tr, "W-02", "ITS", "-> IT2S-EM"); "IT2S-EM" }
       else if (grepl("LAPLAC", s)) "Laplacian"
       else if (grepl("METHOD\\s*=\\s*(1|COND)", s)) { if (grepl("\\bINTER", s)) "FOCE-ELS" else "FOCE-LB" }
       else if (grepl("METHOD\\s*=\\s*(0|ZERO)", s) || nzchar(s)) "FO" else "FOCE-ELS"
  mx <- suppressWarnings(as.integer(sub(".*MAX(EVALS?)?\\s*=\\s*([0-9]+).*", "\\2", s))); if (!grepl("MAX", s)) mx <- NA
  it <- if (isTRUE(mx == 0)) 0L else 1000L
  se <- if (!has_cov) "None" else if (grepl("MATRIX\\s*=\\s*R", cov_s)) "Hessian" else if (grepl("MATRIX\\s*=\\s*S", cov_s)) { tr_msg(tr, "W-14", "$COV MATRIX=S", "-> Fisher-Score"); "Fisher-Score" } else "Sandwich"
  list(method = m, numIterations = it, stdErr = se, estargs = sprintf("sort=FALSE method=%s numIterations=%d%s", m, it, if (se != "None") paste0(" stdErr=", se) else "")) }

# =============================================================================
#  PART 2: PML -> NONMEM
# =============================================================================
TR_PML_FUN <- c(exp = "EXP", log = "LOG", log10 = "LOG10", sqrt = "SQRT", abs = "ABS", sin = "SIN", cos = "COS", tan = "TAN", asin = "ASIN",
                acos = "ACOS", atan = "ATAN", sinh = "SINH", cosh = "COSH", tanh = "TANH", min = "MIN", max = "MAX", phi = "PHI", lgamm = "GAMLN")
TR_NM_RESERVED <- c("F", "Y", "T", "A", "P", "ERR", "EPS", "ETA", "THETA", "DADT", "DV", "MDV", "EVID", "AMT", "CMT", "RATE", "ID", "TIME", "II", "SS",
                    "ADDL", "PRED", "RES", "WRES", "NEWIND", "ICALL", "IREP", "MIXNUM", "MIXEST", "COMRES", "EXIT", "CALL", "PHI", "GAMLN", "EXP", "LOG",
                    "SQRT", "ABS", "INT", "MOD", "MIN", "MAX", "IF", "THEN", "ELSE", "ENDIF", "DO", "MU", "PCMT", "FLAG", "F_FLAG", "MTIME", "MNOW", "MPAST")

# strip comments and split the model body into statements (a sequence { } block is one statement)
tr_pml_statements <- function(txt) {
  s <- paste(txt, collapse = "\n"); s <- sub("^\ufeff", "", s)
  s <- gsub("/\\*.*?\\*/", " ", s, perl = TRUE); s <- gsub("(#|//)[^\n]*", "", s)
  a <- regexpr("\\{", s); b <- max(gregexpr("\\}", s)[[1]])
  name <- trimws(sub("\\(.*$", "", substr(s, 1, a - 1L))); body <- substr(s, a + 1L, b - 1L)
  out <- character(0); cur <- ""; d <- 0L; br <- 0L; ch <- strsplit(body, "")[[1]]
  for (c in ch) {
    if (c == "(") d <- d + 1L else if (c == ")") d <- d - 1L
    if (c == "{") br <- br + 1L else if (c == "}") { br <- br - 1L; if (br == 0L && d == 0L) { out <- c(out, paste0(cur, c)); cur <- ""; next } }
    if ((c == "\n" || c == ";") && d == 0L && br == 0L) { if (nzchar(trimws(cur))) out <- c(out, trimws(cur)); cur <- ""; next }
    cur <- paste0(cur, c) }
  if (nzchar(trimws(cur))) out <- c(out, trimws(cur))
  # a statement continued on the next line (ends with an operator, or the next starts with one)
  i <- 1L; res <- character(0)
  while (i <= length(out)) { s1 <- trimws(out[i])
    while (i < length(out) && (grepl("[-+*/^=,&|?:]\\s*$", s1) || grepl("^\\s*[-+*/^?:&|]", out[i + 1L]) && !grepl("^\\s*-?\\s*[A-Za-z]", out[i + 1L]))) { i <- i + 1L; s1 <- paste(s1, trimws(out[i])) }
    res <- c(res, s1); i <- i + 1L }
  list(name = if (nzchar(name)) name else "model", st = trimws(res[nzchar(trimws(res))])) }
tr_split_args <- function(s) {          # "a, f(b, c), d = e" -> c("a", "f(b, c)", "d = e")
  out <- character(0); cur <- ""; d <- 0L
  for (c in strsplit(s, "")[[1]]) { if (c %in% c("(", "[", "{")) d <- d + 1L; if (c %in% c(")", "]", "}")) d <- d - 1L
    if (c == "," && d == 0L) { out <- c(out, trimws(cur)); cur <- "" } else cur <- paste0(cur, c) }
  c(out, trimws(cur)) }
tr_inner <- function(s) { a <- regexpr("\\(", s); sub("\\)\\s*$", "", substring(s, a + 1L)) }   # the text inside kw( ... )
# PML expression text -> R language (a ? b : c -> ifelse(a, b, c))
tr_p2r_txt <- function(s) {
  s <- trimws(s); ch <- strsplit(s, "")[[1]]; n <- length(ch)
  d <- 0L; q <- 0L
  for (i in seq_len(n)) { c <- ch[i]; if (c == "(") d <- d + 1L else if (c == ")") d <- d - 1L
    else if (c == "?" && d == 0L) { q <- i; break } }
  if (q > 0L) { d <- 0L; nest <- 0L; k <- 0L
    for (i in (q + 1L):n) { c <- ch[i]; if (c == "(") d <- d + 1L else if (c == ")") d <- d - 1L
      else if (d == 0L && c == "?") nest <- nest + 1L else if (d == 0L && c == ":") { if (nest == 0L) { k <- i; break }; nest <- nest - 1L } }
    return(sprintf("ifelse(%s, %s, %s)", tr_p2r_txt(substr(s, 1, q - 1L)), tr_p2r_txt(substr(s, q + 1L, k - 1L)), tr_p2r_txt(substr(s, k + 1L, n)))) }
  # no top-level ?: convert inside each parenthesised group
  out <- ""; i <- 1L
  while (i <= n) { c <- ch[i]
    if (c == "(") { d <- 1L; j <- i + 1L; while (j <= n && d > 0L) { if (ch[j] == "(") d <- d + 1L else if (ch[j] == ")") d <- d - 1L; j <- j + 1L }
      inner <- paste(ch[(i + 1L):(j - 2L)], collapse = ""); if (j - 2L < i + 1L) inner <- ""
      out <- paste0(out, "(", paste(vapply(tr_split_args(inner), tr_p2r_txt, ""), collapse = ", "), ")"); i <- j; next }
    out <- paste0(out, c); i <- i + 1L }
  out }
tr_p2r <- function(s) { s <- gsub("&&", "&", gsub("||", "|", s, fixed = TRUE), fixed = TRUE)
  s <- gsub("\\*\\*", "^", s); str2lang(tr_p2r_txt(s)) }

# R language -> NONMEM text (no ifelse inside: hoisted before)
tr_nm_num <- function(x) { s <- if (x == round(x) && abs(x) < 1e15) format(x, scientific = FALSE) else format(signif(x, 12), digits = 12); toupper(s) }
tr_nm_expr <- function(e, tr = NULL, prec = 0) {
  if (is.name(e)) return(as.character(e))
  if (is.numeric(e)) return(if (e < 0) paste0("(", tr_nm_num(e), ")") else tr_nm_num(e))
  if (is.logical(e)) return(if (isTRUE(e)) "1" else "0")
  f <- as.character(e[[1]]); a <- as.list(e)[-1]
  P <- c("|" = 1, "&" = 2, "==" = 3, "!=" = 3, "<" = 4, "<=" = 4, ">" = 4, ">=" = 4, "+" = 5, "-" = 5, "*" = 6, "/" = 6, "^" = 8)
  OP <- c("|" = ".OR.", "&" = ".AND.", "==" = ".EQ.", "!=" = ".NE.", "<" = ".LT.", "<=" = ".LE.", ">" = ".GT.", ">=" = ".GE.", "+" = "+", "-" = "-", "*" = "*", "/" = "/", "^" = "**")
  par <- function(s, p) if (p < prec) paste0("(", s, ")") else s
  if (f == "(") return(paste0("(", tr_nm_expr(a[[1]], tr), ")"))
  if (length(a) == 1 && f %in% c("-", "+")) return(par(paste0(f, tr_nm_expr(a[[1]], tr, 7)), 5))
  if (length(a) == 1 && f == "!") return(paste0(".NOT.(", tr_nm_expr(a[[1]], tr), ")"))
  if (length(a) == 2 && !is.na(P[f])) { p <- P[[f]]
    return(par(paste0(tr_nm_expr(a[[1]], tr, if (f == "^") p + 1 else p), if (f %in% c("+", "-", "|", "&")) " " else "", OP[[f]], if (f %in% c("+", "-", "|", "&")) " " else "",
                      tr_nm_expr(a[[2]], tr, if (f %in% c("-", "/", "^")) p + 1 else p)), p)) }
  if (f == "ilogit") return(sprintf("(1/(1 + EXP(-(%s))))", tr_nm_expr(a[[1]], tr)))
  if (f == "iprobit") return(sprintf("PHI(%s)", tr_nm_expr(a[[1]], tr)))
  if (f == "lnorm") return(sprintf("(-0.918938533204673 - LOG(%2$s) - 0.5*((%1$s)/(%2$s))**2)", tr_nm_expr(a[[1]], tr), tr_nm_expr(a[[2]], tr)))
  if (f == "lphi") return(sprintf("LOG(PHI((%1$s)/(%2$s)))", tr_nm_expr(a[[1]], tr), tr_nm_expr(a[[2]], tr)))
  if (f == "lpois") return(sprintf("((%2$s)*LOG(%1$s) - (%1$s) - GAMLN((%2$s) + 1))", tr_nm_expr(a[[1]], tr), tr_nm_expr(a[[2]], tr)))
  if (f %in% c("floor", "ceil")) { if (!is.null(tr)) tr_msg(tr, "W-12", f)
    return(if (f == "floor") sprintf("(INT(%1$s) - (1 - SIGN(1D0, %1$s))/2*(1 - ABS(SIGN(1D0, %1$s - INT(%1$s)))))", tr_nm_expr(a[[1]], tr)) else sprintf("(-INT(-(%s)))", tr_nm_expr(a[[1]], tr))) }
  if (!is.na(TR_PML_FUN[f])) return(paste0(TR_PML_FUN[[f]], "(", paste(vapply(a, tr_nm_expr, "", tr = tr), collapse = ", "), ")"))
  if (!is.null(tr)) tr_msg(tr, "U-PML2NM-02", f)
  paste0(toupper(f), "(", paste(vapply(a, tr_nm_expr, "", tr = tr), collapse = ", "), ")") }
# an assignment -> NONMEM lines: the ifelse() are written as IF blocks (temporary variables when nested in an expression)
tr_nm_assign <- function(lhs, e, tr, tmp) {
  lines <- character(0)
  if (is.call(e) && identical(e[[1]], as.name("ifelse"))) {
    c0 <- tr_nm_hoist(e[[2]], tr, tmp, TRUE); a <- tr_nm_hoist(e[[3]], tr, tmp); b <- tr_nm_hoist(e[[4]], tr, tmp)
    return(c(c0$lines, a$lines, b$lines, sprintf("IF (%s) THEN", tr_nm_expr(c0$e, tr)), sprintf("  %s = %s", lhs, tr_nm_expr(a$e, tr)), "ELSE",
             sprintf("  %s = %s", lhs, tr_nm_expr(b$e, tr)), "ENDIF")) }
  h <- tr_nm_hoist(e, tr, tmp); c(h$lines, sprintf("%s = %s", lhs, tr_nm_expr(h$e, tr))) }
tr_boolfix <- function(e, lg = FALSE) {   # a comparison used as a number (x > 1) -> ifelse(x > 1, 1, 0)
  if (!is.call(e)) return(e); f <- as.character(e[[1]])
  isl <- f %in% c("==", "!=", "<", "<=", ">", ">=", "&", "|", "!", "&&", "||")
  if (f == "ifelse") { e[[2]] <- tr_boolfix(e[[2]], TRUE); e[[3]] <- tr_boolfix(e[[3]]); e[[4]] <- tr_boolfix(e[[4]]); return(e) }
  if (f == "(" && lg) { e[[2]] <- tr_boolfix(e[[2]], TRUE); return(e) }
  for (i in seq_along(e)[-1]) e[[i]] <- tr_boolfix(e[[i]], isl)
  if (isl && !lg) return(call("ifelse", e, 1, 0)); e }
tr_nm_hoist <- function(e, tr, tmp, lg = FALSE) {     # replaces each ifelse() inside e by a temporary variable
  e <- tr_boolfix(e, lg); lines <- character(0)
  walk <- function(x) { if (!is.call(x)) return(x)
    if (identical(x[[1]], as.name("ifelse"))) { nm <- tmp(); lines <<- c(lines, tr_nm_assign(nm, x, tr, tmp)); return(as.name(nm)) }
    for (i in seq_along(x)[-1]) x[[i]] <- walk(x[[i]]); x }
  e2 <- walk(e); list(e = e2, lines = lines) }
tr_wrap_nm <- function(l, width = 150) {   # long lines: continuation with &
  out <- character(0)
  for (s in l) { while (nchar(s) > width) { cut <- max(gregexpr("[-+*/ ]", substr(s, 1, width))[[1]]); if (cut < 40) break
      out <- c(out, paste0(substr(s, 1, cut), " &")); s <- paste0("    ", substring(s, cut + 1L)) }
    out <- c(out, s) }
  out }

# ---- the translation -----------------------------------------------------------------------------
# pml: the .mdl text; est: list(method, numIterations, stdErr) (from the .mmdl ##ESTARGS); data_file: name in $DATA
tr_pml2nm <- function(pml, est = NULL, data_file = "data_nonmem.csv", fcov_shift = TRUE) {
  tr <- tr_new(); P <- tr_pml_statements(pml); S <- P$st
  kw <- function(s) { m <- regmatches(s, regexpr("^[A-Za-z_][A-Za-z0-9_]*", s)); if (length(m)) m else "" }
  comps <- character(0); derivs <- list(); dosep <- list(); obs <- list(); errs <- list(); stps <- list(); fixefs <- list(); ranefs <- list()
  covs <- character(0); fcovs <- character(0); assigns <- list(); seqs <- list(); secs <- character(0); cf <- NULL
  transits <- list(); reals <- character(0)
  act_block <- function(x) { b <- trimws(sub("^\\{", "", sub("\\}\\s*$", "", trimws(sub("^[^=]*=", "", x))))); st <- trimws(strsplit(b, "[\n;]")[[1]]); st <- st[nzchar(st)]
    if (!all(grepl("^[A-Za-z_][A-Za-z0-9_]*\\s*=[^=]", st))) return(NULL)
    lapply(st, function(z) list(lhs = trimws(sub("=.*$", "", z)), e = tr_p2r(sub("^[^=]*=", "", z)))) }
  for (s in S) { k <- kw(s)
    if (k %in% c("deriv", "urinecpt")) { a <- tr_inner(s); lhs <- trimws(sub("=.*$", "", a)); comps <- c(comps, lhs); derivs[[lhs]] <- tr_p2r(sub("^[^=]*=", "", a))
      if (k == "urinecpt") tr_msg(tr, "I-01", "urinecpt", paste(lhs, "is an ordinary compartment in NONMEM")); next }
    if (k %in% c("dosepoint", "dosepoint1")) { a <- tr_split_args(tr_inner(s)); o <- list(cmt = trimws(a[1]))
      for (x in a[-1]) { nm <- trimws(sub("=.*$", "", x)); v <- trimws(sub("^[^=]*=", "", x))
        if (nm %in% c("tlag", "bioavail", "duration", "rate")) o[[nm]] <- tr_p2r(v)
        else if (nm %in% c("dobefore", "doafter") && !is.null(ab <- act_block(x))) { o$act <- c(o$act, ab); tr_msg(tr, "W-17", o$cmt, x) }
        else tr_msg(tr, "U-PML2NM-01", "dosepoint", x) }
      dosep[[length(dosep) + 1L]] <- o; next }
    if (k == "dosepoint2") { tr_msg(tr, "U-PML2NM-01", "dosepoint2", s); next }
    if (k == "error") { for (x in tr_split_args(tr_inner(s))) { nm <- trimws(sub("\\(freeze\\)", "", sub("=.*$", "", x)))
        errs[[nm]] <- list(sd = as.numeric(trimws(sub("^[^=]*=", "", x))), fix = grepl("freeze", x)) }; next }
    if (k == "observe") { a <- tr_split_args(tr_inner(s)); lhs <- trimws(sub("=.*$", "", a[1]))
      o <- list(type = "observe", name = lhs, expr = tr_p2r(sub("^[^=]*=", "", a[1])), bql = NA)
      for (x in a[-1]) { if (grepl("^bql", x)) o$bql <- if (grepl("=", x)) as.numeric(sub(".*=", "", x)) else Inf
        else if (grepl("^doafter", x) && !is.null(ab <- act_block(x)) && length(ab) == 1 && identical(ab[[1]]$e, 0)) { o$reset <- ab[[1]]$lhs; tr_msg(tr, "W-13", lhs, paste("doafter: compartment", ab[[1]]$lhs, "set to 0 -> EVID=2 records CMT=-k then CMT=k in the NONMEM dataset")) }
        else if (grepl("^(dobefore|doafter|simulate|aql)", x)) tr_msg(tr, "U-PML2NM-01", "observe", x) }
      obs[[length(obs) + 1L]] <- o; next }
    if (k == "LL") { a <- tr_split_args(tr_inner(s)); o <- list(type = "LL", name = trimws(a[1]), expr = tr_p2r(a[2]))
      for (x in a[-(1:2)]) { if (grepl("^simulate", x)) tr_msg(tr, "W-08", "LL", "simulate{} part left out")
        else if (grepl("^doafter", x) && !is.null(ab <- act_block(x))) o$state <- ab else tr_msg(tr, "U-PML2NM-01", "LL", x) }
      obs[[length(obs) + 1L]] <- o; next }
    if (k %in% c("multi", "ordinal")) { a <- tr_split_args(tr_inner(s))
      if (k == "ordinal") { tr_msg(tr, "U-PML2NM-01", "ordinal", s); next }
      obs[[length(obs) + 1L]] <- list(type = "multi", name = trimws(a[1]), link = trimws(a[2]), cuts = lapply(a[-(1:2)], tr_p2r)); next }
    if (k == "count") { a <- tr_split_args(tr_inner(s)); o <- list(type = "count", name = trimws(a[1]), hazard = tr_p2r(a[2]), noreset = FALSE); bad <- FALSE
      for (x in a[-(1:2)]) { nm <- trimws(sub("=.*$", "", x)); v <- trimws(sub("^[^=]*=", "", x))
        if (x == "noreset") o$noreset <- TRUE else if (nm == "beta") o$beta <- tr_p2r(v) else if (nm == "power") o$power <- tr_p2r(v)
        else if (nm == "zprob") o$zprob <- tr_p2r(v) else { bad <- TRUE; tr_msg(tr, "U-PML2NM-01", "count", x) } }
      if (!is.null(o$power) && !identical(o$power, 1)) { bad <- TRUE; tr_msg(tr, "U-PML2NM-01", "count", "negative binomial with power other than 1") }
      if (!bad) obs[[length(obs) + 1L]] <- o; next }
    if (k == "event") { a <- tr_split_args(tr_inner(s)); obs[[length(obs) + 1L]] <- list(type = "event", name = trimws(a[1]), hazard = tr_p2r(a[2])); next }
    if (k == "stparm") { for (x in tr_split_args(tr_inner(s))) { nm <- trimws(sub("=.*$", "", x)); stps[[nm]] <- tr_p2r(sub("^[^=]*=", "", x)) }; next }
    if (k == "fixef") { for (x in tr_split_args(tr_inner(s))) { nm <- trimws(sub("\\(.*$", "", sub("=.*$", "", x)))
        v <- regmatches(x, regexpr("c\\((.*)\\)", x)); v <- if (length(v)) strsplit(sub("^c\\(", "", sub("\\)$", "", v)), ",")[[1]] else c("", trimws(sub("^[^=]*=", "", x)), "")
        v <- trimws(c(v, "", "", "")[1:3]); num <- function(z) if (nzchar(z)) as.numeric(z) else NA_real_
        if (length(v) == 3 && sum(nzchar(v)) == 1 && !nzchar(v[1]) && !nzchar(v[3])) NULL
        fixefs[[nm]] <- list(low = num(v[1]), init = num(v[2]), up = num(v[3]), fix = grepl("freeze", x)) }; next }
    if (k == "ranef") { a <- tr_split_args(tr_inner(s))
      for (x in a) { ty <- sub("\\(.*$", "", x); nm <- trimws(strsplit(sub("\\).*$", "", sub("^[a-z]+\\(", "", x)), ",")[[1]])
        v <- regmatches(x, regexpr("c\\(([^)]*)\\)", x)); v <- if (length(v)) as.numeric(strsplit(sub("^c\\(", "", sub("\\)$", "", v)), ",")[[1]]) else NULL
        ranefs[[length(ranefs) + 1L]] <- list(type = ty, names = nm, values = v, fix = grepl("\\)\\s*\\(freeze\\)", x)) }; next }
    if (k %in% c("covariate", "fcovariate")) { v <- trimws(gsub("\\(\\s*\\)", "", strsplit(tr_inner(s), ",")[[1]]))
      if (k == "covariate") covs <- c(covs, v) else { covs <- c(covs, v); fcovs <- c(fcovs, v) }; next }
    if (k == "interpolate") { tr_msg(tr, "E-NONMEM-02", s); covs <- c(covs, trimws(strsplit(tr_inner(s), ",")[[1]])); next }
    if (k == "sequence") { b <- sub("^sequence\\s*\\{", "", sub("\\}\\s*$", "", s))
      if (grepl("sleep\\s*\\(", b)) { tr_msg(tr, "E-NONMEM-04", "sequence"); next }
      for (x in trimws(strsplit(b, "[\n;]")[[1]])) { if (!nzchar(x)) next
        if (grepl("^[A-Za-z_][A-Za-z0-9_]*\\s*=", x)) seqs[[trimws(sub("=.*$", "", x))]] <- tr_p2r(sub("^[^=]*=", "", x)) else tr_msg(tr, "U-PML2NM-01", "sequence", x) }; next }
    if (k == "secondary") { secs <- c(secs, s); next }
    if (k %in% c("delayInfCpt", "gammaDelay", "delay")) { tr_msg(tr, "E-NONMEM-01", s); next }
    if (k == "transit") { a <- tr_split_args(tr_inner(s)); v <- trimws(a[1]); o <- list(cmt = v, mtt = tr_p2r(a[2]), n = tr_p2r(a[3]))
      for (x in a[-(1:3)]) { nm <- trimws(sub("=.*$", "", x)); if (nm %in% c("in", "out")) o[[nm]] <- tr_p2r(sub("^[^=]*=", "", x)) }
      transits[[v]] <- o; comps <- c(comps, v); rhs <- as.name(paste0("TRIN_", toupper(v)))
      if (!is.null(o[["in"]])) rhs <- call("+", rhs, o[["in"]]); if (!is.null(o$out)) rhs <- call("+", rhs, o$out); derivs[[v]] <- rhs
      tr_msg(tr, "W-16", v); next }
    if (k %in% c("cfMicro", "cfMacro", "cfMacro1")) { cf <- s; next }
    if (k %in% c("real", "double", "int")) { reals <- c(reals, trimws(strsplit(tr_inner(s), ",")[[1]])); next }
    if (grepl("^[A-Za-z_][A-Za-z0-9_]*\\s*=", s)) { nm <- trimws(sub("=.*$", "", s)); e <- tr_p2r(sub("^[^=]*=", "", s))
      if (any(c("delay", "gammaDelay") %in% all.names(e))) tr_msg(tr, "E-NONMEM-01", nm)
      assigns[[nm]] <- e; next }
    tr_msg(tr, "E-NONMEM-06", s) }
  # closed form cfMicro(A, Ke[, K12, K21[, K13, K31]], first = (Aa = Ka)) -> differential equations
  if (!is.null(cf)) { a <- tr_split_args(tr_inner(cf)); fst <- grep("^first", a, value = TRUE); a <- a[!grepl("^first", a)]
    if (!startsWith(cf, "cfMicro")) tr_msg(tr, "U-PML2NM-01", "cfMacro", cf) else {
      A <- trimws(a[1]); r <- lapply(a[-1], tr_p2r); E <- function(s) str2lang(s)
      dep <- if (length(fst)) { z <- sub("^first\\s*=\\s*\\(", "", sub("\\)\\s*$", "", fst)); list(n = trimws(sub("=.*$", "", z)), ka = tr_p2r(sub("^[^=]*=", "", z))) } else NULL
      if (!is.null(dep)) { comps <- c(comps, dep$n); derivs[[dep$n]] <- call("-", call("*", dep$ka, as.name(dep$n))) }
      inflow <- if (!is.null(dep)) call("*", dep$ka, as.name(dep$n)) else 0
      out_c <- call("*", r[[1]], as.name(A)); rhs <- call("-", inflow, out_c)
      per <- character(0)
      for (j in seq_len((length(r) - 1) %/% 2)) { pn <- paste0(A, "_P", j); per <- c(per, pn); kin <- r[[2 * j]]; kout <- r[[2 * j + 1]]
        rhs <- call("+", call("-", rhs, call("*", kin, as.name(A))), call("*", kout, as.name(pn)))
        derivs[[pn]] <- call("-", call("*", kin, as.name(A)), call("*", kout, as.name(pn))) }
      comps <- c(comps, A, per); derivs[[A]] <- rhs; tr_msg(tr, "I-01", "cfMicro", "closed form written as differential equations") } }
  comps <- unique(comps)
  for (j in seq_along(obs)) { ab <- obs[[j]]$state; if (is.null(ab)) next
    pr <- lapply(ab, function(z) { e <- z$e; while (is.call(e) && identical(e[[1]], as.name("("))) e <- e[[2]]
      if (z$lhs %in% comps && is.call(e) && identical(e[[1]], as.name("==")) && is.name(e[[2]]) && is.numeric(e[[3]])) list(cmt = z$lhs, col = as.character(e[[2]]), val = e[[3]]) else NULL })
    if (any(vapply(pr, is.null, NA)) || length(unique(vapply(pr, `[[`, "", "col"))) != 1) { obs[[j]]$state <- NULL; tr_msg(tr, "U-PML2NM-01", obs[[j]]$name, "doafter code") }
    else { obs[[j]]$state <- list(col = pr[[1]]$col, cmt = vapply(pr, `[[`, "", "cmt"), val = vapply(pr, `[[`, 0, "val")); tr_msg(tr, "W-19", obs[[j]]$name) } }
  need_dummy <- any(vapply(obs, function(o) !is.null(o$state) || !is.null(o$reset), NA))
  used <- unique(unlist(lapply(c(derivs, assigns, stps, lapply(obs, function(o) o$expr)), function(z) if (is.null(z)) character(0) else all.vars(z))))
  for (c0 in comps) if (identical(derivs[[c0]], 1) && !(c0 %in% used)) { comps <- setdiff(comps, c0); derivs[[c0]] <- NULL }

  # ---- names: NONMEM is case-insensitive and has reserved names -> upper case, renamed when needed
  allnames <- unique(c(comps, reals, names(seqs), names(assigns), names(stps), names(fixefs), unlist(lapply(ranefs, `[[`, "names")), names(errs), covs,
                       vapply(obs, `[[`, "", "name")))
  up <- toupper(allnames); newn <- up
  for (i in seq_along(up)) { if (newn[i] %in% TR_NM_RESERVED || grepl("^(THETA|ETA|EPS|ERR|A|DADT|MU)[0-9_]*$", newn[i]) || newn[i] %in% newn[seq_len(i - 1)]) {
      k <- 1L; while (paste0(up[i], "_", k) %in% newn) k <- k + 1L; newn[i] <- paste0(up[i], "_", k) } }
  ren <- stats::setNames(newn, allnames)
  long <- newn[nchar(newn) > 20]; if (length(long)) tr_msg(tr, "W-11", "", paste("names longer than 20 characters:", paste(long, collapse = ", ")))
  # THETA / ETA / EPS numbering
  thn <- names(fixefs); etn <- unlist(lapply(ranefs, `[[`, "names")); epn <- names(errs)
  cmt_of <- stats::setNames(seq_along(comps), comps)
  map_sym <- function(where) { m <- list()
    for (i in seq_along(thn)) m[[thn[i]]] <- as.name(sprintf("THETA(%d)", i))
    for (i in seq_along(etn)) m[[etn[i]]] <- as.name(sprintf("ETA(%d)", i))
    for (c0 in comps) m[[c0]] <- as.name(sprintf("A(%d)", cmt_of[[c0]]))
    m[["t"]] <- as.name(if (where == "DES") "T" else "TIME")
    for (n in setdiff(allnames, c(thn, etn, comps))) m[[n]] <- as.name(ren[[n]])
    m }
  X <- function(e, where) tr_subst(e, map_sym(where))
  tcount <- 0L; tmp <- function() { tcount <<- tcount + 1L; sprintf("TMP%d", tcount) }
  assign_nm <- function(lhs, e, where) { l <- tr_nm_assign(lhs, X(e, where), tr, tmp); l[!grepl("^\\s*([A-Z0-9_()]+) = \\(?\\1\\)?$", l, perl = TRUE)] }
  YP <- if ("IPRED" %in% toupper(allnames)) "IPRED_Y" else "IPRED"; YW <- if ("W" %in% toupper(allnames)) "W_Y" else "W"
  # dependencies: which assignments depend on the states (-> $DES / $ERROR) and which do not (-> $PK)
  anames <- names(assigns)
  memo <- new.env()
  statedep <- function(n) { if (!is.null(memo[[n]])) return(memo[[n]]); v <- all.vars(assigns[[n]])
    r <- any(v %in% c(comps, "t")) || any(vapply(intersect(v, anames), statedep, NA)); memo[[n]] <- r; r }
  closure <- function(vars) { out <- character(0); todo <- intersect(vars, anames)
    while (length(todo)) { x <- todo[1]; todo <- todo[-1]; if (x %in% out) next; out <- c(out, x); todo <- c(todo, intersect(all.vars(assigns[[x]]), anames)) }
    anames[anames %in% out] }

  # ---- observations: $ERROR code, $SIGMA, data columns
  err_lines <- character(0); sig <- list(); obs_info <- list(); extra_theta <- list(); any_lik <- FALSE; ltbs <- character(0)
  multi_obs <- length(obs) > 1
  dvid_of <- function(j) { k <- suppressWarnings(as.integer(sub("^Obs_DVID", "", vapply(obs, `[[`, "", "name"))))
    if (all(grepl("^Obs_DVID[0-9]+$", vapply(obs, `[[`, "", "name"))) && !anyDuplicated(k)) k[j] else j }   # Obs_DVID<k> keeps its number
  for (j in seq_along(obs)) { o <- obs[[j]]; on <- o$name
    pre <- if (multi_obs) sprintf("IF (DVID.EQ.%d) THEN", dvid_of(j)) else NULL; post <- if (multi_obs) "ENDIF" else NULL
    body <- character(0); info <- list(name = on, dvid = dvid_of(j), type = o$type, log = FALSE, bql = FALSE, reset = o$reset, state = o$state)
    if (o$type == "observe") {
      ev <- intersect(all.vars(o$expr), epn)
      if (length(ev) != 1) { tr_msg(tr, "U-PML2NM-01", on, "observe without exactly one error variable"); next }
      sd <- errs[[ev]]$sd; e <- o$expr
      # PML pieces: prediction M, coefficient g of the error variable
      M <- tr_simp(tr_subst(e, stats::setNames(list(0), ev))); g <- tr_simp(tr_subst(tr_D(e, ev), stats::setNames(list(0), ev)))
      lin <- { vv <- all.vars(e); ok <- TRUE; for (z in 1:2) { v0 <- stats::setNames(as.list(stats::runif(length(vv), 0.5, 1.5)), vv); v0$sigma <- NULL
          a <- v0; a[[ev]] <- 0.2; b <- v0; b[[ev]] <- 0.8
          d <- tr_D(e, ev); x1 <- tr_num(d, a); x2 <- tr_num(d, b); if (!isTRUE(abs(x1 - x2) < 1e-9 * (1 + abs(x1)))) ok <- FALSE }; ok }
      if (!lin && tr_same(e, call("*", M, call("exp", as.name(ev))))) {   # log-additive: log scale on both sides in NONMEM (DV = log in the dataset)
        info$log <- TRUE; ltbs <- c(ltbs, on); tr_msg(tr, "W-03", on, "NONMEM: Y = LOG(pred) + EPS, the dataset gets LOG(DV)")
        k <- length(sig) + 1L; sig[[k]] <- list(v = sd^2, fix = errs[[ev]]$fix, lab = ev)
        body <- c(assign_nm(YP, M, "ERROR"), sprintf("Y = LOG(%s) + EPS(%d)", YP, k))
      } else if (!lin) { tr_msg(tr, "U-PML2NM-01", on, deparse(e)); next }
      else {
        # the combined form g = sqrt(1 + G * (P / sigma())^2): Y = M + EPS(k) + sqrt(G) * P * EPS(k+1), SIGMA(k+1) = 1 FIX
        gs <- paste(deparse(g), collapse = "")
        if (grepl("sigma\\(\\)", gs)) {
          m <- regexec("^sqrt\\(1 \\+ (.*) \\* \\((.*)/sigma\\(\\)\\)\\^2\\)$", gs); mm <- regmatches(gs, m)[[1]]
          if (!length(mm)) { tr_msg(tr, "U-PML2NM-01", on, gs); next }
          G <- str2lang(mm[2]); Pm <- str2lang(mm[3]); k <- length(sig) + 1L
          sig[[k]] <- list(v = sd^2, fix = errs[[ev]]$fix, lab = paste(ev, "(additive)")); sig[[k + 1L]] <- list(v = 1, fix = TRUE, lab = "proportional part: SD in THETA")
          body <- c(assign_nm(YP, M, "ERROR"), assign_nm("GPROP", call("*", call("sqrt", G), Pm), "ERROR"),
                    sprintf("Y = %s + EPS(%d) + GPROP*EPS(%d)", YP, k, k + 1L))
          if (!is.na(o$bql)) { tr_msg(tr, "U-PML2NM-01", on, "BQL with the combined error"); }
        } else {
          k <- length(sig) + 1L
          if (!is.na(o$bql)) {   # M3: the SD must be known -> THETA, SIGMA 1 FIX
            sig[[k]] <- list(v = 1, fix = TRUE, lab = paste(ev, "(SD in the W)"))
            if (isTRUE(errs[[ev]]$fix) && sd == 1) gw <- g else { sdn <- paste0("SD_", toupper(on)); thn <- c(thn, sdn); fixefs[[sdn]] <- list(low = 0, init = sd, up = NA, fix = errs[[ev]]$fix); gw <- call("*", g, as.name(sdn)) }
            body <- c(assign_nm(YP, M, "ERROR"), assign_nm(YW, gw, "ERROR"),
                      sprintf("IF (%1$s.LE.0) %1$s = 1E-10", YW), "IF (BLQ.EQ.1) THEN", "  F_FLAG = 1", if (is.finite(o$bql)) sprintf("  Y = PHI((%s - %s)/%s)", tr_nm_num(o$bql), YP, YW) else sprintf("  Y = PHI((DV - %s)/%s)", YP, YW),
                      "ELSE", "  F_FLAG = 0", sprintf("  Y = %s + %s*EPS(%d)", YP, YW, k), "ENDIF")
            info$bql <- TRUE; any_lik <- TRUE; tr_msg(tr, "W-06", on, "NONMEM: BLQ column, M3 with F_FLAG")
          } else {
            sig[[k]] <- list(v = sd^2, fix = errs[[ev]]$fix, lab = ev)
            body <- c(assign_nm(YP, M, "ERROR"), if (identical(g, 1)) sprintf("Y = %s + EPS(%d)", YP, k)
                      else if (tr_same(g, M)) sprintf("Y = %s*(1 + EPS(%d))", YP, k) else c(assign_nm(YW, g, "ERROR"), sprintf("Y = %s + %s*EPS(%d)", YP, YW, k))) } } }
    } else if (o$type == "LL") { any_lik <- TRUE
      body <- c(assign_nm("LLK", tr_subst(o$expr, stats::setNames(list(as.name("DV")), on)), "ERROR"), "F_FLAG = 2", "Y = -2*LLK")
    } else if (o$type == "multi") { any_lik <- TRUE; K <- length(o$cuts)
      body <- unlist(lapply(seq_len(K), function(i) assign_nm(sprintf("PGE%d", i), as.call(list(as.name(o$link), o$cuts[[i]])), "ERROR")))
      body <- c(body, "F_FLAG = 1", "Y = 1 - PGE1", sprintf("IF (DV.EQ.%d) Y = PGE%d - PGE%d", seq_len(K - 1L), seq_len(K - 1L), seq_len(K - 1L) + 1L), sprintf("IF (DV.EQ.%d) Y = PGE%d", K, K))
      body <- body[!grepl("^IF \\(DV.EQ.0\\)", body)]
    } else if (o$type == "count") { any_lik <- TRUE; tn <- toupper(on)
      # the expected count = the hazard integrated since the previous count of the subject (noreset: since time 0)
      hn <- paste0("CHZ_", tn); comps <- c(comps, hn); cmt_of[[hn]] <- length(comps); derivs[[hn]] <- o$hazard
      body <- c(sprintf("CUMH_%s = A(%d)", tn, cmt_of[[hn]]), sprintf("IF (NEWIND.NE.2) OLDH_%s = 0", tn),
                sprintf(if (o$noreset) "MU_%1$s = CUMH_%1$s" else "MU_%1$s = CUMH_%1$s - OLDH_%1$s", tn), sprintf("IF (MU_%1$s.LT.1E-30) MU_%1$s = 1E-30", tn))
      ll <- if (!is.null(o$beta)) { body <- c(body, assign_nm(paste0("ALPHA_", tn), call("exp", o$beta), "ERROR"))
          sprintf("GAMLN(DV + 1/ALPHA_%1$s) - GAMLN(1/ALPHA_%1$s) - GAMLN(DV + 1) - LOG(1 + ALPHA_%1$s*MU_%1$s)/ALPHA_%1$s + DV*LOG(ALPHA_%1$s*MU_%1$s/(1 + ALPHA_%1$s*MU_%1$s))", tn) }
        else sprintf("DV*LOG(MU_%1$s) - MU_%1$s - GAMLN(DV + 1)", tn)
      if (!is.null(o$zprob)) { body <- c(body, assign_nm(paste0("PZ_", tn), o$zprob, "ERROR"), sprintf("LLC = %s", ll),
                                         sprintf("IF (DV.EQ.0) LLC = LOG(PZ_%1$s + (1 - PZ_%1$s)*EXP(LLC))", tn), sprintf("IF (DV.GT.0) LLC = LOG(1 - PZ_%s) + LLC", tn)); ll <- "LLC" }
      body <- c(body, "F_FLAG = 2", sprintf("Y = -2*(%s)", ll), if (!o$noreset) sprintf("OLDH_%1$s = CUMH_%1$s", tn))
    } else if (o$type == "event") { any_lik <- TRUE
      # the cumulative hazard is one more compartment; each record of this event: survival since the previous one (x hazard if event)
      hn <- paste0("CHZ_", toupper(on)); comps <- c(comps, hn); cmt_of[[hn]] <- length(comps); derivs[[hn]] <- o$hazard
      tn <- toupper(on); body <- c(sprintf("CUMH_%s = A(%d)", tn, cmt_of[[hn]]), sprintf("IF (NEWIND.NE.2) OLDH_%s = 0", tn), sprintf("SURV_%1$s = EXP(-(CUMH_%1$s - OLDH_%1$s))", tn),
                assign_nm(paste0("HAZ_", tn), o$hazard, "ERROR"), "F_FLAG = 1", sprintf("Y = SURV_%s", tn), sprintf("IF (DV.EQ.1) Y = SURV_%1$s*HAZ_%1$s", tn), sprintf("OLDH_%1$s = CUMH_%1$s", tn))
      tr_msg(tr, "W-18", on)
    }
    obs_info[[length(obs_info) + 1L]] <- info
    err_lines <- c(err_lines, pre, if (multi_obs) paste0("  ", body) else body, post) }
  # code needed in $ERROR (state-dependent assignments used by the observations)
  obs_vars <- unique(unlist(lapply(obs, function(o) unlist(lapply(c(list(o$expr, if (o$type == "event") o$hazard), o$cuts), function(z) if (is.null(z)) character(0) else all.vars(z))))))
  err_code <- closure(obs_vars); err_code <- err_code[vapply(err_code, statedep, NA)]
  # $DES: derivatives + the state-dependent assignments they use
  des_code <- closure(unlist(lapply(derivs, all.vars))); des_code <- des_code[vapply(des_code, statedep, NA)]
  pk_code <- anames[!vapply(anames, statedep, NA)]

  # ---- the control stream
  out <- character(0); W <- function(...) out <<- c(out, ...)
  W(sprintf("$PROBLEM %s (translated from RsNLME by the PK workflow app, %s)", P$name, format(Sys.Date())))
  inp <- c("ID", "TIME", "AMT", "RATE", "CMT", "EVID", "MDV", "DV", if (multi_obs) "DVID", if (any(vapply(obs_info, `[[`, NA, "bql"))) "BLQ",
           unname(ren[unique(covs)]), "SS", "II", "ADDL")
  W(paste("$INPUT", paste(inp, collapse = " ")), sprintf("$DATA %s IGNORE=@", data_file))
  if (length(comps)) { W("$SUBROUTINES ADVAN13 TOL=9", "$MODEL")
    dc <- vapply(dosep, `[[`, "", "cmt")
    for (c0 in comps) W(sprintf("  COMP=(%s%s)", substr(gsub("[^A-Z0-9]", "", toupper(c0)), 1, 8), if (length(dc) && c0 == dc[1]) " DEFDOSE" else ""))
    if (need_dummy) { W("  COMP=(OBSCMT DEFOBS)  ; dummy: the observations, so that the other compartments can be reset"); cmt_of[["OBSCMT"]] <- length(comps) + 1L } }
  W(if (length(comps)) "$PK" else "$PRED")
  for (n in names(stps)) W(assign_nm(ren[[n]], stps[[n]], "PK"))
  for (n in pk_code) W(assign_nm(ren[[n]], assigns[[n]], "PK"))
  for (o in dosep) { n <- cmt_of[[o$cmt]]
    if (!is.null(o$tlag)) W(assign_nm(sprintf("ALAG%d", n), o$tlag, "PK"))
    if (!is.null(o$bioavail) && !(o$cmt %in% names(transits))) W(assign_nm(sprintf("F%d", n), o$bioavail, "PK"))
    if (!is.null(o$duration)) W(assign_nm(sprintf("D%d", n), o$duration, "PK"))
    if (!is.null(o$rate)) W(assign_nm(sprintf("R%d", n), o$rate, "PK")) }
  for (n in names(seqs)) if (n %in% comps) W(assign_nm(sprintf("A_0(%d)", cmt_of[[n]]), seqs[[n]], "PK"))
  # variables changed by actions: V = value before this record (V_N), then the record updates V_N
  actv <- unique(c(setdiff(names(seqs), comps), unlist(lapply(dosep, function(o) vapply(o$act, `[[`, "", "lhs")))))
  lagmap <- stats::setNames(lapply(actv, function(v) as.name(paste0(ren[[v]], "_N"))), actv)
  for (v in actv) { W("IF (NEWIND.NE.2) THEN", paste0("  ", assign_nm(paste0(ren[[v]], "_N"), seqs[[v]] %or% 0, "PK")), "ENDIF", sprintf("%s = %s_N", ren[[v]], ren[[v]])) }
  for (o in dosep) if (length(o$act)) { W(sprintf("IF (AMT.GT.0 .AND. CMT.EQ.%d) THEN", cmt_of[[o$cmt]]))
    for (a in o$act) { if (!(a$lhs %in% actv)) next; W(paste0("  ", assign_nm(paste0(ren[[a$lhs]], "_N"), tr_subst(a$e, lagmap), "PK"))) }; W("ENDIF") }
  for (v in names(transits)) { k <- cmt_of[[v]]; tv <- toupper(v); bio <- Filter(function(o) o$cmt == v, dosep)
    W("IF (NEWIND.NE.2) THEN", sprintf("  PODO_%s_N = 0", tv), sprintf("  TDOS_%s_N = 0", tv), "ENDIF", sprintf("PODO_%1$s = PODO_%1$s_N", tv), sprintf("TDOS_%1$s = TDOS_%1$s_N", tv),
      sprintf("IF (AMT.GT.0 .AND. CMT.EQ.%d) THEN", k), sprintf("  PODO_%s_N = AMT", tv), sprintf("  TDOS_%s_N = TIME", tv), "ENDIF", sprintf("F%d = 0  ; the dose enters through the transit input in $DES", k)) }
  if (length(secs)) W(paste0("; secondary (RsNLME): ", secs))
  if (length(comps)) { W("$DES")
    for (n in des_code) W(paste0("  ", assign_nm(ren[[n]], assigns[[n]], "DES")))
    for (v in names(transits)) { o <- transits[[v]]; tv <- toupper(v); bio <- Filter(function(d) d$cmt == v && !is.null(d$bioavail), dosep)
      W(paste0("  ", assign_nm(paste0("NTR_", tv), o$n, "DES")), paste0("  ", assign_nm(paste0("KTR_", tv), call("/", call("+", o$n, 1), o$mtt), "DES")),
        sprintf("  TT_%1$s = T - TDOS_%1$s", tv), sprintf("  TRIN_%s = 0", tv),
        sprintf("  IF (TT_%1$s.GT.0 .AND. PODO_%1$s.GT.0) TRIN_%1$s = %2$sPODO_%1$s*KTR_%1$s*EXP(NTR_%1$s*LOG(KTR_%1$s*TT_%1$s) - KTR_%1$s*TT_%1$s - GAMLN(NTR_%1$s + 1))", tv,
                if (length(bio)) paste0(tr_nm_expr(X(bio[[1]]$bioavail, "DES"), tr), "*") else "")) }
    for (c0 in comps) W(paste0("  ", assign_nm(sprintf("DADT(%d)", cmt_of[[c0]]), derivs[[c0]], "DES")))
    if (need_dummy) W(sprintf("  DADT(%d) = 0", cmt_of[["OBSCMT"]]))
    W("$ERROR") }
  for (n in err_code) W(paste0("  ", assign_nm(ren[[n]], assigns[[n]], "ERROR")))
  W(paste0("  ", err_lines))
  # $THETA
  W("$THETA")
  b <- function(x) if (is.na(x)) "" else tr_nm_num(x)
  for (n in thn) { f <- fixefs[[n]]
    W(if (f$fix) sprintf("  %s FIX  ; %s", tr_nm_num(f$init), n)
      else if (is.na(f$low) && is.na(f$up)) sprintf("  %s  ; %s", tr_nm_num(f$init), n)
      else sprintf("  (%s, %s%s)  ; %s", if (is.na(f$low)) "-INF" else b(f$low), tr_nm_num(f$init), if (is.na(f$up)) "" else paste0(", ", b(f$up)), n)) }
  # $OMEGA
  for (r in ranefs) { fx <- if (isTRUE(r$fix)) " FIX" else ""
    if (r$type == "diag") for (i in seq_along(r$names)) W(sprintf("$OMEGA %s%s  ; %s", tr_nm_num(r$values[i] %or% 0.1), fx, r$names[i]))
    else if (r$type == "block") W(sprintf("$OMEGA BLOCK(%d)%s %s  ; %s", length(r$names), fx, paste(vapply(r$values, tr_nm_num, ""), collapse = " "), paste(r$names, collapse = " ")))
    else if (r$type == "same") W(sprintf("$OMEGA BLOCK(%d) SAME  ; %s", length(r$names), paste(r$names, collapse = " "))) }
  if (!length(ranefs)) { W("$OMEGA 0 FIX  ; no random effect in the RsNLME model"); tr_msg(tr, "W-02", "", "no random effect: OMEGA 0 FIX (naive pooled)") }
  for (s in sig) W(sprintf("$SIGMA %s%s  ; %s", tr_nm_num(s$v), if (isTRUE(s$fix)) " FIX" else "", s$lab))
  if (!length(sig) && any_lik) W("$SIGMA 1 FIX  ; not used (likelihood)")
  # $ESTIMATION / $COVARIANCE
  m <- est$method %or% if (any_lik) "Laplacian" else "FOCE-ELS"
  if (m == "QRPEM") tr_msg(tr, "E-NONMEM-03", "QRPEM", "written as METHOD=IMP")
  if (m == "IT2S-EM") tr_msg(tr, "E-NONMEM-03", "IT2S-EM", "written as METHOD=ITS")
  if (m == "Naive-Pooled") tr_msg(tr, "W-02", "Naive-Pooled", "NONMEM: FO with the OMEGA fixed to 0 would be the equivalent")
  if (any_lik && m %in% c("FOCE-ELS", "FOCE-LB", "FO")) { tr_msg(tr, "W-02", m, "likelihood model: LAPLACIAN"); m <- "Laplacian" }
  mx <- est$numIterations %or% 1000
  W(switch(m, "FOCE-ELS" = "$ESTIMATION METHOD=COND INTER", "FOCE-LB" = "$ESTIMATION METHOD=COND", "FO" = "$ESTIMATION METHOD=ZERO",
           "Laplacian" = paste0("$ESTIMATION METHOD=COND LAPLACIAN", if (any(vapply(obs, function(o) o$type == "observe", NA))) " INTER" else "", if (any(vapply(obs, function(o) o$type == "LL", NA))) " -2LL" else ""),
           "QRPEM" = "$ESTIMATION METHOD=IMP INTER", "IT2S-EM" = "$ESTIMATION METHOD=ITS INTER", "Naive-Pooled" = "$ESTIMATION METHOD=ZERO",
           "$ESTIMATION METHOD=COND INTER"), sprintf("  MAXEVAL=%d PRINT=5 NOABORT", if (mx == 0) 0L else 9999L))
  se <- est$stdErr %or% "Sandwich"
  if (se != "None") W(switch(se, Hessian = "$COVARIANCE MATRIX=R", "Fisher-Score" = "$COVARIANCE MATRIX=S", "$COVARIANCE"))
  if (isTRUE((est$numIterNonParametric %or% 0L) > 0)) { W("$NONPARAMETRIC UNCONDITIONAL"); tr_msg(tr, "W-20", "numIterNonParametric", "-> $NONPARAMETRIC UNCONDITIONAL") }
  if (se %in% c("Fisher-Score", "Auto-Detect")) tr_msg(tr, "W-14", se)
  W(sprintf("$TABLE ID TIME DV %s%sNOPRINT ONEHEADER FILE=sdtab1", if (multi_obs) "DVID " else "", if (any_lik) "" else paste(YP, "CWRES NPDE ")))
  if (length(fcovs) && fcov_shift) tr_msg(tr, "W-13", "fcovariate", paste(paste(fcovs, collapse = ", "), ": forward covariates; the NONMEM dataset carries the previous value on each record"))
  structure(list(ctl = tr_wrap_nm(out), report = tr_report(tr), messages = tr$msg, cmt = cmt_of, comps = comps, dosepoints = dosep,
                 obs = obs_info, obs_cmt = if (need_dummy) cmt_of[["OBSCMT"]] else 1L, covariates = covs, fcovariates = fcovs, rename = ren, name = P$name), class = "tr_pml2nm") }

# =============================================================================
#  PART 3: DATASETS
# =============================================================================
# derivative that tolerates functions D() does not know (ifelse, phi, sigma() ...) when they do not contain v
tr_D <- function(e, v) {
  keep <- list(); k <- 0L
  hide <- function(x) { if (!is.call(x)) return(x)
    if (!(v %in% all.vars(x)) || (identical(x[[1]], as.name("sigma")))) { k <<- k + 1L; nm <- sprintf(".H%d", k); keep[[nm]] <<- x; return(as.name(nm)) }
    for (i in seq_along(x)[-1]) x[[i]] <- hide(x[[i]]); x }
  d <- stats::D(hide(e), v); tr_subst(d, keep) }

tr_parse_estargs <- function(s) { s <- paste(s, collapse = " ")
  g <- function(k) { m <- regmatches(s, regexec(paste0("\\b", k, "=([^ ]+)"), s))[[1]]; if (length(m)) m[2] else NULL }
  list(method = g("method"), numIterations = suppressWarnings(as.integer(g("numIterations") %or% "1000")), stdErr = g("stdErr") %or% "None",
       numIterNonParametric = suppressWarnings(as.integer(g("numIterNonParametric") %or% "0"))) }
# the ##MAP line of a .mmdl -> named vector term -> column
tr_parse_map <- function(mmdl) { l <- mmdl[grepl("^##MAP", mmdl)]; if (!length(l)) return(character(0))
  w <- strsplit(trimws(sub("^##MAP", "", l[1])), "\\s+")[[1]]; w <- w[grepl("=", w)]
  stats::setNames(sub("^[^=]*=", "", w), sub("=.*$", "", w)) }
tr_read_csv <- function(f) { d <- utils::read.csv(f, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA", "."))
  if (grepl("^#", names(d)[1])) names(d)[1] <- sub("^#\\s*", "", names(d)[1]); d }

# ---- NONMEM dataset -> RsNLME dataset, with the dosing / observation map of tr_nm2pml ------------------
tr_data_nm2rs <- function(d, t2) {
  tr <- tr_new(); inp <- t2$input
  # NONMEM reads the columns by position: the $INPUT names
  if (nrow(inp) && ncol(d) >= nrow(inp)) names(d)[seq_len(nrow(inp))] <- inp$label
  for (r in seq_len(nrow(inp))) if (inp$item[r] != inp$label[r] && !inp$drop[r]) d[[inp$item[r]]] <- d[[inp$label[r]]]
  num <- function(x) suppressWarnings(as.numeric(as.character(x)))
  n <- nrow(d); col <- function(nm, def = NA) if (nm %in% names(d)) num(d[[nm]]) else rep(def, n)
  AMT <- col("AMT", 0); AMT[is.na(AMT)] <- 0; MDV <- col("MDV"); EVID <- col("EVID")
  if (all(is.na(EVID))) EVID <- ifelse(AMT > 0, 1, ifelse(!is.na(MDV) & MDV == 1, 2, 0))
  if (all(is.na(MDV))) MDV <- ifelse(EVID == 0, 0, 1)
  CMT <- col("CMT"); dc <- t2$dose_map$cmt
  if (any(EVID %in% c(3, 4))) tr_msg(tr, "W-13", "EVID 3/4", "reset events: map a reset column in RsNLME (see the reset example)")
  if (any(!is.na(CMT) & CMT < 0)) tr_msg(tr, "W-13", "CMT < 0", "compartments turned off: RsNLME sets a compartment with doafter / dobefore code (see example 08), these records are left out")
  out <- data.frame(ID = d$ID, TIME = col("TIME"), stringsAsFactors = FALSE)
  isdose <- EVID %in% c(1, 4) & AMT != 0
  dcm <- ifelse(is.na(CMT) | CMT == 0, dc[1], CMT)
  extra <- setdiff(unique(dcm[isdose]), dc)
  if (length(extra)) tr_msg(tr, "W-13", "CMT", paste("doses into compartments without a dosepoint in the model:", paste(extra, collapse = ", "), "- add dosepoint() for them"))
  RATE <- col("RATE", 0); RATE[is.na(RATE)] <- 0
  for (i in seq_len(nrow(t2$dose_map))) { term <- t2$dose_map$term[i]; k <- isdose & dcm == t2$dose_map$cmt[i]
    out[[term]] <- ifelse(k, AMT, NA)
    if (any(k & RATE > 0)) out[[paste0(term, "_Rate")]] <- ifelse(k & RATE > 0, RATE, NA) }
  # observations
  isobs <- EVID == 0 & MDV %in% c(0, NA)
  DV <- col("DV")
  env <- d; env$CMT <- CMT
  for (i in seq_len(nrow(t2$obs_map))) { o <- t2$obs_map[i, ]
    k <- isobs & if (nzchar(o$cond)) { r <- tryCatch(eval(str2lang(o$cond), env), error = function(e) rep(NA, n)); !is.na(r) & as.logical(r) } else TRUE
    out[[o$name]] <- ifelse(k, DV, NA)
    if (nzchar(t2$blq) && o$kind == "cont") { b <- tryCatch(eval(str2lang(t2$blq), env), error = function(e) rep(NA, n))
      out[[paste0(o$name, "BQL")]] <- ifelse(k, as.integer(as.logical(b) == t2$blq_true), NA) } }
  out$MDV <- ifelse(isobs, 0L, 1L)
  for (nm in c("SS", "II", "ADDL")) if (nm %in% names(d)) out[[nm]] <- ifelse(isdose, col(nm), NA)
  covs <- setdiff(t2$covariates, names(out)); for (cv in covs) out[[cv]] <- d[[cv]]
  other <- setdiff(inp$label[!inp$drop & !inp$reserved], names(out)); for (cv in other) out[[cv]] <- d[[cv]]
  list(data = out, report = tr_report(tr), messages = tr$msg) }

tr_nm_dose_cmts <- function(d, input = NULL) {
  if (!is.null(input) && nrow(input) && ncol(d) >= nrow(input)) names(d)[seq_len(nrow(input))] <- input$label
  num <- function(x) suppressWarnings(as.numeric(as.character(x)))
  if (!all(c("AMT", "CMT") %in% names(d))) return(integer(0))
  a <- num(d$AMT); c0 <- num(d$CMT); ev <- if ("EVID" %in% names(d)) num(d$EVID) else ifelse(a > 0, 1, 0)
  sort(unique(c0[!is.na(a) & a != 0 & ev %in% c(1, 4)])) }
# ---- RsNLME dataset -> NONMEM dataset, with the CMT / DVID of tr_pml2nm ----------------------------
# map: term -> column (the ##MAP of the .mmdl)
tr_data_rs2nm <- function(d, t3, map) {
  tr <- tr_new(); num <- function(x) suppressWarnings(as.numeric(as.character(x)))
  colof <- function(term) { c0 <- map[term]; if (is.na(c0) || !c0 %in% names(d)) NULL else c0 }
  idc <- colof("id"); tc <- colof("time"); if (is.null(idc) || is.null(tc)) stop("the ##MAP needs id and time")
  ID <- d[[idc]]; if (!is.numeric(ID)) { u <- unique(ID); ID <- match(ID, u); tr_msg(tr, "W-13", "ID", "non-numeric ID: numbered 1, 2, 3 ... in order") }
  TIME <- num(d[[tc]]); n <- nrow(d)
  mdv <- colof("MDV"); MDVr <- if (!is.null(mdv)) num(d[[mdv]]) else rep(0, n)
  get <- function(term) { c0 <- colof(term); if (is.null(c0)) rep(NA_real_, n) else num(d[[c0]]) }
  # covariates: numeric codes (text categories -> 1, 2, 3 ...), forward covariates shifted by one record
  cv <- list()
  for (c1 in t3$covariates) { c0 <- colof(c1); if (is.null(c0)) { tr_msg(tr, "W-13", c1, "covariate not mapped: column of the same name used"); c0 <- if (c1 %in% names(d)) c1 else NULL }
    if (is.null(c0)) next; v <- d[[c0]]
    if (!is.numeric(v)) { u <- sort(unique(v[!is.na(v)])); tr_msg(tr, "W-13", c1, paste0("text categories coded ", paste(sprintf("%s = %d", u, seq_along(u)), collapse = ", "))); v <- match(v, u) }
    if (c1 %in% t3$fcovariates) v <- stats::ave(v, ID, FUN = function(z) c(z[1], z[-length(z)]))
    cv[[t3$rename[[c1]]]] <- v }
  rows <- list()
  add <- function(i, AMT, RATE, CMT, EVID, MDV, DV, DVID = NA, BLQ = NA, SS = NA, II = NA, ADDL = NA)
    rows[[length(rows) + 1L]] <<- c(list(ord = i, ID = ID[i], TIME = TIME[i], AMT = AMT, RATE = RATE, CMT = CMT, EVID = EVID, MDV = MDV, DV = DV, DVID = DVID, BLQ = BLQ),
                                    lapply(cv, `[`, i), list(SS = SS, II = II, ADDL = ADDL))
  SS <- get("SS"); II <- get("II"); ADDL <- get("ADDL")
  for (i in seq_len(n)) { any_rec <- FALSE
    # observations first (a sample at the time of a dose is taken before it)
    for (o in t3$obs) { v <- get(o$name)[i]; if (is.na(v) || isTRUE(MDVr[i] == 1)) next
      b <- if (isTRUE(o$bql)) get(paste0(o$name, "BQL"))[i] else NA
      if (isTRUE(o$log)) { if (v <= 0) { tr_msg(tr, "W-13", o$name, "observation <= 0 left out (log scale)"); next }; v <- log(v) }
      add(i, 0, 0, t3$obs_cmt %or% 1L, 0, 0, v, if (length(t3$obs) > 1) o$dvid else NA, if (isTRUE(o$bql)) ifelse(is.na(b), 0, b) else NA)
      any_rec <- TRUE
      offon <- function(k) { add(i, 0, 0, -k, 2, 1, NA); add(i, 0, 0, k, 2, 1, NA) }
      if (!is.null(o$reset)) offon(t3$cmt[[o$reset]])
      if (!is.null(o$state)) { sc <- colof(o$state$col) %or% o$state$col; s <- num(d[[sc]])[i]
        for (c0 in o$state$cmt) offon(t3$cmt[[c0]])
        hit <- o$state$cmt[o$state$val == s]; if (length(hit)) add(i, 1, 0, t3$cmt[[hit[1]]], 1, 1, NA) } }
    for (dp in t3$dosepoints) { a <- get(dp$cmt)[i]; if (is.na(a) || a == 0) next
      r <- get(paste0(dp$cmt, "_Rate"))[i]; du <- get(paste0(dp$cmt, "_Duration"))[i]
      rate <- if (!is.null(dp$rate)) -1 else if (!is.null(dp$duration)) -2 else if (!is.na(r) && r > 0) r else if (!is.na(du) && du > 0) a / du else 0
      add(i, a, rate, t3$cmt[[dp$cmt]], 1, 1, NA, NA, NA, SS[i], II[i], ADDL[i]); any_rec <- TRUE }
    if (!any_rec) add(i, 0, 0, 1L, 2, 1, NA) }
  out <- do.call(rbind, lapply(rows, function(r) as.data.frame(r, stringsAsFactors = FALSE)))
  out <- out[order(out$ID, out$TIME, out$ord), ]; out$ord <- NULL
  if (all(is.na(out$DVID))) out$DVID <- NULL; if (all(is.na(out$BLQ))) out$BLQ <- NULL
  for (nm in c("SS", "II", "ADDL")) { if (all(is.na(out[[nm]]) | out[[nm]] == 0)) out[[nm]] <- 0 }
  # the column order of $INPUT
  inp <- strsplit(sub("^\\$INPUT\\s+", "", grep("^\\$INPUT", t3$ctl, value = TRUE)[1]), "\\s+")[[1]]
  for (nm in setdiff(inp, names(out))) out[[nm]] <- 0
  out <- out[, inp]
  list(data = out, report = tr_report(tr), messages = tr$msg) }
tr_write_nm <- function(d, f) { d2 <- d; for (k in names(d2)) d2[[k]] <- ifelse(is.na(d2[[k]]), ".", format(d2[[k]], trim = TRUE, scientific = FALSE, drop0trailing = TRUE))
  utils::write.table(d2, f, sep = ",", row.names = FALSE, quote = FALSE) }

# =============================================================================
#  PART 4: THE STEP 3 QUESTIONS (start: NONMEM -> RsNLME; end: RsNLME -> NONMEM)
# =============================================================================
# a NONMEM dataset: with or without a header line, IGNORE lines (C, @, #) left out
tr_read_nm <- function(f, input = NULL) {
  l <- readLines(f, warn = FALSE); l <- sub("^\ufeff", "", l); l <- l[nzchar(trimws(l))]
  sep <- if (grepl(",", l[1])) "," else if (grepl("\t", l[1])) "\t" else ""
  f1 <- trimws(strsplit(sub("^[#@]\\s*", "", l[1]), if (nzchar(sep)) sep else "\\s+")[[1]])
  hdr <- any(grepl("^[A-Za-z_]", f1)) && !grepl("^C\\s", l[1])
  body <- if (hdr) l[-1] else l
  body <- body[!grepl("^\\s*[#@C]", body)]
  d <- utils::read.table(text = body, sep = if (nzchar(sep)) sep else "", header = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA", "."), strip.white = TRUE, quote = "\"")
  nm <- if (hdr) f1 else if (!is.null(input)) input$label else paste0("V", seq_len(ncol(d)))
  names(d) <- c(nm, paste0("V", seq_len(max(0, ncol(d) - length(nm)))))[seq_len(ncol(d))]
  d }

# the final estimates of a fit (theta.csv, omega.csv) written into the PML as the initial values
tr_pml_set_final <- function(pml, fit_dir) {
  th <- tryCatch(utils::read.csv(file.path(fit_dir, "theta.csv"), check.names = FALSE, stringsAsFactors = FALSE), error = function(e) NULL)
  if (!is.null(th)) for (i in seq_len(nrow(th))) { p <- th$Parameter[i]; v <- suppressWarnings(as.numeric(th$Estimate[i])); if (!is.finite(v)) next
    vt <- format(signif(v, 6), scientific = FALSE, drop0trailing = TRUE); pe <- gsub("([.])", "\\\\\\1", p)
    # fixef(p = c(lo, init, hi)) / fixef(p(freeze) = c(...)) / fixef(p = init) / error(p = sd)
    pml <- gsub(sprintf("(\\b%s(\\(freeze\\))?\\s*=\\s*c\\(\\s*[^,]*,\\s*)[^,)]+", pe), paste0("\\1", vt), pml, perl = TRUE)
    pml <- gsub(sprintf("(\\b(fixef|error)\\(\\s*%s(\\(freeze\\))?\\s*=\\s*)(-?[0-9.eE+-]+)(\\s*\\))", pe), paste0("\\1", vt, "\\5"), pml, perl = TRUE) }
  om <- tryCatch(utils::read.csv(file.path(fit_dir, "omega.csv"), check.names = FALSE, colClasses = "character"), error = function(e) NULL)
  if (!is.null(om)) { etas <- setdiff(names(om), c("Scenario", "Label")); i0 <- which(om$Label == "Omega")[1]
    if (!is.na(i0) && length(etas)) {
      blk <- om[seq(i0 + 1, length.out = length(etas)), , drop = FALSE]; blk <- blk[blk$Label %in% etas, , drop = FALSE]
      M <- matrix(NA_real_, length(etas), length(etas), dimnames = list(etas, etas))
      for (r in seq_len(nrow(blk))) for (c0 in etas) M[blk$Label[r], c0] <- suppressWarnings(as.numeric(blk[[c0]][r]))
      M[is.na(M)] <- t(M)[is.na(M)]
      fv <- function(x) format(signif(x, 6), scientific = FALSE, drop0trailing = TRUE)
      for (k in grep("^\\s*ranef\\(", pml)) { s <- pml[k]; a <- regexpr("ranef\\(", s); inner <- tr_inner(substring(s, a)); secs <- tr_split_args(inner)
        secs2 <- vapply(secs, function(x) { ty <- sub("\\(.*$", "", x); nm <- trimws(strsplit(sub("\\).*$", "", sub("^[a-z]+\\(", "", x)), ",")[[1]])
          if (!all(nm %in% etas) || ty == "same") return(x)
          v <- if (ty == "diag") vapply(nm, function(e) fv(M[e, e]), "") else { o <- character(0); for (i in seq_along(nm)) for (j in seq_len(i)) o <- c(o, fv(M[nm[i], nm[j]])); o }
          sub("c\\([^)]*\\)", paste0("c(", paste(v, collapse = ", "), ")"), x) }, "")
        pml[k] <- paste0(substr(s, 1, a - 1L), "ranef(", paste(secs2, collapse = ", "), ")") } } }
  pml }

tr_show_report <- function(rep, title) { cat("\n", title, "\n", sep = ""); cat(paste0("   ", rep), sep = "\n") }
tr_mmdl_section <- function(L, key) { i <- which(trimws(L) == paste0("##", key))[1]; if (is.na(i)) return(character(0))
  j <- grep("^##", L); j <- j[j > i][1]; if (is.na(j)) j <- length(L) + 1L; L[(i + 1L):(j - 1L)] }

# START: no .mdl yet -> a NONMEM control stream to translate? Returns list(mdl, data, est) or NULL
nm_import_route <- function() {
  if (!ask_yn("Do you have a NONMEM control stream (.ctl / .mod) you want to translate into RsNLME?", FALSE)) return(NULL)
  hr("TRANSLATE NONMEM -> RsNLME")
  ctl <- ask_file("Select the NONMEM control stream (.ctl / .mod)", exts = c("ctl", "mod", "txt"), start_dir = getwd(), filter_name = "NONMEM control stream")
  stem <- tools::file_path_sans_ext(basename(ctl)); stem <- gsub("[^A-Za-z0-9_]", "_", stem)
  cl <- readLines(ctl, warn = FALSE); t2 <- tr_nm2pml(cl, stem)
  # the dataset first: the compartments it doses into become dose points
  df <- if (nzchar(t2$datafile)) file.path(dirname(ctl), t2$datafile) else ""; dnm <- NULL
  if (nzchar(df) && file.exists(df)) { dnm <- tryCatch(tr_read_nm(df, t2$input), error = function(e) NULL)
    if (!is.null(dnm)) t2 <- tr_nm2pml(cl, stem, dose_cmts = tr_nm_dose_cmts(dnm, t2$input)) }
  # in the app: into the current project (the NONMEM folder is not touched); in RStudio: next to the control stream
  ph <- if (!is.null(getOption("pkwf.bridge_dir"))) tryCatch(pkwf_project_home(), error = function(e) "") else ""
  od <- file.path(if (nzchar(ph) && dir.exists(ph)) ph else dirname(ctl), paste0(stem, "_RsNLME")); dir.create(od, showWarnings = FALSE, recursive = TRUE)
  mdl <- file.path(od, paste0(stem, ".mdl")); writeLines(t2$pml, mdl)
  rep <- c(t2$report, "", paste("RsNLME estimation (from $ESTIMATION / $COVARIANCE):", t2$est$estargs))
  cat("\nRsNLME model (PML):\n"); cat(t2$pml, sep = "\n")
  tr_show_report(rep, "TRANSLATION REPORT (E = the feature does not exist in RsNLME, U = to do by hand, W = check, I = information):")
  nE <- sum(grepl("^E-", t2$messages$code))
  if (nE && !ask_yn(sprintf("%d feature(s) of this control stream do not exist in RsNLME (E codes above). Continue with the translated model (you fix it by hand later)?", nE), FALSE)) {
    writeLines(rep, file.path(od, paste0(stem, "_translation_report.txt"))); cat("\nStopped. Written:", mdl, "and the report.\n"); return(list(stop = TRUE)) }
  # the dataset: $DATA next to the control stream
  data <- NULL
  if (ask_yn("Do you want to translate the NONMEM dataset into an RsNLME dataset (one column per dose point and per observation)?", TRUE)) {
    if (!nzchar(df) || !file.exists(df) || !ask_yn(paste0("Use the dataset of $DATA: ", basename(df), "?"), TRUE))
      { df <- ask_file("Select the NONMEM dataset", exts = c("csv", "txt", "dat", "tab"), start_dir = dirname(ctl), filter_name = "NONMEM dataset"); dnm <- NULL }
    d <- if (!is.null(dnm)) dnm else tr_read_nm(df, t2$input)
    dc <- tr_nm_dose_cmts(d, t2$input); if (!all(dc %in% t2$dose_map$cmt)) { t2 <- tr_nm2pml(cl, stem, dose_cmts = dc); writeLines(t2$pml, mdl) }
    bd <- tr_data_nm2rs(d, t2)
    data <- file.path(od, paste0(stem, "_rsnlme.csv")); utils::write.csv(bd$data, data, row.names = FALSE, na = ".")
    # the mapping of this dataset (as step 2 writes it): the EDA proposes these columns and asks no dosing questions
    pm <- paste(t2$pml, collapse = "\n"); dn <- names(bd$data)
    g1 <- function(re) { x <- regmatches(pm, gregexpr(re, pm, perl = TRUE))[[1]]; unique(sub(re, "\\1", x, perl = TRUE)) }
    dps <- intersect(g1("dosepoint2?\\(\\s*([A-Za-z_][A-Za-z0-9_]*)"), dn); obs <- intersect(g1("observe\\(\\s*([A-Za-z_][A-Za-z0-9_]*)\\s*="), dn)
    if (length(dps) && length(obs) && all(c("ID", "TIME") %in% dn))
      saveRDS(list(id_col = "ID", time_col = "TIME", mdv_col = if ("MDV" %in% dn) "MDV" else NULL,
                   responses = lapply(obs, function(r) list(name = r)), dosing = lapply(dps, function(p) list(dosepoint = p)),
                   dosing_text = paste("dose points of the NONMEM translation:", paste(dps, collapse = ", ")), written_by = "NONMEM translation (step 3)"),
              file.path(od, paste0(stem, "_rsnlme_mapping.rds")))
    cat("\nRsNLME dataset:", nrow(bd$data), "rows; columns:", paste(names(bd$data), collapse = ", "), "\n")
    if (length(bd$report)) { tr_show_report(bd$report, "DATASET:"); rep <- c(rep, "", "Dataset:", bd$report) } }
  writeLines(rep, file.path(od, paste0(stem, "_translation_report.txt")))
  cat("\nWritten in ", od, ":\n    ", basename(mdl), if (!is.null(data)) paste0("\n    ", basename(data)), "\n    ", paste0(stem, "_translation_report.txt"), "\n", sep = "")
  cat("Next: the usual questions for this model (the files are already selected).\n")
  list(mdl = mdl, data = data, est = tr_parse_estargs(t2$est$estargs)) }

# END: the final model -> a NONMEM control stream (and the dataset -> a NONMEM dataset, with the same CMT / EVID)
nm_export_route <- function(mmdl = NULL) {
  hr("NONMEM")
  if (!ask_yn("Do you want to translate the final model (.mdl) into a NONMEM control stream?", FALSE)) return(invisible(NULL))
  if (is.null(mmdl) || !file.exists(mmdl) || !ask_yn(paste0("Use the model of ", basename(mmdl), "?"), TRUE))
    mmdl <- ask_file("Select the .mmdl of the final model (it holds the model, the dataset and the mapping)", exts = "mmdl", start_dir = if (!is.null(mmdl)) dirname(mmdl) else getwd(), filter_name = "Metamodel")
  L <- readLines(mmdl, warn = FALSE); L <- sub("^\ufeff", "", L); stem <- tools::file_path_sans_ext(basename(mmdl))
  pml <- tr_mmdl_section(L, "MODEL"); if (!length(pml)) stop("No ##MODEL section in ", basename(mmdl), call. = FALSE)
  # the final estimates of the most recent fit of this .mmdl
  fits <- list.dirs(dirname(mmdl), recursive = FALSE); fits <- fits[(grepl(paste0("^fitmodel_", gsub("([.])", "\\\\\\1", stem), "_[0-9]+$"), basename(fits)) | basename(fits) %in% c("fit_results", "fitted_model") | grepl("^nlme_fitmodel_[0-9]+$", basename(fits))) & file.exists(file.path(fits, "theta.csv"))]
  if (length(fits)) { fd <- fits[which.max(file.info(fits)$mtime)]
    if (ask_yn(paste0("Use the final estimates of the fit ", basename(fd), " (No = the initial values of the model)?"), TRUE)) pml <- tr_pml_set_final(pml, fd) }
  est <- tr_parse_estargs(tr_mmdl_section(L, "ESTARGS"))
  od <- file.path(dirname(mmdl), "NONMEM"); dir.create(od, showWarnings = FALSE)
  dname <- paste0(stem, "_nonmem.csv")
  t3 <- tr_pml2nm(pml, est = est, data_file = dname)
  ctl <- file.path(od, paste0(stem, ".ctl")); writeLines(t3$ctl, ctl)
  cat("\nNONMEM control stream:\n"); cat(t3$ctl, sep = "\n")
  rep <- t3$report
  tr_show_report(rep, "TRANSLATION REPORT (E = the feature does not exist in NONMEM, U = to do by hand, W = check, I = information):")
  if (ask_yn("Do you want to translate the RsNLME dataset into a NONMEM dataset (CMT, EVID, MDV matching the control stream)?", TRUE)) {
    dl <- trimws(sub("^##DATA", "", grep("^##DATA", L, value = TRUE)[1])); df <- if (grepl("^([A-Za-z]:|/)", dl)) dl else file.path(dirname(mmdl), dl)
    if (!file.exists(df)) df <- ask_file("Select the RsNLME dataset", exts = c("csv", "txt", "dat"), start_dir = dirname(mmdl), filter_name = "Dataset")
    d <- tr_read_csv(df); nd <- tr_data_rs2nm(d, t3, tr_parse_map(L))
    tr_write_nm(nd$data, file.path(od, dname))
    cat("\nNONMEM dataset:", nrow(nd$data), "records; $INPUT", paste(names(nd$data), collapse = " "), "\n")
    print(table(EVID = nd$data$EVID, CMT = nd$data$CMT))
    if (length(nd$report)) { tr_show_report(nd$report, "DATASET:"); rep <- c(rep, "", "Dataset:", nd$report) } }
  writeLines(rep, file.path(od, paste0(stem, "_translation_report.txt")))
  cat("\nWritten in", od, ":\n   ", basename(ctl), "\n   ", dname, "\n   ", paste0(stem, "_translation_report.txt"), "\n")
  invisible(ctl) }
#<<< QC piece S38
