###############################################################################################
#  QC STEP 11 - Stepwise covariate search (SCM)
#
#  Does:      Forward addition, then backward elimination of covariate effects.
#  Input:     The final base model, the covariates
#  Output:    scm_log.csv (every step), scm_final_covariate_effects.csv
#  Check:     The p-value limits (SCM_FWD, SCM_BWD) and each decision of scm_log.csv
#
#  Source:    03_mdl_to_mmdl/step3_make_mmdl_from_mdl.R (copied word for word; do not edit
#             here)
#
#  Functions: scm_lvid, scm_ths, scm_rid, scm_expr, scm_desc, scm_apply, scm_params,
#             scm_setup, scm_fit1, scm_p, scm_run, scm_effects, run_scm
###############################################################################################

#>>> QC piece S32: lines 6509-6919 of step3_make_mmdl_from_mdl.R

# ============================================================================
# COVARIATE ANALYSIS - stepwise covariate modeling (SCM) on the final base model
#   covariates  : proposed from the dataset (one value per subject, no missing value)
#                 type continuous / categorical (proposed from the data, can be changed)
#                 categorical -> levels + reference level (proposed from the data)
#                 continuous  -> centred on the median / the mean / a value of your choice, or not centred
#   relations   : covariate x structural parameter (proposed: parameters with a random effect)
#                 continuous  : power        P = tvP * (COV/center)^dPdCOV       (no centre: COV^dPdCOV)
#                 categorical : exponential  P = tvP * exp(dPdCOVlev * (COV==lev))  per non-reference level
#   forward     : each remaining relation added alone; the most significant one is kept if p < alpha (0.05)
#   backward    : each kept relation removed alone; the least significant one is removed if p > alpha (0.01)
#   p-value     : chi-square on the change in -2LL, df = number of effect parameters of the relation
#   final       : FINAL_COVARIATE_MODEL folder (.mdl/.mmdl + dataset, estimates, GOF, VPC), scm_log.csv
# ============================================================================
SCM_FWD <- 0.05; SCM_BWD <- 0.01
SCM_DESIGN <- "DOSE|ROUTE|ADM|FORM|STUD|GRP|GROUP|ARM|TRT|COHORT|PERIOD|SEQ|VISIT|DAY|OCC"   # proposed NOT to test (design variables)

scm_lvid  <- function(x) make.unique(gsub("[^A-Za-z0-9]", "", as.character(x)), sep = "_")
# effect names: dCldWT (continuous), dCldSEX (categorical with 2 levels), dCldRACE2, dCldRACE3 (more levels)
scm_ths   <- function(r) if (r$type == "cont" || length(r$levels) == 1L) paste0("d", r$par, "d", r$term) else paste0("d", r$par, "d", r$term, scm_lvid(r$levels))
scm_rid   <- function(r) paste0(r$par, "-", r$cov)
scm_expr  <- function(r, est = NULL) {
  th <- scm_ths(r)
  if (r$type == "cont") return(if (is.na(r$center)) sprintf("%s^%s", r$term, th) else sprintf("(%s/%s)^%s", r$term, fm_fmt(r$center), th))
  paste(sprintf("exp(%s*(%s==%s))", th, r$term, r$codes), collapse = " * ")
}
scm_desc  <- function(r) if (r$type == "cont")
  sprintf("%s ~ %s  (power%s)", r$par, if (is.na(r$center)) paste0(r$cov, "^theta") else sprintf("(%s/%s)^theta", r$cov, fm_fmt(r$center)),
          if (is.na(r$center)) ", not centred" else "") else
  sprintf("%s ~ exp(theta * (%s == %s))  (exponential, reference %s = %s)", r$par, r$cov, paste(r$levels, collapse = " / "), r$cov, r$ref)

# adds the covariate relations to the model text: terms in the stparm, covariate declarations, effect fixef
scm_apply <- function(lines, rels, est) {
  if (!length(rels)) return(lines)
  for (p in unique(vapply(rels, `[[`, "", "par"))) {
    terms <- paste(vapply(Filter(function(r) r$par == p, rels), scm_expr, ""), collapse = " * ")
    pat <- sprintf("stparm\\(%s = tv%s(?![A-Za-z0-9_])", p, p)
    if (!any(grepl(pat, lines, perl = TRUE))) { cat("   WARNING: parameter", p, "not found in the model - its covariate relation is skipped\n"); next }
    lines <- gsub(pat, sprintf("stparm(%s = tv%s * %s", p, p, terms), lines, perl = TRUE)
  }
  ct <- unique(do.call(rbind, lapply(rels, function(r) data.frame(term = r$term, type = r$type, stringsAsFactors = FALSE))))
  decl <- sprintf("\tcovariate(%s%s)", ct$term, ifelse(ct$type == "cat", "()", ""))
  # starting value: estimate of the previous fit if any, else the initial estimate of the relation (0 by default);
  # a frozen relation keeps its value: fixef(dCldWT(freeze) = c(, 0.75, ))
  fx <- unlist(lapply(rels, function(r) vapply(scm_ths(r), function(t) {
    v <- if (!isTRUE(r$freeze) && !is.null(est$th) && !is.na(est$th[t])) est$th[[t]] else if (!is.null(r$init)) r$init else 0
    sprintf("\tfixef(%s%s = c(, %s, ))%s", t, if (isTRUE(r$freeze)) "(freeze)" else "", fm_fmt(v), if (isTRUE(r$freeze)) "   # frozen (not tested in the SCM)" else "")
  }, "")))
  i <- max(which(trimws(lines) == "}"))
  append(lines, c("\t# --- covariate effects (stepwise covariate modeling) ---", decl, fx), after = i - 1L)
}

# structural parameters that can carry a covariate, read GENERICALLY from the code of the model
# (every stparm(P = tvP ...) - also MTT, Ntr, Ktr1.., parameters you added by editing the code, PD parameters);
# not the residual error (CMultStdev ...) nor the logit-domain parameters (logitbio, logitF1, dlogitF2: their
# typical value can be 0, a multiplicative covariate effect would do nothing). Those with a random effect first.
scm_params <- function(M, base) {
  mf <- c(if (!is.null(base$fit_dir)) file.path(base$fit_dir, "fitted_model.mmdl"), base$mmdl, base$mdl)
  mf <- mf[!is.na(mf) & file.exists(mf)]
  if (length(mf)) {
    l <- readLines(mf[1], warn = FALSE); l <- sub("#.*$", "", l)
    st <- regmatches(l, regexpr("stparm\\(\\s*[A-Za-z_][A-Za-z0-9_]*\\s*=\\s*tv[A-Za-z0-9_]+[^)]*", l))
    nm <- sub("^stparm\\(\\s*([A-Za-z_][A-Za-z0-9_]*)\\s*=.*$", "\\1", st)
    ok <- nm == sub("^stparm\\(\\s*[A-Za-z_][A-Za-z0-9_]*\\s*=\\s*tv([A-Za-z0-9_]+).*$", "\\1", st) &
          !grepl("Stdev$|Eps$|^logit|^dlogit", nm)
    if (any(ok)) {
      all <- unique(nm[ok]); has_eta <- vapply(all, function(p) any(grepl(sprintf("stparm\\(\\s*%s\\s*=.*\\bn%s\\b", p, p), l)), logical(1))
      return(list(all = c(all[has_eta], all[!has_eta]), eta = all[has_eta]))
    }
  }
  el <- fm_elim_of(base$elim); n <- base$ncmt                     # fallback: the standard parameters
  ab <- fm_abs_of(if (!is.null(base$abs)) base$abs else M$abs)
  ka <- if (is.na(M$ev)) character(0) else if (ab$type == "weibull") paste0("Ktr", seq_len(ab$k)) else
    if (ab$type == "delay") paste0("MDT", seq_len(ab$k)) else
    if (ab$type == "split") paste0("Ka", seq_len(ab$k)) else "Ka"                                 # Weibull / delay: no Ka
  eta <- c("V", if (el == "mm") "Vmax" else "Cl", ka)
  all <- c("V", if (el != "mm") "Cl", if (el != "linear") c("Vmax", "Km"), ka,
           unlist(lapply(if (n >= 2) 2:n else integer(0), function(j) c(paste0("V", j), paste0("Cl", j)))))
  list(all = all, eta = intersect(eta, all))
}

# questions: covariates, type, levels / centre, parameters per covariate, alphas -> relations
scm_setup <- function(S, ctx, base) {
  d <- S$data; idc <- S$id
  sub1 <- d[!duplicated(d[[idc]]), , drop = FALSE]                      # one row per subject
  cand <- unique(c(S$conts, S$cats$name[!S$cats$within]))
  cand <- cand[!cand %in% c(ctx$dp, S$time, idc, unique(S$obs$.resp))]
  if (!length(cand)) { cat("No covariate candidate (one value per subject, no missing value) in the dataset.\n"); return(NULL) }
  hr("COVARIATE ANALYSIS - candidate covariates (one value per subject, no missing value)")
  info <- do.call(rbind, lapply(cand, function(cv) {
    v <- sub1[[cv]]; vn <- eda_num(v); num <- all(is.finite(vn[!is.na(v)]))
    u <- sort(unique(v[!is.na(v)]))
    cont <- cv %in% S$conts
    data.frame(Covariate = cv, Proposed = if (cont) "continuous" else "categorical",
               Summary = if (cont && num) sprintf("median %s, mean %s, range %s - %s", signif(stats::median(vn), 4), signif(mean(vn), 4), signif(min(vn), 4), signif(max(vn), 4))
                         else paste0(length(u), " levels: ", paste(utils::head(u, 8), collapse = ", "), if (length(u) > 8) ", ..." else ""),
               stringsAsFactors = FALSE)
  }))
  print(info, row.names = FALSE, right = FALSE)
  def <- cand[!grepl(SCM_DESIGN, toupper(cand))]
  if (!length(def)) def <- cand
  cat(sprintf("(proposed: all except design variables such as dose / route / study: %s)\n",
              if (length(setdiff(cand, def))) paste(setdiff(cand, def), collapse = ", ") else "none"))
  covs <- eda_ask_cols("Covariates to test (comma list)", names(d), paste(def, collapse = ", "))
  P <- scm_params(ctx$M, base)
  spec <- list(); recode <- list(); per_kg <- NULL
  # proposed initial estimate of a relation: body weight -> allometric (absolute dose: volumes 1, clearances 0.75;
  # dose per kg: volumes 0, clearances -0.25); any other relation -> 0 (no effect)
  is_vol <- function(p) grepl("^V[0-9]*$", p); is_cl <- function(p) grepl("^Cl[0-9]*$|^Vmax$", p)
  init_of <- function(p, bw) if (!bw) 0 else if (is_vol(p)) (if (isTRUE(per_kg)) 0 else 1) else if (is_cl(p)) (if (isTRUE(per_kg)) -0.25 else 0.75) else 0
  for (cv in covs) {
    v <- sub1[[cv]]; vn <- eda_num(v); num <- all(is.finite(vn[!is.na(v)])); u <- sort(unique(v[!is.na(v)]))
    hr(sprintf("COVARIATE %s", cv))
    if (anyNA(v)) cat("   note: some subjects have no value of", cv, "\n")
    tdef <- if (cv %in% S$conts) "Continuous" else "Categorical"
    type <- ask_choice(sprintf("%s: continuous or categorical?", cv),
                       c("Continuous", "Categorical"), tdef)
    if (type == "Continuous" && !num) { cat("  ->", cv, "is not numeric -> categorical\n"); type <- "Categorical" }
    term <- if (make.names(cv) == cv && grepl("^[A-Za-z]", cv)) cv else paste0("C", gsub("[^A-Za-z0-9]", "", cv))
    if (type == "Continuous") {
      med <- signif(stats::median(vn, na.rm = TRUE), 4); mn <- signif(mean(vn, na.rm = TRUE), 4)
      cat(sprintf("   %s per subject: median %s, mean %s, range %s - %s\n", cv, med, mn, signif(min(vn, na.rm = TRUE), 4), signif(max(vn, na.rm = TRUE), 4)))
      co <- c(sprintf("Centred on the median (%s)", med), sprintf("Centred on the mean (%s)", mn), "Centred on a value of my choice",
              sprintf("Not centred (power on the raw %s)", cv))
      ch <- match(ask_choice(sprintf("Power model P = tvP * (%s/center)^theta - centre of %s:", cv, cv), co, co[1]), co)
      center <- switch(ch, med, mn, ask_number(sprintf("  Centre of %s", cv), med), NA)
      if (!is.na(center) && center <= 0) { cat("  -> the centre must be > 0 -> median used\n"); center <- med }
      if (is.na(center) && any(vn <= 0, na.rm = TRUE)) cat("   WARNING:", cv, "has values <= 0: a power on the raw value is not defined there\n")
      base_r <- list(cov = cv, term = term, col = cv, type = "cont", center = center)
    } else {
      tb <- table(as.character(v)); tb <- tb[order(-tb)]
      cat("   levels (subjects):", paste(sprintf("%s (%d)", names(tb), as.integer(tb)), collapse = ", "), "\n")
      repeat {
        lv <- trimws(strsplit(ask(sprintf("Levels of %s (comma list, as in the dataset)", cv), paste(u, collapse = ", ")), ",")[[1]])
        lv <- lv[nzchar(lv)]
        bad <- setdiff(lv, as.character(u))
        if (length(bad)) { cat("  -> not a value of", cv, ":", paste(bad, collapse = ", "), "\n"); next }
        if (length(lv) < 2L) { cat("  -> at least 2 levels are needed\n"); next }
        break
      }
      if (length(setdiff(as.character(u), lv))) cat("   subjects with another value (", paste(setdiff(as.character(u), lv), collapse = ", "), ") are in the reference group\n")
      ref <- ask_choice(sprintf("Reference level of %s (no effect; proposed = the lowest value):", cv), lv, lv[1])
      oth <- setdiff(lv, ref)
      if (num) { col <- cv; codes <- as.character(eda_num(oth)) } else {
        col <- paste0(term, "_CODE"); term <- col; codes <- as.character(seq_along(oth))
        recode[[col]] <- list(src = cv, map = stats::setNames(seq_along(oth), oth))
        cat(sprintf("   %s is not numeric: coded in column %s (%s; other values = 0)\n", cv, col,
                    paste(sprintf("%s = %s", oth, codes), collapse = ", ")))
      }
      base_r <- list(cov = cv, term = term, col = col, type = "cat", levels = oth, codes = codes, ref = ref)
    }
    cat(sprintf("\nParameters of the final model: %s   (with a random effect: %s)\n", paste(P$all, collapse = ", "), paste(P$eta, collapse = ", ")))
    cat(sprintf("Relation: %s\n", if (base_r$type == "cont") sprintf("power  P = tvP * %s", sub("\\^.*$", "^theta", scm_expr(c(base_r, par = "P")))) else
                sprintf("exponential  P = tvP * exp(theta * (%s == level))  for %s (reference %s)", cv, paste(base_r$levels, collapse = ", "), base_r$ref)))
    repeat {
      a <- ask(sprintf("Parameters to test for %s (comma list; '-' = none)", cv), paste(P$eta, collapse = ", "))
      if (trimws(a) == "-") { pp <- character(0); break }
      pp <- trimws(strsplit(a, "[,; ]+")[[1]]); pp <- pp[nzchar(pp)]
      hit <- P$all[match(tolower(pp), tolower(P$all))]
      if (anyNA(hit)) { cat("  -> not a parameter of the model:", paste(pp[is.na(hit)], collapse = ", "), "\n"); next }
      pp <- unique(hit); break
    }
    # body weight? -> allometric proposals (dose per kg asked once)
    bw <- base_r$type == "cont" &&
      ask_yn(sprintf("Is %s a body weight (-> allometric initial estimates proposed)?", cv),
             grepl("^(WT|WGT|BW|BWT|TBW|WEIGHT|BODYWEIGHT|BODYWT)$|WEIGHT|^B?WT", toupper(cv)))
    if (bw && is.null(per_kg) && length(pp))
      per_kg <- ask_yn("Is the dose given per kg of body weight (mg/kg)?", FALSE)
    if (bw && length(pp)) cat(sprintf("   proposals for %s: volumes %s, clearances %s (dose %s); other parameters 0\n", cv,
                                      if (per_kg) 0 else 1, if (per_kg) -0.25 else 0.75, if (per_kg) "per kg" else "absolute"))
    for (p in pp) {
      r <- c(base_r, par = p)
      th <- scm_ths(r)
      cat(sprintf("\n  %s:  %s = tv%s * %s\n", scm_rid(r), p, p, scm_expr(r)))
      r$init <- ask_number(sprintf("  initial estimate of %s", paste(th, collapse = " / ")), init_of(p, bw))
      r$freeze <- startsWith(ask_choice(sprintf("  %s in the SCM:", scm_rid(r)),
                                        c("Tested (estimated; forward inclusion / backward elimination)",
                                          sprintf("Frozen at %s (always in the model, not estimated, not tested)", fm_fmt(r$init))),
                                        "Tested (estimated; forward inclusion / backward elimination)"), "Frozen")
      spec[[length(spec) + 1L]] <- r
    }
  }
  if (!length(spec)) { cat("No relation to test.\n"); return(NULL) }
  hr("COVARIATE ANALYSIS - relations")
  for (r in spec) cat("  ", sprintf("%-10s", scm_rid(r)), sprintf("%-55s", scm_desc(r)),
                      sprintf("initial %s%s", fm_fmt(r$init), if (isTRUE(r$freeze)) "  FROZEN (always in the model)" else "  tested"), "\n")
  ntest <- sum(!vapply(spec, function(r) isTRUE(r$freeze), logical(1)))
  afwd <- ask_number("Forward inclusion: significance level (p <)", SCM_FWD, min = 1e-8)
  abwd <- ask_number("Backward elimination: significance level (p <)", SCM_BWD, min = 1e-8)
  cat(sprintf("%d relation(s) tested -> up to %d forward fits + backward fits (finished fits are reused).\n", ntest, sum(seq_len(ntest))))
  # non-numeric categorical covariates -> numeric code columns in a copy of the dataset
  if (length(recode)) {
    for (cc in names(recode)) d[[cc]] <- unname(ifelse(as.character(d[[recode[[cc]]$src]]) %in% names(recode[[cc]]$map),
                                                        recode[[cc]]$map[as.character(d[[recode[[cc]]$src]])], 0))
    np <- file.path(ctx$mdir, paste0(tools::file_path_sans_ext(basename(S$path)), "_scm.csv"))
    utils::write.csv(d, np, row.names = FALSE, na = ".")
    ctx$S$path <- normalizePath(np, winslash = "/"); ctx$S$data <- d
    cat("   dataset with the coded covariates:", np, "\n")
  }
  list(rels = spec, afwd = afwd, abwd = abwd, ctx = ctx)
}

# one SCM fit
scm_fit1 <- function(ctx, base, est, rels, estargs, host, tag) {
  mname <- paste0("scm_", tag)          # short names: the fit folders stay far below the Windows path limit
  desc <- paste0(fm_lab(base), " + covariates: ", if (length(rels)) paste(vapply(rels, scm_rid, ""), collapse = ", ") else "none", " (step 3 SCM)")
  ctx$M$custom <- base$custom; if (!is.null(base$abs)) ctx$M$abs <- base$abs      # edited code / absorption of the base model
  r <- tryCatch(fm_fit(ctx, est, base$ncmt, estargs, host, base$elim, cov = rels, mname = mname, desc = desc, quiet = TRUE),
                error = function(e) { cat("   fit error:", conditionMessage(e), "\n"); NULL })
  if (!is.null(r)) { r$elim <- base$elim; r$ncmt <- base$ncmt }
  r
}
scm_p <- function(dofv, df) if (is.finite(dofv) && df > 0) (if (dofv > 0) stats::pchisq(dofv, df, lower.tail = FALSE) else 1) else NA

scm_run <- function(ctx, base, spec, estargs, host) {
  # frozen relations are always in the model (base already includes them); only the others are tested
  frz <- Filter(function(r) isTRUE(r$freeze), spec$rels)
  rels <- Filter(function(r) !isTRUE(r$freeze), spec$rels); cur <- base; kept <- list(); log <- list(); step <- 0L
  if (length(frz)) cat("Frozen relations (always in the model):", paste(vapply(frz, scm_rid, ""), collapse = ", "), "\n")
  .fit <- scm_fit1
  scm_fit1 <- function(ctx, base, est, rels, estargs, host, tag) .fit(ctx, base, est, c(frz, rels), estargs, host, tag)
  tagof <- function(r) gsub("[^A-Za-z0-9]", "", paste0(r$par, "_", r$cov))
  addlog <- function(dir, s, r, m, dofv, df, p, sel) log[[length(log) + 1L]] <<- data.frame(
    Direction = dir, Step = s, Relation = scm_rid(r), OFV = if (is.null(m)) NA else round(m$ofv, 3),
    dOFV = round(dofv, 3), df = df, p_value = signif(p, 4), Selected = sel, Fit = if (is.null(m)) "FAILED" else basename(m$fit_dir),
    check.names = FALSE, stringsAsFactors = FALSE)
  # ---- forward inclusion ----
  repeat {
    left <- Filter(function(r) !scm_rid(r) %in% vapply(kept, scm_rid, ""), rels)
    if (!length(left)) break
    step <- step + 1L
    hr(sprintf("SCM FORWARD STEP %d  (%d relation%s to test; current -2LL = %.3f; include if p < %s)", step, length(left),
               if (length(left) > 1) "s" else "", cur$ofv, spec$afwd))
    if (length(kept)) cat("   current model:", paste(vapply(kept, scm_rid, ""), collapse = ", "), "\n")
    res <- lapply(seq_along(left), function(i) {
      r <- left[[i]]
      cat(sprintf("\n[%d/%d] adding %s ...\n", i, length(left), scm_rid(r)))
      m <- scm_fit1(ctx, base, cur$est, c(kept, list(r)), estargs, host, sprintf("f%02d_%s", step, tagof(r)))
      df <- length(scm_ths(r)); dofv <- if (is.null(m)) NA else cur$ofv - m$ofv
      p <- scm_p(dofv, df)
      cat(sprintf("        -2LL = %s, drop = %s, df = %d, p = %s\n", if (is.null(m)) "FAILED" else sprintf("%.3f", m$ofv),
                  if (is.na(dofv)) "-" else sprintf("%.3f", dofv), df, if (is.na(p)) "-" else format.pval(p, digits = 3)))
      list(r = r, m = m, dofv = dofv, df = df, p = p)
    })
    ps <- vapply(res, function(x) if (is.na(x$p)) Inf else x$p, numeric(1))
    b <- which.min(ps); ok <- is.finite(ps[b]) && ps[b] < spec$afwd
    tb <- data.frame(Relation = vapply(res, function(x) scm_rid(x$r), ""), `-2LL` = vapply(res, function(x) if (is.null(x$m)) NA else round(x$m$ofv, 2), 0),
                     `drop -2LL` = round(vapply(res, `[[`, 0, "dofv"), 2), df = vapply(res, `[[`, 0L, "df"),
                     `p-value` = vapply(res, function(x) if (is.na(x$p)) "-" else format.pval(x$p, digits = 3), ""), check.names = FALSE)
    tb <- tb[order(ps), , drop = FALSE]; tb$Significant <- ifelse(sort(ps) < spec$afwd, "yes", "")
    cat(sprintf("\nFORWARD STEP %d - results (sorted by p-value):\n", step)); print(tb, row.names = FALSE, right = FALSE)
    for (i in seq_along(res)) addlog("forward", step, res[[i]]$r, res[[i]]$m, res[[i]]$dofv, res[[i]]$df, res[[i]]$p, ok && i == b)
    if (!ok) { cat(sprintf("\n-> no relation with p < %s: forward inclusion stops.\n", spec$afwd)); break }
    cat(sprintf("\n-> INCLUDED: %s  (p = %s)\n", scm_rid(res[[b]]$r), format.pval(ps[b], digits = 3)))
    kept <- c(kept, list(res[[b]]$r)); cur <- res[[b]]$m
  }
  fwd <- cur; fwd_rels <- kept
  # ---- backward elimination ----
  bstep <- 0L
  while (length(kept)) {
    bstep <- bstep + 1L
    hr(sprintf("SCM BACKWARD STEP %d  (current -2LL = %.3f; remove if p > %s)", bstep, cur$ofv, spec$abwd))
    cat("   current model:", paste(vapply(kept, scm_rid, ""), collapse = ", "), "\n")
    res <- lapply(seq_along(kept), function(i) {
      r <- kept[[i]]; rest <- kept[-i]
      cat(sprintf("\n[%d/%d] removing %s ...\n", i, length(kept), scm_rid(r)))
      m <- if (length(rest)) scm_fit1(ctx, base, cur$est, rest, estargs, host, sprintf("b%02d_no_%s", bstep, tagof(r))) else
           { cat("        (= the base model)\n"); base }
      df <- length(scm_ths(r)); dofv <- if (is.null(m)) NA else m$ofv - cur$ofv
      p <- scm_p(dofv, df)
      cat(sprintf("        -2LL = %s, increase = %s, df = %d, p = %s\n", if (is.null(m)) "FAILED" else sprintf("%.3f", m$ofv),
                  if (is.na(dofv)) "-" else sprintf("%.3f", dofv), df, if (is.na(p)) "-" else format.pval(p, digits = 3)))
      list(r = r, m = m, dofv = dofv, df = df, p = p, rest = rest)
    })
    ps <- vapply(res, function(x) if (is.na(x$p)) -Inf else x$p, numeric(1))
    w <- which.max(ps); rm_ok <- is.finite(ps[w]) && ps[w] > spec$abwd
    tb <- data.frame(Relation = vapply(res, function(x) scm_rid(x$r), ""), `-2LL without` = vapply(res, function(x) if (is.null(x$m)) NA else round(x$m$ofv, 2), 0),
                     `increase -2LL` = round(vapply(res, `[[`, 0, "dofv"), 2), df = vapply(res, `[[`, 0L, "df"),
                     `p-value` = vapply(res, function(x) if (is.na(x$p)) "-" else format.pval(x$p, digits = 3), ""), check.names = FALSE)
    tb$Kept <- ifelse(ps <= spec$abwd, "yes", "no")
    cat(sprintf("\nBACKWARD STEP %d - results:\n", bstep)); print(tb, row.names = FALSE, right = FALSE)
    for (i in seq_along(res)) addlog("backward", bstep, res[[i]]$r, res[[i]]$m, res[[i]]$dofv, res[[i]]$df, res[[i]]$p, rm_ok && i == w)
    if (!rm_ok) { cat(sprintf("\n-> every relation has p < %s: backward elimination stops.\n", spec$abwd)); break }
    cat(sprintf("\n-> REMOVED: %s  (p = %s)\n", scm_rid(res[[w]]$r), format.pval(ps[w], digits = 3)))
    kept <- res[[w]]$rest; cur <- res[[w]]$m
  }
  list(final = cur, rels = c(frz, kept), fwd = fwd, fwd_rels = c(frz, fwd_rels), log = do.call(rbind, log))
}

# estimates of the covariate effects, in words
scm_effects <- function(m, rels) {
  th <- m$est$th
  do.call(rbind, lapply(rels, function(r) {
    t <- scm_ths(r); e <- if (!is.null(th)) unname(th[t]) else rep(NA_real_, length(t))
    if (isTRUE(r$freeze)) e <- rep(r$init, length(t))
    data.frame(Relation = scm_rid(r), Parameter = t, Estimate = signif(e, 4), Status = if (isTRUE(r$freeze)) "frozen" else "estimated",
               Meaning = if (r$type == "cont") {
                 if (is.na(r$center)) sprintf("%s ~ %s^%s", r$par, r$cov, signif(e, 3)) else {
                   q <- r$center * c(0.75, 1.25)
                   sprintf("%s ~ (%s/%s)^%s : x%s at %s = %s, x%s at %s", r$par, r$cov, fm_fmt(r$center), signif(e, 3),
                           signif((q[1] / r$center)^e, 3), r$cov, signif(q[1], 3), signif((q[2] / r$center)^e, 3), signif(q[2], 3)) }
               } else sprintf("%s for %s = %s: x%s vs %s = %s", r$par, r$cov, r$levels, signif(exp(e), 3), r$cov, r$ref),
               stringsAsFactors = FALSE)
  }))
}

run_scm <- function(S, fm, yscale) {
  base <- fm$final; ctx <- fm$ctx
  hr("COVARIATE ANALYSIS - stepwise covariate modeling (SCM)")
  if (!ask_yn(sprintf("Start the covariate analysis on the final base model (%s, -2LL = %.2f)?", fm_lab(base), base$ofv), TRUE)) return(invisible(NULL))
  spec <- scm_setup(S, ctx, base)
  if (is.null(spec)) return(invisible(NULL))
  ctx <- spec$ctx
  estargs <- fm$estargs; host <- fm$host
  if (is.null(estargs) || !ask_yn("Same estimation settings as the final base model?", TRUE)) {
    estargs <- ask_estargs(ode_default = if (fm_elim_of(base$elim) != "linear") "DVERK" else "MatrixExponent")
    hr("SCM - base model refitted with the new estimation settings")
    b2 <- scm_fit1(ctx, base, base$est, list(), estargs, host, "base")
    if (is.null(b2)) { cat("The base model fit failed -> stopping the covariate analysis.\n"); return(invisible(NULL)) }
    base <- b2
  } else if (!identical(ctx$S$path, fm$ctx$S$path)) {       # dataset with coded covariates -> base on the same dataset
    b2 <- scm_fit1(ctx, base, base$est, list(), estargs, host, "base"); if (!is.null(b2)) base <- b2
  }
  frz <- Filter(function(r) isTRUE(r$freeze), spec$rels)
  if (length(frz)) {                                         # frozen relations -> new base model (reference of the SCM)
    hr(paste("SCM - base model with the frozen relation(s):", paste(vapply(frz, scm_rid, ""), collapse = ", ")))
    b2 <- scm_fit1(ctx, base, base$est, frz, estargs, host, "base_frozen")
    if (is.null(b2)) { cat("This fit failed -> stopping the covariate analysis.\n"); return(invisible(NULL)) }
    fm_report(b2$fit_dir); base <- b2
  }
  res <- scm_run(ctx, base, spec, estargs, host)
  logf <- file.path(ctx$mdir, "scm_log.csv"); utils::write.csv(res$log, logf, row.names = FALSE)
  utils::write.csv(data.frame(afwd = spec$afwd, abwd = spec$abwd, base_ofv = base$ofv), file.path(ctx$mdir, "scm_settings.csv"), row.names = FALSE)   # for QC_THIS_RUN.R
  hr("SCM SUMMARY")
  cat(sprintf("Base model     : %s%s, -2LL = %.3f\n", fm_lab(base),
              if (length(frz)) paste0(" + frozen ", paste(vapply(frz, scm_rid, ""), collapse = ", ")) else "", base$ofv))
  cat(sprintf("After forward  : %s  (-2LL = %.3f)\n", if (length(res$fwd_rels)) paste(vapply(res$fwd_rels, scm_rid, ""), collapse = ", ") else "no covariate", res$fwd$ofv))
  cat(sprintf("After backward : %s  (-2LL = %.3f)\n", if (length(res$rels)) paste(vapply(res$rels, scm_rid, ""), collapse = ", ") else "no covariate", res$final$ofv))
  cat("All SCM fits and p-values:", logf, "\n")
  fin <- res$final
  if (length(res$rels)) {
    eff <- scm_effects(fin, res$rels)
    cat("\nCovariate effects of the SCM final model:\n"); print(eff, row.names = FALSE, right = FALSE)
  } else cat("\nNo significant covariate: the SCM proposes the base model.\n")
  # ---- final covariate model: the SCM proposal, or your own selection of relations ----
  repeat {
    fo <- c(sprintf("Accept the SCM model: %s", if (length(res$rels)) paste(vapply(res$rels, scm_rid, ""), collapse = ", ") else "no covariate (= base model)"),
            "Choose my own covariate model (relations of my choice; fitted, or reused if already fitted)",
            "No final covariate model (stop here)")
    fch <- match(ask_choice("Final covariate model:", fo, fo[1]), fo)
    if (fch == 3L) return(invisible(res))
    if (fch == 1L) {
      if (!length(res$rels)) { cat("The final model stays the base model (FINAL_MODEL folder).\n"); return(invisible(res)) }
      break
    }
    ids <- vapply(spec$rels, scm_rid, "")
    cat("\nRelations defined (initial estimate; status):\n")
    for (r in spec$rels) cat(sprintf("   %-10s %-55s %s\n", scm_rid(r), scm_desc(r), if (isTRUE(r$freeze)) "frozen" else "estimated"))
    repeat {
      a <- ask("Relations of your final covariate model (comma list, e.g. Cl-WT, V-SEX)",
               if (length(res$rels)) paste(vapply(res$rels, scm_rid, ""), collapse = ", ") else "")
      pick <- trimws(strsplit(a, ",")[[1]]); pick <- pick[nzchar(pick)]
      hit <- ids[match(tolower(pick), tolower(ids))]
      if (!length(pick) || anyNA(hit)) { cat("  -> not a defined relation:", paste(pick[is.na(hit)], collapse = ", "), "\n"); next }
      break
    }
    own <- spec$rels[match(unique(hit), ids)]
    hr(paste("OWN COVARIATE MODEL:", paste(vapply(own, scm_rid, ""), collapse = ", ")))
    m <- scm_fit1(ctx, fm$final, fin$est, own, estargs, host, paste0("own_", gsub("[^A-Za-z0-9]", "", paste(vapply(own, scm_rid, ""), collapse = "_"))))
    if (is.null(m)) { cat("The fit of your covariate model failed - choose again.\n"); next }
    fm_report(m$fit_dir)
    cat(sprintf("\n   -2LL: base %.3f | SCM model %.3f | your model %.3f   (AIC: SCM %.2f, yours %.2f)\n",
                base$ofv, res$final$ofv, m$ofv, if (is.null(res$final$aic)) NA else res$final$aic, if (is.null(m$aic)) NA else m$aic))
    df0 <- sum(vapply(Filter(function(r) !isTRUE(r$freeze), own), function(r) length(scm_ths(r)), 0L))
    if (df0 > 0) cat(sprintf("   vs base: drop in -2LL = %.3f, df = %d, p = %s\n", base$ofv - m$ofv, df0, format.pval(scm_p(base$ofv - m$ofv, df0), digits = 3)))
    eff <- scm_effects(m, own)
    cat("\nCovariate effects of your model:\n"); print(eff, row.names = FALSE, right = FALSE)
    if (ask_yn("Use YOUR model as the final covariate model?", TRUE)) {
      fin <- m; res$rels <- own; res$final <- m; res$own <- TRUE
      break
    }
  }
  eff <- scm_effects(fin, res$rels)
  utils::write.csv(eff, file.path(ctx$mdir, "scm_final_covariate_effects.csv"), row.names = FALSE)
  # ---- FINAL_COVARIATE_MODEL folder ----
  M <- ctx$M
  fdir <- file.path(ctx$mdir, "FINAL_COVARIATE_MODEL"); dir.create(fdir, showWarnings = FALSE)
  file.copy(ctx$S$path, fdir, overwrite = TRUE)
  lines <- scm_apply(fm_mdl_lines(M, fin$est, fin$ncmt, fin$elim), res$rels, fin$est)
  cname <- paste0(ctx$stem, "_covariate_model")             # clear file names in the FINAL folder
  mm <- readLines(fin$mmdl, warn = FALSE); i1 <- which(mm == "##MODEL"); i2 <- which(mm == "##ESTARGS")
  mm <- c(mm[seq_len(i1)], lines, "", mm[i2:length(mm)])
  mm <- sub("^##DATA .*$", paste0("##DATA ", basename(ctx$S$path)), mm)
  mm <- sub("^##Based on: .*$", paste0("##Based on: ", cname, ".mdl"), mm)
  mm <- sub("^##Description: (.*)$", "##Description: FINAL COVARIATE MODEL - \\1 - initial values = final estimates", mm)
  writeLines(lines, file.path(fdir, paste0(cname, ".mdl"))); writeLines(mm, file.path(fdir, paste0(cname, ".mmdl")))
  fin$mdl <- file.path(fdir, paste0(cname, ".mdl")); fin$mmdl <- file.path(fdir, paste0(cname, ".mmdl"))
  file.copy(c(logf, file.path(ctx$mdir, "scm_final_covariate_effects.csv")), fdir, overwrite = TRUE)
  lab <- paste0(fm_lab(fin), " + ", paste(vapply(res$rels, scm_rid, ""), collapse = ", "))
  hr(paste("FINAL COVARIATE MODEL:", lab))
  fm_final_box(fdir, fin, ctx$S, lab)
  fin <- fm_show_gof(fin, paste("FINAL COVARIATE MODEL -", lab), all = ask_yn("All GOF plots of the final covariate model?", TRUE))
  fin <- fm_final_extras(fin, ctx$S$data, S$id, S$time, host, yscale, fdir, paste("FINAL COVARIATE MODEL", ctx$r),
                         excl = c(ctx$dp, unique(S$obs$.resp)),
                         model_files = list(mmdl = file.path(fdir, basename(fin$mmdl)), mdl = file.path(fdir, basename(fin$mdl))),
                         inplace = TRUE, final_dir = fdir)
  cat("\nFINAL COVARIATE MODEL:\n   folder for Pirana: ", normalizePath(fdir, winslash = "/"), "\n", sep = "")
  if (interactive() && !isTRUE(.S3$muted) && .Platform$OS.type == "windows") try(shell.exec(fdir), silent = TRUE)
  invisible(c(res, list(dir = fdir, final_cov = fin)))
}
#<<< QC piece S32
