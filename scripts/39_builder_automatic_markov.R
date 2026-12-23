###############################################################################################
#  QC STEP 39 - Model builder: automatic route, Markov data
#
#  Does:      Observed transitions, starting values, continuous-time Markov model, VPC.
#  Input:     Dataset with a state column
#  Output:    Fit folders, tables, VPC
#  Check:     The observed transition table recomputed for one group
#
#  Source:    06_shiny_app/model_graph.R (copied word for word; do not edit here)
#
#  Functions: mg_auto_mkv_run
###############################################################################################

#>>> QC piece G10: lines 3037-3273 of model_graph.R

# ---- AUTOMATIC CONTINUOUS-TIME MARKOV ROUTE (the builder's transition-proportion algorithm, made automatic):
#   1. the Markov model from the data: one state per value of the column, transitions both ways between the states, one-way
#      into a state nobody leaves in the data (dropout); start = the first observed state when it differs between subjects;
#      initial rates = the matrix logarithm of the observed transition matrix; the drug effect on the chosen transitions
#      (EC50 / IC50 = the median exposure); a random effect on the drug transitions (or the first rate out of the start state)
#   2. POPULATION TRANSITION PROPORTIONS: per stratum x from-state x interval, the observed fraction of subjects in each state at
#      the next record vs the typical-subject prediction (P <- P expm(Q dt), the rates follow C); the transition parameters
#      fitted by the multinomial deviance (PK pre-fitted first and then fixed) = fm_fast_sim()$mk_fit
#   3. the CTMC model fitted in NLME from those values; optional: the very small rates removed (< 5 % of the largest rate
#      out of the same state, LRT) and the drug effect tested (LRT)
#   4. Markov VPC (simulation PML, proportion of subjects in each state per time) by stratum, then the report
mg_auto_mkv_run <- function(A) {
  on.exit(options(pkwf.seq_ipp = NULL, pkwf.seq_tried = NULL), add = TRUE)   # sequential fit: state of this route only
  rd <- A$rd; K <- A$mkv; a_str <- A$a_str %||% 0.05
  status <- function(...) { x <- paste0(...); writeLines(c(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), x), file.path(rd, "auto_status.txt")); hr(paste("AUTOMATIC MARKOV ROUTE -", x)) }
  num <- function(v) suppressWarnings(as.numeric(as.character(v)))
  sdat <- utils::read.csv(A$data_file, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA", "."))
  y <- num(sdat[[K$col]]); cd <- sort(unique(y[is.finite(y)])); cds <- format(cd, trim = TRUE, scientific = FALSE)
  if (length(cd) < 2L) stop("the state column ", K$col, " has fewer than 2 values", call. = FALSE)
  # ---- 1. the Markov model
  status("1. the Markov model from the data")
  m <- A$m; o <- K$name; mp <- A$map
  m$obs <- m$obs[m$obs$name != o, , drop = FALSE]
  pk_o <- m$obs$name[!m$obs$err %in% c("cat", "count", "tte", "markov")]
  pk_o <- pk_o[pk_o %in% names(mp) & vapply(pk_o, function(k) isTRUE(mp[[k]] %in% names(sdat)), TRUE)]
  m$obs <- m$obs[m$obs$name %in% pk_o, , drop = FALSE]; mp <- mp[!names(mp) %in% setdiff(A$m$obs$name, pk_o)]
  kind <- K$drv_kind %||% "none"; drug <- if (kind == "none") "none" else K$drug %||% "emax"
  drv <- if (kind == "column") K$drv else if (kind == "model") K$drv else ""
  if (kind == "column") { cv <- m$covs %||% mg_empty()$covs
    if (!K$drv %in% cv$name) m$covs <- rbind(cv, mg_df(name = K$drv, type = "cont", center = "", levels = "", ref = "")); mp[K$drv] <- K$drv }
  # the transitions seen in the data (consecutive records of a subject); a value nobody leaves = absorbing (dropout)
  dd <- data.frame(id = sdat[[A$idcol]], time = num(sdat[[A$tcol]]), y = y, stringsAsFactors = FALSE)
  dd <- dd[is.finite(dd$y) & is.finite(dd$time), , drop = FALSE]; dd <- dd[order(match(dd$id, unique(dd$id)), dd$time), , drop = FALSE]
  n <- nrow(dd); same <- c(dd$id[-1] == dd$id[-n], FALSE)
  N <- table(factor(dd$y[same], cd), factor(c(dd$y[-1], NA)[same], cd), dnn = c("from", "to"))
  ab <- cds[vapply(seq_along(cd), function(i) sum(N[-i, i]) > 0 && sum(N[i, -i]) == 0, TRUE)]
  first <- dd$y[!duplicated(dd$id)]; start <- if (length(unique(first)) > 1L) "obs" else format(first[1], trim = TRUE)
  taken <- c(m$cmts$name, m$defs$name, mg_params(m)$name, m$obs$name, o)
  states <- paste0("S", mg_levtag(cds)); if (any(states %in% taken)) states <- paste0("St", mg_levtag(cds))
  m <- mg_new_markov(m, o, states, cds, start, absorbing = states[cds %in% ab])
  m <- mg_set_opt(m, "kind", if (nrow(m$cmts) > length(states)) "both" else "mkv")
  mp[o] <- K$col; mp[mg_mkv_cov(o)] <- K$col
  cat(sprintf("States of %s (column %s): %s%s. Start: %s.\n", o, K$col, paste(sprintf("%s = %s", states, cds), collapse = ", "),
              if (length(ab)) sprintf("; absorbing (nobody leaves it in the data, e.g. dropout): %s", paste(states[cds %in% ab], collapse = ", ")) else "",
              if (start == "obs") "the first observed state of each subject (the subjects start in different states)" else paste("everybody in", states[match(start, cds)])))
  cat("Observed transitions between consecutive records (from \\ to):\n"); print(N)
  # the drug effect on the chosen transitions ("0->1"; none chosen = the first transition out of the start state)
  sname <- function(c0) states[match(trimws(c0), cds)]
  dtr <- character(0)
  if (drug != "none") { tr <- K$drug_tr %||% character(0)
    if (!length(tr)) { s0 <- if (start == "obs") cds[1] else start; tr <- paste0(s0, "->", setdiff(cds, c(s0, ab))[1]) }
    mid <- NA_real_
    ex <- if (kind == "column") num(sdat[[K$drv]]) else if (length(pk_o)) num(sdat[[mp[[pk_o[1]]]]]) else numeric(0)
    ex <- ex[is.finite(ex) & ex > 0]; if (length(ex)) mid <- stats::median(ex)
    for (t1 in tr) { ft <- strsplit(t1, "->", fixed = TRUE)[[1]]; a <- sname(ft[1]); b <- sname(ft[2])
      if (anyNA(c(a, b)) || !any(m$flows$from == a & m$flows$to == b)) { cat("   (no transition", t1, "- skipped)\n"); next }
      m <- mg_mkv_drug(m, a, b, drv = drv, form = drug, init = mid); dtr <- c(dtr, t1) }
    cat(sprintf("Drug effect %s on %s, driven by %s; starting values Emax / Imax 1 / 0.5, EC50 / IC50 = %s (median of the exposure).\n",
                names(MG_MKV_DRUG)[match(drug, MG_MKV_DRUG)], paste(dtr, collapse = ", "), drv, signif(mid, 3))) }
  # initial rates: the matrix logarithm of the observed transition matrix
  I <- tryCatch(mg_mkv_init(m, o, dd), error = function(e) NULL)
  if (!is.null(I)) { for (p in names(I$values)) m <- mg_set_par(m, p, value = I$values[[p]], lower = 0)
    cat(sprintf("Initial rates (%s, typical interval %s): %s\n", I$method, signif(I$dt, 3), paste(sprintf("%s = %s", names(I$values), I$values), collapse = ", "))) }
  # random effect: the baseline rate of each drug transition, else the first rate out of the start state
  ek <- character(0)
  if (isTRUE(K$eta)) { ek <- vapply(dtr, function(t1) { ft <- strsplit(t1, "->", fixed = TRUE)[[1]]; mg_mkv_base(sname(ft[1]), sname(ft[2])) }, "")
    if (!length(ek)) { s0 <- sname(if (start == "obs") cds[1] else start); i <- which(m$flows$from == s0 & m$flows$to %in% states & !m$flows$to %in% states[cds %in% ab])[1]
      if (!is.na(i)) ek <- mg_flow_pars(m)[[i]][1] }
    for (p in ek) m <- mg_set_par(m, p, eta = TRUE, omega = 0.3)
    if (length(ek)) cat("Random effect (omega^2 0.3 to start) on:", paste(ek, collapse = ", "), "\n") }
  mstr <- paste0(names(mp), "=", unlist(mp))
  st <- intersect(K$strata %||% character(0), names(sdat)); scol <- NULL; fdat <- sdat
  if (length(st) == 1L) scol <- st else if (length(st) > 1L) {
    fdat$STRATUM__ <- do.call(paste, c(lapply(st, function(s) paste0(s, "=", fdat[[s]])), sep = ", ")); scol <- "STRATUM__" }
  m <- mg_auto_pk_start(m, fdat, mp, pk_o, scol %||% character(0))   # the average PK: quick NCA starting values, then the PK pre-fit
  ck <- mg_check(m)$errors; if (length(ck)) { status("STOPPED: ", ck[1]); stop(ck[1], call. = FALSE) }
  # ---- 2. the population transition proportions
  status("2. population transition proportions: fit of the transition parameters")
  cat(sprintf("Observed: per %s x from-state x interval, the fraction of the subjects in each state at the next record. Predicted: the typical subject (the rates follow its exposure).\n",
              if (length(st)) paste(st, collapse = " + ") else "all subjects together"))
  f <- fm_fast_sim(mg_pml(m), mstr, fdat, max_groups = 40L, strat = scol)
  par <- list(); LT <- NULL
  if (length(f$pk_obs)) {
    r <- tryCatch(f$pk_fit(par), error = function(e) { cat("   PK pre-fit failed:", conditionMessage(e), "- the PK values of the model are kept\n"); NULL })
    if (!is.null(r)) { par[names(r$par)] <- as.list(r$par)
      cat(sprintf("PK pre-fit (typical curve per stratum, log scale): %s\n", paste(sprintf("%s = %s", names(r$par), signif(r$par, 4)), collapse = ", ")))
      LT <- rbind(LT, data.frame(Step = "PK pre-fit", Parameter = names(r$par), Start = signif(unlist(r$start), 4), Estimate = signif(r$par, 4))) } }
  inside <- function(C) { se <- sqrt(pmax(C$pred * (1 - C$pred), 1e-9) / C$n); round(100 * mean(abs(C$obs - C$pred) <= 2 * se + 1e-9)) }
  C0 <- tryCatch(f$mk_cells(par), error = function(e) NULL)
  r <- f$mk_fit(par); par[names(r$par)] <- as.list(r$par)
  C1 <- f$mk_cells(par)
  LT <- rbind(LT, data.frame(Step = "transition proportions (PK fixed)", Parameter = names(r$par), Start = signif(r$start, 4), Estimate = signif(r$par, 4)))
  cat(sprintf("Multinomial deviance of the proportions: %s -> %s (%d cells); cells within 2 binomial SE: %s %% -> %s %%\n", signif(r$wsse0, 4), signif(r$wsse, 4), nrow(C1),
              if (is.null(C0)) "?" else inside(C0), inside(C1)))
  print(LT, row.names = FALSE)
  tdir <- file.path(rd, "TRANSITION_FIT"); dir.create(tdir, showWarnings = FALSE)
  utils::write.csv(LT, file.path(tdir, "transition_fit_estimates.csv"), row.names = FALSE)
  utils::write.csv(C1, file.path(tdir, "transition_proportions.csv"), row.names = FALSE)
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    P <- C1; so <- unique(P$dose); nv <- suppressWarnings(as.numeric(sub("^.*?(-?[0-9.]+)[^0-9]*$", "\\1", so))); if (all(is.finite(nv))) so <- so[order(nv)]
    P$dose <- factor(P$dose, so); P$from <- factor(sprintf("from %s = %s", sname(P$from), P$from), sprintf("from %s = %s", states, cds))
    P$to <- factor(sprintf("%s = %s", sname(P$to), P$to), sprintf("%s = %s", states, cds))
    p <- ggplot2::ggplot(P, ggplot2::aes(t, colour = to)) + ggplot2::geom_point(ggplot2::aes(y = obs, size = n), alpha = 0.55) + ggplot2::geom_line(ggplot2::aes(y = pred), linewidth = 0.8) +
      ggplot2::facet_grid(from ~ dose) + ggplot2::coord_cartesian(ylim = c(0, 1)) + ggplot2::theme_bw(base_size = 10) + ggplot2::scale_size_area(max_size = 3, name = "subjects") +
      ggplot2::labs(title = "Population transition proportions: observed (points) and predicted with the fitted rates (lines)",
                    subtitle = "P(state at the next record | state at this record): every panel = one stratum x the state at the start of the interval", x = "Time (end of the interval)", y = "proportion", colour = "state at the next record")
    nd <- length(so); suppressMessages(ggplot2::ggsave(file.path(tdir, "transition_fit.png"), p, width = min(18, 4 + 3 * nd), height = 2.5 + 2.2 * length(unique(P$from)), dpi = 120)); print(p) }
  for (k in names(par)) { pn <- sub("^tv", "", k); if (pn %in% mg_params(m)$name) m <- mg_set_par(m, pn, value = signif(par[[k]], 4)) }
  # ---- 3. the CTMC model in NLME
  meth <- if (any(mg_params(m)$eta)) "Laplacian" else "Naive-Pooled"
  ea <- sub("method=[^ ]+", paste0("method=", meth), A$estargs)
  fitm <- function(m, tag, lab) { mg_auto_seq_on(A, m, pk_o, mstr, A$data_file, rd)      # sequential: stage 1 = the PK alone (once)
    l <- mg_pml(m); l[1] <- sub("^\\s*[A-Za-z_][A-Za-z0-9_]*\\s*\\(", "test(", l[1])
    r <- tryCatch(fm2_fit(list(mdir = rd), paste0("auto_", tag), l, mstr, paste("Automatic Markov route:", lab), A$data_file, ea, A$host, list(), list()),
                  error = function(e) { cat("   fit error:", conditionMessage(e), "\n"); NULL })
    if (!is.null(r)) { r$model <- m; r$fit_dir <- normalizePath(r$fit_dir, winslash = "/") }; r }
  LOG <- list(); step <- 0L
  addlog <- function(lab, ref, test, t, dec, f) { step <<- step + 1L
    LOG[[length(LOG) + 1L]] <<- data.frame(Step = step, Model = lab, `Compared with` = ref, Test = test, NPar = if (is.null(f)) NA else f$npar,
      `-2LL` = if (is.null(f)) NA else round(f$ofv, 3), dOFV = if (is.null(t)) NA else round(-t$d, 3), df = if (is.null(t)) NA else t$df, p = if (is.null(t)) NA else signif(t$p, 4),
      RetCode = if (is.null(f)) NA else f$ret, Decision = dec, Fit = if (is.null(f)) "FAILED" else basename(f$fit_dir), check.names = FALSE) }
  lrt <- function(s, b) { d <- s$ofv - b$ofv; df <- b$npar - s$npar; list(d = d, df = df, p = if (df > 0) (if (d > 0) stats::pchisq(d, df, lower.tail = FALSE) else 1) else NA_real_) }
  ntr <- function(m) sum(m$flows$from %in% states & m$flows$to %in% states)
  lab0 <- sprintf("Markov %d states, %d transitions%s", length(states), ntr(m), if (length(dtr)) sprintf(", drug %s on %s", drug, paste(dtr, collapse = ", ")) else "")
  status(sprintf("3. the Markov model in NLME (%s), from the transition-proportion estimates", meth))
  full <- fitm(m, "mkv", lab0)
  if (is.null(full)) { status("STOPPED: the Markov fit failed (see the log)"); return(invisible(NULL)) }
  addlog(lab0, "", "initial values from the transition proportions", NULL, "starting model", full); best <- list(lab = lab0, fit = full)
  cat(sprintf("-2LL = %s (%s)\n", round(full$ofv, 3), meth))
  # 3b. very small rates removed (< 5 % of the largest rate out of the same state; drug transitions kept), LRT
  if (isTRUE(K$prune)) {
    pv <- mg_params(best$fit$model); fl <- best$fit$model$flows; fp <- mg_flow_pars(best$fit$model)
    val <- function(p) { v <- best$fit$est$th[[paste0("tv", p)]]; if (is.null(v) || !is.finite(v)) pv$value[match(p, pv$name)] else v }
    ii <- which(fl$from %in% states & fl$to %in% states)
    rv <- vapply(ii, function(i) { p <- if (fl$type[i] == "k") fp[[i]][1] else mg_mkv_base(fl$from[i], fl$to[i]); v <- val(p); if (is.null(v) || !is.finite(v)) NA_real_ else v }, 0)
    mx <- tapply(rv, fl$from[ii], max, na.rm = TRUE)
    # rates INTO an absorbing state (dropout) are a process of their own, small by nature: never removed
    small <- ii[fl$type[ii] == "k" & is.finite(rv) & rv < 0.05 * mx[fl$from[ii]] & !fl$to[ii] %in% states[cds %in% ab]]
    if (length(small)) {
      lab <- sprintf("Markov %d states, %d transitions (%s removed)%s", length(states), ntr(best$fit$model) - length(small),
                     paste(sprintf("%s->%s", cds[match(fl$from[small], states)], cds[match(fl$to[small], states)]), collapse = ", "),
                     if (length(dtr)) sprintf(", drug %s on %s", drug, paste(dtr, collapse = ", ")) else "")
      cat(sprintf("Very small rates (< 5 %% of the largest rate out of the same state; rates into an absorbing state are kept): %s\n", paste(sprintf("%s = %s", vapply(small, function(i) fp[[i]][1], ""), signif(rv[match(small, ii)], 3)), collapse = ", ")))
      status("3. ", lab)
      m2 <- best$fit$model; m2$flows <- m2$flows[-small, , drop = FALSE]; m2 <- mg_carry(m2, best$fit$est)
      f2 <- fitm(m2, "mkv_reduced", lab)
      if (!is.null(f2)) { t <- lrt(f2, best$fit); keep <- isTRUE(t$p < a_str)
        addlog(lab, best$lab, sprintf("LRT, simpler model (%d rates removed; rate = 0 is on the bound: conservative)", length(small)), t,
               if (keep) "REJECTED: the rates are needed" else "ACCEPTED: the transitions removed", f2)
        cat(sprintf("-> small rates %s (p = %s)\n", if (keep) "kept" else "removed", signif(t$p, 3)))
        if (!keep) best <- list(lab = lab, fit = f2) }
      else addlog(lab, best$lab, "", NULL, "FIT FAILED", NULL) }
    else cat("No very small rate (every rate >= 5 % of the largest rate out of its state, rates into an absorbing state not counted): all transitions kept.\n") }
  # 3c. the drug effect: is it needed? (LRT)
  if (length(dtr) && isTRUE(K$drug_test)) {
    lab <- paste0(best$lab, ", without the drug effect"); status("3. ", lab)
    m3 <- best$fit$model
    for (t1 in dtr) { ft <- strsplit(t1, "->", fixed = TRUE)[[1]]; m3 <- mg_mkv_drug(m3, sname(ft[1]), sname(ft[2]), form = "none") }
    m3 <- mg_carry(m3, best$fit$est); f3 <- fitm(m3, "mkv_nodrug", lab)
    if (!is.null(f3)) { t <- lrt(f3, best$fit); keep <- isTRUE(t$p < a_str)
      addlog(lab, best$lab, "LRT, simpler model (drug effect removed)", t, if (keep) "REJECTED: the drug effect is needed" else "ACCEPTED: no drug effect", f3)
      cat(sprintf("-> drug effect %s (p = %s)\n", if (keep) "kept" else "removed", signif(t$p, 3)))
      if (!keep) best <- list(lab = lab, fit = f3) }
    else addlog(lab, best$lab, "", NULL, "FIT FAILED", NULL) }
  lad <- do.call(rbind, LOG); utils::write.csv(lad, file.path(rd, "auto_structural_models.csv"), row.names = FALSE)
  fin <- best$fit; cat(sprintf("\nFINAL MARKOV MODEL: %s, -2LL %s\n", best$lab, round(fin$ofv, 3)))
  th <- tryCatch(utils::read.csv(file.path(fin$fit_dir, "theta.csv"), check.names = FALSE), error = function(e) NULL)
  if (!is.null(th)) { cmp <- data.frame(Parameter = th$Parameter, `Transition fit (start)` = vapply(th$Parameter, function(p) if (is.null(par[[p]])) NA_real_ else signif(as.numeric(par[[p]]), 4), 0),
                                       `Markov model` = signif(num(th$Estimate), 4), check.names = FALSE)
    print(cmp, row.names = FALSE); utils::write.csv(cmp, file.path(rd, "auto_transition_vs_markov.csv"), row.names = FALSE) }
  # ---- 4. Markov VPC (simulation PML run by the engine on the design of the data)
  status("4. Markov VPC")
  G <- list(vpc = TRUE, vpc_by = st, nrep = 100L)
  if (isTRUE(A$ask_final)) {
    scols <- Filter(function(n) { x <- sdat[[n]]; ok <- !is.na(x); any(ok) && length(unique(x[ok])) %in% 2:12 &&
      all(tapply(as.character(x[ok]), sdat[[A$idcol]][ok], function(v) length(unique(v))) == 1) }, setdiff(names(sdat), c(A$idcol, A$tcol, K$col)))
    hr("MODEL FOUND - choose the VPC")
    cat("Columns that can stratify (one value per subject, 2 - 12 values):", if (length(scols)) paste(scols, collapse = ", ") else "none", "\n")
    old_a <- options(pkwf.auto = FALSE)
    G <- tryCatch({ v <- ask_choice("Markov VPC (proportion of subjects in each state, observed vs simulated):", c("VPC", "No VPC"), "VPC")
      vb <- if (v == "VPC") ask_names("  Stratify the VPC by (comma-separated, blank = none)", paste(st, collapse = ", "), allowed = scols) else character(0)
      nr <- if (v == "VPC") as.integer(ask_number("  VPC replicates", 100, integer = TRUE, min = 20, max = 1000)) else 100L
      list(vpc = v == "VPC", vpc_by = vb, nrep = nr) }, error = function(e) { cat("   (question not answered - the defaults are used)\n"); G })
    options(old_a) }
  fdir <- file.path(rd, "FINAL_MODEL"); dir.create(fdir, showWarnings = FALSE)
  fin$par_file <- tryCatch(fm_param_table(fin$fit_dir, fdir), error = function(e) NULL)
  if (isTRUE(G$vpc)) fin$vpc_dir <- tryCatch({
    mf <- mg_carry(fin$model, fin$est)
    S <- mg_mkv_sim_run(mf, o, normalizePath(A$data_file, winslash = "/"), paste("##MAP ", paste(mstr, collapse = " ")), file.path(rd, "MARKOV_SIM"), nrep = G$nrep)
    d2 <- mg_mkv_extend(dd, "id", "time", "y", num(ab)); vdir <- file.path(rd, paste0("VPC_", basename(fin$fit_dir), "_markov")); dir.create(vdir, showWarnings = FALSE)
    vb <- intersect(G$vpc_by, names(sdat)); sv <- if (length(vb)) do.call(paste, c(lapply(vb, function(s) paste(s, "=", sdat[[s]])), sep = ", ")) else rep("all subjects", nrow(sdat))
    smap <- tapply(sv, as.character(sdat[[A$idcol]]), `[`, 1)
    PR <- NULL; TT <- NULL
    for (g in unique(smap)) { ids <- names(smap)[smap == g]
      V <- mg_mkv_vpc_sum(d2[as.character(d2$id) %in% ids, , drop = FALSE], S[as.character(S$id) %in% ids, , drop = FALSE], cds)
      PR <- rbind(PR, cbind(stratum = g, V$prop))
      po <- prop.table(V$tobs, 1); ps <- prop.table(V$tsim, 1)
      TT <- rbind(TT, data.frame(stratum = g, from = rep(rownames(po), ncol(po)), to = rep(colnames(po), each = nrow(po)), observed = round(as.vector(po), 3), simulated = round(as.vector(ps), 3))) }
    utils::write.csv(PR, file.path(vdir, "markov_vpc_proportions.csv"), row.names = FALSE); utils::write.csv(TT, file.path(vdir, "markov_vpc_transitions.csv"), row.names = FALSE)
    PR$inside <- PR$obs >= PR$lo - 1e-9 & PR$obs <= PR$hi + 1e-9
    cat(sprintf("   %s (Markov): observed proportion inside the simulated 90%% interval in %d %% of the %d stratum x state x time points\n", o, round(100 * mean(PR$inside, na.rm = TRUE)), nrow(PR)))
    if (requireNamespace("ggplot2", quietly = TRUE)) {
      so <- unique(PR$stratum); nv <- suppressWarnings(as.numeric(sub("^.*?(-?[0-9.]+)[^0-9]*$", "\\1", so))); if (all(is.finite(nv))) so <- so[order(nv)]
      PR$stratum <- factor(PR$stratum, so); PR$lab <- factor(sprintf("%s = %s", sname(PR$state), PR$state), sprintf("%s = %s", states, cds))
      p <- ggplot2::ggplot(PR, ggplot2::aes(t)) + ggplot2::geom_ribbon(ggplot2::aes(ymin = lo, ymax = hi), fill = "#3a7bd5", alpha = 0.25) +
        ggplot2::geom_line(ggplot2::aes(y = md), colour = "#3a7bd5", linewidth = 0.8) + ggplot2::geom_line(ggplot2::aes(y = obs), colour = "black") + ggplot2::geom_point(ggplot2::aes(y = obs), size = 1.2) +
        ggplot2::facet_grid(lab ~ stratum) + ggplot2::coord_cartesian(ylim = c(0, 1)) + ggplot2::theme_bw(base_size = 10) +
        ggplot2::labs(title = sprintf("Markov VPC %s - %s (%d replicates)", o, if (length(vb)) paste("by", paste(vb, collapse = " + ")) else "all subjects", G$nrep),
                      subtitle = "black = observed proportion of subjects in the state; blue = simulated median and 5-95 % (after an absorbing state the subject stays in it)", x = "Time", y = "proportion")
      suppressMessages(ggplot2::ggsave(file.path(vdir, sprintf("VPC_%s_markov.png", o)), p, width = min(18, 4 + 3 * length(so)), height = 2.5 + 2 * length(states), dpi = 120)); print(p) }
    vdir }, error = function(e) { cat("VPC error:", conditionMessage(e), "\n"); NULL })
  try(fm_finalize(fdir, fin))
  for (x in c(fin$mmdl, fin$mdl, A$data_file, file.path(tdir, c("transition_fit.png", "transition_fit_estimates.csv", "transition_proportions.csv")),
              file.path(rd, c("auto_transition_vs_markov.csv", "auto_structural_models.csv")), if (!is.null(fin$vpc_dir)) list.files(fin$vpc_dir, full.names = TRUE)))
    if (!is.null(x) && file.exists(x)) file.copy(x, fdir, overwrite = TRUE)
  REF <- list(); for (i in seq_len(nrow(lad))) { a <- lad$Fit[i]; b <- lad$Fit[match(lad[["Compared with"]][i], lad$Model)]
    if (!is.na(b) && a != "FAILED" && b != "FAILED") REF[[normalizePath(file.path(rd, a), winslash = "/")]] <- normalizePath(file.path(rd, b), winslash = "/") }
  RES <- list(ladder = lad, screen = NULL, base = fin$fit_dir, base_label = best$lab, final = fin$fit_dir, kept = character(0), strata = G$vpc_by,
              ref = REF, final_dir = normalizePath(fdir, winslash = "/"), scm_dir = NULL, t = Sys.time(), what = "markov")
  saveRDS(RES, file.path(rd, "auto_result.rds"))
  status("5. report (Word + HTML)")
  rep <- tryCatch(mg_auto_report(A, RES), error = function(e) { cat("REPORT ERROR:", conditionMessage(e), "\n"); NULL })
  if (!is.null(rep)) { RES$report <- rep; saveRDS(RES, file.path(rd, "auto_result.rds")) }
  try(writeLines(c(sprintf("AUTOMATIC MARKOV RUN %s - finished %s", basename(rd), format(Sys.time(), "%Y-%m-%d %H:%M")), "",
    "ALL the results of this run are in this folder:", paste0("  ", normalizePath(rd, winslash = "\\")), "",
    "REPORT (Word + HTML):", if (!is.null(rep)) paste0("  ", normalizePath(c(rep$docx, rep$html), winslash = "\\")) else "  (not made: see the log in tab 3)", "",
    "FINAL MODEL:", paste0("  ", normalizePath(fdir, winslash = "\\"), "   (", best$lab, ")"), "",
    "  TRANSITION_FIT\\transition_fit.png           step 2: observed vs predicted transition proportions (fitted rates)",
    "  TRANSITION_FIT\\transition_fit_estimates.csv  step 2: starting values and estimates",
    "  auto_structural_models.csv                  step 3: the Markov models compared (LRT)",
    "  auto_transition_vs_markov.csv               the initial values (proportion fit) next to the NLME estimates",
    "  fitmodel_auto_*                             every fit;  VPC_*_markov: the Markov VPC"), file.path(rd, "READ_ME_RESULTS.txt")), silent = TRUE)
  status(if (!is.null(rep)) paste("DONE - report:", rep$docx) else "DONE (no report: see the log)")
  hr("AUTOMATIC MARKOV ROUTE - DONE"); cat("FINAL folder:", fdir, "\n")
  invisible(RES)
}
#<<< QC piece G10
