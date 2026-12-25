###############################################################################################
#  QC STEP 47 - Model builder: search of the starting values, automatic route of my list
#
#  Does:      With the average PK fixed, the likelihood of each response (PD, score, count,
#             events, Markov) computed in plain R for several shapes from many starting
#             points; then the automatic route of the user's own list of models.
#  Input:     Dataset with a PK and other responses
#  Output:    Ranked shapes, starting values, observed against predicted; fit folders, VPC,
#             report
#  Check:     One -2LL recomputed by hand (function mg_scout_pred); the rule of the quality
#             (function mg_scout_fit)
#
#  Source:    06_shiny_app/model_graph.R (copied word for word; do not edit here)
#
#  Functions: mg_auto_mkv_vpc, mg_scout_plot, mg_auto_list_run, mg_graft, mg_pk_estargs,
#             mg_auto_chain_run, mg_scout_asg, mg_scout_reach, mg_scout_core, mg_scout_ctx,
#             mg_scout_prep, mg_scout_loop, mg_scout_ode, mg_scout_expm, mg_scout_pred,
#             mg_scout_m2ll, mg_scout_starts, mg_scout_fit, mg_scout_bins, mg_scout_set,
#             mg_scout_label, mg_mkv_dir, mg_scout_shapes, mg_scout_one, mg_scout_pick,
#             mg_scout_split, mg_scout_pk, mg_scout, mg_scout_use, mg_scout_levels
###############################################################################################

#>>> QC piece G13: lines 3985-4173 of model_graph.R

# ---- AUTOMATIC ROUTE FOR "MY LIST OF MODELS" WITH ANY RESPONSES (PK alone, PK + PD, scores, counts, events, Markov, together):
#   1. the average PK of each PK structure: quick NCA + curve stripping -> Ka, lag time, Ktr of 1, 2, 3 transit compartments, transit
#      statement, Weibull, gamma, inverse Gaussian (mg_spec_start) -> the typical curve of each dose group fitted, then fixed
#   2. the search of the starting values of every other response in plain R (mg_scout); A$shapes: the shape of each response too
#   3. the complete model in NLME (all the responses together, or the PK first: A$seq), model after model of the list
#   4. comparison with the best so far: likelihood ratio test when one model is a special case of the other, else AIC
#   5. VPC of every response (a Markov response by simulation), then the report. No covariate search in this route
# the Markov VPC of a fit: simulation by the engine on the design of the data, proportion of subjects in each state per time
mg_auto_mkv_vpc <- function(fin, o, d, idcol, tcol, ycol, data_file, mstr, rd, vb = character(0), nrep = 100L) { num <- function(v) suppressWarnings(as.numeric(as.character(v)))
  mf <- mg_carry(fin$model, fin$est); X <- mg_mkv_of(mf, o); cds <- num(X$codes); sname <- function(k) X$states[match(num(k), cds)]
  dd <- data.frame(id = d[[idcol]], time = num(d[[tcol]]), y = num(d[[ycol]])); dd <- dd[is.finite(dd$y) & is.finite(dd$time), , drop = FALSE]
  S <- mg_mkv_sim_run(mf, o, normalizePath(data_file, winslash = "/"), paste("##MAP ", paste(mstr, collapse = " ")), file.path(rd, paste0("MARKOV_SIM_", o)), nrep = nrep)
  d2 <- mg_mkv_extend(dd, "id", "time", "y", cds[X$states %in% X$absorbing]); vdir <- file.path(rd, paste0("VPC_", basename(fin$fit_dir), "_", o)); dir.create(vdir, showWarnings = FALSE)
  vb <- intersect(vb, names(d)); sv <- if (length(vb)) do.call(paste, c(lapply(vb, function(s) paste(s, "=", d[[s]])), sep = ", ")) else rep("all subjects", nrow(d)); smap <- tapply(sv, as.character(d[[idcol]]), `[`, 1); PR <- NULL; TT <- NULL
  for (g in unique(smap)) { ids <- names(smap)[smap == g]; V <- mg_mkv_vpc_sum(d2[as.character(d2$id) %in% ids, , drop = FALSE], S[as.character(S$id) %in% ids, , drop = FALSE], cds); PR <- rbind(PR, cbind(stratum = g, V$prop))
    po <- prop.table(V$tobs, 1); ps <- prop.table(V$tsim, 1); TT <- rbind(TT, data.frame(stratum = g, from = rep(rownames(po), ncol(po)), to = rep(colnames(po), each = nrow(po)), observed = round(as.vector(po), 3), simulated = round(as.vector(ps), 3))) }
  utils::write.csv(PR, file.path(vdir, "markov_vpc_proportions.csv"), row.names = FALSE); utils::write.csv(TT, file.path(vdir, "markov_vpc_transitions.csv"), row.names = FALSE)
  cat(sprintf("   %s (Markov): observed proportion inside the simulated 90%% interval in %d %% of the %d stratum x state x time points\n", o, round(100 * mean(PR$obs >= PR$lo - 1e-9 & PR$obs <= PR$hi + 1e-9, na.rm = TRUE)), nrow(PR)))
  if (requireNamespace("ggplot2", quietly = TRUE)) { so <- unique(PR$stratum); nv <- suppressWarnings(as.numeric(sub("^.*?(-?[0-9.]+)[^0-9]*$", "\\1", so))); if (all(is.finite(nv))) so <- so[order(nv)]
    PR$stratum <- factor(PR$stratum, so); PR$lab <- factor(sprintf("%s = %s", sname(PR$state), PR$state), sprintf("%s = %s", X$states, cds))
    p <- ggplot2::ggplot(PR, ggplot2::aes(t)) + ggplot2::geom_ribbon(ggplot2::aes(ymin = lo, ymax = hi), fill = "#3a7bd5", alpha = 0.25) + ggplot2::geom_line(ggplot2::aes(y = md), colour = "#3a7bd5", linewidth = 0.8) +
      ggplot2::geom_line(ggplot2::aes(y = obs), colour = "black") + ggplot2::geom_point(ggplot2::aes(y = obs), size = 1.2) + ggplot2::facet_grid(lab ~ stratum) + ggplot2::coord_cartesian(ylim = c(0, 1)) + ggplot2::theme_bw(base_size = 10) +
      ggplot2::labs(title = sprintf("Markov VPC %s (%d replicates)", o, nrep), subtitle = "black = observed proportion of subjects in the state; blue = simulated median and 5-95 % (after an absorbing state the subject stays in it)", x = "Time", y = "proportion")
    suppressMessages(ggplot2::ggsave(file.path(vdir, sprintf("VPC_%s_markov.png", o)), p, width = min(18, 4 + 3 * length(so)), height = 2.5 + 2 * length(X$states), dpi = 120)); print(p) }
  vdir }
# observed against predicted of one shape of the search: per dose group (columns) and time bin (x)
mg_scout_plot <- function(S, shape = S$used) { C <- S$fits[[shape]]$cells; if (is.null(C) || !requireNamespace("ggplot2", quietly = TRUE)) return(NULL); k <- strsplit(C$cell, " ", fixed = TRUE); C$g <- paste("dose group", vapply(k, `[`, "", 1L)); C$b <- as.integer(vapply(k, `[`, "", 2L))
  if (any(lengths(k) > 2L)) C$what <- paste("from state", vapply(k, `[`, "", 3L), C$what)
  C$g <- factor(C$g, unique(C$g[order(as.integer(vapply(k, `[`, "", 1L)))])); m1 <- identical(unique(C$what), "mean"); dv <- if (m1) 1 else pmax(C$n, 1); D <- rbind(data.frame(C[c("g", "b", "what")], v = C$observed / dv, w = "observed"), data.frame(C[c("g", "b", "what")], v = C$predicted / dv, w = "predicted"))
  ggplot2::ggplot(D, ggplot2::aes(b, v, colour = w)) + ggplot2::geom_line() + ggplot2::geom_point(size = 1.6) + ggplot2::facet_grid(what ~ g, scales = "free_y") + ggplot2::scale_colour_manual(values = c(observed = "black", predicted = "#3a7bd5"), name = NULL) + ggplot2::theme_bw(base_size = 11) + ggplot2::theme(legend.position = "top") +
    ggplot2::labs(title = paste0(S$o, ": ", shape), subtitle = S$fits[[shape]]$crit, x = "time bin (1 = the earliest)", y = if (m1) "mean of the bin" else "per record of the bin") }
mg_auto_list_run <- function(A) {
  on.exit(options(pkwf.seq_ipp = NULL, pkwf.seq_tried = NULL), add = TRUE); rd <- A$rd; a_str <- A$a_str %||% 0.05; num <- function(v) suppressWarnings(as.numeric(as.character(v)))
  status <- function(...) { x <- paste0(...); if (!grepl("^(DONE|STOPPED)", x)) x <- paste0(A$stage %||% "", x); writeLines(c(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), x), file.path(rd, "auto_status.txt")); hr(paste("AUTOMATIC ROUTE, MY LIST -", x)) }
  sdat <- utils::read.csv(A$data_file, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA", ".")); C <- A$cands; if (!length(C)) stop("the list has no model", call. = FALSE)
  st <- intersect(A$strata %||% character(0), names(sdat)); scol <- NULL; fdat <- sdat
  if (length(st) == 1L) scol <- st else if (length(st) > 1L) { fdat$STRATUM__ <- do.call(paste, c(lapply(st, function(s) paste(s, sdat[[s]])), sep = ", ")); scol <- "STRATUM__" }
  sdir <- file.path(rd, "STARTING_VALUES"); dir.create(sdir, showWarnings = FALSE); PKC <- A$pkc %||% list(); allm <- function() { L <- rbind(A$pre$ladder, do.call(rbind, LOG)); L$Step <- seq_len(nrow(L)); L }; INI <- NULL; LOG <- list(); SQ <- list(); best <- NULL; done <- list(); FITS <- list()
  bad <- function(f) is.null(f) || !is.finite(f$ofv %||% NA) || (is.finite(f$ret %||% NA) && !f$ret %in% 1:4); disc <- c("cat", "count", "tte", "markov")
  addlog <- function(lab, ref, test, t, dec, f) LOG[[length(LOG) + 1L]] <<- data.frame(Step = length(LOG) + 1L, Model = lab, `Compared with` = ref, Test = test, NPar = if (is.null(f)) NA else f$npar, `-2LL` = if (is.null(f)) NA else round(f$ofv, 3),
    dOFV = if (is.null(t)) NA else round(-t$d, 3), df = if (is.null(t)) NA else t$df, p = if (is.null(t)) NA else signif(t$p, 4), RetCode = if (is.null(f)) NA else f$ret, Decision = dec, Fit = if (is.null(f)) "FAILED" else basename(f$fit_dir), check.names = FALSE)
  eaof <- function(m) { ea <- A$estargs; if (any(m$obs$err %in% disc)) ea <- sub("method=[^ ]+", paste0("method=", if (any(mg_params(m)$eta)) "Laplacian" else "Naive-Pooled"), ea)
    if (nrow(mg_trans(m)) || nrow(mg_dly(m))) ea <- sub("ODE=(MatrixExponent|DVERK)", "ODE=AutoDetect", ea) else if (any(m$doses$clock) || any(m$flows$type %in% c("expr", "mm"))) ea <- sub("ODE=MatrixExponent", "ODE=DVERK", ea, fixed = TRUE); ea }
  mpof <- function(e, m) { mp <- unlist(e$map); x <- setdiff(names(mg_cov_model(m)$decl), names(mp)); mp[x] <- x; paste0(names(mp), "=", mp) }
  fitm <- function(e, m, tag, lab, est = list()) { mstr <- mpof(e, m); pk <- mg_scout_split(m)$pk
    # the PK stage of the sequential fit: once per PK structure
    options(pkwf.seq_ipp = SQ[[e$pk]]$ipp, pkwf.seq_tried = SQ[[e$pk]]$tried); if (length(setdiff(m$obs$name, pk))) { mg_auto_seq_on(A, m, pk, mstr, A$data_file, rd); SQ[[e$pk]] <<- list(ipp = getOption("pkwf.seq_ipp"), tried = getOption("pkwf.seq_tried")) }
    ea <- eaof(m)
    l <- mg_pml(m); l[1] <- sub("^\\s*[A-Za-z_][A-Za-z0-9_]*\\s*\\(", "test(", l[1])
    r <- tryCatch(fm2_fit(list(mdir = rd), paste0("auto_", tag), l, mstr, paste("Automatic route, my list:", lab), A$data_file, ea, A$host, est, list()), error = function(err) { cat("   fit error:", conditionMessage(err), "\n"); NULL })
    if (!is.null(r)) { r$model <- m; r$mstr <- mstr; r$fit_dir <- normalizePath(r$fit_dir, winslash = "/") }; r }
  for (i in seq_along(C)) { e <- C[[i]]; m <- e$m; lab <- e$label; W <- mg_scout_split(m); hr(sprintf("MODEL %d of %d: %s", i, length(C), lab))
    # ---- 1. the PK
    status(sprintf("%d/%d %s: average PK", i, length(C), lab)); pn <- mg_params(mg_scout_core(m, W$pk))$name
    if (is.null(PKC[[e$pk]])) { qn <- if (length(W$pk)) tryCatch(mg_strip_of(m, sdat, e$map, W$pk[1], st), error = function(err) { cat("NCA not possible:", conditionMessage(err), "\n"); NULL })
      if (!is.null(qn)) { try(mg_strip_say(qn)); try(fm_qc_files(rd, qn$strip_tab, qn$strip_prof)); th <- qn$tv[intersect(names(qn$tv), c("tvCl", "tvV", "tvKa", "tvTlag"))]; th <- th[is.finite(th) & th > 0]; f <- qn$tv["F"]; if (length(f) && is.finite(f) && f > 0 && f < 1) th["tvlogitF"] <- log(f / (1 - f))
        est <- list(th = th, strip = qn$strip); if (!is.null(e$spec)) est <- mg_spec_start(m, est, e$spec, NULL); m <- mg_carry(m, est); cat("Starting values of the PK (NCA, stripping and the rules of the delays):", paste(sprintf("%s = %s", sub("^tv", "", names(est$th)), signif(est$th, 4)), collapse = ", "), "\n") } }
    else for (n in names(PKC[[e$pk]])) m <- mg_set_par(m, n, value = PKC[[e$pk]][[n]])
    # ---- 2. the other responses
    SC <- tryCatch(mg_scout(m, fdat, e$map, shapes = isTRUE(A$shapes), keep = isTRUE(A$shapes), pd_models = e$pdm, pk_fit = is.null(PKC[[e$pk]]), strata = scol, say = function(...) status(sprintf("%d/%d %s: search of the starting values, %s", i, length(C), lab, paste(..., sep = ": ")))), error = function(err) { cat("SEARCH OF THE STARTING VALUES:", conditionMessage(err), "- the values of the model are kept\n"); NULL })
    chg <- FALSE
    if (!is.null(SC)) { cat(SC$pk, "\n", if (nzchar(SC$note)) paste0(SC$note, "\n") else "", sep = ""); m <- SC$model
      for (o in names(SC$res)) { S <- SC$res[[o]]; if (is.null(S$tab)) { cat(sprintf("%s: no search (%s): the values of the model are kept.\n", o, S$err)); next }
        cat("\n", o, "\n", sep = ""); print(S$tab[, c("Shape", "-2LL", "NPar", "dAIC", "Quality")], row.names = FALSE); k <- match(S$used, S$tab$Shape); cat(sprintf("-> %s (%s): %s\n   %s\n", S$used, S$tab$Quality[k], S$tab$Values[k], S$tab$Note[k]))
        if (S$tab$Quality[k] == "poor") cat("   POOR: this shape does not follow the data even at its best values. The fit goes on; look at the plot in STARTING_VALUES and consider another shape.\n")
        if (!isTRUE(S$tab$Present[k])) { chg <- TRUE; lab <- paste0(lab, " | ", o, " -> ", sub("^.*PD ", "PD ", S$used)) }
        tg <- sprintf("model%d_%s", i, o); utils::write.csv(S$tab, file.path(sdir, paste0(tg, "_shapes.csv")), row.names = FALSE); utils::write.csv(S$fits[[S$used]]$cells, file.path(sdir, paste0(tg, "_observed_predicted.csv")), row.names = FALSE)
        p <- tryCatch(mg_scout_plot(S), error = function(err) NULL); if (!is.null(p)) try(suppressMessages(ggplot2::ggsave(file.path(sdir, paste0(tg, ".png")), p, width = 9, height = 5.5, dpi = 110))) } }
    if (is.null(PKC[[e$pk]])) { v <- mg_params(m); v <- v[v$name %in% pn, ]; PKC[[e$pk]] <- stats::setNames(as.list(num(v$value)), v$name) }
    key <- paste(mg_pml(m), collapse = "\n"); if (any(vapply(done, identical, TRUE, key))) { cat("The search arrives at a model already fitted: not fitted again.\n"); addlog(lab, "", "", NULL, "the same model as one already fitted", NULL); LOG[[length(LOG)]]$Fit <- "FAILED"; next }; done[[length(done) + 1L]] <- key
    v <- mg_params(m); INI <- rbind(INI, data.frame(Model = lab, Parameter = v$name, Start = v$value, Random_effect = v$eta))
    # ---- 3. the complete model in NLME
    status(sprintf("%d/%d %s: NLME fit", i, length(C), lab)); f <- fitm(e, m, sprintf("list%d", i), lab)
    if (bad(f)) { cat("The fit had a problem", if (!is.null(f)) sprintf("(RetCode %s, -2LL %s)", f$ret, signif(f$ofv, 6)) else "", "- second try: random effects only on the PK and the baselines.\n"); pv <- mg_params(m)
      dro <- setdiff(pv$name[pv$eta], c(intersect(pn, pv$name[pv$role %in% c("volume", "cle", "ka")]), grep("^(E0|R0|h0|a|Ebase|Circ0)(pd|_.*)?$", pv$name, value = TRUE)))
      if (length(dro)) { m1 <- m; for (n in dro) m1 <- mg_set_par(m1, n, eta = FALSE); f1 <- fitm(e, m1, sprintf("list%d_try2", i), paste(lab, "(fewer random effects)")); if (!bad(f1) || is.null(f)) { addlog(lab, "", "", NULL, "FIT PROBLEM: second try with fewer random effects", f); f <- f1; lab <- paste(lab, "(fewer random effects)"); chg <- TRUE } } }
    if (is.null(f)) { addlog(lab, if (is.null(best)) "" else best$lab, "", NULL, "FIT FAILED", NULL); next }
    # ---- 4. against the best so far. A model that did not converge never replaces one that did
    if (is.null(best)) { addlog(lab, "", "", NULL, if (bad(f)) "starting model (FIT PROBLEM)" else "starting model", f); best <- list(lab = lab, fit = f, i = i, chg = chg, e = e); next }
    sm <- !chg && !best$chg && !is.null(A$nest); up <- sm && isTRUE(A$nest[best$i, i]) && f$npar > best$fit$npar; dn <- sm && isTRUE(A$nest[i, best$i]) && f$npar < best$fit$npar
    if (up || dn) { s <- if (up) best$fit else f; b <- if (up) f else best$fit; d <- s$ofv - b$ofv; df <- b$npar - s$npar; p <- if (d > 0) stats::pchisq(d, df, lower.tail = FALSE) else 1; win <- if (up) p < a_str else p >= a_str; t <- list(d = if (up) d else -d, df = df, p = p); tx <- if (up) "LRT, bigger model" else "LRT, smaller model" }
    else { da <- (f$ofv + 2 * f$npar) - (best$fit$ofv + 2 * best$fit$npar); win <- da < 0; t <- list(d = best$fit$ofv - f$ofv, df = NA, p = NA); tx <- sprintf("AIC (not nested): %s%.2f", if (da > 0) "+" else "", da) }
    if (bad(f) && !bad(best$fit)) win <- FALSE else if (!bad(f) && bad(best$fit)) win <- TRUE
    addlog(lab, best$lab, tx, t, paste0(if (win) "ACCEPTED" else "REJECTED", if (bad(f)) " (FIT PROBLEM)" else ""), f); cat(sprintf("-> %s: %s\n", tx, if (win) "this model becomes the best" else "the previous one stays")); if (win) best <- list(lab = lab, fit = f, i = i, chg = chg, e = e)
    utils::write.csv(allm(), file.path(rd, "auto_structural_models.csv"), row.names = FALSE) }
  if (is.null(best)) { status("STOPPED: no model of the list could be fitted (see the log)"); return(invisible(NULL)) }
  # ---- 4b. covariates on the parameters of the responses (the covariates of the PK stay in the model): ETA against covariate, then SCM
  scr <- NULL; kept <- character(0); scm_dir <- NULL; bfit <- best$fit
  if (isTRUE(A$resp_cov) && NROW(A$covs)) { status("covariates of the responses: ETA against covariate"); m <- best$fit$model; pn <- mg_params(mg_scout_core(m, mg_scout_split(m)$pk))$name
    scr <- tryCatch(mg_auto_screen(best$fit$fit_dir, sdat, A$idcol, A$covs, A$a_eta), error = function(e) { cat("ETA test not possible:", conditionMessage(e), "\n"); NULL })
    if (!is.null(scr)) scr <- scr[scr$Parameter %in% setdiff(mg_params(m)$name, pn), , drop = FALSE]
    if (!NROW(scr)) cat("No parameter of the responses has a random effect: no covariate to test on them.\n") else {
      utils::write.csv(scr, file.path(rd, "auto_eta_covariate_screening.csv"), row.names = FALSE); print(scr[, c("ETA", "Covariate", "Type", "Statistic", "p", "Selected")], row.names = FALSE); cd <- unique(scr[scr$Selected, c("Parameter", "Covariate"), drop = FALSE])
      if (!nrow(cd)) cat(sprintf("No trend with p < %s: no covariate on the responses.\n", A$a_eta)) else if (bad(best$fit)) cat("The best model did not converge: no covariate search on the responses.\n") else {
        status(sprintf("covariates of the responses, search (SCM) on %d relation(s): %s", nrow(cd), paste(paste0(cd$Parameter, "-", cd$Covariate), collapse = ", "))); scm_dir <- file.path(rd, "scm"); dir.create(scm_dir, showWarnings = FALSE); file.copy(A$data_file, scm_dir, overwrite = TRUE)
        bm <- mg_carry(m, best$fit$est); x <- setdiff(A$covdecl$name, bm$covs$name); if (length(x)) bm$covs <- rbind(bm$covs[, names(A$covdecl), drop = FALSE], A$covdecl[A$covdecl$name %in% x, , drop = FALSE])
        # a parameter that can be negative (the logit a) takes its covariate as a difference, the others as a power: mg_cov_model chooses
        cs <- mg_df(par = cd$Parameter, cov = cd$Covariate, form = ifelse(A$covs$type[match(cd$Covariate, A$covs$name)] == "cat", "cat", "power"), expr = "", init = NA_real_); sf <- file.path(scm_dir, "scm_spec.rds")
        saveRDS(list(m = bm, cands = cs, map = mpof(best$e, bm), data_file = normalizePath(file.path(scm_dir, basename(A$data_file)), winslash = "/"), estargs = eaof(bm), host = A$host, rd = normalizePath(scm_dir, winslash = "/"), afwd = A$afwd, abwd = A$abwd, stem = "responses", base_fit = best$fit), sf)
        res <- tryCatch(mg_scm_run(sf), error = function(e) { cat("COVARIATE SEARCH STOPPED:", conditionMessage(e), "\n"); NULL })
        if (is.null(res) || !length(res$rels)) cat("No covariate kept on the responses.\n") else { rl <- vapply(res$rels, function(r) paste0(r$par, "-", r$cov), ""); fm <- res$final$model %||% bm; lab <- paste(best$lab, "+", paste(rl, collapse = ", "))
          status("final model with the covariates of the responses"); f <- fitm(best$e, mg_carry(fm, res$final$est), "final", lab, res$final$est)
          if (bad(f)) cat("The final refit had a problem: the model without these covariates stays the final model (see the folder scm).\n") else { d <- best$fit$ofv - f$ofv; df <- f$npar - best$fit$npar; kept <- rl
            addlog(lab, best$lab, "covariate search (SCM)", list(d = d, df = df, p = if (d > 0 && df > 0) stats::pchisq(d, df, lower.tail = FALSE) else 1), "FINAL MODEL", f); best$fit <- f; best$lab <- lab } } } } }
  lad <- allm(); utils::write.csv(lad, file.path(rd, "auto_structural_models.csv"), row.names = FALSE); utils::write.csv(INI, file.path(rd, "initial_estimates.csv"), row.names = FALSE)
  fin <- best$fit; m <- fin$model; mp <- best$e$map; options(pkwf.seq_ipp = SQ[[best$e$pk]]$ipp); hr(sprintf("FINAL MODEL: %s, -2LL %s", best$lab, round(fin$ofv, 3))); print(lad[, c("Model", "Test", "NPar", "-2LL", "Decision")], row.names = FALSE)
  th <- tryCatch(utils::read.csv(file.path(fin$fit_dir, "theta.csv"), check.names = FALSE), error = function(e) NULL); pv <- mg_params(m)
  if (!is.null(th)) { cmp <- data.frame(Parameter = th$Parameter, `Start (average PK + search)` = signif({ fx <- mg_pml_values(mg_pml(m))$fx; fx$value[match(th$Parameter, fx$name)] }, 4), `NLME estimate` = signif(num(th$Estimate), 4), check.names = FALSE); print(cmp, row.names = FALSE); utils::write.csv(cmp, file.path(rd, "auto_search_vs_nlme.csv"), row.names = FALSE) }
  # ---- 5. the VPC of every response
  status("VPC"); G <- list(vpc = TRUE, vpc_by = st, nrep = 200L); mk <- m$obs$name[m$obs$err == "markov"]
  if (isTRUE(A$ask_final)) { scols <- Filter(function(n) { x <- sdat[[n]]; ok <- !is.na(x); any(ok) && length(unique(x[ok])) %in% 2:12 && all(tapply(as.character(x[ok]), sdat[[A$idcol]][ok], function(v) length(unique(v))) == 1) }, setdiff(names(sdat), unlist(mp)))
    hr("MODEL FOUND - choose the VPC"); cat("Columns that can stratify (one value per subject, 2 - 12 values):", if (length(scols)) paste(scols, collapse = ", ") else "none", "\n"); old_a <- options(pkwf.auto = FALSE)
    G <- tryCatch({ v <- ask_choice("VPC of every response (observed vs simulated):", c("VPC", "No VPC"), "VPC"); vb <- if (v == "VPC") ask_names("  Stratify the VPC by (comma-separated, blank = none)", paste(st, collapse = ", "), allowed = scols) else character(0)
      nr <- if (v == "VPC") as.integer(ask_number("  VPC replicates", 200, integer = TRUE, min = 20, max = 2000)) else 200L; list(vpc = v == "VPC", vpc_by = vb, nrep = nr) }, error = function(e) { cat("   (question not answered - the defaults are used)\n"); G }); options(old_a) }
  fdir <- file.path(rd, "FINAL_MODEL"); dir.create(fdir, showWarnings = FALSE); fin$par_file <- tryCatch(fm_param_table(fin$fit_dir, fdir), error = function(e) NULL); vd <- character(0)
  if (isTRUE(G$vpc)) { err <- function(e) { cat("VPC error:", conditionMessage(e), "\n"); NULL }
    if (length(setdiff(m$obs$name, mk))) { fin$vpc_dir <- tryCatch(fm_vpc(fin, sdat, A$idcol, A$tcol, G$vpc_by, A$host, "Linear", label = paste(best$lab, "(automatic route)"), nrep = G$nrep), error = err); vd <- c(vd, fin$vpc_dir) }
    for (o in mk) { v <- tryCatch(mg_auto_mkv_vpc(fin, o, sdat, A$idcol, A$tcol, mp[[o]], A$data_file, fin$mstr, rd, G$vpc_by, min(G$nrep, 100L)), error = err); vd <- c(vd, v); if (is.null(fin$vpc_dir)) fin$vpc_dir <- v } }
  try(fm_finalize(fdir, fin))
  for (x in c(fin$mmdl, fin$mdl, A$data_file, file.path(rd, c("auto_search_vs_nlme.csv", "auto_structural_models.csv", "initial_estimates.csv")), list.files(sdir, sprintf("^model%d_", best$i), full.names = TRUE), unlist(lapply(vd, list.files, pattern = "\\.png$", full.names = TRUE)))) if (!is.null(x) && file.exists(x)) file.copy(x, fdir, overwrite = TRUE)
  REF <- list(); for (i in seq_len(nrow(lad))) { a <- lad$Fit[i]; b <- lad$Fit[match(lad[["Compared with"]][i], lad$Model)]; if (!is.na(b) && a != "FAILED" && b != "FAILED") REF[[normalizePath(file.path(rd, a), winslash = "/")]] <- normalizePath(file.path(rd, b), winslash = "/") }
  REF <- c(A$pre$ref, REF); sc <- rbind(A$pre$screen, scr); RES <- list(ladder = lad, screen = sc, base = bfit$fit_dir, base_label = best$lab, final = fin$fit_dir, kept = c(A$pre_kept, kept), strata = G$vpc_by, ref = REF, final_dir = normalizePath(fdir, winslash = "/"), scm_dir = scm_dir, t = Sys.time(), what = A$what); saveRDS(RES, file.path(rd, "auto_result.rds"))
  status("report (Word + HTML)"); rep <- tryCatch(mg_auto_report(A, RES), error = function(e) { cat("REPORT ERROR:", conditionMessage(e), "\n"); NULL }); if (!is.null(rep)) { RES$report <- rep; saveRDS(RES, file.path(rd, "auto_result.rds")) }
  try(writeLines(c(sprintf("AUTOMATIC RUN OF MY LIST OF MODELS %s - finished %s", basename(rd), format(Sys.time(), "%Y-%m-%d %H:%M")), "", "ALL the results of this run are in this folder:", paste0("  ", normalizePath(rd, winslash = "\\")), "",
    "REPORT (Word + HTML):", if (!is.null(rep)) paste0("  ", normalizePath(c(rep$docx, rep$html), winslash = "\\")) else "  (not made: see the log in tab 3)", "", "FINAL MODEL:", paste0("  ", normalizePath(fdir, winslash = "\\"), "   (", best$lab, ")"), "",
    "  STARTING_VALUES\\model<n>_<response>_shapes.csv   the shapes tried for each response, ranked (search in plain R)", "  STARTING_VALUES\\model<n>_<response>.png          observed vs predicted at the starting values",
    "  initial_estimates.csv                            the starting values of every model fitted", "  auto_structural_models.csv                       the models compared (likelihood ratio test or AIC)",
    "  auto_search_vs_nlme.csv                          the starting values next to the NLME estimates (final model)", "  fitmodel_auto_*                                  every fit;  VPC_*: the VPC of every response", "",
    if (identical(A$what, "chain")) c(A$note, "", "  PK\\                                              stage 1: every PK model, the covariates of the PK (PK\\scm), its GOF and VPC", "  scm\\                                             the covariates tested on the responses", paste("Covariates kept on the responses:", if (length(kept)) paste(kept, collapse = ", ") else "none"))
    else "No covariate search was made: open the final model in the builder and use the covariate search on it."), file.path(rd, "READ_ME_RESULTS.txt")), silent = TRUE)
  status(if (!is.null(rep)) paste("DONE - report:", rep$docx) else "DONE (no report: see the log)"); hr("AUTOMATIC ROUTE, MY LIST - DONE"); cat("FINAL folder:", fdir, "\n"); invisible(RES) }

# ---- EVERYTHING IN ONE RUN (A$what = "chain"): the best PK model and its covariates first, then all the responses on it
#   stage 1. the automatic PK route (mg_auto_run) on the concentrations alone: structure, ETA against covariates, covariate search
#   stage 2. the PK model found put under the responses of every model of the list (mg_graft), then the route of the list: search of the
#            starting values with this PK fixed, the complete model in NLME, comparison
#   stage 3. ETA against covariates and covariate search on the parameters of the responses (A$resp_cov), the covariates of the PK stay
#   stage 4. VPC of every response, one report with the models of both stages
# THE PK MODEL P UNDER THE RESPONSES OF m: the PK part of m (what its concentrations pk and its doses need) is replaced by P.
# Returns the model, or a text that says why it is not possible (a name of the PK missing in P, or the same name used twice)
mg_graft <- function(P, m, pk) { K <- mg_scout_core(m, pk); pnm <- mg_params(m)$name; pnk <- mg_params(K)$name; pnp <- mg_params(P)$name; rp <- setdiff(pnm, pnk)
  tb <- function(x, k) { d <- x[[k]]; if (is.data.frame(d)) d else mg_empty()[[k]] }
  for (k in c("act", "avar", "proc", "secs", "tabs")) if (nrow(tb(m, k))) return("the model has action code, a procedure block, secondary parameters or output tables, which name its own PK")
  rc <- setdiff(m$cmts$name, K$cmts$name); rd <- setdiff(m$defs$name, K$defs$name); ro <- setdiff(m$obs$name, pk)
  voc <- function(x) unique(c(x$cmts$name, x$cmts$conc, x$cmts$vol, x$defs$name, x$obs$name, mg_params(x)$name)); vP <- voc(P); vP <- vP[nzchar(vP)]
  new <- c(rc, m$cmts$conc[m$cmts$name %in% rc], rd, ro, rp); twice <- intersect(new[nzchar(new)], vP)
  if (length(twice)) return(sprintf("the PK model found and the responses both use the name %s", paste(twice, collapse = ", ")))
  fl <- m$flows[m$flows$from %in% rc | m$flows$to %in% rc, , drop = FALSE]
  ex <- c(fl$expr, fl$factor, fl$from, fl$to, m$defs$expr[m$defs$name %in% rd], m$obs$pred[m$obs$name %in% ro], as.character(m$cmts$init[m$cmts$name %in% rc]), tb(m, "cat")$logits, tb(m, "cnt")$texpr, tb(m, "cnt")$hazard, tb(m, "tte")$texpr, tb(m, "tte")$hazard)
  lost <- setdiff(intersect(mg_ids(ex[!is.na(ex)]), voc(K)), vP); if (length(lost)) return(sprintf("the responses depend on %s, which the PK model found does not have", paste(lost, collapse = ", ")))
  if (nrow(tb(P, "obs")) != length(pk) || !setequal(P$obs$name, pk)) return("the concentrations are not the same")
  add <- function(k, rows) if (nrow(rows)) { z <- tb(P, k); if (!nrow(z)) z <- rows else { for (cl in setdiff(names(z), names(rows))) rows[[cl]] <- mg_empty()[[k]][[cl]][NA_integer_][1]; z <- rbind(z, rows[names(z)]) }; rownames(z) <- NULL; P[[k]] <<- z }
  add("cmts", m$cmts[m$cmts$name %in% rc, , drop = FALSE]); add("flows", fl); add("defs", m$defs[m$defs$name %in% rd, , drop = FALSE]); add("obs", m$obs[m$obs$name %in% ro, , drop = FALSE])
  add("pars", tb(m, "pars")[tb(m, "pars")$name %in% rp, , drop = FALSE]); for (k in c("cat", "cnt", "tte", "mkv", "irt")) P[[k]] <- tb(m, k)
  add("oopt", tb(m, "oopt")[tb(m, "oopt")$obs %in% ro, , drop = FALSE]); add("covs", tb(m, "covs")[!tb(m, "covs")$name %in% tb(P, "covs")$name, , drop = FALSE])
  cr <- tb(m, "covrel"); add("covrel", cr[cr$par %in% rp, , drop = FALSE]); ob <- tb(m, "oblk"); ob <- ob[ob$par %in% rp & ob$block > 0, , drop = FALSE]
  if (nrow(ob)) { ob$block <- ob$block + max(0L, tb(P, "oblk")$block); add("oblk", ob); oc <- tb(m, "ocov"); add("ocov", oc[oc$a %in% rp & oc$b %in% rp, , drop = FALSE]) }
  P$opts <- tb(m, "opts"); P <- mg_set_opt(P, "closed", ""); e <- mg_check(P)$errors; if (length(e)) return(e[1]); P }

# The complete model needs Laplacian (count, score, event, Markov), its PK alone does not: the numerical second derivatives of Laplacian made the
# -2LL of two equal PK models differ by 41 (example 80), so a second compartment was kept and the weight on V lost. A BQL response keeps Laplacian.
mg_pk_estargs <- function(ea, m) if (any(m$obs$err %in% c("cat", "count", "tte", "markov")) || mg_has_bql(m)) ea else sub("method=Laplacian", "method=FOCE-ELS", ea %||% "", fixed = TRUE)
mg_auto_chain_run <- function(A) { rd <- A$rd; status <- function(...) { x <- paste0(...); writeLines(c(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), x), file.path(rd, "auto_status.txt")); hr(paste("EVERYTHING IN ONE RUN -", x)) }
  # ---- stage 1: the PK, in its own folder (its dataset with it)
  B <- A$pk; pd <- file.path(rd, "PK"); dir.create(pd, showWarnings = FALSE); file.copy(A$data_file, pd, overwrite = TRUE); sdat <- utils::read.csv(A$data_file, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA", "."))
  status("stage 1, PK: starting values (NCA and curve stripping)"); pk <- B$m$obs$name[1]; qn <- tryCatch(mg_strip_of(B$m, sdat, B$map, pk, A$strata %||% character(0)), error = function(e) { cat("NCA not possible:", conditionMessage(e), "\n"); NULL })
  if (!is.null(qn)) { th <- qn$tv[intersect(names(qn$tv), c("tvCl", "tvV", "tvKa", "tvTlag"))]; th <- th[is.finite(th) & th > 0]; f <- qn$tv["F"]; if (length(f) && is.finite(f) && f > 0 && f < 1) th["tvlogitF"] <- log(f / (1 - f)); B$est0 <- list(th = th) } else B$est0 <- mg_est_of(B$m)
  for (k in c("idcol", "tcol", "estargs", "host", "docs", "drug", "study", "author", "pkr_file", "strata", "covs", "covdecl", "a_str", "a_eta", "afwd", "abwd")) B[[k]] <- A[[k]]
  if (!identical(ea <- mg_pk_estargs(B$estargs, B$m), B$estargs)) { B$estargs <- ea; cat("Estimation method of stage 1: FOCE-ELS (concentrations only). Laplacian comes back in stage 2 with the other responses.\n") }
  B$rd <- normalizePath(pd, winslash = "/"); B$data_file <- normalizePath(file.path(pd, basename(A$data_file)), winslash = "/"); B$ask_final <- FALSE; B$title <- ""; B$what <- "pk"; B$top <- rd; B$no_report <- TRUE
  sf <- file.path(pd, "auto_spec.rds"); saveRDS(B, sf); P <- tryCatch(mg_auto_run(sf), error = function(e) { cat("STAGE 1 STOPPED:", conditionMessage(e), "\n"); NULL })
  C <- A$cands; A$nest <- A$nest_own; A$pre <- NULL
  if (is.null(P$model)) { hr("STAGE 1 GAVE NO PK MODEL"); cat("The models of the list keep their own PK.\n"); note <- "Stage 1 gave no PK model: every model of the list was fitted with its own PK, without covariates." }
  else { note <- sprintf("PK model found in stage 1: %s%s.", P$base_label, if (length(P$kept)) paste0(", covariates: ", paste(P$rels, collapse = ", ")) else ", no covariate"); hr(paste("STAGE 2: THE RESPONSES -", note))
    v <- mg_params(P$model); v <- as.list(stats::setNames(as.numeric(v$value), v$name)); keep <- list(); idx <- integer(0); grafted <- logical(0)
    for (i in seq_along(C)) { e <- C[[i]]; g <- tryCatch(mg_graft(P$model, e$m, pk), error = function(err) conditionMessage(err))
      if (is.character(g)) { cat(sprintf("%s\n   keeps its own PK: %s.\n", e$label, g)); note <- paste0(note, " ", e$label, ": own PK kept (", g, ")."); keep[[length(keep) + 1L]] <- e; idx <- c(idx, i); grafted <- c(grafted, FALSE); next }
      key <- paste(mg_pml(g), collapse = "\n"); if (any(vapply(keep, function(z) identical(z$key, key), TRUE))) { cat(e$label, "\n   the same responses as a model above: with the PK found it is the same model, tested once.\n"); next }
      ro <- setdiff(e$m$obs$name, pk); mp <- unlist(e$map); xc <- names(mg_cov_model(g)$decl); mo <- mp[!names(mp) %in% c(e$m$doses$cmt, pk)]; pm <- P$map; mo <- mo[!names(mo) %in% names(pm)]; mm <- c(pm, mo); xc <- setdiff(xc, names(mm)); mm[xc] <- xc
      e$pdm <- Filter(is.list, lapply(e$pdm, function(z) { q <- tryCatch(mg_graft(P$model, z, pk), error = function(err) ""); if (is.character(q)) NULL else q }))
      e$m <- g; e$map <- as.list(mm); e$key <- key; e$pk <- "PK found"; e$spec <- NULL; e$label <- e$resp_label %||% e$label; keep[[length(keep) + 1L]] <- e; idx <- c(idx, i); grafted <- c(grafted, TRUE) }
    C <- keep; n <- length(idx); N <- matrix(FALSE, n, n); for (a in seq_len(n)) for (b in seq_len(n)) if (a != b) N[a, b] <- if (grafted[a] && grafted[b]) isTRUE(A$nest_resp[idx[a], idx[b]]) else if (!grafted[a] && !grafted[b]) isTRUE(A$nest_own[idx[a], idx[b]]) else FALSE
    A$nest <- N; A$pkc <- list(`PK found` = v)
    # the models of stage 1 in the tables and in the report of the whole run
    L <- P$ladder; s1 <- function(x) ifelse(nzchar(x), paste0("PK: ", x), x); L$Model <- s1(L$Model); L[["Compared with"]] <- s1(L[["Compared with"]]); L$Fit <- ifelse(L$Fit == "FAILED", "FAILED", paste0("PK/", L$Fit)); L$Decision <- sub("^FINAL MODEL", "PK MODEL FOUND", L$Decision)
    if (length(P$kept) && !is.null(P$final_row)) { Z <- P$final_row; Z$Model <- s1(Z$Model); Z[["Compared with"]] <- s1(Z[["Compared with"]]); Z$Fit <- paste0("PK/", Z$Fit); Z$Step <- nrow(L) + 1L; L <- rbind(L, Z[names(L)]) }
    A$pre <- list(ladder = L, ref = P$ref, screen = P$screen); A$pre_kept <- P$rels }
  A$cands <- C; A$what <- "chain"; A$stage <- "stage 2, responses: "; A$note <- note; A$pk <- NULL; R <- mg_auto_list_run(A); invisible(R) }
#<<< QC piece G13
#>>> QC piece G15: lines 4207-4504 of model_graph.R

# ---- SEARCH OF THE STARTING VALUES ("scout"): behind the scenes, before any NLME fit, the response models are tried in plain R.
# The AVERAGE PK is fixed; for every other response (PD, score, count, time to event, repeated events, continuous-time Markov) the
# likelihood of the data is computed for the typical subject of each dosing pattern (naive pooled: no random effect), from many
# starting points, for several shapes of the drug effect and of the time effect. The shapes are ranked by AIC and the best values
# become the starting values of the NLME fit. Everything is read from the model itself (its hazard, rates, logits, equations), so
# any driver works: C, an effect compartment (ke0 searched too), a PD response, your own expression.
#   continuous PD   n log(SSE / n)              time to event   the 4 codes of the event column (1, 0, 2, -n), repeated events too
#   count           Poisson, NB, ZIP, ZINB      score           cumulative logits
#   Markov          log P(state at t2 | state at t1), P = the product of the exponentials of the mean rate matrix x step
# Quality of the best values, observed against predicted per dose group x time (r2 of the means for a continuous PD): good /
# doubtful / poor; the parameters the data do not determine (standard error above 100 %, or no curvature) are named.
mg_scout_asg <- function(m) { l <- sub("\\s*#.*$", "", mg_pml(m)); q <- grep("^\\tsequence", l)[1]; if (!is.na(q)) l <- l[-seq(q, grep("^\\t\\}", l)[1])]
  g <- function(p) { r <- regmatches(l, regexec(p, l)); r <- r[lengths(r) == 3L]; stats::setNames(lapply(r, `[`, 3L), vapply(r, `[`, "", 2L)) }
  list(der = g("^\\tderiv\\(([A-Za-z_]\\w*) = (.*)\\)$"), asg = g("^\\t([A-Za-z_]\\w*) = (.*\\S)\\s*$")) }
# everything the expressions ex depend on (compartments, definitions, parameters)
mg_scout_reach <- function(m, S, ex) { seen <- character(0); todo <- mg_ids(ex); ini <- stats::setNames(as.character(m$cmts$init %||% rep("", nrow(m$cmts))), m$cmts$name)
  while (length(todo)) { n <- todo[1]; todo <- todo[-1]; if (n %in% seen) next; seen <- c(seen, n)
    nx <- c(S$asg[[n]], S$der[[n]], if (n %in% names(ini) && !is.na(ini[[n]])) ini[[n]]); if (length(nx)) todo <- c(todo, setdiff(mg_ids(nx), seen)) }
  seen }
# the part of the model that the responses obs and the doses need (obs = the PK responses: the PK model alone)
mg_scout_core <- function(m, obs) { S <- mg_scout_asg(m); m$obs <- m$obs[m$obs$name %in% obs, , drop = FALSE]
  r <- mg_scout_reach(m, S, c(m$obs$pred, unlist(lapply(m$doses, as.character)), m$doses$cmt)); k <- m$cmts$name %in% r
  # a transit chain or a depot is reached by the compartment it feeds
  repeat { up <- m$flows$from[m$flows$to %in% m$cmts$name[k] & nzchar(m$flows$from)]; k2 <- k | m$cmts$name %in% up; if (identical(k, k2)) break; k <- k2 }
  gone <- m$cmts$name[!k]; m$cmts <- m$cmts[k, , drop = FALSE]; m$flows <- m$flows[!m$flows$from %in% gone & !m$flows$to %in% gone, , drop = FALSE]
  r <- unique(c(r, mg_scout_reach(m, S, m$cmts$name))); m$defs <- m$defs[m$defs$name %in% r, , drop = FALSE]; m }
# the subjects grouped by dosing pattern (at most maxp groups: beyond, subjects with close total doses share the pattern of one of
# them), the common time grid, and the curves of everything the known part of the model gives (concentrations, amounts, PD)
mg_scout_ctx <- function(m, d, mp, known = character(0), par = list(), maxp = 40L, nt = 500L) {
  num <- function(v) suppressWarnings(as.numeric(as.character(v))); mp <- unlist(mp); id <- as.character(d[[mp[["id"]]]]); tt <- num(d[[mp[["time"]]]]); ids <- unique(id)
  dc <- unique(unname(mp[intersect(m$doses$cmt, names(mp))])); ad <- if ("ADDL" %in% names(mp)) num(d[[mp[["ADDL"]]]]) else rep(0, nrow(d)); ii <- if ("II" %in% names(mp)) num(d[[mp[["II"]]]]) else rep(0, nrow(d))
  ad[!is.finite(ad)] <- 0; ii[!is.finite(ii)] <- 0
  am <- vapply(dc, function(k) { a <- num(d[[k]]); a[!is.finite(a) | a < 0] <- 0; a }, numeric(nrow(d))); if (is.null(dim(am))) am <- matrix(am, nrow = nrow(d)); tot <- rowSums(am)
  cv <- intersect(m$covs$name, names(mp)); cvv <- lapply(stats::setNames(cv, cv), function(k) { x <- num(d[[mp[[k]]]]); vapply(split(x, factor(id, ids)), function(z) c(z[is.finite(z)], NA)[1], 0) })
  key <- vapply(split(seq_along(id), factor(id, ids)), function(w) { w <- w[tot[w] > 0]; paste(c(paste(signif(tt[w], 6), apply(signif(am[w, , drop = FALSE], 6), 1, paste, collapse = ","), ad[w], ii[w])), collapse = ";") }, "")
  if (length(cvv)) key <- paste(key, do.call(paste, lapply(cvv, signif, 6)))
  sd_ <- vapply(split(tot * (1 + ad), factor(id, ids)), sum, 0); note <- ""
  if (length(unique(key)) > maxp) { note <- sprintf("%d different dosing patterns: subjects with close total doses share one of %d patterns.", length(unique(key)), maxp)
    g <- cut(rank(sd_, ties.method = "first"), maxp, labels = FALSE); key <- paste("group", g) }
  pat <- match(key, unique(key)); rep_id <- ids[match(unique(key), key)]; np <- length(rep_id)
  t0 <- min(0, tt, na.rm = TRUE); t1 <- max(tt, na.rm = TRUE); dose_t <- as.numeric(unlist(lapply(which(tot > 0), function(i) tt[i] + ii[i] * seq(0, ad[i])))); dose_t <- unique(round(dose_t[dose_t <= t1], 9))
  if (length(dose_t) > 1500L) dose_t <- dose_t[round(seq(1, length(dose_t), length.out = 1500L))]
  gap <- if (length(dose_t) > 1L) stats::median(diff(sort(dose_t))) else Inf; n <- as.integer(min(2500, max(nt, if (is.finite(gap) && gap > 0) 10 * (t1 - t0) / gap else 0)))
  # more points after the doses: the absorption phase of the first interval
  sp <- min(gap, t1 - t0); near <- if (length(dose_t) && length(dose_t) <= 40L) as.vector(outer(dose_t, sp * c(0.005, 0.01, 0.02, 0.03, 0.05, 0.08, 0.12, 0.17), `+`)) else numeric(0)
  tg <- sort(unique(round(c(seq(t0, t1, length.out = n), dose_t, dose_t - 1e-6 * (t1 - t0), near[near <= t1]), 9))); tg <- tg[tg >= t0]
  out <- list(d = d, mp = mp, id = id, ids = ids, tt = tt, pat = stats::setNames(pat, ids), np = np, tg = tg, dose = sd_, note = note, X = list(t = matrix(tg, length(tg), np)), S3 = mg_s3("fm_pml_to_r"), known = known, par = par)
  for (k in cv) out$X[[k]] <- matrix(rep(cvv[[k]][match(rep_id, ids)], each = length(tg)), length(tg), np)
  # the curves of the known part
  S <- mg_scout_asg(m); dyn <- c(m$cmts$name, setdiff(names(S$asg), m$cmts$name)); pn <- mg_params(m)$name
  fix <- dyn[vapply(dyn, function(n) { r <- mg_scout_reach(m, S, n); any(m$cmts$name %in% r) && all(intersect(r, pn) %in% known) }, TRUE)]; hz <- grep("^(hazard|cumhaz|P[0-9]+_|Zp)", fix); if (length(hz)) fix <- fix[-hz]
  mk <- mg_mkv_states(m); fix <- setdiff(fix, mk)
  if (length(fix) && nrow(m$doses)) { mT <- mg_scout_core(m, character(0)); add <- setdiff(intersect(m$cmts$name, fix), mT$cmts$name)
    if (length(add)) { mT$cmts <- m$cmts[m$cmts$name %in% c(mT$cmts$name, add), , drop = FALSE]; mT$flows <- m$flows[(m$flows$from %in% mT$cmts$name | !nzchar(m$flows$from)) & (m$flows$to %in% c(mT$cmts$name, "elim")), , drop = FALSE] }
    mT$defs <- m$defs[m$defs$name %in% mg_scout_reach(m, S, c(fix, mT$cmts$name)) | m$defs$name %in% mT$defs$name, , drop = FALSE]
    fix <- fix[fix %in% c(mT$cmts$name, mT$cmts$conc, mT$defs$name)]
    ob <- paste0("trk", seq_along(fix)); mT$obs <- mg_df(name = ob, pred = fix, err = rep("add", length(fix)), sd = rep(0.1, length(fix)), psd = rep(0.3, length(fix)))
    for (n in names(par)) if (n %in% mg_params(mT)$name) mT <- mg_set_par(mT, n, value = par[[n]])
    mm <- c(mp[names(mp) %in% c("id", "time", mT$doses$cmt, m$covs$name, "ADDL", "II", if (any(mT$doses$inf %in% c(TRUE, "TRUE"))) "Dur")], stats::setNames(rep("TRK__", length(ob)), ob))
    d2 <- d; d2$TRK__ <- 0                                            # a column of its own: the rows made from ADDL blank the response columns
    f <- mg_s3("fm_fast_sim")(mg_pml(mT), paste0(names(mm), "=", mm), d2, max_groups = 1L)
    Y <- lapply(rep_id, function(s) f$typ(list(), s, tg))
    for (j in seq_along(fix)) out$X[[fix[j]]] <- vapply(Y, function(y) y[, ob[j]], numeric(length(tg))) }
  out }
# one response of the model made ready: its expressions with the definitions written out, its free parameters, its own differential
# equations (an effect compartment, an indirect response ... whose parameters are searched), its records on the time grid
mg_scout_prep <- function(m, o, ctx) {
  S <- mg_scout_asg(m); i <- match(o, m$obs$name); er <- m$obs$err[i]; drv <- m$obs$pred[i]; pv <- mg_params(m); R <- list(o = o, err = er)
  if (er == "tte") { ex <- mg_tte_hazard(m, o, drv); xp <- character(0) }
  else if (er == "count") { N <- mg_cnt_names(m, o); ex <- mg_cnt_hazard(m, o, drv); R$dist <- N$dist; R$reset <- N$reset; xp <- c(beta = if (N$dist %in% c("nb", "zinb")) N$beta, z = if (N$dist %in% c("zip", "zinb")) N$logitZ); R$xp <- xp }
  else if (er == "cat") { N <- mg_cat_names(m, o); ex <- mg_cat_logits(m, o, drv); xp <- character(0); R$N <- N }
  else if (er == "markov") { X <- mg_mkv_of(m, o); w <- which(m$flows$from %in% X$states & m$flows$to %in% X$states); fp <- mg_flow_pars(m)
    ex <- vapply(w, function(k) if (m$flows$type[k] == "expr") gsub(sprintf("\\b%s\\b", m$flows$from[k]), "1", m$flows$expr[k], perl = TRUE) else fp[[k]][1], ""); xp <- character(0)
    R$K <- length(X$states); R$from <- match(m$flows$from[w], X$states); R$to <- match(m$flows$to[w], X$states); R$codes <- as.numeric(X$codes); R$states <- X$states }
  else { ex <- drv; xp <- character(0) }
  have <- names(ctx$X); out <- function(e) { for (z in 1:20) { n <- setdiff(intersect(mg_ids(e), names(S$asg)), have); if (!length(n)) break
    for (k in n) e <- gsub(sprintf("\\b%s\\b", k), sprintf("(%s)", S$asg[[k]]), e, perl = TRUE) }; e }
  ex <- vapply(ex, out, "", USE.NAMES = FALSE); st <- character(0); der <- character(0)                     # the response's own states
  repeat { n <- setdiff(intersect(mg_ids(c(ex, der)), names(S$der)), c(have, st)); if (!length(n)) break; for (k in n) { st <- c(st, k); der[k] <- out(S$der[[k]]) } }
  ini <- vapply(st, function(k) { v <- m$cmts$init[match(k, m$cmts$name)]; if (is.na(v) || !nzchar(v)) "0" else out(v) }, "")
  R$free <- unique(c(intersect(mg_ids(c(ex, der, ini)), pv$name), unname(xp))); q <- match(R$free, pv$name)
  R$free <- R$free[!(pv$freeze[q] %in% TRUE)]; q <- match(R$free, pv$name); R$val <- stats::setNames(as.numeric(pv$value[q]), R$free); R$lo <- as.numeric(pv$lower[q]); R$hi <- as.numeric(pv$upper[q]); R$lo[!is.finite(R$lo)] <- -Inf; R$hi[!is.finite(R$hi)] <- Inf
  use <- intersect(mg_ids(c(ex, der)), setdiff(have, "t")); R$drv <- use; lost <- setdiff(mg_ids(c(ex, der, ini)), c(R$free, use, st, pv$name, MG_RESERVED, "ilogit", "logit"))
  if (length(lost)) stop(sprintf("%s depends on %s, which the search cannot compute", o, paste(lost, collapse = ", ")), call. = FALSE)
  R$other <- as.list(stats::setNames(as.numeric(pv$value), pv$name)); for (n in names(ctx$par)) R$other[[n]] <- ctx$par[[n]]
  r <- function(e) if (is.null(ctx$S3)) e else ctx$S3(e); P <- function(e) parse(text = r(e), keep.source = FALSE)[[1]]
  R$ex <- lapply(ex, P); R$st <- st; R$tdep <- any(c("t", use, st) %in% mg_ids(c(ex, der)))
  if (length(st)) { R$ini <- lapply(ini, P); R$rhs <- mg_scout_loop(st, use, vapply(der, r, "")) }
  # the records
  y <- suppressWarnings(as.numeric(as.character(ctx$d[[ctx$mp[[o]]]]))); if ("MDV" %in% names(ctx$mp)) y[suppressWarnings(as.numeric(ctx$d[[ctx$mp[["MDV"]]]])) %in% 1] <- NA
  if (er == "cat") { cm <- mg_cat_map(m, o); if (!is.null(cm) && all(y[is.finite(y)] %in% cm$original)) y <- cm$code[match(y, cm$original)] }                             # the levels of the data -> 0, 1, 2 ...
  w <- which(is.finite(y) & is.finite(ctx$tt)); if (length(w) < 5L) stop("fewer than 5 values of ", o, call. = FALSE)
  w <- w[order(match(ctx$id[w], ctx$ids), ctx$tt[w])]; s <- ctx$id[w]; t1 <- ctx$tt[w]; n <- length(w); same <- c(FALSE, s[-1] == s[-n]); first <- tapply(ctx$tt, factor(ctx$id, ctx$ids), min, na.rm = TRUE)
  t0 <- ifelse(same, c(NA, t1[-n]), pmin(0, first[s])); if (er == "count" && isFALSE(R$reset)) t0 <- pmin(0, first[s])
  D <- data.frame(id = s, p = unname(ctx$pat[s]), t0 = unname(t0), t1 = t1, y = y[w], dose = unname(ctx$dose[s]))
  if (er == "markov") { D$y0 <- ifelse(same, c(NA, D$y[-n]), NA); D <- D[same & D$t1 > D$t0, , drop = FALSE]; if (nrow(D) < 5L) stop("fewer than 5 transitions of ", o, call. = FALSE)
    D$fr <- match(D$y0, R$codes); D$to <- match(D$y, R$codes); D <- D[!is.na(D$fr) & !is.na(D$to), , drop = FALSE] }
  if (er %in% c("tte", "count")) D <- D[!(D$t1 <= D$t0 & D$y == 0), , drop = FALSE]
  if (er == "count") D <- D[D$y >= 0 & D$t1 > D$t0, , drop = FALSE]
  nt <- length(ctx$tg); at <- function(t) { a <- findInterval(t, ctx$tg, all.inside = TRUE); list(a = a, w = pmin(pmax((t - ctx$tg[a]) / (ctx$tg[a + 1L] - ctx$tg[a]), 0), 1)) }
  off <- (D$p - 1L) * nt; a <- at(D$t1); R$i1 <- a$a + off; R$w1 <- a$w; a <- at(D$t0); R$i0 <- a$a + off; R$w0 <- a$w; R$D <- D; R$nt <- nt; R$dt <- diff(ctx$tg)
  # groups of the comparison observed / predicted: dose x time (the total dose of the subject in at most 4 groups, 5 time bins)
  ud <- unique(D$dose); dg <- if (length(ud) <= 4L) match(D$dose, sort(ud)) else findInterval(D$dose, unique(stats::quantile(tapply(D$dose, D$id, `[`, 1), c(0, 0.25, 0.5, 0.75))), all.inside = FALSE)
  ut <- sort(unique(D$t1)); tb <- if (length(ut) <= 6L) match(D$t1, ut) else findInterval(D$t1, unique(stats::quantile(D$t1, seq(0, 1, 0.2))), rightmost.closed = TRUE, all.inside = TRUE)
  R$cell <- paste(dg, tb)
  if (er == "markov") { u <- paste(R$i0, R$w0, R$i1, R$w1); k <- match(u, unique(u)); f <- which(!duplicated(u)); R$iv <- k; ns <- if (R$tdep) 6L else 1L                # the different intervals, cut into steps
    g <- vapply(0:ns, function(z) D$t0[f] + (D$t1[f] - D$t0[f]) * z / ns, numeric(length(f))); g <- matrix(g, length(f)); a <- at(as.vector(g)); R$ga <- a$a + rep((D$p[f] - 1L) * nt, ns + 1L); R$gw <- a$w; R$gdt <- (D$t1[f] - D$t0[f]) / ns; R$ns <- ns; R$nf <- length(f) }
  R$env <- new.env(parent = baseenv()); assign("ilogit", function(x) 1 / (1 + exp(-x)), envir = R$env); assign("logit", function(p) log(p / (1 - p)), envir = R$env); assign("pow", function(a, b) a^b, envir = R$env)
  for (n in names(R$other)) assign(n, R$other[[n]], envir = R$env); for (n in c("t", use)) assign(n, as.vector(ctx$X[[n]]), envir = R$env); R$np <- ctx$np; R$X <- ctx$X[c("t", use)]
  if (length(st)) environment(R$rhs) <- R$env
  R }
# the response's own differential equations: Runge-Kutta 4 on the common grid, every dosing pattern at once. The loop is written for
# the equations of the response (states st, known curves use) and compiled: much faster than calling a general function
mg_scout_loop <- function(st, use, der) { v <- c("t", use); j <- seq_along(st)
  stage <- function(k, x, y) c(sprintf("%s <- %s", v, sprintf(x, seq_along(v))), sprintf("%s <- %s", st, sprintf(y, j)), sprintf("k%d_%d <- %s", k, j, der))
  yk <- function(k, h) sub("KK", k, paste0("y_%1$d + ", h, " * kKK_%1$d"), fixed = TRUE)
  src <- c("function(X, y0, dt, nt, np) {", sprintf("X_%1$d <- X[[%1$d]]; a_%1$d <- X_%1$d[1L, ]", seq_along(v)), sprintf("y_%1$d <- y0[[%1$d]]; Y_%1$d <- matrix(NA_real_, nt, np); Y_%1$d[1L, ] <- y_%1$d", j),
    "for (i in seq_len(nt - 1L)) { h <- dt[i]", sprintf("b_%1$d <- X_%1$d[i + 1L, ]; m_%1$d <- (a_%1$d + b_%1$d) / 2", seq_along(v)),
    stage(1, "a_%d", "y_%d"), stage(2, "m_%d", yk(1, "h / 2")), stage(3, "m_%d", yk(2, "h / 2")), stage(4, "b_%d", yk(3, "h")),
    sprintf("y_%1$d <- y_%1$d + h / 6 * (k1_%1$d + 2 * k2_%1$d + 2 * k3_%1$d + k4_%1$d); Y_%1$d[i + 1L, ] <- y_%1$d", j), "if (anyNA(y_1) || any(abs(y_1) > 1e100)) return(NULL)", sprintf("a_%1$d <- b_%1$d", seq_along(v)), "}",
    sprintf("list(%s) }", paste0("Y_", j, collapse = ", ")))
  compiler::cmpfun(eval(parse(text = paste(src, collapse = "\n"), keep.source = FALSE)[[1]])) }
mg_scout_ode <- function(R) { Y <- R$rhs(R$X, lapply(R$ini, function(z) rep_len(as.numeric(eval(z, R$env)), R$np)), R$dt, R$nt, R$np); if (is.null(Y)) return(FALSE)
  for (j in seq_along(Y)) assign(R$st[j], as.vector(Y[[j]]), envir = R$env); all(vapply(Y, function(z) all(is.finite(z)), TRUE)) }
# exponential of n small matrices at once (A: n x K x K), scaling and squaring
mg_scout_expm <- function(A) { K <- dim(A)[2]; n <- dim(A)[1]; mul <- function(P, Q) { Z <- array(0, c(n, K, K)); for (i in seq_len(K)) for (j in seq_len(K)) { z <- 0; for (k in seq_len(K)) z <- z + P[, i, k] * Q[, k, j]; Z[, i, j] <- z }; Z }
  s <- max(0, ceiling(log2(max(abs(A), 1e-9) * 2 * K))); A <- A / 2^s; E <- array(rep(diag(K), each = n), c(n, K, K)); T <- E; for (k in 1:8) { T <- mul(T, A) / k; E <- E + T }; for (i in seq_len(s)) E <- mul(E, E); E }
# what the model predicts for the records at the values x: ll = the log-likelihood of each record, and what the comparison needs
mg_scout_pred <- function(R, x) { e <- R$env; for (n in names(x)) assign(n, x[[n]], envir = e); if (length(R$st) && !mg_scout_ode(R)) return(NULL)
  N <- R$nt * R$np; ev <- function(z) rep_len(as.numeric(eval(z, e)), N); lin <- function(v, i, w) v[i] + w * (v[i + 1L] - v[i]); y <- R$D$y
  cum <- function(h) { M <- matrix(h, R$nt); as.vector(rbind(0, apply(R$dt * (M[-1L, , drop = FALSE] + M[-R$nt, , drop = FALSE]) / 2, 2L, cumsum))) }
  if (R$err %in% c("tte", "count")) { h <- ev(R$ex[[1]]); if (anyNA(h) || any(h < 0) || any(!is.finite(h))) return(NULL); H <- cum(h); mu <- pmax(lin(H, R$i1, R$w1) - lin(H, R$i0, R$w0), 1e-300)
    if (R$err == "tte") { ll <- -mu; k <- y == 1; ll[k] <- ll[k] + log(pmax(lin(h, R$i1, R$w1)[k], 1e-300)); k <- y == 2; ll[k] <- log(-expm1(-mu[k])); k <- y < 0; ll[k] <- stats::dpois(-y[k], mu[k], log = TRUE); return(list(ll = ll, mu = mu, v = mu, H = H)) }
    b <- if ("beta" %in% names(R$xp)) exp(x[[R$xp[["beta"]]]]) else 0; z <- if ("z" %in% names(R$xp)) stats::plogis(x[[R$xp[["z"]]]]) else 0
    ll <- if (b > 1e-8) stats::dnbinom(y, size = 1 / b, mu = mu, log = TRUE) else stats::dpois(y, mu, log = TRUE); if (z > 0) ll <- log(z * (y == 0) + (1 - z) * exp(ll))
    return(list(ll = ll, mu = (1 - z) * mu, v = (1 - z) * mu * (1 + (z + b) * mu))) }
  if (R$err == "cat") { P <- vapply(R$ex, function(z) stats::plogis(lin(ev(z), R$i1, R$w1)), numeric(length(y))); P <- matrix(P, length(y)); if (anyNA(P)) return(NULL)
    Q <- cbind(1, P, 0); return(list(ll = log(pmax(Q[cbind(seq_along(y), y + 1L)] - Q[cbind(seq_along(y), y + 2L)], 1e-300)), P = P)) }
  if (R$err == "markov") { K <- R$K; A <- array(0, c(R$nf * R$ns, K, K)); a <- matrix(R$ga, R$nf); w <- matrix(R$gw, R$nf); lo <- as.vector(a[, -(R$ns + 1L)]); hi <- as.vector(a[, -1L]); wl <- as.vector(w[, -(R$ns + 1L)]); wh <- as.vector(w[, -1L])
    for (k in seq_along(R$ex)) { r <- if (R$tdep) { h <- ev(R$ex[[k]]); if (anyNA(h) || any(h < 0) || any(!is.finite(h))) return(NULL); H <- cum(h); lin(H, hi, wh) - lin(H, lo, wl) } else { h <- as.numeric(eval(R$ex[[k]], e)); if (!is.finite(h) || h < 0) return(NULL); h * R$gdt }
      A[, R$from[k], R$to[k]] <- A[, R$from[k], R$to[k]] + r; A[, R$from[k], R$from[k]] <- A[, R$from[k], R$from[k]] - r }
    if (max(abs(A)) > 1e5) return(NULL); E <- mg_scout_expm(A); P <- E[seq_len(R$nf), , , drop = FALSE]
    for (z in seq_len(R$ns)[-1]) { Q <- E[(z - 1L) * R$nf + seq_len(R$nf), , , drop = FALSE]; Z <- P; for (i in seq_len(K)) for (j in seq_len(K)) { v <- 0; for (k in seq_len(K)) v <- v + P[, i, k] * Q[, k, j]; Z[, i, j] <- v }; P <- Z }
    return(list(ll = log(pmax(P[cbind(R$iv, R$D$fr, R$D$to)], 1e-300)), P = P)) }
  p <- lin(ev(R$ex[[1]]), R$i1, R$w1); if (any(!is.finite(p))) return(NULL); list(p = p) }
mg_scout_m2ll <- function(R, x) { r <- tryCatch(mg_scout_pred(R, x), error = function(e) NULL); if (is.null(r)) return(1e10); n <- nrow(R$D)
  v <- if (is.null(r$ll)) n * log(max(mean((r$p - R$D$y)^2), 1e-300)) else -2 * sum(r$ll); if (is.finite(v)) v else 1e10 }
# the points the search starts from: per parameter a few values taken from the data (exposure, follow-up, proportions, first values)
mg_scout_starts <- function(R, m) { n <- R$free; b <- sub("(_.*|pd|PD|Up[0-9]*|Dn[0-9]*|[ST][0-9]([ST][0-9]|Drop[0-9]*))$", "", n); y <- R$D$y; tm <- max(R$D$t1) - min(0, R$D$t0); cont <- !R$err %in% c("tte", "count", "cat", "markov")
  dv <- if (length(R$drv)) as.vector(R$X[[R$drv[1]]]) else 1; dv <- dv[is.finite(dv) & dv > 0]; if (length(dv)) dv <- dv[dv > 0.01 * max(dv)] else dv <- 1; qd <- as.numeric(stats::quantile(dv, c(0.15, 0.5, 0.9))); md <- qd[2]
  f1 <- R$D$y[!duplicated(R$D$id)]; b0 <- stats::median(f1); if (cont) { mn <- tapply(y, paste(R$D$p, findInterval(R$D$t1, unique(stats::quantile(R$D$t1, seq(0, 1, 0.1))))), mean); up <- max(mn) - b0; dn <- b0 - min(mn); span <- max(up, dn, stats::sd(y) / 5) }
  lgt <- function(p) stats::qlogis(min(max(p, 0.002), 0.998)); L <- stats::setNames(vector("list", length(n)), n)
  if (R$err == "cat") { q <- vapply(seq_len(R$N$K), function(k) lgt(mean(y >= k)), 0); L[[R$N$a]] <- q[R$N$K] + c(-1.5, 0, 1.5); for (j in seq_along(R$N$sh)) L[[R$N$sh[j]]] <- max(q[R$N$K - j] - q[R$N$K - j + 1L], 0.05) }
  if (R$err == "markov") { v <- tryCatch(mg_mkv_init(m, R$o, data.frame(id = R$D$id, time = R$D$t1, y = R$D$y))$values, error = function(e) numeric(0)); tot <- tapply(R$D$t1 - R$D$t0, factor(R$D$fr, seq_len(R$K)), sum); tot[is.na(tot)] <- 0
    for (k in seq_along(R$ex)) { p <- grep("^k", intersect(all.vars(R$ex[[k]]), n), value = TRUE)[1]; if (is.na(p)) next; nn <- sum(R$D$fr == R$from[k] & R$D$to == R$to[k]); u <- if (tot[[R$from[k]]] > 0) (nn + 0.3) / tot[[R$from[k]]] else 0.1 / tm; if (p %in% names(v)) u <- c(u, v[[p]]); L[[p]] <- unique(signif(u, 3)) } }
  for (i in seq_along(n)) if (is.null(L[[i]])) { v0 <- R$val[[i]]; k <- b[i]
    L[[i]] <- if (grepl("^(EC50|IC50|ec50|ED50|T50)$", k)) qd else if (k == "h0") 1 else if (k %in% c("Emax")) (if (cont) (if (any(grepl("^R0", b))) c(0.5, 2, 8) else span * c(1, 2)) else c(0.7, 3, 12)) else if (k == "Imax") c(0.3, 0.8) else if (k == "logitImax") c(-0.5, 1.5, 3) else if (k == "b") (if (R$lo[i] >= 0) c(1, 4) else c(-4, -1, 1, 4))
      else if (k == "Slope") (if (cont && !any(grepl("^Circ0", b))) c(-1, 1) * span / md else if (cont) c(0.2, 1) / md else c(-0.3 / max(dv), 0.5 / md, 3 / md)) else if (k == "Beta") c(-1, 0.3, 1) / md else if (k == "gam") (if (R$err == "tte" && R$lo[i] < 0) c(-2, 0.1, 2) / tm else if (R$err == "tte") c(0.6, 1, 1.8) else c(1, 3))
      else if (k == "Gam") (if (any(grepl("^Circ0", b))) c(0.1, 0.25) else c(1, 3)) else if (k == "k") c(-0.5, 0.5, 3) / tm else if (k == "Pmax") c(0.5, 3) else if (k == "kpl") c(2, 10) / tm else if (k == "beta") c(-1.5, 0.3) else if (k == "logitZ") c(-2, 0)
      else if (k %in% c("E0", "R0", "Ebase", "Circ0")) b0 else if (k == "Ess") max(y) * c(1.2, 3) else if (k == "Kg") c(0.5, 2, 6) / tm else if (k == "Kdel") c(1, 4, 15) / tm * (if (identical(attr(R, "kill0"), TRUE)) b0 else 1) else if (k == "MTT") tm * c(0.05, 0.15, 0.4)
      else if (k %in% c("Kout", "ke0", "Kt", "Ktol", "Kp")) c(2, 10, 50) / tm else if (R$lo[i] >= 0) (if (v0 > 0) v0 else 1) * c(0.1, 1, 10) else v0 + c(-1, 0, 1) }
  G <- expand.grid(L, KEEP.OUT.ATTRS = FALSE); if (nrow(G) > 400L) G <- G[unique(round(seq(1, nrow(G), length.out = 397L))), , drop = FALSE]
  G <- rbind(as.data.frame(as.list(R$val), check.names = FALSE)[names(G)], G)
  for (i in seq_along(n)) G[[i]] <- pmin(pmax(G[[i]], if (is.finite(R$lo[i])) R$lo[i] + 1e-6 else -Inf), if (is.finite(R$hi[i])) R$hi[i] - 1e-6 else Inf); G }
# the search of one response: every starting point evaluated, the best ones (different from each other) refined; returns the values,
# -2LL (naive pooled), AIC, the quality and the parameters that stay undetermined
mg_scout_fit <- function(m, o, ctx, ntop = 3L, nmax = 90L) { t00 <- proc.time()[["elapsed"]]; R <- mg_scout_prep(m, o, ctx); attr(R, "kill0") <- FALSE; n <- R$free; if (!length(n)) stop("no parameter of ", o, " to search", call. = FALSE)
  ps <- R$lo >= 0 & !is.finite(R$hi); lg <- R$lo >= 0 & is.finite(R$hi); lt <- grepl("^logit", n)
  to <- function(x) ifelse(ps, log(pmax(x, 1e-12)), ifelse(lg, stats::qlogis(pmin(pmax((x - R$lo) / (R$hi - R$lo), 1e-6), 1 - 1e-6)), x)); un <- function(u) stats::setNames(as.list(ifelse(ps, exp(pmin(u, 50)), ifelse(lg, R$lo + (R$hi - R$lo) * stats::plogis(u), ifelse(lt, pmin(pmax(u, -7), 7), u)))), n)
  suppressWarnings({ G <- mg_scout_starts(R, m)
  if (length(R$st) && nrow(G) > nmax) G <- G[unique(round(seq(1, nrow(G), length.out = nmax))), , drop = FALSE]
  h0 <- if (R$err %in% c("tte", "count")) intersect(c("h0", grep("^h0_", n, value = TRUE)), n)[1] else NA; nev <- if (R$err == "tte") sum(ifelse(R$D$y < 0, -R$D$y, R$D$y > 0)) else sum(R$D$y)
  # the baseline hazard of a starting point: the value that gives the observed number of events
  if (!is.na(h0)) for (i in seq_len(nrow(G))) { x <- as.list(G[i, , drop = FALSE]); x[[h0]] <- 1; r <- tryCatch(mg_scout_pred(R, x), error = function(e) NULL); if (!is.null(r)) { s <- sum(r$mu); if (is.finite(s) && s > 0) G[i, h0] <- max(nev, 0.5) / s } }
  v <- vapply(seq_len(nrow(G)), function(i) mg_scout_m2ll(R, as.list(G[i, , drop = FALSE])), 0); if (min(v) >= 1e10) stop("the model cannot be computed at any starting point", call. = FALSE)
  obj <- function(u) mg_scout_m2ll(R, un(u)); U <- t(vapply(order(v), function(i) to(unlist(G[i, ])), numeric(length(n)))); if (length(n) == 1L) U <- matrix(U, ncol = 1L); vs <- sort(v); keep <- 1L
  for (i in seq_along(vs)) { if (length(keep) >= ntop || vs[i] >= 1e10) break; if (min(apply(U[keep, , drop = FALSE], 1, function(z) max(abs(z - U[i, ])))) > 0.4) keep <- c(keep, i) }
  scl <- pmax(abs(U[1L, ]), 0.5); opt <- function(u, it) tryCatch(stats::optim(u, obj, method = "BFGS", control = list(maxit = it, reltol = 1e-7, parscale = ifelse(ps | lg | lt, 1, scl))), error = function(e) list(par = u, value = obj(u), convergence = 1L))
  T <- lapply(keep, function(i) opt(U[i, ], 40L)); vv <- vapply(T, `[[`, 0, "value"); B <- T[[which.min(vv)]]; z <- stats::optim(B$par, obj, method = "Nelder-Mead", control = list(maxit = if (length(R$st)) 120L else 400L)); if (z$value < B$value) B <- z; z <- opt(B$par, 60L); if (z$value < B$value) B <- z
  H <- tryCatch(stats::optimHess(B$par, obj, control = list(parscale = ifelse(ps | lg | lt, 1, scl))) / 2, error = function(e) NULL); se <- rep(NA_real_, length(n)); C <- if (!is.null(H)) tryCatch(solve(H), error = function(e) NULL); if (!is.null(C)) se <- sqrt(pmax(diag(C), 0)); se[!is.null(C) & !is.na(se) & se == 0] <- NA
  bad <- n[!is.finite(se) | se > ifelse(ps | lg | lt, 1, pmax(abs(B$par), 1e-8) * 3 + ifelse(R$err == "cat", 1, 0))] })
  x <- un(B$par); r <- mg_scout_pred(R, x); D <- R$D; k <- length(n) + (if (is.null(r$ll)) 1L else 0L)
  # observed against predicted, per dose group x time
  if (is.null(r$ll)) { a <- tapply(D$y, R$cell, mean); w <- tapply(D$y, R$cell, length); q <- tapply(r$p, R$cell, mean); f <- sum(w * (a - q)^2) / max(sum(w * (a - sum(w * a) / sum(w))^2), 1e-300); r2 <- 1 - f; ql <- if (r2 >= 0.8) "good" else if (r2 >= 0.4) "doubtful" else "poor"
    CL <- data.frame(cell = names(a), what = "mean", n = as.vector(w), observed = as.vector(a), predicted = as.vector(q)); crit <- sprintf("r2 of the means %.2f", r2) }
  else { if (R$err %in% c("tte", "count")) { ob <- if (R$err == "tte") ifelse(D$y < 0, -D$y, D$y > 0) else D$y; if (R$err == "tte" && all(D$y %in% 0:1)) CL <- mg_scout_bins(R, r$H) else CL <- data.frame(cell = names(tapply(ob, R$cell, sum)), what = "events", n = as.vector(tapply(ob, R$cell, length)), observed = as.vector(tapply(ob, R$cell, sum)), predicted = as.vector(tapply(r$mu, R$cell, sum)), v = as.vector(tapply(r$v, R$cell, sum))); den <- sum(CL$observed) }
    else if (R$err == "cat") { CL <- do.call(rbind, lapply(seq_len(ncol(r$P)), function(j) data.frame(cell = sort(unique(R$cell)), what = paste0(">= level ", j), n = as.vector(table(R$cell)), observed = as.vector(tapply(D$y >= j, R$cell, sum)), predicted = as.vector(tapply(r$P[, j], R$cell, sum)), v = as.vector(tapply(r$P[, j] * (1 - r$P[, j]), R$cell, sum))))); den <- sum(CL$n) / 2 }
    else { ce <- paste(R$cell, D$fr); CL <- do.call(rbind, lapply(seq_len(R$K), function(j) { p <- r$P[cbind(R$iv, D$fr, j)]; data.frame(cell = sort(unique(ce)), what = paste("to", R$states[j]), n = as.vector(tapply(p, ce, length)), observed = as.vector(tapply(D$to == j, ce, sum)), predicted = as.vector(tapply(p, ce, sum)), v = as.vector(tapply(p * (1 - p), ce, sum))) })); den <- sum(CL$n) / R$K }
    u <- CL$predicted >= 3 & CL$v > 1e-9; if (sum(u) < 2L) u <- CL$v > 1e-9; phi <- sum((CL$observed - CL$predicted)[u]^2 / CL$v[u]) / max(1, sum(u) - length(n)); rel <- sum(abs(CL$observed - CL$predicted)) / max(den, 1)
    ql <- if (phi <= 2 || rel <= 0.08) "good" else if (phi <= 5 || rel <= 0.2) "doubtful" else "poor"; crit <- sprintf("observed / predicted: chi-square per cell %.1f, mean difference %.0f %%", phi, 100 * rel); CL$v <- NULL }
  if (ql == "good" && length(bad) >= 2L && length(bad) >= length(n) / 2) ql <- "doubtful"
  list(o = o, par = vapply(x, function(z) signif(as.numeric(z), 4), 0), m2ll = B$value, npar = k, aic = B$value + 2 * k, n = nrow(D), quality = ql, crit = crit, undetermined = bad, agree = sum(vv < min(vv) + 2), tried = nrow(G), top = length(keep), cells = CL, sec = proc.time()[["elapsed"]] - t00) }
# exact event times: the bin of a record cannot be the time of its event (the early bins would hold events only). The observed events and
# the hazard accumulated by the subjects still followed are counted per dose group and time bin (bins with about the same number of events)
mg_scout_bins <- function(R, H) { D <- R$D; et <- D$t1[D$y == 1]; nb <- max(1L, min(5L, length(et) %/% 15L)); e <- unique(c(min(D$t0), if (nb > 1L) stats::quantile(et, seq_len(nb - 1L) / nb, names = FALSE), max(D$t1))); g <- sub(" .*", "", R$cell)
  tg <- as.vector(R$X$t[, 1]); cH <- function(t) { a <- findInterval(t, tg, all.inside = TRUE); w <- pmin(pmax((t - tg[a]) / (tg[a + 1L] - tg[a]), 0), 1); i <- a + (D$p - 1L) * R$nt; H[i] + w * (H[i + 1L] - H[i]) }
  do.call(rbind, lapply(seq_len(length(e) - 1L), function(b) { ex <- cH(pmax(pmin(D$t1, e[b + 1L]), D$t0)) - cH(pmin(pmax(D$t0, e[b]), D$t1)); ex <- pmax(ex, 0); ob <- D$y == 1 & D$t1 <= e[b + 1L] & (D$t1 > e[b] | b == 1L); u <- sort(unique(g))
    data.frame(cell = paste(u, b), what = "events", n = as.vector(tapply(D$t1 > e[b], factor(g, u), sum)), observed = as.vector(tapply(ob, factor(g, u), sum)), predicted = as.vector(tapply(ex, factor(g, u), sum)), v = as.vector(tapply(ex, factor(g, u), sum))) })) }
# the values of the search written into the model
mg_scout_set <- function(m, r) { for (n in names(r$par)) m <- mg_set_par(m, n, value = r$par[[n]]); m }
# ---- the other shapes of a response of a drawn model. The random effect of the baseline, the levels and the form of the likelihood
# stay; a response with your own hazard or logits keeps them (nothing else is tried). Returns a named list of models, the present first
mg_scout_label <- function(m, o) { er <- m$obs$err[match(o, m$obs$name)]; nn <- function(x) if (x == "none") "no drug effect" else x
  dl <- c(emax = "Emax", imax = "Imax (inhibition)", lin = "linear", linear = "linear", expo = "exp(Beta x)", emax0 = "Emax without baseline", none = "no drug effect", emax_inc = "Emax up", emax_dec = "Emax down", hill_inc = "sigmoid Emax up", hill_dec = "sigmoid Emax down", latent = "latent response", expr = "own expression", loglin = "log-linear", inv = "full inhibition", emaxh = "sigmoid Emax", imaxh = "sigmoid Imax", own = "own")
  tl <- c(none = "constant", weib = "Weibull", gomp = "Gompertz", exp = "exp(-k t)", plac = "placebo plateau", expr = "own time factor"); g <- function(v, k) if (k %in% names(v)) v[[k]] else k
  if (er == "tte") { N <- mg_tte_names(m, o); k <- match(o, mg_tte(m)$obs); if (nzchar(trimws(mg_tte(m)$hazard[k]))) "own hazard" else sprintf("%s hazard, %s", g(tl, N$time), g(dl, N$drug)) }
  else if (er == "count") { N <- mg_cnt_names(m, o); k <- match(o, mg_cnt(m)$obs); if (nzchar(trimws(mg_cnt(m)$hazard[k]))) paste("own hazard,", N$dist) else sprintf("%s rate, %s, %s", g(tl, N$time), g(dl, N$drug), c(pois = "Poisson", nb = "negative binomial", zip = "zero-inflated Poisson", zinb = "zero-inflated NB")[[N$dist]]) }
  else if (er == "cat") { C <- mg_cat(m); k <- match(o, C$obs); if (nzchar(C$logits[k])) "own logits" else g(dl, C$eff[k]) }
  else if (er == "markov") { X <- mg_mkv_of(m, o); w <- which(m$flows$from %in% X$states & m$flows$to %in% setdiff(X$states, X$absorbing)); up <- match(m$flows$to[w], X$states) > match(m$flows$from[w], X$states)
    f <- vapply(w, function(k) if (m$flows$type[k] != "expr") "none" else { e <- m$flows$expr[k]; if (grepl("\\bEmax", e)) "emax" else if (grepl("\\bImax", e)) "imax" else if (grepl("\\bSlope", e)) "lin" else if (grepl("\\bBeta", e)) "expo" else "own" }, "")
    u <- function(z) if (length(z <- unique(z)) == 1L) g(dl, z) else if (length(z)) "mixed" else "-"; sprintf("up: %s; down: %s", u(f[up]), u(f[!up])) }
  else "present model" }
# the drug effect on all the transitions of one direction (up = to a state of a higher code, down = to a lower one) of Markov
# response o; share = one set of drug parameters per direction (EmaxUp, EC50Up / EmaxDn ...), else one per transition
mg_mkv_dir <- function(m, o, up = "none", down = "none", drv = "C", share = TRUE, tag = "") { X <- mg_mkv_of(m, o); st <- setdiff(X$states, X$absorbing)
  for (w in which(m$flows$from %in% st & m$flows$to %in% st)) { a <- m$flows$from[w]; b <- m$flows$to[w]; hi <- match(b, X$states) > match(a, X$states); form <- if (hi) up else down
    m <- mg_mkv_drug(m, a, b, drv, "none"); if (form == "none") next
    if (!share) { m <- mg_mkv_drug(m, a, b, drv, form); next }
    FA <- mg_expo_factor(form, drv, function(n) paste0(n, if (hi) "Up" else "Dn", tag)); k <- mg_mkv_base(a, b); m$flows$type[w] <- "expr"; m$flows$par[w] <- ""; m$flows$expr[w] <- sprintf("%s * %s * %s", k, FA$fac, a)
    m <- mg_expo_start(m, FA$pars); if (!k %in% m$pars$name) m <- mg_set_par(m, k, value = 0.1, lower = 0, eta = FALSE) }
  m }
mg_scout_shapes <- function(m, o, drv = NULL, dist = FALSE, up = NULL) { i <- match(o, m$obs$name); er <- m$obs$err[i]; first <- mg_scout_label(m, o); out <- stats::setNames(list(m), first); FN <- stats::setNames(list(function(m) m), first); UP <- character(0)
  done <- function() { attr(out, "fn") <- FN; attr(out, "up") <- UP; out }; if (startsWith(first, "own")) return(done())
  if (is.null(drv)) { drv <- m$obs$pred[i]; if (er == "markov") { X <- mg_mkv_of(m, o); e <- m$flows$expr[m$flows$from %in% X$states & m$flows$to %in% X$states]; drv <- intersect(mg_ids(e), c(m$cmts$conc[nzchar(m$cmts$conc)], m$defs$name, setdiff(m$cmts$name, X$states)))[1] }
    if (is.na(drv) || !nzchar(drv) || drv == "0") drv <- c(m$cmts$conc[nzchar(m$cmts$conc)], "0")[1] }
  # every shape is kept with the function that writes it into a model (used again when several responses are put together)
  add <- function(fn, u = NA) { z <- fn(m); l <- mg_scout_label(z, o); if (!is.na(u)) UP[[l]] <<- u; if (!l %in% names(out)) { out[[l]] <<- z; FN[[l]] <<- fn } }; has <- drv != "0"
  back <- function(z, ord) { z$obs <- z$obs[match(ord, z$obs$name), , drop = FALSE]; rownames(z$obs) <- NULL; z }; pv <- mg_params(m)
  clean <- function(z, nm) { z$pars <- z$pars[!z$pars$name %in% nm, , drop = FALSE]; z }; eta <- function(z, n) { k <- match(n, pv$name); if (!is.na(k)) mg_set_par(z, n, eta = isTRUE(pv$eta[k]), omega = pv$omega[k]) else z }
  if (er == "tte") { N <- mg_tte_names(m, o); own <- unlist(N[c("h0", "Emax", "EC50", "Imax", "IC50", "Slope", "Beta", "gam")])
    F <- function(tm, d) { force(tm); force(d); function(m) eta(back(mg_add_tte(clean(m, own), o, drv, form = N$form, drug = d, time = tm), m$obs$name), N$h0) }
    for (tm in unique(c(N$time[N$time != "expr"], "none", "weib", "gomp"))) for (d in if (has) c("none", "emax", "imax", "lin", "expo") else "none") add(F(tm, d)) }
  else if (er == "count") { N <- mg_cnt_names(m, o); own <- unlist(N[c("h0", "Emax", "EC50", "Imax", "IC50", "Slope", "k", "Pmax", "kpl", "beta", "logitZ")]); re <- !isFALSE(N$reset); tx <- if (is.null(N$texpr)) "" else N$texpr
    F <- function(tm, d, di) { force(tm); force(d); force(di); function(m) eta(back(mg_add_count(clean(m, own), o, drv, dist = di, form = N$form, drug = d, time = tm, texpr = if (tm == "expr") tx else "", reset = re), m$obs$name), N$h0) }
    if (dist) for (di in unname(MG_CNT_DIST)) add(F(N$time, N$drug, di))
    else for (tm in unname(MG_CNT_TIME[MG_CNT_TIME != "expr"])) for (d in if (has) c("none", "emax", "imax", "lin") else "none") add(F(tm, d, N$dist)) }
  else if (er == "cat") { C <- mg_cat(m); k <- match(o, C$obs); if (identical(C$eff[k], "latent") || nzchar(C$given[k])) return(done()); N <- mg_cat_names(m, o); own <- unlist(N[c("a", "b", "ec50", "gam", "sh")]); lv <- as.numeric(strsplit(C$levels[k], ",")[[1]])
    F <- function(e) { force(e); function(m) { ord <- m$obs$name; m <- clean(m, own); m$obs <- m$obs[m$obs$name != o, , drop = FALSE]; eta(back(mg_add_cat(m, o, if (e == "none") "0" else drv, lv, e, form = C$form[k]), ord), N$a) } }
    for (e in if (has) c("none", "linear", "emax_inc", "emax_dec", "hill_inc", "hill_dec") else "none") add(F(e)) }
  # Markov: first the drug effect on the transitions up, then (up = the best one) the drug effect on the transitions down
  else if (er == "markov" && has) { X <- mg_mkv_of(m, o); q <- match(o, mg_mkv(m)$obs); tag <- if (q > 1L) q else ""; A <- c("none", "emax", "imax", "lin", "expo")
    F <- function(u, d) { force(u); force(d); function(m) mg_mkv_dir(m, o, u, d, drv, TRUE, tag) }
    if (length(setdiff(X$states, X$absorbing)) > 1L) { if (is.null(up)) for (u in A) add(F(u, "none"), u) else for (d in A) add(F(up, d), up) } }
  done() }
# THE SEARCH OF ONE RESPONSE: shapes = FALSE -> the present shape only (its starting values); TRUE -> the other shapes too (a count: the
# rate first, then the distribution of the best rate). Returns list(tab = the ranking, fits, models: named like the rows of tab)
mg_scout_one <- function(m, o, ctx, shapes = TRUE, models = NULL, say = function(...) NULL) {
  L <- if (!is.null(models)) models else if (shapes) mg_scout_shapes(m, o) else structure(stats::setNames(list(m), mg_scout_label(m, o)), fn = stats::setNames(list(function(m) m), mg_scout_label(m, o))); F <- list(); FN <- attr(L, "fn"); er <- m$obs$err[match(o, m$obs$name)]
  run <- function(L) for (n in names(L)) { say(o, n); r <- tryCatch(mg_scout_fit(L[[n]], o, ctx), error = function(e) conditionMessage(e)); F[[n]] <<- if (is.character(r)) list(err = r) else r }
  aics <- function(n = names(F)) vapply(F[n], function(r) r$aic %||% Inf, 0); more <- function(D) { new <- setdiff(names(D), names(L)); FN <<- c(FN, attr(D, "fn")[new]); L <<- c(L, D[new]); run(D[new]) }
  run(L); if (shapes && is.null(models) && any(is.finite(aics()))) { if (er == "count") more(mg_scout_shapes(L[[which.min(aics())]], o, dist = TRUE))
    if (er == "markov" && length(U <- attr(L, "up"))) { u <- U[[names(which.min(aics(names(U))))]]; more(mg_scout_shapes(m, o, up = u)) } }
  a <- vapply(F, function(r) r$aic %||% Inf, 0); w <- order(a); if (!any(is.finite(a))) return(list(o = o, tab = NULL, err = F[[1]]$err %||% "no shape could be computed"))
  tab <- do.call(rbind, lapply(w, function(k) { r <- F[[k]]; data.frame(Response = o, Shape = names(L)[k], Present = k == 1L, `-2LL` = round(r$m2ll %||% NA, 2), NPar = r$npar %||% NA, dAIC = round(a[k] - min(a), 2), Quality = r$quality %||% "not computed", Note = if (!is.null(r$err)) r$err else paste(c(r$crit, if (length(r$undetermined)) paste("not determined by the data:", paste(r$undetermined, collapse = ", "))), collapse = "; "),
                                                           Values = if (is.null(r$par)) "" else paste(sprintf("%s = %s", names(r$par), r$par), collapse = ", "), check.names = FALSE, stringsAsFactors = FALSE) })); rownames(tab) <- NULL
  M <- lapply(names(L), function(n) if (is.null(F[[n]]$par)) L[[n]] else mg_scout_set(L[[n]], F[[n]])); names(M) <- names(L); list(o = o, err = NULL, kind = er, tab = tab, fits = F[w], models = M[w], fn = FN) }
# the shape to keep: the smallest AIC; a shape with fewer parameters within 2 AIC units of it is preferred; a poor one never wins
# against one that is not poor. A count keeps its distribution: here all the subjects are pooled, and the differences between subjects
# (the random effect of the NLME fit) look like a negative binomial
mg_scout_pick <- function(S) { t <- S$tab; t <- t[t$Quality != "not computed", , drop = FALSE]; if (any(t$Quality != "poor")) t <- t[t$Quality != "poor", , drop = FALSE]
  if (identical(S$kind, "count")) { ds <- sub("^.*, ", "", t$Shape); k <- ds == sub("^.*, ", "", S$tab$Shape[S$tab$Present]); if (any(k)) t <- t[k, , drop = FALSE] }
  w <- which(t$dAIC <= min(t$dAIC) + 2); t$Shape[w[order(t$NPar[w], t$dAIC[w])][1]] }
# the PK responses of a model (continuous, predicted by a concentration or an expression made of the PK part) and the others
mg_scout_split <- function(m) { co <- m$obs$name[!m$obs$err %in% c("cat", "count", "tte", "markov")]; if (!length(co) || !nrow(m$doses)) return(list(pk = character(0), pd = setdiff(co, character(0)), ae = setdiff(m$obs$name, co)))
  S <- mg_scout_asg(m); base <- mg_scout_core(m, character(0))$cmts$name; vol <- m$cmts$name[m$cmts$kind == "volume"]
  pk <- co[vapply(co, function(o) { r <- intersect(mg_scout_reach(m, S, m$obs$pred[m$obs$name == o]), m$cmts$name); m$obs$pred[m$obs$name == o] %in% c(m$cmts$conc[nzchar(m$cmts$conc)], vol) || (length(r) && all(r %in% c(base, vol)) && !grepl("^(E|R|PD)", o)) }, TRUE)]
  list(pk = pk, pd = setdiff(co, pk), ae = setdiff(m$obs$name, co)) }
# the average PK: the typical curves of the dose groups fitted to the concentrations (the PK part of the model alone); returns the
# model with these values
mg_scout_pk <- function(m, d, mp, pk, strata = NULL, fit = TRUE) { mK <- mg_scout_core(m, pk); pn <- mg_params(mK)$name; msg <- "PK values of the model"
  if (fit && length(pk) && all(pk %in% names(mp))) { mm <- mp[names(mp) %in% c("id", "time", mK$doses$cmt, pk, m$covs$name, "ADDL", "II", "MDV", "Dur")]; r <- tryCatch({ f <- mg_s3("fm_fast_sim")(mg_pml(mK), paste0(names(mm), "=", unlist(mm)), d, max_groups = 12L, strat = strata); f$pk_fit(list(), resp = pk, maxit = 60L) }, error = function(e) conditionMessage(e))
    if (is.character(r)) msg <- paste("the average PK could not be fitted (", r, "): the PK values of the model are used") else { for (k in names(r$par)) { p <- sub("^tv", "", k); if (p %in% pn) m <- mg_set_par(m, p, value = signif(r$par[[k]], 4)) }; msg <- paste("average PK:", paste(sprintf("%s = %s", sub("^tv", "", names(r$par)), signif(r$par, 4)), collapse = ", ")) } }
  list(m = m, known = pn, msg = msg) }
# THE WHOLE SEARCH for a model m: average PK -> each PD response -> each score / count / event / Markov response, one after the other
# (the PD already found drives what depends on it). shapes = try other shapes; pd_models = the other PD models (made from the
# components; the builder cannot redraw them); keep = TRUE: the best shape is kept in the model, FALSE: the present one, with its values
mg_scout <- function(m, d, mp, shapes = TRUE, keep = FALSE, pd_models = NULL, pk_fit = TRUE, strata = NULL, resp = NULL, say = function(...) NULL) {
  mp <- as.list(unlist(mp)); W <- mg_scout_split(m); say("average PK"); K <- mg_scout_pk(m, d, mp, W$pk, strata, pk_fit); m <- K$m; m0 <- m; known <- K$known; out <- list(m0 = m0, pk = K$msg, res = list(), note = ""); vals <- function(m, n) { v <- mg_params(m); as.list(stats::setNames(as.numeric(v$value), v$name)[intersect(n, v$name)]) }
  todo <- c(W$pd, W$ae); if (length(resp)) todo <- intersect(todo, resp); ctx <- NULL
  for (o in todo) { if (is.null(mp[[o]]) || !mp[[o]] %in% names(d)) { out$res[[o]] <- list(o = o, tab = NULL, err = "not mapped to a column of the dataset"); next }
    if (is.null(ctx)) ctx <- tryCatch(mg_scout_ctx(m, d, mp, known, vals(m, known)), error = function(e) conditionMessage(e)); if (is.character(ctx)) { out$res[[o]] <- list(o = o, tab = NULL, err = ctx); ctx <- NULL; next }
    if (nzchar(ctx$note)) out$note <- ctx$note; pd <- o %in% W$pd; L <- NULL
    if (pd && shapes && length(pd_models) && length(W$pd) == 1L) { L <- lapply(pd_models, function(z) { for (n in known) { v <- vals(m, n); if (length(v) && n %in% mg_params(z)$name) z <- mg_set_par(z, n, value = v[[1]]) }; z }); names(L) <- names(pd_models); attr(L, "fn") <- lapply(L, function(z) { force(z); function(m) z }) }
    S <- mg_scout_one(m, o, ctx, shapes = shapes && !pd, models = L, say = say); if (!is.null(S$tab)) { S$best <- mg_scout_pick(S); S$used <- if (keep) S$best else S$tab$Shape[S$tab$Present]; if (!is.null(S$fits[[S$used]]$par)) m <- S$models[[S$used]]; if (pd) { m$obs$sd[m$obs$name == o] <- signif(max(sqrt(exp(S$fits[[S$used]]$m2ll / S$fits[[S$used]]$n)), 1e-6), 3) }
      if (pd && !is.null(S$fits[[S$used]]$par)) { known <- union(known, names(S$fits[[S$used]]$par)); ctx <- NULL } }
    out$res[[o]] <- S }
  out$model <- m; out }
# the model with the shape chosen for every response (pick: response -> row name of its table; NULL = the kept ones)
mg_scout_use <- function(SC, pick = NULL) { m <- SC$m0; for (o in names(SC$res)) { S <- SC$res[[o]]; if (is.null(S$tab)) next; l <- pick[[o]] %||% S$used; r <- S$fits[[l]]; if (is.null(r$par)) next
    m <- mg_scout_set(S$fn[[l]](m), r); if (!S$kind %in% c("cat", "count", "tte", "markov")) m$obs$sd[m$obs$name == o] <- signif(max(sqrt(exp(r$m2ll / r$n)), 1e-6), 3) }; m }
# do the levels of the scores and the states of the Markov responses fit the data? Returns the problems in words
mg_scout_levels <- function(m, d, mp) { mp <- unlist(mp); p <- character(0)
  for (o in m$obs$name[m$obs$err %in% c("cat", "markov")]) { v <- suppressWarnings(as.numeric(as.character(d[[mp[[o]]]]))); v <- sort(unique(v[is.finite(v)])); lv <- if (o %in% mg_mkv(m)$obs) as.numeric(mg_mkv_of(m, o)$codes) else mg_cat_map(m, o)$original
    s <- function(x) paste(utils::head(x, 12), collapse = ", ")
    if (!length(v)) p <- c(p, sprintf("%s has no value in the dataset", o)) else if (!all(v %in% lv)) p <- c(p, sprintf("%s has the values %s in the dataset, the model has %s: change the number of levels or the lowest value", o, s(v), s(lv)))
    else if (o %in% m$obs$name[m$obs$err == "cat"] && !all(lv %in% v)) p <- c(p, sprintf("%s: the level %s of the model is never observed in the dataset", o, s(setdiff(lv, v)))) }
  p }
#<<< QC piece G15
