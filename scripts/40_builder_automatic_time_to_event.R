###############################################################################################
#  QC STEP 40 - Model builder: automatic route, time to event
#
#  Does:      Hazard model, Kaplan-Meier search of the starting values, fit, Kaplan-Meier
#             VPC.
#  Input:     Dataset with an event column
#  Output:    Fit folders, tables, VPC
#  Check:     The Kaplan-Meier curve of one group; how censoring is coded
#
#  Source:    06_shiny_app/model_graph.R (copied word for word; do not edit here)
#
#  Functions: mg_auto_tte_run
###############################################################################################

#>>> QC piece G11: lines 3281-3477 of model_graph.R

# ---- AUTOMATIC TIME-TO-EVENT ROUTE (the builder's Kaplan-Meier fit of the initial estimates, made automatic):
#   1. the TTE model: hazard = h0 x time factor x drug factor (event()); h0 starts at the crude event rate (events / follow-up),
#      EC50 / IC50 at the median exposure; with a PK part: the average PK (quick NCA, then the typical curve per stratum, fixed)
#   2. KAPLAN-MEIER SEARCH: per stratum, the predicted survival vs the observed Kaplan-Meier; a coarse scan of every hazard
#      parameter (x 10^-3 ... 10^3), then a local least-squares fit = fm_fast_sim()$tte_fit(search = TRUE). good = the root mean
#      square distance <= 0.08; otherwise the log says "no good region found - play yourself with the initial estimates" and the
#      route still goes on from the best values found
#   3. the TTE model fitted in NLME from those values; optional: the time factor tested (LRT against a constant hazard) and the
#      drug effect tested (LRT)
#   4. Kaplan-Meier VPC (simulated in R, every event number) by stratum, then the report
mg_auto_tte_run <- function(A) {
  on.exit(options(pkwf.seq_ipp = NULL, pkwf.seq_tried = NULL), add = TRUE)   # sequential fit: state of this route only
  rd <- A$rd; K <- A$tte; a_str <- A$a_str %||% 0.05
  status <- function(...) { x <- paste0(...); writeLines(c(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), x), file.path(rd, "auto_status.txt")); hr(paste("AUTOMATIC TIME-TO-EVENT ROUTE -", x)) }
  num <- function(v) suppressWarnings(as.numeric(as.character(v)))
  sdat <- utils::read.csv(A$data_file, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA", "."))
  y <- num(sdat[[K$col]])
  if (!mg_tte_codes_ok(y)) stop("the event column ", K$col, " must hold 0 (censored), 1 (event), 2 (interval) or -n (n events)", call. = FALSE)
  # ---- 1. the time-to-event model
  status("1. the time-to-event model")
  m <- A$m; o <- K$name; mp <- A$map
  m$obs <- m$obs[m$obs$name != o, , drop = FALSE]
  pk_o <- m$obs$name[!m$obs$err %in% c("cat", "count", "tte", "markov")]
  pk_o <- pk_o[pk_o %in% names(mp) & vapply(pk_o, function(k) isTRUE(mp[[k]] %in% names(sdat)), TRUE)]
  m$obs <- m$obs[m$obs$name %in% pk_o, , drop = FALSE]; mp <- mp[!names(mp) %in% setdiff(A$m$obs$name, pk_o)]
  kind <- K$drv_kind %||% "none"; drug <- if (kind == "none") "none" else K$drug %||% "emax"
  drv <- if (kind == "none") "" else K$drv
  if (kind == "column") { cv <- m$covs %||% mg_empty()$covs
    if (!K$drv %in% cv$name) m$covs <- rbind(cv, mg_df(name = K$drv, type = "cont", center = "", levels = "", ref = "")); mp[K$drv] <- K$drv }
  if (kind == "model" && !length(pk_o)) stop("the PK model as driver needs the PK observations mapped (Data tab)", call. = FALSE)
  # the data: events per subject, follow-up (first record or first dose -> last record), crude event rate
  id <- as.character(sdat[[A$idcol]]); tt <- num(sdat[[A$tcol]])
  ne <- ifelse(is.finite(y), ifelse(y < 0, -y, ifelse(y > 0, 1, 0)), 0)
  S <- do.call(rbind, lapply(split(seq_along(id), id), function(w) data.frame(id = id[w[1]], ev = sum(ne[w]), fu = max(tt[w], na.rm = TRUE) - min(tt[w], na.rm = TRUE))))
  rep_ev <- any(S$ev > 1); tmax <- stats::median(S$fu[S$fu > 0]); h0 <- sum(S$ev) / max(sum(S$fu), 1e-9)
  cat(sprintf("Event %s (column %s): %d subjects, %d events (%s), median follow-up %s; crude event rate = events / follow-up = %s per unit of time.\n",
              o, K$col, nrow(S), sum(S$ev), if (rep_ev) sprintf("repeated: up to %d per subject", max(S$ev)) else "at most one per subject",
              signif(tmax, 4), signif(h0, 3)))
  tm <- K$time %||% "none"; tx <- K$texpr %||% ""
  if (tm == "expr" && !nzchar(trimws(tx))) tm <- "none"
  if (!nrow(m$cmts)) m <- mg_add_cmt(m, "Tclock", "amount", init = "0") |> mg_add_flow("", "Tclock", "expr", expr = "1")
  addt <- function(m, drug, tm) mg_add_tte(m, o, if (drug == "none") "" else drv, form = "event", drug = drug, time = tm, texpr = if (tm == "expr") tx else "", h0 = h0, tmax = tmax)
  m <- addt(m, drug, tm); N <- mg_tte_names(m, o); mp[o] <- K$col
  # the exposure: the median of the driver column (one value per subject) or of the observed concentrations
  mid <- NA_real_
  if (drug != "none") { ex <- if (kind == "column") num(sdat[[K$drv]][!duplicated(id)]) else num(sdat[[mp[[pk_o[1]]]]])
    ex <- ex[is.finite(ex) & ex > 0]; if (length(ex)) mid <- signif(stats::median(ex), 3) }
  if (is.finite(mid)) { if (drug == "emax") m <- mg_set_par(m, N$EC50, value = mid)
    if (drug == "imax") m <- mg_set_par(m, N$IC50, value = mid)
    if (drug == "expo") m <- mg_set_par(m, N$Beta, value = signif(0.5 / mid, 3))
    if (drug == "lin") m <- mg_set_par(m, N$Slope, value = signif(1 / mid, 3)) }
  # random effect on h0: by default only with repeated events (one event per subject hardly tells a frailty)
  eta <- if (is.null(K$eta) || identical(K$eta, "auto")) rep_ev else isTRUE(K$eta)
  if (eta) m <- mg_set_par(m, N$h0, eta = TRUE, omega = 0.3)
  cat(sprintf("Hazard: %s\n  time factor: %s; drug factor: %s%s; random effect on %s: %s.\n", mg_tte_hazard(m, o, if (drug == "none") "0" else drv),
              names(MG_TTE_TIME)[match(tm, MG_TTE_TIME)], names(MG_TTE_DRUG)[match(drug, MG_TTE_DRUG)],
              if (drug != "none") sprintf(" driven by %s (EC50 / IC50 starts at %s, the median exposure)", drv, mid) else "", N$h0,
              if (eta) "yes (omega^2 0.3 to start)" else "no"))
  mstr <- paste0(names(mp), "=", unlist(mp))
  st <- intersect(K$strata %||% character(0), names(sdat)); scol <- NULL; fdat <- sdat
  if (length(st) == 1L) scol <- st else if (length(st) > 1L) {
    fdat$STRATUM__ <- do.call(paste, c(lapply(st, function(s) paste0(s, "=", fdat[[s]])), sep = ", ")); scol <- "STRATUM__" }
  m <- mg_auto_pk_start(m, fdat, mp, pk_o, scol %||% character(0))   # the average PK: quick NCA starting values, then the PK pre-fit
  ck <- mg_check(m)$errors; if (length(ck)) { status("STOPPED: ", ck[1]); stop(ck[1], call. = FALSE) }
  # ---- 2. the Kaplan-Meier search
  status("2. initial estimates: search on the Kaplan-Meier")
  cat(sprintf("Observed: the Kaplan-Meier of %s per %s. Predicted: the survival exp(-cumulative hazard)%s.\n", o,
              if (length(st)) paste(st, collapse = " + ") else "all subjects together", if (eta) " averaged over simulated subjects (random effect)" else " of the typical subject"))
  f <- fm_fast_sim(mg_pml(m), mstr, fdat, max_groups = 40L, strat = scol)
  par <- list(); LT <- NULL
  if (length(f$pk_obs)) {
    r <- tryCatch(f$pk_fit(par), error = function(e) { cat("   PK pre-fit failed:", conditionMessage(e), "- the PK values of the model are kept\n"); NULL })
    if (!is.null(r)) { par[names(r$par)] <- as.list(r$par)
      cat(sprintf("PK pre-fit (typical curve per stratum, log scale): %s\n", paste(sprintf("%s = %s", names(r$par), signif(r$par, 4)), collapse = ", ")))
      LT <- rbind(LT, data.frame(Step = "PK pre-fit (average PK)", Parameter = names(r$par), Start = signif(unlist(r$start), 4), Searched = NA, Estimate = signif(r$par, 4))) } }
  r <- f$tte_fit(par, search = TRUE); par[names(r$par)] <- as.list(r$par)
  LT <- rbind(LT, data.frame(Step = "Kaplan-Meier search (PK fixed)", Parameter = names(r$par), Start = signif(r$start, 4), Searched = signif(r$searched, 4), Estimate = signif(r$par, 4)))
  rm0 <- sqrt(r$wsse0 / r$n)
  cat(sprintf("Distance predicted - observed Kaplan-Meier (root mean square, %d KM points): start %s -> after the search %s -> after the local fit %s (%d evaluations).\n",
              r$n, signif(rm0, 3), signif(sqrt(r$wsse_search / r$n), 3), signif(r$rmse, 3), r$evals))
  print(LT, row.names = FALSE)
  good <- isTRUE(r$good)
  if (good) cat("GOOD REGION FOUND (distance <= 0.08): these values start the NLME fit.\n") else
    cat("NO GOOD REGION FOUND (distance > 0.08): play yourself with the initial estimates (Model builder > Initial estimates, move the sliders until the\n",
        "predicted survival follows the Kaplan-Meier). The route goes on from the best values found; check the fit and the VPC.\n", sep = "")
  kdir <- file.path(rd, "KM_FIT"); dir.create(kdir, showWarnings = FALSE)
  utils::write.csv(LT, file.path(kdir, "km_fit_estimates.csv"), row.names = FALSE)
  writeLines(c(sprintf("rmse_start = %s", signif(rm0, 4)), sprintf("rmse_final = %s", signif(r$rmse, 4)), sprintf("good = %s", good)), file.path(kdir, "km_fit_quality.txt"))
  cu <- tryCatch(f$curve(par), error = function(e) NULL)
  if (!is.null(cu) && requireNamespace("ggplot2", quietly = TRUE)) {
    P <- cu[cu$resp %in% f$ttes, , drop = FALSE]; ob <- attr(cu, "obs"); ob <- ob[ob$resp %in% f$ttes, , drop = FALSE]
    if (nrow(P) && nrow(ob)) { so <- unique(P$dose); nv <- suppressWarnings(as.numeric(sub("^.*?(-?[0-9.]+)[^0-9]*$", "\\1", so))); if (all(is.finite(nv))) so <- so[order(nv)]
      P$dose <- factor(P$dose, so); ob$dose <- factor(ob$dose, so); ob <- ob[order(ob$dose, ob$t, -ob$y), ]
      p <- ggplot2::ggplot() + ggplot2::geom_step(data = ob, ggplot2::aes(t, y), colour = "black") +
        ggplot2::geom_line(data = P, ggplot2::aes(t, p), colour = "#d5573a", linewidth = 0.8) + ggplot2::facet_wrap(~dose) +
        ggplot2::coord_cartesian(ylim = c(0, 1)) + ggplot2::theme_bw(base_size = 10) +
        ggplot2::labs(title = sprintf("Initial estimates of %s: observed Kaplan-Meier (black) and predicted survival with the searched values (red)", o),
                      subtitle = sprintf("distance (root mean square) %s -> %s: %s", signif(rm0, 3), signif(r$rmse, 3), if (good) "good region found" else "NO good region found - play yourself with the initial estimates"),
                      x = "Time", y = "Probability of no event yet")
      nd <- length(so); suppressMessages(ggplot2::ggsave(file.path(kdir, "km_fit.png"), p, width = min(16, 4 + 3 * ceiling(sqrt(nd))), height = min(12, 3 + 2.6 * ceiling(nd / ceiling(sqrt(nd)))), dpi = 120)); print(p) } }
  for (k in names(par)) { pn <- sub("^tv", "", k); if (pn %in% mg_params(m)$name) m <- mg_set_par(m, pn, value = signif(par[[k]], 4)) }
  # ---- 3. the TTE model in NLME
  meth <- if (any(mg_params(m)$eta)) "Laplacian" else "Naive-Pooled"
  ea <- sub("method=[^ ]+", paste0("method=", meth), A$estargs)
  fitm <- function(m, tag, lab) { mg_auto_seq_on(A, m, pk_o, mstr, A$data_file, rd)      # sequential: stage 1 = the PK alone (once)
    l <- mg_pml(m); l[1] <- sub("^\\s*[A-Za-z_][A-Za-z0-9_]*\\s*\\(", "test(", l[1])
    r <- tryCatch(fm2_fit(list(mdir = rd), paste0("auto_", tag), l, mstr, paste("Automatic time-to-event route:", lab), A$data_file, ea, A$host, list(), list()),
                  error = function(e) { cat("   fit error:", conditionMessage(e), "\n"); NULL })
    if (!is.null(r)) { r$model <- m; r$fit_dir <- normalizePath(r$fit_dir, winslash = "/") }; r }
  LOG <- list(); step <- 0L
  addlog <- function(lab, ref, test, t, dec, f) { step <<- step + 1L
    LOG[[length(LOG) + 1L]] <<- data.frame(Step = step, Model = lab, `Compared with` = ref, Test = test, NPar = if (is.null(f)) NA else f$npar,
      `-2LL` = if (is.null(f)) NA else round(f$ofv, 3), dOFV = if (is.null(t)) NA else round(-t$d, 3), df = if (is.null(t)) NA else t$df, p = if (is.null(t)) NA else signif(t$p, 4),
      RetCode = if (is.null(f)) NA else f$ret, Decision = dec, Fit = if (is.null(f)) "FAILED" else basename(f$fit_dir), check.names = FALSE) }
  lrt <- function(s, b) { d <- s$ofv - b$ofv; df <- b$npar - s$npar; list(d = d, df = df, p = if (df > 0) (if (d > 0) stats::pchisq(d, df, lower.tail = FALSE) else 1) else NA_real_) }
  labf <- function(drug, tm) sprintf("%s hazard%s%s", c(none = "constant", weib = "Weibull", gomp = "Gompertz", expr = "time-varying")[[tm]],
                                     if (drug != "none") sprintf(", drug %s on %s", drug, drv) else ", no drug effect", if (eta) ", random effect on h0" else "")
  lab0 <- labf(drug, tm)
  status(sprintf("3. the time-to-event model in NLME (%s), from the Kaplan-Meier search", meth))
  full <- fitm(m, "tte", lab0)
  if (is.null(full)) { status("STOPPED: the time-to-event fit failed (see the log)"); return(invisible(NULL)) }
  addlog(lab0, "", sprintf("initial values from the Kaplan-Meier search (%s)", if (good) "good region" else "no good region found"), NULL, "starting model", full)
  best <- list(lab = lab0, fit = full, drug = drug, tm = tm)
  cat(sprintf("-2LL = %s (%s)\n", round(full$ofv, 3), meth))
  # 3b. the time factor: is it needed? (LRT against the constant hazard)
  if (tm != "none" && isTRUE(K$time_test)) {
    lab <- labf(best$drug, "none"); status("3. ", lab)
    m2 <- addt(best$fit$model, best$drug, "none"); m2 <- mg_carry(m2, best$fit$est); f2 <- fitm(m2, "tte_const", lab)
    if (!is.null(f2)) { t <- lrt(f2, best$fit); keep <- isTRUE(t$p < a_str)
      addlog(lab, best$lab, "LRT, simpler model (time factor removed: constant hazard)", t, if (keep) "REJECTED: the time factor is needed" else "ACCEPTED: constant hazard", f2)
      cat(sprintf("-> time factor %s (p = %s)\n", if (keep) "kept" else "removed", signif(t$p, 3)))
      if (!keep) best <- list(lab = lab, fit = f2, drug = best$drug, tm = "none") }
    else addlog(lab, best$lab, "", NULL, "FIT FAILED", NULL) }
  # 3c. the drug effect: is it needed? (LRT)
  if (drug != "none" && isTRUE(K$drug_test)) {
    lab <- labf("none", best$tm); status("3. ", lab)
    m3 <- addt(best$fit$model, "none", best$tm); m3 <- mg_carry(m3, best$fit$est); f3 <- fitm(m3, "tte_nodrug", lab)
    if (!is.null(f3)) { t <- lrt(f3, best$fit); keep <- isTRUE(t$p < a_str)
      addlog(lab, best$lab, "LRT, simpler model (drug effect removed)", t, if (keep) "REJECTED: the drug effect is needed" else "ACCEPTED: no drug effect", f3)
      cat(sprintf("-> drug effect %s (p = %s)\n", if (keep) "kept" else "removed", signif(t$p, 3)))
      if (!keep) best <- list(lab = lab, fit = f3, drug = "none", tm = best$tm) }
    else addlog(lab, best$lab, "", NULL, "FIT FAILED", NULL) }
  lad <- do.call(rbind, LOG); utils::write.csv(lad, file.path(rd, "auto_structural_models.csv"), row.names = FALSE)
  fin <- best$fit; cat(sprintf("\nFINAL TIME-TO-EVENT MODEL: %s, -2LL %s\n", best$lab, round(fin$ofv, 3)))
  th <- tryCatch(utils::read.csv(file.path(fin$fit_dir, "theta.csv"), check.names = FALSE), error = function(e) NULL)
  if (!is.null(th)) { cmp <- data.frame(Parameter = th$Parameter, `Kaplan-Meier search (start)` = vapply(th$Parameter, function(p) if (is.null(par[[p]])) NA_real_ else signif(as.numeric(par[[p]]), 4), 0),
                                       `NLME estimate` = signif(num(th$Estimate), 4), check.names = FALSE)
    print(cmp, row.names = FALSE); utils::write.csv(cmp, file.path(rd, "auto_km_search_vs_nlme.csv"), row.names = FALSE) }
  # ---- 4. Kaplan-Meier VPC (simulated in R with the final estimates)
  status("4. Kaplan-Meier VPC")
  G <- list(vpc = TRUE, vpc_by = st, nrep = 100L)
  if (isTRUE(A$ask_final)) {
    scols <- Filter(function(n) { x <- sdat[[n]]; ok <- !is.na(x); any(ok) && length(unique(x[ok])) %in% 2:12 &&
      all(tapply(as.character(x[ok]), sdat[[A$idcol]][ok], function(v) length(unique(v))) == 1) }, setdiff(names(sdat), c(A$idcol, A$tcol, K$col)))
    hr("MODEL FOUND - choose the VPC")
    cat("Columns that can stratify (one value per subject, 2 - 12 values):", if (length(scols)) paste(scols, collapse = ", ") else "none", "\n")
    old_a <- options(pkwf.auto = FALSE)
    G <- tryCatch({ v <- ask_choice("Kaplan-Meier VPC (observed survival vs simulated):", c("VPC", "No VPC"), "VPC")
      vb <- if (v == "VPC") ask_names("  Stratify the VPC by (comma-separated, blank = none)", paste(st, collapse = ", "), allowed = scols) else character(0)
      nr <- if (v == "VPC") as.integer(ask_number("  VPC replicates", 100, integer = TRUE, min = 20, max = 1000)) else 100L
      list(vpc = v == "VPC", vpc_by = vb, nrep = nr) }, error = function(e) { cat("   (question not answered - the defaults are used)\n"); G })
    options(old_a) }
  fdir <- file.path(rd, "FINAL_MODEL"); dir.create(fdir, showWarnings = FALSE)
  fin$par_file <- tryCatch(fm_param_table(fin$fit_dir, fdir), error = function(e) NULL)
  if (isTRUE(G$vpc)) fin$vpc_dir <- tryCatch({
    vb <- intersect(G$vpc_by, names(sdat)); vd <- sdat; vs <- character(0)
    if (length(vb) == 1L) vs <- vb else if (length(vb) > 1L) { vd$STRATUM__ <- do.call(paste, c(lapply(vb, function(s) paste0(s, "=", vd[[s]])), sep = ", ")); vs <- "STRATUM__" }
    vdir <- file.path(rd, paste0("VPC_", basename(fin$fit_dir), "_KM")); dir.create(vdir, showWarnings = FALSE)
    on <- fm_vpc_tte(fin, vd, vs, vdir, label = best$lab, nrep = G$nrep)
    if (!length(on)) stop("no Kaplan-Meier VPC made")
    vdir }, error = function(e) { cat("VPC error:", conditionMessage(e), "\n"); NULL })
  try(fm_finalize(fdir, fin))
  for (x in c(fin$mmdl, fin$mdl, A$data_file, file.path(kdir, c("km_fit.png", "km_fit_estimates.csv", "km_fit_quality.txt")),
              file.path(rd, c("auto_km_search_vs_nlme.csv", "auto_structural_models.csv")), if (!is.null(fin$vpc_dir)) list.files(fin$vpc_dir, "\\.(png|csv)$", full.names = TRUE)))
    if (!is.null(x) && file.exists(x)) file.copy(x, fdir, overwrite = TRUE)
  REF <- list(); for (i in seq_len(nrow(lad))) { a <- lad$Fit[i]; b <- lad$Fit[match(lad[["Compared with"]][i], lad$Model)]
    if (!is.na(b) && a != "FAILED" && b != "FAILED") REF[[normalizePath(file.path(rd, a), winslash = "/")]] <- normalizePath(file.path(rd, b), winslash = "/") }
  RES <- list(ladder = lad, screen = NULL, base = fin$fit_dir, base_label = best$lab, final = fin$fit_dir, kept = character(0), strata = G$vpc_by,
              ref = REF, final_dir = normalizePath(fdir, winslash = "/"), scm_dir = NULL, t = Sys.time(), what = "tte", km_good = good, km_rmse = r$rmse)
  saveRDS(RES, file.path(rd, "auto_result.rds"))
  status("5. report (Word + HTML)")
  rep <- tryCatch(mg_auto_report(A, RES), error = function(e) { cat("REPORT ERROR:", conditionMessage(e), "\n"); NULL })
  if (!is.null(rep)) { RES$report <- rep; saveRDS(RES, file.path(rd, "auto_result.rds")) }
  try(writeLines(c(sprintf("AUTOMATIC TIME-TO-EVENT RUN %s - finished %s", basename(rd), format(Sys.time(), "%Y-%m-%d %H:%M")), "",
    "ALL the results of this run are in this folder:", paste0("  ", normalizePath(rd, winslash = "\\")), "",
    "REPORT (Word + HTML):", if (!is.null(rep)) paste0("  ", normalizePath(c(rep$docx, rep$html), winslash = "\\")) else "  (not made: see the log in tab 3)", "",
    "FINAL MODEL:", paste0("  ", normalizePath(fdir, winslash = "\\"), "   (", best$lab, ")"), "",
    sprintf("  KM_FIT\\km_fit.png                 step 2: observed Kaplan-Meier vs predicted survival (searched values; %s)", if (good) "good region found" else "NO good region found - play yourself with the initial estimates"),
    "  KM_FIT\\km_fit_estimates.csv       step 2: start, searched and fitted values",
    "  auto_structural_models.csv        step 3: the time-to-event models compared (LRT)",
    "  auto_km_search_vs_nlme.csv        the initial values (Kaplan-Meier search) next to the NLME estimates",
    "  fitmodel_auto_*                   every fit;  VPC_*_KM: the Kaplan-Meier VPC"), file.path(rd, "READ_ME_RESULTS.txt")), silent = TRUE)
  status(if (!is.null(rep)) paste("DONE - report:", rep$docx) else "DONE (no report: see the log)")
  hr("AUTOMATIC TIME-TO-EVENT ROUTE - DONE"); cat("FINAL folder:", fdir, "\n")
  invisible(RES)
}
#<<< QC piece G11
