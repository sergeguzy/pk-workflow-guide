###############################################################################################
#  QC STEP 37 - Model builder: automatic route, categorical data
#
#  Does:      Logits by group, approximate continuous model, true categorical model, VPC.
#  Input:     Dataset with a categorical response
#  Output:    Fit folders, tables, VPC
#  Check:     Starting values against final estimates; the VPC proportions
#
#  Source:    06_shiny_app/model_graph.R (copied word for word; do not edit here)
#
#  Functions: mg_auto_cat_run
###############################################################################################

#>>> QC piece G08: lines 2839-2990 of model_graph.R

# ---- AUTOMATIC CATEGORICAL ROUTE (ordered scores), the method of the multi-level deck:
#   1. the categorical response added to the model of the builder (PK part kept; its PK observations fitted with it):
#      logit P(top level) = a + drug effect (shape chosen), each lower cumulative logit adds a shift > 0;
#      starting values: Emax (b) = 1, EC50 = the middle (median) of the exposure in the data, Hill gam = 1
#   2. APPROXIMATE CONTINUOUS MODEL: the empirical logits ln((y + 0.5)/(n - y + 0.5)) of each cumulative level per
#      stratum x time (time binned when the times differ), fitted by weighted least squares (weight = 1 / variance),
#      the PK pre-fitted first (typical curve per stratum) and then fixed
#   3. those estimates = the initial values of the TRUE categorical model (multi()), fitted in NLME
#      (Laplacian with a random effect on the baseline logit a, Naive-Pooled without)
#   4. categorical VPC (observed fraction per level vs simulated) stratified by the strata of step 2 (or those chosen)
mg_auto_cat_run <- function(A) {
  on.exit(options(pkwf.seq_ipp = NULL, pkwf.seq_tried = NULL), add = TRUE)   # sequential fit: state of this route only
  rd <- A$rd; C <- A$cat
  status <- function(...) { x <- paste0(...); writeLines(c(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), x), file.path(rd, "auto_status.txt")); hr(paste("AUTOMATIC CATEGORICAL ROUTE -", x)) }
  num <- function(v) suppressWarnings(as.numeric(as.character(v)))
  sdat <- utils::read.csv(A$data_file, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA", "."))
  y <- num(sdat[[C$col]]); lv <- sort(unique(y[is.finite(y)]))
  if (length(lv) < 2L) stop("the score column ", C$col, " has fewer than 2 levels", call. = FALSE)
  # ---- 1. the categorical model
  status("1. the categorical model")
  m <- A$m; o <- C$name; mp <- A$map
  m$obs <- m$obs[m$obs$name != o, , drop = FALSE]
  pk_o <- m$obs$name[!m$obs$err %in% c("cat", "count", "tte", "markov")]
  pk_o <- pk_o[pk_o %in% names(mp) & vapply(pk_o, function(k) isTRUE(mp[[k]] %in% names(sdat)), TRUE)]
  m$obs <- m$obs[m$obs$name %in% pk_o, , drop = FALSE]                   # PK observations without a data column: left out
  mp <- mp[!names(mp) %in% setdiff(A$m$obs$name, pk_o)]
  eff <- if (identical(C$drv_kind, "none")) "none" else C$eff
  drv <- if (identical(C$drv_kind, "none")) (if (nrow(m$cmts)) m$cmts$conc[nzchar(m$cmts$conc)][1] %||% "t" else "t") else C$drv
  if (is.na(drv)) drv <- "t"
  if (identical(C$drv_kind, "column")) {             # a data column (dose, AUC ...): a covariate of the model
    cv <- m$covs %||% mg_empty()$covs
    if (!C$drv %in% cv$name) m$covs <- rbind(cv, mg_df(name = C$drv, type = "cont", center = "", levels = "", ref = ""))
    mp[C$drv] <- C$drv }
  m <- mg_add_cat(m, o, drv, lv, eff = eff); N <- mg_cat_names(m, o); mp[o] <- C$col
  # no compartment (score driven by a data column or by nothing): a time-free model to the engine (time 0 everywhere in the
  # VPC tables); a clock state makes it time-based, so the VPC follows the time course
  if (!nrow(m$cmts)) m <- mg_add_cmt(m, "Tclock", "amount", init = "0") |> mg_add_flow("", "Tclock", "expr", expr = "1")
  mid <- NA_real_
  if (eff %in% c("emax", "emax_inc", "emax_dec", "hill_inc", "hill_dec")) {       # EC50 starts at the middle of the exposure
    ex <- if (identical(C$drv_kind, "column")) num(sdat[[C$drv]])[is.finite(y)] else if (length(pk_o)) num(sdat[[mp[[pk_o[1]]]]]) else numeric(0)
    ex <- ex[is.finite(ex) & ex > 0]; if (length(ex)) mid <- signif(stats::median(ex), 3)
    if (is.finite(mid)) m <- mg_set_par(m, N$ec50, value = mid) }
  if (isTRUE(C$eta)) m <- mg_set_par(m, N$a, eta = TRUE, omega = 1)
  cat(sprintf("Score %s (column %s): %d levels (%s). Drug effect: %s%s.\n", o, C$col, length(lv), paste(lv, collapse = ", "),
              names(MG_CAT_EFF)[match(eff, MG_CAT_EFF)] %||% eff, if (eff != "none") paste0(", driven by ", drv) else ""))
  cat("Starting values: a = 0, shifts = 1", if (eff %in% c("emax_inc", "emax_dec", "hill_inc", "hill_dec", "emax")) ", Emax (b) = 1" else "",
      if (is.finite(mid)) sprintf(", EC50 = %s (median of the exposure in the data)", mid) else "", if (grepl("^hill", eff)) ", Hill gam = 1" else "", "\n", sep = "")
  # the levels must be coded 0, 1, 2 ...: a recoded copy of the data (the original untouched) + the map
  cm <- mg_cat_map(m, o); dfit <- sdat; data_file <- A$data_file
  if (!all(cm$original == cm$code)) { dfit[[C$col]] <- mg_cat_recode(sdat[[C$col]], cm)
    data_file <- file.path(rd, sub("\\.csv$", "_cat.csv", basename(A$data_file)))
    utils::write.csv(dfit, data_file, row.names = FALSE, na = ".")
    cat("Levels recoded for the fit:", paste(sprintf("%s -> %d", cm$original, cm$code), collapse = ", "), "\n") }
  utils::write.csv(data.frame(response = o, column = C$col, original = cm$original, code = cm$code), file.path(rd, "CATEGORY_MAP.csv"), row.names = FALSE)
  mstr <- paste0(names(mp), "=", unlist(mp))
  # strata: one column (several = pasted into one)
  st <- intersect(C$strata %||% character(0), names(dfit)); scol <- NULL; fdat <- dfit
  if (length(st) == 1L) scol <- st else if (length(st) > 1L) {
    fdat$STRATUM__ <- do.call(paste, c(lapply(st, function(s) paste0(s, "=", fdat[[s]])), sep = ", ")); scol <- "STRATUM__" }
  # ---- 2. the approximate continuous model on the empirical logits
  status("2. approximate continuous model: fit of the empirical logits")
  cat(sprintf("Empirical logits ln((y + 0.5)/(n - y + 0.5)) of each cumulative level, per %s x time (at most 25 time bins per stratum).\n",
              if (length(st)) paste(st, collapse = " + ") else "all subjects together"))
  m <- mg_auto_pk_start(m, dfit, mp, pk_o, st)          # the average PK: quick NCA starting values, then the PK pre-fit below
  l0 <- mg_pml(m)
  f <- fm_fast_sim(l0, mstr, fdat, max_groups = 40L, strat = scol)
  par <- list(); LT <- NULL
  if (length(f$pk_obs)) {
    r <- tryCatch(f$pk_fit(par), error = function(e) { cat("   PK pre-fit failed:", conditionMessage(e), "- the PK values of the model are kept\n"); NULL })
    if (!is.null(r)) { par[names(r$par)] <- as.list(r$par)
      cat(sprintf("PK pre-fit (typical curve per stratum, log scale): %s\n", paste(sprintf("%s = %s", names(r$par), signif(r$par, 4)), collapse = ", ")))
      LT <- rbind(LT, data.frame(Step = "PK pre-fit", Parameter = names(r$par), Start = signif(unlist(r$start), 4), Estimate = signif(r$par, 4))) } }
  r <- f$logit_fit(par); par[names(r$par)] <- as.list(r$par)
  LT <- rbind(LT, data.frame(Step = "logits (PK fixed)", Parameter = names(r$par), Start = signif(unlist(r$start), 4), Estimate = signif(r$par, 4)))
  cat(sprintf("Weighted SSE of the logits: %s -> %s (%d stratum x time points)%s\n", signif(r$wsse0, 4), signif(r$wsse, 4), r$n, if (r$conv != 0) " - not fully converged" else ""))
  print(LT, row.names = FALSE)
  ldir <- file.path(rd, "LOGIT_FIT"); dir.create(ldir, showWarnings = FALSE)
  utils::write.csv(LT, file.path(ldir, "logit_fit_estimates.csv"), row.names = FALSE)
  cu <- tryCatch(f$curve(par), error = function(e) NULL)
  if (!is.null(cu) && requireNamespace("ggplot2", quietly = TRUE)) {
    ob <- attr(cu, "obs"); ob <- ob[ob$resp %in% f$cats, , drop = FALSE]; cu <- cu[cu$resp %in% f$cats, , drop = FALSE]
    so <- unique(cu$dose); nv <- suppressWarnings(as.numeric(sub("^.*?(-?[0-9.]+)[^0-9]*$", "\\1", so)))    # strata in numeric order (DOSE 0, 25, 50, 100)
    if (all(is.finite(nv))) so <- so[order(nv)]; cu$dose <- factor(cu$dose, so); ob$dose <- factor(ob$dose, so)
    if (nrow(ob)) { p <- ggplot2::ggplot() + ggplot2::geom_point(data = ob, ggplot2::aes(t, y, size = n), alpha = 0.6) +
        ggplot2::geom_line(data = cu, ggplot2::aes(t, p), colour = "blue", linewidth = 0.8) +
        ggplot2::facet_grid(resp ~ dose) + ggplot2::theme_bw(base_size = 10) + ggplot2::scale_size_area(max_size = 3, name = "subjects") +
        ggplot2::labs(title = "Approximate continuous model: empirical logits (points) and the fitted logits (line)", x = "Time", y = "logit")
      fp <- file.path(ldir, "logit_fit.png"); nd <- length(unique(cu$dose))
      suppressMessages(ggplot2::ggsave(fp, p, width = min(16, 4 + 3 * nd), height = 2.5 + 2.2 * length(unique(cu$resp)), dpi = 120)); print(p) } }
  # ---- 3. the true categorical model, from those initial values
  for (k in names(par)) { pn <- sub("^tv", "", k); if (pn %in% mg_params(m)$name) m <- mg_set_par(m, pn, value = signif(par[[k]], 4)) }
  meth <- if (isTRUE(C$eta)) "Laplacian" else "Naive-Pooled"
  status(sprintf("3. the categorical model (multi), %s, from the logit estimates", meth))
  ea <- sub("method=[^ ]+", paste0("method=", meth), A$estargs)
  l <- mg_pml(m); l[1] <- sub("^\\s*[A-Za-z_][A-Za-z0-9_]*\\s*\\(", "test(", l[1])
  mg_auto_seq_on(A, m, pk_o, mstr, data_file, rd)       # sequential: stage 1 = the PK alone
  fin <- tryCatch(fm2_fit(list(mdir = rd), "auto_cat", l, mstr, "Automatic categorical route: multi(), initial values from the fit of the empirical logits",
                          data_file, ea, A$host, list(), list()), error = function(e) { cat("   fit error:", conditionMessage(e), "\n"); NULL })
  if (is.null(fin)) { status("STOPPED: the categorical fit failed (see the log)"); return(invisible(NULL)) }
  fin$model <- m; fin$fit_dir <- normalizePath(fin$fit_dir, winslash = "/")
  file.copy(file.path(rd, "CATEGORY_MAP.csv"), fin$fit_dir, overwrite = TRUE)
  cat(sprintf("\n-2LL = %s (%s)\n", round(fin$ofv, 3), meth))
  th <- tryCatch(utils::read.csv(file.path(fin$fit_dir, "theta.csv"), check.names = FALSE), error = function(e) NULL)
  if (!is.null(th)) { cmp <- data.frame(Parameter = th$Parameter, `Logit fit (start)` = vapply(th$Parameter, function(p) if (is.null(par[[p]])) NA_real_ else signif(as.numeric(par[[p]]), 4), 0),
                                       `Categorical model` = signif(num(th$Estimate), 4), check.names = FALSE)
    cat("\nInitial values (fit of the logits) and the estimates of the categorical model:\n"); print(cmp, row.names = FALSE)
    utils::write.csv(cmp, file.path(rd, "auto_logit_vs_categorical.csv"), row.names = FALSE) }
  # ---- 4. VPC (asked once the model is fitted, when the box is ticked)
  status("4. categorical VPC")
  G <- list(vpc = TRUE, vpc_by = st, nrep = 200L)
  if (isTRUE(A$ask_final)) {
    scols <- Filter(function(n) { x <- dfit[[n]]; ok <- !is.na(x); any(ok) && length(unique(x[ok])) %in% 2:12 &&
      all(tapply(as.character(x[ok]), dfit[[A$idcol]][ok], function(v) length(unique(v))) == 1) }, setdiff(names(dfit), c(A$idcol, A$tcol, C$col)))
    hr("MODEL FITTED - choose the VPC")
    cat("Columns that can stratify (one value per subject, 2 - 12 values):", if (length(scols)) paste(scols, collapse = ", ") else "none", "\n")
    old_a <- options(pkwf.auto = FALSE)
    G <- tryCatch({ v <- ask_choice("Categorical VPC (observed fraction of each level vs simulated):", c("VPC", "No VPC"), "VPC")
      vb <- if (v == "VPC") ask_names("  Stratify the VPC by (comma-separated, blank = none)", paste(st, collapse = ", "), allowed = scols) else character(0)
      nr <- if (v == "VPC") as.integer(ask_number("  VPC replicates", 200, integer = TRUE, min = 20, max = 2000)) else 200L
      list(vpc = v == "VPC", vpc_by = vb, nrep = nr) }, error = function(e) { cat("   (question not answered - the defaults are used)\n"); G })
    options(old_a) }
  fdir <- file.path(rd, "FINAL_MODEL"); dir.create(fdir, showWarnings = FALSE)
  fin$par_file <- tryCatch(fm_param_table(fin$fit_dir, fdir), error = function(e) NULL)
  if (isTRUE(G$vpc)) fin$vpc_dir <- tryCatch(fm_vpc(fin, dfit, A$idcol, A$tcol, G$vpc_by, A$host, "Linear", label = "categorical model (automatic route)", nrep = G$nrep),
                                             error = function(e) { cat("VPC error:", conditionMessage(e), "\n"); NULL })
  try(fm_finalize(fdir, fin))
  for (x in c(fin$mmdl, fin$mdl, data_file, file.path(rd, "CATEGORY_MAP.csv"), file.path(ldir, c("logit_fit.png", "logit_fit_estimates.csv")), file.path(rd, "auto_logit_vs_categorical.csv")))
    if (!is.null(x) && file.exists(x)) file.copy(x, fdir, overwrite = TRUE)
  lad <- mg_df(Step = 1L, Model = sprintf("categorical %s (%s)", o, names(MG_CAT_EFF)[match(eff, MG_CAT_EFF)] %||% eff), `Compared with` = "", Test = "initial values from the fit of the logits",
               NPar = fin$npar, `-2LL` = round(fin$ofv, 3), dOFV = NA, df = NA, p = NA, RetCode = fin$ret, Decision = "final model", Fit = basename(fin$fit_dir))
  names(lad) <- c("Step", "Model", "Compared with", "Test", "NPar", "-2LL", "dOFV", "df", "p", "RetCode", "Decision", "Fit")
  utils::write.csv(lad, file.path(rd, "auto_structural_models.csv"), row.names = FALSE)
  RES <- list(ladder = lad, screen = NULL, base = fin$fit_dir, base_label = lad$Model, final = fin$fit_dir, kept = character(0), strata = G$vpc_by,
              ref = list(), final_dir = normalizePath(fdir, winslash = "/"), scm_dir = NULL, t = Sys.time(), what = "cat")
  saveRDS(RES, file.path(rd, "auto_result.rds"))
  status("5. report (Word + HTML)")
  rep <- tryCatch(mg_auto_report(A, RES), error = function(e) { cat("REPORT ERROR:", conditionMessage(e), "\n"); NULL })
  if (!is.null(rep)) { RES$report <- rep; saveRDS(RES, file.path(rd, "auto_result.rds")) }
  try(writeLines(c(sprintf("AUTOMATIC CATEGORICAL RUN %s - finished %s", basename(rd), format(Sys.time(), "%Y-%m-%d %H:%M")), "",
    "ALL the results of this run are in this folder:", paste0("  ", normalizePath(rd, winslash = "\\")), "",
    "REPORT (Word + HTML):", if (!is.null(rep)) paste0("  ", normalizePath(c(rep$docx, rep$html), winslash = "\\")) else "  (not made: see the log in tab 3)", "",
    "FINAL MODEL:", paste0("  ", normalizePath(fdir, winslash = "\\")), "",
    "  LOGIT_FIT\\logit_fit.png            step 2: empirical logits and the fitted approximate continuous model",
    "  LOGIT_FIT\\logit_fit_estimates.csv  step 2: starting values and estimates",
    "  auto_logit_vs_categorical.csv       the initial values (logit fit) next to the estimates of the categorical model",
    "  CATEGORY_MAP.csv                    data level -> code of the model (0, 1, 2 ...)",
    "  fitmodel_auto_cat*                  the categorical fit;  VPC_*: the categorical VPC"), file.path(rd, "READ_ME_RESULTS.txt")), silent = TRUE)
  status(if (!is.null(rep)) paste("DONE - report:", rep$docx) else "DONE (no report: see the log)")
  hr("AUTOMATIC CATEGORICAL ROUTE - DONE"); cat("FINAL folder:", fdir, "\n")
  invisible(RES)
}
#<<< QC piece G08
