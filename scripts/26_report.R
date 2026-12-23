###############################################################################################
#  QC STEP 26 - Report of the analysis
#
#  Does:      Collects every fit of the project, writes the model development table and the
#             report (Word, HTML). The end of the file is the app screen.
#  Input:     The fit folders of the project
#  Output:    Report, model development table
#  Check:     The numbers of the report against the fit folders
#
#  Source:    06_shiny_app/pk_report.R (copied word for word; do not edit here)
#
#  Functions: pkr_or, pkr_num, pkr_rd, pkr_f, pkr_p, pkr_pp, pkr_roots, pkr_root_stats,
#             pkr_remember_root, pkr_mmdl_parts, pkr_omega, pkr_read_fit, pkr_scan,
#             pkr_covs_of, pkr_eff_label, pkr_effects, pkr_struct_pars, pkr_nblocks,
#             pkr_nested, pkr_change, pkr_table, pkr_step3_final, pkr_mark_step3_final,
#             pkr_auto_ref, pkr_recompute, pkr_scm_logs, pkr_scm_audit, pkr_outputs,
#             pkr_par_table, pkr_om_table, pkr_data_summary, pkr_flow_plot, pkr_doc_role,
#             pkr_doc_read, pkr_doc_section, pkr_doc_fields, pkr_report, pkr_ui,
#             pkr_server, pkr_render_docx, pkr_render_html
###############################################################################################

#>>> QC whole file
###############################################################################
#  pk_report.R - FDA-style POPULATION PK REPORT of a model development (Word + HTML)
#
#  Works on the runs of ANY route of the PK workflow:
#    - Model builder runs     : PK_workflow/projects/<project>/runs/<model>/fitmodel_<model>_NN
#    - step 3 step by step    : <dataset folder>/models_<dataset>_NN/fitmodel_<model>_NN
#    - covariate searches     : scm_log.csv (+ fitmodel_scm_* folders)
#  A fit folder = a folder fitmodel_* with Overall.csv + theta.csv (NLME engine output).
#
#  1) pkr_scan(roots)              -> every fit (estimates, -2LL, AIC, model code, dataset, ...)
#  2) pkr_table(fits)              -> the MODEL DEVELOPMENT table: one row per run, its reference model
#                                     (the model it was made from: "##Based on:" of the .mmdl, else the
#                                     latest earlier model nested in it), dOFV, df, p-value, AIC, the
#                                     change in words and the decision. Editable in the app (Report tab).
#  3) pkr_report(tab, fits, meta)  -> REPORT_<date>/ <title>.docx + .html (+ figures/, tables csv)
#     Sections (FDA guidance "Population Pharmacokinetics", 2022): synopsis, introduction, objectives,
#     data, methods, results (development history, base model, covariate analysis, final model, VPC),
#     discussion / conclusions, appendices (traceability: every run, its files + MD5 checksums, model code).
#
#  Needs: officer + flextable (Word, no pandoc needed), ggplot2, base64enc (HTML with embedded figures).
###############################################################################

if (!exists("%||%", mode = "function")) `%||%` <- function(a, b) if (is.null(a)) b else a
PKR_HOME <- if (exists("pkwf_root", mode = "function")) pkwf_root() else file.path(normalizePath("~", winslash = "/", mustWork = FALSE), "PK_workflow")
pkr_or  <- function(a, b) if (is.null(a) || !length(a) || (length(a) == 1L && is.na(a))) b else a
pkr_num <- function(x) suppressWarnings(as.numeric(as.character(x)))
pkr_rd  <- function(d, f) { p <- file.path(d, f); if (!file.exists(p)) return(NULL)
  tryCatch(utils::read.csv(p, check.names = FALSE, stringsAsFactors = FALSE), error = function(e) NULL) }
pkr_f   <- function(x, d = 4) { x <- pkr_num(x); ifelse(is.finite(x), format(signif(x, d), scientific = FALSE, trim = TRUE, drop0trailing = TRUE), "") }
pkr_p   <- function(p) ifelse(is.finite(p), ifelse(p < 0.001, "<0.001", format(round(p, 3), nsmall = 3)), "")
pkr_pp  <- function(p) ifelse(is.finite(p) & p < 0.001, "p < 0.001", paste("p =", pkr_p(p)))      # in sentences

# folders the Report tab offers: the builder runs + every models folder step 3 made (report_folders.txt)
pkr_roots <- function() {
  r <- c(if (exists("MB_RUNS")) MB_RUNS else file.path(PKR_HOME, "builder_runs"),
         if (file.exists(file.path(PKR_HOME, "report_folders.txt"))) readLines(file.path(PKR_HOME, "report_folders.txt"), warn = FALSE))
  r <- unique(normalizePath(r[nzchar(r) & dir.exists(r)], winslash = "/")); r
}
# fits under a folder (the rule of pkr_scan) and when the newest was written: the Report tab shows the folder WITH fits first
pkr_root_stats <- function(r) {
  dd <- if (dir.exists(r)) c(r, list.dirs(r, recursive = TRUE, full.names = TRUE)) else character(0)
  dd <- dd[grepl("^fitmodel_", basename(dd)) & file.exists(file.path(dd, "Overall.csv")) & file.exists(file.path(dd, "theta.csv"))]
  list(n = length(dd), time = if (length(dd)) max(file.mtime(file.path(dd, "Overall.csv"))) else as.POSIXct(NA)) }
# a folder pasted by hand that has fits: kept in the project's list, so it is offered the next time
pkr_remember_root <- function(r) {
  r <- normalizePath(r, winslash = "/", mustWork = FALSE); if (r %in% pkr_roots()) return(invisible(FALSE))
  cat(r, "\n", sep = "", file = file.path(PKR_HOME, "report_folders.txt"), append = TRUE); invisible(TRUE) }

# ---- the parts of a .mmdl: ##Description, ##Based on, ##DATA, ##MAP (may span lines), ##MODEL, ##ESTARGS
pkr_mmdl_parts <- function(l) {
  hd <- grep("^##", l)
  blk <- function(tag) { i <- grep(paste0("^##", tag), l)[1]; if (is.na(i)) return(character(0))
    nx <- hd[hd > i][1]; if (is.na(nx)) nx <- length(l) + 1L
    c(trimws(sub(paste0("^##", tag, ":?"), "", l[i])), if (nx > i + 1L) l[(i + 1L):(nx - 1L)]) }
  one <- function(tag) { b <- blk(tag); if (length(b)) trimws(b[1]) else "" }
  mp <- trimws(paste(blk("MAP"), collapse = " ")); tok <- strsplit(mp, "\\s+")[[1]]; tok <- tok[grepl("=", tok)]
  map <- stats::setNames(sub("^[^=]*=", "", tok), sub("=.*$", "", tok))
  mod <- blk("MODEL"); if (length(mod)) mod <- mod[-1]
  while (length(mod) && !nzchar(trimws(mod[length(mod)]))) mod <- mod[-length(mod)]
  est <- trimws(paste(blk("ESTARGS"), collapse = " "))
  list(desc = one("Description"), based = one("Based on"), data = one("DATA"), map = map, model = mod, estargs = est, author = one("Author"))
}

# omega.csv -> variances, matrix (with covariances), shrinkage
pkr_omega <- function(om) {
  if (is.null(om) || !"Label" %in% names(om)) return(NULL)
  etas <- setdiff(names(om), c("Scenario", "Label")); i0 <- which(om$Label == "Omega")[1]
  rows <- if (is.na(i0)) seq_len(nrow(om)) else seq(i0 + 1L, length.out = length(etas))
  blk <- om[rows[rows <= nrow(om)], , drop = FALSE]; blk <- blk[blk$Label %in% etas, , drop = FALSE]
  if (!nrow(blk)) return(NULL)
  mat <- matrix(0, length(etas), length(etas), dimnames = list(etas, etas))
  for (r in seq_len(nrow(blk))) for (cc in etas) { v <- pkr_num(blk[r, cc]); if (is.finite(v)) mat[blk$Label[r], cc] <- v }
  z <- mat == 0; mat[z] <- t(mat)[z]
  ish <- which(om$Label == "Shrinkage")[1]
  shr <- stats::setNames(if (!is.na(ish)) pkr_num(unlist(om[ish, etas])) else rep(NA_real_, length(etas)), etas)
  list(var = diag(mat), mat = mat, shr = shr)
}

# one fit folder -> everything the report needs
pkr_read_fit <- function(d) {
  ov <- pkr_rd(d, "Overall.csv"); th <- pkr_rd(d, "theta.csv"); if (is.null(ov) || is.null(th)) return(NULL)
  name <- sub("_[0-9]+$", "", sub("^fitmodel_", "", basename(d)))
  mf <- c(file.path(d, "fitted_model.mmdl"), file.path(dirname(d), paste0(name, ".mmdl"))); mf <- mf[file.exists(mf)][1]
  P <- pkr_mmdl_parts(if (!is.na(mf)) readLines(mf, warn = FALSE) else character(0))
  if (!length(P$model) && file.exists(file.path(d, "test.mdl"))) P$model <- readLines(file.path(d, "test.mdl"), warn = FALSE)
  b <- sub("\\.mdl$", "", strsplit(paste0(P$based, " "), "\\s+")[[1]][1]); if (identical(b, name) || is.na(b)) b <- ""
  g <- function(k) if (k %in% names(ov)) pkr_num(ov[[k]][1]) else NA_real_
  se <- pkr_num(th$Stderr); est <- pkr_num(th$Estimate)
  thet <- data.frame(Parameter = th$Parameter, Estimate = est, SE = se,
                     RSE = abs(if ("CV%" %in% names(th)) pkr_num(th[["CV%"]]) else 100 * se / est), stringsAsFactors = FALSE)
  # data file of the fit: next to the model of the run (bare name) or as written
  dfile <- if (nzchar(P$data)) { cand <- c(P$data, file.path(dirname(d), basename(P$data)), file.path(d, basename(P$data)))
    cand <- cand[file.exists(cand)]; if (length(cand)) normalizePath(cand[1], winslash = "/") else P$data } else ""
  list(dir = normalizePath(d, winslash = "/"), name = name, time = file.info(file.path(d, "Overall.csv"))$mtime,
       scm = grepl("^fitmodel_scm_", basename(d)), ofv = g("-2LL"), aic = g("AIC"), bic = g("BIC"), npar = g("nParm"),
       nobs = g("nObs"), nsub = g("nSub"), ret = g("RetCode"), cond = g("Condition"), epsshr = g("EpsShrinkage"),
       theta = thet, omega = pkr_omega(pkr_rd(d, "omega.csv")), omse = pkr_omega(pkr_rd(d, "omega_stderr.csv")),
       P = P, mfile = if (is.na(mf)) "" else normalizePath(mf, winslash = "/"), based = b, data = dfile)
}

# every fit under the folders, oldest first
pkr_scan <- function(roots) {
  roots <- roots[dir.exists(roots)]; if (!length(roots)) return(list())
  dd <- unique(unlist(lapply(roots, function(r) c(r, list.dirs(r, recursive = TRUE, full.names = TRUE)))))
  dd <- dd[grepl("^fitmodel_", basename(dd)) & file.exists(file.path(dd, "Overall.csv")) & file.exists(file.path(dd, "theta.csv"))]
  fits <- Filter(Negate(is.null), lapply(dd, function(d) tryCatch(pkr_read_fit(d), error = function(e) NULL)))
  if (!length(fits)) return(list())
  fits[order(vapply(fits, function(f) as.numeric(f$time), 0))]
}

# ---- structure of a model in words
pkr_covs_of <- function(f) { m <- f$P$model
  x <- unlist(regmatches(m, gregexpr("f?covariate\\(([A-Za-z_][A-Za-z0-9_]*)", m)))
  unique(sub("^f?covariate\\(", "", x)) }
pkr_eff_label <- function(p, covs) {          # dCldWT -> "WT on Cl", dCldSEX1 -> "SEX (=1) on Cl"
  if (!grepl("^d", p)) return(NA_character_)
  for (cv in covs[order(-nchar(covs))]) { m <- regmatches(p, regexec(paste0("^d(.+)d", cv, "([A-Za-z0-9]*)$"), p))[[1]]
    if (length(m)) return(paste0(cv, if (nzchar(m[3])) paste0(" (=", m[3], ")") else "", " on ", m[2])) }
  NA_character_ }
pkr_effects <- function(f) { covs <- pkr_covs_of(f); l <- vapply(f$theta$Parameter, pkr_eff_label, "", covs = covs)
  stats::setNames(l[!is.na(l)], f$theta$Parameter[!is.na(l)]) }
pkr_struct_pars <- function(f) { e <- names(pkr_effects(f)); p <- setdiff(f$theta$Parameter, e); sub("^tv", "", p) }
pkr_nblocks <- function(f) { if (is.null(f$omega)) return(0L); m <- f$omega$mat; sum(abs(m[lower.tri(m)]) > 0) }
# is model a nested in model b? (every theta of a in b, and more parameters)
pkr_nested <- function(a, b) all(a$theta$Parameter %in% b$theta$Parameter) && is.finite(a$npar) && is.finite(b$npar) && b$npar > a$npar
pkr_change <- function(ref, f) {
  if (is.null(ref)) return(paste0("Starting model: ", paste(pkr_struct_pars(f), collapse = ", ")))
  ea <- pkr_effects(ref); eb <- pkr_effects(f)
  sa <- pkr_struct_pars(ref); sb <- pkr_struct_pars(f)
  na <- names(pkr_or(ref$omega$var, c())); nb <- names(pkr_or(f$omega$var, c()))
  out <- c(if (length(setdiff(sb, sa))) paste("added", paste(setdiff(sb, sa), collapse = ", ")),
           if (length(setdiff(sa, sb))) paste("removed", paste(setdiff(sa, sb), collapse = ", ")),
           if (length(setdiff(eb, ea))) paste("covariate effect(s)", paste(setdiff(eb, ea), collapse = ", ")),
           if (length(setdiff(ea, eb))) paste("removed covariate effect(s)", paste(setdiff(ea, eb), collapse = ", ")),
           if (length(setdiff(nb, na))) paste("random effect(s) on", paste(sub("^n", "", setdiff(nb, na)), collapse = ", ")),
           if (length(setdiff(na, nb))) paste("no random effect on", paste(sub("^n", "", setdiff(na, nb)), collapse = ", ")),
           if (pkr_nblocks(f) != pkr_nblocks(ref)) sprintf("omega covariances %d -> %d", pkr_nblocks(ref), pkr_nblocks(f)))
  if (!length(out)) out <- if (isTRUE(abs(f$ofv - ref$ofv) < 1e-3)) "same model (re-run)" else "same parameters: new initial values / settings"
  paste0(toupper(substr(out[1], 1, 1)), substr(out[1], 2, nchar(out[1])), if (length(out) > 1) paste0("; ", paste(out[-1], collapse = "; ")) else "")
}

# ---- the MODEL DEVELOPMENT table
#   Include: TRUE for the newest fit of every model name (covariate-search fits are reported in their own table)
#   Reference: the run it was made from (##Based on:), else the latest earlier included run nested in it, else the previous run
pkr_table <- function(fits, alpha = 0.05) {
  if (!length(fits)) return(NULL)
  nm <- vapply(fits, `[[`, "", "name"); scm <- vapply(fits, `[[`, FALSE, "scm")
  newest <- !duplicated(nm, fromLast = TRUE)
  tab <- data.frame(Run = seq_along(fits), Include = newest & !scm, Model = nm,
                    Fit = vapply(fits, function(f) basename(f$dir), ""), Date = format(as.POSIXct(vapply(fits, function(f) as.numeric(f$time), 0), origin = "1970-01-01"), "%Y-%m-%d %H:%M"),
                    Reference = NA_integer_, Change = "", NPar = vapply(fits, `[[`, 0, "npar"), OFV = vapply(fits, `[[`, 0, "ofv"),
                    dOFV = NA_real_, df = NA_integer_, p = NA_real_, AIC = vapply(fits, `[[`, 0, "aic"), BIC = vapply(fits, `[[`, 0, "bic"),
                    Cond = vapply(fits, `[[`, 0, "cond"), RetCode = vapply(fits, `[[`, 0, "ret"), Decision = "", Role = "", Comment = "",
                    stringsAsFactors = FALSE)
  tab$Reference <- pkr_auto_ref(tab, fits)
  inc <- which(tab$Include)
  if (length(inc)) {
    eff <- vapply(fits, function(f) length(pkr_effects(f)) > 0, FALSE)
    tab$Role[inc[length(inc)]] <- "Final"
    b <- inc[!eff[inc]]; b <- b[b != inc[length(inc)]]
    if (length(b) && any(eff[inc])) tab$Role[b[length(b)]] <- "Base"
  }
  pkr_recompute(tab, fits, alpha)
}

# ---- the final model chosen by step 3: FINAL_MODEL* or FINAL_COVARIATE_MODEL*/README_FINAL.txt says "from the fit folder : <path>" (newest README wins)
pkr_step3_final <- function(root) {
  rd <- if (dir.exists(root)) list.files(root, "^README_FINAL\\.txt$", recursive = TRUE, full.names = TRUE) else character(0)
  rd <- rd[grepl("^FINAL_(MODEL|COVARIATE_MODEL)", basename(dirname(rd)))]; if (!length(rd)) return(NA_character_)   # FINAL_COVARIATE_MODEL too (after a covariate search)
  l <- readLines(rd[which.max(file.mtime(rd))], warn = FALSE); l <- grep("from the fit folder", l, value = TRUE)
  if (!length(l)) return(NA_character_)
  normalizePath(trimws(sub("^.*from the fit folder\\s*:\\s*", "", l[1])), winslash = "/", mustWork = FALSE) }
# marks that fit Final (and included); the Base is then the latest included run without covariates before it, if the final has some
pkr_mark_step3_final <- function(tab, fits, root, alpha = 0.05) {
  fd <- pkr_step3_final(root); if (is.na(fd)) return(tab)
  i <- which(normalizePath(vapply(fits, `[[`, "", "dir"), winslash = "/", mustWork = FALSE) == fd)
  if (!length(i)) return(tab); i <- i[length(i)]
  tab$Role[tab$Role == "Final"] <- ""; tab$Role[i] <- "Final"; tab$Include[i] <- TRUE
  if (length(pkr_effects(fits[[i]]))) {
    inc <- which(tab$Include); eff <- vapply(fits, function(f) length(pkr_effects(f)) > 0, FALSE)
    b <- inc[inc < i & !eff[inc]]
    if (length(b)) { tab$Role[tab$Role == "Base"] <- ""; tab$Role[b[length(b)]] <- "Base" }
  } else tab$Role[tab$Role == "Base"] <- ""      # no covariate: the base model is the final model
  pkr_recompute(tab, fits, alpha) }
pkr_auto_ref <- function(tab, fits) {
  vapply(seq_len(nrow(tab)), function(i) {
    if (!tab$Include[i]) return(NA_integer_)
    earlier <- which(tab$Include & seq_len(nrow(tab)) < i)
    b <- fits[[i]]$based
    if (nzchar(b)) { j <- earlier[tab$Model[earlier] == b]; if (length(j)) return(as.integer(j[length(j)])) }
    nst <- earlier[vapply(earlier, function(j) pkr_nested(fits[[j]], fits[[i]]), FALSE)]
    if (length(nst)) return(as.integer(nst[length(nst)]))
    if (length(earlier)) as.integer(earlier[length(earlier)]) else NA_integer_ }, 0L)
}
# dOFV, df, p, change and decision from the Reference column (call again after an edit)
pkr_recompute <- function(tab, fits, alpha = 0.05) {
  for (i in seq_len(nrow(tab))) {
    f <- fits[[i]]; r <- tab$Reference[i]; ref <- if (is.finite(r) && r >= 1 && r <= length(fits) && r != i) fits[[r]] else NULL
    tab$Change[i] <- pkr_change(ref, f)
    flags <- c(if (is.finite(f$ret) && f$ret > 3) sprintf("minimization problem (RetCode %d)", as.integer(f$ret)),
               if (is.finite(f$cond) && f$cond > 1000) sprintf("condition number %s > 1000", pkr_f(f$cond, 3)),
               { hi <- f$theta$Parameter[is.finite(f$theta$RSE) & f$theta$RSE > 50]; if (length(hi)) paste0("RSE > 50 %: ", paste(hi, collapse = ", ")) },
               if (all(!is.finite(f$theta$SE))) "no standard errors")
    if (is.null(ref)) { tab$dOFV[i] <- NA; tab$df[i] <- NA; tab$p[i] <- NA
      dec <- "Starting model"
    } else {
      d <- f$ofv - ref$ofv; tab$dOFV[i] <- d
      if (pkr_nested(ref, f)) { df <- as.integer(f$npar - ref$npar); tab$df[i] <- df
        p <- if (is.finite(d) && d < 0) stats::pchisq(-d, df, lower.tail = FALSE) else 1; tab$p[i] <- p
        dec <- if (p < alpha) sprintf("Accepted: significant drop in -2LL vs run %d (dOFV %s, df %d, %s < %s)", r, pkr_f(d, 4), df, pkr_pp(p), alpha)
               else sprintf("Rejected: not significant vs run %d (dOFV %s, df %d, %s; critical drop %s)", r, pkr_f(d, 4), df, pkr_pp(p), pkr_f(stats::qchisq(1 - alpha, df), 3))
      } else if (pkr_nested(f, ref)) { df <- as.integer(ref$npar - f$npar); tab$df[i] <- -df
        p <- if (is.finite(d) && d > 0) stats::pchisq(d, df, lower.tail = FALSE) else 1; tab$p[i] <- p
        dec <- if (p < alpha) sprintf("Rejected: the simpler model is significantly worse than run %d (dOFV +%s, df %d, %s)", r, pkr_f(d, 4), df, pkr_pp(p))
               else sprintf("Accepted: the simpler model is not significantly worse than run %d (dOFV %s, df %d, %s): parsimony", r, pkr_f(d, 4), df, pkr_pp(p))
      } else { tab$df[i] <- NA; tab$p[i] <- NA
        dec <- if (isTRUE(f$aic < ref$aic)) sprintf("Accepted: not nested in run %d, lower AIC (%s vs %s)", r, pkr_f(f$aic, 6), pkr_f(ref$aic, 6))
               else sprintf("Rejected: not nested in run %d, higher AIC (%s vs %s)", r, pkr_f(f$aic, 6), pkr_f(ref$aic, 6))
      }
    }
    tab$Decision[i] <- paste0(dec, if (length(flags)) paste0(" [", paste(flags, collapse = "; "), "]") else "")
  }
  tab
}

# ---- covariate searches (scm_log.csv) under the folders
pkr_scm_logs <- function(roots) {
  f <- unique(unlist(lapply(roots[dir.exists(roots)], function(r) list.files(r, "^scm_log\\.csv$", recursive = TRUE, full.names = TRUE))))
  lapply(f, function(x) list(file = normalizePath(x, winslash = "/"), time = file.info(x)$mtime,
                             log = tryCatch(utils::read.csv(x, check.names = FALSE, stringsAsFactors = FALSE), error = function(e) NULL)))
}

###############################################################################
#  AUDIT OF A COVARIATE SEARCH (scm_log.csv): does the trail prove what it says?
#
#  A stepwise search writes one row per fit. The rows look like a result, but a
#  row only means something if the fit behind it really estimated the relation
#  and the next step really started from the fit that was chosen. These checks
#  read the log, the fit folders it names and the spec / result of the search
#  (scm_spec.rds, scm_result.rds) and answer, one question at a time:
#
#   1  every candidate fit finished                   (a FAILED row = a decision made on fewer candidates)
#   2  every -2LL in the log is the one in its fit folder
#   3  no candidate fit ended with a minimization problem
#   4  every p-value matches its drop in -2LL and its df
#   5  every test had at least one parameter (df >= 1)
#   6  no -2LL moved the wrong way (a parameter added must not make -2LL worse)
#   7  every candidate changed the -2LL at all        (dOFV = 0 -> the relation was never estimated)
#   8  the chain is unbroken (each step started from the fit chosen in the step before)
#   9  every step tested every relation still outside the model
#  10  every decision follows the stated criterion, and the search stopped for the right reason
#  11  the relations always in the model (frozen) are named with their value, and whether that value is "no effect"
#  12  the final model holds exactly the relations the trail kept
#
#  Check 11 is the one that catches the classic mistake: a relation can be
#  switched OFF by freezing its effect, but "off" only means "no effect" when
#  the frozen value is 0. A weight effect frozen at 1 (volume) or 0.75
#  (clearance) is allometric scaling carried by every model of the search - a
#  fair thing to do, but it must be said, not hidden in the word "off".
###############################################################################
pkr_scm_audit <- function(s, afwd = NULL, abwd = NULL) {
  lg <- s$log; if (is.null(lg) || !nrow(lg) || !all(c("Direction", "Step", "Relation", "OFV", "dOFV") %in% names(lg))) return(NULL)
  d <- dirname(s$file)
  rds <- function(f) if (file.exists(file.path(d, f))) tryCatch(readRDS(file.path(d, f)), error = function(e) NULL) else NULL
  ps <- function(p) if (!is.finite(p)) "-" else format.pval(p, digits = 3)        # p-values in the findings, in words
  spec <- rds("scm_spec.rds"); resu <- rds("scm_result.rds")
  afwd <- pkr_num(pkr_or(afwd, pkr_or(spec$afwd, 0.05))); abwd <- pkr_num(pkr_or(abwd, pkr_or(spec$abwd, 0.01)))
  lg$OFV <- pkr_num(lg$OFV); lg$dOFV <- pkr_num(lg$dOFV); lg$df <- as.integer(pkr_num(lg$df))
  lg$p <- pkr_num(lg$p_value); lg$sel <- as.logical(lg$Selected) %in% TRUE
  lg$fwd <- tolower(trimws(lg$Direction)) == "forward"
  lg$Step <- as.integer(pkr_num(lg$Step))
  lg$parent <- ifelse(lg$fwd, lg$OFV + lg$dOFV, lg$OFV - lg$dOFV)       # the -2LL the step started from
  lg$failed <- !is.finite(lg$OFV) | toupper(trimws(pkr_or(lg$Fit, ""))) == "FAILED"
  nr <- nrow(lg); why <- rep("", nr)
  CK <- list(); FL <- function(i, txt) why[i] <<- ifelse(nzchar(why[i]), paste0(why[i], "; ", txt), txt)
  ck <- function(name, bad, ok_txt, bad_txt, level = "PROBLEM") {
    CK[[length(CK) + 1L]] <<- data.frame(Check = name, Result = if (!length(bad)) "pass" else level,
                                         Finding = if (!length(bad)) ok_txt else bad_txt, stringsAsFactors = FALSE) }
  rel_txt <- function(i, n = 6) { v <- sprintf("%s %s step %d", lg$Relation[i], ifelse(lg$fwd[i], "forward", "backward"), lg$Step[i])
    paste(c(utils::head(v, n), if (length(v) > n) sprintf("and %d more", length(v) - n)), collapse = ", ") }

  # 1 every candidate fit finished
  b <- which(lg$failed); FL(b, "the fit did not finish")
  ck("Every candidate fit finished", b, sprintf("All %d candidate fits finished.", nr),
     sprintf("%d of %d candidate fits did not finish (%s). The step was decided on fewer candidates than the table suggests: either fit them again or say in the report that they failed.", length(b), nr, rel_txt(b)))

  # 2 the -2LL of the log is the -2LL in the fit folder it names
  ff <- ifelse(lg$failed, NA_character_, file.path(d, pkr_or(lg$Fit, "")))
  got <- rep(NA_real_, nr); ret <- rep(NA_real_, nr)
  for (i in which(!is.na(ff) & dir.exists(ifelse(is.na(ff), ".", ff)))) { ov <- pkr_rd(ff[i], "Overall.csv")
    if (!is.null(ov)) { if ("-2LL" %in% names(ov)) got[i] <- pkr_num(ov[["-2LL"]][1]); if ("RetCode" %in% names(ov)) ret[i] <- pkr_num(ov$RetCode[1]) } }
  seen <- which(is.finite(got)); b <- seen[abs(got[seen] - lg$OFV[seen]) > 0.01]; FL(b, "the -2LL differs from the fit folder")
  ck("Every -2LL in the log is the one in its fit folder", b,
     if (!length(seen)) "The fit folders are no longer beside the log, so the numbers could not be traced back (the log itself is consistent)."
     else sprintf("All %d -2LL values that could be traced come from the fit folder named beside them.", length(seen)),
     sprintf("%d row(s) report a -2LL the fit folder does not hold (%s). The log and the fits no longer belong to each other: rerun the search before using it.", length(b), rel_txt(b)))

  # 3 the candidate fits minimized successfully
  b <- which(is.finite(ret) & ret > 3); FL(b, sprintf("RetCode %s", pkr_f(ret, 2))[b])
  ck("No candidate fit ended with a minimization problem", b,
     if (!any(is.finite(ret))) "No return codes could be read (the fit folders are no longer beside the log)." else "Every candidate fit that could be read minimized successfully.",
     sprintf("%d candidate fit(s) ended with a minimization problem (%s). A -2LL from a fit that did not minimize cannot carry a p-value.", length(b), rel_txt(b)))

  # 4 the p-value matches the drop in -2LL and the df
  cmp <- which(is.finite(lg$p) & lg$p > 0 & lg$p < 1 & is.finite(lg$df) & lg$df >= 1 & is.finite(lg$dOFV) & lg$dOFV > 0)
  imp <- rep(NA_real_, nr); if (length(cmp)) imp[cmp] <- stats::qchisq(1 - lg$p[cmp], lg$df[cmp])
  b <- cmp[abs(imp[cmp] - lg$dOFV[cmp]) > 0.05 + 0.005 * abs(lg$dOFV[cmp])]; FL(b, "the p-value does not match dOFV and df")
  ck("Every p-value matches its drop in -2LL and its df", b,
     sprintf("All %d p-values are the chi-square p-value of the drop in -2LL with that df.", length(cmp)),
     sprintf("%d p-value(s) do not follow from the drop in -2LL and the df beside them (%s). The test was not the one the table claims.", length(b), rel_txt(b)))

  # 5 every test had a parameter
  b <- which(!is.finite(lg$df) | lg$df < 1); FL(b, "df < 1: nothing was added or removed")
  ck("Every test added or removed at least one parameter", b, "Every row tests at least one parameter (df >= 1).",
     sprintf("%d row(s) have no parameter to test (df = 0 or empty): %s. A likelihood ratio test with df = 0 has no meaning.", length(b), rel_txt(b)))

  # 6 nothing moved the wrong way
  b <- which(is.finite(lg$dOFV) & lg$dOFV < -0.001); FL(b, "the -2LL moved the wrong way")
  ck("No -2LL moved the wrong way", b,
     "Adding a relation never made -2LL worse, and removing one never made it better.",
     sprintf("%d row(s) moved the wrong way (%s): adding a parameter cannot raise -2LL, and removing one cannot lower it, at the same optimum. Those fits stopped somewhere else; refit them from the estimates of the parent model.", length(b), rel_txt(b)))

  # 7 the -2LL moved at all
  b <- which(!lg$failed & is.finite(lg$dOFV) & abs(lg$dOFV) <= 0.001); FL(b, "the -2LL did not move at all")
  ck("Every candidate changed the -2LL", b, "Every candidate fit gave a -2LL of its own.",
     sprintf("%d candidate(s) returned exactly the -2LL of the model they were compared with (%s). Either the relation was never estimated (the fit ran the same model) or the covariate has no value in the data; check the fit before reporting a p-value for it.", length(b), rel_txt(b)), "look")

  # 8 the chain of steps is unbroken
  key <- sprintf("%s step %d", ifelse(lg$fwd, "forward", "backward"), lg$Step); bad8 <- character(0)
  for (k in unique(key)) { i <- which(key == k & is.finite(lg$parent))
    if (length(i) > 1 && diff(range(lg$parent[i])) > 0.011) { bad8 <- c(bad8, sprintf("%s (%s)", k, paste(pkr_f(range(lg$parent[i]), 7), collapse = " ... "))); FL(i, "the step has no single starting -2LL") } }
  prev <- NA_real_
  for (k in unique(key)) { i <- which(key == k); st <- stats::median(lg$parent[i], na.rm = TRUE)
    if (is.finite(prev) && is.finite(st) && abs(st - prev) > 0.011) { bad8 <- c(bad8, sprintf("%s starts from %s, but the step before chose %s", k, pkr_f(st, 7), pkr_f(prev, 7))); FL(i, "does not start from the fit chosen before") }
    sl <- i[lg$sel[i]]; prev <- if (length(sl)) lg$OFV[sl[1]] else st }
  if (is.finite(pkr_or(resu$base_ofv, NA))) { i1 <- which(key == unique(key)[1]); st <- stats::median(lg$parent[i1], na.rm = TRUE)
    if (is.finite(st) && abs(st - resu$base_ofv) > 0.011) bad8 <- c(bad8, sprintf("the first step starts from %s, but the base model fit has %s", pkr_f(st, 7), pkr_f(resu$base_ofv, 7))) }
  ck("The chain of steps is unbroken", bad8,
     "Every step starts from the -2LL of the fit chosen in the step before, and the first step starts from the base model.",
     paste0("The trail breaks: ", paste(bad8, collapse = "; "), ". A step that does not start from the model chosen before it tests something else than the table says."))

  # 9 every step tested every relation still outside the model
  allrel <- if (!is.null(spec$cands) && nrow(spec$cands)) unique(paste0(spec$cands$par, "-", spec$cands$cov)) else unique(lg$Relation[lg$fwd])
  taken <- lg$Relation[lg$fwd & lg$sel][order(lg$Step[lg$fwd & lg$sel])]
  bad9 <- character(0)
  for (k in sort(unique(lg$Step[lg$fwd]))) { miss <- setdiff(setdiff(allrel, utils::head(taken, k - 1L)), lg$Relation[lg$fwd & lg$Step == k])
    if (length(miss)) bad9 <- c(bad9, sprintf("forward step %d did not test %s", k, paste(miss, collapse = ", "))) }
  ck("Every forward step tested every relation still outside the model", bad9,
     sprintf("All %d candidate relations were tested in every forward step until they entered the model.", length(allrel)),
     paste0(paste(bad9, collapse = "; "), ". A relation left out of a step cannot be reported as rejected."))

  # 10 the decisions follow the stated criterion
  bad10 <- character(0); near <- character(0)
  for (k in unique(key)) { i <- which(key == k); f1 <- all(lg$fwd[i]); a <- if (f1) afwd else abwd
    pv <- lg$p[i]; pv[!is.finite(pv)] <- if (f1) Inf else -Inf
    sl <- i[lg$sel[i]]
    if (length(sl) > 1) { bad10 <- c(bad10, sprintf("%s marks %d relations as chosen", k, length(sl))); FL(sl, "more than one relation chosen in the step") }
    if (length(sl) == 1) { j <- match(sl, i)
      if (f1 && !(is.finite(lg$p[sl]) && lg$p[sl] < a)) { bad10 <- c(bad10, sprintf("forward step %d included %s at p = %s, not below %s", lg$Step[sl], lg$Relation[sl], ps(lg$p[sl]), a)); FL(sl, "included although p is not below the criterion") }
      if (!f1 && !(is.finite(lg$p[sl]) && lg$p[sl] > a)) { bad10 <- c(bad10, sprintf("backward step %d removed %s at p = %s, not above %s", lg$Step[sl], lg$Relation[sl], ps(lg$p[sl]), a)); FL(sl, "removed although p is not above the criterion") }
      if (f1 && pv[j] > min(pv) + 1e-12) { bad10 <- c(bad10, sprintf("forward step %d included %s (p = %s) while %s had the smaller p-value (%s)", lg$Step[sl], lg$Relation[sl], ps(lg$p[sl]), lg$Relation[i[which.min(pv)]], ps(min(pv)))); FL(sl, "not the most significant relation of the step") }
      if (!f1 && pv[j] < max(pv) - 1e-12) { bad10 <- c(bad10, sprintf("backward step %d removed %s (p = %s) while %s was the least significant (%s)", lg$Step[sl], lg$Relation[sl], ps(lg$p[sl]), lg$Relation[i[which.max(pv)]], ps(max(pv)))); FL(sl, "not the least significant relation of the step") }
      if (is.finite(lg$p[sl]) && ((f1 && lg$p[sl] > 0.8 * a) || (!f1 && lg$p[sl] < 1.25 * a))) near <- c(near, sprintf("%s %s at p = %s (criterion %s)", k, lg$Relation[sl], ps(lg$p[sl]), a))
    }
    if (!length(sl)) {      # the step chose nothing: it must be the last one of its direction, and nothing may meet the criterion
      last <- lg$Step[sl0 <- which(lg$fwd == f1)]; islast <- lg$Step[i[1]] == max(last)
      if (!islast) { bad10 <- c(bad10, sprintf("%s chose nothing although it is not the last step", k)); FL(i, "no relation chosen in a step that is not the last") }
      m <- if (f1) min(pv) else max(pv)
      if (islast && is.finite(m) && ((f1 && m < a) || (!f1 && m > a))) { bad10 <- c(bad10, sprintf("%s stopped although %s still meets the criterion (p = %s)", k, lg$Relation[i[if (f1) which.min(pv) else which.max(pv)]], ps(m))); FL(i[if (f1) which.min(pv) else which.max(pv)], "the search stopped although this relation meets the criterion") }
      if (islast && is.finite(m) && ((f1 && m < 1.25 * a) || (!f1 && m > 0.8 * a))) near <- c(near, sprintf("%s stopped with %s just outside the criterion (p = %s, criterion %s)", k, lg$Relation[i[if (f1) which.min(pv) else which.max(pv)]], ps(m), a)) } }
  ck(sprintf("Every decision follows the stated criterion (forward p < %s, backward p > %s)", afwd, abwd), bad10,
     "Every relation that entered or left the model is the one the criterion points at, and the search stopped when nothing met it any more.",
     paste0(paste(bad10, collapse = "; "), "."))
  ck("No decision sits on the edge of the criterion", near,
     "No decision was taken within 20 % of the criterion: no relation entered or left the model on a hair.",
     paste0("Decisions within 20 % of the criterion: ", paste(near, collapse = "; "), ". These are the relations a reviewer will ask about; say in the report what they are and what happens to the conclusions if they go the other way."), "look")

  # 11 relations that are always in the model (not tested) - and whether "off" really means no effect
  frz <- NULL
  if (!is.null(spec$m$covrel) && nrow(spec$m$covrel)) frz <- data.frame(Relation = paste0(spec$m$covrel$par, "-", spec$m$covrel$cov),
                                                                        Form = spec$m$covrel$form, stringsAsFactors = FALSE)
  mf <- list.files(d, "^scm_base\\.(mmdl|mdl)$", full.names = TRUE)
  fxz <- NULL
  if (length(mf)) { ml <- readLines(mf[1], warn = FALSE)
    mm <- regmatches(ml, regexec("fixef\\(\\s*(d[A-Za-z0-9_]+)\\(freeze\\)\\s*=\\s*c\\(\\s*,?\\s*([-0-9.eE+]+)", ml))
    mm <- Filter(function(x) length(x) == 3L, mm)
    if (length(mm)) fxz <- data.frame(Effect = vapply(mm, `[`, "", 2), Value = pkr_num(vapply(mm, `[`, "", 3)), stringsAsFactors = FALSE) }
  nonzero <- if (!is.null(fxz)) which(abs(fxz$Value) > 1e-9) else integer(0)
  ck("A relation held out of the search is held at \"no effect\"", if (length(nonzero)) seq_along(nonzero) else integer(0),
     if (is.null(fxz) && is.null(frz)) "No relation was held in the model: every relation of the search was estimated."
     else if (is.null(fxz)) sprintf("Always in the model, never tested: %s. Their effects were estimated, not frozen.", paste(frz$Relation, collapse = ", "))
     else "Every frozen covariate effect is frozen at 0, which is what \"not in the model\" means.",
     sprintf("Frozen at a value other than 0: %s. Those covariates still change the prediction of EVERY model in the search, including the one called the base model. That may be exactly what you want (an effect of 1 on a volume and 0.75 on a clearance is allometric scaling of body weight), but it is not \"no effect\": write it in the report as part of the base model, and do not let the table suggest it was tested.",
             paste(sprintf("%s = %s", fxz$Effect[nonzero], pkr_f(fxz$Value[nonzero], 4)), collapse = ", ")), "look")

  # 12 the final model holds exactly what the trail kept
  kept <- setdiff(lg$Relation[lg$fwd & lg$sel], lg$Relation[!lg$fwd & lg$sel])
  bad12 <- character(0)
  if (!is.null(resu$covrel)) { fin <- if (nrow(resu$covrel)) paste0(resu$covrel$par, "-", resu$covrel$cov) else character(0)
    frozen_rel <- if (!is.null(frz)) frz$Relation else character(0)
    extra <- setdiff(fin, c(kept, frozen_rel)); lost <- setdiff(kept, fin)
    if (length(extra)) bad12 <- c(bad12, sprintf("the final model carries %s, which the trail never kept", paste(extra, collapse = ", ")))
    if (length(lost)) bad12 <- c(bad12, sprintf("the trail kept %s, but the final model does not carry it", paste(lost, collapse = ", "))) }
  ck("The final model holds exactly the relations the trail kept", bad12,
     if (is.null(resu$covrel)) sprintf("The result of the search was not found beside the log; from the log itself the model kept: %s.", pkr_or(paste(kept, collapse = ", "), "no relation"))
     else sprintf("The final model carries exactly what the trail kept: %s.", pkr_or(paste(kept, collapse = ", "), "no relation")),
     paste0(paste(bad12, collapse = "; "), ". The model that was reported is not the model the trail leads to."))

  chk <- do.call(rbind, CK)
  rows <- lg[nzchar(why), c("Direction", "Step", "Relation", "OFV", "dOFV", "df", "p_value", "Selected", "Fit"), drop = FALSE]
  if (nrow(rows)) rows$Finding <- why[nzchar(why)]
  list(dir = d, file = s$file, time = s$time, afwd = afwd, abwd = abwd, n_fits = nr, kept = kept,
       checks = chk, rows = rows, frozen = fxz, always = frz,
       n_problem = sum(chk$Result == "PROBLEM"), n_look = sum(chk$Result == "look"),
       pass = !any(chk$Result == "PROBLEM"))
}

# ---- FINAL folder of a fit (README_FINAL.txt names its fit) -> GOF / VPC / estimates; else the GOF_ / VPC_ folders next to the fit
pkr_outputs <- function(f, roots) {
  fins <- unique(unlist(lapply(c(dirname(f$dir), roots), function(r) if (dir.exists(r)) list.files(r, "^README_FINAL\\.txt$", recursive = TRUE, full.names = TRUE))))
  fin <- NA_character_
  for (x in fins) { l <- readLines(x, warn = FALSE); l <- grep("from the fit folder", l, value = TRUE)
    if (length(l) && identical(tolower(normalizePath(trimws(sub("^.*from the fit folder\\s*:\\s*", "", l[1])), winslash = "/", mustWork = FALSE)), tolower(f$dir))) { fin <- dirname(x); break } }
  gof <- c(if (!is.na(fin)) file.path(fin, "GOF"), file.path(dirname(f$dir), paste0("GOF_", basename(f$dir)))); gof <- gof[dir.exists(gof)]
  vpc <- c(if (!is.na(fin)) file.path(fin, "VPC"), list.dirs(dirname(f$dir), recursive = FALSE)[grepl(paste0("^VPC_", basename(f$dir)), basename(list.dirs(dirname(f$dir), recursive = FALSE)))])
  vpc <- vpc[dir.exists(vpc)]
  pngs <- function(ds, pat) unique(c(character(0), unlist(lapply(ds, function(d) list.files(d, pat, full.names = TRUE)))))
  gp <- pngs(gof, "_panel\\.png$"); if (!length(gp)) gp <- utils::head(pngs(gof, "^GOF_.*\\.png$"), 6)
  # the ETA vs covariate plots: next to the fit (made by every run), else in the FINAL GOF folder
  ec <- pngs(c(file.path(dirname(f$dir), paste0("GOF_", basename(f$dir))), gof), "^ETA_vs_COV_.*\\.png$")
  ec <- ec[!duplicated(basename(ec))]
  vp <- pngs(vpc, "^VPC_.*\\.png$"); vp <- vp[!duplicated(basename(vp))]
  list(final = fin, gof = gp, etacov = ec, vpc = vp)
}

# ---- parameter tables of a fit
pkr_par_table <- function(f) {
  th <- f$theta; om <- f$omega; eff <- pkr_effects(f)
  bsv <- shr <- rep("", nrow(th))
  if (!is.null(om)) for (i in seq_len(nrow(th))) { e <- paste0("n", sub("^tv", "", th$Parameter[i]))
    if (e %in% names(om$var)) { bsv[i] <- pkr_f(100 * sqrt(exp(om$var[[e]]) - 1), 3); shr[i] <- pkr_f(100 * om$shr[[e]], 3) } }
  desc <- ifelse(th$Parameter %in% names(eff), paste("covariate effect:", eff[th$Parameter]),
          ifelse(grepl("Stdev$|Eps$|^sigma", th$Parameter), "residual error", ifelse(grepl("^tv", th$Parameter), "typical value", "")))
  data.frame(Parameter = th$Parameter, Description = desc, Estimate = pkr_f(th$Estimate, 4),
             `RSE (%)` = pkr_f(th$RSE, 3), `95% CI` = ifelse(is.finite(th$SE), paste0("[", pkr_f(th$Estimate - 1.96 * th$SE, 4), ", ", pkr_f(th$Estimate + 1.96 * th$SE, 4), "]"), ""),
             `BSV (CV%)` = bsv, `Shrinkage (%)` = shr, check.names = FALSE, stringsAsFactors = FALSE)
}
pkr_om_table <- function(f) {
  om <- f$omega; if (is.null(om)) return(NULL); e <- names(om$var); m <- om$mat
  se <- if (!is.null(f$omse)) diag(f$omse$mat)[e] else rep(NA_real_, length(e))
  out <- data.frame(Term = paste0("omega2(", e, ")"), Estimate = pkr_f(om$var, 4), `RSE (%)` = pkr_f(100 * se / om$var, 3),
                    `CV% / correlation` = pkr_f(100 * sqrt(exp(om$var) - 1), 3), `Shrinkage (%)` = pkr_f(100 * om$shr[e], 3), check.names = FALSE, stringsAsFactors = FALSE)
  for (i in seq_along(e)) for (j in seq_len(i - 1L)) if (abs(m[i, j]) > 0)
    out <- rbind(out, data.frame(Term = sprintf("cov(%s, %s)", e[i], e[j]), Estimate = pkr_f(m[i, j], 4), `RSE (%)` = "",
                                 `CV% / correlation` = paste0("r = ", pkr_f(m[i, j] / sqrt(m[i, i] * m[j, j]), 3)), `Shrinkage (%)` = "", check.names = FALSE))
  out
}

# ---- data summary (dataset of the final model)
pkr_data_summary <- function(f) {
  if (!nzchar(f$data) || !file.exists(f$data)) return(NULL)
  d <- tryCatch(utils::read.csv(f$data, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA", ".")), error = function(e) NULL)
  if (is.null(d)) return(NULL); if (grepl("^#", names(d)[1])) names(d)[1] <- sub("^#\\s*", "", names(d)[1])
  mp <- f$P$map; m <- f$P$model
  idc <- pkr_or(mp[["id"]], names(d)[1]); tc <- pkr_or(mp[["time"]], "TIME")
  # every response statement (continuous, time to event, count, categorical, LL): its column is not a subject variable
  obsn <- unique(sub("^(observe|event|count|multi|ordinal|LL)\\(\\s*([A-Za-z_][A-Za-z0-9_]*).*", "\\2", trimws(grep("^\\s*(observe|event|count|multi|ordinal|LL)\\(", m, value = TRUE))))
  dpn  <- unique(sub("^dosepoint\\(([A-Za-z_][A-Za-z0-9_]*).*", "\\1", trimws(grep("^\\s*dosepoint\\(", m, value = TRUE))))
  oc <- unique(unname(mp[intersect(obsn, names(mp))])); dc <- unique(unname(mp[intersect(dpn, names(mp))]))
  oc <- oc[oc %in% names(d)]; dc <- dc[dc %in% names(d)]
  mdv <- if ("MDV" %in% names(mp)) mp[["MDV"]] else if ("MDV" %in% names(d)) "MDV" else ""
  nobs <- sum(vapply(oc, function(cc) sum(is.finite(pkr_num(d[[cc]])) & (if (nzchar(mdv) && mdv %in% names(d)) pkr_num(d[[mdv]]) %in% c(0, NA) else TRUE)), 0))
  ndose <- sum(vapply(dc, function(cc) sum(is.finite(pkr_num(d[[cc]])) & pkr_num(d[[cc]]) > 0), 0))
  # subject-level variables (constant within subject), not structural
  skip <- c(idc, tc, oc, dc, mdv, unname(mp[names(mp) %in% c("Dur", "Rate", "ss", "addl", "ii")]))
  cand <- setdiff(names(d), skip)
  subj <- d[!duplicated(d[[idc]]), , drop = FALSE]
  const <- cand[vapply(cand, function(cc) all(tapply(d[[cc]], d[[idc]], function(v) length(unique(v[!is.na(v)])) <= 1)), FALSE)]
  rows <- list()
  for (cc in const) { v <- subj[[cc]]; vn <- pkr_num(v)
    if (sum(is.finite(vn)) == sum(!is.na(v)) && length(unique(vn[is.finite(vn)])) > 6)
      rows[[length(rows) + 1]] <- data.frame(Variable = cc, Category = "median [min - max]",
        Value = sprintf("%s [%s - %s]", pkr_f(stats::median(vn, na.rm = TRUE), 4), pkr_f(min(vn, na.rm = TRUE), 4), pkr_f(max(vn, na.rm = TRUE), 4)),
        N = sum(is.finite(vn)), stringsAsFactors = FALSE)
    else { tb <- table(v, useNA = "no"); if (!length(tb)) next          # empty on the first record of every subject
      rows[[length(rows) + 1]] <- data.frame(Variable = cc, Category = names(tb),
        Value = sprintf("%d (%s %%)", as.integer(tb), pkr_f(100 * as.integer(tb) / sum(tb), 3)), N = as.integer(tb), stringsAsFactors = FALSE) } }
  list(file = f$data, md5 = unname(tools::md5sum(f$data)), nsub = length(unique(d[[idc]])), nobs = nobs, ndose = ndose,
       obs = oc, dose = dc, idcol = idc, tcol = tc, demo = if (length(rows)) do.call(rbind, rows) else NULL, nrow = nrow(d), cols = names(d))
}

# ---- model development flow figure
pkr_flow_plot <- function(tab, file) {
  t <- tab[tab$Include, , drop = FALSE]; if (!nrow(t)) return(NULL)
  t$y <- rev(seq_len(nrow(t))); y_of <- stats::setNames(t$y, t$Run)
  t$status <- ifelse(t$Role == "Final", "Final model", ifelse(t$Role == "Base", "Base model",
              ifelse(grepl("^Accepted|^Starting", t$Decision), "Accepted", "Rejected")))
  t$lab <- sprintf("Run %d: %s\n-2LL %s   AIC %s", t$Run, t$Model, pkr_f(t$OFV, 6), pkr_f(t$AIC, 6))
  ed <- t[is.finite(t$Reference) & as.character(t$Reference) %in% names(y_of), , drop = FALSE]
  ed$y0 <- y_of[as.character(ed$Reference)]
  ed$elab <- ifelse(is.finite(ed$dOFV), paste0("dOFV ", pkr_f(ed$dOFV, 4), ifelse(is.finite(ed$p), paste0(", p ", pkr_p(ed$p)), "")), "")
  cols <- c(`Final model` = "#1b7837", `Base model` = "#2166ac", Accepted = "#a6dba0", Rejected = "#d9d9d9")
  p <- ggplot2::ggplot(t) +
    ggplot2::geom_curve(data = ed, ggplot2::aes(x = 0.55, y = y0, xend = 0.55, yend = y), curvature = -0.35, colour = "grey40",
                        arrow = ggplot2::arrow(length = ggplot2::unit(2.2, "mm"), type = "closed")) +
    ggplot2::geom_label(data = ed, ggplot2::aes(x = 0.75 + 0.06 * abs(y0 - y), y = (y0 + y) / 2, label = elab), size = 2.6, label.size = 0, fill = "white", colour = "grey25", hjust = 0) +
    ggplot2::geom_tile(ggplot2::aes(x = 0, y = y, fill = status), width = 1.05, height = 0.78, colour = "grey30") +
    ggplot2::geom_text(ggplot2::aes(x = 0, y = y, label = lab), size = 3, lineheight = 0.95,
                       colour = ifelse(t$status %in% c("Final model", "Base model"), "white", "black")) +
    ggplot2::scale_fill_manual(values = cols, name = NULL) +
    ggplot2::coord_cartesian(xlim = c(-0.6, 2.1), clip = "off") + ggplot2::theme_void(base_size = 11) +
    ggplot2::theme(legend.position = "bottom", plot.title = ggplot2::element_text(face = "bold")) +
    ggplot2::labs(title = "Model development: each arrow goes from the reference model to the model made from it")
  h <- max(3, 0.75 * nrow(t) + 1.2)
  suppressMessages(ggplot2::ggsave(file, p, width = 8, height = h, dpi = 150)); file
}

# ============================================================================
# SUPPORTING DOCUMENTS (optional): protocol, SAP, other (.docx / .pdf / .txt / .md)
#   pkr_doc_read(path)    -> list(name, path, role, blocks = data.frame(head, level, text, tab, hdr, row))
#   pkr_doc_fields(docs)  -> list(drug, study, title, intro, objectives, design, plan, filled)
#   Nothing loaded -> the report is written from the results only (as before).
# ============================================================================
pkr_doc_role <- function(name, txt = "") {
  s <- tolower(paste(name, substr(paste(txt, collapse = " "), 1, 3000)))
  if (grepl("statistical analysis plan|analysis plan|\\bsap\\b", s)) "SAP" else if (grepl("protocol", s)) "Protocol" else "Other"
}
pkr_doc_read <- function(path, name = basename(path)) {
  ext <- tolower(tools::file_ext(name)); B <- list()
  addb <- function(head, level, text, tab = FALSE, hdr = FALSE, row = NA_integer_)
    B[[length(B) + 1L]] <<- data.frame(head = head, level = level, text = text, tab = tab, hdr = hdr, row = row, stringsAsFactors = FALSE)
  if (ext == "docx") {
    s <- officer::docx_summary(officer::read_docx(path)); s <- s[order(s$doc_index), , drop = FALSE]
    done_tab <- integer(0)
    for (i in seq_len(nrow(s))) {
      if (identical(s$content_type[i], "paragraph")) { t <- trimws(s$text[i]); if (is.na(t) || !nzchar(t)) next
        st <- tolower(s$style_name[i] %||% ""); st <- if (is.na(st)) "" else st
        hd <- grepl("^heading\\s*[0-9]", st); lv <- suppressWarnings(as.integer(sub("^heading\\s*", "", st)))
        addb(hd, if (hd && is.finite(lv)) lv else NA_integer_, t)
      } else if (identical(s$content_type[i], "table cell")) { ti <- s$table_index[i]; if (ti %in% done_tab) next
        done_tab <- c(done_tab, ti); x <- s[s$content_type == "table cell" & s$table_index == ti, , drop = FALSE]
        x <- x[order(x$row_id, x$cell_id), , drop = FALSE]
        for (r in unique(x$row_id)) { v <- trimws(x$text[x$row_id == r]); v[is.na(v)] <- ""
          addb(FALSE, NA_integer_, paste(v, collapse = " | "), tab = TRUE, hdr = isTRUE(any(x$is_header[x$row_id == r])) || r == min(x$row_id), row = as.integer(r)) } }
    }
  } else {
    l <- if (ext == "pdf") unlist(strsplit(paste(pdftools::pdf_text(path), collapse = "\n"), "\n")) else readLines(path, warn = FALSE, encoding = "UTF-8")
    l <- sub("\\s+$", "", l); buf <- character(0)
    flush <- function() { if (length(buf)) addb(FALSE, NA_integer_, paste(trimws(buf), collapse = " ")); buf <<- character(0) }
    for (x in l) { t <- trimws(x)
      if (!nzchar(t)) { flush(); next }
      md <- regmatches(t, regexec("^(#+)\\s+(.+)$", t))[[1]]
      num <- regmatches(t, regexec("^([0-9]+(\\.[0-9]+)*)\\.?\\s+([A-Z].{1,80})$", t))[[1]]
      if (length(md)) { flush(); addb(TRUE, nchar(md[2]), md[3]) }
      else if (length(num) && !grepl("[.;:,]$", t) && nchar(t) < 90) { flush(); addb(TRUE, length(strsplit(num[2], ".", fixed = TRUE)[[1]]), t) }
      else buf <- c(buf, t) }
    flush()
  }
  b <- if (length(B)) do.call(rbind, B) else data.frame(head = logical(0), level = integer(0), text = character(0), tab = logical(0), hdr = logical(0), row = integer(0))
  b$level[b$head & !is.finite(b$level)] <- 1L
  list(name = name, path = normalizePath(path, winslash = "/"), role = pkr_doc_role(name, b$text), blocks = b)
}
# the text of the sections whose heading matches pat (with their subsections); tables -> one line per row
pkr_doc_section <- function(b, pat, used = integer(0)) {
  h <- which(b$head & grepl(pat, b$text, ignore.case = TRUE)); h <- setdiff(h, used)
  if (!length(h)) return(list(text = character(0), idx = integer(0)))
  h <- h[1]; L <- b$level[h]; nx <- which(b$head & seq_len(nrow(b)) > h & b$level <= L)[1]
  rng <- seq.int(h, if (is.na(nx)) nrow(b) else nx - 1L)
  out <- character(0); hdr <- NULL
  for (i in rng[-1]) {
    if (b$head[i]) { out <- c(out, paste0("## ", sub("^[0-9]+(\\.[0-9]+)*\\.?\\s+", "", b$text[i]))); next }
    if (b$tab[i]) { v <- strsplit(b$text[i], " | ", fixed = TRUE)[[1]]
      if (b$hdr[i]) { hdr <- v; next }
      # 2 columns -> "a: b"; more columns -> "a - header2: b; header3: c" (the header names the values)
      out <- c(out, if (length(v) <= 2 || length(hdr) < length(v)) paste0("- ", paste(v, collapse = ": "))
                    else paste0("- ", v[1], " - ", paste0(hdr[-1], ": ", v[-1], collapse = "; ")))
    } else out <- c(out, b$text[i]) }
  list(text = out, idx = rng, head = sub("^[0-9]+(\\.[0-9]+)*\\.?\\s+", "", b$text[h]))
}
pkr_doc_fields <- function(docs) {
  if (!length(docs)) return(list(filled = character(0)))
  ord <- order(match(vapply(docs, `[[`, "", "role"), c("Protocol", "SAP", "Other")))
  docs <- docs[ord]; alltxt <- unlist(lapply(docs, function(d) d$blocks$text))
  R <- list(filled = character(0))
  # study id: "Protocol XYZ-101-P01", "Study No. ABC-123"
  m <- regmatches(alltxt, regexpr("(?i)(protocol|study)( no\\.?| number| id| code)?[: ]+([A-Z][A-Z0-9]*-[A-Z0-9-]*[0-9][A-Z0-9-]*)", alltxt, perl = TRUE))
  if (length(m)) { R$study <- sub("^.*[: ]", "", m[1]); R$filled <- c(R$filled, "study") }
  # compound: the 'Investigational product / Compound / Drug' row of a table, else the most frequent code like XYZ-101
  ip <- grep("^(investigational (medicinal )?product|compound|study drug|drug|test product)\\s*\\|", alltxt, ignore.case = TRUE, value = TRUE)
  code <- unlist(regmatches(alltxt, gregexpr("\\b[A-Z]{2,6}-[0-9]{2,6}\\b", alltxt)))
  if (length(ip)) { v <- trimws(sub("^[^|]*\\|", "", ip[1])); R$drug <- trimws(sub("\\s*[(,;].*$", "", v)) }
  else if (length(code)) { tb <- sort(table(code), decreasing = TRUE); R$drug <- names(tb)[1] }
  if (!is.null(R$drug) && nzchar(R$drug)) R$filled <- c(R$filled, "compound")
  # long study title: a sentence with 'Phase' and 'Study' (not in a table)
  b1 <- docs[[1]]$blocks; lt <- b1$text[!b1$tab & !b1$head & grepl("phase", b1$text, ignore.case = TRUE) & grepl("study", b1$text, ignore.case = TRUE) & nchar(b1$text) > 60]
  if (length(lt)) R$long_title <- lt[1]
  R$title <- paste0("Population pharmacokinetic analysis", if (!is.null(R$drug)) paste0(" of ", R$drug) else "", if (!is.null(R$study)) paste0(" - study ", R$study) else "")
  src <- paste(vapply(docs, function(d) paste0(d$name, " (", d$role, ")"), ""), collapse = ", ")
  grab <- function(pats, docs_ok = docs) { out <- character(0); used <- list()
    for (d in docs_ok) { u <- integer(0)
      for (p in pats) { s <- pkr_doc_section(d$blocks, p, u); if (!length(s$text) && !length(s$idx)) next
        u <- c(u, s$idx); out <- c(out, paste0("## ", s$head), s$text) } }
    out }
  intro <- grab("background|introduction|rationale", docs[1])
  if (length(intro)) { R$intro <- paste(c(if (!is.null(R$long_title)) paste0("Study: ", R$long_title, "."), intro[!grepl("^## ", intro)],
                                           paste0("Source: ", src, ".")), collapse = "\n"); R$filled <- c(R$filled, "introduction") }
  obj <- grab("objective", docs[1])
  if (length(obj)) { R$objectives <- paste(obj[!grepl("^## ", obj)], collapse = "\n"); R$filled <- c(R$filled, "objectives") }
  des <- grab(c("study design|^[0-9.]*\\s*design", "population|subjects|patients", "treatment|dosing|administration",
                "sampling|pharmacokinetic assessment|pk assessment", "bioanaly|analytical method"), docs[1])
  if (length(des)) { R$design <- paste(des, collapse = "\n"); R$filled <- c(R$filled, "study design") }
  sap <- Filter(function(d) d$role == "SAP", docs)
  plan <- grab(c("analysis plan|statistical (methods|analysis)|pharmacokinetic analysis|population pk|pharmacometric", "data handling|missing|below.*(lloq|limit)"),
               if (length(sap)) sap else docs[1])
  if (length(plan)) { R$plan <- paste(plan, collapse = "\n"); R$filled <- c(R$filled, "planned analysis") }
  R
}

# ---- the report as a list of blocks, rendered to Word and HTML
pkr_report <- function(tab, fits, meta = list(), roots = character(0), out_dir = NULL, alpha = 0.05) {
  stopifnot(nrow(tab) == length(fits))
  inc <- which(tab$Include); if (!length(inc)) stop("No run is included in the report.")
  fin_i <- inc[tab$Role[inc] == "Final"]; fin_i <- if (length(fin_i)) fin_i[1] else inc[length(inc)]
  base_i <- inc[tab$Role[inc] == "Base"]; base_i <- if (length(base_i)) base_i[1] else NA_integer_
  fin <- fits[[fin_i]]; base <- if (is.finite(base_i)) fits[[base_i]] else NULL
  M <- utils::modifyList(list(title = "Population pharmacokinetic analysis", drug = "Drug X", study = "Study XXX-001",
                              author = Sys.getenv("USERNAME", "Pharmacometrician"), version = "1.0 (draft)",
                              objectives = "To characterize the population pharmacokinetics of the drug, to quantify between-subject variability and to identify covariates that explain part of this variability.",
                              intro = "This report describes the population pharmacokinetic (PopPK) model development of the drug.",
                              discussion = ""), meta)
  if (is.null(out_dir)) out_dir <- file.path(dirname(fin$dir), paste0("REPORT_", format(Sys.time(), "%Y%m%d_%H%M")))
  dir.create(file.path(out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)
  B <- list(); add <- function(type, ...) B[[length(B) + 1L]] <<- list(type = type, ...)
  nt <- 0L; nf <- 0L
  TBL <- function(df, cap, note = NULL) { nt <<- nt + 1L; add("table", df = df, cap = sprintf("Table %d. %s", nt, cap), note = note) }
  FIG <- function(file, cap) for (x in file) if (file.exists(x)) { nf <<- nf + 1L
    add("img", file = x, cap = sprintf("Figure %d. %s", nf, if (length(file) > 1) paste0(cap, " (", sub("\\.png$", "", basename(x)), ")") else cap)) }
  P <- function(...) add("p", text = paste0(...))
  H1 <- function(x) add("h1", text = x); H2 <- function(x) add("h2", text = x)
  # text from the supporting documents: "## heading" lines -> sub-headings, "- item" -> bullets, other lines -> paragraphs
  TXT <- function(x) for (ln in trimws(unlist(strsplit(x %||% "", "\n")))) { if (!nzchar(ln)) next
    if (startsWith(ln, "## ")) add("h3", text = sub("^##\\s+", "", ln)) else if (startsWith(ln, "- ")) add("p", text = paste0("• ", sub("^-\\s+", "", ln))) else add("p", text = ln) }
  DOCS <- Filter(function(d) !is.null(d$path), M$docs %||% list())

  DS <- pkr_data_summary(fin); OUT_F <- pkr_outputs(fin, roots); OUT_B <- if (!is.null(base)) pkr_outputs(base, roots) else NULL
  scm <- Filter(function(x) !is.null(x$log), pkr_scm_logs(unique(c(roots, dirname(fin$dir)))))
  eff <- pkr_effects(fin); est_fin <- fin$P$estargs
  meth <- sub(".*method=([^ ]+).*", "\\1", est_fin); if (identical(meth, est_fin)) meth <- "FOCE-ELS"
  rsv <- tryCatch(as.character(utils::packageVersion("Certara.RsNLME")), error = function(e) "unknown")
  t_inc <- tab[inc, , drop = FALSE]

  # ---- title page
  add("title", text = M$title, sub = c(paste("Compound:", M$drug), paste("Study:", M$study), paste("Version:", M$version),
                                        paste("Date:", format(Sys.Date(), "%d %B %Y")), paste("Author:", M$author),
                                        if (length(DOCS)) paste("Supporting documents:", paste(vapply(DOCS, function(d) paste0(d$name, " (", d$role, ")"), ""), collapse = ", ")),
                                        "Prepared with the Interactive PK workflow (Certara RsNLME / NLME engine)"))
  add("toc")
  # ---- 1 synopsis
  H1("1  Synopsis")
  P(sprintf("A population pharmacokinetic analysis was performed with %s subjects and %s observations (dataset %s). ",
            pkr_or(DS$nsub, fin$nsub), pkr_or(DS$nobs, fin$nobs), basename(pkr_or(DS$file, fin$data))),
    sprintf("%d models were developed and compared (model development history, section 6.1). ", nrow(t_inc)),
    sprintf("The final model (run %d, %s) has %s parameters, -2LL = %s and AIC = %s. ", fin_i, fin$name, fin$npar, pkr_f(fin$ofv, 7), pkr_f(fin$aic, 7)),
    if (length(eff)) paste0("Covariate effects retained in the final model: ", paste(unique(eff), collapse = "; "), ". ") else "No covariate effect was retained in the final model. ",
    "The final parameter estimates are given in section 6.4.")
  # ---- 2-3
  H1("2  Introduction"); TXT(M$intro)
  if (nzchar(trimws(M$design %||% ""))) { H2("2.1  Study design (from the supporting documents)"); TXT(M$design) }
  H1("3  Objectives"); TXT(M$objectives)
  # ---- 4 data
  H1("4  Data")
  H2("4.1  Analysis dataset")
  if (!is.null(DS)) {
    P(sprintf("The analysis dataset %s (%d records; MD5 %s) contains %d subjects, %d observations (%s) and %d dose records (%s). ",
              DS$file, DS$nrow, DS$md5, DS$nsub, DS$nobs, paste(DS$obs, collapse = ", "), DS$ndose, paste(DS$dose, collapse = ", ")),
      sprintf("Subject identifier: %s; time: %s. Model variables were mapped to dataset columns as follows: %s.",
              DS$idcol, DS$tcol, paste(paste0(names(fin$P$map), " = ", fin$P$map), collapse = ", ")))
    H2("4.2  Subject characteristics")
    if (!is.null(DS$demo)) TBL(DS$demo, "Subject characteristics (one value per subject; continuous: median [range], categorical: n (%)).")
  } else P("The dataset of the final model was not found: ", fin$data, ".")
  # ---- 5 methods
  H1("5  Methods")
  H2("5.1  Software and estimation")
  P(sprintf("Models were fitted with the Certara NLME engine through the R package Certara.RsNLME %s (%s). ", rsv, R.version.string),
    sprintf("Estimation method: %s (estimation arguments of the final model: %s). ", meth, est_fin),
    "Models were written in the Phoenix Modeling Language (PML), as .mmdl metamodels (model, dataset, mapping and estimation settings in one file); the code of every model is in Appendix B and C.")
  H2("5.2  Model development strategy")
  P("The model was developed stepwise. Each new model was made from a reference model (the model it was derived from, after accepting its final estimates as initial values). ",
    sprintf("Nested models were compared with the likelihood ratio test: the difference in -2 log-likelihood (dOFV) follows a chi-square distribution with df = the number of added parameters; a model was accepted when p < %s (a drop of %s for 1 parameter). ", alpha, pkr_f(stats::qchisq(1 - alpha, 1), 3)),
    "Non-nested models were compared with the Akaike information criterion (AIC). ",
    "Besides the objective function, a model had to show acceptable goodness-of-fit plots, precise estimates (RSE < 50 %), a successful minimization and a condition number < 1000.")
  AU <- M$auto
  if (!is.null(AU)) P("The model development was automated (automatic route of the Model builder). ",
    sprintf("Structural models were tested in the order chosen by the analyst, each compared with the best model so far; at each number of compartments the model with a lag time was compared with the model without (likelihood ratio test, alpha = %s), and the lag time choice of the best model was kept for the next number of compartments. ", AU$a_str),
    "One more compartment was kept only when it decreased -2LL significantly; no more compartments were tried after the first one that did not. ",
    if (any(grepl("^absorption", AU$ladder$Test %||% ""))) paste0("Absorption models (transit compartments, PML transit statement with an estimated number of transit compartments Ntr and transit rate Ktr, ",
      "single, double or triple Weibull release of the same dose) were added to the number of compartments of the best model; nested models were compared by the likelihood ratio test, ",
      "non-nested ones by the Akaike information criterion (AIC); a model rejected by the likelihood ratio test stopped the further models of its family (transit or Weibull). Initial values: Ktr = N x Ka for N transit compartments (Ka of the model compared with), the transit statement from the Ktr of the last transit chain; ",
      "Ntr of the transit statement = number of transit compartments of the last chain tested. ") else "",
    sprintf("The individual random effects (ETA) of the best structural model were then tested against every covariate: linear regression for continuous covariates (H0: slope = 0) and one-way analysis of variance for categorical covariates (H0: same mean in every group); a parameter-covariate relationship with p < %s entered the stepwise covariate search ", AU$a_eta),
    sprintf("(forward inclusion p < %s, backward elimination p < %s; continuous covariates: power model centred on the median; categorical covariates: one effect per level other than the most frequent one). ", AU$afwd, AU$abwd),
    "The final model was refitted from its final estimates", if (length(AU$strata)) paste0(" and its goodness-of-fit plots and VPC were stratified by the categorical covariate(s) kept (", paste(AU$strata, collapse = ", "), ")") else "", ".")
  if (length(scm)) { s <- scm[[length(scm)]]$log
    P("Covariates were selected by stepwise covariate modelling (SCM): forward inclusion of the most significant parameter-covariate relationship at each step, then backward elimination with a stricter criterion. ",
      sprintf("%d relationships were tested in %d forward and %d backward steps (section 6.3).",length(unique(s$Relation)),
              length(unique(s$Step[s$Direction == "forward"])), length(unique(s$Step[s$Direction == "backward"]))),
      " The forward and backward p-value criteria are those chosen when the search was started (section 6.3).") }
  H2("5.3  Model evaluation")
  P("Goodness of fit: observed versus population and individual predictions, conditional weighted residuals versus time and predictions, |IWRES| versus individual predictions and QQ plot of the residuals. ",
    "Random effects: shrinkage and individual random effects (ETA) versus covariates. Predictive performance: visual predictive check (VPC) of the final model.")
  if (nzchar(trimws(M$plan %||% ""))) { H2("5.4  Analysis planned in the protocol / SAP")
    P("The analysis planned in the supporting documents is summarized below. The analysis actually performed is described in sections 5.1 to 5.3 and 6; compare the two to document any deviation from the plan.")
    TXT(M$plan) }
  # ---- 6 results
  H1("6  Results")
  H2("6.1  Model development history")
  dev <- data.frame(Run = t_inc$Run, Model = t_inc$Model, `Reference run` = ifelse(is.finite(t_inc$Reference), t_inc$Reference, ""),
                    Change = t_inc$Change, NPar = t_inc$NPar, `-2LL` = pkr_f(t_inc$OFV, 7), dOFV = pkr_f(t_inc$dOFV, 5),
                    df = ifelse(is.finite(t_inc$df), t_inc$df, ""), p = pkr_p(t_inc$p), AIC = pkr_f(t_inc$AIC, 7),
                    `Cond. no.` = pkr_f(t_inc$Cond, 3), Decision = paste0(t_inc$Decision, ifelse(nzchar(t_inc$Comment), paste0(" - ", t_inc$Comment), ""),
                                                                          ifelse(nzchar(t_inc$Role), paste0(" (", toupper(t_inc$Role), " MODEL)"), "")),
                    check.names = FALSE, stringsAsFactors = FALSE)
  TBL(dev, "Model development history: every run in order, the run it was made from (reference), the change, the objective function and the decision.",
      note = sprintf("dOFV = -2LL(run) - -2LL(reference run); p = likelihood ratio test (nested models, alpha = %s); non-nested models compared with the AIC.", alpha))
  ff <- pkr_flow_plot(tab, file.path(out_dir, "figures", "model_development.png"))
  if (!is.null(ff)) FIG(ff, "Model development flow (green = final model, blue = base model, light green = accepted, grey = rejected).")
  if (!is.null(AU$ladder) && nrow(AU$ladder)) { lg <- AU$ladder; lg$p <- pkr_p(pkr_num(lg$p)); lg[["-2LL"]] <- pkr_f(lg[["-2LL"]], 7); lg$dOFV <- pkr_f(lg$dOFV, 5)
    TBL(lg[, setdiff(names(lg), "Fit"), drop = FALSE], "Automatic route: structural models in the order they were tested.",
        note = sprintf("dOFV = -2LL(model) - -2LL(model it was compared with); p = likelihood ratio test (alpha = %s); removing the lag time is accepted when the simpler model is not significantly worse.", AU$a_str)) }
  H2("6.2  Base model")
  if (!is.null(base)) {
    P(sprintf("The base model (run %d, %s: -2LL = %s, AIC = %s) is the structural and statistical model before the covariate analysis. ", base_i, base$name, pkr_f(base$ofv, 7), pkr_f(base$aic, 7)))
    TBL(pkr_par_table(base), sprintf("Parameter estimates of the base model (run %d).", base_i))
    if (length(OUT_B$gof)) FIG(OUT_B$gof, sprintf("Goodness-of-fit plots of the base model (run %d)", base_i))
    if (length(OUT_B$etacov)) FIG(OUT_B$etacov, sprintf("Individual random effects of the base model versus covariates (run %d)", base_i))
  } else if (!length(pkr_effects(fin))) P(sprintf("No covariate was added: the base model is the final model (run %d, %s), described in section 6.4.", fin_i, fin$name))
  else P("No base model was marked in the model development table (Role = Base).")
  H2("6.3  Covariate analysis")
  if (!is.null(AU)) { sc <- AU$screen
    if (!is.null(sc) && nrow(sc)) { sc$p <- pkr_p(pkr_num(sc$p)); sc$Selected <- ifelse(sc$Selected %in% TRUE, "yes -> SCM", "")
      TBL(sc[, intersect(c("ETA", "Covariate", "Type", "Test", "Statistic", "p", "Selected"), names(sc)), drop = FALSE],
          sprintf("Screening of the individual random effects of the base model versus the covariates (selected for the stepwise search if p < %s).", AU$a_eta))
      if (!any(sc$Selected == "yes -> SCM")) P(sprintf("No ETA-covariate relationship had p < %s: no stepwise covariate search was needed.", AU$a_eta))
    } else P("No covariate was screened (no subject covariate selected or no random effect).") }
  if (length(scm)) for (s in scm) {
    lg <- s$log; lg$p_value <- pkr_p(pkr_num(lg$p_value)); lg$OFV <- pkr_f(lg$OFV, 7); lg$dOFV <- pkr_f(lg$dOFV, 5)
    lg$Selected <- ifelse(as.logical(lg$Selected) %in% TRUE, "yes", "")
    TBL(lg[, intersect(c("Direction", "Step", "Relation", "OFV", "dOFV", "df", "p_value", "Selected"), names(lg)), drop = FALSE],
        sprintf("Stepwise covariate modelling (%s, %s).", basename(dirname(s$file)), format(s$time, "%Y-%m-%d %H:%M")),
        note = "Forward: dOFV = drop in -2LL when the relationship is added; backward: increase in -2LL when it is removed. Selected = the relationship included (forward) or removed (backward) at that step.")
    au <- tryCatch(pkr_scm_audit(s), error = function(e) NULL)
    if (!is.null(au)) {
      P(sprintf("The trail of this search was checked against the fits behind it: %d of %d checks passed%s%s. ",
                sum(au$checks$Result == "pass"), nrow(au$checks),
                if (au$n_problem) sprintf(", %d did not", au$n_problem) else "",
                if (au$n_look) sprintf(", %d point%s to look at", au$n_look, if (au$n_look > 1) "s" else "") else ""),
        "Each check asks one question of the log and of the fit folders it names: whether every candidate was really fitted, whether every p-value follows from its own drop in -2LL and df, whether each step started from the model chosen before it, and whether anything was held in the model without being tested.")
      TBL(au$checks, sprintf("Audit of the stepwise covariate search (%s): what the trail proves.", basename(dirname(s$file))),
          note = "pass = the check holds for every row; look = worth a sentence in the report; PROBLEM = the trail does not support what the table says.")
      if (nrow(au$rows)) TBL(au$rows, "Rows of the search that a check marked, and why.")
      if (!is.null(au$frozen) && any(abs(au$frozen$Value) > 1e-9))
        P("Covariate effects held fixed in every model of this search (they are part of the base model, not something the search tested): ",
          paste(sprintf("%s = %s", au$frozen$Effect, pkr_f(au$frozen$Value, 4)), collapse = ", "), ".")
    }
  } else P("No stepwise covariate search was found; covariates were tested by the runs of the model development history (section 6.1).")
  if (length(eff)) P("Covariate relationships of the final model: ", paste(sprintf("%s (%s = %s)", unname(eff), names(eff), pkr_f(fin$theta$Estimate[match(names(eff), fin$theta$Parameter)], 4)), collapse = "; "), ".")
  H2("6.4  Final model")
  P(sprintf("The final model is run %d (%s), fitted on %s (fit folder %s). ", fin_i, fin$name, format(fin$time, "%Y-%m-%d %H:%M"), fin$dir),
    sprintf("-2LL = %s, AIC = %s, BIC = %s, %s parameters, %s observations, %s subjects, condition number %s, residual (epsilon) shrinkage %s %%.",
            pkr_f(fin$ofv, 7), pkr_f(fin$aic, 7), pkr_f(fin$bic, 7), fin$npar, fin$nobs, fin$nsub, pkr_f(fin$cond, 3), pkr_f(100 * fin$epsshr, 3)))
  st <- trimws(grep("^\\s*(deriv|stparm|dosepoint|observe|error|C[0-9]* =|transit)\\b|^\\s*[A-Za-z0-9_]+ = ", fin$P$model, value = TRUE))
  if (length(st)) add("code", text = st, cap = "Key model statements of the final model (full code in Appendix B).")
  TBL(pkr_par_table(fin), sprintf("Parameter estimates of the final model (run %d).", fin_i),
      note = "RSE = relative standard error; CI = estimate +/- 1.96 SE; BSV = between-subject variability, CV% = 100 x sqrt(exp(omega2) - 1).")
  ot <- pkr_om_table(fin); if (!is.null(ot)) TBL(ot, sprintf("Random effects of the final model (run %d).", fin_i))
  sc <- pkr_rd(fin$dir, "Secondary.csv")                  # secondary() parameters of the model (engine: estimate, SE, CI)
  if (!is.null(sc) && nrow(sc) && "Secondary" %in% names(sc)) { se <- pkr_num(sc$Stderr); es <- pkr_num(sc$Estimate)
    gc <- function(k) if (k %in% names(sc)) pkr_num(sc[[k]]) else rep(NA_real_, nrow(sc))
    TBL(data.frame(Parameter = sc$Secondary, Estimate = pkr_f(es, 4), `RSE (%)` = pkr_f(100 * se / abs(es), 3),
                   `95 % CI` = paste(pkr_f(gc("2.5% CI"), 4), "to", pkr_f(gc("97.5% CI"), 4)), check.names = FALSE),
        sprintf("Secondary parameters of the final model (run %d).", fin_i),
        note = "Functions of the typical values (fixed effects) written in the model (secondary statements); standard errors by the delta method (NLME engine).") }
  if (length(OUT_F$gof)) FIG(OUT_F$gof, sprintf("Goodness-of-fit plots of the final model (run %d)", fin_i))
  if (length(OUT_F$etacov)) FIG(OUT_F$etacov, sprintf("Individual random effects of the final model versus covariates (run %d)", fin_i))
  H2("6.5  Visual predictive check")
  if (length(OUT_F$vpc)) { P("Observed percentiles (5th, 50th, 95th) are compared with the 90 % prediction intervals of the same percentiles from simulations of the final model.")
    FIG(OUT_F$vpc, sprintf("Visual predictive check of the final model (run %d)", fin_i))
  } else P("No VPC of the final model was found (run the final model with 'Run from here' or through step 3 to produce it).")
  # ---- 7 discussion
  H1("7  Discussion and conclusions")
  P(if (nzchar(M$discussion)) M$discussion else paste0(
    sprintf("The pharmacokinetics were best described by model %s. ", fin$name),
    if (length(eff)) paste0("Retained covariate effects: ", paste(unique(eff), collapse = "; "), ". ") else "",
    "Parameters were estimated with the precision shown in section 6.4; goodness-of-fit plots and the VPC support the use of the final model for simulations."))
  # ---- appendices
  H1("Appendix A  Traceability of the analysis")
  md5 <- function(x) if (nzchar(x) && file.exists(x)) unname(tools::md5sum(x)) else ""
  trace <- data.frame(Run = t_inc$Run, Model = t_inc$Model, `Fit date` = t_inc$Date, `Fit folder` = vapply(fits[inc], `[[`, "", "dir"),
                      `Model file MD5` = vapply(fits[inc], function(f) md5(f$mfile), ""), `Dataset` = vapply(fits[inc], function(f) basename(f$data), ""),
                      `Dataset MD5` = vapply(fits[inc], function(f) md5(f$data), ""), RetCode = t_inc$RetCode,
                      `Estimation` = vapply(fits[inc], function(f) f$P$estargs, ""), check.names = FALSE, stringsAsFactors = FALSE)
  TBL(trace, "Every run of the report: folder, files and their MD5 checksums (the same checksum = the same file).")
  nin <- which(!tab$Include)
  if (length(nin)) TBL(data.frame(Run = tab$Run[nin], Model = tab$Model[nin], Fit = tab$Fit[nin], Date = tab$Date[nin], `-2LL` = pkr_f(tab$OFV[nin], 7), check.names = FALSE),
                       "Other fits found in the project folders, not part of the model development table (earlier fits of the same model, covariate-search fits).")
  strip <- function(l) { l[grepl("^\\s*# mg_model ", l)] <- "\t# (Model builder diagram data omitted)"; l }
  H1("Appendix B  Code of the base and final models")
  for (k in unique(c(base_i, fin_i))) if (is.finite(k)) { f <- fits[[k]]
    l <- if (nzchar(f$mfile)) readLines(f$mfile, warn = FALSE) else f$P$model
    add("code", text = strip(l), cap = sprintf("Run %d - %s (%s)", k, f$name, if (nzchar(f$mfile)) f$mfile else "PML")) }
  H1("Appendix C  Code of the other models")
  for (k in setdiff(inc, c(base_i, fin_i))) { f <- fits[[k]]; add("code", text = strip(f$P$model), cap = sprintf("Run %d - %s", k, f$name)) }
  if (length(DOCS)) { H1("Appendix D  Supporting documents")
    dd <- file.path(out_dir, "supporting_documents"); dir.create(dd, showWarnings = FALSE)
    for (d in DOCS) if (file.exists(d$path)) file.copy(d$path, file.path(dd, d$name), overwrite = TRUE)
    TBL(data.frame(Document = vapply(DOCS, `[[`, "", "name"), Role = vapply(DOCS, `[[`, "", "role"),
                   MD5 = vapply(DOCS, function(d) md5(d$path), ""), check.names = FALSE, stringsAsFactors = FALSE),
        "Documents used to write the study description and the planned analysis (copies in the folder supporting_documents of this report).") }

  # ---- outputs
  stem <- gsub("[^A-Za-z0-9_]+", "_", M$title)
  utils::write.csv(tab, file.path(out_dir, "model_development_table.csv"), row.names = FALSE)
  docx <- file.path(out_dir, paste0(stem, ".docx")); html <- file.path(out_dir, paste0(stem, ".html"))
  pkr_render_docx(B, docx); pkr_render_html(B, html, M$title)
  list(docx = normalizePath(docx, winslash = "/"), html = normalizePath(html, winslash = "/"), dir = normalizePath(out_dir, winslash = "/"),
       final = fin_i, base = base_i, n_tables = nt, n_figures = nf)
}

# ============================================================================
# REPORT TAB of the app (pkr_ui / pkr_server): find the runs, edit the table, create the report
# ============================================================================
PKR_SHOW <- c(Run = "Run", Include = "Include", Model = "Model", Date = "Date", Reference = "Reference run", Change = "Change",
              NPar = "NPar", OFV = "-2LL", dOFV = "dOFV", df = "df", p = "p", AIC = "AIC", Cond = "Cond. no.", RetCode = "RetCode",
              Decision = "Decision", Role = "Role", Comment = "Comment")
PKR_EDIT <- c("Include", "Reference", "Change", "Role", "Comment")
pkr_ui <- function(id) { ns <- NS(id)
  bslib::layout_sidebar(
    sidebar = bslib::sidebar(width = 370, title = "Report",
      fileInput(ns("docs"), "Supporting documents (optional): protocol, SAP, other", multiple = TRUE, accept = c(".docx", ".pdf", ".txt", ".md"),
                buttonLabel = "Load ...", placeholder = "none: report from the results only"),
      uiOutput(ns("docs_list")),
      tags$hr(),
      textInput(ns("title"), "Report title", "Population pharmacokinetic analysis"),
      textInput(ns("drug"), "Compound", "Drug X"), textInput(ns("study"), "Study", "Study XXX-001"),
      textInput(ns("author"), "Author", Sys.getenv("USERNAME", "")), textInput(ns("version"), "Version", "1.0 (draft)"),
      numericInput(ns("alpha"), "Likelihood ratio test: alpha", 0.05, min = 0.0001, max = 0.2, step = 0.01),
      div(class = "small text-muted mb-2", "Used for the Decision column of the table. Step 3 tests the number of compartments and the ",
          "absorption at 0.001, and the covariate search at 0.05 (forward) / 0.01 (backward): set 0.001 here to judge the structural ",
          "steps of step 3 the same way."),
      textAreaInput(ns("intro"), "Introduction", "This report describes the population pharmacokinetic (PopPK) model development of the drug.", rows = 3),
      textAreaInput(ns("obj"), "Objectives", "To characterize the population pharmacokinetics of the drug, to quantify between-subject variability and to identify covariates that explain part of this variability.", rows = 3),
      textAreaInput(ns("design"), "Study design (from the documents; empty = no section 2.1)", "", rows = 3),
      textAreaInput(ns("plan"), "Planned analysis (protocol / SAP; empty = no section 5.4)", "", rows = 3),
      textAreaInput(ns("disc"), "Discussion and conclusions (empty = written automatically)", "", rows = 3),
      actionButton(ns("make"), "Create full report (Word + HTML)", class = "btn-success", icon = icon("file-word")),
      uiOutput(ns("made")),
      tags$hr(),
      div(class = "small text-muted mb-2", tags$b("Submission package"), ": the folder an agency receives - the dataset as SAS XPORT, ",
          "the model files that were run, a listing of every run, a program a reviewer can run to fit them again, and two documents ",
          "(what every column is, and what is in the package). It takes the two runs marked ", tags$b("Base"), " and ", tags$b("Final"),
          " in the table. Nothing is fitted again and nothing in your analysis folder is changed."),
      actionButton(ns("subpkg"), "Build the FDA submission package", class = "btn-outline-success", icon = icon("box-archive")),
      uiOutput(ns("subinfo")),
      tags$hr(),
      div(class = "small text-muted mb-2", tags$b("Check the covariate search"), ": a stepwise search writes one row per fit. ",
          "This reads those rows, the fit folders behind them and the settings of the search, and answers one question at a time: did every ",
          "candidate really get fitted, does every p-value follow from its drop in -2LL, did each step start from the model chosen before it, ",
          "and is anything held in the model that the word \"off\" hides. Nothing is fitted again."),
      actionButton(ns("scmaudit"), "Check the covariate search", class = "btn-outline-success", icon = icon("clipboard-check")),
      uiOutput(ns("scminfo"))),
    bslib::card(bslib::card_header(div(class = "d-flex align-items-center gap-2 flex-wrap w-100",
        span(class = "me-auto", "Model development table - every fit found, in the order it was run"),
        uiOutput(ns("oneclick_info"), inline = TRUE),
        actionButton(ns("oneclick"), "Create the report: final model + every fit tested", class = "btn-success", icon = icon("file-word"),
                     title = "One click: the final model (the one step 3 chose, else the run marked Final) and the whole model development of the project, Word + HTML"))),
      uiOutput(ns("made_top")),
      # the runs folder is chosen HERE (always visible; the runs of the current project are read at start)
      div(class = "d-flex gap-2 align-items-end flex-wrap",
          div(style = "flex: 2 1 320px;", selectInput(ns("root"), "Project folder (the runs of ...)", choices = NULL, width = "100%")),
          div(style = "flex: 2 1 260px;", textInput(ns("root_txt"), "or another folder (paste its path)", "", placeholder = "e.g. C:/.../models_mydata_01", width = "100%")),
          div(style = "flex: 0 0 auto;", class = "mb-3", actionButton(ns("scan"), "Find the runs", class = "btn-primary", icon = icon("magnifying-glass")))),
      div(class = "small text-muted mb-2",
          "One row per fit. ", tags$b("Double-click a cell"), " of the columns Include (yes / no), Reference run (the run this model was made from), ",
          "Change, Role (Base / Final) or Comment to change it; dOFV, p and the Decision follow. ",
          "The reference is found automatically: the model it was made from (##Based on: - written by the Model builder when you open a model and save / run it under a new name), ",
          "else the latest earlier run nested in it. Only the newest fit of each model is included at first; covariate-search fits have their own table in the report."),
      DT::DTOutput(ns("tab")), uiOutput(ns("tabinfo")), full_screen = TRUE))
}
pkr_server <- function(id, req = NULL, active = NULL) { open_req <- req; req <- shiny::req   # the argument must not hide shiny::req (it made every req() SET the reactiveVal)
 moduleServer(id, function(input, output, session) {   # open_req: My work tab -> list(root = folder); active: fires when the tab is opened
  rv <- reactiveValues(fits = NULL, tab = NULL, roots = NULL, made = NULL, sub = NULL, aud = NULL, chg = list(), docs = list())
  # ---- supporting documents: kept in ~/PK_workflow/report_documents (the upload folder is temporary), read, fields filled
  observeEvent(input$docs, { up <- input$docs; if (is.null(up) || !nrow(up)) return()
    dd <- file.path(PKR_HOME, "report_documents"); dir.create(dd, recursive = TRUE, showWarnings = FALSE)
    D <- rv$docs; bad <- character(0)
    for (k in seq_len(nrow(up))) { dst <- file.path(dd, up$name[k]); file.copy(up$datapath[k], dst, overwrite = TRUE)
      d <- tryCatch(pkr_doc_read(dst, up$name[k]), error = function(e) NULL)
      if (is.null(d)) { bad <- c(bad, up$name[k]); next }
      D[[d$name]] <- d }
    rv$docs <- D
    if (length(bad)) showNotification(paste("Could not read:", paste(bad, collapse = ", ")), type = "error", duration = 10)
    fill_fields() })
  fill_fields <- function() { D <- rv$docs
    for (n in names(D)) { r <- input[[paste0("role_", make.names(n))]]; if (!is.null(r)) D[[n]]$role <- r }
    rv$docs <- D
    if (!length(D)) return()
    F <- pkr_doc_fields(unname(D))
    if (!is.null(F$title)) updateTextInput(session, "title", value = F$title)
    if (!is.null(F$drug)) updateTextInput(session, "drug", value = F$drug)
    if (!is.null(F$study)) updateTextInput(session, "study", value = F$study)
    ids <- c(intro = "intro", objectives = "obj", design = "design", plan = "plan")
    for (f in names(ids)) if (!is.null(F[[f]])) updateTextAreaInput(session, ids[[f]], value = F[[f]])
    showNotification(if (length(F$filled)) paste0("Filled from the documents: ", paste(F$filled, collapse = ", "), ". Check and edit the fields before creating the report.")
                     else "Nothing recognized in the documents (no Background / Objectives / Design / Analysis headings): the fields are unchanged.",
                     type = if (length(F$filled)) "message" else "warning", duration = 10) }
  output$docs_list <- renderUI({ D <- rv$docs; if (!length(D)) return(NULL)
    tagList(lapply(names(D), function(n) div(class = "d-flex align-items-center gap-2 small",
                     span(style = "flex: 1; overflow: hidden; text-overflow: ellipsis; white-space: nowrap;", title = n, n),
                     div(style = "width: 110px;", selectInput(session$ns(paste0("role_", make.names(n))), NULL, c("Protocol", "SAP", "Other"), D[[n]]$role, width = "100%")))),
            div(class = "pk-btns", actionButton(session$ns("docs_fill"), "Fill the fields again", class = "btn-sm btn-outline-primary", icon = icon("rotate")),
                actionButton(session$ns("docs_clear"), "Remove the documents", class = "btn-sm btn-outline-secondary", icon = icon("xmark")))) })
  observeEvent(input$docs_fill, fill_fields())
  observeEvent(input$docs_clear, { rv$docs <- list(); updateTextAreaInput(session, "design", value = ""); updateTextAreaInput(session, "plan", value = "")
    showNotification("Documents removed (the other fields keep their text).", type = "message") })
  # the folders of the project, each with its number of fits; the folders WITH fits first (newest first), the empty ones last
  roots_info <- function() { r <- pkr_roots(); if (!length(r)) return(NULL)
    s <- lapply(r, pkr_root_stats); n <- vapply(s, `[[`, 0L, "n"); tm <- vapply(s, function(x) as.numeric(x$time), 0)
    o <- order(n == 0L, -ifelse(is.finite(tm), tm, 0)); data.frame(root = r, n = n, stringsAsFactors = FALSE)[o, , drop = FALSE] }
  roots_ch <- function(ri = roots_info()) { if (is.null(ri)) return(c(`(no project folder yet)` = ""))
    nf <- ifelse(ri$n == 0L, "no fit yet", ifelse(ri$n == 1L, "1 fit", paste(ri$n, "fits")))
    stats::setNames(ri$root, ifelse(basename(ri$root) %in% c("builder_runs", "runs"),
                                    paste0("Model builder runs - ", nf, " (", ri$root, ")"),
                                    paste0("step 3: ", basename(ri$root), " - ", nf, " (", ri$root, ")"))) }
  # the list is read again each time the tab is opened (step 3 may have made a new models folder meanwhile);
  # the folder chosen stays, else the folder with the newest fits is selected and its runs are read by themselves
  refresh_roots <- function() isolate({ ri <- roots_info(); cur <- input$root %||% ""
    sel <- if (nzchar(cur) && !is.null(ri) && cur %in% ri$root && (ri$n[ri$root == cur] > 0L || !is.null(rv$tab))) cur
           else if (!is.null(ri)) ri$root[1] else ""
    updateSelectInput(session, "root", choices = roots_ch(ri), selected = sel)
    if (is.null(rv$tab) && nzchar(sel) && !is.null(ri) && ri$n[ri$root == sel] > 0L && identical(sel, cur)) do_scan(sel) })
  session$onFlushed(function() refresh_roots(), once = TRUE)
  if (!is.null(active)) observeEvent(active(), refresh_roots(), ignoreInit = TRUE, ignoreNULL = TRUE)
  # choosing a folder in the list reads its runs at once (a pasted path wins: then "Find the runs")
  observeEvent(input$root, { r <- input$root
    if (!nzchar(r %||% "") || !dir.exists(r) || nzchar(trimws(isolate(input$root_txt) %||% ""))) return()
    if (!is.null(rv$roots) && identical(normalizePath(rv$roots, winslash = "/", mustWork = FALSE), r)) return()
    if (pkr_root_stats(r)$n == 0L) return()
    do_scan(r) }, ignoreInit = TRUE)
  root <- reactive({ x <- trimws(gsub("\\\\", "/", input$root_txt %||% "")); if (nzchar(x)) x else input$root })
  observeEvent(input$scan, do_scan(root()))
  if (!is.null(open_req)) observeEvent(open_req(), { r <- open_req()$root; if (!nzchar(r %||% "")) return()
    updateTextInput(session, "root_txt", value = r); do_scan(r) }, ignoreInit = TRUE)
  do_scan <- function(r) {
    if (!nzchar(r %||% "") || !dir.exists(r)) { showNotification("Choose an existing project folder.", type = "error"); return() }
    withProgress(message = "Reading the fits ...", { f <- pkr_scan(r) })
    if (!length(f)) { ri <- roots_info(); ok <- if (is.null(ri)) character(0) else ri$root[ri$n > 0L]
      showNotification(tagList(paste("No fit (fitmodel_* folder with Overall.csv) found under", r),
        if (length(ok)) tagList(tags$br(), tags$b("The fits of this project are in: "), paste(basename(ok), collapse = ", "),
                                " - choose it in \"Project folder\".")), type = "warning", duration = 12); return() }
    # a folder pasted by hand: added to the project's list (offered next time) and selected
    if (nzchar(trimws(isolate(input$root_txt) %||% "")) && pkr_remember_root(r)) {
      updateTextInput(session, "root_txt", value = ""); rv$roots <- r
      updateSelectInput(session, "root", choices = roots_ch(), selected = normalizePath(r, winslash = "/")) }
    rv$fits <- f; rv$roots <- r; rv$chg <- list(); rv$made <- NULL; rv$sub <- NULL; rv$aud <- NULL
    a <- isolate(input$alpha) %||% 0.05; t <- pkr_table(f, alpha = a)
    # a step 3 folder: its FINAL_MODEL is the Final run, and its structural tests were at 0.001 (the default 0.05 follows)
    fd <- pkr_step3_final(r); s3 <- !is.na(fd)
    if (s3 && isTRUE(all.equal(a, 0.05))) { a <- 0.001; updateNumericInput(session, "alpha", value = a) }
    if (s3) t <- pkr_mark_step3_final(t, f, r, alpha = a)
    rv$tab <- t
    showNotification(paste0(sprintf("%d fits found (%d in the table).", length(f), sum(rv$tab$Include)),
                            if (s3) " Final model = the one step 3 chose (FINAL_MODEL); alpha 0.001 as in step 3." else ""), type = "message", duration = 8) }
  # ---- ONE CLICK: the report of the final model with every fit of the project (the audit trail)
  make_report <- function() { t <- rv$tab
    if (is.null(t)) { showNotification("First 'Find the runs'.", type = "warning"); return() }
    meta <- list(title = input$title, drug = input$drug, study = input$study, author = input$author, version = input$version,
                 intro = input$intro, objectives = input$obj, discussion = input$disc %||% "",
                 design = input$design %||% "", plan = input$plan %||% "",
                 docs = lapply(unname(rv$docs), function(d) { r <- input[[paste0("role_", make.names(d$name))]]; list(name = d$name, path = d$path, role = r %||% d$role) }))
    od <- file.path(rv$roots, paste0("REPORT_", format(Sys.time(), "%Y%m%d_%H%M%S")))
    r <- withProgress(message = "Writing the report (Word + HTML) ...",
                      tryCatch(pkr_report(t, rv$fits, meta, roots = rv$roots, out_dir = od, alpha = input$alpha %||% 0.05), error = function(e) e))
    if (inherits(r, "error")) { showNotification(paste("Report failed:", conditionMessage(r)), type = "error", duration = 12); return() }
    rv$made <- r; showNotification("Report written.", type = "message") }
  observeEvent(input$oneclick, {
    if (is.null(rv$tab)) { r <- root(); if (nzchar(r %||% "")) do_scan(r) }
    if (is.null(rv$tab)) return()
    if (!any(rv$tab$Include)) { showNotification("No run is included in the table.", type = "warning"); return() }
    make_report() })
  output$oneclick_info <- renderUI({ t <- rv$tab; if (is.null(t)) return(span(class = "small text-muted", "no fits read yet"))
    fi <- which(t$Role == "Final"); fi <- if (length(fi)) fi[1] else utils::tail(which(t$Include), 1)
    span(class = "small text-muted", sprintf("final model: run %s (%s) + %d fits", fi, t$Model[fi], sum(t$Include))) })
  observeEvent(input$alpha, if (!is.null(rv$tab)) rv$tab <- refresh(rv$tab), ignoreInit = TRUE)
  refresh <- function(t) { t <- pkr_recompute(t, rv$fits, alpha = input$alpha %||% 0.05)
    for (k in names(rv$chg)) t$Change[as.integer(k)] <- rv$chg[[k]]; t }
  disp <- function(t) { d <- t[, names(PKR_SHOW), drop = FALSE]
    d$Include <- ifelse(d$Include, "yes", "no"); d$Reference <- ifelse(is.finite(d$Reference), as.character(d$Reference), "")
    for (k in c("OFV", "AIC")) d[[k]] <- pkr_f(d[[k]], 7); d$dOFV <- pkr_f(d$dOFV, 5); d$p <- pkr_p(d$p); d$Cond <- pkr_f(d$Cond, 3)
    d$df <- ifelse(is.finite(d$df), as.character(d$df), "")
    if (ncol(d) != length(PKR_SHOW)) stop(sprintf("model development table has %d columns (%s), %d expected - please click 'Find the runs' again",
                                                  ncol(d), paste(names(d), collapse = ", "), length(PKR_SHOW)))
    names(d) <- unname(PKR_SHOW); d }
  output$tab <- DT::renderDT({ req(rv$tab); d <- disp(rv$tab)
    DT::datatable(d, rownames = FALSE, selection = "none", class = "compact stripe",
                  editable = list(target = "cell", disable = list(columns = which(!names(PKR_SHOW) %in% PKR_EDIT) - 1L)),
                  options = list(dom = "t", paging = FALSE, scrollX = TRUE, ordering = FALSE,
                                 columnDefs = list(list(width = "260px", targets = which(names(PKR_SHOW) %in% c("Decision", "Change")) - 1L)))) |>
      DT::formatStyle("Include", target = "row", color = DT::styleEqual(c("no"), c("#9a9a9a"))) |>
      DT::formatStyle(c("Model", "Date", "-2LL", "AIC", "dOFV"), whiteSpace = "nowrap") |>
      DT::formatStyle("Role", fontWeight = "bold", color = DT::styleEqual(c("Final", "Base"), c("#1b7837", "#2166ac"))) })
  observeEvent(input$tab_cell_edit, { e <- input$tab_cell_edit; t <- rv$tab; i <- e$row; col <- names(PKR_SHOW)[e$col + 1L]; v <- trimws(as.character(e$value))
    if (col == "Include") t$Include[i] <- tolower(v) %in% c("yes", "y", "true", "1", "x")
    else if (col == "Reference") { r <- suppressWarnings(as.integer(v)); t$Reference[i] <- if (is.finite(r) && r >= 1 && r <= nrow(t) && r != i) r else NA_integer_ }
    else if (col == "Role") { v <- c(base = "Base", final = "Final")[tolower(v)]; v <- if (is.na(v)) "" else unname(v)
      if (nzchar(v)) t$Role[t$Role == v] <- ""; t$Role[i] <- v; if (nzchar(v)) t$Include[i] <- TRUE }
    else if (col == "Change") rv$chg[[as.character(i)]] <- v
    else if (col == "Comment") t$Comment[i] <- v
    rv$tab <- refresh(t) })
  output$tabinfo <- renderUI({ t <- rv$tab; req(t)
    fi <- which(t$Role == "Final"); bi <- which(t$Role == "Base")
    div(class = "small mt-2", sprintf("%d of %d fits in the report. ", sum(t$Include), nrow(t)),
        "Final model: ", tags$b(if (length(fi)) sprintf("run %d (%s)", fi, t$Model[fi]) else "the last included run"), " - base model: ",
        tags$b(if (length(bi)) sprintf("run %d (%s)", bi, t$Model[bi]) else "none marked"), ". Folder: ", tags$code(rv$roots)) })
  observeEvent(input$make, make_report())
  output$made <- renderUI({ r <- rv$made; if (is.null(r)) return(NULL)
    div(class = "alert alert-success py-2 px-2 small mt-2", tags$b("Report written"), sprintf(" (%d tables, %d figures)", r$n_tables, r$n_figures), tags$br(),
        "Word: ", tags$code(basename(r$docx)), tags$br(), "HTML: ", tags$code(basename(r$html)), tags$br(), "Folder: ", tags$code(r$dir), tags$br(),
        div(class = "mt-2 d-flex gap-1 flex-wrap",
            downloadButton(session$ns("dl_docx"), "Word", class = "btn-sm btn-outline-primary"),
            downloadButton(session$ns("dl_html"), "HTML", class = "btn-sm btn-outline-primary"),
            actionButton(session$ns("open_html"), "Open the HTML", class = "btn-sm btn-outline-secondary", icon = icon("globe")),
            actionButton(session$ns("open_dir"), "Open folder", class = "btn-sm btn-outline-secondary", icon = icon("folder-open")))) })
  output$dl_docx <- downloadHandler(filename = function() basename(rv$made$docx), content = function(file) file.copy(rv$made$docx, file))
  output$dl_html <- downloadHandler(filename = function() basename(rv$made$html), content = function(file) file.copy(rv$made$html, file))
  # ---- the FDA submission package (pk_submission.R): the base and the final model of the table
  observeEvent(input$subpkg, { t <- rv$tab
    if (is.null(t)) { showNotification("First 'Find the runs'.", type = "warning"); return() }
    if (!exists("psub_build", mode = "function")) { showNotification("The submission package builder is not available in this copy of the app.", type = "error"); return() }
    od <- file.path(rv$roots, paste0("SUBMISSION_", format(Sys.time(), "%Y%m%d_%H%M%S")))
    dir.create(od, recursive = TRUE, showWarnings = FALSE)
    meta <- list(drug = input$drug, study = input$study, author = input$author, version = input$version, sponsor = input$author)
    r <- withProgress(message = "Building the submission package ...", value = 0, {
      tryCatch(psub_build(rv$fits, t, meta, out_dir = od,
                          progress = function(x) incProgress(0.18, detail = x)), error = function(e) e) })
    if (inherits(r, "error")) { unlink(od, recursive = TRUE)
      showNotification(paste("The package could not be built:", conditionMessage(r)), type = "error", duration = 14); return() }
    rv$sub <- r
    showNotification(if (r$pass) "Submission package written: every check passed." else "Submission package written, but a check did NOT pass: read the notes.",
                     type = if (r$pass) "message" else "warning", duration = 10) })
  output$subinfo <- renderUI({ r <- rv$sub; if (is.null(r)) return(NULL)
    div(class = paste("alert py-2 px-2 small mt-2", if (r$pass) "alert-success" else "alert-warning"),
        tags$b(if (r$pass) "Submission package written - every check passed" else "Submission package written - a check did NOT pass"), tags$br(),
        sprintf("Models: %s. Dataset: %s.xpt, %d records x %d columns.", paste(r$models, collapse = ", "), r$stem, r$n_records, r$n_vars), tags$br(),
        "Folder: ", tags$code(basename(r$dir)),
        if (length(r$notes)) tagList(tags$br(), tags$b("Notes: "), paste(r$notes, collapse = " ")),
        div(class = "mt-2 d-flex gap-1 flex-wrap",
            actionButton(session$ns("sub_dir"), "Open the folder", class = "btn-sm btn-outline-secondary", icon = icon("folder-open")),
            actionButton(session$ns("sub_guide"), "Open the reviewer's guide", class = "btn-sm btn-outline-primary", icon = icon("book-open")),
            actionButton(session$ns("sub_check"), "Show the checks", class = "btn-sm btn-outline-secondary", icon = icon("list-check")))) })
  observeEvent(input$sub_dir, if (!is.null(rv$sub)) { if (exists("pk_open_folder", mode = "function")) pk_open_folder(rv$sub$dir) else utils::browseURL(rv$sub$dir) })
  observeEvent(input$sub_guide, { r <- rv$sub; if (is.null(r)) return()
    g <- file.path(r$analysis, "datasets", "reviewers-guide.html"); if (file.exists(g)) utils::browseURL(g) else showNotification("The guide was not written.", type = "warning") })
  observeEvent(input$sub_check, { r <- rv$sub; if (is.null(r)) return()
    showModal(modalDialog(title = "Does the package hold what was run?", size = "l", easyClose = TRUE,
      div(class = "small mb-2", "Each model file in the package is compared with the model that was run (same model code), and the doses, observations and ",
          "covariates each model reads from the package dataset are compared with the records the run itself read. Every row must say TRUE."),
      renderTable(r$check, striped = TRUE, bordered = TRUE))) })
  # ---- audit of the covariate searches found under the folders
  observeEvent(input$scmaudit, {
    sl <- Filter(function(x) !is.null(x$log), pkr_scm_logs(unique(c(rv$roots, if (!is.null(rv$fits)) dirname(vapply(rv$fits, `[[`, "", "dir"))))))
    if (!length(sl)) { showNotification("No covariate search (scm_log.csv) was found under this folder. Run a covariate search first, or use the model development table: every run there is tested the same way.", type = "warning", duration = 12); return() }
    a <- Filter(Negate(is.null), lapply(sl, function(x) tryCatch(pkr_scm_audit(x), error = function(e) NULL)))
    if (!length(a)) { showNotification("The covariate search log could not be read.", type = "error"); return() }
    rv$aud <- a
    np <- sum(vapply(a, `[[`, 0L, "n_problem")); nl <- sum(vapply(a, `[[`, 0L, "n_look"))
    showNotification(if (np) sprintf("%d check(s) did NOT pass: read the findings.", np) else if (nl) sprintf("Every check passed; %d point(s) to look at.", nl) else "Every check passed.",
                     type = if (np) "warning" else "message", duration = 10) })
  output$scminfo <- renderUI({ a <- rv$aud; if (is.null(a)) return(NULL)
    np <- sum(vapply(a, `[[`, 0L, "n_problem")); nl <- sum(vapply(a, `[[`, 0L, "n_look"))
    div(class = paste("alert py-2 px-2 small mt-2", if (np) "alert-warning" else if (nl) "alert-info" else "alert-success"),
        tags$b(sprintf("%d covariate search%s checked", length(a), if (length(a) > 1) "es" else "")), tags$br(),
        sprintf("%d check(s) did not pass, %d point(s) to look at, %d passed.", np, nl, sum(vapply(a, function(x) sum(x$checks$Result == "pass"), 0L))), tags$br(),
        paste(vapply(a, function(x) sprintf("%s: kept %s", basename(x$dir), pkr_or(paste(x$kept, collapse = ", "), "no relation")), ""), collapse = " | "),
        div(class = "mt-2", actionButton(session$ns("scm_show"), "Show the findings", class = "btn-sm btn-outline-secondary", icon = icon("list-check")))) })
  observeEvent(input$scm_show, { a <- rv$aud; if (is.null(a)) return()
    showModal(modalDialog(title = "Does the covariate search prove what it says?", size = "xl", easyClose = TRUE,
      lapply(a, function(x) tagList(
        tags$h6(basename(x$dir)),
        div(class = "small text-muted mb-1", sprintf("%d candidate fits; forward inclusion p < %s, backward elimination p > %s; the model kept: %s.",
                                                     x$n_fits, x$afwd, x$abwd, pkr_or(paste(x$kept, collapse = ", "), "no relation"))),
        renderTable(x$checks, striped = TRUE, bordered = TRUE),
        if (nrow(x$rows)) tagList(tags$b("The rows behind the findings"), renderTable(x$rows, striped = TRUE, bordered = TRUE)),
        tags$hr()))))
  })
  output$made_top <- renderUI({ r <- rv$made; if (is.null(r)) return(NULL)
    div(class = "d-flex gap-1 align-items-center flex-wrap small",
        span(class = "text-success fw-bold", "Report written: ", tags$code(basename(r$docx))),
        downloadButton(session$ns("dl_docx2"), "Word", class = "btn-sm btn-outline-primary"),
        actionButton(session$ns("open_html2"), "Open the HTML", class = "btn-sm btn-outline-secondary", icon = icon("globe")),
        actionButton(session$ns("open_dir2"), "Open folder", class = "btn-sm btn-outline-secondary", icon = icon("folder-open"))) })
  output$dl_docx2 <- downloadHandler(filename = function() basename(rv$made$docx), content = function(file) file.copy(rv$made$docx, file))
  observeEvent(input$open_html2, if (!is.null(rv$made)) utils::browseURL(rv$made$html))
  observeEvent(input$open_dir2, if (!is.null(rv$made)) { if (exists("pk_open_folder", mode = "function")) pk_open_folder(rv$made$dir, select = rv$made$docx) else utils::browseURL(rv$made$dir) })
  observeEvent(input$open_html, if (!is.null(rv$made)) utils::browseURL(rv$made$html))
  observeEvent(input$open_dir, if (!is.null(rv$made)) { if (exists("pk_open_folder", mode = "function")) pk_open_folder(rv$made$dir, select = rv$made$docx) else utils::browseURL(rv$made$dir) })
}) }

# ---- Word
pkr_render_docx <- function(B, file) {
  doc <- officer::read_docx()
  code_fp <- officer::fp_text(font.family = "Consolas", font.size = 7.5)
  pimg <- function(f) { d <- tryCatch(dim(png::readPNG(f, native = TRUE)), error = function(e) c(600, 900)); w <- 6.3; c(w, w * d[1] / d[2]) }
  for (b in B) {
    if (b$type == "title") {
      doc <- officer::body_add_par(doc, "", style = "Normal")
      doc <- officer::body_add_fpar(doc, officer::fpar(officer::ftext(b$text, officer::fp_text(font.size = 22, bold = TRUE, color = "#1F3864")),
                                                       fp_p = officer::fp_par(text.align = "center", padding.top = 120)))
      for (s in b$sub) doc <- officer::body_add_fpar(doc, officer::fpar(officer::ftext(s, officer::fp_text(font.size = 12)), fp_p = officer::fp_par(text.align = "center", padding.top = 6)))
      doc <- officer::body_add_break(doc)
    } else if (b$type == "toc") {
      doc <- officer::body_add_par(doc, "Table of contents", style = "heading 1")
      doc <- officer::body_add_par(doc, "(Word: right-click the table below > Update field to fill in the page numbers.)", style = "Normal")
      doc <- officer::body_add_toc(doc, level = 2); doc <- officer::body_add_break(doc)
    } else if (b$type == "h1") doc <- officer::body_add_par(doc, b$text, style = "heading 1")
    else if (b$type == "h2") doc <- officer::body_add_par(doc, b$text, style = "heading 2")
    else if (b$type == "h3") doc <- officer::body_add_fpar(doc, officer::fpar(officer::ftext(b$text, officer::fp_text(font.size = 11, bold = TRUE, color = "#2E5597")),
                                                                                fp_p = officer::fp_par(padding.top = 6, keep_with_next = TRUE)))
    else if (b$type == "p") doc <- officer::body_add_par(doc, b$text, style = "Normal")
    else if (b$type == "table") {
      doc <- officer::body_add_par(doc, b$cap, style = "table title")
      ft <- flextable::flextable(b$df); ft <- flextable::theme_booktabs(ft)
      ft <- flextable::fontsize(ft, size = if (ncol(b$df) > 8) 6.5 else 8, part = "all"); ft <- flextable::bold(ft, part = "header")
      ft <- flextable::autofit(ft); ft <- flextable::fit_to_width(ft, 6.5)
      if (!is.null(b$note)) ft <- flextable::add_footer_lines(ft, b$note)
      ft <- flextable::fontsize(ft, size = 7, part = "footer")
      doc <- flextable::body_add_flextable(doc, ft); doc <- officer::body_add_par(doc, "", style = "Normal")
    } else if (b$type == "img") { wh <- pimg(b$file); if (wh[2] > 8.5) wh <- wh * 8.5 / wh[2]
      doc <- officer::body_add_img(doc, b$file, width = wh[1], height = wh[2], style = "centered")
      doc <- officer::body_add_par(doc, b$cap, style = "graphic title")
    } else if (b$type == "code") {
      if (!is.null(b$cap)) doc <- officer::body_add_par(doc, b$cap, style = "table title")
      for (ln in gsub("\t", "    ", b$text)) doc <- officer::body_add_fpar(doc, officer::fpar(officer::ftext(if (nzchar(ln)) ln else " ", code_fp),
                                                                                             fp_p = officer::fp_par(padding = 0, line_spacing = 1)))
      doc <- officer::body_add_par(doc, "", style = "Normal")
    }
  }
  print(doc, target = file); invisible(file)
}

# ---- HTML (one self-contained file: figures embedded)
pkr_render_html <- function(B, file, title) {
  esc <- function(x) { x <- gsub("&", "&amp;", x, fixed = TRUE); x <- gsub("<", "&lt;", x, fixed = TRUE); gsub(">", "&gt;", x, fixed = TRUE) }
  tbl <- function(df) paste0("<table><thead><tr>", paste0("<th>", esc(names(df)), "</th>", collapse = ""), "</tr></thead><tbody>",
                             paste0(apply(df, 1, function(r) paste0("<tr>", paste0("<td>", esc(ifelse(is.na(r), "", r)), "</td>", collapse = ""), "</tr>")), collapse = ""), "</tbody></table>")
  hs <- which(vapply(B, function(b) b$type %in% c("h1", "h2"), FALSE)); body <- character(0); k <- 0L
  toc <- paste0("<nav class='toc'><div class='toc-t'>Contents</div>", paste0(vapply(hs, function(i) sprintf("<a class='%s' href='#s%d'>%s</a>", B[[i]]$type, i, esc(B[[i]]$text)), ""), collapse = ""), "</nav>")
  for (i in seq_along(B)) { b <- B[[i]]
    body <- c(body, switch(b$type,
      title = paste0("<header><h1 class='title'>", esc(b$text), "</h1>", paste0("<div class='sub'>", esc(b$sub), "</div>", collapse = ""), "</header>"),
      toc = toc,
      h1 = sprintf("<h2 id='s%d'>%s</h2>", i, esc(b$text)), h2 = sprintf("<h3 id='s%d'>%s</h3>", i, esc(b$text)),
      h3 = paste0("<h4>", esc(b$text), "</h4>"),
      p = paste0("<p>", esc(b$text), "</p>"),
      table = paste0("<div class='cap'>", esc(b$cap), "</div><div class='tw'>", tbl(b$df), "</div>", if (!is.null(b$note)) paste0("<div class='note'>", esc(b$note), "</div>") else ""),
      img = paste0("<figure><img src='", base64enc::dataURI(file = b$file, mime = "image/png"), "'/><figcaption>", esc(b$cap), "</figcaption></figure>"),
      code = paste0(if (!is.null(b$cap)) paste0("<div class='cap'>", esc(b$cap), "</div>") else "", "<pre>", esc(paste(b$text, collapse = "\n")), "</pre>"))) }
  css <- "body{font-family:Segoe UI,Arial,sans-serif;margin:0;color:#222;line-height:1.45}
main{max-width:1100px;margin:0 auto;padding:24px 32px}
header{text-align:center;padding:40px 0 24px;border-bottom:3px solid #1F3864;margin-bottom:24px}
h1.title{color:#1F3864;font-size:30px;margin:0 0 12px}.sub{color:#444}
h2{color:#1F3864;border-bottom:1px solid #ccd;padding-bottom:4px;margin-top:36px}h3{color:#2E5597;margin-top:24px}
.toc{background:#f4f6fb;border:1px solid #dde;padding:12px 18px;margin:16px 0;columns:2}.toc-t{font-weight:600;margin-bottom:6px}
.toc a{display:block;text-decoration:none;color:#1F3864;font-size:14px}.toc a.h2{padding-left:16px;font-size:13px;color:#2E5597}
.cap{font-weight:600;margin:18px 0 6px;font-size:14px}.note{font-size:12px;color:#555;margin-top:4px}
.tw{overflow-x:auto}table{border-collapse:collapse;font-size:12px;width:100%}th{background:#1F3864;color:#fff;padding:5px 6px;text-align:left}
td{border-bottom:1px solid #e3e3ea;padding:4px 6px;vertical-align:top}tr:nth-child(even) td{background:#f8f9fc}
figure{margin:18px 0;text-align:center}figure img{max-width:100%;border:1px solid #ddd}figcaption{font-size:13px;color:#333;margin-top:6px}
pre{background:#f6f8fa;border:1px solid #e1e4e8;padding:10px;font-size:11.5px;overflow-x:auto;white-space:pre}"
  writeLines(c("<!DOCTYPE html><html><head><meta charset='utf-8'><title>", esc(title), "</title><style>", css, "</style></head><body><main>",
               body, sprintf("<p class='note'>Generated %s by the Interactive PK workflow.</p>", format(Sys.time(), "%Y-%m-%d %H:%M")), "</main></body></html>"),
             file, useBytes = TRUE)
  invisible(file)
}
#<<< QC whole file
