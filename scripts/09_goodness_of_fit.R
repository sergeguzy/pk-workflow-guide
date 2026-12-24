###############################################################################################
#  QC STEP 09 - Goodness-of-fit plots (GOF)
#
#  Does:      Observed against predicted, weighted residuals against time and prediction,
#             random effects against covariates.
#  Input:     residuals.csv and Eta.csv of the fit folder
#  Output:    GOF_*.png, GOF_all.pdf, ETA_vs_COV_*.png
#  Check:     The columns plotted (DV, PRED, IPRED, CWRES) against residuals.csv
#
#  Source:    03_mdl_to_mmdl/step3_make_mmdl_from_mdl.R (copied word for word; do not edit
#             here)
#
#  Functions: fm_gof, fm_show_gof, fm_eta_cov
###############################################################################################

#>>> QC piece S13: lines 2970-3017 of step3_make_mmdl_from_mdl.R

# GOF from residuals.csv of a fit
fm_gof <- function(fit_dir, gof_dir) {
  f <- file.path(fit_dir, "residuals.csv")
  if (!file.exists(f) || !requireNamespace("ggplot2", quietly = TRUE)) { cat("   no residuals.csv (or no ggplot2) -> no GOF.\n"); return(invisible(NULL)) }
  r <- utils::read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
  for (cc in intersect(c("IVAR", "TAD", "PRED", "IPRED", "DV", "CWRES", "IWRES"), names(r))) r[[cc]] <- eda_num(r[[cc]])
  if (!"ObsName" %in% names(r)) r$ObsName <- "Obs"
  dir.create(gof_dir, showWarnings = FALSE, recursive = TRUE)
  gg <- ggplot2::ggplot; A <- ggplot2::aes; th <- ggplot2::theme_bw(base_size = 11)
  pts <- ggplot2::geom_point(alpha = 0.35, size = 1.2, colour = "grey25")
  smo <- ggplot2::geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = "red", linewidth = 0.9)
  idl <- ggplot2::geom_abline(slope = 1, intercept = 0, colour = "blue", linewidth = 0.8)
  hl <- list(ggplot2::geom_hline(yintercept = 0, colour = "blue", linewidth = 0.8),
             ggplot2::geom_hline(yintercept = c(-2, 2), colour = "blue", linetype = "dashed"))
  allp <- list()
  for (o in unique(r$ObsName)) {
    d <- r[r$ObsName == o & is.finite(r$DV), , drop = FALSE]
    P <- list(
      DV_vs_PRED  = gg(d, A(PRED, DV)) + pts + idl + smo + th + ggplot2::labs(title = paste(o, ": observed vs PRED"), x = "PRED", y = "Observed"),
      DV_vs_IPRED = gg(d, A(IPRED, DV)) + pts + idl + smo + th + ggplot2::labs(title = paste(o, ": observed vs IPRED"), x = "IPRED", y = "Observed"),
      CWRES_vs_PRED = gg(d, A(PRED, CWRES)) + pts + hl + smo + th + ggplot2::labs(title = paste(o, ": CWRES vs PRED")),
      CWRES_vs_TIME = gg(d, A(IVAR, CWRES)) + pts + hl + smo + th + ggplot2::labs(title = paste(o, ": CWRES vs time"), x = "Time"),
      absIWRES_vs_IPRED = gg(d, A(IPRED, abs(IWRES))) + pts + smo + th + ggplot2::labs(title = paste(o, ": |IWRES| vs IPRED"), y = "|IWRES|"),
      QQ_CWRES = gg(d, A(sample = CWRES)) + ggplot2::stat_qq(alpha = 0.35) + ggplot2::stat_qq_line(colour = "blue") + th +
        ggplot2::labs(title = paste(o, ": QQ plot of CWRES"), x = "Theoretical N(0,1)", y = "CWRES"))
    dl <- d[d$DV > 0 & d$PRED > 0 & d$IPRED > 0, , drop = FALSE]
    if (nrow(dl) > 5) {
      P$DV_vs_PRED_log  <- gg(dl, A(PRED, DV)) + pts + idl + smo + th + ggplot2::scale_x_log10() + ggplot2::scale_y_log10() +
        ggplot2::labs(title = paste(o, ": observed vs PRED (log-log)"), x = "PRED", y = "Observed")
      P$DV_vs_IPRED_log <- gg(dl, A(IPRED, DV)) + pts + idl + smo + th + ggplot2::scale_x_log10() + ggplot2::scale_y_log10() +
        ggplot2::labs(title = paste(o, ": observed vs IPRED (log-log)"), x = "IPRED", y = "Observed")
    }
    for (n in names(P)) suppressMessages(suppressWarnings(ggplot2::ggsave(file.path(gof_dir, sprintf("GOF_%s_%s.png", o, n)), P[[n]], width = 7, height = 6, dpi = 130)))
    if (requireNamespace("gridExtra", quietly = TRUE)) {
      g <- suppressMessages(suppressWarnings(gridExtra::arrangeGrob(grobs = P[c("DV_vs_PRED", "DV_vs_IPRED", "CWRES_vs_PRED", "CWRES_vs_TIME", "absIWRES_vs_IPRED", "QQ_CWRES")], ncol = 3)))
      suppressMessages(ggplot2::ggsave(file.path(gof_dir, sprintf("GOF_%s_panel.png", o)), g, width = 16, height = 10, dpi = 110))
    }
    cw <- d$CWRES[is.finite(d$CWRES)]
    cat(sprintf("   GOF %s: %d observations; CWRES mean %.2f, SD %.2f, |CWRES|>4: %d\n", o, nrow(d), mean(cw), stats::sd(cw), sum(abs(cw) > 4)))
    allp <- c(allp, P)
  }
  grDevices::pdf(file.path(gof_dir, "GOF_all.pdf"), width = 8, height = 7)
  for (p in allp) suppressMessages(suppressWarnings(print(p)))
  grDevices::dev.off()
  for (n in c("DV_vs_PRED", "DV_vs_IPRED", "CWRES_vs_TIME", "QQ_CWRES")) if (!is.null(allp[[n]])) suppressMessages(suppressWarnings(print(allp[[n]])))
  invisible(allp)
}
#<<< QC piece S13
#>>> QC piece S29: lines 5819-5894 of step3_make_mmdl_from_mdl.R

# GOF: plots saved, panel shown in the Plots pane AND opened in front
fm_show_gof <- function(m, label, all = FALSE) {
  gof_dir <- file.path(dirname(m$fit_dir), paste0("GOF_", basename(m$fit_dir)))
  hr(paste("GOF -", label))
  allp <- fm_gof(m$fit_dir, gof_dir)
  if (!is.null(allp) && requireNamespace("gridExtra", quietly = TRUE)) {
    main <- intersect(c("DV_vs_PRED", "DV_vs_IPRED", "CWRES_vs_PRED", "CWRES_vs_TIME", "absIWRES_vs_IPRED", "QQ_CWRES"), names(allp))
    if (all) for (p in allp) suppressMessages(suppressWarnings(print(p)))
    suppressMessages(suppressWarnings(gridExtra::grid.arrange(grobs = allp[main], ncol = 3, top = paste("GOF -", label))))
  }
  pan <- list.files(gof_dir, "_panel\\.png$", full.names = TRUE)
  if (length(pan) && interactive() && !isTRUE(.S3$muted) && .Platform$OS.type == "windows") try(shell.exec(pan[1]), silent = TRUE)
  cat("   GOF plots:", gof_dir, "\n   (the GOF panel is in the RStudio Plots pane and opens as a picture)\n")
  m$gof_dir <- gof_dir
  try(.s3_write_index(quiet = TRUE), silent = TRUE)      # keep RESULTS_INDEX.txt up to date
  invisible(m)
}

# ETA versus COVARIATES (after a fit): every between-subject random effect (Eta.csv; the IOV etas are left out)
# against every covariate of the subject = the columns the model declares (covariate / fcovariate) and the other
# numeric dataset columns that are constant within each subject (not structural, not doses / observations).
# Continuous (> 6 values): scatter + loess + zero line; categorical: boxplots. Saved as ETA_vs_COV_*.png next to the GOF.
fm_eta_cov <- function(fit_dir, sdat, idcol, out_dir, excl = character(0), model_file = NULL) {
  f <- file.path(fit_dir, "Eta.csv")
  if (!file.exists(f) || !requireNamespace("ggplot2", quietly = TRUE) || is.null(sdat) || !idcol %in% names(sdat)) {
    cat("   no Eta.csv (or no dataset) -> no ETA-versus-covariate plots.\n"); return(invisible(NULL)) }
  et <- utils::read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
  en <- setdiff(names(et), c("Scenario", "ID", idcol)); en <- en[!grepl("_shrinkage$|IOV[0-9]*$", en)]
  idc <- if ("ID" %in% names(et)) "ID" else idcol
  if (!length(en) || !idc %in% names(et)) { cat("   no random effect in Eta.csv -> no ETA-versus-covariate plots.\n"); return(invisible(NULL)) }
  if ("Scenario" %in% names(et)) et <- et[et$Scenario == et$Scenario[1], , drop = FALSE]
  # declared covariates of the model
  decl <- character(0)
  if (!is.null(model_file) && file.exists(model_file)) { tx <- paste(readLines(model_file, warn = FALSE), collapse = "\n")
    mm <- unlist(regmatches(tx, gregexpr("\\bf?covariate\\s*\\(([^)]*\\)?)\\)", tx)))
    decl <- unique(trimws(unlist(strsplit(gsub("\\(\\)", "", sub("^f?covariate\\s*\\((.*)\\)$", "\\1", mm)), ",")))) }
  num <- function(v) suppressWarnings(as.numeric(as.character(v)))
  id <- as.character(sdat[[idcol]])
  cand <- setdiff(names(sdat), c(idcol, excl))
  cand <- cand[toupper(cand) %in% toupper(decl) | (!toupper(cand) %in% EDA_STRUCT & !grepl(EDA_TIMELIKE, toupper(cand)) &
               !grepl("_NM$|^RATE|^DUR|^AMT|^PH_|^MDV|^EVID|^CMT|^DVID|ORIG|OBS$|^A[0-9a]+$", toupper(cand)))]
  cv <- list()
  for (cc in cand) { v <- num(sdat[[cc]]); ok <- is.finite(v); if (!any(ok)) next
    per <- tapply(v[ok], id[ok], function(z) length(unique(z)))
    if (any(per > 1)) next                                    # time-varying (e.g. occasion): not a subject covariate
    cv[[cc]] <- tapply(v[ok], id[ok], function(z) z[1]) }
  if (!length(cv)) { cat("   no subject covariate in the dataset -> no ETA-versus-covariate plots.\n"); return(invisible(NULL)) }
  ids <- as.character(et[[idc]])
  long <- do.call(rbind, lapply(names(cv), function(cc) do.call(rbind, lapply(en, function(e)
    data.frame(cov = cc, eta = e, x = unname(cv[[cc]][ids]), y = num(et[[e]]), stringsAsFactors = FALSE)))))
  long <- long[is.finite(long$x) & is.finite(long$y), , drop = FALSE]
  nu <- vapply(cv, function(z) length(unique(z)), 1L); cont <- names(nu)[nu > 6]; cats <- names(nu)[nu >= 2 & nu <= 6]
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  th <- ggplot2::theme_bw(base_size = 11) + ggplot2::theme(strip.text = ggplot2::element_text(face = "bold"))
  ht <- function(n) max(3, 2.2 * n)
  out <- list()
  if (length(cont)) { d <- long[long$cov %in% cont, , drop = FALSE]
    out$cont <- ggplot2::ggplot(d, ggplot2::aes(x, y)) + ggplot2::geom_hline(yintercept = 0, colour = "blue") +
      ggplot2::geom_point(alpha = 0.6, colour = "grey25") +
      ggplot2::geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = "red", linewidth = 0.9, span = 1) +
      ggplot2::facet_grid(eta ~ cov, scales = "free") + th +
      ggplot2::labs(title = "ETA versus continuous covariates", subtitle = "a trend (red) away from 0 (blue) = a candidate covariate effect", x = NULL, y = "ETA")
    suppressMessages(suppressWarnings(ggplot2::ggsave(file.path(out_dir, "ETA_vs_COV_continuous.png"), out$cont,
                                                      width = max(5, 3.2 * length(cont)), height = ht(length(en)), dpi = 120, limitsize = FALSE))) }
  if (length(cats)) { d <- long[long$cov %in% cats, , drop = FALSE]; d$x <- factor(d$x)
    out$cat <- ggplot2::ggplot(d, ggplot2::aes(x, y)) + ggplot2::geom_hline(yintercept = 0, colour = "blue") +
      ggplot2::geom_boxplot(outlier.shape = NA, fill = "#d6e4f0") + ggplot2::geom_jitter(width = 0.15, alpha = 0.5, size = 1) +
      ggplot2::facet_grid(eta ~ cov, scales = "free") + th +
      ggplot2::labs(title = "ETA versus categorical covariates", subtitle = "boxes shifted away from 0 = a candidate covariate effect", x = NULL, y = "ETA")
    suppressMessages(suppressWarnings(ggplot2::ggsave(file.path(out_dir, "ETA_vs_COV_categorical.png"), out$cat,
                                                      width = max(5, 3.2 * length(cats)), height = ht(length(en)), dpi = 120, limitsize = FALSE))) }
  for (p in out) suppressMessages(suppressWarnings(print(p)))
  cat(sprintf("   ETA versus covariates: %s x %s -> %s\n", paste(en, collapse = ", "), paste(c(cont, cats), collapse = ", "), out_dir))
  invisible(out)
}
#<<< QC piece S29
