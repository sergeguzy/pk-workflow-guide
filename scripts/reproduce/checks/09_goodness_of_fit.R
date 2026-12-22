# CHECK 09 - Goodness-of-fit plots (QC step script 09_goodness_of_fit.R)
# Data: data/fits_sim_2cmt_mm_sexwt/ (stored results of a real fit on a SIMULATED study: 100 subjects, 2 compartments,
#       linear + Michaelis-Menten elimination; residuals.csv, Eta.csv of fit fitmodel_rsnlme_dataset_2cmt_lin_mm_01 and
#       the dataset rsnlme_dataset.csv). No fit is run: the plots are made from the stored tables.
# Proves: the GOF plots show exactly the columns of residuals.csv (DV, PRED, IPRED, CWRES, IWRES, time) - the data of each
#         plot is compared with residuals.csv read by hand; the CWRES summary printed is the mean / SD computed by hand;
#         the expected picture files are written; the ETA-versus-covariate plots use the etas of Eta.csv and one value
#         per subject of each covariate of the dataset (checked by hand for WT and SEX).
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("09_goodness_of_fit", "GOF plots and ETA-versus-covariate plots of a stored fit, their data checked against the csv files")
for (s in c("00_shared_questions_and_files.R", "03_exploratory_data_analysis.R", "06_structural_model.R")) qc_step(s)
qc_step("09_goodness_of_fit.R")
if (qc_needs(c("ggplot2", "gridExtra"))) {
  grDevices::pdf(NULL)                                   # plots printed to the screen go nowhere
  P <- qc_data_path("fits_sim_2cmt_mm_sexwt"); w <- qc_tmp("fit")
  fd <- file.path(w, "fitmodel_rsnlme_dataset_2cmt_lin_mm_01"); dir.create(fd, showWarnings = FALSE)
  file.copy(list.files(file.path(P, basename(fd)), full.names = TRUE), fd, overwrite = TRUE)
  out <- capture.output(m <- fm_show_gof(list(fit_dir = fd), "2 compartments, linear + MM"))
  allp <- fm_gof(fd, file.path(w, "GOF_again"))
  gd <- file.path(w, paste0("GOF_", basename(fd)))
  qc_expect_text("GOF files written", sort(list.files(gd)))
  qc_expect_text("plots made", names(allp))
  # the data of the plots = residuals.csv read by hand (finite DV, observation CObs)
  r <- utils::read.csv(file.path(fd, "residuals.csv")); r <- r[is.finite(r$DV), ]
  b <- ggplot2::ggplot_build(allp$DV_vs_PRED)$data[[1]]
  qc_truth("DV vs PRED: x = PRED, y = DV of residuals.csv", c(b$x, b$y), c(r$PRED, r$DV), 1e-12)
  b <- ggplot2::ggplot_build(allp$DV_vs_IPRED)$data[[1]]
  qc_truth("DV vs IPRED: x = IPRED, y = DV", c(b$x, b$y), c(r$IPRED, r$DV), 1e-12)
  b <- ggplot2::ggplot_build(allp$CWRES_vs_TIME)$data[[1]]
  qc_truth("CWRES vs time: x = IVAR, y = CWRES", c(b$x, b$y), c(r$IVAR, r$CWRES), 1e-12)
  b <- ggplot2::ggplot_build(allp$absIWRES_vs_IPRED)$data[[1]]
  qc_truth("|IWRES| vs IPRED: y = abs(IWRES)", b$y, abs(r$IWRES), 1e-12)
  dl <- r[r$DV > 0 & r$PRED > 0 & r$IPRED > 0, ]
  b <- ggplot2::ggplot_build(allp$DV_vs_PRED_log)$data[[1]]
  qc_truth("log plot: only DV, PRED, IPRED > 0 (log10 of PRED)", b$x, log10(dl$PRED), 1e-12)
  g <- grep("GOF CObs:", out, value = TRUE)
  qc_expect_text("CWRES summary printed", g)
  qc_truth("hand: printed CWRES mean, SD and number |CWRES| > 4",
           as.numeric(regmatches(g, gregexpr("-?[0-9]+\\.?[0-9]*", g))[[1]][c(1, 2, 3, 5)]),     # 4th number = the 4 of '|CWRES|>4'
           c(nrow(r), round(mean(r$CWRES), 2), round(stats::sd(r$CWRES), 2), sum(abs(r$CWRES) > 4)), 1e-12)
  # ETA versus covariates
  sdat <- utils::read.csv(file.path(P, "rsnlme_dataset.csv"), check.names = FALSE, stringsAsFactors = FALSE)
  e <- fm_eta_cov(fd, sdat, "ID", file.path(w, "ETA"), excl = c("Aa", "A1", "PK"), model_file = file.path(fd, "fitted_model.mmdl"))
  qc_expect_text("ETA vs covariate files", sort(list.files(file.path(w, "ETA"))))
  lc <- e$cont$data; lk <- e$cat$data
  qc_expect_text("covariates plotted (continuous | categorical)", c(unique(lc$cov), "|", unique(as.character(lk$cov))))
  qc_expect("ETA vs continuous covariates - data", data.frame(cov = lc$cov, eta = lc$eta, x = lc$x, y = lc$y))
  et <- utils::read.csv(file.path(fd, "Eta.csv"))
  wt <- tapply(sdat$WT, sdat$ID, function(z) z[1]); sx <- tapply(sdat$SEX, sdat$ID, function(z) z[1])
  k <- lc$cov == "WT" & lc$eta == "nCl"
  qc_truth("hand: nCl vs WT = Eta.csv nCl against the first WT of each subject", c(lc$y[k], lc$x[k]), c(et$nCl, wt[as.character(et$ID)]), 1e-12)
  k <- as.character(lk$cov) == "SEX" & lk$eta == "nV"
  qc_truth("hand: nV vs SEX = Eta.csv nV against SEX of each subject", c(lk$y[k], as.numeric(as.character(lk$x[k]))), c(et$nV, sx[as.character(et$ID)]), 1e-12)
  invisible(grDevices::dev.off())
}
qc_end()