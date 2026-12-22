# CHECK 22 - GOF and VPC of a finished fit (QC step script 22_gof_and_vpc_of_a_fit.R)
# Data: (1) data/fits_sim_2cmt_mm_sexwt/ = stored fits of a SIMULATED study (residuals.csv, fitted model .rds of the final
#       covariate model); (2) a small VPC set SIMULATED here: 1-compartment IV bolus, 2 dose groups x 31 subjects,
#       6 sampling times, 201 replicates, in the layout the engine gives (obs: IVAR, DV, Strat1; sim: DV, STRAT1).
#       The engine VPC simulation (.dg_vpc -> vpcmodel) needs a fit and is not run; its summary and plots are.
# Proves: the GOF plots of a fit folder show the columns of residuals.csv (checked against the file read by hand) and
#         the printed CWRES summary is the hand mean / SD; the VPC summary (tidyvpc) per stratum and time bin gives the
#         observed median and the median of the simulated medians recomputed by hand (odd counts: exact middle values);
#         bins = the 6 sampling times; the strata labels; fit folders are recognised by residuals.csv and found two
#         levels down; model name and cores read from the folder names / .json; the categorical covariate SEX is read
#         from the stored fitted model (.rds) with its levels from the dataset.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("22_gof_and_vpc_of_a_fit", "GOF of a stored fit and VPC summary of a simulated set (hand medians); fit folder helpers")
qc_step("22_gof_and_vpc_of_a_fit.R")
.qa <- character(0); .qasked <- character(0)
.dg_read <- function(prompt) { .qasked <<- c(.qasked, prompt); if (length(.qa)) { a <- .qa[1]; .qa <<- .qa[-1]; a } else "" }
grDevices::pdf(NULL)
P <- qc_data_path("fits_sim_2cmt_mm_sexwt")
w <- qc_tmp("proj"); for (f in c("fitmodel_rsnlme_dataset_1cmt_01", "fitmodel_rsnlme_dataset_2cmt_lin_mm_01", "fitmodel_scm_f04_ClWT_01", "fitmodel_scm_f01_VWT_01")) {
  dir.create(file.path(w, "fits", f), recursive = TRUE); file.copy(list.files(file.path(P, f), full.names = TRUE), file.path(w, "fits", f)) }
# 1. folder helpers
fd <- file.path(w, "fits", "fitmodel_rsnlme_dataset_2cmt_lin_mm_01")
qc_truth("fit folder = has residuals.csv (f01 folder has none: no)", as.numeric(c(.dg_is_fit_dir(fd), .dg_is_fit_dir(file.path(w, "fits", "fitmodel_scm_f01_VWT_01")))), c(1, 0), 0)
qc_truth("fit folders found two levels below the project folder: the 3 with residuals.csv",
         as.numeric(identical(sort(basename(.dg_find_fit_dirs(w))), c("fitmodel_rsnlme_dataset_1cmt_01", "fitmodel_rsnlme_dataset_2cmt_lin_mm_01", "fitmodel_scm_f04_ClWT_01"))), 1, 0)
qc_truth("model name from the folder name; safe file names",
         as.numeric(c(identical(.dg_stem(fd), "rsnlme_dataset_2cmt_lin_mm"), identical(.dg_stem("fitmodel__01"), "model"), identical(.dg_safe("C Obs/2"), "C_Obs_2"))), c(1, 1, 1), 0)
qc_truth("cores: no .json -> 1", .dg_cores(fd), 1, 0)
file.copy(file.path(P, "rsnlme_dataset_2cmt_lin_mm_nlme_host.json"), file.path(w, "fits"))
nj <- 12L                                                  # cores_number of the stored .json
qc_truth("cores: from <model>_nlme_host.json next to the fit folder (12), at most the cores of this computer, 1 without MPI",
         .dg_cores(fd), if (.dg_mpi()) min(nj, parallel::detectCores(logical = TRUE)) else 1L, 0)
# 2. GOF
g <- .dg_gof(fd, file.path(w, "GOF"))
qc_expect_text("GOF files", sort(list.files(file.path(w, "GOF"))))
qc_expect_text("GOF plots", names(g$plots))
r <- utils::read.csv(file.path(fd, "residuals.csv")); r <- r[is.finite(r$DV), ]
b <- ggplot2::ggplot_build(g$plots[["CObs DV_vs_PRED"]])$data[[1]]
qc_truth("DV vs PRED plot data = residuals.csv (PRED, DV)", c(b$x, b$y), c(r$PRED, r$DV), 1e-12)
b <- ggplot2::ggplot_build(g$plots[["CObs CWRES_vs_TAD"]])$data[[1]]
qc_truth("CWRES vs time after dose plot data = residuals.csv (TAD, CWRES)", c(b$x, b$y), c(r$TAD, r$CWRES), 1e-12)
qc_truth("hand: GOF summary line", as.numeric(identical(g$info, sprintf("   CObs: %d observations, %d plots; CWRES mean %.2f, SD %.2f, |CWRES|>4: %d",
         nrow(r), 9L, mean(r$CWRES), stats::sd(r$CWRES), sum(abs(r$CWRES) > 4)))), 1, 0, note = g$info)
# 3. VPC summary on a small simulated set
if (qc_needs("tidyvpc")) {
  tms <- c(0.5, 1, 2, 4, 8, 12); ns <- 31L; R <- 201L
  des <- expand.grid(TIME = tms, ID = seq_len(2 * ns)); des$DOSE <- ifelse(des$ID <= ns, 100, 300)
  draw <- function() { cl <- 2 * exp(stats::rnorm(2 * ns, 0, 0.3)); v <- 20 * exp(stats::rnorm(2 * ns, 0, 0.2))
    with(des, DOSE / v[ID] * exp(-cl[ID] / v[ID] * TIME) * exp(stats::rnorm(nrow(des), 0, 0.1))) }
  obs <- data.frame(IVAR = des$TIME, DV = draw(), Strat1 = des$DOSE)
  sim <- data.frame(REPLICATE = rep(seq_len(R), each = nrow(des)), IVAR = rep(des$TIME, R), DV = unlist(lapply(seq_len(R), function(i) draw())), STRAT1 = rep(des$DOSE, R))
  vd <- qc_tmp("vpc")
  v <- .dg_vpc_one(obs, sim, "CObs", "DOSE", vd)
  st <- utils::read.csv(file.path(vd, "vpc_stats_CObs.csv"), stringsAsFactors = FALSE)
  qc_expect("VPC statistics (2 dose groups)", st[, c("strata", "qname", "xbin", "y", "lo", "md", "hi")])
  qc_expect_text("VPC files", sort(list.files(vd)))
  qc_truth("2 strata, labelled 'DOSE = 100' / 'DOSE = 300'; bins at the 6 times", as.numeric(c(v$n_strata == 2, identical(sort(unique(st$strata)), c("DOSE = 100", "DOSE = 300")),
           identical(sort(unique(st$xbin)), tms))), c(1, 1, 1), 0)
  k <- st$strata == "DOSE = 300" & st$qname == "q0.5" & st$xbin == 4
  ko <- obs$Strat1 == 300 & obs$IVAR == 4
  qc_truth("hand: observed median (DOSE 300, time 4; 31 values)", st$y[k], stats::median(obs$DV[ko]), 1e-12)
  smed <- vapply(seq_len(R), function(i) stats::median(sim$DV[sim$REPLICATE == i][ko]), 0)
  qc_truth("hand: median of the 201 simulated medians", st$md[k], stats::median(smed), 1e-12)
  qc_truth("hand: 95 % band of the simulated medians (quantile, any type within 2 %)", c(st$lo[k], st$hi[k]), stats::quantile(smed, c(0.025, 0.975), names = FALSE), 0.02)
  qc_truth("share of the observed percentiles inside their band is reported per percentile (3 values, 0..100)",
           as.numeric(length(v$check) == 3 && all(v$check >= 0 & v$check <= 100)), 1, 0)
  e <- tryCatch(.dg_vpc_one(obs, sim[-1, ], "CObs", character(0), vd), error = function(e) conditionMessage(e))
  qc_truth("simulated rows not a multiple of observed rows -> stops", as.numeric(grepl("not a multiple", e)), 1, 0)
}
# 4. categorical covariates of the stored fitted model
if (qc_needs("Certara.RsNLME")) {
  ft <- suppressMessages(.dg_load_fit(file.path(w, "fits", "fitmodel_scm_f04_ClWT_01")))
  cc <- .dg_cat_covariates(ft$model)
  dd <- utils::read.csv(file.path(P, "rsnlme_dataset.csv"))
  qc_truth("categorical covariate of the final covariate model = SEX with the levels of the dataset",
           as.numeric(identical(paste(cc$name, cc$column, cc$levels), paste("SEX SEX", sprintf("%d levels: %s", length(unique(dd$SEX)), paste(sort(unique(dd$SEX)), collapse = ", "))))), 1, 0,
           note = paste(cc$name, cc$column, cc$levels))
}
invisible(grDevices::dev.off())
qc_end()