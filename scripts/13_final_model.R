###############################################################################################
#  QC STEP 13 - Final model folder
#
#  Does:      Collects the final model, its estimates, plots and VPC in one folder.
#  Input:     The chosen fit
#  Output:    FINAL_MODEL/ with README_FINAL.txt
#  Check:     The estimates of FINAL_MODEL/ are those of the chosen fit folder
#
#  Source:    03_mdl_to_mmdl/step3_make_mmdl_from_mdl.R (copied word for word; do not edit
#             here)
#
#  Functions: fm_finalize, fm_final_extras
###############################################################################################

#>>> QC piece S31: lines 6075-6162 of step3_make_mmdl_from_mdl.R

# everything about the final model in ONE folder: csv results of the fit, GOF plots, VPC plots
fm_finalize <- function(fdir, m) {
  dir.create(fdir, showWarnings = FALSE, recursive = TRUE)
  fr <- file.path(fdir, "fit_results"); dir.create(fr, showWarnings = FALSE)
  csvs <- file.path(m$fit_dir, c("Overall.csv", "theta.csv", "omega.csv", "omega_stderr.csv", "thetaCorrelation.csv",
                                 "residuals.csv", "posthoc.csv", "Eta.csv"))
  file.copy(csvs[file.exists(csvs)], fr, overwrite = TRUE)
  if (!is.null(m$gof_dir) && dir.exists(m$gof_dir)) {
    g <- file.path(fdir, "GOF"); unlink(g, recursive = TRUE); dir.create(g)
    file.copy(list.files(m$gof_dir, "\\.(png|pdf)$", full.names = TRUE), g, overwrite = TRUE)
  }
  if (!is.null(m$vpc_dir) && dir.exists(m$vpc_dir)) {
    v <- file.path(fdir, "VPC"); unlink(v, recursive = TRUE); dir.create(v)
    file.copy(list.files(m$vpc_dir, "^VPC.*\\.png$|^vpc_.*stats.*\\.csv$", full.names = TRUE), v, overwrite = TRUE)
  }
  writeLines(c("FINAL MODEL - everything in this folder",
               "  .mdl / .mmdl        : final model (initial values = final estimates), ready for Pirana",
               "  final_*.csv         : parameter estimates (SE, RSE%, 95% CI) and random effects (CV%, shrinkage)",
               "  fit_results/        : csv results of the final fit (Overall, theta, omega, residuals, posthoc, ...)",
               "  GOF/                : GOF plots of the final fit",
               "  VPC/                : VPC plots + statistics of the final fit",
               paste("  from the fit folder :", normalizePath(m$fit_dir, winslash = "/"))),
             file.path(fdir, "README_FINAL.txt"))
  cat("   FINAL folder (model, csv results, GOF, VPC):", normalizePath(fdir, winslash = "/"), "\n")
  invisible(fdir)
}

# final questions for any fitted model: parameter table with SE? VPC (+ strata)?
# VPC strata:
#   own .mdl (from_mdl = TRUE): categorical covariates of the .mdl with a value for every subject
#   model built by step 3     : dataset columns with a value for every subject, not dosepoints / observations
fm_final_extras <- function(m, sdat, idcol, tcol, host, yscale, out_dir, label, from_mdl = FALSE, excl = character(0),
                            model_files = NULL, inplace = FALSE, final_dir = NULL) {
  if (ask_yn("Parameter estimates with standard errors (SE, RSE%, 95% CI, omegas, shrinkage)?", TRUE))
    m$par_file <- fm_param_table(m$fit_dir, out_dir)
  if (fm_has_nonpar(m$fit_dir)) {                       # the fit ran the nonparametric step: compare it with the normal distribution
    nd <- file.path(dirname(m$fit_dir), paste0("NONPARAMETRIC_", basename(m$fit_dir)))
    if (!is.null(tryCatch(fm_nonpar_report(m$fit_dir, nd), error = function(e) { cat("   nonparametric report failed:", conditionMessage(e), "\n"); NULL })))
      m$nonpar_dir <- nd
  }
  if (ask_yn(paste0("Likelihood profile of the fixed effects? (each one fixed at 13 values around its estimate, the others refitted:\n",
                    "  95% confidence intervals from the -2LL, compared with the SE-based ones; one fit per value -> takes a while)"), FALSE)) {
    nc <- if (is.list(host) && !is.null(host$cores)) host$cores else 1L
    pd <- file.path(dirname(m$fit_dir), paste0("profile_", basename(m$fit_dir)))
    pf <- tryCatch(fm_profile(m$fit_dir, pd, cores = nc),
                   error = function(e) { cat("   likelihood profile failed:", conditionMessage(e), "\n"); NULL })
    if (!is.null(pf)) m$prof_dir <- pd
  }
  if (ask_yn("Simulate new dosing regimens with this model (what if: other doses or intervals)?", FALSE)) {
    rg <- ask("Regimens, separated by ';' (each = amount, interval, number of doses[, infusion duration]):", "100, 24, 7; 50, 12, 14")
    ns <- ask_number("Virtual subjects per regimen (drawn from the subjects of the data)", 200, integer = TRUE, min = 1)
    lo <- ask_number("Target concentration: low (0 = none)", 0, min = 0); hi <- ask_number("Target concentration: high (0 = none)", 0, min = 0)
    sd <- file.path(dirname(m$fit_dir), paste0("simulation_", basename(m$fit_dir)))
    sr <- tryCatch(fm_simulate(m$fit_dir, sd, rg, nsub = ns, low = if (lo > 0) lo else NA, high = if (hi > 0) hi else NA),
                   error = function(e) { cat("   simulation failed:", conditionMessage(e), "\n"); NULL })
    if (!is.null(sr)) m$sim_dir <- sd
  }
  mk <- !is.null(model_files$mmdl) && fm_is_markov(model_files$mmdl)
  if (mk) cat("   Continuous-time Markov model: its VPC needs the SIMULATION version of the model (the state drawn, not read from the data):\n",
               "  Model builder > Responses > Markov process > 'Simulate: Markov VPC' (after 'Take these estimates').\n")
  if (!mk && ask_yn("VPC of this model?", TRUE)) {
    hr(paste("VPC -", label))
    dcats <- fm_cats_of(sdat, idcol, excl = excl)      # value for every subject, not dosepoint / observation
    if (from_mdl) {
      mc <- fm_model_catcovs(m)
      inm <- dcats$name %in% mc$column
      # the model's categorical covariates first, then the OTHER dataset columns (e.g. ARM / dose group: the usual VPC
      # strata, even when they are not covariates of the model - they are declared in a _strata copy if chosen)
      dcats <- rbind(dcats[inm, , drop = FALSE], dcats[!inm, , drop = FALSE])
      cat(if (any(inm)) "VPC strata: categorical covariates of the model first, then the other dataset columns with a value for every subject:\n"
          else "VPC strata: dataset columns with a value for every subject (not dosepoints / observations):\n")
    } else cat("VPC strata (columns with a value for every subject, not dosepoints):\n")
    vst <- if (nrow(dcats)) eda_ask_strata(dcats, "VPC") else character(0)
    if (length(vst) && !is.null(model_files$mmdl)) {        # strata not declared in the model -> declare them
      newc <- setdiff(vst, fm_model_catcovs(m)$column)
      if (length(newc)) m$strata_files <- fm_add_catcovs(model_files$mmdl, model_files$mdl, newc, inplace = inplace)
    }
    # replicates: the time of the VPC grows with them (engine simulation + reading the simulated table)
    nsub <- length(unique(sdat[[idcol]]))
    nrep <- ask_number(sprintf("Number of VPC replicates (100 = quick; 200 or more for the report = about twice the time; %d subjects in the data)", nsub),
                       100, integer = TRUE, min = 20, max = 5000)
    m$vpc_dir <- fm_vpc(m, sdat, idcol, tcol, vst, host, yscale, label = label, nrep = as.integer(nrep))
  }
  if (!is.null(final_dir)) fm_finalize(final_dir, m)
  try(.s3_write_index(quiet = TRUE), silent = TRUE)
  m
}
#<<< QC piece S31
