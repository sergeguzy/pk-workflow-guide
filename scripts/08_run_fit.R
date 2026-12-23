###############################################################################################
#  QC STEP 08 - Fit of the model with the NLME engine (Certara.RsNLME)
#
#  Does:      Estimation settings, cores, the .mmdl file, the run itself, reading of the
#             results, early stop.
#  Input:     Model (.mdl), mapping, dataset
#  Output:    The .mmdl and the fit folder fitmodel_<model>_NN (Overall.csv, theta.csv,
#             omega.csv, residuals.csv ...)
#  Check:     Estimation method, iterations, standard error method and return code of the
#             run
#
#  Source:    03_mdl_to_mmdl/step3_make_mmdl_from_mdl.R (copied word for word; do not edit
#             here)
#
#  Functions: ask_estargs, ask_simargs, mpi_available, ask_cores, host_json_lines,
#             run_bat_lines, fm_read_fit, .fm_norm, fm_short_mname, fm_dosing_map, fm_fit,
#             .stop_bat_lines, .request_stop_early, run_metamodel_stoppable, fm_iter_read,
#             fm_stop_now_mmdl, fm_stop_now, fm_run_existing
###############################################################################################

#>>> QC piece S03: lines 982-1133 of step3_make_mmdl_from_mdl.R

# ----------------------------------------------------------------------------
# 5. Estimation settings (Phoenix "Run options")
# ----------------------------------------------------------------------------
ask_estargs <- function(ode_default = "MatrixExponent", method_default = "FOCE-ELS", niter_default = 1000, se_default = "Fisher-Score", np_default = 0) {
  hr("ESTIMATION SETTINGS  (press Enter to accept the defaults)")
  methods <- c("FOCE-ELS", "FOCE-LB", "FO", "Laplacian", "Naive-Pooled", "QRPEM", "IT2S-EM")
  method <- ask_choice("Estimation method:", methods, if (method_default %in% methods) method_default else "FOCE-ELS")
  niter  <- ask_number("Max number of iterations", niter_default, integer = TRUE, min = 0)
  if (ode_default != "MatrixExponent") cat("(the model may be nonlinear: MatrixExponent cannot be used -> default", ode_default, ")\n")
  ode    <- ask_choice("ODE solver:",
                       c("MatrixExponent", "DVERK", "DOPRI5", "AutoDetect", "Stiff", "LSODE"),
                       ode_default)
  fast   <- ask_yn("Fast optimization?", TRUE)
  ses    <- c("Fisher-Score", "Sandwich", "Hessian", "Auto-Detect", "None")
  se     <- ask_choice("Standard error method:", ses, if (se_default %in% ses) se_default else "Fisher-Score")
  args <- c(sort = "FALSE", method = method, numIterations = niter, ODE = ode,
            stdErr = se, fastOptimization = if (fast) "TRUE" else "FALSE")
  if (se != "None") {
    central <- ask_choice("SE finite difference:", c("Central", "Forward"), "Central")
    args["isCentralDiffStdErr"] <- if (central == "Central") "TRUE" else "FALSE"
    args["stepSizeStdErr"] <- ask_number("SE step size", 0.01, min = 0)
  }
  if (method %in% c("FOCE-ELS", "Laplacian")) {
    args["numIntegratePtsAGQ"] <- ask_number("N AGQ (adaptive Gaussian quadrature points)", 1, integer = TRUE, min = 1)
  }
  if (method == "QRPEM") {
    args["iSample"]   <- ask_number("QRPEM number of sample points", 300, integer = TRUE, min = 1)
    args["impDist"]   <- ask_choice("QRPEM importance sampling distribution:",
                                    c("Normal", "DoubleExponential", "Direct", "T", "Mixture-2", "Mixture-3"), "Normal")
    args["numBurnIn"] <- ask_number("QRPEM burn-in iterations", 0, integer = TRUE, min = 0)
    args["MCPEM"]     <- if (ask_yn("Use MCPEM (Monte-Carlo instead of quasi-random)?", FALSE)) "TRUE" else "FALSE"
    args["runAllIterations"] <- if (ask_yn("Run all iterations?", FALSE)) "TRUE" else "FALSE"
    args["scramble"]  <- ask_choice("Scrambling method:", c("Owen", "Tezuka-Faur", "None"), "Owen")
  }
  # NONPARAMETRIC step (Phoenix NPEM, as NONMEM $NONPARAMETRIC): run after the parametric fit, it replaces the normal
  # distribution of the random effects by a discrete one (support points = the subjects' etas, weights estimated)
  if (method != "Naive-Pooled") {
    np <- ask_number(paste0("Nonparametric step after the fit: number of iterations (0 = none, 500 = usual; the random-effect\n",
                            "  distribution is then estimated without assuming it is normal - useful for subgroups or skewed etas)"),
                     np_default, integer = TRUE, min = 0)
    if (np > 0) args["numIterNonParametric"] <- np
  }
  if (ask_yn("Change advanced options (ODE tolerances, PCWRES replicates, MAP-NP, ...)?", FALSE)) {
    args["rtolODE"]     <- ask_number("ODE relative tolerance", 1e-6, min = 0)
    args["atolODE"]     <- ask_number("ODE absolute tolerance", 1e-6, min = 0)
    args["maxStepsODE"] <- ask_number("ODE max steps", 50000, integer = TRUE, min = 1)
    args["numRepPCWRES"] <- ask_number("PCWRES replicates", 0, integer = TRUE, min = 0)
    args["numIterMAPNP"] <- ask_number("MAP-NP iterations", 0, integer = TRUE, min = 0)
    args["stepSizeLinearize"] <- ask_number("Linearization step size", 0.002, min = 0)
    args["numDigitLaplacian"] <- ask_number("Laplacian digits of precision", 7, integer = TRUE, min = 1)
    args["numDigitBlup"] <- ask_number("BLUP digits of precision", 13, integer = TRUE, min = 1)
    args["allowSyntheticGradient"] <- if (ask_yn("Allow synthetic gradient?", FALSE)) "TRUE" else "FALSE"
    args["sort"] <- if (ask_yn("Sort input data?", FALSE)) "TRUE" else "FALSE"
  }
  paste(paste0(names(args), "=", args), collapse = " ")
}

ask_simargs <- function() {
  hr("SIMULATION SETTINGS")
  nrep <- ask_number("Number of replicates", 100, integer = TRUE, min = 1)
  seed <- ask_number("Random seed", 1234, integer = TRUE)
  ode  <- ask_choice("ODE solver:", c("MatrixExponent", "DVERK", "DOPRI5", "AutoDetect", "Stiff"),
                     "MatrixExponent")
  args <- c(numReplicates = nrep, seed = seed, sort = "FALSE", ODE = ode)
  if (ask_yn("Change ODE tolerances / max steps?", FALSE)) {
    args["rtolODE"]     <- ask_number("ODE relative tolerance", 1e-6, min = 0)
    args["atolODE"]     <- ask_number("ODE absolute tolerance", 1e-6, min = 0)
    args["maxStepsODE"] <- ask_number("ODE max steps", 50000, integer = TRUE, min = 1)
  }
  paste(paste0(names(args), "=", args), collapse = " ")
}

# ----------------------------------------------------------------------------
# 5b. Cores / parallel host (not part of the .mmdl format)
# ----------------------------------------------------------------------------
mpi_available <- function() {
  if (.Platform$OS.type != "windows") return(nzchar(Sys.which("mpiexec")))
  # same MPI the NLME engine / Phoenix use: Certara's bundled MS-MPI,
  # located by the PhoenixMSMPIDir variable set by the Certara installer
  # (usually C:/Program Files (x86)/Certara/MPI)
  certara <- Sys.getenv("PhoenixMSMPIDir")
  bin <- Sys.getenv("MSMPI_BIN")
  (nzchar(certara) && file.exists(file.path(certara, "mpiexec.exe"))) ||
    file.exists(file.path(Sys.getenv("ProgramFiles(x86)", "C:/Program Files (x86)"),
                          "Certara", "MPI", "mpiexec.exe")) ||
    nzchar(Sys.which("mpiexec")) ||
    (nzchar(bin) && file.exists(file.path(bin, "mpiexec.exe"))) ||
    file.exists(file.path(Sys.getenv("ProgramFiles", "C:/Program Files"),
                          "Microsoft MPI", "Bin", "mpiexec.exe"))
}

ask_cores <- function() {
  hr("NUMBER OF CORES")
  n_avail <- tryCatch(parallel::detectCores(logical = TRUE), error = function(e) NA)
  cat("Cores on this computer:", if (is.na(n_avail)) "unknown" else n_avail, "\n")
  cat("1 = no parallelization. More than 1 uses MPI (splits the subjects over the cores).\n")
  n <- ask_number("Number of cores to use", 1, integer = TRUE, min = 1)
  if (!is.na(n_avail) && n > n_avail) {
    cat("  -> only", n_avail, "cores available; using", n_avail, "\n"); n <- n_avail
  }
  mode <- "None"
  if (n > 1) {
    mode <- "LOCAL_MPI"
    if (mpi_available()) {
      cat("  MPI found - the run will use", n, "cores.\n")
    } else {
      redist <- file.path(Sys.getenv("ProgramFiles", "C:/Program Files"),
                          "Certara", "Redistributables", "msmpisetup.exe")
      cat("\n  WARNING: MPI (mpiexec) was not found on this computer (neither Certara's\n",
          "  bundled MPI - variable PhoenixMSMPIDir - nor Microsoft MPI).\n",
          "  Runs with more than 1 core need it. Install it once",
          if (file.exists(redist)) paste0(" from:\n    ", normalizePath(redist, winslash = "/"), "\n")
          else " (download 'Microsoft MPI' from Microsoft).\n", sep = "")
      if (!ask_yn("  Keep the cores anyway (install MS-MPI before running)?", TRUE)) {
        n <- 1; mode <- "None"
      }
    }
  }
  list(cores = as.integer(n), mode = mode)
}

# json read by Certara.RsNLME::run_metamodel(nlme_hostPath = ...) - same
# fields as a Pirana NLME host profile
host_json_lines <- function(cores, mode) c(
  "{",
  '  "profile_name": "local",',
  '  "hostname": "localhost",',
  sprintf('  "os": "%s",', if (.Platform$OS.type == "windows") "Windows" else "Linux"),
  sprintf('  "parallel_mode": "%s",', mode),
  sprintf('  "cores_number": "%d"', cores),
  "}")

run_bat_lines <- function(mmdl_name, json_name, cores, sim) c(
  "@echo off",
  "REM =====================================================================",
  sprintf("REM  Runs %s  (%s)  with %d core(s).", mmdl_name, if (sim) "simulation" else "fit", cores),
  "REM  Same engine call as Pirana (Certara.RsNLME::run_metamodel).",
  "REM  Results go to a new sub-folder  fitmodel_<name>_NN  next to this file.",
  "REM  To change the cores: edit cores_number in the .json file.",
  "REM =====================================================================",
  "cd /d \"%~dp0\"",
  "set \"RSCRIPT=\"",
  "for /d %%D in (\"%ProgramFiles%\\R\\R-*\") do if exist \"%%D\\bin\\x64\\Rscript.exe\" set \"RSCRIPT=%%D\\bin\\x64\\Rscript.exe\"",
  "if not defined RSCRIPT for /d %%D in (\"%LOCALAPPDATA%\\Programs\\R\\R-*\") do if exist \"%%D\\bin\\x64\\Rscript.exe\" set \"RSCRIPT=%%D\\bin\\x64\\Rscript.exe\"",
  "if not defined RSCRIPT for /f \"delims=\" %%P in ('where Rscript.exe 2^>nul') do set \"RSCRIPT=%%P\"",
  "if not defined RSCRIPT ( echo Could not find R. & pause & exit /b 1 )",
  sprintf("\"%%RSCRIPT%%\" -e \"invisible(Certara.RsNLME::run_metamodel(mmdlfile = '%s', nlme_hostPath = normalizePath('%s', winslash = '/')))\"",
          mmdl_name, json_name),
  "echo.",
  "echo Finished. Results are in the newest fitmodel_* folder.",
  "pause")
#<<< QC piece S03
#>>> QC piece S11: lines 2880-2911 of step3_make_mmdl_from_mdl.R

# final estimates of a fit -> starting values of the next model
fm_read_fit <- function(fit_dir, est) {
  rd <- function(f) if (!file.exists(file.path(fit_dir, f))) NULL else tryCatch(utils::read.csv(file.path(fit_dir, f), check.names = FALSE, colClasses = "character"), error = function(e) NULL)
  ov <- rd("Overall.csv"); th <- rd("theta.csv"); om <- rd("omega.csv")
  if (is.null(th)) return(NULL)
  tv <- stats::setNames(eda_num(th$Estimate), th$Parameter)
  g <- function(n, d) if (!is.na(tv[n])) unname(tv[n]) else d
  e <- est
  e$V <- g("tvV", e$V); e$Cl <- g("tvCl", e$Cl); e$Ka <- g("tvKa", e$Ka)
  if (!is.na(tv["tvMTT"])) e$MTT <- unname(tv["tvMTT"]); if (!is.na(tv["tvNtr"])) e$Ntr <- unname(tv["tvNtr"])
  if (!is.na(tv["tvTlag"])) e$Tlag <- unname(tv["tvTlag"])
  for (p in c(fm_weib_pars(3, TRUE), paste0("Ka", 1:3), paste0("MDT", 1:3))) if (!is.na(tv[paste0("tv", p)])) e[[p]] <- unname(tv[paste0("tv", p)])  # Weibull / split / delay absorption
  if (!is.na(tv["tvVmax"])) e$Vmax <- unname(tv["tvVmax"]); if (!is.na(tv["tvKm"])) e$Km <- unname(tv["tvKm"])
  e$th <- tv[is.finite(tv)]                       # all thetas (covariate effects -> starting values of the next SCM step)
  for (j in 2:3) { e[[paste0("V", j)]] <- g(paste0("tvV", j), e[[paste0("V", j)]]); e[[paste0("Cl", j)]] <- g(paste0("tvCl", j), e[[paste0("Cl", j)]]) }
  if (!is.na(tv["tvlogitbio"])) e$F <- 1 / (1 + exp(-tv[["tvlogitbio"]]))
  # CEps = proportional SD in the proportional error model, else the additive SD
  if (identical(e$err, "prop")) e$prop <- g("CEps", e$prop) else { e$prop <- g("tvCMultStdev", e$prop); e$add <- g("CEps", e$add) }
  if (!is.null(om)) {
    etas <- setdiff(names(om), c("Scenario", "Label")); i0 <- which(om$Label == "Omega")[1]
    if (!is.na(i0)) {
      blk <- om[seq(i0 + 1, length.out = length(etas)), , drop = FALSE]; blk <- blk[blk$Label %in% etas, , drop = FALSE]
      e$om <- stats::setNames(vapply(seq_len(nrow(blk)), function(i) eda_num(blk[i, blk$Label[i]])[1], numeric(1)), blk$Label)
      # whole omega matrix (variances + covariances) -> initial values of blocks in the next model
      e$omfull <- matrix(vapply(blk$Label, function(r) vapply(blk$Label, function(cc) eda_num(blk[blk$Label == r, cc])[1], 0), numeric(length(blk$Label))),
                         nrow(blk), dimnames = list(blk$Label, blk$Label))
    }
  }
  list(est = e, ofv = if (!is.null(ov)) eda_num(ov[["-2LL"]])[1] else NA, npar = if (!is.null(ov)) eda_num(ov$nParm)[1] else NA,
       ret = if (!is.null(ov)) eda_num(ov$RetCode)[1] else NA, aic = if (!is.null(ov)) eda_num(ov$AIC)[1] else NA)
}
#<<< QC piece S11
#>>> QC piece S16: lines 3606-3697 of step3_make_mmdl_from_mdl.R

.fm_norm <- function(x) { x <- unlist(strsplit(paste(x, collapse = "\n"), "\n", fixed = TRUE)); x <- sub("[[:space:]]+$", "", x)
  x <- sub("^##DATA \\.\\./", "##DATA ", x)      # fits made with the older '../' path are still reused
  x[nzchar(x)] }

# write .mdl + .mmdl of an n-compartment model and fit it (an identical earlier fit is reused)
# model / run names short enough for the Windows 260-character path limit: the engine writes
#   <dir>/fitmodel_<name>_NN/GENyymmddhhmmss.ss/Shared/<files>  (also vpcmodel_ / bootstrap folders from the same name)
# -> at most 40 characters, and less when the folder is long; a 4-character code keeps shortened names unique
fm_short_mname <- function(mname, dir = "") {
  room <- min(40L, 150L - nchar(dir)); room <- max(room, 16L)
  if (nchar(mname) <= room) return(mname)
  h <- sprintf("%04x", sum(utf8ToInt(mname) * seq_len(nchar(mname))) %% 65536L)
  paste0(sub("_+$", "", substr(mname, 1L, room - 5L)), "_", h)
}
# repeated-dose columns of the dataset -> ##MAP ADDL=col II=col SS=col (= Phoenix addlcol() / iicol() / sscol());
# found by name (ADDL / ADDDOSE ..., II / TAU ..., SS); ADDL or SS only together with II. Engine-checked 2026-12-06.
fm_dosing_map <- function(cols) {
  f <- function(nms) { j <- match(toupper(nms), toupper(cols)); j <- j[!is.na(j)]; if (length(j)) cols[j[1]] else "" }
  a <- f(c("ADDL", "ADDDOSE", "ADDDOSES", "NADDL", "NADD", "ADD_DOSES")); i <- f(c("II", "TAU", "INTERVAL", "DOSINT", "DOSE_INT", "DOSING_INTERVAL"))
  s <- f(c("SS", "STEADYSTATE", "STEADY_STATE"))
  if (!nzchar(i) || (!nzchar(a) && !nzchar(s))) return(character(0))
  c(if (nzchar(a)) paste0("ADDL=", a), paste0("II=", i), if (nzchar(s)) paste0("SS=", s)) }
fm_fit <- function(ctx, est, ncmt, estargs, host, elim = "linear", cov = NULL, mname = NULL, desc = NULL, quiet = FALSE) {
  S <- ctx$S; M <- ctx$M; elim <- fm_elim_of(elim)
  estargs <- fm_fix_ode(estargs, elim)
  if (fm_abs_of(M$abs)$type %in% c("transit", "weibull", "delay") && grepl("ODE=MatrixExponent", estargs, fixed = TRUE)) {
    # a distributed delay needs AutoDetect (as the transit statement: it switches to a stiff solver when the shape gets large)
    sol <- if (fm_abs_of(M$abs)$type == "weibull") "DVERK" else "AutoDetect"
    cat(sprintf("   (transit / Weibull / distributed-delay absorption: MatrixExponent cannot be used -> ODE solver set to %s)\n", sol))
    estargs <- sub("ODE=MatrixExponent", paste0("ODE=", sol), estargs, fixed = TRUE)
  }
  if (is.null(mname)) mname <- sprintf("%s_%dcmt%s%s", ctx$stem, ncmt, fm_elim_tag(elim), fm_abs_tag(M$abs))
  mname <- fm_short_mname(mname, ctx$mdir)                       # Windows 260-character path limit (MPI: GEN.../Shared)
  if (is.null(desc) && fm_abs_of(M$abs)$type != "first")
    desc <- paste0(ncmt, "-compartment model, ", fm_elim_short(elim), " elimination, ", fm_abs_short(M$abs), " (step 3)")
  mdl_file <- file.path(ctx$mdir, paste0(mname, ".mdl")); mmdl_file <- file.path(ctx$mdir, paste0(mname, ".mmdl"))
  lines <- fm_mdl_lines(M, est, ncmt, elim)
  if (length(cov)) lines <- scm_apply(lines, cov, est)          # covariate relations (SCM)
  # parameter settings: carried ones always; the question (freeze / random effects / omega matrix) when not quiet
  lines <- if (quiet) fm_ps_apply(lines, .FMPS$ps, est) else fm_param_settings(lines, ctx, est, mname)
  writeLines(lines, mdl_file)
  # portable: the dataset sits NEXT TO the .mmdl and ##DATA is the bare file name,
  # so the .mmdl + dataset pair works wherever the two files are copied together
  if (!identical(tolower(normalizePath(dirname(S$path), winslash = "/")), tolower(ctx$mdir)))
    file.copy(S$path, ctx$mdir, overwrite = TRUE)
  cols <- names(S$data); mdv <- eda_find(cols, "MDV")
  map <- if (!is.null(M$custom$map)) M$custom$map else          # edited code: its own mapping
    c(paste0("id=", S$id), paste0("time=", S$time), fm_dp_map(ctx, M), if (M$inf) paste0("Dur=", M$durcol),
      paste0("CObs=", ctx$r), if (nzchar(mdv)) paste0("MDV=", mdv), fm_dosing_map(cols))
  if (length(cov)) map <- unique(c(map, vapply(cov, function(x) paste0(x$term, "=", x$col), "")))
  txt <- c(paste0("##Author: ", Sys.getenv("USERNAME", "consultant")),
           paste0("##Description: ", if (!is.null(desc)) desc else paste0(ncmt, "-compartment model, ", fm_elim_short(elim), " elimination (step 3; first estimates from the NCA of ", ctx$src, ", ", ctx$nca$route$label, ")"),
                  sprintf(" - cores: %d (%s; engine/Pirana: %s_nlme_host.json)", as.integer(host$cores), if (host$cores > 1) "MPI" else "no parallelization", mname)),
           paste0("##Based on: ", basename(mdl_file)), "",
           paste0("##DATA ", basename(S$path)), "",
           paste0("##MAP  ", paste(map, collapse = " ")), "",
           "##MODEL", lines, "", "##ESTARGS", estargs, "")
  writeLines(txt, mmdl_file); if (!is.null(.S3$tr_preset)) .S3$last_mmdl <- mmdl_file
  cat("Model files:", basename(mdl_file), "+", basename(mmdl_file), "  (", ctx$mdir, ")\n")
  json <- file.path(ctx$mdir, paste0(mname, "_nlme_host.json"))
  writeLines(host_json_lines(host$cores, host$mode), json)
  # same model already fitted (e.g. answers replayed)? -> reuse
  fd <- list.dirs(ctx$mdir, recursive = FALSE); fd <- fd[grepl(paste0("^fitmodel_", mname, "_[0-9]+$"), basename(fd))]
  same <- fd[vapply(fd, function(d) { f <- file.path(d, "fitted_model.mmdl")
    file.exists(f) && file.exists(file.path(d, "theta.csv")) && identical(.fm_norm(readLines(f, warn = FALSE)), .fm_norm(txt)) }, logical(1))]
  if (length(same)) {
    fit_dir <- same[1]; cat("   (this model was already fitted - results reused from", basename(fit_dir), ")\n")
  } else {
    ok <- tryCatch({ suppressMessages(Certara.RsNLME::read_mmdl(mmdl_file, directoryToRun = file.path(tempdir(), "fm_check"))); TRUE },
                   error = function(e) { cat("  VALIDATION ERROR:", conditionMessage(e), "\n"); FALSE })
    if (!ok) return(NULL)
    t0 <- Sys.time()
    run_metamodel_stoppable(mmdl_file, json)
    fd <- list.dirs(ctx$mdir, recursive = FALSE); fd <- fd[grepl(paste0("^fitmodel_", mname, "_[0-9]+$"), basename(fd))]
    if (!length(fd)) { cat("No fit folder found in", ctx$mdir, "\n"); return(NULL) }
    fit_dir <- fd[order(file.info(fd)$mtime, decreasing = TRUE)][1]
    cat(sprintf("\nFit finished in %.1f min -> %s\n", as.numeric(difftime(Sys.time(), t0, units = "mins")), fit_dir))
    if (!file.exists(file.path(fit_dir, "theta.csv"))) {
      ef <- list.files(fit_dir, "^err[0-9]*\\.txt$", full.names = TRUE)
      msg <- unique(unlist(lapply(ef, readLines, warn = FALSE))); msg <- msg[nzchar(trimws(msg))]
      cat("\nTHE FIT FAILED. Engine messages:\n", paste0("   ", utils::head(msg, 6)), sep = "\n")
      return(NULL)
    }
    writeLines(txt, file.path(fit_dir, "fitted_model.mmdl"))
  }
  rf <- fm_read_fit(fit_dir, est)
  if (!quiet) fm_report(fit_dir)
  res <- c(list(ncmt = ncmt, elim = elim, abs = M$abs, custom = M$custom, mdl = mdl_file, mmdl = mmdl_file, fit_dir = fit_dir, cov = cov), rf)
  if (!quiet) res <- fm_offer_edit(ctx, res, ncmt, estargs, host, elim, mname)    # edit the code -> fit again
  res
}
#<<< QC piece S16
#>>> QC piece S33: lines 6920-7106 of step3_make_mmdl_from_mdl.R

# ============================================================================
# NEXT RESPONSE (e.g. a metabolite) after the final model of the first one
#   A) a .mdl exists  -> window (.mdl + dataset), settings as before, run, GOF
#   B) no .mdl        -> expand the final model: post hoc (optional), new
#      response only or simultaneous, formation link (linear / saturable),
#      elimination (linear / saturable), error, preview + initial estimates,
#      fit, GOF, optional peripheral compartment + LRT, final choice
# ============================================================================

# ---- STOP EARLY: like Phoenix "Stop early". A file stop.txt in the running engine's folders makes
# the NLME engine finish the current iteration and write ALL the results (RetCode 6).
# (nlme.cmd = STOP would cancel the run WITHOUT results.) While a fit runs the R Console is busy, so
# the request comes from STOP_FIT_EARLY.bat (double-click) or the "Stop fit early" button of the app.
.stop_bat_lines <- function() c(
  "@echo off",
  "REM Stop the running NLME fit EARLY and KEEP the current results (like Phoenix 'Stop early').",
  "REM The engine finishes the current iteration, writes all the results (RetCode 6) and step 3 goes on.",
  "powershell -NoProfile -ExecutionPolicy Bypass -Command \"$n = 0; $root = '%~dp0'.TrimEnd('\\'); Get-ChildItem -LiteralPath $root -Recurse -Directory -Filter 'GEN*' -ErrorAction SilentlyContinue | ForEach-Object { $g = $_.FullName; @($g, (Split-Path $g -Parent)) + @(Get-ChildItem -LiteralPath $g -Recurse -Directory -ErrorAction SilentlyContinue | ForEach-Object { $_.FullName }) } | Select-Object -Unique | ForEach-Object { Set-Content -LiteralPath (Join-Path $_ 'stop.txt') -Value '' -ErrorAction SilentlyContinue; $n++ }; if ($n) { 'Stop early requested: the fit finishes its current iteration and returns the results.' } else { 'No running fit found in this folder.' }\"",
  "timeout /t 6")
.request_stop_early <- function(root) {           # same as the .bat, from R (used by the app)
  g <- list.dirs(root, recursive = TRUE); g <- g[grepl("^GEN", basename(g))]
  if (!length(g)) return(0L)
  d <- unique(c(g, dirname(g), unlist(lapply(g, list.dirs, recursive = TRUE))))
  for (x in d) try(file.create(file.path(x, "stop.txt")), silent = TRUE)
  length(d)
}
run_metamodel_stoppable <- function(mmdl_file, json) {
  if (basename(dirname(mmdl_file)) != "scm") fm_qc_files(dirname(mmdl_file))      # QC_THIS_RUN.R next to every fit
  root <- normalizePath(dirname(mmdl_file), winslash = "/")
  bat <- file.path(root, "STOP_FIT_EARLY.bat")
  try(writeLines(.stop_bat_lines(), bat), silent = TRUE)
  bd <- getOption("pkwf.bridge_dir")
  if (!is.null(bd)) try(writeLines(root, file.path(bd, "fit_running.txt")), silent = TRUE)
  cat("\n  To STOP EARLY and keep the current results (finishes the current iteration):\n",
      "    ", if (!is.null(bd)) "click 'Stop fit early' in the app, or " else "", "double-click  ",
      normalizePath(bat, winslash = "\\", mustWork = FALSE), "\n\n", sep = "")
  flush.console()
  on.exit(if (!is.null(bd)) unlink(file.path(bd, "fit_running.txt")), add = TRUE)
  sn <- file.path(root, "stop_now.txt"); unlink(sn)                  # written only by the button "Stop now" of the app
  res <- tryCatch(Certara.RsNLME::run_metamodel(mmdlfile = mmdl_file, nlme_hostPath = json),
                  error = function(e) if (file.exists(sn)) NULL else stop(e))
  # early stop? (RetCode 6) - and remove the request file so it never affects another run
  fd <- list.dirs(root, recursive = FALSE); fd <- fd[grepl("^fitmodel_", basename(fd))]
  if (length(fd)) {
    f <- fd[order(file.info(fd)$mtime, decreasing = TRUE)][1]
    st <- file.path(f, "stop.txt")
    if (file.exists(st)) {
      unlink(st)
      rc <- tryCatch(utils::read.csv(file.path(f, "Overall.csv"))$RetCode[1], error = function(e) NA)
      cat("\n  >>> STOPPED EARLY on your request", if (!is.na(rc)) sprintf("(RetCode %s)", rc) else "",
          "- the results of the last iteration are used.\n      (refine later in Pirana with the .mmdl if needed)\n")
    }
  }
  if (file.exists(sn)) { if (!is.null(bd)) unlink(file.path(bd, "fit_running.txt")); fm_stop_now(mmdl_file, json, root, sn) }
  invisible(res)
}

# ---- STOP NOW, use the last FINISHED iteration (a fit stuck inside an iteration: "Stop early" would wait for ever).
# The engine writes -2LL and the fixed effects of every finished iteration in progress.txt; the omegas, sigma, etas and tables
# only at the end. The button of the app copies that file to stop_now.txt and stops this engine only. Then, by choice:
#   1) the SAME fit again from the same starting values, limited to the finished iterations, no standard errors: the engine
#      repeats the same steps and writes ALL the results of the last finished iteration (-2LL compared with the saved one);
#   2) a NEW fit that starts from the fixed effects of that iteration (omegas and sigma: their starting values).
# progress.txt -> one row per finished iteration: Iteration, LL (log-likelihood), fixed effects
fm_iter_read <- function(txt) {
  b <- strsplit(paste(txt, collapse = " "), "(Iteration =", fixed = TRUE)[[1]][-1]
  cnt <- function(z, ch) lengths(regmatches(z, gregexpr(ch, z, fixed = TRUE)))
  b <- b[cnt(b, ")") > cnt(b, "(")]                                  # a block still being written is left out
  r <- lapply(b, function(z) { m <- regmatches(z, gregexpr("\\([A-Za-z_][A-Za-z0-9_]* = [^()]+\\)", z))[[1]]
    v <- suppressWarnings(as.numeric(sub("^.* = ([^()]+)\\)$", "\\1", m)))
    c(Iteration = suppressWarnings(as.numeric(sub("^\\s*([0-9]+).*$", "\\1", z))), stats::setNames(v, sub("^\\(([A-Za-z0-9_]+) = .*$", "\\1", m))) })
  r <- r[vapply(r, function(v) all(is.finite(v[c("Iteration", "LL")])), NA)]
  if (!length(r)) return(NULL)
  r <- r[lengths(r) == length(r[[1]])]
  as.data.frame(do.call(rbind, r), check.names = FALSE)
}
# the .mmdl of the fit after the stop. how = "same": at most k iterations (k = NA: number kept, the minimisation had ended), no
# standard errors; how = "restart": the starting values of the fixed effects = par (frozen ones and values outside the bounds: kept)
fm_stop_now_mmdl <- function(mm, how, k = NA, par = NULL) {
  if (how == "same") {
    i <- grep("^##ESTARGS", mm)[1]; j <- grep("^##", mm); e <- c(j[j > i], length(mm) + 1L)[1] - 1L; s <- seq.int(i + 1L, e)
    put <- function(key, val) { h <- s[grepl(paste0("\\b", key, "="), mm[s])]
      if (length(h)) mm[h] <<- sub(paste0("\\b", key, "=\\S+"), paste0(key, "=", val), mm[h]) else { h <- s[nzchar(trimws(mm[s]))][1]; mm[h] <<- paste0(mm[h], " ", key, "=", val) } }
    if (is.finite(k)) put("numIterations", as.integer(k)); put("stdErr", "None")
    return(mm)
  }
  bd <- fm_profile_fixefs(mm)
  for (nm in intersect(names(par), bd$name[!bd$freeze])) { b <- bd[match(nm, bd$name), ]; v <- par[[nm]]
    if (!is.finite(v) || (is.finite(b$lo) && v <= b$lo) || (is.finite(b$hi) && v >= b$hi)) next
    mm <- sub(sprintf("fixef\\(\\s*%s\\s*=\\s*c\\(([^,()]*),([^,()]*),([^,()]*)\\)\\s*\\)", nm), sprintf("fixef(%s = c(\\1, %s, \\3))", nm, format(v, digits = 6)), mm, perl = TRUE) }
  mm
}
fm_stop_now <- function(mmdl_file, json, root, sn) {
  it <- fm_iter_read(readLines(sn, warn = FALSE)); unlink(sn); .S3$stop_n <- n0 <- (.S3$stop_n %||% 0L) + 1L
  newest <- function() { d <- list.dirs(root, recursive = FALSE); d <- d[grepl("^fitmodel_", basename(d))]; if (length(d)) d[order(file.info(d)$mtime, decreasing = TRUE)][1] else "" }
  f <- newest()
  if (!nzchar(f) || file.exists(file.path(f, "theta.csv"))) { cat("\n  >>> The fit had just finished when you clicked Stop now: its results are complete.\n"); return(invisible()) }
  orig <- readLines(mmdl_file, warn = FALSE)
  if (is.null(it) || length(grep("^##ESTARGS", orig)) != 1L) { cat("\n  >>> STOPPED NOW on your request: no finished iteration can be used.\n"); return(invisible()) }
  lg <- file.path(f, "nlme7engine.log")                              # stuck AFTER the minimisation (standard errors, tables)?
  ended <- file.exists(lg) && any(grepl("optimization for engine .* terminated", readLines(lg, warn = FALSE)))
  g <- list.dirs(f, recursive = FALSE); unlink(g[grepl("^GEN", basename(g))], recursive = TRUE)     # working files of the stopped engine
  unlink(file.path(f, "Overall.csv")); utils::write.csv(it, file.path(f, "iterations_before_stop.csv"), row.names = FALSE)
  .s3_unmute()
  la <- it[nrow(it), ]; k <- la$Iteration; ofv <- -2 * la$LL; par <- unlist(la[setdiff(names(la), c("Iteration", "LL"))])
  cat(sprintf("\n  >>> STOPPED NOW on your request. Last finished iteration: %d, -2LL %s\n", as.integer(k), format(round(ofv, 3), nsmall = 3)))
  if (ended) cat("      The minimisation had already ended: the engine was busy with the next step (standard errors, tables).\n")
  cat("      Fixed effects of that iteration:\n"); print(data.frame(Parameter = names(par), Value = signif(unname(par), 6)), row.names = FALSE)
  o <- c(sprintf("All the results of iteration %d (the same fit again, limited to these iterations, no standard errors)", as.integer(k)),
         "Restart: a new fit from these fixed effects (omegas and sigma from their starting values)", "Neither: no results for this fit")
  old <- .S3$nolog; .S3$nolog <- TRUE; on.exit(.S3$nolog <- old, add = TRUE)      # not recorded: a replay of the answers finds the finished fit
  ch <- match(ask_choice("The fit was stopped. What do you want to do?", o), o); .S3$nolog <- old
  if (ch == 3L) return(invisible())
  on.exit(writeLines(orig, mmdl_file), add = TRUE)                   # the model file keeps its own settings
  new <- fm_stop_now_mmdl(orig, c("same", "restart")[ch], if (ended) NA else k, par); writeLines(new, mmdl_file)
  run_metamodel_stoppable(mmdl_file, json)
  f2 <- newest(); ov <- tryCatch(utils::read.csv(file.path(f2, "Overall.csv"), check.names = FALSE), error = function(e) NULL)
  if (identical(f2, f) || is.null(ov) || !file.exists(file.path(f2, "theta.csv")) || .S3$stop_n != n0) return(invisible())
  d <- ov[["-2LL"]][1] - ofv
  msg <- if (ch == 2L) sprintf("Fit restarted from the fixed effects of iteration %d of a fit that was stopped (-2LL %.3f there). -2LL now %.3f, RetCode %s.", as.integer(k), ofv, ov[["-2LL"]][1], ov$RetCode[1]) else
    c(sprintf("%s: results of iteration %d of a fit that was stopped. No standard errors.", if (ended) "MINIMISATION ENDED" else "NOT CONVERGED", as.integer(k)),
      if (isTRUE(abs(d) < 0.01)) sprintf("Check: -2LL %.3f = the value saved at that iteration.", ov[["-2LL"]][1]) else
        sprintf("WARNING: -2LL %.3f, but %.3f was saved at that iteration (difference %.3f): not exactly the same iteration.", ov[["-2LL"]][1], ofv, d))
  cat("\n", paste0("  >>> ", msg, "\n"), sep = "")
  try({ writeLines(msg, file.path(f2, "STOPPED_FIT_NOTE.txt")); writeLines(new, file.path(f2, "settings_of_this_run.txt")) }, silent = TRUE)
  invisible()
}

# run an existing .mmdl now (results + GOF), next to the .mmdl
fm_run_existing <- function(mmdl_file, json, host, sim = FALSE, data_path = NULL, idcol = NULL, tcol = NULL, yscale = "Both", excl = character(0)) {
  if (!requireNamespace("Certara.RsNLME", quietly = TRUE)) { cat("Certara.RsNLME is not installed -> not run.\n"); return(NULL) }
  .S3$dirs$extra <- unique(c(.S3$dirs$extra, normalizePath(dirname(mmdl_file), winslash = "/")))   # for RESULTS_INDEX.txt
  hr(paste("RUNNING", basename(mmdl_file)))
  t0 <- Sys.time()
  run_metamodel_stoppable(mmdl_file, json)
  stem <- tools::file_path_sans_ext(basename(mmdl_file))
  fd <- list.dirs(dirname(mmdl_file), recursive = FALSE); fd <- fd[grepl(paste0("^fitmodel_", stem, "_[0-9]+$"), basename(fd))]
  if (!length(fd)) { cat("No result folder found next to", mmdl_file, "\n"); return(NULL) }
  fit_dir <- fd[order(file.info(fd)$mtime, decreasing = TRUE)][1]
  cat(sprintf("\nFinished in %.1f min -> %s\n", as.numeric(difftime(Sys.time(), t0, units = "mins")), fit_dir))
  if (sim) {
    st <- list.files(fit_dir, "\\.csv$"); cat("Simulation tables:", paste(st, collapse = ", "), "\n")
    return(invisible(list(fit_dir = fit_dir)))
  }
  if (!file.exists(file.path(fit_dir, "theta.csv"))) { cat("THE FIT FAILED - see the err*.txt files in", fit_dir, "\n"); return(NULL) }
  try(file.copy(mmdl_file, file.path(fit_dir, "fitted_model.mmdl"), overwrite = TRUE), silent = TRUE)   # the exact model of this fit (report, traceability)
  fm_report(fit_dir)
  is_cat <- fm_is_multi(mmdl_file)
  # categorical response (multi): the level map (codes of the model -> levels of the data) goes with every result folder
  catf <- file.path(dirname(mmdl_file), c("CATEGORY_MAP.csv", "READ_ME_CATEGORIES.txt")); catf <- catf[file.exists(catf)]
  if (length(catf)) try(file.copy(catf, fit_dir, overwrite = TRUE), silent = TRUE)
  if (is_cat) {
    hr(paste("CATEGORICAL RESPONSE -", basename(mmdl_file)))
    cat("   multi(): no residuals and no continuous GOF plots (the categorical VPC below shows the fit).\n")
    mp <- fm_cat_map_of(fit_dir)
    if (!is.null(mp) && nrow(mp)) { cat("   Levels of the model -> levels of your data (inverse of the recoding):\n")
      for (i in seq_len(nrow(mp))) cat(sprintf("      %s: code %s  ->  %s = %s\n", mp$response[i], mp$code[i], mp$column[i], mp$original[i])) }
    else cat("   The data levels are already 0, 1, 2 ... (no recoding).\n")
    m <- list(fit_dir = fit_dir)
  } else m <- fm_show_gof(list(fit_dir = fit_dir), basename(mmdl_file))
  if (!is.null(data_path) && length(idcol) == 1L && length(tcol) == 1L) {
    sdat <- utils::read.csv(data_path, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA", "."))
    if (grepl("^#", names(sdat)[1])) names(sdat)[1] <- sub("^#\\s*", "", names(sdat)[1])
    if (!is_cat || file.exists(file.path(fit_dir, "Eta.csv"))) {
      hr(paste("ETA VERSUS COVARIATES -", basename(mmdl_file)))
      try(fm_eta_cov(fit_dir, sdat, idcol, m$gof_dir %||% file.path(dirname(fit_dir), paste0("GOF_", basename(fit_dir))),
                     excl = excl, model_file = mmdl_file)) }
    stem0 <- tools::file_path_sans_ext(basename(mmdl_file))
    fdir0 <- file.path(dirname(mmdl_file), paste0("FINAL_", stem0)); dir.create(fdir0, showWarnings = FALSE)
    if (length(catf)) try(file.copy(catf, fdir0, overwrite = TRUE), silent = TRUE)
    file.copy(c(mmdl_file, data_path), fdir0, overwrite = TRUE)          # the .mmdl + its dataset ...
    mm0 <- readLines(file.path(fdir0, basename(mmdl_file)), warn = FALSE)   # ... reading the dataset in the same folder
    writeLines(sub("^##DATA .*$", paste0("##DATA ", basename(data_path)), mm0), file.path(fdir0, basename(mmdl_file)))
    m <- fm_final_extras(m, sdat, idcol, tcol, host, yscale, fdir0, stem0,
                         from_mdl = TRUE, excl = excl, model_files = list(mmdl = file.path(fdir0, basename(mmdl_file))), inplace = FALSE,
                         final_dir = fdir0)
  }
  if (is_cat) { mp <- fm_cat_map_of(fit_dir)
    if (!is.null(mp) && nrow(mp)) {
      hr("LEVEL MAP OF THE CATEGORICAL RESPONSE (model code -> your data)")
      for (o in unique(mp$response)) { z <- mp[mp$response == o, , drop = FALSE]
        cat(sprintf("   %s: %s\n", o, paste(sprintf("%s -> %s", z$code, z$original), collapse = ",  "))) }
      cat("   P(level >= k) and the VPC levels of the outputs are these codes. Saved as CATEGORY_MAP.csv + READ_ME_CATEGORIES.txt",
          "in the run, fit and FINAL folders.\n") } }
  invisible(m)
}
#<<< QC piece S33
