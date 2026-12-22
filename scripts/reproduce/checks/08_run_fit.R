# CHECK 08 - Fit of the model (QC step script 08_run_fit.R)
# Data: data/fits_sim_2cmt_mm_sexwt/ = the stored results of a real step-3 run on a SIMULATED study (data_nonmem/
#       sim_2cmt_lin_mm_sex_wt: 100 subjects, IV + oral, 2 compartments, linear + Michaelis-Menten elimination, WT and
#       SEX effects; true values in sim_2cmt_lin_mm_sex_wt_TRUE.txt). NO FIT IS RUN: the engine is never called.
# Proves: the estimation settings sent to the engine (method, iterations, ODE solver, standard errors ...) are built as
#         stated, with the default answers AND with other answers (QRPEM); they equal the ##ESTARGS line of the .mmdl
#         files that made the stored fits (independent: written by the original run); the simulation settings, the cores
#         file (.json) and the .bat file; the reading of a stored fit (fm_read_fit) gives the numbers of theta.csv /
#         omega.csv / Overall.csv read by hand; short model names and the ADDL / II / SS mapping follow their rules.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("08_run_fit", "estimation settings, cores / run files and reading of a stored fit (no fit is run)")
for (s in c("00_shared_questions_and_files.R", "03_exploratory_data_analysis.R", "06_structural_model.R", "07_parameter_settings.R")) qc_step(s)
qc_step("08_run_fit.R")
# answers to the console questions: taken in order from .qa ("" = Enter = the default); the questions asked are kept
.qa <- character(0); .qasked <- character(0)
.read_line <- function(prompt) { .qasked <<- c(.qasked, prompt); if (length(.qa)) { a <- .qa[1]; .qa <<- .qa[-1]; a } else "" }
P <- qc_data_path("fits_sim_2cmt_mm_sexwt")
estargs_of <- function(f) { l <- readLines(f, warn = FALSE); l[which(l == "##ESTARGS") + 1L] }

# 1. estimation settings, every question answered with Enter (defaults)
e1 <- ask_estargs()
qc_expect_text("estimation settings - defaults", e1)
qc_expect_text("questions asked - defaults", .qasked)
qc_truth("defaults = ##ESTARGS of the stored 1-compartment fit (original run)",
         as.numeric(identical(e1, estargs_of(file.path(P, "fitmodel_rsnlme_dataset_1cmt_01", "fitted_model.mmdl")))), 1, 0)
# nonlinear model: DVERK proposed -> same line as the stored 2-compartment linear + Michaelis-Menten fit
e2 <- ask_estargs(ode_default = "DVERK")
qc_truth("ODE DVERK = ##ESTARGS of the stored linear + MM fit (original run)",
         as.numeric(identical(e2, estargs_of(file.path(P, "fitmodel_rsnlme_dataset_2cmt_lin_mm_01", "fitted_model.mmdl")))), 1, 0)
# 2. other answers: QRPEM (choice 6), 50 iterations, Laplacian not asked, nonparametric step 500, no standard error (5 = None)
.qa <- c("6", "50", "", "", "5", "", "", "", "", "", "", "500", ""); .qasked <- character(0)
e3 <- ask_estargs()
qc_expect_text("estimation settings - QRPEM answers", e3)
hand3 <- "sort=FALSE method=QRPEM numIterations=50 ODE=MatrixExponent stdErr=None fastOptimization=TRUE iSample=300 impDist=Normal numBurnIn=0 MCPEM=FALSE runAllIterations=FALSE scramble=Owen numIterNonParametric=500"
qc_truth("QRPEM answers = line written by hand", as.numeric(identical(e3, hand3)), 1, 0, note = if (!identical(e3, hand3)) e3 else "")

# 3. simulation settings (defaults) and cores
.qa <- character(0)
s1 <- ask_simargs()
qc_truth("simulation settings - defaults = hand line", as.numeric(identical(s1, "numReplicates=100 seed=1234 sort=FALSE ODE=MatrixExponent")), 1, 0)
hc <- ask_cores()
qc_expect("cores - default answer", hc)
qc_truth("cores - default = 1 core, no MPI", c(hc$cores, as.numeric(hc$mode == "None")), c(1, 1), 0)
js <- host_json_lines(4L, "LOCAL_MPI")
qc_expect_text("host .json (4 cores, MPI)", js)
jj <- jsonlite::fromJSON(paste(js, collapse = "\n"))
qc_truth("host .json parses: cores_number 4, LOCAL_MPI", c(as.numeric(jj$cores_number), as.numeric(jj$parallel_mode == "LOCAL_MPI")), c(4, 1), 0)
qc_expect_text("run .bat (fit, 2 cores)", run_bat_lines("model_fit.mmdl", "model_fit_nlme_host.json", 2L, FALSE))
qc_truth("MPI detection gives TRUE or FALSE", as.numeric(is.logical(mpi_available()) && length(mpi_available()) == 1L), 1, 0)

# 4. a stored fit read back (2 compartments, linear + Michaelis-Menten): fm_read_fit vs the csv files read by hand
fd <- file.path(P, "fitmodel_rsnlme_dataset_2cmt_lin_mm_01")
r <- fm_read_fit(fd, list(err = "prop", V = NA, Cl = NA, Ka = NA))
qc_expect("fm_read_fit - estimates", r$est[c("V", "Cl", "Ka", "Vmax", "Km", "V2", "Cl2", "F", "prop")])
qc_expect("fm_read_fit - all thetas", r$est$th)
qc_expect("fm_read_fit - omega", r$est$om)
qc_expect("fm_read_fit - -2LL, nParm, RetCode, AIC", r[c("ofv", "npar", "ret", "aic")])
th <- utils::read.csv(file.path(fd, "theta.csv")); ov <- utils::read.csv(file.path(fd, "Overall.csv"), check.names = FALSE)
tv <- stats::setNames(th$Estimate, th$Parameter)
qc_truth("hand: V, Cl, Ka, Vmax, Km, V2, Cl2 = theta.csv", unlist(r$est[c("V", "Cl", "Ka", "Vmax", "Km", "V2", "Cl2")]),
         tv[c("tvV", "tvCl", "tvKa", "tvVmax", "tvKm", "tvV2", "tvCl2")], 1e-12)
qc_truth("hand: F = ilogit(tvlogitbio)", r$est$F, 1 / (1 + exp(-tv[["tvlogitbio"]])), 1e-12)
qc_truth("hand: proportional SD = CEps", r$est$prop, tv[["CEps"]], 1e-12)
qc_truth("hand: -2LL, nParm, RetCode, AIC = Overall.csv", unlist(r[c("ofv", "npar", "ret", "aic")]), c(ov[["-2LL"]], ov$nParm, ov$RetCode, ov$AIC), 1e-12)
qc_truth("hand: omega diagonal = omega.csv", r$est$om, c(0.131566814421394, 0.212554458723472, 0.158452217256156), 1e-12)
qc_truth("hand: omega matrix is diagonal (no covariance)", sum(abs(r$est$omfull[lower.tri(r$est$omfull)])), 0, 0)
qc_truth("no theta.csv -> NULL (nothing read)", as.numeric(is.null(fm_read_fit(qc_tmp("empty"), list()))), 1, 0)

# 5. names and mapping rules
long <- "a_very_long_model_name_with_many_words_2cmt_lin_mm_weib3lag"
sm <- fm_short_mname(long)
h <- sprintf("%04x", sum(utf8ToInt(long) * seq_len(nchar(long))) %% 65536L)
qc_truth("hand: long name -> first 35 characters + _ + 4-character code", as.numeric(identical(sm, paste0(sub("_+$", "", substr(long, 1, 35)), "_", h))), 1, 0, note = sm)
qc_truth("short name kept as is", as.numeric(identical(fm_short_mname("rsnlme_dataset_1cmt"), "rsnlme_dataset_1cmt")), 1, 0)
qc_expect_text("ADDL / II / SS mapping", c(fm_dosing_map(c("ID", "TIME", "AMT", "addl", "TAU", "SS")), "--", fm_dosing_map(c("ID", "ADDL")), "--"))
qc_truth("ADDL without II -> nothing mapped", length(fm_dosing_map(c("ID", "ADDL", "SS"))), 0, 0)
qc_truth(".fm_norm: trailing spaces, empty lines and '##DATA ../' removed",
         as.numeric(identical(.fm_norm(c("##DATA ../d.csv  ", "", "x = 1 ")), c("##DATA d.csv", "x = 1"))), 1, 0)
qc_end()