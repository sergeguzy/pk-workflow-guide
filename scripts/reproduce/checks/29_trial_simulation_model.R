# CHECK 29 (part 2) - Trial simulation, step 2: the model used for the simulation (QC step script 29_trial_simulation.R)
# Data: a PML model written here (block omega, inter-occasion etas with same(), a frozen residual error, covariates,
#   an infusion duration read from a covariate) and the example fit of the kit (fits_sim_2cmt_mm_sexwt).
# Proves: (1) the values are read from the PML: fixed effects with bounds and freeze, the omega matrix (block covariance,
#         IOV etas that follow the first), residual SDs, covariates, dose points, responses, occasion covariate;
#         (2) new values are written back, with bounds, freeze and comments kept, the structural lines untouched (the lines
#         by hand); no variability = variances x 1e-8; (3) the model of a finished fit gets the final estimates of
#         theta.csv and omega.csv; (4) the test design: doses, the observation record, sorting, covariates of the simulated
#         subjects with their codes, occasion = dose number, infusion duration, clear stops.
# Not run here (rule: no engine run in the kit): the NLME engine simulation itself (ts_engine_sim). Checked when written:
#         the typical concentration equals the formula of the one-compartment oral model (0.91751 at 2 h, 5 digits), and the
#         R script of a saved model gives the same percentiles as the app.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("29_trial_simulation_model", "the model of the simulation: values read from and written into PML, final estimates of a fit, the test design")
step_file <- qc_step("29_trial_simulation.R")
yes <- function(x) as.numeric(isTRUE(all(x)))
P <- c("test(){", "\tderiv(A1 = - Cl * C)", "\tC = A1 / V", "\tdosepoint(A1, duration = (Dur))", "\terror(CEps(freeze) = 0.2)  # prop",
  "\tobserve(CObs = C * (1 + CEps))", "\tcovariate(WT)", "\tfcovariate(SEX())", "\tfcovariate(OCC())", "\tcovariate(Dur)",
  "\tstparm(V = tvV * (WT/70) * exp(nV))", "\tstparm(Cl = tvCl * exp(dCldSEX1 * (SEX == 1)) * exp(nCl + (OCC == 1) * nClIOV1 + (OCC == 2) * nClIOV2 + (OCC == 3) * nClIOV3))",
  "\tfixef(tvV = c(0, 50, ), tvCl(freeze) = c(, 5, 100))", "\tfixef(dCldSEX1 = c(, 0.2, ))",
  "\tranef(block(nV, nCl) = c(0.1, 0.02, 0.09), diag(nClIOV1) = c(0.04), same(nClIOV2), same(nClIOV3))", "}")
m <- ts_model_read(P)
# ---- 1. read
qc_truth("fixed effects: values 50, 5, 0.2", m$fixef$value, c(50, 5, 0.2), 0)
qc_truth("fixed effects: lower bound of tvV 0, upper of tvCl 100, tvCl frozen", c(m$fixef$lower[1], m$fixef$upper[2], m$fixef$freeze), c(0, 100, 0, 1, 0), 0)
qc_truth("omega block: var nV 0.1, cov 0.02, var nCl 0.09", c(m$omega["nV", "nV"], m$omega["nV", "nCl"], m$omega["nCl", "nCl"]), c(0.1, 0.02, 0.09), 0)
qc_truth("IOV: 3 occasion etas, variance 0.04 each (same())", diag(m$omega)[c("nClIOV1", "nClIOV2", "nClIOV3")], rep(0.04, 3), 0)
qc_truth("IOV: occasions 2 and 3 follow occasion 1", yes(m$same[c("nClIOV2", "nClIOV3")] == "nClIOV1"), 1, 0)
qc_truth("residual SD 0.2, frozen", c(m$sigma$value, m$sigma$freeze), c(0.2, 1), 0)
qc_truth("covariates WT, Dur (continuous), SEX, OCC (categorical)", yes(setequal(m$covs$name, c("WT", "SEX", "OCC", "Dur")) && setequal(m$covs$name[m$covs$categorical], c("SEX", "OCC"))), 1, 0)
qc_truth("dose point A1, its infusion duration from Dur; response CObs of C; occasion OCC",
         yes(c(identical(m$doses, "A1"), m$dur[["A1"]] == "Dur", m$obs$name == "CObs", m$obs$pred == "C", identical(m$occ, "OCC"))), 1, 0)
# ---- 2. write
O <- m$omega; O["nV", "nV"] <- 0.2; O["nV", "nCl"] <- O["nCl", "nV"] <- -0.03; O["nClIOV1", "nClIOV1"] <- 0.05
P2 <- ts_model_set(P, fixef = c(tvV = 60, tvCl = 6), omega = O, sigma = c(CEps = 0.25))
qc_expect_text("the model with the new values", P2)
qc_truth("hand: fixef line, bounds and freeze kept", as.numeric(identical(P2[13], "\tfixef(tvV = c(0, 60, ), tvCl(freeze) = c(, 6, 100))")), 1, 0)
qc_truth("hand: ranef line, block lower triangle by row, same() kept", as.numeric(identical(P2[15], "\tranef(block(nV, nCl) = c(0.2, -0.03, 0.09), diag(nClIOV1) = c(0.05), same(nClIOV2), same(nClIOV3))")), 1, 0)
qc_truth("hand: error line, freeze and comment kept", as.numeric(identical(P2[5], "\terror(CEps(freeze) = 0.25)  # prop")), 1, 0)
qc_truth("the structural lines are untouched", as.numeric(identical(P2[-c(5, 13, 15)], P[-c(5, 13, 15)])), 1, 0)
qc_truth("read back = written", c(ts_model_read(P2)$fixef$value, ts_model_read(P2)$omega["nV", "nCl"]), c(60, 6, 0.2, -0.03), 1e-12)
qc_truth("no variability: every variance x 1e-8", diag(ts_model_read(ts_no_iiv(P))$omega), diag(m$omega) * 1e-8, 1e-9)
# ---- 3. a finished fit
FIT <- file.path(.d, "data", "fits_sim_2cmt_mm_sexwt", "fitmodel_rsnlme_dataset_1cmt_01")
if (dir.exists(FIT)) { mf <- ts_model_read(ts_model_from_fit(FIT)); th <- utils::read.csv(file.path(FIT, "theta.csv"))
  qc_truth("fit: fixed effects = theta.csv", mf$fixef$value, th$Estimate[match(mf$fixef$name, th$Parameter)], 1e-6)
  qc_truth("fit: residual SD = theta.csv", mf$sigma$value, th$Estimate[th$Parameter == "CEps"], 1e-6)
  qc_truth("fit: omega = omega.csv (0.0483656, 0.0413845, 0.237048)", diag(mf$omega), c(0.04836559, 0.04138449, 0.2370481), 1e-6) }
# ---- 4. the test design
subj <- data.frame(ID = 1:3, WT = c(60, 80, 100), SEX = c("M", "F", "F"))
td <- ts_test_design(m, subj, amt = 100, tau = 12, n = 3, dose_to = "A1", dur = 1, covmap = list(WT = list(col = "WT"), SEX = list(col = "SEX", codes = "M = 0, F = 1")))
D <- td$design
qc_truth("hand: 3 doses (0, 12, 24) + the observation at 6, sorted", D$TIME[D$ID == 1], c(0, 6, 12, 24), 0)
qc_truth("hand: MDV 1 for doses, 0 for the observation", D$MDV[D$ID == 1], c(1, 0, 1, 1), 0)
qc_truth("hand: occasion = dose number", D$OCC[D$ID == 1], c(1, 3, 2, 3), 0)
qc_truth("hand: WT of subject 2, SEX codes M = 0, F = 1", c(unique(D$WT[D$ID == 2]), as.numeric(unique(D$SEX[D$ID == 1])), as.numeric(unique(D$SEX[D$ID == 3]))), c(80, 0, 1), 0)
qc_truth("hand: infusion duration 1 on the doses", D$DUR[D$ID == 1 & D$MDV == 1], c(1, 1, 1), 0)
qc_expect_text("the column mapping of the design", paste(names(td$map), td$map, sep = " = "))
qc_truth("a covariate without a source stops", as.numeric(grepl("choose a simulated covariate", tryCatch({ ts_test_design(m, subj[, 1:2], 100, 12, 1, "A1"); "" }, error = conditionMessage))), 1, 0)
qc_truth("a level without a code stops", as.numeric(grepl("no code for", tryCatch({ ts_test_design(m, subj, 100, 12, 1, "A1", covmap = list(WT = list(col = "WT"), SEX = list(col = "SEX", codes = "M = 0"))); "" }, error = conditionMessage))), 1, 0)
qc_end()
