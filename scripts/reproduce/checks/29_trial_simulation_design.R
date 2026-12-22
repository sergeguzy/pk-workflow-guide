# CHECK 29 (part 3) - Trial simulation, step 3: the trial design (QC step script 29_trial_simulation.R)
# Data: a PML model written here (infusion duration from a covariate, IOV on 3 occasions, WT and SEX) and the example
#   covariates of the tab (SEX, REGION, WT, AGE, CRCL).
# Proves by hand: (1) dose lines -> dose times (loading dose then maintenance); sampling times absolute and after named
#         doses; clear stops; (2) the rows of one subject (template); (3) the rows of the trial: subjects per cohort,
#         amounts per kg (2 x WT of each subject), the entry condition (women only), occasions = doses so far, MDV and
#         the order of the rows, a template typed by the user used as it is; (4) the design saved as json and read back.
# Not run here (rule: no engine run in the kit): the NLME engine simulation of the trial (ts_trial_sim). Checked when
#         written: the typical concentrations equal the formula of the one-compartment oral model to the 6 digits of the
#         engine table, the replicates differ, and the R script of a saved design writes the same trial byte for byte.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("29_trial_simulation_design", "the trial design: doses, sampling times, cohorts, entry condition, amounts per kg, occasions, templates")
step_file <- qc_step("29_trial_simulation.R")
yes <- function(x) as.numeric(isTRUE(all(x)))
P <- c("test(){", "\tderiv(A1 = - Cl * C)", "\tC = A1 / V", "\tdosepoint(A1, duration = (Dur))", "\terror(CEps = 0.2)", "\tobserve(CObs = C * (1 + CEps))", "\tcovariate(WT)", "\tfcovariate(SEX())", "\tfcovariate(OCC())", "\tcovariate(Dur)",
  "\tstparm(V = tvV * (WT/70) * exp(nV))", "\tstparm(Cl = tvCl * exp(dCldSEX1 * (SEX == 1)) * exp(nCl + (OCC == 1) * nClIOV1 + (OCC == 2) * nClIOV2 + (OCC == 3) * nClIOV3))",
  "\tfixef(tvV = c(0, 50, ), tvCl = c(0, 5, ))", "\tfixef(dCldSEX1 = c(, 0.2, ))", "\tranef(block(nV, nCl) = c(0.1, 0.02, 0.09), diag(nClIOV1) = c(0.04), same(nClIOV2), same(nClIOV3))", "}")
m <- ts_model_read(P)
# ---- 1. doses and sampling
dts <- data.frame(amt = c("200", "100"), dose_to = "A1", start = c(0, 24), tau = c(0, 24), ndose = c(1, 3), dur = c(1, 0))
dt <- ts_dose_times(dts)
qc_truth("hand: 200 at 0 (1 h infusion), then 100 at 24, 48, 72 (times)", dt$time, c(0, 24, 48, 72), 0)
qc_truth("hand: dose numbers 1-4, infusion 1, 0, 0, 0", c(dt$k, dt$dur), c(1, 2, 3, 4, 1, 0, 0, 0), 0)
qc_truth("hand: sampling 0 and 168 + 0.5 and 2 h after doses 1 and 4", ts_sample_times("0, 168", "1, 4: 0.5, 2", dt), c(0, 0.5, 2, 72.5, 74, 168), 1e-12)
qc_truth("a dose number that does not exist stops", as.numeric(grepl("no dose number 9", tryCatch({ ts_sample_times("", "9: 1", dt); "" }, error = conditionMessage))), 1, 0)
# ---- 2. the rows of one subject
T0 <- ts_cohort_template(list(name = "A", n = 4, doses = dts, times = "1, 12", after = ""), m)
qc_expect_text("the rows of one subject (template)", utils::capture.output(print(T0)))
qc_truth("hand: 4 doses + 2 samples sorted by time", T0$TIME, c(0, 1, 12, 24, 48, 72), 0)
# ---- 3. the rows of the trial
sp <- ts_example(); sp$conts[[2]]$digits <- 0
des <- list(seed = 3L, occ = "dose", cohorts = list(
  list(name = "flat", n = 5, who = "", doses = data.frame(amt = "100", dose_to = "A1", start = 0, tau = 24, ndose = 3, dur = 0), times = "", after = "1, 3: 1, 4"),
  list(name = "per kg, women", n = 4, who = "SEX == 'F'", doses = data.frame(amt = "2 * WT", dose_to = "A1", start = 0, tau = 24, ndose = 3, dur = 0), times = "2, 50", after = "")))
cm <- list(WT = list(col = "WT"), SEX = list(col = "SEX", codes = "M = 0, F = 1"))
D <- ts_trial_rows(des, sp, m, cm)$data
qc_truth("9 subjects: 5 x 7 rows + 4 x 5 rows", c(length(unique(D$ID)), sum(D$COHORT == "flat"), sum(D$COHORT == "per kg, women")), c(9, 35, 20), 0)
w <- D[D$COHORT == "per kg, women" & !is.na(D$A1), ]
qc_truth("hand: per kg amount = 2 x WT of each subject", w$A1, 2 * w$WT, 1e-12)
qc_truth("entry condition: only women (SEX code 1)", yes(D$SEX[D$COHORT == "per kg, women"] == "1"), 1, 0)
f1 <- D[D$ID == 1, ]
qc_truth("hand: subject 1 times (doses 0, 24, 48; samples 1, 4, 49, 52)", f1$TIME, c(0, 1, 4, 24, 48, 49, 52), 0)
qc_truth("hand: occasion = number of doses so far", f1$OCC, c(1, 1, 1, 2, 3, 3, 3), 0)
qc_truth("hand: MDV (1 = dose)", f1$MDV, c(1, 0, 0, 1, 1, 0, 0), 0)
tp <- data.frame(TIME = c(0, 0, 1), A1 = c(50, NA, NA), CObs = c(NA, 1, 1), OCC = 1)
d2 <- ts_trial_rows(list(seed = 1, occ = "dose", cohorts = list(list(name = "T", n = 2, template = tp))), sp, m, cm)$data
qc_truth("a typed template is used as it is (2 subjects x 3 rows, dose 50, occasion 1)", c(nrow(d2), d2$A1[!is.na(d2$A1)], unique(d2$OCC)), c(6, 50, 50, 1), 0)
qc_truth("an impossible entry condition stops", as.numeric(grepl("meet", tryCatch({ d3 <- des; d3$cohorts[[2]]$who <- "WT > 1000"; ts_trial_rows(d3, sp, m, cm); "" }, error = conditionMessage))), 1, 0)
# ---- 4. json
if (qc_needs("jsonlite")) { des$covmap <- cm; r <- ts_design_load(ts_design_save(des, file.path(qc_tmp("json"), "d.json")))
  qc_truth("json round trip: the same rows of the trial", as.numeric(identical(ts_trial_rows(r, sp, m, r$covmap)$data, D)), 1, 0) }
qc_end()
