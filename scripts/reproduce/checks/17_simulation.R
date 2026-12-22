# CHECK 17 - Simulation of new dosing regimens (QC step script 17_simulation.R)
# Data: regimens typed as a user would (text) and as a table; the stored fit folder of a SIMULATED study
#       (data/fits_sim_2cmt_mm_sexwt/) only to show the stop when the fitted model (.rds) is missing.
# Proves (DETERMINISTIC PART ONLY): fm_simulate runs the NLME engine (simulation of the fitted model) and is NOT run here
#         (rule: no engine runs); its summary (Cmax, AUC, trough ...) is computed inside fm_simulate from the engine
#         table and cannot be called alone. What is checked: the regimen text is read into amount / interval / number of
#         doses / infusion duration exactly as typed (separators ';', new line, comma or spaces; comment lines ignored),
#         the labels shown in the tables and plots, and every wrong input stops with a clear message; a fit folder without
#         its .rds stops with "no fitted model".
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("17_simulation", "regimen reading and labels; error messages (the engine simulation itself is not run)")
qc_step("00_shared_questions_and_files.R")
qc_step("17_simulation.R")
r <- fm_sim_regimens("100, 24, 7; 50, 12, 14\n# a comment line\n200 24 3 1.5")
qc_expect("regimens read from text", r)
qc_truth("hand: amounts, intervals, doses, durations as typed", c(r$amt, r$tau, r$n, r$dur), c(100, 50, 200, 24, 12, 24, 7, 14, 3, 0, 0, 1.5), 0)
qc_truth("hand: labels", as.numeric(identical(r$label, c("100 every 24 x 7", "50 every 12 x 14", "200 every 24 x 3, infusion 1.5"))), 1, 0, note = paste(r$label, collapse = " | "))
r2 <- fm_sim_regimens(data.frame(amt = c(0.12345678, 1e6), tau = c(8, 168), n = c(21, 2)))
qc_truth("table input: duration 0 added", as.numeric(all(r2$dur == 0)), 1, 0)
qc_truth("hand: one regimen alone: 6 significant digits, no scientific notation",
         as.numeric(c(identical(fm_sim_regimens("0.12345678, 8, 21")$label, "0.123457 every 8 x 21"), identical(fm_sim_regimens("1e6, 168, 2")$label, "1000000 every 168 x 2"))), c(1, 1), 0)
# FINDING (cosmetic): the numbers of all regimens are formatted together (format() of a vector), so a small and a large
# amount in the same list give "1000000.000000 every 168 x 2". Kept here as the current behaviour.
qc_expect_text("labels of a 0.12345678 and a 1e6 regimen given together (current behaviour)", r2$label)
er <- function(x) tryCatch({ fm_sim_regimens(x); "no error" }, error = function(e) conditionMessage(e))
msgs <- c(er("100, 24"), er("100, abc, 7"), er("0, 24, 7"), er("100, 24, 0"), er(""), er(data.frame(amt = 1, tau = -1, n = 1)))
qc_expect_text("error messages for wrong regimens", msgs)
qc_truth("every wrong input stops (6 of 6)", sum(msgs != "no error"), 6, 0)
P <- qc_data_path("fits_sim_2cmt_mm_sexwt")
e <- tryCatch({ fm_simulate(file.path(P, "fitmodel_rsnlme_dataset_1cmt_01"), qc_tmp("sim"), "100, 24, 7"); "no error" }, error = function(e) conditionMessage(e))
qc_truth("fit folder without .rds -> 'no fitted model (.rds)' (nothing simulated)", as.numeric(grepl("^no fitted model \\(.rds\\) in ", e)), 1, 0, note = sub(" in .*$", "", e))
qc_end()