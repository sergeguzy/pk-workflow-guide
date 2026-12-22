# CHECK 29 (part 7) - Trial simulation, step 7: enrollment across sites (QC step script 29_trial_simulation.R)
# Data: regions written here (Poisson-gamma recruitment; Anisimov and Fedorov, Statistics in Medicine 2007).
# Proves against theory: (1) all sites open at the lag, fixed rates: the month of the N-th patient = lag + Gamma(N, total
#         rate) (mean and SD); enrollment stops at the target; (2) screen failure scales the rate; (3) the site rates are
#         gamma with the mean and CV asked; (4) uniform and logistic opening (truncated at the lag) follow their CDF;
#         (5) site closure: the share closing within a year; (6) Poisson counts: expected patients by a month = sum of
#         sites x rate x open time, variance = mean, shares by region; (7) summary, curves, target not reached; seed;
#         stops; json round trip.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("29_trial_simulation_enrollment", "enrollment across sites: site opening, Poisson-gamma recruitment, closure, time to target")
step_file <- qc_step("29_trial_simulation.R")
yes <- function(x) as.numeric(isTRUE(all(x)))
reg <- function(...) { d <- data.frame(region = "R1", sites = 10, lag = 2, opening = "all", open_a = 0, open_b = 0, rate = 1, cv = 0, screen_fail = 0, closure = 0, stringsAsFactors = FALSE); a <- list(...); for (k in names(a)) d[[k]] <- a[[k]]; d }
E <- ts_enr_simulate(reg(), target = 50, horizon = 100, reps = 3000, seed = 1); t <- ts_enr_reps(E)[["Month target reached"]]
qc_truth("theory: mean month of the 50th patient = 2 + 50 / 10 (|z| < 3)", as.numeric(abs(mean(t) - 7) / (sqrt(50) / 10 / sqrt(3000)) < 3), 1, 0)
qc_truth("theory: SD = sqrt(50) / 10", stats::sd(t), sqrt(50) / 10, 0.1)
qc_truth("enrollment stops at the target (50 per replicate)", yes(table(E$patients$REP) == 50), 1, 0)
qc_truth("hand: screen failure 25% -> rate 0.75", unique(ts_enr_sites(reg(screen_fail = 25))$RATE), 0.75, 1e-12)
G <- ts_enr_sites(reg(sites = 20000, cv = 50, rate = 0.8), seed = 3)$RATE
qc_truth("gamma site rates: mean 0.8, CV 50%", c(mean(G), stats::sd(G) / mean(G)), c(0.8, 0.5), 0.03)
U <- ts_enr_sites(reg(sites = 20000, opening = "uniform", open_a = 1, open_b = 7), seed = 4)$OPEN
qc_truth("uniform opening between months 3 and 9, mean 6", c(min(U) >= 3, max(U) <= 9, mean(U)), c(1, 1, 6), 0.01)
L <- ts_enr_sites(reg(sites = 20000, opening = "logistic", open_a = 4, open_b = 0.8), seed = 5)$OPEN; F <- function(x) (stats::plogis(0.8 * (x - 6)) - stats::plogis(-3.2)) / (1 - stats::plogis(-3.2))
qc_truth("logistic opening: share open by months 6 and 9 = truncated CDF", c(mean(L <= 6), mean(L <= 9)), c(F(6), F(9)), 0.02)
C <- ts_enr_sites(reg(sites = 20000, closure = 10), seed = 6)
qc_truth("closure 10% per year: share of sites closed within 12 months", mean(C$CLOSE - C$OPEN <= 12), 0.1, 0.1)
R2 <- rbind(reg(), reg(region = "R2", sites = 5, lag = 4, rate = 2)); E2 <- ts_enr_simulate(R2, target = 1e6, horizon = 8, reps = 2000, seed = 7); n <- ts_enr_reps(E2)$Enrolled
qc_truth("theory: expected patients by month 8 = 10 x 1 x 6 + 5 x 2 x 4 = 100 (|z| < 3)", as.numeric(abs(mean(n) - 100) / sqrt(100 / 2000) < 3), 1, 0)
qc_truth("Poisson: variance / mean = 1", stats::var(n) / mean(n), 1, 0.1)
B <- ts_enr_by_region(E2); qc_truth("share of region R1 = 60%", B$`Share (%)`[B$Region == "R1"], 60, 0.05)
Sm <- ts_enr_summary(E, deadline = 7); qc_truth("summary: median month and % by the deadline", c(Sm$`Median month`, Sm$`Reached by the deadline (%)`), c(stats::median(t), 100 * mean(t <= 7)), 1e-12)
Cv <- ts_enr_curves(E, c(0, 2, 7, 100)); qc_truth("curves: 0 before the lag, 50 at the end; sites 0 then 10", c(Cv$Enrolled_P50[c(1, 4)], Cv$Sites_P50[c(1, 3)]), c(0, 50, 0, 10), 0)
Eh <- ts_enr_simulate(reg(rate = 0.1), target = 500, horizon = 12, reps = 20, seed = 1); qc_truth("target not reached by the horizon: 0%", ts_enr_summary(Eh)[["Reached by the horizon (%)"]], 0, 0)
E5 <- ts_enr_simulate(ts_enr_example(), 300, 60, 5, 9)
qc_truth("same seed, same patients", as.numeric(identical(E5$patients, ts_enr_simulate(ts_enr_example(), 300, 60, 5, 9)$patients)), 1, 0)
qc_expect_text("the example: months to 300 patients (5 replicates, seed 9)", utils::capture.output(print(format(ts_enr_reps(E5), digits = 8))))
qc_truth("duplicate regions and a zero steepness stop", c(grepl("own name", tryCatch({ ts_enr_check(rbind(reg(), reg())); "" }, error = conditionMessage)),
  grepl("steepness", tryCatch({ ts_enr_check(reg(opening = "logistic", open_b = 0)); "" }, error = conditionMessage))), c(1, 1), 0)
if (qc_needs("jsonlite")) { st <- list(regions = ts_enr_example(), target = 300, horizon = 60, reps = 5, seed = 9); l <- ts_enr_load(ts_enr_save(st, file.path(qc_tmp("json"), "e.json")))
  qc_truth("json round trip: the same patients", as.numeric(identical(ts_enr_simulate(l$regions, l$target, l$horizon, l$reps, l$seed)$patients, E5$patients)), 1, 0) }
qc_end()
