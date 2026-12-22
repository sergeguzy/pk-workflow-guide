# CHECK 29 (part 5) - Trial simulation, step 5: adverse events (QC step script 29_trial_simulation.R)
# Data: a small simulated trial written here (2 replicates, cohorts A and B of 5 subjects, samples at 0, 1, 2, 4, 8 h, SEX and AGE).
# Proves by hand: (1) the probability of each model: logistic with exposure and covariates, logistic with covariates only,
#         Emax on the AUC, hazard lambda0 + beta x C(t) (P = 1 - exp(-(lambda0 T + beta AUC))); (2) the draws: AE = uniform <
#         P with the seed, one uniform per subject and AE in order; the time of the AE solves H(t) = -log(1 - u);
#         (3) rates, safe = rate <= limit, the probability safe over the replicates (all AEs at once), efficacy and safety
#         together; (4) a large sample: the rate matches the mean probability; (5) clear stops; json round trip.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("29_trial_simulation_ae", "adverse events: logistic, Emax and hazard models, draws, rates, probability safe, efficacy and safety")
step_file <- qc_step("29_trial_simulation.R")
yes <- function(x) as.numeric(isTRUE(all(x)))
set.seed(5); tt <- c(0, 1, 2, 4, 8)
sim <- do.call(rbind, lapply(1:2, function(r) do.call(rbind, lapply(1:10, function(i) { co <- if (i <= 5) "A" else "B"; base <- if (co == "A") 10 else 20
  data.frame(REP = r, ID = i, TIME = tt, COHORT = co, SEX = i %% 2, AGE = 40 + i, CObs = base * exp(-0.3 * tt) * exp(stats::rnorm(5, 0, 0.2)), stringsAsFactors = FALSE) }))))
X <- ts_endpoint_subjects(sim, list(var = "CObs", kind = "cmax"))$Y; Sb <- ts_ae_subjects(sim)
a1 <- list(name = "nausea", model = "logistic", var = "CObs", kind = "cmax", expr = "-4 + 1.2 * log(X) + 0.5 * (SEX == 1)", limit = 0.3)
a2 <- list(name = "rash", model = "emax", var = "CObs", kind = "auc", t1 = 0, t2 = 8, p0 = 0.05, pmax = 0.6, x50 = 40, hill = 2, limit = 0.25)
a3 <- list(name = "QT", model = "hazard", var = "CObs", t1 = 0, t2 = 8, lambda0 = 0.01, beta = 0.005, limit = 0.4)
r <- ts_ae_simulate(sim, list(a1, a2), seed = 7); n1 <- r[r$AE_NAME == "nausea", ]; n2 <- r[r$AE_NAME == "rash", ]
au <- ts_endpoint_subjects(sim, list(var = "CObs", kind = "auc", t1 = 0, t2 = 8))$Y
qc_truth("hand: logistic P = plogis(-4 + 1.2 log(Cmax) + 0.5 (SEX == 1))", n1$P, stats::plogis(-4 + 1.2 * log(X) + 0.5 * (Sb$SEX == 1)), 1e-12)
qc_truth("hand: Emax P = 0.05 + 0.55 AUC^2 / (40^2 + AUC^2)", n2$P, 0.05 + 0.55 * au^2 / (40^2 + au^2), 1e-12)
set.seed(7); u1 <- stats::runif(20); u2 <- stats::runif(20)
qc_truth("draws: AE = uniform < P, AE 1 then AE 2 (seed 7)", c(yes(n1$AE == as.integer(u1 < n1$P)), yes(n2$AE == as.integer(u2 < n2$P))), c(1, 1), 0)
qc_truth("hand: covariates only (no exposure)", ts_ae_simulate(sim, list(list(name = "h", model = "logistic", var = "", expr = "-2 + 0.03 * (AGE - 45)")))$P, stats::plogis(-2 + 0.03 * (Sb$AGE - 45)), 1e-12)
r3 <- ts_ae_simulate(sim, list(a3), seed = 3); x1 <- sim[sim$REP == 1 & sim$ID == 1, ]
qc_truth("hand: hazard P = 1 - exp(-(0.01 x 8 + 0.005 x AUC))", r3$P[1], 1 - exp(-(0.01 * 8 + 0.005 * sum(diff(tt) * (x1$CObs[-5] + x1$CObs[-1]) / 2))), 1e-12)
set.seed(3); u3 <- stats::runif(20); qc_truth("hazard draws: AE = uniform < P", yes(r3$AE == as.integer(u3 < r3$P)), 1, 0)
ht <- vapply(which(r3$AE == 1), function(k) { x <- sim[sim$REP == r3$REP[k] & sim$ID == r3$ID[k], ]; Hs <- c(0, cumsum(diff(x$TIME) * (0.01 + 0.005 * (x$CObs[-5] + x$CObs[-1]) / 2)))
  stats::approx(x$TIME, Hs, r3$AE_TIME[k])$y + log(1 - u3[k]) }, 0)
qc_truth("hand: the time of each AE solves H(t) = -log(1 - u)", if (length(ht)) max(abs(ht)) else 0, 0, 1e-9)
qc_expect_text("the AEs of each subject", utils::capture.output(print(format(r, digits = 8))))
R <- ts_ae_rates(r, list(a1, a2)); x <- n2[n2$REP == 1 & n2$COHORT == "B", ]
qc_truth("hand: rate of rash in B (replicate 1)", R$Rate[R$REP == 1 & R$COHORT == "B" & R$AE_NAME == "rash"], mean(x$AE), 1e-12)
qc_truth("safe = rate <= limit", yes(R$Safe == (R$Rate <= R$Limit)), 1, 0)
Sf <- ts_ae_safety(R); al <- Sf[Sf$AE == "(all AEs)" & Sf$Cohort == "A", ]
qc_truth("probability safe for all AEs = share of replicates with every AE under its limit", al[["Probability safe"]], mean(tapply(R$Safe[R$COHORT == "A"], R$REP[R$COHORT == "A"], all)), 1e-12)
dec <- data.frame(REP = 1:2, Comparison = "B vs A", Estimate = 1, Lower = 0, Upper = 2, P = 0.01, Success = c(TRUE, TRUE))
qc_truth("success and safe = efficacy AND the tested cohort safe", ts_ae_with_efficacy(dec, R)[["Probability of success and safe"]], mean(tapply(R$Safe[R$COHORT == "B"], R$REP[R$COHORT == "B"], all)), 1e-12)
big <- data.frame(REP = 1, ID = rep(1:4000, each = 2), TIME = rep(c(0, 1), 4000), COHORT = "A"); big$CObs <- ifelse(big$TIME == 0, 0, 5 + (big$ID %% 10))
rb <- ts_ae_simulate(big, list(list(name = "x", model = "logistic", var = "CObs", kind = "cmax", expr = "-3 + 0.2 * X")), seed = 11)
qc_truth("4000 subjects: |rate - mean P| / SE under 3", as.numeric(abs(mean(rb$AE) - mean(rb$P)) / sqrt(mean(rb$P) * (1 - mean(rb$P)) / 4000) < 3), 1, 0)
qc_truth("invalid expression, P outside 0-1, duplicate names stop", c(
  grepl("not valid R", tryCatch({ ts_ae_simulate(sim, list(list(name = "z", model = "logistic", var = "", expr = "1 +"))); "" }, error = conditionMessage)),
  grepl("outside", tryCatch({ ts_ae_simulate(sim, list(list(name = "z", model = "emax", var = "CObs", kind = "cmax", p0 = 0.5, pmax = 1.5, x50 = 1, hill = 1))); "" }, error = conditionMessage)),
  grepl("own name", tryCatch({ ts_ae_simulate(sim, list(a1, a1)); "" }, error = conditionMessage))), c(1, 1, 1), 0)
if (qc_needs("jsonlite")) { st <- list(seed = 7, aes = list(a1, a2, a3)); l <- ts_ae_load(ts_ae_save(st, file.path(qc_tmp("json"), "a.json")))
  qc_truth("json round trip: the same AEs", as.numeric(identical(ts_ae_simulate(sim, l$aes, 7), ts_ae_simulate(sim, st$aes, 7))), 1, 0) }
qc_end()
