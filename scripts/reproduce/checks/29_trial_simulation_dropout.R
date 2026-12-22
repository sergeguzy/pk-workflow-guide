# CHECK 29 (part 6) - Trial simulation, step 6: dropout (QC step script 29_trial_simulation.R)
# Data: a small simulated trial written here (2 replicates, cohorts A and B of 5 subjects, visits at 0, 7, 14, 28, 56, 84 days,
#   AGE and a SCORE response), and an AE table written by hand (as step 5 gives it).
# Proves by hand: (1) the dropout time of each model from the uniform numbers of the seed: exponential (lambda from "20% by
#         84", covariate effect), Weibull, driven by a response (the time solves H(T) = -log(u), hazard held at the last
#         sample), after an AE (probability, time of the AE or a given time); (2) several causes: the earliest wins;
#         (3) the trial after dropout: samples after the dropout removed; (4) the endpoint after dropout: complete cases
#         (a subject who left before the end of the window is missing, the others unchanged); (5) summary, retention,
#         5000 subjects give 30% by the time asked; clear stops; json round trip.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("29_trial_simulation_dropout", "dropout: exponential, Weibull, response-driven and AE-driven causes, trial after dropout, complete cases")
step_file <- qc_step("29_trial_simulation.R")
yes <- function(x) as.numeric(isTRUE(all(x)))
set.seed(6); tt <- c(0, 7, 14, 28, 56, 84)
sim <- do.call(rbind, lapply(1:2, function(r) do.call(rbind, lapply(1:10, function(i) { co <- if (i <= 5) "A" else "B"
  data.frame(REP = r, ID = i, TIME = tt, COHORT = co, AGE = 50 + 3 * i, SCORE = 5 + (co == "A") * tt / 20 + stats::rnorm(6), stringsAsFactors = FALSE) }))))
Sb <- ts_ae_subjects(sim)
c1 <- list(name = "any reason", model = "exp", pct = 20, by = 84, expr = "0.5 * (AGE > 65)")
d <- ts_drop_simulate(sim, list(c1), end = 84, seed = 9); set.seed(9); u <- stats::runif(20); t <- -log(u) / (-log(0.8) / 84 * exp(0.5 * (Sb$AGE > 65)))
qc_truth("hand: exponential T = -log(u) / (lambda exp(lp)), lambda = -log(0.8) / 84", d$DROP_TIME[is.finite(d$DROP_TIME)], t[t <= 84], 1e-12)
qc_truth("after the end = completed (Inf, no cause)", c(yes(is.infinite(d$DROP_TIME) == (t > 84)), yes((d$CAUSE == "") == is.infinite(d$DROP_TIME))), c(1, 1), 0)
d2 <- ts_drop_simulate(sim, list(list(name = "late", model = "weibull", lambda = 1e-4, shape = 2, expr = "")), end = 84, seed = 9); tw <- (-log(u) / 1e-4)^(1 / 2)
qc_truth("hand: Weibull T = (-log(u) / lambda)^(1 / gamma)", d2$DROP_TIME[is.finite(d2$DROP_TIME)], tw[tw <= 84], 1e-12)
c3 <- list(name = "bad score", model = "response", var = "SCORE", lambda = 0.002, beta = 0.3, expr = "")
d3 <- ts_drop_simulate(sim, list(c3), end = 84, seed = 4); set.seed(4); u3 <- stats::runif(20)
res <- vapply(seq_len(20), function(i) { x <- sim[sim$REP == d3$REP[i] & sim$ID == d3$ID[i], ]; hz <- 0.002 * exp(0.3 * x$SCORE); w <- diff(c(x$TIME, 84)); Hc <- c(0, cumsum(hz * w))
  if (!is.finite(d3$DROP_TIME[i])) return(as.numeric(Hc[length(Hc)] < -log(u3[i])) - 1); j <- findInterval(d3$DROP_TIME[i], c(x$TIME, 84), rightmost.closed = TRUE)
  Hc[j] + hz[j] * (d3$DROP_TIME[i] - x$TIME[j]) + log(u3[i]) }, 0)
qc_truth("hand: response-driven, |H(T) + log(u)| < 1e-9 (and H(84) < -log(u) for completers)", as.numeric(max(abs(res)) < 1e-9), 1, 0)
ae <- data.frame(REP = Sb$REP, ID = Sb$ID, COHORT = Sb$COHORT, AE_NAME = "rash", X = NA, P = 0.5, AE = rep(c(1L, 0L), 10), AE_TIME = ifelse(seq_len(20) %% 4 == 1, 10, NA))
c4 <- list(name = "rash stop", model = "ae", ae = "rash", p = 0.6, at = 28)
d4 <- ts_drop_simulate(sim, list(c4), end = 84, seed = 2, ae_res = ae); set.seed(2); u4 <- stats::runif(20); lv <- ae$AE == 1 & u4 < 0.6
qc_truth("hand: after an AE, leave with p = 0.6 at the AE time (or day 28)", c(yes(is.finite(d4$DROP_TIME) == lv), d4$DROP_TIME[lv]), c(1, ifelse(is.na(ae$AE_TIME), 28, ae$AE_TIME)[lv]), 0)
dd <- ts_drop_simulate(sim, list(c1, c3, c4), end = 84, seed = 9, ae_res = ae)
set.seed(9); U <- lapply(1:3, function(i) stats::runif(20)); T3 <- cbind(ts_drop_one(sim, Sb, c1, U[[1]], 84, ae), ts_drop_one(sim, Sb, c3, U[[2]], 84, ae), ts_drop_one(sim, Sb, c4, U[[3]], 84, ae))
qc_truth("several causes: the earliest wins", yes(identical(dd$DROP_TIME, apply(T3, 1, min))), 1, 0)
qc_expect_text("the dropouts of each subject", utils::capture.output(print(format(dd, digits = 8))))
A <- ts_drop_apply(sim, dd)
qc_truth("trial after dropout: rows kept = samples at or before the dropout", nrow(A), sum(sim$TIME <= dd$DROP_TIME[match(paste(sim$REP, sim$ID), paste(dd$REP, dd$ID))] + 1e-9), 0)
ep <- list(var = "SCORE", kind = "auc", t1 = 0, t2 = 84); e0 <- ts_endpoint_subjects(sim, ep); e1 <- ts_endpoint_subjects(A, ep)
qc_truth("complete cases: AUC 0-84 missing for dropouts, unchanged for completers", c(yes(is.na(e1$Y) == is.finite(dd$DROP_TIME)), yes(e1$Y[!is.finite(dd$DROP_TIME)] == e0$Y[!is.finite(dd$DROP_TIME)])), c(1, 1), 0)
e2 <- ts_endpoint_subjects(A, list(var = "SCORE", kind = "cmax", t1 = 0, t2 = 14))
qc_truth("a window ending before the dropout keeps the subject", yes(is.na(e2$Y) == (is.finite(dd$DROP_TIME) & dd$DROP_TIME < 14)), 1, 0)
Sm <- ts_drop_summary(dd); Rt <- ts_drop_retention(dd, c(0, 28, 84))
qc_truth("summary and retention by hand", c(Sm[["Completed (%)"]][Sm$Cohort == "A"], Rt$Retained[Rt$COHORT == "B" & Rt$TIME == 28]),
  c(100 * mean(!is.finite(dd$DROP_TIME[dd$COHORT == "A"])), mean(dd$DROP_TIME[dd$COHORT == "B"] > 28)), 1e-12)
big <- data.frame(REP = 1, ID = rep(1:5000, each = 2), TIME = rep(c(0, 84), 5000), COHORT = "A")
db <- ts_drop_simulate(big, list(list(name = "x", model = "exp", pct = 30, by = 84)), end = 84, seed = 3)
qc_truth("5000 subjects: |share dropped by 84 - 30%| / SE under 3", as.numeric(abs(mean(is.finite(db$DROP_TIME)) - 0.3) / sqrt(0.3 * 0.7 / 5000) < 3), 1, 0)
qc_truth("AE cause without step 5, pct over 100 stop", c(grepl("step 5", tryCatch({ ts_drop_simulate(sim, list(c4)); "" }, error = conditionMessage)),
  grepl("pct", tryCatch({ ts_drop_simulate(sim, list(list(name = "z", model = "exp", pct = 120, by = 1))); "" }, error = conditionMessage))), c(1, 1), 0)
if (qc_needs("jsonlite")) { st <- list(seed = 9, end = 84, causes = list(c1, c3)); l <- ts_drop_load(ts_drop_save(st, file.path(qc_tmp("json"), "d.json")))
  qc_truth("json round trip: the same dropouts", as.numeric(identical(ts_drop_simulate(sim, l$causes, l$end, l$seed), ts_drop_simulate(sim, st$causes, 84, 9))), 1, 0) }
qc_end()
