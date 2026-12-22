# CHECK 29 (part 4) - Trial simulation, step 4: the clinical endpoint (QC step script 29_trial_simulation.R)
# Data: a small simulated trial written here (2 replicates, cohorts A and B of 6 subjects, samples at 0, 1, 2, 4, 8 h,
#   one sample missing).
# Proves by hand: (1) the endpoint of a subject: value at a time, Cmax, Tmax, Cmin, Cmax in a window, AUC by trapezoids
#         (whole and partial), mean, last, change and percent change, a missing sample, responders (0/1);
#         (2) the cohort statistics (N, missing, mean, SD, geometric mean); (3) the decisions against R's own tests:
#         two-sided and one-sided Welch t-tests with a bound (t.test), ratio of geometric means (log t.test),
#         equivalence (90% interval inside 0.8-1.25), difference of proportions (Wald), a target value;
#         (4) the probability of success with its exact interval (binom.test); (5) the endpoint saved as json and read back.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("29_trial_simulation_endpoint", "the clinical endpoint: per subject, per cohort, decisions (t-tests, ratio, equivalence, proportions), probability of success")
step_file <- qc_step("29_trial_simulation.R")
yes <- function(x) as.numeric(isTRUE(all(x)))
set.seed(4); tt <- c(0, 1, 2, 4, 8)
sim <- do.call(rbind, lapply(1:2, function(r) do.call(rbind, lapply(1:12, function(i) { co <- if (i <= 6) "A" else "B"; base <- if (co == "A") 10 else 14
  data.frame(REP = r, ID = i, TIME = tt, COHORT = co, CObs = base * exp(-0.2 * tt) * exp(stats::rnorm(5, 0, 0.2)) + c(0, 3, 1, 0, 0), stringsAsFactors = FALSE) }))))
sim$CObs[sim$REP == 1 & sim$ID == 3 & sim$TIME == 2] <- NA
x1 <- sim[sim$REP == 1 & sim$ID == 1, ]; y <- x1$CObs
e <- function(kind, ...) ts_endpoint_subjects(sim, c(list(var = "CObs", kind = kind), list(...)))
s1 <- function(es) es$Y[es$REP == 1 & es$ID == 1]
# ---- 1. per subject
qc_truth("hand: value at 2 h", s1(e("at", t1 = 2)), y[3], 1e-12)
qc_truth("hand: Cmax, Tmax, Cmin", c(s1(e("cmax")), s1(e("tmax")), s1(e("cmin"))), c(max(y), tt[which.max(y)], min(y)), 1e-12)
qc_truth("hand: Cmax between 2 and 8 h", s1(e("cmax", t1 = 2, t2 = 8)), max(y[3:5]), 1e-12)
qc_truth("hand: AUC 0-8 by trapezoids", s1(e("auc")), sum(diff(tt) * (y[-5] + y[-1]) / 2), 1e-12)
qc_truth("hand: AUC 1-4", s1(e("auc", t1 = 1, t2 = 4)), (y[2] + y[3]) / 2 + 2 * (y[3] + y[4]) / 2, 1e-12)
qc_truth("hand: mean and last sample", c(s1(e("mean")), s1(e("last"))), c(mean(y), y[5]), 1e-12)
qc_truth("hand: change and percent change 0 -> 8 h", c(s1(e("change", t1 = 0, t2 = 8)), s1(e("pct", t1 = 0, t2 = 8))), c(y[5] - y[1], 100 * (y[5] - y[1]) / y[1]), 1e-12)
e2 <- e("at", t1 = 2); qc_truth("a subject without the sample is missing (24 subject-replicates kept)", c(is.na(e2$Y[e2$REP == 1 & e2$ID == 3]), nrow(e2)), c(1, 24), 0)
qc_truth("responder Cmax >= 12 = 0/1", yes(e("cmax", resp_op = ">=", resp_value = 12)$Y == as.numeric(e("cmax")$Y >= 12)), 1, 0)
qc_expect_text("the endpoint of each subject (AUC)", utils::capture.output(print(format(e("auc"), digits = 8))))
# ---- 2. per cohort
ec <- e("cmax"); C <- ts_endpoint_cohorts(ec, list()); a1 <- ec$Y[ec$REP == 1 & ec$COHORT == "A"]; b1 <- ec$Y[ec$REP == 1 & ec$COHORT == "B"]
qc_truth("hand: N, mean, SD, geometric mean of A (replicate 1)", unlist(C[1, c("N", "Mean", "SD", "GeoMean")]), c(6, mean(a1), stats::sd(a1), exp(mean(log(a1)))), 1e-12)
qc_truth("a missing endpoint is counted", unlist(ts_endpoint_cohorts(e2, list())[1, c("N", "Missing")]), c(5, 1), 0)
# ---- 3. decisions
d <- ts_endpoint_decide(ec, list(), list(type = "ref", ref = "A", scale = "diff", hyp = "two_sided", alpha = 0.05)); w <- stats::t.test(b1, a1)
qc_truth("t.test: two-sided difference (estimate, 95% CI, p)", c(d$Estimate[1], d$Lower[1], d$Upper[1], d$P[1]), c(mean(b1) - mean(a1), w$conf.int, w$p.value), 1e-9)
d <- ts_endpoint_decide(ec, list(), list(type = "ref", ref = "A", scale = "diff", hyp = "greater", bound = 1, alpha = 0.05)); w <- stats::t.test(b1, a1, alternative = "greater", mu = 1)
qc_truth("t.test: one-sided above the bound 1 (p, lower 95% bound)", c(d$P[1], d$Lower[1]), c(w$p.value, w$conf.int[1]), 1e-9)
qc_truth("success = p < alpha", yes(d$Success == (d$P < 0.05)), 1, 0)
d <- ts_endpoint_decide(ec, list(), list(type = "ref", ref = "A", scale = "diff", hyp = "less", bound = 0, alpha = 0.05))
qc_truth("t.test: one-sided below 0 (p)", d$P[1], stats::t.test(b1, a1, alternative = "less")$p.value, 1e-9)
d <- ts_endpoint_decide(ec, list(), list(type = "ref", ref = "A", scale = "ratio", hyp = "two_sided", alpha = 0.1)); w <- stats::t.test(log(b1), log(a1), conf.level = 0.9)
qc_truth("log t.test: ratio of geometric means and its 90% CI", c(d$Estimate[1], d$Lower[1], d$Upper[1]), c(exp(mean(log(b1)) - mean(log(a1))), exp(w$conf.int)), 1e-9)
d <- ts_endpoint_decide(ec, list(), list(type = "ref", ref = "A", scale = "ratio", hyp = "equiv", lower = 0.8, upper = 1.25, alpha = 0.05))
qc_truth("equivalence: success = 90% CI inside 0.8-1.25", yes(d$Success == (d$Lower > 0.8 & d$Upper < 1.25)), 1, 0)
eb <- e("cmax", resp_op = ">=", resp_value = 12); p1 <- mean(eb$Y[eb$REP == 1 & eb$COHORT == "B"]); p0 <- mean(eb$Y[eb$REP == 1 & eb$COHORT == "A"])
d <- ts_endpoint_decide(eb, list(resp_op = ">="), list(type = "ref", ref = "A", hyp = "two_sided", alpha = 0.05))
qc_truth("hand: difference of proportions and its Wald 95% lower limit", c(d$Estimate[1], d$Lower[1]), c(p1 - p0, p1 - p0 - stats::qnorm(0.975) * sqrt(p1 * (1 - p1) / 6 + p0 * (1 - p0) / 6)), 1e-9)
d <- ts_endpoint_decide(ec, list(), list(type = "target", hyp = "greater", bound = 12))
qc_truth("target: success = cohort mean above 12", c(nrow(d), yes(d$Success == (d$Estimate > 12)), d$Estimate[1]), c(4, 1, mean(a1)), 1e-12)
# ---- 4. probability of success
dec <- ts_endpoint_decide(ec, list(), list(type = "ref", ref = "A", scale = "diff", hyp = "greater", alpha = 0.05)); P <- ts_endpoint_power(dec)
qc_truth("probability of success = successes / replicates; exact CI = binom.test", c(P[["Probability of success"]], P$Lower95, P$Upper95),
  c(sum(dec$Success) / 2, stats::binom.test(sum(dec$Success), 2)$conf.int), 1e-12)
# ---- 5. json
if (qc_needs("jsonlite")) { st <- list(endpoint = list(var = "CObs", kind = "auc", t1 = "1", t2 = "4", resp_op = "", resp_value = ""), decision = list(type = "ref", ref = "A", scale = "ratio", hyp = "greater", bound = 1, alpha = 0.05))
  r <- ts_endpoint_load(ts_endpoint_save(st, file.path(qc_tmp("json"), "e.json")))
  qc_truth("json round trip: the same decisions", as.numeric(identical(ts_endpoint_decide(ts_endpoint_subjects(sim, r$endpoint), r$endpoint, r$decision),
    ts_endpoint_decide(ts_endpoint_subjects(sim, st$endpoint), st$endpoint, st$decision))), 1, 0) }
qc_end()
