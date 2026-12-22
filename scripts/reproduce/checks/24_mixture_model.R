# CHECK 24 - Population mixture model, EM algorithm in R (QC step script 24_mixture_model.R)
# Data: data/mix66_data.csv = the simulated data of example 66 (07_mixture/make_sim_mixture_pk.R: 150 subjects, 100 mg
#       orally at 0, 24, 48 h; 70 % CL 5 L/h, 30 % CL 1.5 L/h; V 30 L, KA 1.2 /h), data/mix66_true_parameters.csv (the
#       true values of the simulation), data/mix66_true_subpopulation.csv (the true sub-population of each subject).
# Proves: (1) the 1-compartment oral model of the fitter = the closed-form superposition formula written by hand;
#         (2) the -2LL of the mixture = -2 sum_i log sum_k p_k L_ik by hand; (3) a SHORT fit (first 80 subjects, 60
#         importance samples, 20 EM iterations, so that the check runs in about 20 s; the app runs the full fit in about
#         5 minutes) is reproduced exactly (estimates, SE, -2LL, probabilities of each subject, the PML of the VPC);
#         (4) its estimates are near the TRUE values of the simulation (stated tolerances: the fit is short and on 80
#         subjects, so the tolerances are those of a small study), and the subjects are put in their true sub-population.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("24_mixture_model", "mixture of two clearances (example 66) fitted by EM; model and -2LL by hand; estimates vs the true values")
qc_step("24_mixture_model.R")

# ---- 1. the structural model: closed form 1-compartment, first-order absorption, superposition of 3 doses (hand)
P <- cbind(CL = c(5, 1.5, 3), V = c(30, 30, 20), KA = c(1.2, 1.2, 0.8)); tt <- c(0.5, 2, 12, 24, 30, 49, 72)
doses <- data.frame(TIME = c(0, 24, 48), AMT = 100)
hand <- t(apply(P, 1, function(p) { k <- p[["CL"]] / p[["V"]]; s <- 0
  for (td in doses$TIME) { dt <- tt - td; s <- s + ifelse(dt > 0, 100 * p[["KA"]] / (p[["V"]] * (p[["KA"]] - k)) * (exp(-k * dt) - exp(-p[["KA"]] * dt)), 0) }; s }))
qc_truth("hand: 1-cmt oral superposition (3 subjects x 7 times)", MIX_MODELS[["1cmt_oral"]]$f(P, tt, doses), hand, 1e-10)

# ---- 2. the objective: -2LL = -2 sum_i log(sum_k p_k L_ik) (hand, on a small log-likelihood matrix)
logL <- matrix(c(-10, -12, -7, -15, -9, -8.5), 3, 2); p <- c(0.7, 0.3)
qc_truth("hand: mixture -2LL", .mix_obj(logL, p), -2 * sum(log(exp(logL) %*% p)), 1e-12)

# ---- 3. a short fit of example 66 (80 subjects)
d <- qc_data("mix66_data.csv"); d <- d[d$ID <= 80, ]
S <- mix_prepare(d, cols = list(id = "ID", time = "TIME", amt = "AMT", dv = "DV", mdv = "MDV"))
qc_truth("hand: 80 subjects, observations = rows with MDV 0", c(length(S), sum(vapply(S, function(s) length(s$y), 0L))), c(80, sum(d$MDV == 0)), 0)
init <- list(tv = c(CL = 3.46, V = 28.6, KA = 1), omega = c(CL = 0.2, V = 0.2, KA = 0.2), sig = c(0.1, 0.1), p = c(0.5, 0.5), mu_mix = c(4, 2))
fit <- NULL; invisible(capture.output(fit <- mix_fit(S, "1cmt_oral", mix = "CL", K = 2, init = init, error = "comb", n_is = 60, n_final = 200, max_iter = 20, seed = 1)))
tb <- mix_table(fit)
qc_expect("estimates, SE (mix_table)", tb)
qc_expect("-2LL, iterations, parameters", list(ofv = fit$ofv, iterations = fit$iterations, n_par = fit$n_par))
ind <- mix_individual(fit)
qc_expect("individual probabilities and parameters", ind)
qc_expect_text("PML of the VPC model (mix_pml)", mix_pml(fit$theta, "1cmt_oral", "CL", "comb"))

# ---- 4. against the true values of the simulation (independent: make_sim_mixture_pk.R)
tru <- qc_data("mix66_true_parameters.csv"); tv <- stats::setNames(tru$true, tru$parameter)
ts <- qc_data("mix66_true_subpopulation.csv"); slow <- grepl("slow", ts$TRUE_SUBPOPULATION[match(fit$ids, as.character(ts$ID))])
est <- stats::setNames(tb$estimate, tb$parameter)
qc_truth("true: CL sub-population 1 = 5 (+-15 %)", est[["CL (pop 1)"]], tv[["CL sub-population 1"]], 0.15)
qc_truth("true: CL sub-population 2 = 1.5 (+-15 %)", est[["CL (pop 2)"]], tv[["CL sub-population 2"]], 0.15)
qc_truth("true: V = 30, KA = 1.2 (+-15 %)", c(est[["V"]], est[["KA"]]), c(tv[["V"]], tv[["KA"]]), 0.15)
qc_truth("true: p2 = slow fraction of these 80 (+-2 SE)", est[["p2"]], mean(slow), 2 * tb$SE[tb$parameter == "p2"] / mean(slow))
qc_truth("true: omega^2 CL, V, KA (+-50 %)", est[c("omega^2 CL", "omega^2 V", "omega^2 KA")], tv[c("omega^2 CL", "omega^2 V", "omega^2 KA")], 0.50)
qc_truth("true: additive and proportional SD (+-20 %)", est[c("additive SD", "proportional SD")], tv[c("additive SD", "proportional SD")], 0.20)
qc_truth("true: >= 90 % of subjects in their true sub-population", min(1, mean((ind$pop == 2) == slow) / 0.9), 1, 0)
cat(sprintf("   (fraction slow in these 80: %.3f; subjects classified right: %.1f %%)\n", mean(slow), 100 * mean((ind$pop == 2) == slow)))
qc_end()