# CHECK 25 - Bioequivalence and sampling design (QC step script 25_bioequivalence_and_sampling_design.R)
# Data: data/be73_data.csv = the simulated 2x2 crossover of example 73 (24 subjects, TR / RT, 100 mg per period; true model
#       in data/be73_true_parameters.csv); its expected results data/be73_A_be_test.csv and data/be73_A_power.csv (written
#       by 08_be_design/make_expected_73_74.R); data/od74_A_rse.csv and od74_A_optimal_design.csv (example 74).
# Proves: (1) the concentrations = the closed-form 1-compartment formulas written by hand (oral with lag, 3 doses; IV
#         infusion) and the half-life = ln 2 / k; (2) the 90 % CI of the BE test of example 73 = the expected file, and the
#         intra-subject contrast (pkd_tost_contrast) = a 90 % CI made by hand with t.test on the log T - log R differences
#         of each sequence; (3) the power by simulation (seed 2024, 500 trials) and the model-based power give exactly the
#         numbers of example 73; the analytic power of the TOST agrees with a hand Monte Carlo of the TOST (fixed seed);
#         (4) the expected precision (RSE) of the two designs of example 74 (Fisher information) = the expected file.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("25_bioequivalence_and_sampling_design", "BE test, power and design of examples 73 / 74; concentrations and 90 % CI by hand")
qc_step("25_bioequivalence_and_sampling_design.R")

# ---- 1. concentrations: closed forms (hand)
p <- c(CL = 5, V = 50, KA = 1.2, TLAG = 0.5); k <- 5 / 50; tt <- c(0, 0.25, 0.5, 1, 3, 12, 24.4, 24.6, 30, 60)
reg <- pkd_regimen(100, ii = 24, n = 3)
hand <- vapply(tt, function(t) sum(vapply(reg$time, function(td) { s <- t - td - 0.5; if (s <= 0) 0 else 100 * 1.2 / (50 * (1.2 - k)) * (exp(-k * s) - exp(-1.2 * s)) }, 0)), 0)
qc_truth("hand: 1-cmt oral, lag 0.5 h, 3 doses q24h", pkd_conc(tt, reg, p, "1cmt_oral"), hand, 1e-10)
regi <- pkd_regimen(100, dur = 2)
handi <- ifelse(tt <= 2, 50 / (5) * (1 - exp(-k * tt)), 50 / 5 * (1 - exp(-k * 2)) * exp(-k * (tt - 2)))
qc_truth("hand: 1-cmt IV infusion 100 mg over 2 h", pkd_conc(tt, regi, p[c("CL", "V")], "1cmt_iv"), handi, 1e-10)
qc_truth("hand: half-life = ln 2 / (CL / V)", pkd_thalf(p, "1cmt_oral"), log(2) / k, 1e-12)
qc_expect("2-cmt oral profile (pkd_conc)", pkd_conc(c(0.5, 1, 2, 4, 8, 24, 48), pkd_regimen(200, 24, 2), c(CL = 4, V = 40, Q = 6, V2 = 120, KA = 0.8), "2cmt_oral"))

# ---- 2. the BE test of example 73 (NCA per subject and period, ANOVA, 90 % CI)
d <- qc_data("be73_data.csv"); d <- d[d$MDV == 0, ]
r <- pkd_be_test(d, list(id = "ID", time = "TAD", dv = "DV", form = "FORM", period = "PERIOD", seq = "SEQ"), "R", "T", lloq = 0)
qc_expect("BE test table", r$table)
qc_expect("NCA per subject and period", r$nca)
ea <- qc_data("be73_A_be_test.csv")
qc_truth("example 73: GMR and 90 % CI = A_be_test.csv (4 digits)", round(as.matrix(r$table[, c("GMR", "CI_low", "CI_high")]), 4), as.matrix(ea[, c("GMR", "CI_low", "CI_high")]), 1e-9)
# intra-subject contrast: d = log T - log R per subject; the period effect cancels in est = (mean d of TR + mean d of RT) / 2
# = half of mean(x) - mean(y) with x = d (sequence TR), y = -d (sequence RT): by hand, t.test(x, y, var.equal = TRUE) / 2
w <- reshape(r$nca[, c("ID", "FORM", "SEQ", "AUClast", "Cmax")], idvar = c("ID", "SEQ"), timevar = "FORM", direction = "wide")
for (m in c("AUClast", "Cmax")) { dd <- log(w[[paste0(m, ".T")]]) - log(w[[paste0(m, ".R")]]); sq <- ifelse(w$SEQ == "TR", 1, 2)
  tc <- pkd_tost_contrast(matrix(dd, 1), sq)
  qc_expect(paste("tost contrast", m), tc)
  h <- stats::t.test(dd[sq == 1], -dd[sq == 2], var.equal = TRUE, conf.level = 0.90)
  qc_truth(paste("hand: t.test 90 % CI of", m, "(GMR, low, high)"), c(tc$gmr, tc$lo, tc$hi), exp(c(unname(h$estimate[1] - h$estimate[2]), h$conf.int) / 2), 1e-10)
  qc_truth(paste("hand: contrast = ANOVA of the BE test,", m), c(tc$gmr, tc$lo, tc$hi), unlist(r$table[r$table$metric == m, c("GMR", "CI_low", "CI_high")]), 1e-8) }

# ---- 3. power: simulation (fixed seed), model-based, analytic
cv <- function(p) log(1 + (p / 100)^2)
sp <- list(model = "1cmt_oral", tlag = FALSE, theta = c(CL = 5, V = 50, KA = 1.2), omega = c(CL = cv(30), V = cv(20), KA = cv(40)),
           iov = c(CL = cv(15), KA = cv(30), F = cv(12)), ratio = c(F = 0.93, KA = 1.3), add = 0.01, prop = 0.1)
reg1 <- pkd_regimen(100); rich <- c(0.25, 0.5, 1, 1.5, 2, 3, 4, 6, 8, 12, 24, 36, 48); ng <- c(12, 18, 24, 36, 48)
a <- pkd_be_sim(sp, reg1, rich, "2x2", ng, 500, lloq = 0.01, seed = 2024)$power
b <- pkd_be_sim(sp, reg1, c(1, 4, 24), "2x2", ng, 500, lloq = 0.01, seed = 2024)$power
m <- pkd_mb_power(sp, reg1, c(1, 4, 24), "2x2", ng)$power
s <- pkd_be_sim(sp, reg1, rich, "2x2", ng, 500, lloq = 0.01, ratio_sd = 0.05, seed = 2024)$power
qc_expect("power by simulation, rich NCA (seed 2024)", a)
qc_expect("model-based power, sparse", m)
pw <- qc_data("be73_A_power.csv")
qc_truth("example 73: power AUC, Cmax, both (rich) = A_power.csv", c(a$power[a$metric == "AUClast"], a$power[a$metric == "Cmax"], a$power[a$metric == "all"]),
         c(pw$AUC_NCA_rich, pw$Cmax_NCA_rich, pw$both_NCA_rich), 1e-9)
qc_truth("example 73: power both (sparse NCA) = A_power.csv", b$power[b$metric == "all"], pw$both_NCA_sparse, 1e-9)
qc_truth("example 73: model-based power AUC, Cmax = A_power.csv", round(c(m$power[m$metric == "AUC"], m$power[m$metric == "Cmax"]), 3), c(pw$AUC_model_sparse, pw$Cmax_model_sparse), 1e-9)
qc_truth("example 73: assurance (ratio SD 0.05) = A_power.csv", s$power[s$metric == "all"], pw$both_NCA_rich_assurance_sd0.05, 1e-9)
# analytic TOST power (shifted t approximation) vs a hand Monte Carlo of the 2x2 TOST: 2 sequences of n / 2 subjects,
# d = log T - log R ~ N(log 0.95, 2 sw^2), within-subject CV 20 %, pooled variance, df n - 2 (10000 trials, seed 7)
ns <- c(12, 24, 36); an <- pkd_power_cv(ns, 0.20, 0.95)
qc_expect("analytic TOST power (CV 20 %, GMR 0.95)", data.frame(N = ns, power = an))
set.seed(7); sw <- sqrt(log(1 + 0.2^2))
mc <- vapply(ns, function(n) mean(replicate(10000, { h <- n / 2; x1 <- stats::rnorm(h, log(0.95), sw * sqrt(2)); x2 <- stats::rnorm(h, log(0.95), sw * sqrt(2))
  e <- (mean(x1) + mean(x2)) / 2; se <- sqrt((sum((x1 - mean(x1))^2) + sum((x2 - mean(x2))^2)) / (n - 2) / 4 * (2 / h)); tq <- stats::qt(0.95, n - 2)
  e - tq * se >= log(0.8) && e + tq * se <= log(1.25) })), 0)
qc_truth("hand Monte Carlo of the TOST: analytic power (+-6 %)", an, mc, 0.06, "approximation: about 2 points low at 12 subjects")
cat(sprintf("   (analytic %s; Monte Carlo %s)\n", paste(round(an, 3), collapse = " "), paste(round(mc, 3), collapse = " ")))

# ---- 4. optimal sampling (example 74): expected precision of the optimal and the proposed designs (Fisher information)
sp2 <- list(model = "2cmt_oral", tlag = FALSE, theta = c(CL = 4, V = 40, Q = 6, V2 = 120, KA = 0.8),
            omega = c(CL = cv(30), V = cv(25), V2 = cv(25), KA = cv(40)), iov = numeric(0), ratio = numeric(0), add = 0.05, prop = 0.15)
reg2 <- pkd_regimen(200, 24, 7)
od <- qc_data("od74_A_optimal_design.csv"); opt <- lapply(strsplit(od$times, ","), function(z) as.numeric(z))
M <- pkd_design_fim(sp2, reg2, opt, c(30, 30)); Mr <- pkd_design_fim(sp2, reg2, list(c(1, 4, 144, 148), c(2, 8, 144, 152)), c(30, 30))
rs <- pkd_rse(sp2, M); rsr <- pkd_rse(sp2, Mr)
qc_expect("RSE of the optimal design (example 74)", rs)
er <- qc_data("od74_A_rse.csv")
qc_truth("example 74: RSE optimal and proposed = A_rse.csv (1 decimal)", round(c(rs$RSE_percent, rsr$RSE_percent), 1), c(er$RSE_percent, er$RSE_percent_proposed), 1e-9)
qc_end()