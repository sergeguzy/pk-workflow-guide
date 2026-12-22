# CHECK 05 - Initial estimates (QC step script 05_initial_estimates.R; it uses functions of 00, 03, 06 and 07)
# Data: no dataset for the prediction functions (exact parameter values); data/expected_builder_1cmt_oral.mdl +
#       data/tutorial_pk.csv (example 00: 1-compartment oral model of the Model builder and its simulated single-dose data);
#       data/expected_builder_1cmt_oral_from_NCA.mdl (example 18: the same model with the NCA starting values written in)
# Proves: the predicted typical curves (fm_pred, fm_pred_ode, fm_pred_abs, fm_pred_iv, the fast R curve fm_fast_sim) equal
#         the EXACT solutions computed here independently: published closed forms (1 compartment, bolus / infusion / oral,
#         lag time), the matrix exponential of the linear compartment equations (2 / 3 compartments, transit chains, split
#         absorption) and the implicit Michaelis-Menten solution; AUC = F x dose / CL; Ka from Tmax and lambda_z; the
#         Michaelis-Menten regression recovers Vmax / Km / CL from exact data; fixef reading / writing; PML -> R expressions.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("05_initial_estimates", "predicted curves vs exact solutions, Ka from Tmax, MM regression, fixef helpers, fast R curve")
qc_step("00_shared_questions_and_files.R"); qc_step("03_exploratory_data_analysis.R")
qc_step("06_structural_model.R"); qc_step("07_parameter_settings.R"); qc_step("05_initial_estimates.R")
qc_truthL <- function(item, got, truth, tol = 0, note = "") qc_truth(item, as.numeric(got), as.numeric(truth), tol, note)
quiet <- function(expr) { r <- NULL; utils::capture.output(r <- expr); r }

# ---- independent exact solutions (written here, not taken from the app) -----------------------------------------
# matrix exponential (scaling and squaring + Taylor series), accurate to ~1e-13 for these small matrices
expm_ <- function(A) { s <- max(0, ceiling(log2(max(1, sum(abs(A)))))) + 1; B <- A / 2^s; E <- diag(nrow(A)); T <- E
  for (k in 1:40) { T <- T %*% B / k; E <- E + T }; for (i in seq_len(s)) E <- E %*% E; E }
# linear system dx/dt = K x + u (constant input u while t <= tu), x(0) = x0: amounts at each t (augmented matrix for u)
lin_sol <- function(K, x0, t, u = NULL, tu = Inf) { n <- nrow(K); if (is.null(u)) u <- rep(0, n)
  A <- rbind(cbind(K, u), 0); vapply(t, function(tt) { t1 <- min(tt, tu); y <- (expm_(A * t1) %*% c(x0, 1))[1:n]
    if (tt > tu) y <- expm_(K * (tt - tu)) %*% y; as.numeric(y) }, numeric(n)) }
cf_oral <- function(t, D, V, Cl, Ka, F = 1) { k <- Cl / V; F * D * Ka / (V * (Ka - k)) * (exp(-k * t) - exp(-Ka * t)) }   # 1 cmt oral
t <- c(0.25, 0.5, 1, 1.5, 2, 3, 4, 6, 8, 12, 16, 24)

# ---- 1. one compartment, linear: closed forms (fm_pred)
p_or <- fm_pred(t, 100, 0, TRUE, V = 20, Cl = 2.5, Ka = 1.2, F = 0.8)
qc_truthL("fm_pred oral = closed form F D Ka/(V(Ka-k)) (e^-kt - e^-Ka t)", p_or, cf_oral(t, 100, 20, 2.5, 1.2, 0.8), 1e-12)
p_iv <- fm_pred(t, 100, 0, FALSE, V = 20, Cl = 2.5, Ka = NA, F = 1)
qc_truthL("fm_pred IV bolus = D/V e^-kt", p_iv, 100 / 20 * exp(-2.5 / 20 * t), 1e-12)
p_inf <- fm_pred(c(0.5, 2, 8), 100, 2, FALSE, V = 20, Cl = 2.5, Ka = NA, F = 1); k <- 2.5 / 20; R <- 50
qc_truthL("fm_pred IV infusion (2 h) = R/CL (1 - e^-kt), then decline", p_inf,
          c(R / 2.5 * (1 - exp(-k * 0.5)), R / 2.5 * (1 - exp(-k * 2)), R / 2.5 * (1 - exp(-k * 2)) * exp(-k * 6)), 1e-12)
auc <- stats::integrate(function(x) fm_pred(x, 100, 0, TRUE, 20, 2.5, 1.2, 0.8), 0, Inf, rel.tol = 1e-10)$value
qc_truthL("AUC(0-inf) of the oral curve = F x dose / CL", auc, 0.8 * 100 / 2.5, 1e-7)
tm <- stats::optimize(function(x) -fm_pred(x, 100, 0, TRUE, 20, 2.5, 1.2, 0.8), c(0.01, 10), tol = 1e-10)$minimum
qc_truthL("Tmax of the oral curve = ln(Ka/k) / (Ka - k)", tm, log(1.2 / k) / (1.2 - k), 1e-6)
qc_expect("fm_pred oral / bolus", data.frame(t = t, oral = p_or, bolus = p_iv))

# ---- 2. nonlinear elimination (fm_pred_ode, RK4)
p_b0 <- fm_pred(t, 100, 0, TRUE, 20, 2.5, 1.2, 0.8, elim = "both", Vmax = 0, Km = 1)
qc_truthL("RK4, linear + MM with Vmax = 0 = closed form oral", p_b0, cf_oral(t, 100, 20, 2.5, 1.2, 0.8), 1e-8)
p_mm <- fm_pred(t, 100, 0, FALSE, V = 20, Cl = NA, Ka = 1, F = 1, elim = "mm", Vmax = 8, Km = 2); C0 <- 5
qc_truthL("RK4, Michaelis-Menten IV bolus: Km ln(C0/C) + (C0 - C) = Vmax t / V", 2 * log(C0 / p_mm) + (C0 - p_mm), 8 * t / 20, 1e-8)
qc_expect("fm_pred Michaelis-Menten", data.frame(t = t, mm = p_mm))

# ---- 3. any absorption, 1 - 3 compartments (fm_pred_abs, fm_pred_iv) vs matrix exponential
e1 <- list(V = 20, Cl = 2.5, Ka = 1.2)
qc_truthL("fm_pred_abs 1 cmt first-order = closed form", fm_pred_abs(t, 100, e1, 1, "linear", NULL, 0.8), cf_oral(t, 100, 20, 2.5, 1.2, 0.8), 1e-7)
el <- c(e1, Tlag = 0.4)
qc_truthL("fm_pred_abs lag time 0.4 = closed form shifted by 0.4", fm_pred_abs(t, 100, el, 1, "linear", list(type = "first", lag = TRUE)),
          cf_oral(pmax(t - 0.4, 0), 100, 20, 2.5, 1.2), 1e-7)
e2 <- list(V = 20, Cl = 2.5, Ka = 1.2, V2 = 40, Cl2 = 5)
K2 <- rbind(c(-1.2, 0, 0), c(1.2, -(2.5 + 5) / 20, 5 / 40), c(0, 5 / 20, -5 / 40))           # Aa, A1, A2
ex2 <- lin_sol(K2, c(100, 0, 0), t)[2, ] / 20
p2 <- fm_pred_abs(t, 100, e2, 2, "linear", NULL)
qc_truthL("fm_pred_abs 2 cmt oral = matrix exponential", p2, ex2, 1e-7)
ech <- c(e2, MTT = 1.5)                                                                         # 2 transit compartments, Ktr = 2 / MTT
kt <- 2 / 1.5; K4 <- rbind(c(-kt, 0, 0, 0, 0), c(kt, -kt, 0, 0, 0), c(0, kt, -1.2, 0, 0), c(0, 0, 1.2, -(2.5 + 5) / 20, 5 / 40), c(0, 0, 0, 5 / 20, -5 / 40))
exch <- lin_sol(K4, c(100, 0, 0, 0, 0), t)[4, ] / 20
qc_truthL("fm_pred_abs 2 transit compartments, 2 cmt = matrix exponential", fm_pred_abs(t, 100, ech, 2, "linear", list(type = "chain", n = 2L)), exch, 1e-6)
etr <- c(e2, MTT = 1.5, Ntr = 1)                                                               # transit statement Ntr = 1 = chain of 2
qc_truthL("fm_pred_abs transit statement Ntr = 1 = chain of 2 stages", fm_pred_abs(t, 100, etr, 2, "linear", list(type = "transit")), exch, 1e-6)
ew <- list(V = 20, Cl = 2.5, Ntr1 = 0, Ktr1 = 1.2)                                             # Weibull with n = 1: shape b = 1, scale 1/Ktr
qc_truthL("fm_pred_abs Weibull (Ntr1 = 0: shape 1) = first-order with Ka = Ktr1", fm_pred_abs(t, 100, ew, 1, "linear", list(type = "weibull", k = 1L)),
          cf_oral(t, 100, 20, 2.5, 1.2), 1e-4)
es <- list(V = 20, Cl = 2.5, Ka1 = 2, Ka2 = 0.3, logitF1 = stats::qlogis(0.3))
qc_truthL("fm_pred_abs split 30 % / 70 % (Ka1 = 2, Ka2 = 0.3) = sum of 2 closed forms", fm_pred_abs(t, 100, es, 1, "linear", list(type = "split", k = 2L)),
          cf_oral(t, 30, 20, 2.5, 2) + cf_oral(t, 70, 20, 2.5, 0.3), 1e-4)
e3 <- list(V = 10, Cl = 2, V2 = 30, Cl2 = 4, V3 = 100, Cl3 = 1)
K3 <- rbind(c(-(2 + 4 + 1) / 10, 4 / 30, 1 / 100), c(4 / 10, -4 / 30, 0), c(1 / 10, 0, -1 / 100))
qc_truthL("fm_pred_iv 3 cmt bolus = matrix exponential", fm_pred_iv(t, 100, e3, 3, "linear", 0), lin_sol(K3, c(100, 0, 0), t)[1, ] / 10, 1e-7)
qc_truthL("fm_pred_iv 3 cmt infusion 1.5 h = matrix exponential with input", fm_pred_iv(t, 100, e3, 3, "linear", 1.5),
          lin_sol(K3, c(0, 0, 0), t, u = c(100 / 1.5, 0, 0), tu = 1.5)[1, ] / 10, 5e-3,
          "known: ~0.1 % after the end of the infusion (the RK4 step that holds the end of the infusion; preview curve only)")
qc_expect("fm_pred_abs / fm_pred_iv curves", data.frame(t = t, oral_2cmt = p2, chain2 = fm_pred_abs(t, 100, ech, 2, "linear", list(type = "chain", n = 2L)),
          weibull1 = fm_pred_abs(t, 100, ew, 1, "linear", list(type = "weibull", k = 1L)), iv_3cmt = fm_pred_iv(t, 100, e3, 3, "linear", 1.5)))

# ---- 4. Ka from Tmax and lambda_z (1 compartment: Tmax = ln(Ka/k)/(Ka - k))
ka <- c(0.8, 1.2, 2); lz <- c(0.1, 0.15, 0.2); tmx <- log(ka / lz) / (ka - lz)
qc_truthL("nca_ka_tmax: Ka recovered from Tmax (geometric mean), lambda_z", nca_ka_tmax(tmx, lz), c(signif(exp(mean(log(ka))), 4), signif(exp(mean(log(lz))), 4)), 1e-9)

# ---- 5. Michaelis-Menten starting values: CL per dose = CLbase + Vmax / (Km + Cavg), exact data
tb <- data.frame(Dose = c(10, 50, 200, 500), N_profiles = 6, Cavg = c(1, 5, 20, 50)); tb$CL <- 2 + 100 / (5 + tb$Cavg)
r <- quiet(fm_mm_regression(tb, "both", TRUE, 5))
qc_truthL("MM regression, Km fixed at the true 5: CLbase = 2, Vmax = 100", c(r$Cl, r$Vmax), c(2, 100), 1e-10)
r2 <- quiet(fm_mm_regression(transform(tb, CL = 100 / (5 + Cavg)), "mm", FALSE, 12))
qc_truthL("MM regression, Km estimated (start 12): Vmax = 100, Km = 5", c(r2$Vmax, r2$Km), c(100, 5), 1e-4)
qc_expect("MM regressions", list(both_Cl = r$Cl, both_Vmax = r$Vmax, both_Km = r$Km, mm_Vmax = r2$Vmax, mm_Km = r2$Km))

# ---- 6. fixef lines: read and write (model of example 00; example 18 = the same model with the NCA values written in)
l00 <- readLines(qc_data_path("expected_builder_1cmt_oral.mdl")); l18 <- readLines(qc_data_path("expected_builder_1cmt_oral_from_NCA.mdl"))
fx <- fm_fixefs(l00)
qc_truthL("fm_fixefs: tvV, tvKa, tvCl, tvCMultStdev = 10, 1, 1, 0.3 (lower 0)", c(fx$value, fx$lower[1:3]), c(10, 1, 1, 0.3, 0, 0, 0), 0)
f18 <- fm_fixefs(fm_set_fixefs(l00, list(tvV = 97.89, tvKa = 2.472, tvCl = 3.509)))
qc_truthL("fm_set_fixefs: the NCA values = fixefs of the expected model of example 18", identical(f18, fm_fixefs(l18)), 1)
qc_expect("fm_fixefs after fm_set_fixefs", f18)
qc_expect("slider settings", as.data.frame(fm_par_specs(c("V", "Cl", "Ka", "F", "Ntr", "logitF1", "Tlag1"),
          list(V = 20, Cl = 2.5, Ka = 1.2, F = 0.6, Ntr = 3, logitF1 = 0.2, Tlag1 = 0.3), 24)))

# ---- 7. PML expressions -> R (cond ? a : b, &&, ||)
s <- c("x > 0 ? 1 : y > 0 ? 2 : 3", "(t < 2 && D > 0) ? Ka * (1 + E) : 0", "a || b")
rr <- fm_pml_to_r(s)
qc_truthL("PML -> R text", identical(rr, c("ifelse(x > 0, 1, ifelse(y > 0, 2, 3))", "ifelse((t < 2 & D > 0), Ka * (1 + E), 0)", "a | b")), 1)
ev <- function(e, ...) eval(parse(text = e), list(...))
qc_truthL("PML -> R evaluated (x = -1, y = 1 -> 2; t = 1, D = 5 -> 2.4)", c(ev(rr[1], x = -1, y = 1), ev(rr[2], t = 1, D = 5, Ka = 2, E = 0.2)), c(2, 2.4), 1e-12)

# ---- 8. fast R curve of a model file (fm_fast_sim): example 00 model on its data = the closed form (V 10, Ka 1, Cl 1)
mb <- l00[grep("\\{", l00)[1]:max(grep("\\}", l00))]
fs <- fm_fast_sim(mb, c("id=ID", "time=TIME", "Aa=Aa", "CObs=CObs"), qc_data("tutorial_pk.csv"))
cv <- fs$curve(list()); c50 <- cv[cv$dose == cv$dose[1] & cv$t > 0, ]
qc_truthL("fm_fast_sim: typical curve of the first dose group = closed form (dose 50)", c50$p, cf_oral(c50$t, 50, 10, 1, 1), 1e-6)
cv2 <- fs$curve(list(tvV = 30, tvCl = 4)); c2 <- cv2[cv2$dose == cv2$dose[1] & cv2$t > 0, ]
qc_truthL("fm_fast_sim: with tvV = 30, tvCl = 4 = closed form", c2$p, cf_oral(c2$t, 50, 30, 4, 1), 1e-6)
qc_expect("fm_fast_sim groups and curve (every 25th point)", cv[seq(1, nrow(cv), 25), ])
qc_end()