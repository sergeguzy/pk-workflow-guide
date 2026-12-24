# CHECK 34 - Model builder: covariate search, scenarios, profile, simulation (QC step script 34_builder_covariates_bootstrap_scenarios.R)
# Data: no dataset is read: these functions run NLME fits on a finished model. Here every NLME fit is replaced by a stub whose
#       -2LL is set by hand from the relations in the model it receives (base 1000; WT on V -25; AGE on Cl -5; SEX on Cl -2.5),
#       so the decisions of the search can be worked out by hand (chi-square, 1 degree of freedom per relation).
# Proves: the covariate search of the builder (mg_scm_run, with the step 3 search scm_run) includes / removes exactly what
#         the hand calculation says (forward p < 0.05: V-WT then Cl-AGE, never Cl-SEX; backward p < 0.01: Cl-AGE removed,
#         V-WT kept), with p-values = pchisq computed here; each candidate model carries its relations (power form centred
#         on the given centre) and maps its covariate columns; the scenarios table (mg_scen_run) has -2LL differences, df,
#         likelihood-ratio p-values, AIC order and best flags equal to a hand calculation; the profile and simulation
#         wrappers pass every setting of the specification to the step 3 functions (stubs record them).
#         A covariate added or removed starts from the individual effects of the current fit (mg_scm_start): hand regression.
#         NOT covered: mg_boot_run (it needs the NLME engine and RsNLME bootstrap from its first lines) and the real fits.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("34_builder_covariates_bootstrap_scenarios", "covariate search and scenarios with hand-set -2LL: decisions = hand calculation")
pkwf_root <- function() qc_tmp("pkwf_home")          # never the user's own PK_workflow folder
for (f in c("00_shared_questions_and_files.R", "02_column_mapping.R", "03_exploratory_data_analysis.R", "06_structural_model.R", "07_parameter_settings.R",
            "05_initial_estimates.R", "11_covariate_search.R", "30_builder_model_description.R", "31_builder_categorical_irt_count.R",
            "32_builder_time_to_event_and_markov.R", "33_builder_pml_code.R", "34_builder_covariates_bootstrap_scenarios.R", "35_builder_automatic_pk.R",
            "36_builder_quick_nca_and_pd_models.R", "37_builder_automatic_categorical.R", "38_builder_automatic_count.R", "39_builder_automatic_markov.R",
            "40_builder_automatic_time_to_event.R", "41_builder_automatic_pkpd.R", "42_builder_diagram.R", "43_builder_library.R")) qc_step(f)
quiet <- function(expr) { r <- NULL; utils::capture.output(r <- expr); r }
# the fit stub: -2LL from the relations present in the model text; nParm = 5 + number of covariate effects; Overall.csv written
CAP <- new.env()
fm2_fit <- function(ctx, stem, l, mstr, desc, data_file, ea, host, est, ...) { txt <- paste(l, collapse = "\n")
  ofv <- 1000 - 25 * grepl("covariate(WT)", txt, fixed = TRUE) - 2.5 * grepl("covariate(SEX", txt, fixed = TRUE) - 5 * grepl("covariate(AGE)", txt, fixed = TRUE)
  np <- 5 + length(grep("covariate effect", l)); fd <- file.path(ctx$mdir, stem); dir.create(fd, showWarnings = FALSE)
  utils::write.csv(data.frame(`-2LL` = ofv, nParm = np, AIC = ofv + 2 * np, BIC = ofv + log(100) * np, RetCode = 1, Condition = 10, check.names = FALSE), file.path(fd, "Overall.csv"), row.names = FALSE)
  CAP[[stem]] <- list(pml = l, map = mstr, ofv = ofv); list(ofv = ofv, fit_dir = fd, est = list(th = c(tvV = 10), om = list()), npar = np) }
m <- mg_tpl_pk(1, "oral")
m$covs <- rbind(mg_empty()$covs, mg_df(name = c("WT", "SEX", "AGE"), type = c("cont", "cat", "cont"), center = c("70", "", "40"), levels = c("", "0,1", ""), ref = c("", "0", "")))
mp <- c("id=ID", "time=TIME", "Aa=AMT", "CObs=CONC")

# 1. covariate search
rd <- qc_tmp("scm")
B <- list(m = m, cands = mg_df(par = c("V", "Cl", "Cl"), cov = c("WT", "SEX", "AGE"), form = c("power", "cat", "power"), expr = "", init = NA_real_),
          map = mp, data_file = "data.csv", estargs = "method=FOCE-ELS", host = list(), rd = rd, afwd = 0.05, abwd = 0.01, stem = "pk1", base_fit = NULL)
saveRDS(B, file.path(rd, "spec.rds")); quiet(mg_scm_run(file.path(rd, "spec.rds")))
L <- utils::read.csv(file.path(rd, "scm_log.csv")); res <- readRDS(file.path(rd, "scm_result.rds"))
qc_expect("SCM log (every fit, p-values, decisions)", L[, c("Direction", "Step", "Relation", "OFV", "dOFV", "df", "p_value", "Selected")])
qc_truth("hand: p-values = pchisq(drop of -2LL, 1 df): 25 -> 5.733e-07, 5 -> 0.02535, 2.5 -> 0.1138", L$p_value[match(c("V-WT", "Cl-AGE", "Cl-SEX"), L$Relation)],
         signif(stats::pchisq(c(25, 5, 2.5), 1, lower.tail = FALSE), 4), 1e-9)
sel <- function(dir, st) L$Relation[L$Direction == dir & L$Step == st & L$Selected]
qc_truth("hand: forward step 1 includes V-WT, step 2 Cl-AGE, step 3 nothing (Cl-SEX p 0.11 > 0.05)",
         as.numeric(c(identical(sel("forward", 1), "V-WT"), identical(sel("forward", 2), "Cl-AGE"), length(sel("forward", 3)) == 0, max(L$Step[L$Direction == "forward"]) == 3)), rep(1, 4), 0)
qc_truth("hand: backward removes Cl-AGE (p 0.025 > 0.01), keeps V-WT; final -2LL 975, base 1000", as.numeric(c(identical(sel("backward", 1), "Cl-AGE"), identical(res$selected, "V-WT"),
         res$ofv == 975, res$base_ofv == 1000, identical(res$covrel$par, "V"), identical(res$covrel$cov, "WT"))), rep(1, 6), 0)
f2 <- CAP$scm_f02_ClAGE
qc_truth("hand: model V-WT + Cl-AGE: power relations centred on 70 and 40, the covariates declared and mapped",
         as.numeric(c(any(grepl("stparm(V = tvV * (WT/70)^dVdWT * exp(nV))", f2$pml, fixed = TRUE)), any(grepl("stparm(Cl = tvCl * (AGE/40)^dCldAGE * exp(nCl))", f2$pml, fixed = TRUE)),
                      all(c("WT=WT", "AGE=AGE") %in% f2$map), !any(grepl("SEX", f2$pml)))), rep(1, 4), 0)
qc_expect_text("SCM: model with V-WT and Cl-AGE", f2$pml)
qc_expect_text("SCM: model with V-WT and Cl-SEX (categorical)", CAP$scm_f02_ClSEX$pml)

# 2. covariate scenarios
rs <- qc_tmp("scen")
S <- list(m = m, stem = "pk1", scen = list("WT on V" = "V|WT", "WT on V + AGE on Cl" = c("V|WT", "Cl|AGE"), "SEX on Cl" = "Cl|SEX"),
          old_key = character(0), old_form = character(0), old_expr = character(0), map = mp, data_file = "data.csv", estargs = "", host = list(), rd = rs, base = TRUE)
saveRDS(S, file.path(rs, "spec.rds")); quiet(mg_scen_run(file.path(rs, "spec.rds")))
T <- utils::read.csv(file.path(rs, "SCENARIOS_RESULTS.csv"), check.names = FALSE)
qc_expect("scenarios table", T[, c("Scenario", "Relations", "-2LL", "NPar", "dOFV", "df", "p", "AIC", "BIC", "Best AIC", "Best BIC")])
H <- data.frame(Scenario = c("(base)", "WT on V", "WT on V + AGE on Cl", "SEX on Cl"), ofv = c(1000, 975, 970, 997.5), np = c(5, 6, 7, 6))
H$aic <- H$ofv + 2 * H$np; H$dofv <- H$ofv - 1000; H$df <- H$np - 5; H$p <- ifelse(H$df > 0, signif(stats::pchisq(-H$dofv, H$df, lower.tail = FALSE), 3), NA)
H <- H[order(H$aic), ]
qc_truth("hand: scenarios sorted by AIC (WT + AGE 984, WT 987, base 1010, SEX 1009.5) with dOFV, df, p of the LRT vs base",
         { k <- match(H$Scenario, T$Scenario); z <- c(k, T$dOFV[k], T$df[k], T$p[k]); z[is.na(z)] <- -1; z },
         { z <- c(seq_len(nrow(H)), H$dofv, H$df, H$p); z[is.na(z)] <- -1; z }, 1e-9)
qc_truth("hand: best AIC and best BIC = 'WT on V + AGE on Cl' (BIC 970 + 7 log(100) = 1002.2 < 975 + 6 log(100) = 1002.6)",
         as.numeric(c(T$Scenario[T$`Best AIC` == "<-"] == "WT on V + AGE on Cl", T$Scenario[T$`Best BIC` == "<-"] == "WT on V + AGE on Cl")), c(1, 1), 0)
qc_truth("hand: the SEX scenario model contains SEX; the WT scenario has the power form (WT/70)^dVdWT", as.numeric(c(any(grepl("SEX", CAP$sc_SEX_on_Cl$pml)),
         any(grepl("(WT/70)^dVdWT", CAP$sc_WT_on_V$pml, fixed = TRUE)))), c(1, 1), 0)

# 3. profile and simulation wrappers: every setting reaches the step 3 function
got <- new.env()
fm_profile <- function(fit_dir, rd, cores, nse, npts, level, pars) { got$prof <- list(fit_dir, rd, cores, nse, npts, level, pars); "ok" }
fm_simulate <- function(fit_dir, rd, regimens, dose_to, nsub, iiv, unc, tend, low, high, seed) { got$sim <- list(fit_dir, rd, regimens, dose_to, nsub, iiv, unc, tend, low, high, seed); "ok" }
sp <- file.path(qc_tmp("wr"), "prof.rds"); saveRDS(list(fit_dir = "F", rd = "R", cores = 3, nse = 4, npts = 9, level = 0.9, pars = c("tvV", "tvCl")), sp); mg_prof_run(sp)
ss <- file.path(qc_tmp("wr"), "sim.rds"); saveRDS(list(fit_dir = "F", rd = "R", regimens = "100, 12, 5", dose_to = "Aa", nsub = 200, iiv = TRUE, unc = FALSE, tend = 96,
                                                       low = 1, high = 10, seed = 123), ss); mg_sim_run(ss)
qc_truth("hand: profile settings passed unchanged (cores 3, nse 4, npts 9, level 0.9, 2 parameters)", as.numeric(identical(got$prof, list("F", "R", 3, 4, 9, 0.9, c("tvV", "tvCl")))), 1, 0)
qc_truth("hand: simulation settings passed unchanged (regimen, dose point, 200 subjects, IIV, end 96 h, window 1 - 10, seed 123)",
         as.numeric(identical(got$sim, list("F", "R", "100, 12, 5", "Aa", 200, TRUE, FALSE, 96, 1, 10, 123))), 1, 0)
# 4. starting values of a covariate added or removed (mg_scm_start), and the second fit when a larger model ends above the smaller one
fd <- qc_tmp("start"); id <- 1:40; wt <- 50 + id; sx <- rep(0:1, 20); noise <- 0.15 * rep(c(1, -1, -1, 1), 10)
eta <- 0.8 * log(wt / 70) + 0.6 * sx - 0.3 + noise; utils::write.csv(data.frame(Scenario = "W", ID = id, nCl = eta), file.path(fd, "Eta.csv"), row.names = FALSE)
dd <- data.frame(ID = rep(id, each = 2), WT = rep(wt, each = 2), SEX = rep(sx, each = 2)); est <- list(th = c(tvCl = 2), om = c(nCl = 0.2))
two <- mg_add_covrel(mg_add_covrel(m, "Cl", "WT", "power"), "Cl", "SEX", "cat"); s <- mg_scm_start(m, two, est, fd, dd, "ID"); X <- cbind(1, log(wt / 70), sx); h <- solve(t(X) %*% X, t(X) %*% eta)
qc_truth("hand: starting values of Cl-WT + Cl-SEX = normal equations on the ETAs (typical value, both effects, omega)", unname(c(s$th[["tvCl"]], s$th[["dCldWT"]], s$th[["dCldSEX1"]], s$om[["nCl"]])),
         c(2 * exp(h[1]), h[2], h[3], 0.2 * stats::var(as.numeric(eta - X %*% h)) / stats::var(eta)), 1e-4)
b <- list(th = c(tvCl = 2, dCldSEX1 = 0.6), om = c(nCl = 0.01)); utils::write.csv(data.frame(Scenario = "W", ID = id, nCl = noise), file.path(fd, "Eta.csv"), row.names = FALSE)
s <- mg_scm_start(mg_add_covrel(m, "Cl", "SEX", "cat"), m, b, fd, dd, "ID"); y <- noise + 0.6 * sx
qc_truth("hand: Cl-SEX removed: its effect goes back into the typical value and the omega", c(s$th[["tvCl"]], s$om[["nCl"]]), c(2 * exp(mean(y)), 0.01 * min(20, stats::var(y) / stats::var(noise))), 1e-6)
utils::write.csv(data.frame(Scenario = "W", ID = id, nCl = eta), file.path(fd, "Eta.csv"), row.names = FALSE); N <- character(0)
fm2_fit <- function(ctx, stem, l, mstr, desc, data_file, ea, host, est, ...) { N <<- c(N, stem); o <- if (grepl("r$", stem)) 980 else 1003      # the first fit stops too early (above the base, 1000)
  list(ofv = o, fit_dir = fd, est = list(th = c(tvCl = 2), om = c(nCl = 0.2)), npar = 6) }
rs <- qc_tmp("retry"); utils::write.csv(dd, file.path(rs, "d.csv"), row.names = FALSE)
B$m <- m; B$cands <- B$cands[2, ]; B$rd <- rs; B$data_file <- file.path(rs, "d.csv"); B$base_fit <- list(ofv = 1000, fit_dir = fd, est = est, npar = 5); saveRDS(B, file.path(rs, "spec.rds")); quiet(mg_scm_run(file.path(rs, "spec.rds")))
qc_truth("hand: a larger model above the smaller one (1003 > 1000) is fitted again, the better fit (980) is kept", as.numeric(c(identical(N[1:2], c("scm_f01_ClSEX", "scm_f01_ClSEXr")), readRDS(file.path(rs, "scm_result.rds"))$ofv == 980)), c(1, 1), 0)
qc_end()