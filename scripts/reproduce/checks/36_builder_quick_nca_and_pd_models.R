# CHECK 36 - Model builder: quick NCA, PD models, average PK (QC step script 36_builder_quick_nca_and_pd_models.R)
# Data: a noise-free 1-compartment IV bolus profile made here (V 10, CL 2: exact answers known); simulated datasets
#       data/sim_auto_iv_bolus_doses_rsnlme.csv, sim_auto_oral_actual_times_rsnlme.csv, sim_auto_oral_md_rsnlme.csv,
#       sim_2cmt_ivpo_crossover_rsnlme.csv, sim_1cmt_oral_tte_emax_rsnlme.csv, sim_1cmt_oral_rtte_emax_rsnlme.csv,
#       sim_1cmt_oral_irm1_md_rsnlme.csv, sim_pkpd_effect_cmt_emax_rsnlme.csv, sim_auto_pkpd_2cmt_iv_sigimax_rsnlme.csv;
#       the expected PK/PD models of testing_shiny (cases 30, 31, 34, 57 - 59).
# Proves: the quick NCA (starting values of every automatic route) finds CL = 2, V = 10, lambda_z = 0.2 on the exact profile;
#         on the simulated studies it gives the CL, V (and F of the IV + oral crossover) written in the steps of testing_shiny
#         cases 39, 41, 42, 44, 55 - 59 when they were run in the app (independent records); its full tables are recorded;
#         the PD models (direct Emax, effect compartment, indirect response, logistic growth + kill, sigmoid inhibition) give
#         exactly the PML of the expected models of testing_shiny; the average PK puts the NCA values into the model.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("36_builder_quick_nca_and_pd_models", "quick NCA (exact profile, simulated studies) and PD models -> expected PML")
# script 36 is one piece of model_graph.R: the whole file (scripts 30 - 43, functions only) is read
for (f in c("00_shared_questions_and_files.R", "03_exploratory_data_analysis.R", "06_structural_model.R", "05_initial_estimates.R")) qc_step(f)      # curve stripping
for (f in c("30_builder_model_description.R", "31_builder_categorical_irt_count.R", "32_builder_time_to_event_and_markov.R", "33_builder_pml_code.R",
            "34_builder_covariates_bootstrap_scenarios.R", "35_builder_automatic_pk.R", "36_builder_quick_nca_and_pd_models.R",
            "37_builder_automatic_categorical.R", "38_builder_automatic_count.R", "39_builder_automatic_markov.R", "40_builder_automatic_time_to_event.R",
            "41_builder_automatic_pkpd.R", "42_builder_diagram.R", "43_builder_library.R")) qc_step(f)
`%||%` <- function(a, b) if (is.null(a)) b else a
lines_of <- function(x) sub("\\s+$", "", unlist(strsplit(paste(x, collapse = "\n"), "\n", fixed = TRUE)))
same_file <- function(item, txt, case, file) { qc_expect_text(item, txt)
  e <- lines_of(readLines(qc_data_path(sprintf("builder_expected_%s__%s", case, file)), warn = FALSE))
  qc_truth(paste(item, "= testing_shiny", file), as.numeric(identical(e, lines_of(txt))), 1, 0, note = sprintf("%s/%s, %d lines", case, file, length(e))) }
setv <- function(m, v) { for (p in names(v)) m <- mg_set_par(m, p, value = v[[p]]); m }
errs <- function(m, e) { for (n in names(e)) { i <- match(n, m$obs$name); if (!is.na(e[[n]][1])) m$obs$sd[i] <- e[[n]][1]; if (!is.na(e[[n]][2])) m$obs$psd[i] <- e[[n]][2] }; m }
LIB <- function(k) MG_TEMPLATES[[k]]()
pd_lib <- function(pk, kind, model, ...) { r <- mb_add_pd(LIB(pk), kind, model, ...); if (is.character(r)) stop(r); r }
val <- function(m, p) { pv <- mg_params(m); pv$value[pv$name == p] }

# 1. exact profile: 4 subjects, IV bolus 100, C = 10 exp(-0.2 t) (V 10, CL 2), samples 0.01 ... 48 h
tt <- c(0.01, 0.5, 1, 2, 4, 6, 8, 12, 24, 36, 48)
ex <- do.call(rbind, lapply(1:4, function(i) rbind(data.frame(ID = i, TIME = 0, A1 = 100, CObs = NA), data.frame(ID = i, TIME = tt, A1 = NA, CObs = 10 * exp(-0.2 * tt)))))
r <- suppressWarnings(mb_quick_nca(ex, "ID", "TIME", "A1", "CObs", route = "iv"))      # (lm warns: an exact fit)
auc_hand <- sum((10 * exp(-0.2 * tt[-length(tt)]) - 10 * exp(-0.2 * tt[-1])) / 0.2) + 10 * exp(-0.2 * 48) / 0.2     # log-down trapezoids from the first sample + extrapolation
qc_truth("hand: lambda_z = 0.2 (exact log-linear decline)", r$tab$lambda_z, 0.2, 1e-12)
qc_truth("hand: CL = dose / AUCinf (3 significant digits)", r$tv[["tvCl"]], signif(100 / auc_hand, 3), 1e-12, note = sprintf("AUCinf %.4f", auc_hand))
z <- function(t) 100 / 20 * (0.7 * exp(-0.9 * t) + 0.3 * exp(-0.05 * t)); k21 <- 0.7 * 0.05 + 0.3 * 0.9; k10 <- 0.9 * 0.05 / k21; k12 <- 0.95 - k21 - k10      # two exponentials, V = 20
e2 <- do.call(rbind, lapply(1:3, function(i) rbind(data.frame(ID = i, TIME = 0, A1 = 100, CObs = NA), data.frame(ID = i, TIME = tt, A1 = NA, CObs = z(tt)))))
qc_truth("hand: two exponentials: V2 = k12 V / k21, Cl2 = k12 V in the quick NCA (2 %)", suppressWarnings(mb_quick_nca(e2, "ID", "TIME", "A1", "CObs", route = "iv"))$strip[c("V2", "Cl2")], c(k12 * 20 / k21, k12 * 20), 0.02)
qc_truth("truth: CL = 2, V = 10 of the profile (within 1 %)", r$tv[c("tvCl", "tvV")], c(2, 10), 0.01)

# 2. the simulated studies of the automatic routes: full NCA tables recorded; CL, V as written in testing_shiny steps.txt
nca <- function(f, dose, obs, addl = NA, ii = NA, strat = character(0), route = "oral") mb_quick_nca(qc_data(f), "ID", "TIME", dose, obs, addl, ii, strat, route)
R39 <- nca("sim_auto_iv_bolus_doses_rsnlme.csv", "A1", "CObs", strat = "DOSE", route = "iv"); qc_expect("39 IV bolus, 3 doses: NCA table", R39$tab)
qc_truth("39 steps.txt: CL about 2", R39$tv[["tvCl"]], 2, 0.05)
R41 <- nca("sim_auto_oral_actual_times_rsnlme.csv", "Aa", "CObs"); qc_expect("41 oral, actual times: NCA table", R41$tab)
qc_truth("41 steps.txt: 'binned: 6 bins', Tlag about 0.5", as.numeric(c(grepl("binned: 6 bins", R41$tab$Times), abs(R41$tv[["tvTlag"]] - 0.5) <= 0.05)), c(1, 1), 0)
R42 <- nca("sim_auto_oral_md_rsnlme.csv", "Aa", "CObs", "ADDL", "II", "DOSE"); qc_expect("42 oral, 7 daily doses: NCA table", R42$tab)
qc_truth("42 steps.txt: first dose, AUCinf 23 % and 20 % extrapolated", as.numeric(sub("^.*\\(([0-9]+) %.*$", "\\1", R42$tab$`AUC basis`)), c(23, 20), 0)
d44 <- qc_data("sim_2cmt_ivpo_crossover_rsnlme.csv"); R44 <- mb_quick_nca_ivpo(d44, "ID", "TIME", "A1", "Aa", "CObs")
qc_expect("44 IV + oral crossover: NCA table", R44$tab); qc_expect("44 IV + oral crossover: starting values", R44$tv)
qc_truth("44 steps.txt: CL(IV) 2.99, CL/F(oral) 4.94", R44$tab$CL, c(2.99, 4.94), 1e-9)
qc_truth("44 steps.txt: F = 0.61 (= 2.99 / 4.94)", R44$tv[["F"]], 0.61, 0.01)
R55 <- nca("sim_1cmt_oral_tte_emax_rsnlme.csv", "AMT", "CONC", "ADDL", "II", "DOSE"); qc_expect("55 TTE study: NCA starting values", R55$tv)
qc_truth("55 steps.txt: quick NCA Cl 1.92, V 20.7", R55$tv[c("tvCl", "tvV")], c(1.92, 20.7), 1e-9)
R56 <- nca("sim_1cmt_oral_rtte_emax_rsnlme.csv", "AMT", "CONC", "ADDL", "II", "DOSE"); qc_expect("56 repeated TTE study: NCA starting values", R56$tv)
qc_truth("56 steps.txt: NCA Cl 2.02, V 21", R56$tv[c("tvCl", "tvV")], c(2.02, 21), 1e-9)
R57 <- nca("sim_1cmt_oral_irm1_md_rsnlme.csv", "Aa", "CObs", "ADDL", "II", "DOSE"); qc_expect("57 indirect response study: NCA starting values", R57$tv)
qc_truth("57 steps.txt: quick NCA Cl 4.55, V 47.3", R57$tv[c("tvCl", "tvV")], c(4.55, 47.3), 1e-9)
R58 <- nca("sim_pkpd_effect_cmt_emax_rsnlme.csv", "A1", "CObs", strat = "DOSE", route = "iv"); qc_expect("58 effect compartment study: NCA starting values", R58$tv)
qc_truth("58 steps.txt: NCA Cl 1.95, V 21.1", R58$tv[c("tvCl", "tvV")], c(1.95, 21.1), 1e-9)
R59 <- nca("sim_auto_pkpd_2cmt_iv_sigimax_rsnlme.csv", "AMT", "CONC", strat = "DOSE", route = "iv"); qc_expect("59 2-compartment IV study: NCA starting values", R59$tv)
qc_truth("59 steps.txt: quick NCA Cl 3.4, V 91.7", R59$tv[c("tvCl", "tvV")], c(3.4, 91.7), 1e-9)

# 3. the average PK: the NCA values go into the model (case 55: 1 compartment oral, proportional error)
m55 <- mg_tpl_pk(1, "oral"); m55$obs <- m55$obs[0, ]; m55 <- mg_add_obs(m55, "CObs", "C", "prop")
a55 <- suppressWarnings({ utils::capture.output(x <- mg_auto_pk_start(m55, qc_data("sim_1cmt_oral_tte_emax_rsnlme.csv"),
         c(id = "ID", time = "TIME", Aa = "AMT", ADDL = "ADDL", II = "II", CObs = "CONC"), "CObs", "DOSE")); x })
qc_truth("hand: average PK = the NCA values Cl, V, Ka", c(val(a55, "Cl"), val(a55, "V"), val(a55, "Ka")), R55$tv[c("tvCl", "tvV", "tvKa")], 1e-12)
qc_expect_text("55 model with the average PK starting values", mg_pml(a55))

# 4. PD models added to a PK model = the expected models of testing_shiny
same_file("30 indirect response 1 (inhibition of Kin)", mg_pml(pd_lib("PK - 1 compartment, oral", "indirect", "1")), "30_pkpd_indirect_response", "A_pk_idr1.mdl")
same_file("31 logistic growth + kill", mg_pml(pd_lib("PK - 1 compartment, oral", "dyn", "logis_kill")), "31_pkpd_logistic_kill", "A_pk_logistic_kill.mdl")
same_file("34 effect compartment + Emax", mg_pml(pd_lib("PK - 1 compartment, IV bolus", "direct", "emax", ecomp = TRUE)), "34_pkpd_effect_compartment", "A_pk_ecomp_emax.mdl")
same_file("57 indirect response 1, true values", mg_pml(errs(setv(pd_lib("PK - 1 compartment, oral", "indirect", "1"), c(V = 50, Cl = 5, Ka = 1, R0 = 100, Kout = 0.1, logitImax = 1.386, IC50 = 3)),
          list(CObs = c(0.01, 0.1), RObs = c(4, NA)))), "57_auto_pkpd_indirect", "A_expected.mdl")
same_file("58 effect compartment Emax, true values", mg_pml(errs(setv(pd_lib("PK - 1 compartment, IV bolus", "direct", "emax", ecomp = TRUE), c(V = 20, Cl = 2, ke0 = 0.5, E0 = 10, Emax = 50, EC50 = 2)),
          list(CObs = c(0.01, 0.1), EObs = c(2, NA)))), "58_auto_pkpd_effect_cmt", "A_expected.mdl")
m59 <- LIB("PK - 2 compartments, IV bolus"); m59$obs <- m59$obs[0, ]; m59 <- mg_add_obs(m59, "CObs", "C", "prop")
m59 <- mb_add_pd(m59, "direct", "emax", "C", inhib = TRUE, sigmoid = TRUE)
same_file("59 sigmoid inhibition, 2 compartments, true values", mg_pml(errs(setv(m59, c(V = 10, Cl = 3, V2 = 30, Cl2 = 2, E0 = 80, logitImax = 2.197, IC50 = 2, Gam = 2.5)),
          list(CObs = c(NA, 0.1), EObs = c(3, NA)))), "59_auto_pkpd_2cmt_sigmoid", "A_expected.mdl")
i1 <- pd_lib("PK - 1 compartment, oral", "indirect", "1")
qc_truth("hand: indirect response 1: Kin = R0 * Kout, R(0) = R0, Imax = ilogit(logitImax)", as.numeric(c(
  any(gsub("\\s", "", i1$defs$expr[i1$defs$name == "Kin"]) == "R0*Kout"), i1$cmts$init[i1$cmts$name == "R"] == "R0", gsub("\\s", "", i1$defs$expr[i1$defs$name == "Imax"]) == "ilogit(logitImax)")), c(1, 1, 1), 0)
qc_truth("hand: a name already used is refused (Emax added twice)", as.numeric(is.character(mb_add_pd(pd_lib("PK - 1 compartment, oral", "direct", "emax"), "direct", "emax"))), 1, 0)
qc_end()