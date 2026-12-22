# CHECK 43 - Model builder: the built-in models of the Library (QC step script 43_builder_library.R)
# Data: no dataset; the expected models of testing_shiny built from Library models (data/builder_expected_<case>__<model>.mdl:
#       cases 20 - 24, 26 - 28, 32, 33, 35, 39 - 44, 72, 75).
# Proves: every built-in PK / parent-metabolite / Markov model of the Library gives the same PML as recorded at the build, has no
#         error in mg_check, and the 19 Library models used by the test examples give exactly the PML of the expected models of
#         testing_shiny (independent truths); the Markov + exposure models (mg_tpl_mkv_expo, every exposure source and drug
#         factor) are recorded, and their key equations, starting values and box positions are checked against hand-written
#         answers (rate replaced by kS0S1_0 * (1 + Emax * C / (EC50 + C)), EC50 = the typical exposure, Slope = 0.5 / exposure ...).
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("43_builder_library", "every Library model -> PML; the models of the test examples = testing_shiny; Markov + exposure")
# script 43 is the last piece of model_graph.R and uses the earlier pieces (mg_abs_variant of 35 ...): scripts 30 - 43 are read
for (f in c("30_builder_model_description.R", "31_builder_categorical_irt_count.R", "32_builder_time_to_event_and_markov.R", "33_builder_pml_code.R",
            "34_builder_covariates_bootstrap_scenarios.R", "35_builder_automatic_pk.R", "36_builder_quick_nca_and_pd_models.R",
            "37_builder_automatic_categorical.R", "38_builder_automatic_count.R", "39_builder_automatic_markov.R", "40_builder_automatic_time_to_event.R",
            "41_builder_automatic_pkpd.R", "42_builder_diagram.R", "43_builder_library.R")) qc_step(f)
`%||%` <- function(a, b) if (is.null(a)) b else a
lines_of <- function(x) sub("\\s+$", "", unlist(strsplit(paste(x, collapse = "\n"), "\n", fixed = TRUE)))
same_file <- function(item, txt, case, file) { e <- lines_of(readLines(qc_data_path(sprintf("builder_expected_%s__%s", case, file)), warn = FALSE))
  qc_truth(paste(item, "= testing_shiny", file), as.numeric(identical(e, lines_of(txt))), 1, 0, note = sprintf("%s/%s, %d lines", case, file, length(e))) }
setv <- function(m, v) { for (p in names(v)) m <- mg_set_par(m, p, value = v[[p]]); m }
val <- function(m, p) { pv <- mg_params(m); pv$value[pv$name == p] }
has <- function(m, line) as.numeric(any(trimws(sub("#.*$", "", lines_of(mg_pml(m)))) == line))

# 1. every built-in model: PML recorded, no error
B <- c(MG_TEMPLATES, MG_MKV_TEMPLATES)
nerr <- integer(0)
for (k in names(B)) { m <- B[[k]](); qc_expect_text(paste("Library:", k), mg_pml(m)); nerr[k] <- length(mg_check(m)$errors) }
qc_truth(sprintf("no error in the %d Library models (mg_check)", length(B)), sum(nerr), 0, 0, note = if (any(nerr > 0)) paste(names(nerr)[nerr > 0], collapse = "; ") else "")
qc_expect("number of Library models (PK and parent-metabolite, Markov)", c(standard = length(MG_TEMPLATES), markov = length(MG_MKV_TEMPLATES)))

# 2. the Library models of the test examples = the expected models of testing_shiny
L <- function(k) MG_TEMPLATES[[k]]()
same_file("20 transit statement", mg_pml(L("PK - oral, transit statement (Ntr, Ktr estimated)")), "20_transit_absorption", "A_transit.mdl")
same_file("21 transit statement (multiple dose)", mg_pml(L("PK - oral, transit statement (Ntr, Ktr estimated)")), "21_transit_multiple_dose", "A_transit_md.mdl")
same_file("22 double Weibull", mg_pml(L("PK - oral, double Weibull absorption (same dose, 2 sites)")), "22_double_weibull", "A_double_weibull.mdl")
same_file("23 triple Weibull", mg_pml(L("PK - oral, triple Weibull absorption (same dose, 3 sites)")), "23_triple_weibull", "A_triple_weibull.mdl")
same_file("24 split over 2 absorption sites", mg_pml(L("PK - oral split over 2 absorption sites (fractions, lags)")), "24_split_absorption", "A_split_absorption.mdl")
same_file("26 parent + metabolite", mg_pml(L("Parent + metabolite (metabolite also dosed: identifiable)")), "26_parent_metabolite", "A_parent_metabolite.mdl")
same_file("27 parent + 2 metabolites in parallel", mg_pml(L("Parent + 2 metabolites in parallel (metabolites dosed: identifiable)")), "27_parent_2met_parallel", "A_parent_2met_parallel.mdl")
same_file("28 parent + 2 metabolites in series", mg_pml(L("Parent + 2 metabolites in series (metabolites dosed: identifiable)")), "28_parent_2met_series", "A_parent_2met_series.mdl")
same_file("32 zero-order absorption", mg_pml(L("PK - 1 compartment, zero-order absorption (estimated duration D1)")), "32_zero_order_absorption", "A_zero_order.mdl")
same_file("33 2 compartments IV infusion", mg_pml(L("PK - 2 compartments, IV infusion")), "33_iv_infusion", "A_iv_infusion.mdl")
same_file("35 Weibull release (dose clock)", mg_pml(L("PK - oral Weibull release (dose clock, multiple doses)")), "35_weibull_release_md", "A_weibull_release.mdl")
same_file("75 one oral dose split first + zero order", mg_pml(L("PK - 1 compartment, ONE oral dose split: fraction Fr first-order + rest zero-order (constant rate, duration D1)")),
          "75_split_first_zero_order", "A_split_fo_zo.mdl")
same_file("39 2 compartments IV bolus (true values)", mg_pml(setv(mg_tpl_pk(2, "iv"), c(V = 10, Cl = 2, V2 = 30, Cl2 = 4))), "39_auto_iv_bolus_doses", "A_selected.mdl")
same_file("40 2 compartments IV infusion (true values)", mg_pml(setv(mg_tpl_pk(2, "iv", inf = TRUE), c(V = 20, Cl = 3, V2 = 40, Cl2 = 5))), "40_auto_iv_infusion", "A_selected.mdl")
same_file("41 1 compartment oral + lag (true values)", mg_pml(setv(mg_tpl_pk(1, "oral", lag = TRUE), c(V = 30, Cl = 3, Ka = 0.8, Tlag = 0.5))), "41_auto_oral_actual_times", "A_selected.mdl")
same_file("42 2 compartments oral (true values)", mg_pml(setv(mg_tpl_pk(2, "oral"), c(V = 15, Cl = 2.5, V2 = 25, Cl2 = 3, Ka = 1))), "42_auto_oral_multiple_dose", "A_selected.mdl")
same_file("43 oral infusion (true values)", mg_pml(setv(mg_tpl_pk(1, "oral", inf = TRUE), c(V = 25, Cl = 2, Ka = 1.5))), "43_auto_oral_infusion", "A_selected.mdl")
same_file("44 IV + oral, lag, bioavailability (true values)", mg_pml(setv(mg_tpl_pk(2, "ivoral", lag = TRUE), c(V = 20, Cl = 3, V2 = 40, Cl2 = 5, Ka = 1.2, Tlag = 0.4, logitF = 0.405))),
          "44_auto_iv_oral_crossover", "A_selected.mdl")
same_file("72 2 compartments oral (TAFD data)", mg_pml(setv(mg_tpl_pk(2, "oral"), c(V = 20, Cl = 4, V2 = 50, Cl2 = 2, Ka = 1.2))), "72_tafd_negative_times", "A_selected.mdl")

# 3. MARKOV + EXPOSURE (mg_tpl_mkv_expo): every exposure source and every drug factor
src <- list(conc = list(src = "conc"), ce = list(src = "ce"), auc = list(src = "auc"), col = list(src = "col", col = "AUC"), none = list(src = "none"))
for (s in names(src)) { m <- do.call(mg_tpl_mkv_expo, c(list(n = 2, drop = TRUE, form = "emax", trans = "S0>S1", x0 = 2), src[[s]]))
  qc_expect_text(paste("Markov + exposure, source", s), mg_pml(m)) }
for (fm in setdiff(MG_MKV_DRUG, "none")) qc_expect_text(paste("Markov + exposure, 3 states, drug factor", fm),
  mg_pml(mg_tpl_mkv_expo(3, src = "conc", form = fm, trans = c("S0>S1", "S1>S2"), shared = FALSE, x0 = 5)))
me <- mg_tpl_mkv_expo(2, drop = TRUE, src = "conc", form = "emax", trans = "S0>S1", x0 = 2)
qc_truth("hand: kS0S1 = kS0S1_0 * (1 + Emax * C / (EC50 + C))", has(me, "kS0S1 = kS0S1_0 * (1 + Emax * C / (EC50 + C))"), 1, 0)
qc_truth("hand: EC50 starts at the typical exposure 2, dropout rates 0.02", c(val(me, "EC50"), val(me, "kS0Drop"), val(me, "kS1Drop")), c(2, 0.02, 0.02), 0)
mce <- mg_tpl_mkv_expo(3, src = "ce", form = "emax", trans = c("S0>S1", "S1>S2"), shared = FALSE, x0 = 5)
qc_truth("hand: effect compartment deriv(Ce = (ke0 * (C - Ce))), ke0 starts at 0.3", c(has(mce, "deriv(Ce = (ke0 * (C - Ce)))"), val(mce, "ke0")), c(1, 0.3), 0)
qc_truth("hand: not shared -> one EC50 per transition (EC50S0S1, EC50S1S2 = 5)", c(val(mce, "EC50S0S1"), val(mce, "EC50S1S2")), c(5, 5), 0)
mli <- mg_tpl_mkv_expo(2, src = "col", col = "AUC", form = "lin", x0 = 100)
qc_truth("hand: linear on a data column: kS0S1_0 * (1 + Slope * AUC), Slope = 0.5 / 100", c(has(mli, "kS0S1 = kS0S1_0 * (1 + Slope * AUC)"), has(mli, "covariate(AUC)"), val(mli, "Slope")), c(1, 1, 0.005), 0)
mau <- mg_tpl_mkv_expo(2, src = "auc", form = "emax", x0 = 50)
qc_truth("hand: cumulative AUC: deriv(AUCcum = (C))", has(mau, "deriv(AUCcum = (C))"), 1, 0)
qc_truth("hand: a bad exposure (x0 = 0) and an unknown transition are refused", as.numeric(c(inherits(try(mg_tpl_mkv_expo(x0 = 0), silent = TRUE), "try-error"),
          inherits(try(mg_tpl_mkv_expo(trans = "S0>S5"), silent = TRUE), "try-error"))), c(1, 1), 0)
qc_expect("Markov + exposure: box positions (PK above, states below)", mg_mkv_pos(me))
pp <- mg_mkv_pos(me)
qc_truth("hand: 2 states at x = 30 and 390 on one line, Drop below in the middle (x 210)", c(pp$x[pp$name %in% c("S0", "S1", "Drop")], diff(pp$y[pp$name %in% c("S0", "S1")])), c(30, 390, 210, 0), 0)
qc_end()