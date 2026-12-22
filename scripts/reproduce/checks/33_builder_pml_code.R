# CHECK 33 - Model builder: from the drawing to the PML code (QC step script 33_builder_pml_code.R)
# Data: simulated datasets data/sim_2cmt_tlag_wt_sex_rsnlme.csv (tutorial: WT, AGE, SEX, DOSE), sim_1cmt_oral_covscen_rsnlme.csv
#       (WT, AGE, SEX, CRCL), sim_2cmt_lin_mm_sex_wt_rsnlme.csv (IV + oral, linear + Michaelis-Menten), sim_cov_occ_parent_met_rsnlme.csv
#       (parent + metabolite, occasions); the expected models of testing_shiny (data/builder_expected_<case>__<model>.mdl).
# Proves: covariates (centre = median of the data, reference = most frequent category), covariate relations (power, categorical,
#         inter-occasion variability), initial conditions, parameter values and secondary parameters give exactly the PML of the
#         expected models of testing_shiny (cases 00, 15 - 19, 25, 29, 69, 70: independent truths); the model saved in a .mdl
#         (mg_write) and read back (mg_read), and the drawing rebuilt from the PML text (mg_from_pml), give the same PML;
#         mg_check finds the errors of a broken model; the medians and the values read from a PML are checked by hand.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("33_builder_pml_code", "covariates, relations, values -> the PML of the expected models; .mdl and text round trips")
# script 33 is one piece of model_graph.R: the whole file (scripts 30 - 43, functions only) is read
for (f in c("30_builder_model_description.R", "31_builder_categorical_irt_count.R", "32_builder_time_to_event_and_markov.R", "33_builder_pml_code.R",
            "34_builder_covariates_bootstrap_scenarios.R", "35_builder_automatic_pk.R", "36_builder_quick_nca_and_pd_models.R",
            "37_builder_automatic_categorical.R", "38_builder_automatic_count.R", "39_builder_automatic_markov.R", "40_builder_automatic_time_to_event.R",
            "41_builder_automatic_pkpd.R", "42_builder_diagram.R", "43_builder_library.R")) qc_step(f)
`%||%` <- function(a, b) if (is.null(a)) b else a
lines_of <- function(x) sub("\\s+$", "", unlist(strsplit(paste(x, collapse = "\n"), "\n", fixed = TRUE)))
exp_file <- function(case, file) qc_data_path(sprintf("builder_expected_%s__%s", case, file))
same_file <- function(item, txt, case, file) { qc_expect_text(item, txt)
  e <- lines_of(readLines(exp_file(case, file), warn = FALSE))
  qc_truth(paste(item, "= testing_shiny", file), as.numeric(identical(e, lines_of(txt))), 1, 0, note = sprintf("%s/%s, %d lines", case, file, length(e))) }
lv <- function(d, col) sort(unique(d[[col]][is.finite(d[[col]])]))
setv <- function(m, v) { for (p in names(v)) m <- mg_set_par(m, p, value = v[[p]]); m }
errs <- function(m, e) { for (n in names(e)) { i <- match(n, m$obs$name); if (!is.na(e[[n]][1])) m$obs$sd[i] <- e[[n]][1]; if (!is.na(e[[n]][2])) m$obs$psd[i] <- e[[n]][2] }; m }
LIB <- function(k) MG_TEMPLATES[[k]]()
pk1 <- function() mg_tpl_pk(1, "oral")

# 1. tutorial (case 00): covariates declared from the data, then WT (power) and SEX (categorical) on Cl
d00 <- qc_data("sim_2cmt_tlag_wt_sex_rsnlme.csv"); s00 <- d00[!duplicated(d00$ID), ]
cv00 <- function(m) { m <- mg_add_cov(m, "WT", "cont", center = format(stats::median(s00$WT))); m <- mg_add_cov(m, "AGE", "cont", center = format(stats::median(s00$AGE)))
  m <- mg_add_cov(m, "SEX", "cat", levels = "0,1", ref = names(which.max(table(s00$SEX))))
  mg_add_cov(m, "DOSE", "cat", levels = paste(lv(s00, "DOSE"), collapse = ","), ref = names(which.max(table(s00$DOSE)))) }
tl00 <- function() mg_tpl_pk(2, "oral", lag = TRUE)
same_file("00 1 compartment + covariates", mg_pml(cv00(pk1())), "00_tutorial_pk", "A_1cmt_oral.mdl")
same_file("00 2 compartments + lag + covariates", mg_pml(cv00(tl00())), "00_tutorial_pk", "B_2cmt_tlag.mdl")
m00c <- mg_add_covrel(mg_add_covrel(cv00(tl00()), "Cl", "WT"), "Cl", "SEX", form = "cat")
same_file("00 final: WT and SEX on Cl", mg_pml(m00c), "00_tutorial_pk", "C_final_WT_SEX_on_Cl.mdl")
qc_truth("hand: centre of WT = median of one row per subject", as.numeric(m00c$covs$center[m00c$covs$name == "WT"]), stats::median(tapply(d00$WT, d00$ID, `[`, 1)), 1e-12)
qc_expect("00 parameters of the final model", mg_params(m00c))
qc_expect("00 checks of the final model", lapply(mg_check(m00c), function(x) paste(c("", x), collapse = " | ")))

# 2. one compartment oral (case 15), covariate scenarios (16), initial condition (17), values of the NCA (18), SCM result (19)
same_file("15 library 1 compartment oral", mg_pml(pk1()), "15_bootstrap", "A_1cmt_oral.mdl")
d16 <- qc_data("sim_1cmt_oral_covscen_rsnlme.csv"); s16 <- d16[!duplicated(d16$ID), ]
cs <- function() { m <- pk1(); m <- mg_add_cov(m, "WT", "cont", center = format(stats::median(s16$WT))); m <- mg_add_cov(m, "AGE", "cont", center = format(stats::median(s16$AGE)))
  m <- mg_add_cov(m, "SEX", "cat", levels = "0,1", ref = names(which.max(table(s16$SEX)))); mg_add_cov(m, "CRCL", "cont", center = format(stats::median(s16$CRCL))) }
same_file("16 base model with 4 covariates", mg_pml(cs()), "16_cov_scenarios", "A_base.mdl")
same_file("16 scenario S2: WT on Cl and V, CRCL on Cl", mg_pml(mg_add_covrel(mg_add_covrel(mg_add_covrel(cs(), "Cl", "WT"), "V", "WT"), "Cl", "CRCL")), "16_cov_scenarios", "B_S2_WT_CRCL.mdl")
m17 <- mg_add_cov(mg_tpl_pk(1, "iv"), "CPRE", "cont"); m17$cmts$init[m17$cmts$name == m17$doses$cmt[1]] <- "CPRE * V"
same_file("17 initial condition A1 = CPRE * V", mg_pml(m17), "17_initial_condition", "A_init_CPRE.mdl")
nca18 <- c(Cl = 3.509, V = 97.89, Ka = 2.472)
same_file("18 1 compartment with the NCA values", mg_pml(setv(pk1(), nca18)), "18_nca_offer", "A_1cmt_oral_from_NCA.mdl")
same_file("18 2 compartments with the NCA values", mg_pml(setv(mg_tpl_pk(2, "oral"), c(nca18, V2 = nca18[["V"]], Cl2 = nca18[["Cl"]]))), "18_nca_offer", "B_2cmt_oral_from_NCA.mdl")
m19 <- cs(); for (r in list(c("Cl", "CRCL"), c("V", "WT"), c("Cl", "WT"))) m19 <- mg_add_covrel(m19, r[1], r[2])
same_file("19 SCM result: CRCL on Cl, WT on V and Cl", mg_pml(m19), "19_scm_sign", "B_scm_result.mdl")

# 3. linear + Michaelis-Menten elimination, IV + oral (case 25); parent-metabolite with occasions (case 29)
d25 <- qc_data("sim_2cmt_lin_mm_sex_wt_rsnlme.csv"); s25 <- d25[!duplicated(d25$ID), ]
covs_of <- function(m, s, cont = character(0), cat = character(0), occ = character(0), d = s) {
  for (c in cont) m <- mg_add_cov(m, c, "cont", center = format(stats::median(s[[c]])))
  for (c in cat)  m <- mg_add_cov(m, c, "cat", levels = paste(lv(s, c), collapse = ","), ref = names(which.max(table(s[[c]]))))
  for (c in occ)  m <- mg_add_cov(m, c, "occ", levels = paste(lv(d, c), collapse = ","))
  m }
c25 <- function() covs_of(mg_add_flow(LIB("PK - 2 compartments, IV bolus + oral (bioavailability F)"), "A1", "elim", "mm"), s25, cont = c("WT", "AGE"), cat = "SEX")
b25 <- c25(); for (p in c("Cl", "V")) { b25 <- mg_add_covrel(b25, p, "WT"); b25 <- mg_add_covrel(b25, p, "SEX", form = "cat") }
same_file("25 linear + Michaelis-Menten, IV + oral", mg_pml(c25()), "25_linear_mm_iv_oral", "A_lin_mm.mdl")
same_file("25 + WT and SEX on Cl and V", mg_pml(b25), "25_linear_mm_iv_oral", "B_lin_mm_WT_SEX.mdl")
d29 <- qc_data("sim_cov_occ_parent_met_rsnlme.csv"); s29 <- d29[!duplicated(d29$ID), ]
c29 <- function() covs_of(LIB("Parent + metabolite (metabolite also dosed: identifiable)"), s29, cont = "WT", cat = "SEX", occ = "OCC", d = d29)
b29 <- c29(); b29 <- mg_add_covrel(b29, "Clo", "WT"); b29 <- mg_add_covrel(b29, "V", "WT"); b29 <- mg_add_covrel(b29, "Clo", "SEX", form = "cat"); b29 <- mg_add_covrel(b29, "Clo", "OCC", form = "iov")
same_file("29 parent + metabolite + covariates", mg_pml(c29()), "29_occasions_iov", "A_parent_met_covs.mdl")
same_file("29 + inter-occasion variability on Clo", mg_pml(b29), "29_occasions_iov", "B_WT_SEX_IOV.mdl")

# 4. values and errors set (case 69), secondary parameters (case 70)
m69 <- errs(setv(mg_set_par(pk1(), "Cl", omega = 0.3), c(V = 30, Ka = 1, Cl = 3)), list(CObs = c(0.05, 0.15)))
same_file("69 values, omega and residual errors set", mg_pml(m69), "69_nonparametric_two_clearances", "A_1cmt_oral_nonparametric.mdl")
m70 <- pk1(); m70$obs$err[m70$obs$name == "CObs"] <- "prop"; m70$obs$psd[m70$obs$name == "CObs"] <- 0.1
m70 <- setv(m70, c(V = 40, Ka = 1.5, Cl = 4)); m70$secs <- mg_sec_suggest(m70, 100)
same_file("70 secondary parameters suggested (dose 100)", mg_pml(m70), "70_secondary_and_simulation", "A_1cmt_oral_secondary.mdl")
qc_expect("70 secondary parameters", m70$secs)
V70 <- mg_pml_values(readLines(exp_file("70_secondary_and_simulation", "A_1cmt_oral_secondary.mdl"), warn = FALSE))$fx
qc_truth("hand: values read from the PML: tvV 40, tvKa 1.5, tvCl 4", V70$value[match(c("tvV", "tvKa", "tvCl"), V70$name)], c(40, 1.5, 4), 0)

# 5. round trips: .mdl written and read back; the drawing made again from the PML text
f <- file.path(qc_tmp(), "final_model.mdl"); mg_write(m00c, f)
back <- mg_read(f)$model
qc_truth("write .mdl -> read -> same PML (tutorial final model)", as.numeric(identical(lines_of(mg_pml(back)), lines_of(mg_pml(m00c)))), 1, 0)
qc_truth("JSON -> model -> same PML (parent + metabolite + IOV, case 29)", as.numeric(identical(lines_of(mg_pml(mg_from_json(mg_to_json(b29))$model)), lines_of(mg_pml(b29)))), 1, 0)
for (k in list(c("15_bootstrap", "A_1cmt_oral.mdl"), c("18_nca_offer", "B_2cmt_oral_from_NCA.mdl"), c("17_initial_condition", "A_init_CPRE.mdl"))) {
  txt <- readLines(exp_file(k[1], k[2]), warn = FALSE); r <- tryCatch(mg_from_pml(txt), error = function(e) conditionMessage(e))
  if (is.character(r)) qc_truth(paste("drawing from the text of", k[1], k[2]), 0, 1, 0, note = r)
  else qc_truth(paste("drawing from the text of", k[1], k[2], "= same model"), as.numeric(isTRUE(mg_same_pml(txt, mg_pml(r))) && mg_same_values(txt, mg_pml(r))), 1, 0) }
t15 <- readLines(exp_file("15_bootstrap", "A_1cmt_oral.mdl"), warn = FALSE)
qc_truth("hand: a changed equation is NOT the same model", as.numeric(isTRUE(mg_same_pml(t15, sub("Cl * C", "Cl * C * 2", t15, fixed = TRUE)))), 0, 0)

# 6. errors found by mg_check: a flow from a compartment that does not exist, a model without a response
bad <- pk1(); bad$flows <- rbind(bad$flows, transform(bad$flows[1, ], from = "Ghost"))
nob <- pk1(); nob$obs <- nob$obs[0, ]
qc_expect("mg_check of 2 broken models", list(ghost = paste(mg_check(bad)$errors, collapse = " | "), no_response = paste(mg_check(nob)$errors, collapse = " | ")))
qc_truth("hand: both broken models have errors, the library model none", as.numeric(c(length(mg_check(bad)$errors) > 0, length(mg_check(nob)$errors) > 0, length(mg_check(pk1())$errors) == 0)), c(1, 1, 1), 0)
qc_end()