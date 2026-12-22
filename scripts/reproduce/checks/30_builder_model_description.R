# CHECK 30 - Model builder: how a drawn model is stored (QC step script 30_builder_model_description.R)
# Data: no dataset; the expected models of testing_shiny (copied in data/builder_expected_<case>__<model>.mdl / .mmdl):
#       06 power error + BQL, 08 action code (dobefore / doafter), 09 output tables, 10 closed form, 71 procedure block.
# Proves: the model options (power exponent, BQL flag / LLOQ, closed form), the action code, the procedure blocks and the
#         output tables stored by script 30 give the PML the app writes; each PML is recorded AND compared with the
#         expected model file of testing_shiny (an independent truth: written when the feature was validated);
#         small helpers (statement cleaning, names assigned, the cfMicro line) are checked against hand-written answers.
# Script 30 is the first piece of model_graph.R: the PML needs the later pieces 31 - 43 too (they only define functions).
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("30_builder_model_description", "model options, action code, procedures and output tables -> the PML of the expected models")
for (f in c("30_builder_model_description.R", "31_builder_categorical_irt_count.R", "32_builder_time_to_event_and_markov.R", "33_builder_pml_code.R",
            "34_builder_covariates_bootstrap_scenarios.R", "35_builder_automatic_pk.R", "36_builder_quick_nca_and_pd_models.R",
            "37_builder_automatic_categorical.R", "38_builder_automatic_count.R", "39_builder_automatic_markov.R", "40_builder_automatic_time_to_event.R",
            "41_builder_automatic_pkpd.R", "42_builder_diagram.R", "43_builder_library.R")) qc_step(f)
`%||%` <- function(a, b) if (is.null(a)) b else a
lines_of <- function(x) sub("\\s+$", "", unlist(strsplit(paste(x, collapse = "\n"), "\n", fixed = TRUE)))
# the PML recorded, and compared with the expected file of testing_shiny (1 = identical, line by line)
same_file <- function(item, txt, case, file) { qc_expect_text(item, txt)
  e <- lines_of(readLines(qc_data_path(sprintf("builder_expected_%s__%s", case, file)), warn = FALSE))
  qc_truth(paste(item, "= testing_shiny", file), as.numeric(identical(e, lines_of(txt))), 1, 0, note = sprintf("%s/%s, %d lines", case, file, length(e))) }
pk1 <- function() mg_tpl_pk(1, "oral")

# 1. power error and BQL options (case 06): the exponent fixed or estimated, a flag column or one fixed LLOQ
pw <- function(pow, est, bql) { m <- pk1(); m$obs$err[m$obs$name == "CObs"] <- "pow"; mg_set_oopt(m, "CObs", pow = pow, powest = est, bql = bql) }
mA <- pw(0.7, FALSE, "flag"); mB <- pw(0.7, TRUE, "flag"); mC <- pw(0.7, TRUE, "0.05")
same_file("06 power 0.7 fixed, BQL flag", mg_pml(mA), "06_power_error_bql", "A_pow_fixed_flag.mdl")
same_file("06 power estimated, BQL flag", mg_pml(mB), "06_power_error_bql", "B_pow_est_flag.mdl")
same_file("06 power estimated, LLOQ 0.05", mg_pml(mC), "06_power_error_bql", "C_pow_est_lloq.mdl")
qc_expect("06 options stored (pow, powest, bql)", rbind(A = unlist(mg_oopt_of(mA, "CObs")), B = unlist(mg_oopt_of(mB, "CObs")), C = unlist(mg_oopt_of(mC, "CObs"))))
qc_truth("hand: BQL flag response = CObs (A), none with an LLOQ (C)", as.numeric(c(identical(mg_bql_flag_obs(mA), "CObs"), length(mg_bql_flag_obs(mC)) == 0, mg_has_bql(mC))), c(1, 1, 1), 0)
qc_truth("hand: name of the power exponent", as.numeric(mg_pow_name("CObs") == "CPower"), 1, 0)

# 2. action code before each dose / after each observation (case 08: urine collection with a dose counter)
urine <- function() { m <- mg_empty(); m <- mg_add_cmt(m, "Aa", "amount"); m <- mg_add_cmt(m, "A1", "volume"); m <- mg_add_cmt(m, "Ae", "amount")
  m <- mg_add_flow(m, "Aa", "A1", "k"); m <- mg_add_flow(m, "A1", "Ae", "cl", par = "Clr")
  m <- mg_add_flow(m, "A1", "elim", "expr", expr = "Clnr * (1 + Ind * (nDose > 1)) * C")
  m <- mg_add_dose(m, "Aa"); m <- mg_add_obs(m, "CObs", "C", "prop"); m <- mg_add_obs(m, "AeObs", "Ae", "prop")
  m <- mg_set_act(m, "dose", "Aa", before = "nDose = nDose + 1"); mg_set_act(m, "obs", "AeObs", after = "Ae = 0") }
mu <- urine()
same_file("08 action code (dose counter, urine reset)", mg_pml(mu), "08_dobefore_doafter", "A_urine_counter.mdl")
qc_expect("08 action code table", mg_act(mu))
qc_truth("hand: action variables = nDose (Ae is a compartment)", as.numeric(identical(mg_avar_names(mu), "nDose")), 1, 0)
qc_truth("hand: statements cleaned to 'a = 1; b = 2'", as.numeric(mg_act_norm("{ a = 1\n b = 2; }") == "a = 1; b = 2"), 1, 0)
qc_truth("hand: left / right sides of 'x = y + 1; z = 2'", as.numeric(identical(mg_act_lhs("x = y + 1; z = 2"), c("x", "z")) && identical(trimws(mg_act_rhs("x = y + 1; z = 2")), c("y + 1", "2"))), 1, 0)

# 3. output tables (case 09): the ##TABLES block of the expected .mmdl
mt <- mg_add_cov(urine(), "WT", "cont")
mt$tabs <- rbind(mg_empty()$tabs,
  mg_df(file = "T_times.csv", times = "0, 12, 24, 36, 48, 60, 72", covr = "", dose = "", obs = "", vars = "C, Ae, nDose, Clnr", spec = "", keep = ""),
  mg_df(file = "T_obs.csv", times = "", covr = "", dose = "", obs = "CObs, AeObs", vars = "C, Ae", spec = "TAD, IRES, IWRES", keep = ""),
  mg_df(file = "T_dose.csv", times = "", covr = "", dose = "Aa", obs = "", vars = "nDose, A1", spec = "TAD", keep = ""),
  mg_df(file = "T_covr.csv", times = "", covr = "WT", dose = "", obs = "", vars = "V, Clr", spec = "", keep = ""),
  mg_df(file = "T_keep.csv", times = "", covr = "", dose = "", obs = "", vars = "C, Ae", spec = "", keep = "yes"))
same_file("09 PML with a declared covariate", mg_pml(mt), "09_output_tables", "A_tables.mdl")
tl <- mg_table_lines(mt); qc_expect_text("09 ##TABLES lines", tl)
mm <- lines_of(readLines(qc_data_path("builder_expected_09_output_tables__A_tables.mmdl"), warn = FALSE))
i <- grep("^##TABLES", mm); j <- grep("^##ESTARGS", mm); tab_exp <- mm[(i + 1):(j - 1)]; tab_exp <- tab_exp[nzchar(tab_exp)]
qc_truth("09 ##TABLES = testing_shiny A_tables.mmdl", as.numeric(identical(tab_exp, lines_of(tl))), 1, 0, note = sprintf("%d table lines", length(tab_exp)))
qc_truth("hand: list '0, 12;24  36' -> 4 items", as.numeric(identical(mg_csv("0, 12;24  36"), c("0", "12", "24", "36"))), 1, 0)

# 4. closed form (case 10): option "closed" -> cfMicro; a Michaelis-Menten model is refused with the reason
m10a <- mg_set_opt(pk1(), "closed", "yes"); m10b <- mg_set_opt(mg_tpl_pk(2, "oral"), "closed", "yes")
same_file("10 closed form 1 compartment", mg_pml(m10a), "10_closed_form", "A_1cmt_cfMicro.mdl")
same_file("10 closed form 2 compartments", mg_pml(m10b), "10_closed_form", "B_2cmt_cfMicro.mdl")
cf <- mg_cf(m10b); cfmm <- mg_cf(mg_tpl_pk(1, "oral", "mm"))
qc_expect("10 closed form analysis", list(ok2 = cf$ok, central = cf$central, periph = paste(cf$periph, collapse = ","), depot = cf$depot, line = trimws(cf$line),
                                         ok_mm = cfmm$ok, why_mm = cfmm$why))
qc_truth("hand: option closed stored = yes, refused for Michaelis-Menten", as.numeric(c(mg_opt(m10a, "closed") == "yes", !cfmm$ok, mg_opt(mg_set_opt(m10a, "closed", ""), "closed") == "")), c(1, 1, 1), 0)

# 5. procedure block (case 71: gallbladder emptied at each meal)
ehc <- function() { m <- mg_empty(); m <- mg_add_cmt(m, "Aa", "amount"); m <- mg_add_cmt(m, "A1", "volume"); m <- mg_add_cmt(m, "Gb", "amount")
  m <- mg_add_flow(m, "Aa", "A1", "k"); m <- mg_add_flow(m, "A1", "elim", "cl"); m <- mg_add_flow(m, "A1", "Gb", "k", par = "Kb")
  m <- mg_add_dose(m, "Aa"); m <- mg_add_obs(m, "CObs", "C", "prop")
  m <- mg_set_proc(m, "meals", "sleep(4)\nwhile (t < 10000) {\n  Aa = Aa + Gb\n  Gb = 0\n  nMeal = nMeal + 1\n  sleep(12)\n}")
  for (p in names(v <- c(Ka = 1.5, V = 30, Cl = 3, Kb = 0.3))) m <- mg_set_par(m, p, value = v[[p]]); mg_set_par(m, "Kb", eta = TRUE) }
me <- ehc()
same_file("71 procedure block (meals)", mg_pml(me), "71_procedure_meals", "A_meals.mdl")
qc_truth("hand: names set by the procedure = Aa, Gb, nMeal; variable = nMeal", as.numeric(identical(mg_proc_lhs(mg_proc(me)$code), c("Aa", "Gb", "nMeal")) && identical(mg_proc_vars(me), "nMeal")), 1, 0)
qc_truth("hand: x == 1 / y <= 2 are not assignments", length(mg_proc_lhs("if (x == 1) { y <= 2 }")), 0, 0)
qc_end()