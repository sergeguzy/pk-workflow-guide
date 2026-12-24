# CHECK 35 - Model builder: automatic PK route, its deterministic parts (QC step script 35_builder_automatic_pk.R)
# Data: simulated datasets data/sim_2cmt_tlag_wt_sex_rsnlme.csv (WT, SEX, AGE, DOSE, ARM), sim_ctmc_q3w_rsnlme.csv (DOSE levels)
#       with data/builder_fit_case36_Eta.csv = the ETAs of the stored NLME fit of testing_shiny case 36
#       (36_ctmc_pk_severity_q3w/fit_results_and_scripts/fit/fitmodel_A_ctmc_q3w_fit_02/Eta.csv), sim_auto_iv_bolus_doses_rsnlme.csv.
# Proves: the parts of the automatic PK route that need no fit: the ladder of structural models for each route, the subject
#         covariates proposed from the data (type, centre = median, reference = most frequent level), the ETA-covariate
#         screening (its p-values recomputed independently with lm / anova / t-test), the dose-level stratum, the carry-over
#         of estimates to a bigger model (V2 = V, Cl2 = Cl), the absorption variants (transit, Weibull) and their starting
#         values, and the PML Gamma function (compared with R's gamma(), error < 1e-8).
#         Not covered: mg_auto_run / mg_auto_report themselves (they run NLME fits).
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("35_builder_automatic_pk", "automatic PK route: ladder, covariates, ETA screening, carry-over, absorption variants (no fit)")
# script 35 is one piece of model_graph.R: the whole file (scripts 30 - 43, functions only) is read
for (f in c("00_shared_questions_and_files.R", "03_exploratory_data_analysis.R", "06_structural_model.R", "05_initial_estimates.R")) qc_step(f)      # curve stripping
for (f in c("30_builder_model_description.R", "31_builder_categorical_irt_count.R", "32_builder_time_to_event_and_markov.R", "33_builder_pml_code.R",
            "34_builder_covariates_bootstrap_scenarios.R", "35_builder_automatic_pk.R", "36_builder_quick_nca_and_pd_models.R",
            "37_builder_automatic_categorical.R", "38_builder_automatic_count.R", "39_builder_automatic_markov.R", "40_builder_automatic_time_to_event.R",
            "41_builder_automatic_pkpd.R", "42_builder_diagram.R", "43_builder_library.R")) qc_step(f)
`%||%` <- function(a, b) if (is.null(a)) b else a
val <- function(m, p) { pv <- mg_params(m); pv$value[pv$name == p] }

# 1. the ladder of structural models
for (r in list(c("iv", "FALSE"), c("oral", "FALSE"), c("oral", "TRUE"), c("ivoral", "FALSE"))) qc_expect(sprintf("ladder route %s, infusion %s", r[1], r[2]), mg_auto_ladder(r[1], r[2] == "TRUE"))
qc_truth("hand: rows of the ladder: IV 3, oral 19 (6 + 13 absorption), oral infusion 6, IV + oral 6",
         c(nrow(mg_auto_ladder("iv")), nrow(mg_auto_ladder("oral")), nrow(mg_auto_ladder("oral", TRUE)), nrow(mg_auto_ladder("ivoral"))), c(3, 19, 6, 6), 0)

# 2. subject covariates proposed from the data
d00 <- qc_data("sim_2cmt_tlag_wt_sex_rsnlme.csv"); cv <- mg_auto_covs(d00, "ID"); qc_expect("covariates proposed (tutorial data)", cv)
s00 <- d00[!duplicated(d00$ID), ]
qc_truth("hand: WT continuous, centre = median of the subjects (4 digits)", c(as.numeric(cv$type[cv$name == "WT"] == "cont"), as.numeric(cv$center[cv$name == "WT"])), c(1, signif(median(s00$WT), 4)), 1e-12)
qc_truth("hand: SEX categorical, reference = most frequent; DOSE flagged as design", as.numeric(c(cv$type[cv$name == "SEX"] == "cat", cv$ref[cv$name == "SEX"] == names(which.max(table(s00$SEX))),
          cv$design[cv$name == "DOSE"], !"ARM" %in% cv$name, !"TIME" %in% cv$name)), c(1, 1, 1, 1, 1), 0, note = "ARM is text: not a numeric covariate")

# 3. ETA versus covariate screening on the ETAs of a real NLME fit (case 36), recomputed by hand
d36 <- qc_data("sim_ctmc_q3w_rsnlme.csv"); fd <- qc_tmp("fit36"); invisible(file.copy(qc_data_path("builder_fit_case36_Eta.csv"), file.path(fd, "Eta.csv"), overwrite = TRUE))
S1 <- mg_auto_screen(fd, d36, "ID", mg_df(name = "DOSE", type = "cat")); S2 <- mg_auto_screen(fd, d36, "ID", mg_df(name = "DOSE", type = "cont"))
qc_expect("ETA screening, DOSE categorical (one-way ANOVA)", S1); qc_expect("ETA screening, DOSE continuous (regression)", S2)
et <- utils::read.csv(file.path(fd, "Eta.csv")); dose <- tapply(d36$DOSE, d36$ID, `[`, 1)[as.character(et$ID)]
pa <- vapply(S1$ETA, function(e) stats::anova(stats::lm(et[[e]] ~ factor(dose)))[["Pr(>F)"]][1], 0)
pl <- vapply(S2$ETA, function(e) summary(stats::lm(et[[e]] ~ dose))$coefficients[2, 4], 0)
qc_truth("hand: ANOVA p-values of the 5 ETAs vs DOSE (4 digits)", S1$p, signif(pa, 4), 1e-12, note = sprintf("%d DOSE levels", length(unique(dose))))
qc_truth("hand: regression p-values of the 5 ETAs vs DOSE (4 digits)", S2$p, signif(pl, 4), 1e-12)
two <- dose == min(dose) | dose == max(dose); fd2 <- qc_tmp("fit36_2groups"); utils::write.csv(et[two, ], file.path(fd2, "Eta.csv"), row.names = FALSE)
S3 <- mg_auto_screen(fd2, d36, "ID", mg_df(name = "DOSE", type = "cat"))
pt <- vapply(S3$ETA, function(e) stats::t.test(et[[e]][two] ~ dose[two], var.equal = TRUE)$p.value, 0)
qc_truth("hand: 2 dose groups: ANOVA p = t-test p (equal variances)", S3$p, signif(pt, 4), 1e-12)

# 4. the dose level as a stratum
qc_truth("hand: the stratum that follows the dose = DOSE (case 36 data)", as.numeric(mg_auto_dose_strat(d36, "ID", "AMT", c("DOSE")) == "DOSE"), 1, 0)
d39 <- qc_data("sim_auto_iv_bolus_doses_rsnlme.csv"); d39$ARMX <- match(d39$DOSE, sort(unique(d39$DOSE)))
qc_truth("hand: DOSE (= the doses) preferred to a code of the same groups", as.numeric(mg_auto_dose_strat(d39, "ID", "A1", c("ARMX", "DOSE")) == "DOSE"), 1, 0)

# 5. estimates carried to a bigger model; initial values written like estimates
m2 <- mg_carry(mg_tpl_pk(2, "oral"), list(th = c(tvV = 20, tvCl = 3, tvKa = 1.2, CEps = 0.05), om = c(nV = 0.2)))
qc_truth("hand: 1 -> 2 compartments: V2 = V = 20, Cl2 = Cl = 3, Ka 1.2, omega(V) 0.2", c(val(m2, "V2"), val(m2, "Cl2"), val(m2, "Ka"), mg_params(m2)$omega[mg_params(m2)$name == "V"]), c(20, 3, 1.2, 0.2), 0)
m3 <- mg_carry(mg_tpl_pk(3, "iv"), list(th = c(tvV = 10, tvCl = 2, tvV2 = 30, tvCl2 = 4)))
qc_truth("hand: 2 -> 3 compartments, no stripping: V3 = V = 10, Cl3 = Cl = 2; V2, Cl2 stay 30, 4", c(val(m3, "V3"), val(m3, "Cl3"), val(m3, "V2"), val(m3, "Cl2")), c(10, 2, 30, 4), 0)
qc_expect("initial values as estimates (mg_est_of)", mg_est_of(mg_tpl_pk(1, "oral")))

# 6. absorption variants and their starting values
for (ab in c("tr1", "tr2", "tr3", "transit", "weib1", "weib2", "weib3", "gam1", "gam2", "gam3", "ig1", "ig2", "ig3"))
  qc_expect_text(paste("absorption variant", ab), mg_pml(mg_abs_variant(mg_tpl_pk(1, "oral"), ab)))
a1 <- mg_abs_init(mg_abs_variant(mg_tpl_pk(1, "oral"), "tr1"), "tr1", list(th = c(tvKa = 1.5, tvTlag = 0.5)))
b2 <- mg_abs_init(mg_abs_variant(mg_tpl_pk(1, "oral"), "tr2"), "tr2", list(th = c(tvKa = 1.7)))
b3 <- mg_abs_init(mg_abs_variant(mg_tpl_pk(1, "oral"), "tr3"), "tr3", list(th = c(tvKa = 1.7)))
qc_truth("hand: Ktr = N x Ka: 1 x 1.5 = 1.5; 2 x 1.7 = 3.4; 3 x 1.7 = 5.1 (Ka of the model before)", c(val(a1, "Ktr"), val(b2, "Ktr"), val(b3, "Ktr")), c(1.5, 3.4, 5.1), 1e-12)
TS <- function(...) { m <- mg_abs_init(mg_abs_variant(mg_tpl_pk(1, "oral"), "transit"), "transit", list(th = c(tvKa = 1.5)), ...); c(val(m, "Ktr"), val(m, "Ntr")) }
qc_truth("hand: transit statement: the last fitted Ktr 4.4 of the chain of 2 (Ntr = 1); without a chain Ktr = (1 + 1) x 1.5 = 3", c(TS(ntr = 2, last_ktr = 4.4), TS()), c(4.4, 1, 3, 1), 1e-12)
ST <- c(V2 = 40, Cl2 = 5, V2.3 = 12, Cl2.3 = 6, V3 = 80, Cl3 = 2); g2 <- mg_carry(mg_tpl_pk(2, "iv"), list(th = c(tvV = 20, tvCl = 3), strip = ST)); g3 <- mg_carry(mg_tpl_pk(3, "iv"), list(th = c(tvV = 20, tvCl = 3, tvV2 = 33, tvCl2 = 4), strip = ST))
qc_truth("hand: with curve stripping: new V2, Cl2 = 40, 5; new V3, Cl3 = 80, 2 while the fitted V2, Cl2 stay 33, 4", c(val(g2, "V2"), val(g2, "Cl2"), val(g3, "V3"), val(g3, "Cl3"), val(g3, "V2"), val(g3, "Cl2")), c(40, 5, 80, 2, 33, 4), 0)
g4 <- mg_carry(mg_tpl_pk(2, "iv"), list(th = c(tvV = 20, tvCl = 3), strip = ST * NA))
qc_truth("hand: stripping not possible: the backup rule V2 = V, Cl2 = Cl", c(val(g4, "V2"), val(g4, "Cl2")), c(20, 3), 0)
w3 <- mg_abs_init(mg_abs_variant(mg_tpl_pk(1, "oral"), "weib3"), "weib3", list(th = c(tvKa = 1.5)))
qc_truth("hand: triple Weibull starts: Ktr 1.5, 0.3, 0.06; Ntr 0; fractions 1/3, 1/3, 1/3", c(val(w3, "Ktr1"), val(w3, "Ktr2"), val(w3, "Ktr3"), val(w3, "Ntr1"),
          val(w3, "logitF1"), val(w3, "dlogitF2")), c(1.5, 0.3, 0.06, 0, signif(qlogis(1 / 3), 4), signif(qlogis(2 / 3) - qlogis(1 / 3), 4)), 1e-12)
qc_truth("hand: an unknown absorption model is refused", as.numeric(inherits(try(mg_abs_variant(mg_tpl_pk(1, "oral"), "zzz"), silent = TRUE), "try-error")), 1, 0)
# distributed delay (delayInfCpt): starting values, the shape argument and the pieces of the central compartment
d3 <- mg_abs_init(mg_abs_variant(mg_tpl_pk(1, "oral"), "gam3"), "gam3", list(th = c(tvKa = 0.5)))
qc_truth("hand: triple gamma delay starts: MDT 2, 6, 18 h (1 / Ka, then x 3); Ntr 1; fractions 1/3, 1/3, 1/3",
         c(val(d3, "MDT1"), val(d3, "MDT2"), val(d3, "MDT3"), val(d3, "Ntr1"), val(d3, "logitF1"), val(d3, "dlogitF2")),
         c(2, 6, 18, 1, signif(qlogis(1 / 3), 4), signif(qlogis(2 / 3) - qlogis(1 / 3), 4)), 1e-12)
g1 <- mg_abs_variant(mg_tpl_pk(1, "oral"), "gam1"); i1 <- mg_abs_variant(mg_tpl_pk(1, "oral"), "ig1")
qc_truth("hand: gamma passes Ntr (shape - 1), inverse Gaussian passes Dn = Ntr + 1 (the shape itself)",
         as.numeric(c(identical(mg_dly(g1)$shape, "Ntr1"), identical(mg_dly(i1)$shape, "Dn1"),
                      identical(i1$defs$expr[i1$defs$name == "Dn1"], "Ntr1 + 1"))), c(1, 1, 1), 0)
d2 <- mg_abs_variant(mg_tpl_pk(2, "oral"), "ig2")
qc_truth("hand: 2 pathways: the central compartment in 2 pieces, no depot, C = the sum / V",
         as.numeric(c(all(c("A1", "AcD2") %in% d2$cmts$name), !"Aa" %in% d2$cmts$name,
                      identical(d2$defs$expr[d2$defs$name == "C"], "(A1 + AcD2) / V"), nrow(mg_dly(d2)) == 2L)), c(1, 1, 1, 1), 0)
# the Gamma function written in PML (Weibull scale) against R's gamma()
b <- c(0.5, 0.8, 1, 1.5, 2.2, 3.4, 6)
g <- vapply(b, function(x) eval(parse(text = mg_pml_gamma("bb")), list(bb = x)), 0)
qc_truth("hand: PML Gamma(1 + 1/b) = gamma(1 + 1/b) for b 0.5 ... 6 (error < 1e-8)", g, gamma(1 + 1 / b), 1e-8)
qc_end()