# CHECK 31 - Model builder: categorical, item response (IRT) and count responses (QC step script 31_builder_categorical_irt_count.R)
# Data: simulated datasets data/sim_1cmt_oral_cat3_emax_rsnlme.csv (3-level score), sim_1cmt_oral_pk_cat_count_tte_rsnlme.csv (joint
#       PK + score + count + event), sim_irt_3items_rsnlme.csv (3 questionnaire items), irt_demo_rsnlme.csv (2 items + PK),
#       sim_tte_severity_case14.csv (events with a severity grade, testing_shiny case 14);
#       the expected models of testing_shiny (data/builder_expected_<case>__<model>.mdl).
# Proves: the categorical (multi() and LL()), IRT, count (Poisson, negative binomial, zero-inflated, cumulative count) and graded-event
#         responses built the way the app builds them (levels read from the data, EC50 = median exposure) give exactly the PML of
#         the expected models of testing_shiny (an independent truth: cases 01, 02, 02b, 05, 13, 13b, 14, 45 - 50);
#         the cumulative logits, the level map (1, 2, 3 -> 0, 1, 2) and the count hazard are checked against hand-written answers.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("31_builder_categorical_irt_count", "categorical, IRT and count responses -> the PML of the expected models of testing_shiny")
# script 31 is one piece of model_graph.R: the whole file (scripts 30 - 43, functions only) is read
for (f in c("30_builder_model_description.R", "31_builder_categorical_irt_count.R", "32_builder_time_to_event_and_markov.R", "33_builder_pml_code.R",
            "34_builder_covariates_bootstrap_scenarios.R", "35_builder_automatic_pk.R", "36_builder_quick_nca_and_pd_models.R",
            "37_builder_automatic_categorical.R", "38_builder_automatic_count.R", "39_builder_automatic_markov.R", "40_builder_automatic_time_to_event.R",
            "41_builder_automatic_pkpd.R", "42_builder_diagram.R", "43_builder_library.R")) qc_step(f)
`%||%` <- function(a, b) if (is.null(a)) b else a
lines_of <- function(x) sub("\\s+$", "", unlist(strsplit(paste(x, collapse = "\n"), "\n", fixed = TRUE)))
same_file <- function(item, txt, case, file) { qc_expect_text(item, txt)
  e <- lines_of(readLines(qc_data_path(sprintf("builder_expected_%s__%s", case, file)), warn = FALSE))
  qc_truth(paste(item, "= testing_shiny", file), as.numeric(identical(e, lines_of(txt))), 1, 0, note = sprintf("%s/%s, %d lines", case, file, length(e))) }
lv <- function(d, col) sort(unique(d[[col]][is.finite(d[[col]])]))
med <- function(x) { x <- x[is.finite(x) & x > 0]; stats::median(x) }
setv <- function(m, v) { for (p in names(v)) m <- mg_set_par(m, p, value = v[[p]]); m }
pk1 <- function() mg_tpl_pk(1, "oral")
pk1o <- function() { m <- mg_tpl_pk(1, "oral"); m$obs$name <- "CObs"; m }
pkprop <- function() { m <- mg_tpl_pk(1, "oral"); m$obs <- m$obs[0, ]; mg_add_obs(m, "CObs", "C", "prop") }
errs <- function(m, e) { for (n in names(e)) { i <- match(n, m$obs$name); if (!is.na(e[[n]][1])) m$obs$sd[i] <- e[[n]][1]; if (!is.na(e[[n]][2])) m$obs$psd[i] <- e[[n]][2] }; m }
h0_of <- function(d, col) { fe <- lapply(split(seq_len(nrow(d)), d$ID), function(w) mg_tte_first(d$TIME[w], d[[col]][w]))
  fe <- do.call(rbind, fe[!vapply(fe, is.null, TRUE)]); list(h0 = sum(fe[, "ev"]) / sum(fe[, "t"]), tmax = max(fe[, "t"])) }

# 1. ordered categorical score, 3 levels (case 01): multi() and LL()
d <- qc_data("sim_1cmt_oral_cat3_emax_rsnlme.csv")
qc_truth("hand: levels of CAT in the data = 0, 1, 2", lv(d, "CAT"), c(0, 1, 2), 0)
cA <- mg_add_cat(pk1(), "CAT", "C", lv(d, "CAT"), "emax", NULL, "multi"); cB <- mg_add_cat(pk1(), "CAT", "C", lv(d, "CAT"), "emax", NULL, "LL")
same_file("01 categorical multi()", mg_pml(cA), "01_categorical_3levels", "A_multi.mdl")
same_file("01 categorical LL()", mg_pml(cB), "01_categorical_3levels", "B_LL.mdl")
qc_expect("01 parameters of the categorical model", mg_params(cA))
N <- mg_cat_names(cA, "CAT")
qc_truth("hand: 2 cumulative logits: a + effect + d, a + effect", as.numeric(length(lg <- mg_cat_default_logits(cA, "CAT", "C")) == 2 && grepl("^a ", lg[1]) && grepl("\\+ d$", lg[1]) && !grepl("\\+ d$", lg[2])), 1, 0)
qc_expect("01 cumulative logits", lg)

# 2. counts (cases 02, 02b): Poisson count(), Poisson LL(), negative binomial; cumulative count (no reset)
cnt_m <- function(form = "count", dist = "pois", reset = TRUE, col = "COUNT") mg_add_count(pk1(), col, "C", dist, form, "emax0", "exp", "", "", reset = reset)
same_file("02 count Poisson count()", mg_pml(cnt_m()), "02_count", "A_count_poisson.mdl")
same_file("02 count Poisson LL()", mg_pml(cnt_m("LL")), "02_count", "B_LL_poisson.mdl")
same_file("02 count negative binomial", mg_pml(cnt_m(dist = "nb")), "02_count", "C_count_negbin.mdl")
same_file("02b cumulative count (noreset)", mg_pml(cnt_m(reset = FALSE, col = "CUMCOUNT")), "02b_count_cumulative", "A_count_noreset.mdl")
qc_truth("hand: hazard = h0 * exp(-k * t) * C / (C + EC50)", as.numeric(gsub("\\s", "", mg_cnt_default_hazard(cnt_m(), "COUNT", "C")) %in%
          c("h0*exp(-k*t)*C/(C+EC50)", "h0*exp(-k*t)*(C/(C+EC50))", "h0*exp(-k*t)*C/(EC50+C)", "h0*exp(-k*t)*(C/(EC50+C))")), 1, 0,
         note = mg_cnt_default_hazard(cnt_m(), "COUNT", "C"))

# 3. joint PK + categorical + count + time to event (case 05): names get suffixes
d5 <- qc_data("sim_1cmt_oral_pk_cat_count_tte_rsnlme.csv"); H <- h0_of(d5, "EVENT")
mj <- mg_add_cat(pk1(), "CAT", "C", lv(d5, "CAT"), "emax")
mj <- mg_add_count(mj, "COUNT", "C", "pois", "count", "emax", "none")
mj <- mg_add_tte(mj, "EVENT", "C", "event", "emax", "none", "", "", h0 = H$h0, tmax = H$tmax)
same_file("05 joint PK + categorical + count + event", mg_pml(mj), "05_joint_pk_cat_count_tte", "A_joint.mdl")

# 4. IRT: 3 items, disease progression linear in time (case 13); 2 items + PK, drug slows the progression (case 13b)
d13 <- qc_data("sim_irt_3items_rsnlme.csv"); it <- c("ITEM1", "ITEM2", "ITEM3")
mi <- mg_add_irt(mg_empty(), it, lapply(it, function(o) lv(d13, o)), time = "linear", drug = "none")
same_file("13 IRT 3 items", mg_pml(mi), "13_irt_3items", "A_irt.mdl")
qc_expect("13 IRT check (errors, warnings)", list(E = paste(mg_irt_check(mi)$E, collapse = " | "), W = paste(mg_irt_check(mi)$W, collapse = " | ")))
db <- qc_data("irt_demo_rsnlme.csv")
md <- mg_add_irt(pk1(), c("item1", "item2"), list(lv(db, "item1"), lv(db, "item2")), time = "linear", drug = "slope", drv = "C", ec50 = med(db$CObs))
same_file("13b IRT 2 items + PK, drug slows the progression", mg_pml(md), "13b_irt_demo_pk_drug", "A_irt_pk_drug.mdl")

# 5. graded event: time to event x P(severity | event) (case 14)
d14 <- qc_data("sim_tte_severity_case14.csv"); H <- h0_of(d14, "EVENT")
m14 <- mg_add_cov(mg_empty(), "DRUG", "cont", center = 1)
m14 <- mg_add_tte(m14, "EVENT", "DRUG", "event", "expo", "weib", "", "", h0 = H$h0, tmax = H$tmax)
m14 <- mg_add_tte_severity(m14, "SEV", "EVENT", "DRUG", lv(d14[d14$EVENT %in% 1, ], "SEV"), eff = "linear", time_trend = TRUE, link = TRUE)
same_file("14 graded event (event + severity)", mg_pml(m14), "14_tte_severity", "A_graded_event.mdl")

# 6. the categorical models of the automatic route (cases 45 - 47), level map 1, 2, 3 -> 0, 1, 2
etaa <- function(m, om) mg_set_par(m, "a", eta = TRUE, omega = om)
m45 <- etaa(setv(mg_add_cat(setv(pk1o(), c(V = 10, Cl = 1, Ka = 1)), "SCORE", "C", 0:2, eff = "emax_inc"), c(a = -2.5, b = 4, ec50 = 3, d = 1.5)), 1)
same_file("45 categorical Emax (raises the score)", mg_pml(m45), "45_auto_cat_pk_emax", "A_expected.mdl")
m46 <- mg_empty(); m46$covs <- mg_df(name = "DOSE", type = "cont", center = "", levels = "", ref = "")
m46 <- etaa(setv(mg_add_cat(m46, "SCORE", "DOSE", 0:3, eff = "emax_dec"), c(a = 1, b = 3, ec50 = 40, d = 1.2, e = 1.5)), 0.8)
m46 <- mg_add_flow(mg_add_cmt(m46, "Tclock", "amount", init = "0"), "", "Tclock", "expr", expr = "1")
same_file("46 categorical driven by DOSE (inhibition)", mg_pml(m46), "46_auto_cat_dose_inhibition", "A_expected.mdl")
m47 <- etaa(setv(mg_add_cat(setv(errs(pkprop(), list(CObs = c(NA, 0.15))), c(V = 10, Cl = 1, Ka = 1)), "SCORE", "C", 1:3, eff = "hill_inc"), c(a = -3, b = 5, ec50 = 4, gam = 3, d = 2)), 0.5)
same_file("47 categorical sigmoid Emax, levels 1 2 3", mg_pml(m47), "47_auto_cat_pk_hill", "A_expected.mdl")
cm <- mg_cat_map(m47, "SCORE")
qc_truth("hand: level map 1, 2, 3 -> 0, 1, 2", c(cm$original, cm$code), c(1, 2, 3, 0, 1, 2), 0)
qc_truth("hand: recode 3, 1, NA, 2 -> 2, 0, NA, 1", mg_cat_recode(c(3, 1, NA, 2), cm)[-3], c(2, 0, 1), 0)

# 7. the count models of the automatic route (cases 48 - 50): Poisson, negative binomial, zero-inflated Poisson
m48 <- setv(mg_add_count(setv(pk1o(), c(V = 50, Cl = 5, Ka = 1)), "COUNT", "C", dist = "pois", drug = "emax0", time = "exp"), c(h0 = 0.4, k = 0.003, EC50 = 2))
same_file("48 count Poisson, time factor", mg_pml(m48), "48_auto_count_pk_poisson", "A_expected.mdl")
m49 <- mg_empty(); m49$covs <- mg_df(name = "DOSE", type = "cont", center = "", levels = "", ref = "")
m49 <- setv(mg_add_count(m49, "COUNT", "DOSE", dist = "nb", drug = "imax"), c(h0 = 0.5, Imax = 0.8, IC50 = 50, beta = -0.693))
m49 <- mg_add_flow(mg_add_cmt(m49, "Tclock", "amount", init = "0"), "", "Tclock", "expr", expr = "1")
same_file("49 count negative binomial, DOSE", mg_pml(m49), "49_auto_count_dose_nb", "A_expected.mdl")
m50 <- setv(mg_add_count(setv(pkprop(), c(V = 10, Cl = 1, Ka = 1)), "COUNT", "C", dist = "zip", drug = "emax"), c(h0 = 0.5, Emax = 2, EC50 = 3, logitZ = -1.099))
same_file("50 count zero-inflated Poisson", mg_pml(m50), "50_auto_count_pk_zip", "A_expected.mdl")
qc_expect("50 parameters of the zero-inflated model", mg_params(m50))
qc_end()