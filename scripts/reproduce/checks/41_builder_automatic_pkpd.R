# CHECK 41 - Model builder: automatic route, PK/PD + the sequential PK/PD helpers (QC step script 41_builder_automatic_pkpd.R)
# Data: data/sim_pkpd_effect_cmt_emax_rsnlme.csv (simulated IV bolus PK + Emax effect through an effect compartment,
#       testing_shiny example 58) and data/builder_expected_58_auto_pkpd_effect_cmt__A_expected.mdl (its expected model);
#       for the sequential helpers a small PK fit folder (posthoc.csv + test.mdl) is written here by hand in a temporary folder.
# Proves: the automatic PK/PD route, run on example 58 as its steps.txt says (PD column EObs, driven by C, direct effect,
#         enhance, through an effect compartment, Emax without Hill, strata DOSE), gives the documented values (independent
#         truths written when the example was made): quick NCA Cl 1.95, V 21.1 -> average PK V 19.5, Cl 2.16; PD starting
#         values E0 16.4, EC50 0.70, Emax 24.1, ke0 0.17; PD search r2 0.71 -> 0.99, GOOD REGION, E0 11.7, Emax 44.4,
#         EC50 1.88, ke0 0.48. ke0 start = ln 2 / delay is recomputed by hand. The model handed to NLME has the equations of
#         the expected file. NO NLME fit is run (stub: the route stops at the fit, after its second try).
#         mg_seq_prepare / mg_seq_data: per-subject PK parameters of a PK fit put into the dataset (hand-made fit folder).
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("41_builder_automatic_pkpd", "automatic PK/PD route up to the NLME fit = documented values; sequential PK/PD helpers")
pkwf_root <- function() qc_tmp("pkwf_home")          # never the user's own PK_workflow folder
for (f in c("00_shared_questions_and_files.R", "02_column_mapping.R", "03_exploratory_data_analysis.R", "06_structural_model.R", "07_parameter_settings.R",
            "05_initial_estimates.R", "30_builder_model_description.R", "31_builder_categorical_irt_count.R", "32_builder_time_to_event_and_markov.R",
            "33_builder_pml_code.R", "34_builder_covariates_bootstrap_scenarios.R", "35_builder_automatic_pk.R", "36_builder_quick_nca_and_pd_models.R",
            "37_builder_automatic_categorical.R", "38_builder_automatic_count.R", "39_builder_automatic_markov.R", "40_builder_automatic_time_to_event.R",
            "41_builder_automatic_pkpd.R", "42_builder_diagram.R", "43_builder_library.R")) qc_step(f)
CAP <- new.env()                                      # the NLME fit is NOT run: the stub keeps the model and stops the route
fm2_fit <- function(proj, stem, l, mstr, desc, data_file, ea, host, ...) { CAP[[stem]] <- list(pml = l, map = mstr, data = data_file, ea = ea); stop("QC check: no NLME fit") }
run_route <- function(A, data) { rd <- qc_tmp(A$what); df <- file.path(rd, "data.csv"); invisible(file.copy(qc_data_path(data), df, overwrite = TRUE))
  A <- c(A, list(rd = rd, data_file = df, idcol = "ID", tcol = "TIME", estargs = "sort=FALSE method=FOCE-ELS", host = list(cores = 1, mode = "None"),
                 ask_final = FALSE, ask_help = FALSE, seq = FALSE, a_str = 0.05))
  sf <- file.path(rd, "auto_spec.rds"); saveRDS(A, sf); log <- utils::capture.output(mg_auto_run(sf)); list(rd = rd, log = log) }
eqs <- function(l) { l <- trimws(sub("#.*$", "", unlist(strsplit(paste(l, collapse = "\n"), "\n")))); l <- l[nzchar(l) & !grepl("^(fixef|ranef|error)\\(", l)]; sub("^[A-Za-z_][A-Za-z0-9_]*\\(\\)\\s*\\{", "test(){", l) }

R <- run_route(list(what = "pkpd", m = mg_tpl_pk(1, "iv"), map = list(id = "ID", time = "TIME", A1 = "A1", CObs = "CObs"),
                    pkpd = list(col = "EObs", kind = "direct", dir = "enhance", where = "prod", ecomp = TRUE, shape = "emax", drv = "C", strata = "DOSE")),
               "sim_pkpd_effect_cmt_emax_rsnlme.csv")
P <- utils::read.csv(file.path(R$rd, "PD_FIT", "pd_fit_estimates.csv"))
qc_expect("average PK and PD search: start, searched, estimate", P[, c("Parameter", "Start", "Searched", "Estimate")])
g <- function(col, p) P[[col]][match(p, P$Parameter)]
qc_truth("quick NCA = documented (Cl 1.95, V 21.1)", g("Start", c("tvCl", "tvV")), c(1.95, 21.1), 0.003)
qc_truth("average PK = documented (V 19.5, Cl 2.16)", g("Estimate", c("tvV", "tvCl")), c(19.5, 2.16), 0.003)
qc_truth("PD starting values = documented (E0 16.4, EC50 0.70, Emax 24.1, ke0 0.17)", g("Start", c("tvE0", "tvEC50", "tvEmax", "tvke0")), c(16.4, 0.70, 24.1, 0.17), 0.02)
qc_truth("PD search = documented (E0 11.7, Emax 44.4, EC50 1.88, ke0 0.48)", g("Estimate", c("tvE0", "tvEmax", "tvEC50", "tvke0")), c(11.7, 44.4, 1.88, 0.48), 0.005)
Q <- readLines(file.path(R$rd, "PD_FIT", "pd_fit_quality.txt")); qv <- function(k) sub("^.*= ", "", grep(k, Q, value = TRUE))
qc_truth("r2 0.71 -> 0.99 and GOOD REGION (documented)", c(round(as.numeric(qv("r2_start")), 2), round(as.numeric(qv("r2_final")), 2), as.numeric(qv("good") == "TRUE")), c(0.71, 0.99, 1), 0)
# hand: ke0 = ln 2 / delay; the maximum effect seen and Emax = that maximum - E0
d <- qc_data("sim_pkpd_effect_cmt_emax_rsnlme.csv"); d <- d[order(d$ID, d$TIME), ]
ml <- grep("Maximum effect seen", R$log, value = TRUE)[1]; dl <- as.numeric(sub("^.*-> delay ([0-9.]+).*$", "\\1", ml))
qc_truth("hand: ke0 start = ln 2 / delay (delay 4 from the log line of the maximum effect)", c(dl, g("Start", "tvke0")), c(4, signif(log(2) / 4, 3)), 0)
mx <- aggregate(EObs ~ DOSE + TIME, d[is.finite(d$EObs), ], mean); top <- mx[which.max(mx$EObs), ]
qc_truth("hand: maximum mean EObs 40.43 at time 4 in DOSE 100 (stratum x time means of the data)", c(round(top$EObs, 2), top$TIME, top$DOSE),
         c(as.numeric(sub("^.*mean EObs = ([0-9.]+).*$", "\\1", ml)), 4, 100), 0)
qc_truth("hand: Emax start = the maximum effect seen minus E0 (40.43 - 16.37 = 24.1)", g("Start", "tvEmax"), signif(top$EObs - g("Start", "tvE0"), 3), 0.002)
qc_truth("the route stops at the NLME stub after its second try (2 models)", as.numeric(c(setequal(ls(CAP), c("auto_pkpd", "auto_pkpd_try2")),
         grepl("^STOPPED", readLines(file.path(R$rd, "auto_status.txt"))[2]))), c(1, 1), 0)
qc_expect_text("model handed to NLME", CAP$auto_pkpd$pml)
ex <- readLines(qc_data_path("builder_expected_58_auto_pkpd_effect_cmt__A_expected.mdl"), warn = FALSE)
qc_truth("its equations = those of A_expected.mdl of example 58 (values and error SDs left aside)", as.numeric(identical(eqs(CAP$auto_pkpd$pml), eqs(ex))), 1, 0,
         note = paste(c(setdiff(eqs(CAP$auto_pkpd$pml), eqs(ex)), "<>", setdiff(eqs(ex), eqs(CAP$auto_pkpd$pml))), collapse = " | "))

# sequential PK/PD helpers on a hand-made PK fit (3 subjects; subject 3 has no post hoc value)
fd <- qc_tmp("pkfit"); m <- mb_add_pd(mg_tpl_pk(1, "iv"), "direct", "emax", "C"); if (is.character(m)) stop(m)
writeLines(c("test(){", "  C = A1 / V", "  deriv(A1 = - Cl * C)", "  dosepoint(A1)", "  error(CEps = 0.1)", "  observe(CObs = C + CEps)",
             "  stparm(V = tvV * exp(nV))", "  stparm(Cl = tvCl * exp(nCl))", "}"), file.path(fd, "test.mdl"))
utils::write.csv(data.frame(Scenario = "WorkFlow", ID = c(1, 1, 2, 2), V = c(18, 18, 25, 25), Cl = c(1.5, 1.5, 2.5, 2.5)), file.path(fd, "posthoc.csv"), row.names = FALSE)
S <- mg_seq_prepare(m, fd)
qc_truth("hand: PK parameters V, Cl taken from posthoc.csv, CObs dropped, the PD response kept", as.numeric(c(is.list(S), setequal(S$ipp, c("V", "Cl")), identical(S$pk_obs, "CObs"),
         !"CObs" %in% S$m$obs$name, nrow(S$m$obs) == 1)), rep(1, 5), 0)
qc_truth("hand: per-subject values (subject 1: V 18, Cl 1.5; subject 2: V 25, Cl 2.5)", c(S$ind$V, S$ind$Cl), c(18, 25, 1.5, 2.5), 0)
dd <- data.frame(ID = c(1, 1, 2, 3), TIME = c(0, 1, 1, 1), EObs = c(NA, 5, 6, 7)); sd <- mg_seq_data(dd, "ID", S)
qc_truth("hand: dataset gets columns V, Cl per subject; subject 3 (no post hoc) dropped", c(sd$d$V, sd$d$Cl, nrow(sd$d), sd$dropped), c(18, 18, 25, 1.5, 1.5, 2.5, 3, 3), 0)
qc_truth("hand: a PK fit that already has every response is refused", as.numeric(is.character(mg_seq_prepare(mg_tpl_pk(1, "iv"), fd))), 1, 0)
qc_truth("hand: a fit folder without posthoc.csv is refused", as.numeric(is.character(mg_seq_prepare(m, qc_tmp("empty")))), 1, 0)
qc_end()