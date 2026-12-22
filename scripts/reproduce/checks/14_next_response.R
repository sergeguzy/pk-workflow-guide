# CHECK 14 - Another response, e.g. a metabolite (QC step script 14_next_response.R)
# Data: the final estimates of the stored fit of a SIMULATED study (data/fits_sim_2cmt_mm_sexwt/, 2 compartments, linear +
#       Michaelis-Menten elimination, oral + IV) for the model texts; made-up but realistic metabolite values (Vm 30,
#       Clm 3) for the profiles; a small theta.csv written here for the reading of metabolite estimates. No fit is run
#       (fm2_fit / run_next_responses need the engine and the console; they are not called).
# Proves: the joint parent + metabolite model text for the three ways of handling the parent (estimated again, post hoc
#         parameters as covariates, frozen at the final estimates) contains the final parent estimates and the stated
#         metabolite equations; the parent parameters that come from the post hoc table follow the model type; the typical
#         profile computed by the app (RK4 integration) equals the CLOSED-FORM solution written by hand (IV bolus,
#         1 compartment, metabolite formed by the parent clearance: Cm = D k / (Vm (km - k)) (e^-kt - e^-kmt));
#         metabolite estimates are read back from theta.csv.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("14_next_response", "joint parent + metabolite model text, typical profile against the closed-form solution")
for (s in c("00_shared_questions_and_files.R", "02_column_mapping.R", "03_exploratory_data_analysis.R", "06_structural_model.R",
            "07_parameter_settings.R", "08_run_fit.R")) qc_step(s)
qc_step("14_next_response.R")
P <- qc_data_path("fits_sim_2cmt_mm_sexwt")
pe <- fm_read_fit(file.path(P, "fitmodel_rsnlme_dataset_2cmt_lin_mm_01"), list(err = "prop"))$est
M <- list(ev = "Aa", iv = "A1", bio = TRUE, inf = FALSE, err = "prop")
e2 <- list(Vm = 30, Clm = 3, prop = 0.1, add_tiny = 0.00039, om = c(nVm = 0.09, nClm = 0.04))
N <- list(pelim = "both", pmode = "estimate", resp1 = "CObs", resp = "MObs", link = "linear", elim = "linear", err = "prop", obsvar = "MObs", keep1 = TRUE,
          ph = list(V = "V_ph", Cl = "Cl_ph", Vmax = "Vmax_ph", Km = "Km_ph", Ka = "Ka_ph", V2 = "V2_ph", Cl2 = "Cl2_ph", logitbio = "logitbio_ph"))
pp <- fm2_parent_pars(M, 2, "both")
qc_truth("post hoc parent parameters of a 2-cmt linear + MM oral model with F",
         as.numeric(identical(pp, c("V", "Cl", "Vmax", "Km", "Ka", "V2", "Cl2", "logitbio"))), 1, 0, note = paste(pp, collapse = " "))
qc_truth("1-cmt MM IV model: V, Vmax, Km only", as.numeric(identical(fm2_parent_pars(list(ev = NA, bio = FALSE), 1, "mm"), c("V", "Vmax", "Km"))), 1, 0)
L1 <- fm2_mdl_lines(M, pe, 2, N, e2)
qc_expect_text("model text - parent estimated again", L1)
qc_truth("hand: tvV / tvVmax / tvlogitbio start at the final estimates (logit(F))",
         as.numeric(c(any(L1 == sprintf("\tfixef(tvV = c(, %s, ))", fm_fmt(pe$V))), any(L1 == sprintf("\tfixef(tvVmax = c(, %s, ))", fm_fmt(pe$Vmax))),
                      any(L1 == sprintf("\tfixef(tvlogitbio = c(, %s, ))", fm_fmt(log(pe$F / (1 - pe$F))))))), c(1, 1, 1), 0)
qc_truth("hand: metabolite formed by the parent elimination flux and eliminated linearly",
         as.numeric(any(grepl("^\tderiv\\(Am = \\(Cl \\* C \\+ Vmax \\* C / \\(Km \\+ C\\)\\) - Clm \\* Cm\\)$", L1))), 1, 0, note = grep("deriv\\(Am", L1, value = TRUE))
L2 <- fm2_mdl_lines(M, pe, 2, modifyList(N, list(pmode = "posthoc", keep1 = FALSE)), e2)
qc_expect_text("model text - parent post hoc as covariates", L2)
qc_truth("post hoc: one fcovariate per parent parameter (8), no parent fixef",
         c(sum(grepl("^\tfcovariate\\(", L2)), sum(grepl("^\tfixef\\(tv(V|Cl|Ka|Vmax|Km|V2|Cl2|logitbio) ", L2))), c(8, 0), 0)
L3 <- fm2_mdl_lines(M, pe, 2, modifyList(N, list(pmode = "frozen", elim = "mm", link = "saturable", err = "comb")),
                    c(e2, list(Vmaxm = 5, Kmm = 1, Vmaxf = 4, Kmf = 2, addc = 0.01, Vm2 = 50, Clm2 = 1)), mper = TRUE)
qc_expect_text("model text - parent frozen, saturable formation, MM metabolite, peripheral, combined error", L3)
qc_truth("frozen: 8 parent fixef with (freeze)", sum(grepl("^\tfixef\\(tv[A-Za-z0-9]+\\(freeze\\) = ", L3)), 8, 0)

# typical profile: app (RK4) vs closed form, IV bolus 100, 1 compartment linear, metabolite linear
pe1 <- list(V = 20, Cl = 2, Ka = 1)   # Ka must be a number even for an IV dose (NA or missing Ka -> NA / error: reported)
N1 <- modifyList(N, list(pelim = "linear"))
tg <- seq(0, 48, by = 0.05)
sim <- fm2_sim(tg, 100, 0, FALSE, list(bio = FALSE), pe1, 1, N1, e2)
k <- 0.1; km <- 0.1                                   # equal rates: the limit k = km has its own closed form
cp <- 100 / 20 * exp(-k * tg)
qc_truth("hand: parent C = D/V exp(-k t)", sim[, 1], cp, 1e-7)
qc_truth("hand: metabolite with k = km: Cm = D k t exp(-k t) / Vm", sim[-1, 2], (100 * k * tg * exp(-k * tg) / 30)[-1], 1e-7)
e2b <- modifyList(e2, list(Clm = 6)); km <- 6 / 30
sim2 <- fm2_sim(tg, 100, 0, FALSE, list(bio = FALSE), pe1, 1, N1, e2b)
qc_truth("hand: metabolite Cm = D k / (Vm (km - k)) (exp(-k t) - exp(-km t))", sim2[-1, 2],
         (100 * k / (30 * (km - k)) * (exp(-k * tg) - exp(-km * tg)))[-1], 1e-7)
sim3 <- fm2_sim(tg, 100, 0, TRUE, list(bio = TRUE), c(pe1, list(Ka = 1, F = 0.6)), 1, N1, e2)
qc_truth("hand: oral parent = F D Ka / (V (Ka - k)) (exp(-k t) - exp(-Ka t))", sim3[-1, 1],
         (0.6 * 100 * 1 / (20 * (1 - k)) * (exp(-k * tg) - exp(-1 * tg)))[-1], 1e-7)
qc_expect("profile: oral, at 0, 1, 2, 4, 8, 24, 48 h", sim3[match(c(0, 1, 2, 4, 8, 24, 48), tg), ])
# metabolite estimates read back
fd <- qc_tmp("fit"); utils::write.csv(data.frame(Parameter = c("tvV", "tvVm", "tvClm", "tvMMultStdev"), Estimate = c(20, 31.5, 2.75, 0.12)),
                                    file.path(fd, "theta.csv"), row.names = FALSE)
r <- fm2_read_est(fd, e2)
qc_truth("theta.csv read back: Vm, Clm, proportional SD", c(r$Vm, r$Clm, r$prop), c(31.5, 2.75, 0.12), 0)
qc_truth("no theta.csv: starting values kept", as.numeric(identical(fm2_read_est(file.path(fd, "none"), e2), e2)), 1, 0)
qc_end()