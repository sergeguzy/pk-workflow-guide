# CHECK 44 - Model builder: files, dataset, mapping, results of a fit (QC step script 44_builder_data_and_mapping.R)
# Data: simulated datasets data/sim_mixture_pk.csv (ID TIME AMT DV MDV), sim_1cmt_oral_reset_rsnlme.csv (RESET column),
#       sim_1cmt_oral_split_absorption_md_rsnlme.csv (one dose column, 2 absorption sites), sim_2cmt_tlag_wt_sex_nonmem.csv and
#       sim_2cmt_tlag_wt_sex_rsnlme.csv (the SAME simulated study written by its simulator in NONMEM and in RsNLME format),
#       sim_ctmc_q3w_rsnlme.csv with data/builder_fit_case36_theta.csv / _omega.csv (estimates of the stored NLME fit of testing_shiny
#       case 36); the expected .mmdl of testing_shiny cases 07, 24, 69 (their ##MAP lines).
# Proves: the automatic mapping proposed for a model and a dataset is the ##MAP of the expected .mmdl of testing_shiny (cases 07,
#         24, 69: independent truths); a .mmdl is read back (dataset, mapping, reset column); a NONMEM file converted to the RsNLME
#         format gives the same doses and concentrations as the RsNLME file written by the simulator; the estimates of a real fit
#         are taken into the model (values = theta.csv / omega.csv); helpers (names, covariate guess, PML inputs, strata, transit
#         statement, model replaced in a .mmdl) checked against hand-written answers.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("44_builder_data_and_mapping", "automatic mapping = ##MAP of the expected .mmdl; NONMEM -> RsNLME; estimates of a fit into the model")
# script 44 = the start of model_builder.R, built on model_graph.R (scripts 30 - 43). Its library folders point to a temporary
# folder (pkwf_root), never to the user's own PK_workflow folder.
pkwf_root <- function() qc_tmp("pkwf_home")
for (f in c("30_builder_model_description.R", "31_builder_categorical_irt_count.R", "32_builder_time_to_event_and_markov.R", "33_builder_pml_code.R",
            "34_builder_covariates_bootstrap_scenarios.R", "35_builder_automatic_pk.R", "36_builder_quick_nca_and_pd_models.R",
            "37_builder_automatic_categorical.R", "38_builder_automatic_count.R", "39_builder_automatic_markov.R", "40_builder_automatic_time_to_event.R",
            "41_builder_automatic_pkpd.R", "42_builder_diagram.R", "43_builder_library.R", "44_builder_data_and_mapping.R")) qc_step(f)
`%||%` <- function(a, b) if (is.null(a)) b else a
qc_truth("the library folder is the temporary one (not the user's PK_workflow)", as.numeric(startsWith(normalizePath(MB_LIB, winslash = "/", mustWork = FALSE), normalizePath(tempdir(), winslash = "/"))), 1, 0)
mmdl <- function(case, file) qc_data_path(sprintf("builder_expected_%s__%s", case, file))
# the ##MAP pairs of a .mmdl, read by hand
map_of <- function(f) { l <- grep("^##MAP", readLines(f, warn = FALSE), value = TRUE)[1]; kv <- strsplit(strsplit(trimws(sub("^##MAP", "", l)), "\\s+")[[1]], "=")
  stats::setNames(vapply(kv, `[`, "", 2), vapply(kv, `[`, "", 1)) }
same_map <- function(a, b) { a <- a[nzchar(a)]; setequal(paste(names(a), a), paste(names(b), b)) }

# 1. automatic mapping = the ##MAP of the expected .mmdl
cols <- function(f) names(qc_data(f))
m69 <- mg_tpl_pk(1, "oral"); a69 <- mb_auto_map(m69, cols("sim_mixture_pk.csv"))
qc_expect("69 mapping proposed (ID TIME AMT DV MDV)", a69)
qc_truth("69 mapping = ##MAP of A_1cmt_oral_nonparametric.mmdl", as.numeric(same_map(a69, map_of(mmdl("69_nonparametric_two_clearances", "A_1cmt_oral_nonparametric.mmdl")))), 1, 0,
         note = paste(names(a69), a69, sep = "=", collapse = " "))
a07 <- mb_auto_map(mg_tpl_pk(1, "oral"), cols("sim_1cmt_oral_reset_rsnlme.csv")); qc_expect("07 mapping proposed (reset column)", a07)
qc_truth("07 mapping = ##MAP of A_reset.mmdl, RESET column found", as.numeric(c(same_map(a07[names(a07) != "RESET"], map_of(mmdl("07_reset_sort", "A_reset.mmdl"))), identical(a07[["RESET"]], "RESET"))), c(1, 1), 0)
m24 <- MG_TEMPLATES[["PK - oral split over 2 absorption sites (fractions, lags)"]]()
a24 <- mb_auto_map(m24, cols("sim_1cmt_oral_split_absorption_md_rsnlme.csv")); qc_expect("24 mapping proposed (2 sites, one dose column)", a24)
qc_truth("24 mapping = ##MAP of A_split_absorption.mmdl (AaS2 reads the column Aa)", as.numeric(same_map(a24[names(a24) != "MDV"], map_of(mmdl("24_split_absorption", "A_split_absorption.mmdl")))), 1, 0)
qc_truth("hand: ADDL without II is a problem, with II none", as.numeric(c(is.character(mb_dosing_problem(c(ADDL = "ADDL"))), is.null(mb_dosing_problem(c(ADDL = "ADDL", II = "II"))))), c(1, 1), 0)

# parts of a split dose read the column of their first part, and never take the column of the next route
mr <- mg_empty(); for (z in c("A1", "Aa1", "Aa1S2", "Aa2", "Aa2S2")) mr <- mg_add_cmt(mr, z, if (z == "A1") "volume" else "amount")
for (z in c("Aa1", "Aa1S2", "Aa2", "Aa2S2")) mr <- mg_add_dose(mr, z, col = sub("S2$", "", z))
qc_truth("hand: the parts Aa1S2 and Aa2S2 read the column of Aa1 and Aa2", as.numeric(identical(mb_dose_lead(mr), c(Aa1S2 = "Aa1", Aa2S2 = "Aa2"))), 1, 0)
am <- mb_auto_map(mr, c("ID", "TIME", "AMT_CMT1", "AMT_CMT2", "DV_CMT3"))
qc_truth("hand: AMT_CMT1 -> Aa1 and Aa1S2, AMT_CMT2 -> Aa2 and Aa2S2", as.numeric(identical(unname(am[c("Aa1", "Aa1S2", "Aa2", "Aa2S2")]), c("AMT_CMT1", "AMT_CMT1", "AMT_CMT2", "AMT_CMT2"))), 1, 0)
if (.Platform$OS.type == "windows") qc_truth("hand: a model name of 80 letters is refused in a runs folder of 50, one of 25 is accepted",
  as.numeric(c(is.character(mb_long_path(strrep("a", 50), strrep("m", 80))), is.null(mb_long_path("C:/x", strrep("m", 25))))), c(1, 1), 0)

# 2. a .mmdl read back
r07 <- mb_read_mmdl(mmdl("07_reset_sort", "A_reset.mmdl"))
qc_truth("hand: A_reset.mmdl: dataset data.csv next to it, map id ID time TIME Aa AMT CObs CONC, RESET from ##COLDEF",
         as.numeric(c(basename(r07$data) == "data.csv", identical(unname(r07$map[c("id", "time", "Aa", "CObs", "RESET")]), c("ID", "TIME", "AMT", "CONC", "RESET")))), c(1, 1), 0)
f2 <- file.path(qc_tmp(), "two_lines.mmdl"); writeLines(c("##Description: x - cores: 4", "##DATA C:/data/my data.csv", "##MAP id=ID time=TIME", "   Aa=AMT CObs=CONC", "##MODEL", "test(){", "}"), f2)
r2 <- mb_read_mmdl(f2)
qc_truth("hand: absolute ##DATA path, mapping over 2 lines, cores 4 from the description", as.numeric(c(r2$data == "C:/data/my data.csv", length(r2$map) == 4, r2$map[["CObs"]] == "CONC", r2$cores == 4)), c(1, 1, 1, 1), 0)
# a .mmdl with another model: the ##MAP keeps what the new model uses
l15 <- readLines(mmdl("69_nonparametric_two_clearances", "A_1cmt_oral_nonparametric.mmdl"), warn = FALSE)
new <- mb_put_model(l15, mg_pml(mg_tpl_pk(1, "iv")), map_of(mmdl("69_nonparametric_two_clearances", "A_1cmt_oral_nonparametric.mmdl")), c(A1 = "AMT"), c("Aa", "Ka", "CObs", "V", "Cl", "A1"))
qc_expect_text("69 .mmdl with the IV model put in", new)
qc_truth("hand: Aa gone from ##MAP, A1 = AMT added, the new model in ##MODEL", as.numeric(c(!grepl("Aa=", grep("^##MAP", new, value = TRUE)), grepl("A1=AMT", grep("^##MAP", new, value = TRUE)),
          any(grepl("dosepoint(A1", new, fixed = TRUE)))), c(1, 1, 1), 0)

# 3. NONMEM file -> RsNLME format, compared with the RsNLME file the simulator wrote for the same study
nm <- qc_data("sim_2cmt_tlag_wt_sex_nonmem.csv"); w <- mb_nm_wide(nm); rs <- qc_data("sim_2cmt_tlag_wt_sex_rsnlme.csv")
qc_expect("NONMEM -> RsNLME: columns and rows", list(cols = paste(names(w), collapse = " "), rows = nrow(w)))
key <- function(x, v) { k <- is.finite(x[[v]]); x <- x[k, ]; x[order(x$ID, x$TIME), c("ID", "TIME", v)] }
qc_truth("doses AMT_CMT1 = column Aa of the RsNLME file (same subjects, times, amounts)", as.matrix(key(setNames(w, sub("^AMT_CMT1$", "D", names(w))), "D")), as.matrix(key(setNames(rs, sub("^Aa$", "D", names(rs))), "D")), 1e-12)
qc_truth("concentrations DV_DVID1 or DV_CMT2 = column CObs of the RsNLME file", as.matrix(key(setNames(w, sub("^DV_(DVID1|CMT2)$", "Y", names(w))), "Y")), as.matrix(key(setNames(rs, sub("^CObs$", "Y", names(rs))), "Y")), 1e-12)
toy <- data.frame(ID = 1, TIME = c(0, 1, 2), AMT = c(100, 0, 0), DV = c(0, 5, 3), CMT = c(1, 2, 2), EVID = c(1, 0, 0), WT = 70)
tw <- mb_nm_wide(toy)
qc_truth("hand: toy NONMEM file -> AMT_CMT1 (100, NA, NA), DV_CMT2 (NA, 5, 3), MDV (1, 0, 0), WT kept", { z <- c(tw$AMT_CMT1, tw$DV_CMT2, tw$MDV, tw$WT); z[is.na(z)] <- -1; z }, c(100, -1, -1, -1, 5, 3, 1, 0, 0, 70, 70, 70), 0, note = "NA written -1")
qc_truth("hand: a file already in RsNLME format is left as it is (NULL)", as.numeric(is.null(mb_nm_wide(rs))), 1, 0)

# 4. estimates of a real NLME fit (case 36) taken into the model
d36 <- qc_data("sim_ctmc_q3w_rsnlme.csv")
m36 <- mg_tpl_pk(1, "oral"); for (s in c("S0", "S1", "S2")) m36 <- mg_add_cmt(m36, s, kind = "amount")
for (fl in list(c("S0", "S1"), c("S1", "S0"), c("S1", "S2"), c("S2", "S1"))) m36 <- mg_add_flow(m36, fl[1], fl[2], "k")
m36 <- mg_add_markov(m36, "STATE", c("S0", "S1", "S2"), c("0", "1", "2"), "0")
m36 <- mg_mkv_drug(m36, "S0", "S1", "C", "lin"); m36 <- mg_mkv_drug(m36, "S1", "S2", "C", "lin"); m36 <- mg_mkv_drug(m36, "S2", "S1", "C", "expo")
m36 <- mg_set_par(m36, "kS0S1", eta = TRUE); m36 <- mg_set_par(m36, "kS1S2", eta = TRUE)
fd <- qc_tmp("fit36"); invisible(file.copy(qc_data_path("builder_fit_case36_theta.csv"), file.path(fd, "theta.csv"), overwrite = TRUE))
invisible(file.copy(qc_data_path("builder_fit_case36_omega.csv"), file.path(fd, "omega.csv"), overwrite = TRUE))
T <- mb_take_est(m36, fd); pv <- mg_params(T$m); th <- utils::read.csv(file.path(fd, "theta.csv"))
qc_expect("36 parameters after taking the estimates", pv); qc_expect_text("36 what was taken", T$done)
tvp <- th$Parameter[startsWith(th$Parameter, "tv") & sub("^tv", "", th$Parameter) %in% pv$name]
qc_truth("theta.csv estimates = the values of the model (every typical value)", pv$value[match(sub("^tv", "", tvp), pv$name)], th$Estimate[match(tvp, th$Parameter)], 1e-12, note = sprintf("%d values", length(tvp)))
qc_truth("omega.csv diagonal = the omegas of V, Ka, Cl, kS0S1, kS1S2", pv$omega[match(c("V", "Ka", "Cl", "kS0S1", "kS1S2"), pv$name)], c(0.0991775386960125, 0.103503965306488, 0.0845432347521507, 0.306778606781991, 0.252824445578097), 1e-12)
qc_truth("residual SDs: CEps 0.0736, CMultStdev 0.147", c(T$m$obs$sd[T$m$obs$name == "CObs"], T$m$obs$psd[T$m$obs$name == "CObs"]), th$Estimate[match(c("CEps", "tvCMultStdev"), th$Parameter)], 1e-12)

# 5. helpers
qc_truth("hand: slug 'PK - 2 cmt, oral (v2)' -> PK_2_cmt_oral_v2; unique name 'm' among m, m2 -> m3", as.numeric(c(mb_slug("PK - 2 cmt, oral (v2)") == "PK_2_cmt_oral_v2", mb_uniq("m", c("m", "m2")) == "m3",
          mb_word("Cl * C + Cl2", "Cl", "CL") == "CL * C + Cl2")), c(1, 1, 1), 0)
g1 <- mb_cov_guess("WT", c(70.5, 70.5, 80.2, 90.1, 60.3, 55.4, 72.8), id = c(1, 1, 2, 3, 4, 5, 6)); g0 <- mb_cov_guess("SCORE", c(55, 60, 70, 72, 80, 90)); g2 <- mb_cov_guess("SEX", c(0, 1, 1, 1)); g3 <- mb_cov_guess("OCC", c(1, 2, 3))
qc_truth("hand: WT continuous, centre = median of one value per subject (71.65); 6 whole numbers -> categorical; SEX ref 1; OCC occasion", as.numeric(c(g1$type == "cont", g1$center == "71.65", g0$type == "cat", g2$type == "cat", g2$ref == "1", g3$type == "occ")), rep(1, 6), 0)
io <- mb_pml_io(readLines(qc_data_path("builder_expected_05_joint_pk_cat_count_tte__A_joint.mdl"), warn = FALSE))
qc_truth("hand: inputs of the joint model: dose Aa; responses CObs, CAT, COUNT, EVENT", as.numeric(c(identical(io$doses, "Aa"), setequal(io$obs, c("CObs", "CAT", "COUNT", "EVENT")))), c(1, 1), 0)
qc_truth("hand: covariates read in a PML: covariate(WT, SEX()) fcovariate(DOSE)", as.numeric(setequal(mb_pml_covs("covariate(WT, SEX())\nfcovariate(DOSE)"), c("WT", "SEX", "DOSE"))), 1, 0)
d00 <- qc_data("sim_2cmt_tlag_wt_sex_rsnlme.csv")
qc_expect("strata candidates and proposed strata (tutorial data)", list(cand = paste(mb_strata_cand(d00, "ID"), collapse = " "), proposed = paste(mb_strata_cols(d00, "ID"), collapse = " ")))
qc_truth("hand: proposed strata = ARM and DOSE (one value per subject, 2 - 12 values)", as.numeric(setequal(mb_strata_cols(d00, "ID"), c("ARM", "DOSE"))), 1, 0)
mt <- mb_add_trans(mg_tpl_pk(1, "oral"), "Aa", ntr0 = 3, rate0 = 2)
qc_truth("hand: transit statement on Aa: MTT = (Ntr + 1) / Ktr, Ntr 3, Ktr 2", as.numeric(c(gsub("\\s", "", mt$defs$expr[mt$defs$name == "MTT"]) == "(Ntr+1)/Ktr",
          mg_params(mt)$value[mg_params(mt)$name == "Ntr"] == 3, mg_params(mt)$value[mg_params(mt)$name == "Ktr"] == 2, is.character(mb_add_trans(mt, "Aa")))), rep(1, 4), 0)
qc_expect_text("PML with a transit statement", mg_pml(mt))
qc_end()