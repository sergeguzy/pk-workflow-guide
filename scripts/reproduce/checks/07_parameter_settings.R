# CHECK 07 - Parameter settings: fixed effects, random effects, omega matrix (QC step script 07_parameter_settings.R;
#            uses 00, 05 and 06)
# Data: data/expected_builder_1cmt_oral.mdl (example 00) and data/expected_builder_2cmt_iv_infusion.mdl (example 33):
#       expected models of testing_shiny (Model builder)
# Proves: the settings chosen (freeze a fixed effect with a value, random effect on / off per parameter, omega diagonal /
#         full / blocks, frozen variances, covariances) are written into the fixef / stparm / ranef lines exactly as chosen:
#         each written model is READ BACK (fm_fixefs, fm_ranef_parse) and compared with the choices (the omega matrix and
#         the covariance 0.1 x sqrt(var1 x var2) of a new block computed by hand); the console questions, the app's JSON
#         answer and the settings carried to the next model give the same code; new omega values keep the correlations.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("07_parameter_settings", "freeze / random effects / omega structure written and read back, console, app answer, carried settings")
qc_step("00_shared_questions_and_files.R"); qc_step("05_initial_estimates.R"); qc_step("06_structural_model.R")
qc_step("07_parameter_settings.R")
qc_truthL <- function(item, got, truth, tol = 0, note = "") qc_truth(item, as.numeric(got), as.numeric(truth), tol, note)
options(mmdl.tools_dir = qc_tmp("tools"))
.QA <- character(0)
.read_line_raw <- function(prompt) { if (!length(.QA)) stop("no typed answer left for: ", prompt, call. = FALSE)
  x <- .QA[1]; .QA <<- .QA[-1]; x }
quiet <- function(expr) { r <- NULL; utils::capture.output(r <- expr); r }
l1 <- readLines(qc_data_path("expected_builder_1cmt_oral.mdl")); l2 <- readLines(qc_data_path("expected_builder_2cmt_iv_infusion.mdl"))

# 1. what the settings panel shows for the model of example 00
s1 <- fm_ps_state(l1)
qc_truthL("state: 4 fixefs, etas nV nKa nCl (0.1 each), diagonal", c(nrow(s1$fix), identical(s1$etas, c("nV", "nKa", "nCl")), diag(s1$Om), s1$struct == "diag"),
          c(4, 1, 0.1, 0.1, 0.1, 1))
qc_expect("state: parameters and their eta", s1$par)

# 2. freeze tvKa at 1.5, no random effect on Ka, full omega
S1 <- list(fix = data.frame(name = "tvKa", lower = NA, value = 1.5, upper = NA, freeze = TRUE, set = TRUE, setb = FALSE),
           eta = c(V = TRUE, Ka = FALSE, Cl = TRUE), struct = "full")
a1 <- fm_ps_apply(l1, S1)
qc_expect_text("model: tvKa frozen at 1.5, no eta on Ka, full omega", a1)
fx <- fm_fixefs(a1); rp <- fm_ranef_parse(a1)
qc_truthL("read back: tvKa frozen, 1.5, lower bound 0 kept; others free", c(fx$freeze, fx$value[fx$name == "tvKa"], fx$lower[fx$name == "tvKa"]),
          c(FALSE, TRUE, FALSE, FALSE, 1.5, 0))
qc_truthL("read back: stparm(Ka = tvKa) without eta", any(grepl("^\\s*stparm\\(Ka = tvKa\\)$", a1)), 1)
qc_truthL("read back: one block nV, nCl; covariance = 0.1 x sqrt(0.1 x 0.1) (hand)", c(rp$blk, rp$Om["nV", "nV"], rp$Om["nCl", "nCl"], rp$Om["nV", "nCl"]),
          c(1, 1, 0.1, 0.1, 0.01), 1e-12)

# 3. the same choices typed in the console = the same model
.QA <- c("y",             # change the settings? yes
         "tvKa",          # fixed effects to freeze
         "V, Cl",         # parameters with a random effect
         "2",             # omega: full
         "")              # variances to freeze: Enter = none (accepted since 2026-12-21)
.FMPS$ps <- NULL
a2 <- quiet(fm_param_settings(l1, NULL, NULL, "model_1"))
qc_truthL("console: same stparm lines as the settings applied directly", identical(grep("stparm", a2, value = TRUE), grep("stparm", a1, value = TRUE)), 1)
qc_truthL("console: same omega matrix and block as the settings applied directly", c(fm_ranef_parse(a2)$Om, fm_ranef_parse(a2)$blk), c(rp$Om, rp$blk), 1e-12)
qc_truthL("console: Enter at the freeze question = the omega block is NOT frozen", !grepl("(freeze)", paste(grep("ranef", a2, value = TRUE), collapse = " "), fixed = TRUE), 1)
qc_expect_text("model from the console answers", a2)
qc_truthL("console: tvKa frozen at its value in the code (1)", c(fm_fixefs(a2)$freeze[2], fm_fixefs(a2)$value[2]), c(1, 1))
qc_expect("settings carried to the next model", list(summary = fm_ps_summary(.FMPS$ps), carried = isTRUE(.FMPS$ps$carried)))

# 4. carried to the next model (example 33, no Ka): the full omega is carried, the question answered No
.QA <- "n"
b2 <- quiet(fm_param_settings(l2, NULL, NULL, "model_2"))
rb <- fm_ranef_parse(b2)
qc_truthL("carried: the next model gets a full omega block(nV, nCl), cov. 0.01", c(rb$blk, rb$Om["nV", "nCl"]), c(1, 1, 0.01), 1e-12)
qc_expect_text("next model with the carried settings", b2)

# 5. the app's answer (JSON): eta added on V2, blocks nV + nCl with covariance 0.02, nV2 alone and frozen, tvCl2 frozen at 4.5
js <- '{"fix":{"name":["tvV","tvV2","tvCl2","tvCl","tvCMultStdev"],"lower":[0,0,0,0,null],"value":[10,10,4.5,1,0.3],"upper":[null,null,null,null,null],
        "freeze":[false,false,true,false,false]},"eta":{"V":true,"V2":true,"Cl2":false,"Cl":true},"struct":"blocks",
        "blk":{"nV":1,"nCl":1,"nV2":0},"frz_eta":["nV2"],"frz_blk":[],"om":{"nV|nCl":0.02}}'
S3 <- fm_ps_from_answer(jsonlite::fromJSON(js, simplifyVector = TRUE))
c3 <- fm_ps_apply(l2, S3)
qc_expect_text("model from the app's answer", c3)
r3 <- fm_ranef_parse(c3); f3 <- fm_fixefs(c3)
qc_truthL("app answer: stparm(V2 = tvV2 * exp(nV2)) added, tvCl2 frozen at 4.5", c(any(grepl("stparm\\(V2 = tvV2 \\* exp\\(nV2\\)\\)", c3)),
          f3$freeze[f3$name == "tvCl2"], f3$value[f3$name == "tvCl2"]), c(1, 1, 4.5))
qc_truthL("app answer: omega nV, nCl block (cov 0.02), nV2 diagonal 0.1 frozen", c(r3$blk[c("nV", "nCl", "nV2")], r3$Om["nV", "nCl"], r3$Om["nV2", "nV2"], r3$frz[["nV2"]]),
          c(1, 1, 0, 0.02, 0.1, 1), 1e-12)

# 6. omega text <-> matrix, and new variances that keep the correlations
O <- fm_ranef_omega("diag(nA, nB) = c(0.1, 0.2), block(nC, nD) = c(0.3, 0.05, 0.4), nE = 0.5")
qc_truthL("ranef text -> omega matrix (hand)", O, matrix(c(0.1, 0, 0, 0, 0, 0, 0.2, 0, 0, 0, 0, 0, 0.3, 0.05, 0, 0, 0, 0.05, 0.4, 0, 0, 0, 0, 0, 0.5), 5), 0)
so <- fm_set_omegas("\tranef(block(nV, nCl) = c(0.1, 0.01, 0.1), diag(nKa)(freeze) = c(0.2))", c(nV = 0.4, nKa = 0.9))
O2 <- fm_ranef_omega(sub("^\\s*ranef\\((.*)\\)\\s*$", "\\1", so))
qc_truthL("new variance 0.4 of nV: covariance x 2 (same correlation 0.1); frozen nKa left at 0.2", c(O2["nV", "nV"], O2["nV", "nCl"], O2["nCl", "nCl"], O2["nKa", "nKa"]),
          c(0.4, 0.02, 0.1, 0.2), 1e-12)
qc_expect_text("fm_set_omegas line", so)
qc_truthL("eligible for a random effect: not the residual error parameters", vapply(c("V", "CMultStdev", "CEps", "sigmaX", "Ka"), fm_eta_eligible, TRUE), c(1, 0, 0, 0, 1))
qc_end()