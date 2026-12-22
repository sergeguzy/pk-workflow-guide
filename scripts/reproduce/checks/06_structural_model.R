# CHECK 06 - Structural model: the PML code written by step 3 (QC step script 06_structural_model.R; uses 00, 05, 07)
# Data: data/expected_builder_1cmt_oral.mdl (example 00) and data/expected_builder_2cmt_iv_infusion.mdl (example 33):
#       the expected models of testing_shiny written by the Model builder (another part of the app) for the same
#       structures; data/tutorial_pk.csv and data/iv_infusion_2cmt.csv (their simulated data) for the curves
# Proves: fm_mdl_lines writes the PML of 9 structures (1 - 3 compartments, IV bolus / infusion / oral, bioavailability,
#         transit chain, transit statement, Weibull, split absorption, lag times, linear / Michaelis-Menten elimination,
#         3 residual errors); for the 2 structures that also exist in testing_shiny the step-3 model is the SAME model as the
#         expected one: same derivatives at any amounts (equations evaluated here by an independent parser), same dose
#         points, observation and parameters, and the same predicted curve on the simulated data; the Weibull helper
#         formulas equal their definitions (shape n^0.543, scale MTT / Gamma(1 + 1/b), the PML Gamma approximation, fractions).
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("06_structural_model", "PML of 9 structures; 2 compared with the expected models of the Model builder (same equations, same curve)")
qc_step("00_shared_questions_and_files.R"); qc_step("05_initial_estimates.R"); qc_step("07_parameter_settings.R")
qc_step("06_structural_model.R")
qc_truthL <- function(item, got, truth, tol = 0, note = "") qc_truth(item, as.numeric(got), as.numeric(truth), tol, note)
options(mmdl.tools_dir = qc_tmp("tools"))
.QA <- character(0)
.read_line_raw <- function(prompt) { if (!length(.QA)) stop("no typed answer left for: ", prompt, call. = FALSE)
  x <- .QA[1]; .QA <<- .QA[-1]; x }
quiet <- function(expr) { r <- NULL; utils::capture.output(r <- expr); r }

# ---- independent reading of a PML model: derivatives at given amounts and parameter values (no app code) ----------
pml_rhs <- function(l, states, par) {
  l <- unlist(strsplit(l, "\n", fixed = TRUE)); l <- trimws(sub("#.*$", "", l)); l <- l[nzchar(l)]
  dv <- grep("^deriv\\(", l, value = TRUE); as <- grep("^[A-Za-z_][A-Za-z0-9_]*\\s*=[^=]", l, value = TRUE)
  e <- list2env(c(as.list(states), par))
  for (k in 1:5) for (a in as) { n <- trimws(sub("=.*$", "", a)); v <- tryCatch(eval(parse(text = sub("^[^=]*=", "", a)), e), error = function(x) NULL)
    if (!is.null(v)) assign(n, v, envir = e) }
  r <- vapply(dv, function(s) eval(parse(text = sub("^deriv\\(\\s*[A-Za-z_][A-Za-z0-9_]*\\s*=(.*)\\)$", "\\1", s)), e), 0)
  stats::setNames(r, sub("^deriv\\(\\s*([A-Za-z_][A-Za-z0-9_]*).*$", "\\1", dv))[sort(names(states))]
}
# (an element of the lines may hold several lines: "stparm(V2 = tvV2)\n\tstparm(Cl2 = tvCl2)", as written to the file)
# statements without spaces / comments (dose points, covariates, observe, error), and the stparm names
stmts <- function(l, kw) { l <- unlist(strsplit(l, "\n", fixed = TRUE)); sort(gsub("\\s+", "", sub("#.*$", "", grep(sprintf("^\\s*%s\\(", kw), l, value = TRUE)))) }
stnames <- function(l) { l <- unlist(strsplit(l, "\n", fixed = TRUE)); sort(sub("^\\s*stparm\\(\\s*([A-Za-z0-9_]+).*$", "\\1", grep("^\\s*stparm\\(", l, value = TRUE))) }
est0 <- list(V = 10, Cl = 1, Ka = 1, V2 = 10, Cl2 = 1, add = 0.1, prop = 0.3)
M0 <- list(ev = NA, iv = NA, bio = FALSE, inf = FALSE, err = "comb", resp = "CObs", custom = NULL)

# ---- 1. 1 compartment oral (example 00): step 3 vs the Model builder
Ma <- modifyList(M0, list(ev = "Aa")); la <- fm_mdl_lines(Ma, est0, 1L, "linear")
qc_expect_text("PML 1 cmt oral", la)
ba <- readLines(qc_data_path("expected_builder_1cmt_oral.mdl"))
for (i in 1:3) { st <- c(Aa = runif(1, 0, 100), A1 = runif(1, 0, 100)); pr <- list(V = runif(1, 5, 50), Cl = runif(1, 0.5, 5), Ka = runif(1, 0.2, 3))
  qc_truthL(sprintf("1 cmt oral: same derivatives as the builder model (random amounts / parameters %d)", i), pml_rhs(la, st, pr), pml_rhs(ba, st, pr), 1e-12) }
qc_truthL("1 cmt oral: same dosepoint, observe, error, stparm names as the builder model",
          c(identical(stmts(la, "dosepoint"), stmts(ba, "dosepoint")), identical(stmts(la, "observe"), stmts(ba, "observe")),
            identical(stmts(la, "error"), stmts(ba, "error")), identical(stnames(la), stnames(ba))), c(1, 1, 1, 1))
# same predicted curve on the simulated data (fast R curve of step 05, same parameter values)
mb <- function(l) l[grep("\\{", l)[1]:max(grep("\\}", l))]
pv <- list(tvV = 30, tvCl = 4, tvKa = 1.5)
ca <- fm_fast_sim(mb(la), c("id=ID", "time=TIME", "Aa=Aa", "CObs=CObs"), qc_data("tutorial_pk.csv"))$curve(pv)
cb <- fm_fast_sim(mb(ba), c("id=ID", "time=TIME", "Aa=Aa", "CObs=CObs"), qc_data("tutorial_pk.csv"))$curve(pv)
qc_truthL("1 cmt oral: same typical curves as the builder model (3 dose groups)", ca$p, cb$p, 1e-12)

# ---- 2. 2 compartments IV infusion with the duration as a covariate (example 33)
Mb <- modifyList(M0, list(iv = "A1", inf = TRUE, durcol = "DUR")); lb <- fm_mdl_lines(Mb, est0, 2L, "linear")
qc_expect_text("PML 2 cmt IV infusion", lb)
bb <- readLines(qc_data_path("expected_builder_2cmt_iv_infusion.mdl"))
for (i in 1:3) { st <- c(A1 = runif(1, 0, 100), A2 = runif(1, 0, 100)); pr <- list(V = runif(1, 5, 50), Cl = runif(1, 0.5, 5), V2 = runif(1, 5, 80), Cl2 = runif(1, 0.5, 8))
  qc_truthL(sprintf("2 cmt infusion: same derivatives as the builder model (random %d)", i), pml_rhs(lb, st, pr), pml_rhs(bb, st, pr), 1e-12) }
qc_truthL("2 cmt infusion: same dosepoint, covariate, observe, stparm names as the builder model",
          c(identical(stmts(lb, "dosepoint"), stmts(bb, "dosepoint")), identical(stmts(lb, "covariate"), stmts(bb, "covariate")),
            identical(stmts(lb, "observe"), stmts(bb, "observe")), identical(stnames(lb), stnames(bb))), c(1, 1, 1, 1))
pv2 <- list(tvV = 20, tvCl = 3, tvV2 = 40, tvCl2 = 5)
mp2 <- c("id=ID", "time=TIME", "A1=A1", "Dur=DUR", "CObs=CObs")
c1 <- fm_fast_sim(mb(lb), mp2, qc_data("iv_infusion_2cmt.csv"))$curve(pv2); c2 <- fm_fast_sim(mb(bb), mp2, qc_data("iv_infusion_2cmt.csv"))$curve(pv2)
qc_truthL("2 cmt infusion: same typical curves as the builder model", c1$p, c2$p, 1e-12)

# ---- 3. other structures (no expected model in testing_shiny: the code is recorded, and its equations are checked)
e1 <- modifyList(est0, list(F = 0.6, V3 = 50, Cl3 = 0.5, MTT = 1.5, Ntr = 3, Vmax = 20, Km = 2, Tlag = 0.3,
                            Ntr1 = 1, Ktr1 = 2, Ntr2 = 2, Ktr2 = 0.5, Ntr3 = 3, Ktr3 = 0.2, Tlag1 = 0.2, Tlag2 = 0.5, Tlag3 = 1,
                            logitF1 = -0.5, dlogitF2 = 1, Ka1 = 2, Ka2 = 0.3, om = c(nV = 0.2, nCl = 0.15)))
cases <- list(
  "1 cmt IV + oral, bioavailability, proportional error" = list(M = modifyList(M0, list(ev = "Aa", iv = "A1", bio = TRUE, err = "prop")), n = 1L, el = "linear"),
  "2 cmt oral, lag time, additive error"                  = list(M = modifyList(M0, list(ev = "Aa", err = "add", abs = list(type = "first", lag = TRUE))), n = 2L, el = "linear"),
  "3 cmt IV bolus, linear + Michaelis-Menten"             = list(M = modifyList(M0, list(iv = "A1")), n = 3L, el = "both"),
  "1 cmt oral, 3 transit compartments, Michaelis-Menten"  = list(M = modifyList(M0, list(ev = "Aa", abs = list(type = "chain", n = 3L))), n = 1L, el = "mm"),
  "2 cmt oral, transit statement"                         = list(M = modifyList(M0, list(ev = "Aa", abs = list(type = "transit"))), n = 2L, el = "linear"),
  "1 cmt oral, triple Weibull with lag times"             = list(M = modifyList(M0, list(ev = "Aa", abs = list(type = "weibull", k = 3L, lag = TRUE))), n = 1L, el = "linear"),
  "1 cmt oral + IV, split absorption over 2 sites, lags"  = list(M = modifyList(M0, list(ev = "Aa", iv = "A1", bio = TRUE, abs = list(type = "split", k = 2L, lag = TRUE))), n = 1L, el = "linear"))
for (nm in names(cases)) { z <- cases[[nm]]; qc_expect_text(paste("PML", nm), fm_mdl_lines(z$M, e1, z$n, z$el)) }
# equations of two of them, read back by the independent parser: the derivative of A1 at given amounts
l3 <- fm_mdl_lines(cases[[3]]$M, e1, 3L, "both"); s3 <- c(A1 = 40, A2 = 10, A3 = 5); p3 <- list(V = 10, Cl = 1, V2 = 10, Cl2 = 1, V3 = 50, Cl3 = 0.5, Vmax = 20, Km = 2)
C <- 4; qc_truthL("3 cmt linear + MM: dA1/dt = -Cl C - Vmax C/(Km + C) - Cl2 (C - C2) - Cl3 (C - C3)", pml_rhs(l3, s3, p3)[["A1"]],
                  -1 * C - 20 * C / (2 + C) - 1 * (C - 1) - 0.5 * (C - 0.1), 1e-12)
l4 <- fm_mdl_lines(cases[[4]]$M, e1, 1L, "mm"); s4 <- c(Aa = 30, Atr2 = 20, Atr3 = 10, Aabs = 5, A1 = 8); p4 <- list(V = 10, Vmax = 20, Km = 2, Ka = 1, MTT = 1.5)
qc_truthL("3 transit compartments: Ktr = 3 / MTT, chain derivatives", pml_rhs(l4, s4, p4)[c("Aa", "Atr2", "Atr3", "Aabs", "A1")],
          c(-2 * 30, 2 * (30 - 20), 2 * (20 - 10), 2 * 10 - 1 * 5, 1 * 5 - 20 * 0.8 / (2 + 0.8)), 1e-12)

# ---- 4. helper formulas against their definitions
w <- fm_weib_ab(2, 1.5)
qc_truthL("Weibull: n = Ntr + 1, MTT = n / Ktr, shape b = n^0.543, scale a = MTT / Gamma(1 + 1/b)", w[c("n", "MTT", "b", "a")],
          c(3, 2, 3^0.543, 2 / gamma(1 + 1 / 3^0.543)), 1e-14)
bb_ <- c(0.4, 1, 1.7, 3); g <- vapply(bb_, function(b) eval(parse(text = fm_pml_gamma("b")), list(b = b)), 0)
qc_truthL("PML Gamma(1 + 1/b) approximation (error < 1e-8)", g, gamma(1 + 1 / bb_), 1e-8)
lg <- fm_weib_logits(0.2, 0.5)
qc_truthL("fractions: logits of F1 = 0.2, F2 = 0.5 and back (F3 = 0.3)", fm_weib_fracs(lg[["logitF1"]], lg[["dlogitF2"]]), c(0.2, 0.5, 0.3), 1e-12)
qc_truthL("fractions: double = ilogit(logitF1), 1 - F1", fm_weib_fracs(0), c(0.5, 0.5), 1e-15)
qc_truthL("cumulative lag times of the sites", fm_weib_lags(list(Tlag1 = 0.2, Tlag2 = 0.5, Tlag3 = 1), 3, TRUE), c(0.2, 0.7, 1.7), 1e-15)
ei <- fm_elim_init(list(Cl = 4), "mm", 3); eb <- fm_elim_init(list(Cl = 4), "both", 3)
qc_truthL("MM fallback start: Km = mean conc.; mm: Vmax = 2 Cl Km; both: Vmax = Cl Km, Cl / 2", c(ei$Km, ei$Vmax, eb$Vmax, eb$Cl), c(3, 24, 12, 2), 0)
qc_truthL("nested absorptions: first in first+lag, first in chain, chain in transit; not Weibull", c(fm_abs_nested(NULL, list(type = "first", lag = TRUE)),
          fm_abs_nested(NULL, list(type = "chain", n = 2)), fm_abs_nested(list(type = "chain", n = 2), list(type = "transit")),
          fm_abs_nested(NULL, list(type = "weibull", k = 2))), c(1, 1, 1, 0))
qc_truthL("additive SD start = max(min, 10th percentile) of positive values", fm_add_sd0(c(0, -1, 1:100)), signif(stats::quantile(1:100, 0.1, names = FALSE), 3), 0)
qc_expect("labels", data.frame(label = c(fm_lab(list(ncmt = 2, elim = "both", abs = list(type = "weibull", k = 2L, lag = TRUE))),
  fm_lab(list(ncmt = 1, elim = "linear")), fm_err_txt("comb", list(add = 0.05, prop = 0.2)),
  quiet(fm_fix_ode("method=FOCE-ELS ODE=MatrixExponent", "mm")), paste(fm_dp_map(list(dp = c("Aa", "A1"), M = list(ev = "Aa", abs = list(type = "weibull", k = 3L)))), collapse = " "))))

# ---- 5. edited code: initial values from a fit, names defined nowhere -> new parameters added
cl <- fm_custom_lines(list(model = la), list(th = c(tvV = 31.5, tvCl = 4.2, CEps = 0.03), om = c(nV = 0.09, nKa = 0.2, nCl = 0.11)))
f2 <- fm_fixefs(cl)
qc_truthL("edited code: fixef and error values replaced by the estimates", c(f2$value[f2$name == "tvV"], f2$value[f2$name == "tvCl"],
          as.numeric(sub("^.*error\\(CEps = ([0-9.e-]+)\\).*$", "\\1", grep("error\\(", cl, value = TRUE)))), c(31.5, 4.2, 0.03), 0)
qc_truthL("edited code: omegas replaced", diag(fm_ranef_omega(sub("^\\s*ranef\\((.*)\\)\\s*$", "\\1", grep("ranef", cl, value = TRUE))))[c("nV", "nKa", "nCl")], c(0.09, 0.2, 0.11), 0)
ed <- la; ed[grep("deriv\\(A1", ed)] <- "\tderiv(A1 = Ka * Aa - Cl * C - Kdeg * A1)"
K <- fm_code_names(ed)
qc_truthL("fm_code_names: Kdeg is new, nothing else", identical(K$new, "Kdeg") && !length(K$nofx) && !length(K$noeta), 1)
ef <- file.path(qc_tmp(), "edited.mmdl"); writeLines(c("##MODEL", ed, "", "##ESTARGS", "method=FOCE-ELS"), ef)
.QA <- c("", "", "")                          # add them? yes; initial value of Kdeg: proposed 1; random effect: proposed no
invisible(quiet(fm_complete_params(ef, la)))
qc_expect_text("edited model with the new parameter Kdeg", readLines(ef))
qc_truthL("fm_complete_params: stparm and fixef of Kdeg added (no eta: name not known)", c(any(grepl("stparm\\(Kdeg = tvKdeg\\)", readLines(ef))),
          any(grepl("fixef\\(tvKdeg = c\\(0, 1, \\)\\)", readLines(ef))), "nKdeg" %in% rownames(fm_ranef_parse(readLines(ef))$Om)), c(1, 1, 0))
qc_end()