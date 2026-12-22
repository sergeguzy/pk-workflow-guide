# CHECK 23 - Ordered categorical data: exploratory analysis on the logit scale (QC step script 23_categorical_data_analysis.R)
# Data: data/cat_pk_emax.csv = data_nonmem/sim_auto_cat_pk_emax_rsnlme.csv (simulated: 120 subjects, doses 0 / 25 / 50 /
#       100, 7 sampling times, concentration CONC and a score 0 / 1 / 2 driven by an Emax effect of CONC; true values in
#       data/cat_pk_emax_true_parameters.csv: a = -2.5, b = 4, ec50 = 3, d = 1.5).
# Proves: (1) the strata table (n, counts, proportions of level >= k, empirical and corrected logits, their variance, mean
#         exposure) is reproduced, and one stratum (dose 50 at 4 h) is recomputed by hand from the raw rows; (2) the
#         starting values of the cumulative logit model (linear form) = a weighted least squares fit done by hand with
#         lm(); the Emax-form starting values and the multi() PML are reproduced; the drug raises the levels (true b > 0);
#         (3) the screen of the tab builds with its inputs (no app started).
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("23_categorical_data_analysis", "empirical logits of a simulated 3-level score by dose and time; one stratum and the start by hand")
qc_step("23_categorical_data_analysis.R")

d <- qc_data("cat_pk_emax.csv")
g <- ce_guess_cols(d)
qc_expect("columns found (ce_guess_cols)", list(levels = paste(g$levels, collapse = " "), id = g$id, time = g$time, dose = g$dose, conc = g$conc))
S <- ce_strata(d, "SCORE", "ID", "TIME", panel = "DOSE", conc = "CONC")   # (its column key = panel + carriage return + time: internal, not recorded)
qc_expect("strata table (ce_strata)", as.data.frame(lapply(S[setdiff(names(S), "key")], function(x) if (is.factor(x)) as.character(x) else x), stringsAsFactors = FALSE))
qc_expect("logit table for export (ce_logit_data)", ce_logit_data(S, corrected = TRUE))

# ---- 1. one stratum by hand: dose 50, time 4 h
r <- d[d$DOSE == 50 & d$TIME == 4 & !is.na(d$SCORE), ]; n <- nrow(r); y1 <- sum(r$SCORE >= 1); y2 <- sum(r$SCORE >= 2)
s <- S[as.character(S$panel) == "50" & S$t == 4, ]
qc_truth("hand: n, y(level>=1), y(level=2) at dose 50, 4 h", c(s$n, s$y1, s$y2), c(n, y1, y2), 0)
qc_truth("hand: proportions p1 = y1/n, p2 = y2/n", c(s$p1, s$p2), c(y1, y2) / n, 1e-12)
qc_truth("hand: empirical logits ln(p/(1-p))", c(s$raw1, s$raw2), log(c(y1, y2) / (n - c(y1, y2))), 1e-12)
qc_truth("hand: corrected logits ln((y+0.5)/(n-y+0.5))", c(s$cor1, s$cor2), log((c(y1, y2) + 0.5) / (n - c(y1, y2) + 0.5)), 1e-12)
qc_truth("hand: variance 1/(y+0.5) + 1/(n-y+0.5)", c(s$var1, s$var2), 1 / (c(y1, y2) + 0.5) + 1 / (n - c(y1, y2) + 0.5), 1e-12)
qc_truth("hand: mean exposure of the stratum", s$C, mean(d$CONC[d$DOSE == 50 & d$TIME == 4 & !is.na(d$CONC)]), 1e-12)
qc_truth("hand: placebo strata have exposure 0", max(abs(S$C[as.character(S$panel) == "0"])), 0, 0)

# ---- 2. starting values
st_lin <- ce_start(S, "linear"); st_emax <- ce_start(S, "emax")
qc_expect("start, linear form", st_lin[c("a", "s", "b")])
qc_expect("start, Emax form", st_emax[c("a", "s", "b", "ec50")])
qc_expect("parameter table (Emax)", ce_par_table(st_emax))
# hand: weighted least squares of the corrected logits, L_k = a + s1 * (k == 1) + b * C, weight = 1 / variance
L <- rbind(data.frame(y = S$cor1, w = 1 / S$var1, s1 = 1, C = S$C), data.frame(y = S$cor2, w = 1 / S$var2, s1 = 0, C = S$C))
L <- L[is.finite(L$C), ]; h <- stats::coef(stats::lm(y ~ s1 + C, data = L, weights = w))
qc_truth("hand: linear start a, shift, b = weighted lm()", c(st_lin$a, st_lin$s, st_lin$b), unname(h[c("(Intercept)", "s1", "C")]), 1e-8)
qc_truth("true: the drug raises the levels (b > 0, true b = 4)", sign(st_emax$b), 1, 0)
qc_expect_text("PML multi() of the model (Emax)", ce_multi_pml(2, "SCORE", "emax", "C"))
qc_expect_text("PML of the latent-variable form", ce_multi_pml(2, "SCORE", "latent", "C"))

# ---- 3. the screen of the tab (built only, not started)
if (qc_needs(c("shiny", "bslib", "DT"))) { suppressPackageStartupMessages(library(shiny))
  ui <- as.character(ce_ui("cat")); ids <- c("cat-file", "cat-path", "cat-nb", "cat-cor", "cat-form", "cat-ovl", "cat-logx", "cat-tab")
  qc_truth("screen builds with its inputs", sum(vapply(ids, function(i) grepl(sprintf('id="%s"', i), ui, fixed = TRUE), TRUE)), length(ids), 0) }
qc_end()