# CHECK 29 - Trial simulation, step 1: the covariates of the simulated subjects (QC step script 29_trial_simulation.R)
# Data: none read; a population is DEFINED here (SEX, REGION; WT log-normal, HT normal, AGE logit between 18 and 80; women
#   with their own means, SDs and correlations) and 100,000 subjects are drawn.
# Proves: (1) the transformations and their inverses, by hand; (2) the probabilities of the categories, alone and as a joint
#         table; (3) per stratum, the means, SDs and correlations of the transformed covariates are those asked (within
#         5 standard errors); (4) limits (redrawn), decimals, same seed = same subjects; impossible correlations and wrong
#         probabilities are refused, the repair gives a valid matrix; (5) estimation from a dataset gives back the
#         parameters; Box-Cox lambda by maximum likelihood; (6) the saved R script, run in a FRESH R process, writes the
#         same subjects as the functions here; the json round trip gives the same subjects.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("29_trial_simulation_covariates", "joint distribution of continuous and categorical covariates: transformations, strata, correlations, limits; the R script in a fresh R process")
step_file <- qc_step("29_trial_simulation.R")
yes <- function(x) as.numeric(isTRUE(all(x)))

# ---- 1. transformations, by hand
qc_truth("hand: log(80)", ts_tr(80, list(trans = "log")), log(80), 1e-14)
qc_truth("hand: logit of 30 between 18 and 80 = log(12 / 50)", ts_tr(30, list(trans = "logit", a = 18, b = 80)), log(12 / 50), 1e-14)
qc_truth("hand: Box-Cox lambda 0.5 of 9 = (3 - 1) / 0.5 = 4", ts_tr(9, list(trans = "boxcox", lambda = 0.5)), 4, 1e-14)
qc_truth("hand: Box-Cox lambda 0 = log", ts_tr(9, list(trans = "boxcox", lambda = 0)), log(9), 1e-14)
x <- c(0.5, 3, 40)
for (cv in list(list(trans = "log"), list(trans = "logit", a = 0, b = 50), list(trans = "boxcox", lambda = -1.3), list(trans = "boxcox", lambda = 0.5)))
  qc_truth(paste("back-transformation gives the value again:", cv$trans, if (!is.null(cv$lambda)) cv$lambda else ""), ts_itr(ts_tr(x, cv), cv), x, 1e-10)

# ---- 2-4. a population
R1 <- matrix(c(1, 0.6, -0.2, 0.6, 1, 0, -0.2, 0, 1), 3); R2 <- matrix(c(1, 0.4, 0.1, 0.4, 1, 0, 0.1, 0, 1), 3)
spec <- list(n = 100000L, seed = 29L,
  cats = list(list(name = "SEX", levels = c("M", "F"), prob = c(0.55, 0.45)), list(name = "REGION", levels = c("EU", "US", "ASIA"), prob = c(0.5, 0.3, 0.2))),
  joint = NULL, strata_by = "SEX",
  conts = list(list(name = "WT", trans = "log", min = 35, max = 180, digits = NA), list(name = "HT", trans = "normal", min = 140, max = 210, digits = NA),
               list(name = "AGE", trans = "logit", a = 18, b = 80, digits = NA)),
  params = list("(all)" = list(mean = c(log(80), 176, 0), sd = c(0.18, 7, 1), cor = R1), "SEX=F" = list(mean = c(log(65), 163, 0.3), sd = c(0.2, 6.5, 1.1), cor = R2)))
qc_truth("the specification passes its checks", length(ts_check(spec)), 0, 0)
sim <- ts_simulate(spec); n <- nrow(sim)
qc_truth("100,000 subjects", n, 1e5, 0)
se <- sqrt(0.45 * 0.55 / n); qc_truth("probability of SEX = F (0.45) within 5 SE", yes(abs(mean(sim$SEX == "F") - 0.45) < 5 * se), 1, 0, sprintf("%.4f", mean(sim$SEX == "F")))
pr <- prop.table(table(sim$REGION))[c("EU", "US", "ASIA")]; qc_truth("REGION 0.5 / 0.3 / 0.2 within 5 SE", yes(abs(pr - c(0.5, 0.3, 0.2)) < 5 * sqrt(0.25 / n)), 1, 0, paste(round(pr, 4), collapse = " / "))
qc_truth("every value inside its limits", yes(sim$WT >= 35 & sim$WT <= 180 & sim$HT >= 140 & sim$HT <= 210 & sim$AGE > 18 & sim$AGE < 80), 1, 0)
for (s in c("M", "F")) { w <- sim$SEX == s; z <- cbind(log(sim$WT[w]), sim$HT[w], qlogis((sim$AGE[w] - 18) / 62)); m <- nrow(z)
  p <- if (s == "F") spec$params[["SEX=F"]] else spec$params[["(all)"]]
  qc_truth(sprintf("SEX=%s: means of log(WT), HT, logit(AGE) within 5 SE", s), yes(abs(colMeans(z) - p$mean) < 5 * p$sd / sqrt(m)), 1, 0, paste(signif(colMeans(z), 5), collapse = " / "))
  qc_truth(sprintf("SEX=%s: SDs within 5 SE (truncation at the limits allowed: 2 %%)", s), yes(abs(apply(z, 2, sd) / p$sd - 1) < 0.02), 1, 0, paste(signif(apply(z, 2, sd), 4), collapse = " / "))
  r <- cor(z)[cbind(c(1, 1, 2), c(2, 3, 3))]; rt <- p$cor[cbind(c(1, 1, 2), c(2, 3, 3))]
  qc_truth(sprintf("SEX=%s: correlations WT-HT, WT-AGE, HT-AGE within 0.02", s), yes(abs(r - rt) < 0.02), 1, 0, paste(round(r, 3), collapse = " / ")) }
qc_truth("REGION independent of SEX: ASIA among women 0.2 (within 0.01)", yes(abs(mean(sim$REGION[sim$SEX == "F"] == "ASIA") - 0.2) < 0.01), 1, 0)
sp <- modifyList(spec, list(n = 3000L)); sp$conts[[1]]$min <- 75; sp$conts[[1]]$max <- 85; sp$conts[[1]]$digits <- 1
s2 <- ts_simulate(sp); qc_truth("narrow limits 75-85 kg: drawn again until inside", yes(s2$WT >= 75 & s2$WT <= 85), 1, 0)
qc_truth("1 decimal", yes(abs(s2$WT * 10 - round(s2$WT * 10)) < 1e-8), 1, 0)
qc_truth("same seed, same subjects", as.numeric(identical(ts_simulate(sp), s2)), 1, 0)
sp$conts[[1]]$min <- 300; sp$conts[[1]]$max <- 400
qc_truth("impossible limits stop with a message", as.numeric(grepl("too narrow", tryCatch({ ts_simulate(sp); "" }, error = conditionMessage))), 1, 0)
b <- spec; b$cats[[1]]$prob <- c(0.5, 0.4); qc_truth("probabilities that do not add up to 1 are refused", as.numeric(any(grepl("add up to 1", ts_check(b)))), 1, 0)
b <- spec; b$params[["(all)"]]$cor <- matrix(c(1, 0.9, -0.9, 0.9, 1, 0.9, -0.9, 0.9, 1), 3)
qc_truth("impossible correlations (0.9, -0.9, 0.9) are refused", as.numeric(any(grepl("impossible together", ts_check(b)))), 1, 0)
b$params[["(all)"]]$cor <- ts_fix_cor(b$params[["(all)"]]$cor); qc_truth("the repaired correlations are valid", length(ts_check(b)), 0, 0)
j <- modifyList(spec, list(n = 50000L)); j$joint <- data.frame(SEX = c("M", "M", "F", "F"), REGION = c("EU", "US", "EU", "ASIA"), prob = c(0.4, 0.2, 0.3, 0.1))
sj <- ts_simulate(j); tb <- prop.table(table(paste(sj$SEX, sj$REGION)))
qc_truth("joint table: each combination at its probability (within 0.01), F-US never drawn", yes(c(abs(as.numeric(tb[c("M EU", "M US", "F EU", "F ASIA")]) - c(0.4, 0.2, 0.3, 0.1)) < 0.01, !"F US" %in% names(tb))), 1, 0)

# ---- 5. estimation from a dataset
e <- ts_estimate(sim[1:40000, ], cats = c("SEX", "REGION"), conts = c("WT", "HT", "AGE"), trans = c(WT = "log", HT = "normal", AGE = "logit"), strata_by = "SEX", limits = list(AGE = c(18, 80)))
pf <- ts_par(e, "SEX=F"); pm <- ts_par(e, "SEX=M")
qc_truth("estimated, women: means of log(WT) and HT", pf$mean[1:2], c(log(65), 163), 0.005)
qc_truth("estimated, women: mean of logit(AGE) 0.3 within 0.03", yes(abs(pf$mean[3] - 0.3) < 0.03), 1, 0, signif(pf$mean[3], 4))
qc_truth("estimated, men: correlation WT-HT 0.6", pm$cor[1, 2], 0.6, 0.04)
qc_truth("estimated: probability of SEX = F", e$cats[[1]]$prob[e$cats[[1]]$levels == "F"], 0.45, 0.03)
set.seed(2); xb <- (0.5 * rnorm(20000, 10, 1.5) + 1)^2
qc_truth("Box-Cox lambda by maximum likelihood: 0.5", ts_boxcox_lambda(xb), 0.5, 0.1)

# ---- 6. the R script in a fresh R process, json
out <- qc_tmp("ts"); sp <- modifyList(spec, list(n = 2000L, name = "qc29")); sp$conts[[1]]$digits <- 1; sp$conts[[2]]$digits <- 0; sp$conts[[3]]$digits <- 0
app <- ts_simulate(sp); app_csv <- file.path(out, "app.csv"); utils::write.csv(app, app_csv, row.names = FALSE)
if (qc_needs("jsonlite")) { r <- ts_load(ts_save(sp, file.path(out, "qc29.json")))
  qc_truth("json round trip: the same subjects", as.numeric(identical(ts_simulate(r), app)), 1, 0)
  sc <- file.path(out, "qc29.R"); sc_csv <- file.path(out, "script.csv"); writeLines(ts_script(r, step_file, sc_csv), sc)
  system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", shQuote(sc)), stdout = FALSE, stderr = FALSE)
  qc_truth("the R script (fresh R process) writes the file", as.numeric(file.exists(sc_csv)), 1, 0)
  if (file.exists(sc_csv)) qc_truth("script csv = csv of the functions (byte for byte)", as.numeric(identical(readLines(sc_csv), readLines(app_csv))), 1, 0) }
qc_end()
