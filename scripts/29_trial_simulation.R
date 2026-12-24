###############################################################################################
#  QC STEP 29 - Trial simulation: covariates (step 1), model (step 2), design and simulated trial (step 3), clinical endpoint and probability of success (step 4), adverse events and safety (step 5), dropout (step 6), enrollment across sites (step 7)
#
#  Does:      Joint distribution of the covariates (tab 12): each continuous covariate
#             transformed to normal (log, logit between limits, Box-Cox), means, SDs and
#             correlations per stratum of the categorical covariates, probabilities of the
#             categories (or of their combinations), limits redrawn; estimation from a
#             dataset. Step 2: the model of the simulation (a fit with its final estimates,
#             a model of the project or of the Library, PML code): fixed effects, omega
#             matrix with IOV, residual SDs read and written in the PML, covariates linked
#             to step 1, a test simulation by the NLME engine. Step 3: cohorts (entry
#             condition, doses as numbers or expressions of the covariates, sampling times,
#             or the rows of a subject as a template), occasions, the whole trial simulated
#             by the engine with replicates, the dataset of a replicate. Step 4: the
#             endpoint of each subject (value at a time, Cmax, Tmax, Cmin, mean, AUC,
#             change, responder), the decision of each replicate (Welch t-test as a
#             difference or a ratio of geometric means, one-sided with a bound,
#             equivalence, proportions, or a target value) and the probability of success.
#             Step 5: adverse events (logistic of the exposure and the covariates, Emax,
#             hazard driven by the concentration with the time of the AE), drawn per
#             subject, the rates, the probability that a cohort is safe and, with step 4,
#             that the trial succeeds and is safe. Step 6: dropout causes (constant or
#             Weibull hazard with covariates, driven by a response, after an AE), the
#             earliest cause wins, the trial after dropout, complete cases for the endpoint
#             and the probability of success without and with dropout. Step 7: enrollment
#             across sites (regions, start-up lag, site opening all / uniform / logistic,
#             Poisson-gamma recruitment, screen failure, site closure), the month the
#             target is reached with its uncertainty and the last patient out. Each saved
#             simulation also writes its own R script with these functions. The end of the
#             file is the app screen.
#  Input:     A specification (typed, or estimated from a dataset with one or more rows per
#             subject)
#  Output:    The simulated subjects (csv), the specification (json) and the R script
#  Check:     Run the R script of the simulation and compare its csv with the one of the
#             app
#
#  Source:    06_shiny_app/trial_sim.R (copied word for word; do not edit here)
#
#  Functions: %ts_or%, ts_tr, ts_itr, ts_domain_ok, ts_key, ts_par, ts_cells, ts_check,
#             ts_fix_cor, ts_simulate, ts_boxcox_lambda, ts_estimate, ts_summary,
#             ts_cat_summary, ts_save, ts_load, ts_calls, ts_split, ts_nocomment,
#             ts_sub_calls, ts_fmt, ts_model_read, ts_model_set, ts_no_iiv,
#             ts_model_from_fit, ts_engine_sim, ts_codes, ts_test_design, ts_bands,
#             ts_as_model, ts_num_list, ts_dose_times, ts_sample_times, ts_cohort_subjects,
#             ts_cohort_template, ts_trial_rows, ts_trial_sim, ts_trial_dataset,
#             ts_design_save, ts_design_load, ts_endpoint_subjects, ts_ep_binary,
#             ts_endpoint_cohorts, ts_endpoint_decide, ts_endpoint_power, ts_endpoint_save,
#             ts_endpoint_load, ts_read_trial, ts_ae_subjects, ts_ae_one, ts_ae_simulate,
#             ts_ae_rates, ts_ae_safety, ts_ae_with_efficacy, ts_ae_save, ts_ae_load,
#             ts_drop_lambda, ts_drop_lp, ts_drop_one, ts_drop_simulate, ts_drop_apply,
#             ts_drop_summary, ts_drop_retention, ts_drop_save, ts_drop_load, ts_enr_check,
#             ts_enr_sites, ts_enr_simulate, ts_enr_reps, ts_enr_summary, ts_enr_curves,
#             ts_enr_by_region, ts_enr_example, ts_enr_save, ts_enr_load, ts_script,
#             ts_cats_text, ts_parse_cats, ts_strata_keys, ts_example, ts_cov_ui,
#             ts_server, ts_ui, ts_model_ui, ts_model_logic, ts_same_block,
#             ts_model_script, ts_cohort_new, ts_design_ui, ts_design_logic,
#             ts_design_script, ts_varying, ts_endpoint_ui, ts_endpoint_logic,
#             ts_endpoint_script, ts_ae_new, ts_ae_ui, ts_ae_logic, ts_ae_script,
#             ts_drop_new, ts_drop_ui, ts_drop_logic, ts_drop_script, ts_enr_ui,
#             ts_enr_logic, ts_enr_script
###############################################################################################

#>>> QC whole file
# =============================================================================
# TRIAL SIMULATION (tab 12). Step 1: the COVARIATES of the simulated subjects, drawn from their joint distribution.
#   The picture: every continuous covariate is changed by a transformation into a normal variable (log for a weight,
#   logit between two limits for a value bounded on both sides, Box-Cox with an exponent lambda, or none). Together the
#   transformed covariates are one multivariate normal: means, SDs and correlations. The categorical covariates (SEX,
#   REGION ...) cut the population into STRATA; each stratum has its probability and may have its own means, SDs and
#   correlations (e.g. women lighter and smaller than men, with another weight-height correlation).
#   A subject = draw its categories (stratum), draw the normal values of its stratum, transform them back, redraw if a
#   value is outside its limits, round.
#   A SPEC (list, saved as json) holds it all; ts_estimate makes one from a dataset; ts_simulate draws the subjects;
#   ts_script writes the R script that does the same (QC).
# Functions ts_*: no Shiny needed (ts_ui / ts_server at the end are the app tab).
# =============================================================================
#>>> TS CORE (copied into the R script of every simulation)
TS_TRANS <- c("normal (none)" = "normal", "log (log-normal)" = "log", "logit between two limits" = "logit", "Box-Cox (exponent lambda)" = "boxcox")
`%ts_or%` <- function(a, b) if (is.null(a) || (length(a) == 1L && is.na(a))) b else a
# transformation of a continuous covariate (cv = its settings: trans, lambda, a, b) and back
ts_tr <- function(x, cv) switch(cv$trans, normal = x, log = log(x), logit = { a <- cv$a; b <- cv$b; log((x - a) / (b - x)) },
  boxcox = { l <- cv$lambda %ts_or% 1; if (abs(l) < 1e-8) log(x) else (x^l - 1) / l }, stop("unknown transformation ", cv$trans, call. = FALSE))
ts_itr <- function(z, cv) switch(cv$trans, normal = z, log = exp(z), logit = cv$a + (cv$b - cv$a) * stats::plogis(z),
  boxcox = { l <- cv$lambda %ts_or% 1; if (abs(l) < 1e-8) exp(z) else { u <- l * z + 1; ifelse(u > 0, u^(1 / l), NA_real_) } })
# where the transformation is defined (a value outside cannot be transformed)
ts_domain_ok <- function(x, cv) switch(cv$trans, normal = is.finite(x), log = is.finite(x) & x > 0, logit = is.finite(x) & x > cv$a & x < cv$b,
  boxcox = is.finite(x) & x > 0)
# the strata key of each row: "SEX=F|REGION=EU" (the categorical covariates that define strata, in their order); "(all)" when none
ts_key <- function(d, by) if (!length(by)) rep("(all)", nrow(d)) else do.call(paste, c(lapply(by, function(k) paste0(k, "=", d[[k]])), sep = "|"))
# the parameters of a stratum (its own, else those of "(all)"); cor as a matrix with the names of the continuous covariates
ts_par <- function(spec, key) { P <- spec$params; p <- P[[key]] %ts_or% P[["(all)"]]; if (is.null(p)) stop("no parameters for ", key, " and none for (all)", call. = FALSE)
  nm <- vapply(spec$conts, `[[`, "", "name"); m <- stats::setNames(as.numeric(unlist(p$mean))[seq_along(nm)], nm); s <- stats::setNames(as.numeric(unlist(p$sd))[seq_along(nm)], nm)
  R <- p$cor; R <- if (is.null(R) || !length(R)) diag(length(nm)) else if (is.matrix(R)) R else do.call(rbind, lapply(R, function(r) as.numeric(unlist(r))))
  R <- matrix(as.numeric(R), length(nm), dimnames = list(nm, nm)); list(mean = m, sd = s, cor = R) }
# the probability of every combination of the categorical covariates: the joint table if given, else the product of the margins
ts_cells <- function(spec) { C <- spec$cats; if (!length(C)) return(data.frame(.p = 1))
  if (!is.null(spec$joint) && length(spec$joint)) { J <- as.data.frame(spec$joint, stringsAsFactors = FALSE); J$.p <- as.numeric(J$prob); J$prob <- NULL
    for (k in vapply(C, `[[`, "", "name")) J[[k]] <- as.character(J[[k]]); return(J) }
  G <- expand.grid(lapply(stats::setNames(C, vapply(C, `[[`, "", "name")), function(c) as.character(unlist(c$levels))), stringsAsFactors = FALSE)
  pr <- lapply(C, function(c) stats::setNames(as.numeric(unlist(c$prob)), as.character(unlist(c$levels))))
  G$.p <- Reduce(`*`, lapply(seq_along(C), function(i) pr[[i]][G[[C[[i]]$name]]])); G }
# checks of a spec: probabilities, SDs, correlations (symmetric, between -1 and 1, positive definite), limits, lambda
ts_check <- function(spec) { e <- character(0)
  for (c in spec$cats) { p <- as.numeric(unlist(c$prob)); if (length(p) != length(unlist(c$levels))) e <- c(e, sprintf("%s: one probability per level", c$name))
    else if (any(!is.finite(p) | p < 0) || abs(sum(p) - 1) > 1e-6) e <- c(e, sprintf("%s: the probabilities must be >= 0 and add up to 1 (now %g)", c$name, sum(p))) }
  if (!is.null(spec$joint) && length(spec$joint)) { p <- as.numeric(spec$joint$prob); if (any(!is.finite(p) | p < 0) || abs(sum(p) - 1) > 1e-6) e <- c(e, sprintf("joint table: the probabilities must add up to 1 (now %g)", sum(p))) }
  for (c in spec$conts) { if (c$trans == "logit" && !(is.finite(c$a %ts_or% NA) && is.finite(c$b %ts_or% NA) && c$a < c$b)) e <- c(e, sprintf("%s: logit needs a lower limit below the upper limit", c$name))
    if (c$trans == "boxcox" && !is.finite(c$lambda %ts_or% NA)) e <- c(e, sprintf("%s: Box-Cox needs lambda", c$name))
    if (is.finite(c$min %ts_or% NA) && is.finite(c$max %ts_or% NA) && c$min >= c$max) e <- c(e, sprintf("%s: the minimum must be below the maximum", c$name)) }
  if (length(spec$conts)) for (k in names(spec$params)) { p <- tryCatch(ts_par(spec, k), error = function(x) NULL); if (is.null(p)) { e <- c(e, paste(k, ": parameters missing")); next }
    if (anyNA(p$mean) || any(!is.finite(p$sd) | p$sd <= 0)) e <- c(e, sprintf("%s: every covariate needs a mean and an SD > 0", k))
    R <- p$cor; if (anyNA(R) || max(abs(R - t(R))) > 1e-8 || any(abs(R) > 1 + 1e-8) || any(abs(diag(R) - 1) > 1e-8)) e <- c(e, sprintf("%s: the correlations must be symmetric, between -1 and 1, with 1 on the diagonal", k))
    else { ev <- min(eigen(R, symmetric = TRUE, only.values = TRUE)$values); if (ev <= 1e-10) e <- c(e, sprintf("%s: these correlations are impossible together (smallest eigenvalue %.3g); 'Make the correlations possible' fixes them", k, ev)) } }
  e }
# the nearest possible correlation matrix (eigenvalues below eps raised, then back to 1 on the diagonal)
ts_fix_cor <- function(R, eps = 1e-4) { e <- eigen((R + t(R)) / 2, symmetric = TRUE); M <- e$vectors %*% diag(pmax(e$values, eps)) %*% t(e$vectors); d <- sqrt(diag(M)); M <- M / outer(d, d); M <- (M + t(M)) / 2; diag(M) <- 1; dimnames(M) <- dimnames(R); M }
# draw n subjects. Each stratum: Z = mean + chol(Sigma) x N(0, 1); back-transformed; rows outside the limits (min, max) or
# outside the domain of the transformation are drawn again (at most `tries` times)
ts_simulate <- function(spec, n = spec$n %ts_or% 100, seed = spec$seed %ts_or% 1, tries = 200L) {
  e <- ts_check(spec); if (length(e)) stop(paste(e, collapse = "\n"), call. = FALSE)
  set.seed(seed); G <- ts_cells(spec); j <- sample.int(nrow(G), n, replace = TRUE, prob = G$.p)
  out <- data.frame(ID = seq_len(n)); for (k in setdiff(names(G), ".p")) out[[k]] <- G[[k]][j]
  CV <- spec$conts; nm <- vapply(CV, `[[`, "", "name"); if (!length(nm)) return(out)
  by <- unlist(spec$strata_by %ts_or% character(0)); key <- ts_key(out, by); X <- matrix(NA_real_, n, length(nm), dimnames = list(NULL, nm))
  for (s in unique(key)) { w <- which(key == s); p <- ts_par(spec, s); L <- chol(diag(p$sd, length(nm)) %*% p$cor %*% diag(p$sd, length(nm)))
    todo <- w; for (it in seq_len(tries)) { m <- length(todo); Z <- matrix(stats::rnorm(m * length(nm)), m) %*% L + rep(p$mean, each = m)
      Y <- vapply(seq_along(nm), function(i) ts_itr(Z[, i], CV[[i]]), numeric(m)); if (m == 1L) Y <- matrix(Y, 1L)
      ok <- rep(TRUE, m); for (i in seq_along(nm)) { y <- Y[, i]; ok <- ok & is.finite(y) & (y >= (CV[[i]]$min %ts_or% -Inf)) & (y <= (CV[[i]]$max %ts_or% Inf)) }
      X[todo[ok], ] <- Y[ok, , drop = FALSE]; todo <- todo[!ok]; if (!length(todo)) break }
    if (length(todo)) stop(sprintf("stratum %s: %d subject(s) still outside the limits after %d draws - the limits are too narrow for these means and SDs", s, length(todo), tries), call. = FALSE) }
  for (i in seq_along(nm)) { dg <- CV[[i]]$digits %ts_or% NA; out[[nm[i]]] <- if (is.finite(dg)) round(X[, i], dg) else X[, i] }
  out }
# Box-Cox lambda by maximum likelihood (normal on the transformed scale, with the Jacobian), between -3 and 3
ts_boxcox_lambda <- function(x) { x <- x[is.finite(x) & x > 0]; if (length(x) < 3) stop("Box-Cox needs at least 3 positive values", call. = FALSE); lx <- log(x); n <- length(x)
  ll <- function(l) { z <- if (abs(l) < 1e-8) lx else (x^l - 1) / l; -n / 2 * log(mean((z - mean(z))^2)) + (l - 1) * sum(lx) }
  stats::optimize(ll, c(-3, 3), maximum = TRUE, tol = 1e-6)$maximum }
# a spec from a dataset (one row per subject): probabilities of the categories (and of their combinations), transformation
# of each continuous covariate (Box-Cox lambda by maximum likelihood, logit limits given or the range widened by 5 %),
# means, SDs and correlations of the transformed values for every stratum and for all ("(all)")
ts_estimate <- function(d, cats = character(0), conts = character(0), trans = character(0), strata_by = character(0), joint = FALSE,
                        id = "", limits = list(), digits = integer(0), n = 1000L, seed = 1L) {
  miss <- setdiff(c(cats, conts, if (nzchar(id)) id), names(d)); if (length(miss)) stop("no column ", miss[1], call. = FALSE)
  opt <- function(v, k) if (!is.null(names(v)) && k %in% names(v)) v[[k]] else NULL          # the setting of covariate k, if given
  if (nzchar(id)) d <- d[!duplicated(d[[id]]), , drop = FALSE]                       # one row per subject (the first)
  C <- lapply(cats, function(k) { x <- as.character(d[[k]]); x <- x[!is.na(x) & nzchar(trimws(x))]; t <- table(x) / length(x)
    list(name = k, levels = names(t), prob = as.numeric(round(t, 6)) + c(rep(0, length(t) - 1L), 1 - sum(round(t, 6)))) })
  V <- lapply(conts, function(k) { x <- suppressWarnings(as.numeric(d[[k]])); tr <- opt(trans, k) %ts_or% (if (all(x[is.finite(x)] > 0)) "log" else "normal")
    cv <- list(name = k, trans = tr, lambda = NA, a = NA, b = NA, min = min(x, na.rm = TRUE), max = max(x, na.rm = TRUE),
               digits = if (!is.null(opt(digits, k))) opt(digits, k) else { v <- x[is.finite(x)]; dg <- 0; while (dg < 4 && any(abs(v * 10^dg - round(v * 10^dg)) > 1e-8)) dg <- dg + 1; dg })
    if (tr == "boxcox") cv$lambda <- signif(ts_boxcox_lambda(x), 4)
    if (tr == "logit") { lm <- opt(limits, k); r <- diff(range(x, na.rm = TRUE)); cv$a <- lm[1] %ts_or% (min(x, na.rm = TRUE) - 0.05 * r); cv$b <- lm[2] %ts_or% (max(x, na.rm = TRUE) + 0.05 * r) }
    cv })
  nm <- conts; Z <- if (length(nm)) vapply(seq_along(nm), function(i) { x <- suppressWarnings(as.numeric(d[[nm[i]]])); z <- rep(NA_real_, length(x)); ok <- ts_domain_ok(x, V[[i]]); z[ok] <- ts_tr(x[ok], V[[i]]); z }, numeric(nrow(d))) else NULL
  if (!is.null(Z)) { Z <- matrix(Z, nrow(d)); colnames(Z) <- nm }
  pars <- function(w) { if (!length(nm)) return(list(mean = list(), sd = list(), cor = list())); z <- Z[w, , drop = FALSE]
    if (nrow(z) < 3) stop("a stratum has fewer than 3 subjects: choose fewer strata", call. = FALSE)
    R <- if (length(nm) > 1) suppressWarnings(stats::cor(z, use = "pairwise.complete.obs")) else matrix(1, 1, 1); R[is.na(R)] <- 0; diag(R) <- 1
    if (min(eigen(R, symmetric = TRUE, only.values = TRUE)$values) <= 1e-10) R <- ts_fix_cor(R)
    list(mean = unname(signif(colMeans(z, na.rm = TRUE), 6)), sd = unname(signif(apply(z, 2, stats::sd, na.rm = TRUE), 6)), cor = unname(round(R, 4))) }
  P <- list("(all)" = pars(seq_len(nrow(d))))
  if (length(strata_by)) { key <- ts_key(d, strata_by); ok <- !Reduce(`|`, lapply(strata_by, function(k) is.na(d[[k]])))
    for (s in sort(unique(key[ok]))) P[[s]] <- pars(which(key == s)) }
  J <- NULL; if (joint && length(cats)) { k <- !Reduce(`|`, lapply(cats, function(c) is.na(d[[c]]))); t <- as.data.frame(table(d[k, cats, drop = FALSE]), stringsAsFactors = FALSE)
    t <- t[t$Freq > 0, , drop = FALSE]; t$prob <- round(t$Freq / sum(t$Freq), 6); t$prob[nrow(t)] <- 1 - sum(t$prob[-nrow(t)]); t$Freq <- NULL; rownames(t) <- NULL; J <- t }
  list(n = n, seed = seed, cats = C, joint = J, strata_by = strata_by, conts = V, params = P) }
# target vs simulated, per stratum and covariate: mean and SD of the transformed values; median, 5th and 95th percentiles
ts_summary <- function(sim, spec) { by <- unlist(spec$strata_by %ts_or% character(0)); key <- ts_key(sim, by); CV <- spec$conts; out <- list()
  for (s in c("(all)", if (length(by)) sort(unique(key)))) { w <- if (s == "(all)") seq_len(nrow(sim)) else which(key == s); if (!length(w)) next
    p <- if (s == "(all)" && length(by)) NULL else ts_par(spec, s)
    for (i in seq_along(CV)) { x <- sim[[CV[[i]]$name]][w]; dok <- ts_domain_ok(x, CV[[i]]); z <- ts_tr(x[dok], CV[[i]])   # a value rounded onto a logit limit cannot be transformed
      out[[length(out) + 1L]] <- data.frame(Stratum = s, Covariate = CV[[i]]$name, N = length(w), Transformation = CV[[i]]$trans,
        `Target mean (transformed)` = if (is.null(p)) NA else unname(p$mean[i]), `Simulated mean` = mean(z), `Target SD` = if (is.null(p)) NA else unname(p$sd[i]), `Simulated SD` = stats::sd(z),
        Median = stats::median(x), P5 = unname(stats::quantile(x, 0.05)), P95 = unname(stats::quantile(x, 0.95)), Min = min(x), Max = max(x),
        `On a limit after rounding` = sum(!dok), check.names = FALSE, stringsAsFactors = FALSE) } }
  r <- do.call(rbind, out); rownames(r) <- NULL; r }
ts_cat_summary <- function(sim, spec) { G <- ts_cells(spec); k <- setdiff(names(G), ".p"); if (!length(k)) return(NULL)
  got <- table(do.call(paste, c(lapply(k, function(c) sim[[c]]), sep = " | "))) / nrow(sim); lab <- do.call(paste, c(lapply(k, function(c) G[[c]]), sep = " | "))
  data.frame(Combination = lab, Target = G$.p, Simulated = as.numeric(got[lab] %ts_or% 0), check.names = FALSE, stringsAsFactors = FALSE) }
# a spec as json and back (matrices as rows)
ts_save <- function(spec, f) { dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  for (k in names(spec$params)) spec$params[[k]]$cor <- lapply(seq_len(nrow(as.matrix(spec$params[[k]]$cor))), function(i) as.matrix(spec$params[[k]]$cor)[i, ])
  writeLines(jsonlite::toJSON(spec, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null", na = "null"), f, useBytes = TRUE); f }
ts_load <- function(f) { s <- jsonlite::fromJSON(f, simplifyVector = FALSE); num <- function(x) as.numeric(unlist(lapply(x, function(v) v %ts_or% NA)))
  s$cats <- lapply(s$cats, function(c) list(name = c$name, levels = as.character(unlist(c$levels)), prob = num(c$prob)))
  s$conts <- lapply(s$conts, function(c) { for (k in c("lambda", "a", "b", "min", "max", "digits")) c[[k]] <- c[[k]] %ts_or% NA; c[c("lambda", "a", "b", "min", "max", "digits")] <- lapply(c[c("lambda", "a", "b", "min", "max", "digits")], as.numeric); c })
  s$strata_by <- as.character(unlist(s$strata_by)); if (!is.null(s$joint) && length(s$joint)) s$joint <- do.call(rbind, lapply(s$joint, as.data.frame, stringsAsFactors = FALSE)) else s$joint <- NULL
  for (k in names(s$params)) { p <- s$params[[k]]; s$params[[k]] <- list(mean = num(p$mean), sd = num(p$sd), cor = if (length(p$cor)) do.call(rbind, lapply(p$cor, num)) else matrix(numeric(0), 0, 0)) }
  s$n <- as.integer(s$n); s$seed <- as.integer(s$seed); s }
# ---- STEP 2: the MODEL used for the simulation ------------------------------------------------------------------
# The model is PML (the language of Phoenix NLME / RsNLME): from a finished fit (its final estimates), from a model of the
# project or of the Library (its values), or drawn in the Model builder. ts_model_read finds in it what the simulation
# needs: fixed effects, the omega matrix (between-subject AND inter-occasion etas: same() = one eta per occasion with the
# variance of the first), residual error SDs, covariates, dose points, responses. ts_model_set writes new values into
# it. The NLME engine simulates it (ts_engine_sim): exact for every model the engine fits (ODEs, closed forms, reset,
# procedures, categorical, count, time-to-event, Markov responses).
# the inside of every kw( ... ) of a text (balanced parentheses), with its position
ts_calls <- function(txt, kw) { out <- list(); rx <- sprintf("(?<![A-Za-z0-9_])%s\\s*\\(", kw); m <- gregexpr(rx, txt, perl = TRUE)[[1]]
  if (m[1] < 0) return(out); ch <- strsplit(txt, "")[[1]]
  for (k in seq_along(m)) { a <- m[k] + attr(m, "match.length")[k]; d <- 1L; j <- a
    while (j <= length(ch) && d > 0L) { if (ch[j] == "(") d <- d + 1L else if (ch[j] == ")") d <- d - 1L; j <- j + 1L }
    out[[length(out) + 1L]] <- list(from = a, to = j - 2L, inner = if (j - 2L >= a) paste(ch[a:(j - 2L)], collapse = "") else "") }
  out }
# split on the commas outside parentheses
ts_split <- function(s) { ch <- strsplit(s, "")[[1]]; out <- character(0); cu <- character(0); d <- 0L
  for (c1 in ch) { if (c1 %in% c("(", "{")) d <- d + 1L; if (c1 %in% c(")", "}")) d <- d - 1L
    if (c1 == "," && d == 0L) { out <- c(out, paste(cu, collapse = "")); cu <- character(0) } else cu <- c(cu, c1) }
  trimws(c(out, paste(cu, collapse = ""))) }
ts_nocomment <- function(pml) paste(sub("(#|//).*$", "", pml), collapse = "\n")
# replace the inside of every kw(...) by fun(inside)
ts_sub_calls <- function(txt, kw, fun) { cl <- ts_calls(txt, kw); if (!length(cl)) return(txt)
  for (c0 in rev(cl)) txt <- paste0(substr(txt, 1L, c0$from - 1L), fun(c0$inner), substr(txt, c0$to + 1L, nchar(txt))); txt }
ts_fmt <- function(v) format(signif(v, 7), scientific = FALSE, trim = TRUE, drop0trailing = TRUE)
ts_model_read <- function(pml) { x <- ts_nocomment(pml); num <- function(s) suppressWarnings(as.numeric(trimws(s)))
  # fixed effects: name(freeze) = c(lower, value, upper) or name = value
  fx <- do.call(rbind, lapply(unlist(lapply(ts_calls(x, "fixef"), function(c0) ts_split(c0$inner))), function(q) { if (!grepl("=", q)) return(NULL)
    lhs <- trimws(sub("=.*$", "", q)); rhs <- trimws(sub("^[^=]*=", "", q)); nm <- trimws(sub("\\(.*$", "", lhs))
    v <- if (grepl("^c\\s*\\(", rhs)) { p <- ts_split(sub("^c\\s*\\((.*)\\)\\s*$", "\\1", rhs)); c(num(p[1]), num(if (length(p) >= 2) p[2] else p[1]), num(if (length(p) >= 3) p[3] else NA)) }
         else c(NA, num(rhs), NA)
    data.frame(name = nm, value = v[2], lower = v[1], upper = v[3], freeze = grepl("freeze", lhs), stringsAsFactors = FALSE) }))
  if (is.null(fx)) fx <- data.frame(name = character(0), value = numeric(0), lower = numeric(0), upper = numeric(0), freeze = logical(0))
  # random effects: diag(...) = c(...), block(...) = c(lower triangle by row), same(...) = the variance of the item before
  it <- list(); for (c0 in ts_calls(x, "ranef")) for (q in ts_split(c0$inner)) { lhs <- trimws(sub("=.*$", "", q))
    ty <- sub("\\s*\\(.*$", "", lhs); nm <- trimws(ts_split(sub("^[a-z]+\\s*\\(([^)]*)\\).*$", "\\1", lhs)))
    if (ty == "same") { it[[length(it) + 1L]] <- list(type = "same", names = nm, values = numeric(0), freeze = FALSE); next }
    if (!ty %in% c("diag", "block")) { ty <- "diag"; nm <- trimws(sub("\\(.*$", "", lhs)) }
    rhs <- trimws(sub("^[^=]*=", "", q)); v <- num(ts_split(sub("^c\\s*\\((.*)\\)\\s*$", "\\1", rhs)))
    it[[length(it) + 1L]] <- list(type = ty, names = nm, values = v, freeze = grepl("freeze", sub("^[a-z]+\\s*\\([^)]*\\)", "", lhs))) }
  en <- unique(unlist(lapply(it, `[[`, "names"))); O <- matrix(0, length(en), length(en), dimnames = list(en, en)); same_of <- stats::setNames(character(0), character(0)); prev <- NULL
  for (z in it) { k <- length(z$names)
    if (z$type == "diag") for (i in seq_len(k)) O[z$names[i], z$names[i]] <- z$values[i]
    else if (z$type == "block") { p <- 0L; for (i in seq_len(k)) for (j in seq_len(i)) { p <- p + 1L; O[z$names[i], z$names[j]] <- O[z$names[j], z$names[i]] <- z$values[p] } }
    else if (!is.null(prev) && length(prev$names) == k) { for (i in seq_len(k)) for (j in seq_len(k)) O[z$names[i], z$names[j]] <- O[prev$names[i], prev$names[j]]; same_of[z$names] <- prev$names }
    if (z$type != "same") prev <- z }
  # residual error SDs: error(name(freeze) = value)
  sg <- do.call(rbind, lapply(unlist(lapply(ts_calls(x, "error"), function(c0) ts_split(c0$inner))), function(q) { if (!grepl("=", q)) return(NULL)
    lhs <- trimws(sub("=.*$", "", q)); data.frame(name = trimws(sub("\\(.*$", "", lhs)), value = num(sub("^[^=]*=", "", q)), freeze = grepl("freeze", lhs), stringsAsFactors = FALSE) }))
  if (is.null(sg)) sg <- data.frame(name = character(0), value = numeric(0), freeze = logical(0))
  # covariates (categorical: X()), dose points, responses
  cv <- unlist(lapply(c("covariate", "fcovariate", "interpolate"), function(k) unlist(lapply(ts_calls(x, k), function(c0) ts_split(c0$inner)))))
  cv <- cv[nzchar(cv)]; cvn <- trimws(gsub("[()*]", "", cv)); covs <- data.frame(name = cvn, categorical = grepl("\\(\\s*\\)", cv), stringsAsFactors = FALSE)[!duplicated(cvn), , drop = FALSE]
  dp <- unlist(lapply(c("dosepoint", "dosepoint2"), function(k) vapply(ts_calls(x, k), function(c0) trimws(ts_split(c0$inner)[1]), "")))
  dur <- unlist(lapply(c("dosepoint", "dosepoint2"), function(k) vapply(ts_calls(x, k), function(c0) { p <- ts_split(c0$inner); d <- grep("^duration\\s*=", p, value = TRUE)[1]
    if (is.na(d)) "" else gsub("[() ]", "", sub("^duration\\s*=", "", d)) }, "")))
  ob <- do.call(rbind, lapply(ts_calls(x, "observe"), function(c0) { p <- ts_split(c0$inner)[1]; o <- trimws(sub("=.*$", "", p)); e <- trimws(sub("^[^=]*=", "", p))
    pr <- regmatches(e, regexpr("^\\(?\\s*[A-Za-z_][A-Za-z0-9_]*", e)); pr <- gsub("[( ]", "", pr)
    data.frame(name = o, pred = if (length(pr) && !grepl("^[A-Za-z_][A-Za-z0-9_]*\\s*\\(", sub("^\\(\\s*", "", e))) pr else NA_character_, kind = "continuous", stringsAsFactors = FALSE) }))
  for (k in c("multi", "LL", "count", "ordinal", "event")) for (c0 in ts_calls(x, k)) ob <- rbind(ob, data.frame(name = trimws(ts_split(c0$inner)[1]), pred = NA_character_, kind = k, stringsAsFactors = FALSE))
  if (is.null(ob)) ob <- data.frame(name = character(0), pred = character(0), kind = character(0))
  # occasion covariates: (OCC == k) * nXIOVk
  occ <- unique(sub("^\\(\\s*([A-Za-z_][A-Za-z0-9_]*)\\s*==.*$", "\\1", regmatches(x, gregexpr("\\(\\s*[A-Za-z_][A-Za-z0-9_]*\\s*==\\s*[0-9]+\\s*\\)\\s*\\*\\s*n[A-Za-z0-9_]*", x))[[1]]))
  list(fixef = fx, omega = O, same = same_of, sigma = sg, covs = covs, doses = unique(dp), dur = stats::setNames(dur, dp)[!duplicated(dp)], obs = ob, occ = occ) }
# write values into the PML: fixef = named values, omega = matrix (named etas; same() items untouched: they follow the
# item before), sigma = named residual SDs. Bounds, freeze and comments are kept.
ts_model_set <- function(pml, fixef = NULL, omega = NULL, sigma = NULL) {
  x <- paste(pml, collapse = "\n"); rx <- function(n) gsub("([.])", "\\\\\\1", n)
  if (length(fixef)) x <- ts_sub_calls(x, "fixef", function(s) { for (n in names(fixef)) { v <- ts_fmt(fixef[[n]])
      s <- sub(sprintf("((?<![A-Za-z0-9_])%s\\s*(\\(\\s*freeze\\s*\\))?\\s*=\\s*c\\(\\s*[^,()]*,\\s*)[^,()]*", rx(n)), paste0("\\1", v), s, perl = TRUE)
      s <- sub(sprintf("((?<![A-Za-z0-9_])%s\\s*(\\(\\s*freeze\\s*\\))?\\s*=\\s*)(-?[0-9.]+([eE][-+]?[0-9]+)?)(?=\\s*(,|$|\\n))", rx(n)), paste0("\\1", v), s, perl = TRUE) }; s })
  if (length(sigma)) x <- ts_sub_calls(x, "error", function(s) { for (n in names(sigma))
      s <- sub(sprintf("((?<![A-Za-z0-9_])%s\\s*(\\(\\s*freeze\\s*\\))?\\s*=\\s*)(-?[0-9.]+([eE][-+]?[0-9]+)?)", rx(n)), paste0("\\1", ts_fmt(sigma[[n]])), s, perl = TRUE); s })
  if (!is.null(omega) && length(omega)) x <- ts_sub_calls(x, "ranef", function(s) { q <- ts_split(s)
      q <- vapply(q, function(z) { lhs <- trimws(sub("=.*$", "", z)); ty <- sub("\\s*\\(.*$", "", lhs); if (!ty %in% c("diag", "block")) return(z)
        nm <- trimws(ts_split(sub("^[a-z]+\\s*\\(([^)]*)\\).*$", "\\1", lhs))); if (!all(nm %in% rownames(omega))) return(z)
        v <- if (ty == "diag") diag(omega)[nm] else unlist(lapply(seq_along(nm), function(i) omega[nm[i], nm[seq_len(i)]]))
        paste0(lhs, " = c(", paste(vapply(v, ts_fmt, ""), collapse = ", "), ")") }, "")
      paste(q, collapse = ", ") })
  strsplit(x, "\n", fixed = TRUE)[[1]] }
# no between-subject variability: every variance x 1e-8 (each simulated subject = the typical subject of its covariates)
ts_no_iiv <- function(pml) { m <- ts_model_read(pml); if (!length(m$omega)) return(pml); ts_model_set(pml, omega = m$omega * 1e-8) }
# the model of a FINISHED FIT with its final estimates (theta.csv: fixed effects and residual SDs; omega.csv: the matrix)
ts_model_from_fit <- function(fit_dir) {
  mf <- file.path(fit_dir, "fitted_model.mmdl"); L <- if (file.exists(mf)) readLines(mf, warn = FALSE) else readLines(file.path(fit_dir, "test.mdl"), warn = FALSE)
  a <- which(trimws(L) == "##MODEL")[1]; if (!is.na(a)) { b <- grep("^##", L); b <- b[b > a][1]; L <- L[(a + 1L):(if (is.na(b)) length(L) else b - 1L)] }
  L <- L[!grepl("^\\s*secondary\\s*\\(", L)]; m <- ts_model_read(L)
  th <- utils::read.csv(file.path(fit_dir, "theta.csv"), check.names = FALSE, stringsAsFactors = FALSE); v <- stats::setNames(suppressWarnings(as.numeric(th$Estimate)), th$Parameter)
  O <- NULL; om <- tryCatch(utils::read.csv(file.path(fit_dir, "omega.csv"), check.names = FALSE, colClasses = "character"), error = function(e) NULL)
  if (!is.null(om)) { et <- setdiff(names(om), c("Scenario", "Label")); i0 <- which(om$Label == "Omega")[1]
    if (!is.na(i0) && length(et)) { B <- om[seq(i0 + 1L, length.out = length(et)), , drop = FALSE]; O <- m$omega
      for (r in seq_len(nrow(B))) if (B$Label[r] %in% rownames(O)) for (c0 in intersect(et, colnames(O))) O[B$Label[r], c0] <- suppressWarnings(as.numeric(B[[c0]][r])) } }
  ts_model_set(L, fixef = v[intersect(names(v), m$fixef$name)], omega = O, sigma = v[intersect(names(v), m$sigma$name)]) }
# simulate a PML model with the NLME engine on a design (data.frame with the columns of `map`, one row per dose / record).
# map: named vector model name -> design column (id, time, dose points, covariates, responses). Every subject needs at
# least one observation record (else the engine draws no random effects). times: output times; vars: the outputs
# (predictions and responses). Returns data.frame(ID, time, <vars>), every subject x every output time.
ts_engine_sim <- function(pml, design, map, times, vars, wd, seed = 1L) {
  dir.create(wd, recursive = TRUE, showWarnings = FALSE); wd <- normalizePath(wd, winslash = "/"); old <- list.files(wd, full.names = TRUE); unlink(old, recursive = TRUE)
  utils::write.csv(design, file.path(wd, "design.csv"), row.names = FALSE, quote = FALSE, na = ".")
  p <- pml; p[1] <- sub("^\\s*[A-Za-z_][A-Za-z0-9_]*\\s*\\(", "test(", p[1])
  meth <- if (length(ts_calls(ts_nocomment(p), "ranef"))) "FOCE-ELS" else "Naive-Pooled"
  L <- c("##DATA design.csv", "", paste0("##MAP  ", paste(paste0(names(map), "=", map), collapse = " ")), "", "##MODEL", p, "",
         "##TABLES", sprintf('simtbl(file="sim_out.csv", time(%s), %s)', paste(ts_fmt(sort(unique(times))), collapse = ", "), paste(vars, collapse = ", ")), "",
         "##ESTARGS", sprintf("sort=FALSE method=%s numIterations=0 stdErr=None", meth), "", "##SIMARGS", sprintf("numReplicates=1 seed=%d sort=FALSE", as.integer(seed)), "")
  mf <- file.path(wd, "simulation.mmdl"); writeLines(L, mf); hj <- file.path(wd, "host.json")
  writeLines(c("{", '  "profile_name": "local",', '  "hostname": "localhost",', sprintf('  "os": "%s",', if (.Platform$OS.type == "windows") "Windows" else "Linux"),
               '  "parallel_mode": "None",', '  "cores_number": "1"', "}"), hj)
  owd <- setwd(wd); on.exit(setwd(owd), add = TRUE)
  utils::capture.output(suppressMessages(try(Certara.RsNLME::run_metamodel(mf, nlme_hostPath = hj), silent = TRUE))); setwd(owd)
  f <- list.files(wd, "^sim_out\\.csv$", recursive = TRUE, full.names = TRUE)[1]
  if (is.na(f) || file.size(f) < 50) { ef <- list.files(wd, "^err[0-9]*\\.txt$|compilelog\\.txt$", recursive = TRUE, full.names = TRUE)
    msg <- unique(unlist(lapply(ef, readLines, warn = FALSE))); stop(paste(c("the engine gave no simulation:", utils::head(msg[nzchar(msg)], 5)), collapse = "\n"), call. = FALSE) }
  S <- utils::read.csv(f, check.names = FALSE); nm <- names(S)
  ic <- rev(grep("^id[0-9]", nm, value = TRUE)); ic <- ic[vapply(ic, function(c0) length(unique(S[[c0]])) > 1, TRUE)][1]; if (is.na(ic)) ic <- grep("^id", nm, value = TRUE)[1]
  out <- data.frame(ID = S[[ic]], time = as.numeric(S$time)); for (v in vars) out[[v]] <- suppressWarnings(as.numeric(S[[v]]))
  out <- out[order(out$ID, out$time), , drop = FALSE]; out <- out[!duplicated(out[, c("ID", "time")], fromLast = TRUE), , drop = FALSE]; rownames(out) <- NULL
  attr(out, "files") <- c(mf, file.path(wd, "design.csv")); out }
# categorical codes: "M = 0, F = 1" -> c(M = "0", F = "1")
ts_codes <- function(txt) { p <- trimws(strsplit(txt %ts_or% "", ",")[[1]]); p <- p[grepl("=", p, fixed = TRUE)]; stats::setNames(trimws(sub("^[^=]*=", "", p)), trimws(sub("=.*$", "", p))) }
# a TEST design: every subject of `subj` (the simulated covariates of step 1) gets one regimen (amt every tau, n doses
# into dose point dose_to, infusion duration dur when the model reads it) and one observation record (tau / 2).
# covmap: model covariate -> list(col = column of subj or "", value = fixed value, codes = "M = 0, F = 1"); occasion
# covariates: the dose number (each dose starts a new occasion) or 1.
ts_test_design <- function(model, subj, amt, tau, n, dose_to, dur = 0, covmap = list(), occ_per_dose = TRUE) {
  m <- if (is.list(model) && !is.null(model$fixef)) model else ts_model_read(model)
  if (!dose_to %in% m$doses) stop("dose point ", dose_to, " is not in the model (", paste(m$doses, collapse = ", "), ")", call. = FALSE)
  N <- nrow(subj); tt <- (seq_len(n) - 1) * tau; nr <- length(tt) + 1L
  D <- data.frame(ID = rep(seq_len(N), each = nr), TIME = rep(c(tt, tau / 2), N), stringsAsFactors = FALSE)
  isobs <- rep(c(rep(FALSE, length(tt)), TRUE), N); D$AMT <- ifelse(isobs, NA, amt)
  ob <- m$obs$name[m$obs$kind == "continuous"][1]; if (is.na(ob)) ob <- m$obs$name[1]
  D$DV <- ifelse(isobs, 1, NA); D$MDV <- as.integer(!isobs)
  map <- c(id = "ID", time = "TIME"); map[dose_to] <- "AMT"; map[ob] <- "DV"; map["MDV"] <- "MDV"
  ds <- m$dur[[dose_to]] %ts_or% ""; if (nzchar(ds) && ds %in% m$covs$name) { D$DUR <- ifelse(isobs, NA, dur); map[ds] <- "DUR" }
  ndose <- rep(c(seq_along(tt), length(tt)), N)
  for (k in setdiff(m$covs$name, c(ds, names(map)))) { cm <- covmap[[k]] %ts_or% list(); col <- cm$col %ts_or% ""
    if (k %in% m$occ) { v <- if (isTRUE(occ_per_dose)) ndose else rep(1L, nrow(D)) }
    else if (nzchar(col)) { if (!col %in% names(subj)) stop("covariate ", k, ": no column ", col, " in the simulated subjects", call. = FALSE); v <- subj[[col]][D$ID]
      cd <- ts_codes(cm$codes %ts_or% ""); if (length(cd)) { u <- setdiff(unique(as.character(v)), names(cd)); if (length(u)) stop("covariate ", k, ": no code for ", paste(u, collapse = ", "), call. = FALSE); v <- unname(cd[as.character(v)]) } }
    else if (!is.null(cm$value) && nzchar(as.character(cm$value))) v <- rep(cm$value, nrow(D))
    else stop("covariate ", k, " of the model: choose a simulated covariate or give a value", call. = FALSE)
    D[[k]] <- v; map[k] <- k }
  for (k in setdiff(m$doses, names(map))) { cn <- paste0("AMT_", k); D[[cn]] <- NA; map[k] <- cn }      # the other dose points: no dose
  o <- order(D$ID, D$TIME, !is.na(D$AMT)); D <- D[o, , drop = FALSE]; rownames(D) <- NULL                # by subject and time (a sample before a dose at the same time)
  list(design = D, map = map, obs = ob) }
# percentiles by time of every output
ts_bands <- function(S, vars, probs = c(0.05, 0.5, 0.95)) do.call(rbind, lapply(vars, function(v) { q <- stats::aggregate(S[[v]], list(time = S$time), function(z) stats::quantile(z, probs, na.rm = TRUE, names = FALSE))
  data.frame(output = v, time = q$time, p05 = q$x[, 1], median = q$x[, 2], p95 = q$x[, 3]) }))
# ---- STEP 3: the TRIAL DESIGN ------------------------------------------------------------------------------------
# A design = cohorts (arms). Each cohort: its name, its number of subjects, who may enter it (an R condition on the
# covariates, e.g. AGE >= 65; blank = everybody), its doses and its sampling times - or its own TEMPLATE (the rows of one
# subject, typed or uploaded, used as they are: e.g. a fake dose and a time written twice for a plasma-urine reset).
# Doses: one row per dosing line: amount (a number or an R expression of the covariates: 2 * WT, ifelse(WT > 70, 100, 75)),
# dose point, first time, interval, number of doses, infusion duration (0 = bolus).
# Sampling: times (absolute) and/or "times after some doses": "1, 7: 0.5, 1, 2, 4" = 0.5 to 4 h after doses 1 and 7.
# Occasions (IOV): a new occasion at each dose, at given times, or none.
# design = list(cohorts = list(list(name, n, who, doses = data.frame(amt, dose_to, start, tau, ndose, dur), times, after,
#               template = NULL or data.frame)), occ = "dose" | "times" | "none", occ_times = "0, 168", reps, seed)
ts_as_model <- function(x) if (is.list(x) && !is.null(x$fixef)) x else ts_model_read(x)     # a model read, or its PML lines
ts_num_list <- function(txt) { v <- trimws(unlist(strsplit(txt %ts_or% "", "[,;[:space:]]+"))); v <- v[nzchar(v)]
  x <- suppressWarnings(as.numeric(v)); if (anyNA(x)) stop("not a number: ", paste(v[is.na(x)], collapse = ", "), call. = FALSE); x }
# the dose records of one cohort: data.frame(time, dose_to, amt_expr, dur, dose number)
ts_dose_times <- function(doses) { if (is.null(doses) || !nrow(doses)) return(data.frame(time = numeric(0), dose_to = character(0), amt = character(0), dur = numeric(0), k = integer(0)))
  r <- do.call(rbind, lapply(seq_len(nrow(doses)), function(i) { d <- doses[i, ]; n <- as.integer(d$ndose %ts_or% 1); if (!is.finite(n) || n < 1) stop("dose line ", i, ": number of doses >= 1", call. = FALSE)
    tau <- as.numeric(d$tau %ts_or% 0); if (n > 1 && (!is.finite(tau) || tau <= 0)) stop("dose line ", i, ": an interval > 0 for repeated doses", call. = FALSE)
    data.frame(time = as.numeric(d$start %ts_or% 0) + (seq_len(n) - 1) * (if (n > 1) tau else 0), dose_to = as.character(d$dose_to), amt = as.character(d$amt), dur = as.numeric(d$dur %ts_or% 0) %ts_or% 0, stringsAsFactors = FALSE) }))
  r <- r[order(r$time), , drop = FALSE]; r$k <- seq_len(nrow(r)); rownames(r) <- NULL; r }
# the sampling times of one cohort (sorted, unique): absolute times + times after the doses named
ts_sample_times <- function(times, after, dt) { s <- ts_num_list(times)
  for (ln in trimws(strsplit(after %ts_or% "", "\n")[[1]])) { if (!nzchar(ln)) next; if (!grepl(":", ln, fixed = TRUE)) stop("times after doses: 'dose numbers: times', e.g. 1, 7: 0.5, 1, 2", call. = FALSE)
    k <- ts_num_list(sub(":.*$", "", ln)); w <- ts_num_list(sub("^[^:]*:", "", ln)); miss <- setdiff(k, dt$k); if (length(miss)) stop("there is no dose number ", paste(miss, collapse = ", "), call. = FALSE)
    s <- c(s, as.vector(outer(w, dt$time[match(k, dt$k)], `+`))) }
  sort(unique(signif(s, 10))) }
# the subjects of a cohort: drawn from the covariate specification of step 1 (seed per cohort), kept if they meet `who`
ts_cohort_subjects <- function(spec, n, who = "", seed = 1L) { if (is.null(spec)) return(data.frame(ID = seq_len(n)))
  got <- NULL; k <- 0L; m <- max(n, 50L)
  while (is.null(got) || nrow(got) < n) { k <- k + 1L; if (k > 8L) stop("only ", if (is.null(got)) 0 else nrow(got), " of the subjects drawn meet '", who, "': check the condition (or the covariates of step 1)", call. = FALSE)
    s <- ts_simulate(modifyList(spec, list(n = as.integer(m))), seed = seed * 1000L + k)
    if (nzchar(trimws(who %ts_or% ""))) { ok <- tryCatch(eval(parse(text = who), s, baseenv()), error = function(e) stop("who may enter: ", conditionMessage(e), call. = FALSE))
      if (!is.logical(ok) || length(ok) != nrow(s)) stop("who may enter: a condition (TRUE / FALSE per subject), e.g. AGE >= 65", call. = FALSE); s <- s[ok %in% TRUE, , drop = FALSE] }
    got <- rbind(got, s); m <- min(4L * m, 200000L) }                               # at most 8 draws, at most 200,000 subjects each
  got <- got[seq_len(n), , drop = FALSE]; got$ID <- seq_len(n); rownames(got) <- NULL; got }
# the rows of ONE subject built from the fields of a cohort (amounts still as expressions): the TEMPLATE shown and editable
ts_cohort_template <- function(co, model) { m <- ts_as_model(model)
  dt <- ts_dose_times(co$doses); bad <- setdiff(dt$dose_to, m$doses); if (length(bad)) stop("cohort ", co$name, ": dose point ", bad[1], " is not in the model (", paste(m$doses, collapse = ", "), ")", call. = FALSE)
  st <- ts_sample_times(co$times, co$after, dt); obs <- m$obs$name; if (!length(obs)) stop("the model has no response", call. = FALSE)
  if (!length(st)) stop("cohort ", co$name, ": no sampling time", call. = FALSE)
  D <- data.frame(TIME = c(dt$time, st), stringsAsFactors = FALSE)
  for (d in m$doses) D[[d]] <- c(ifelse(dt$dose_to == d, dt$amt, NA), rep(NA, length(st)))
  ds <- unique(unname(m$dur[m$dur != "" & m$dur %in% m$covs$name])); for (v in ds) D[[v]] <- c(ifelse(m$dur[dt$dose_to] == v, dt$dur, NA), rep(NA, length(st)))
  for (o in obs) D[[o]] <- c(rep(NA, nrow(dt)), rep(1, length(st)))
  D <- D[order(D$TIME, is.na(D[[obs[1]]])), , drop = FALSE]; rownames(D) <- NULL; D }
# every row of the trial: the subjects of each cohort x the template of the cohort; amounts evaluated with the covariates of
# each subject; covariates of the model from the subjects (covmap of step 2); occasions; MDV. Returns list(data, map)
ts_trial_rows <- function(design, spec, model, covmap = list()) { m <- ts_as_model(model)
  out <- list(); id0 <- 0L; obs <- m$obs$name
  for (ci in seq_along(design$cohorts)) { co <- design$cohorts[[ci]]; n <- as.integer(co$n %ts_or% 0); if (n < 1) next
    S <- ts_cohort_subjects(spec, n, co$who %ts_or% "", (design$seed %ts_or% 1L) + ci)
    T0 <- if (!is.null(co$template) && length(co$template) && nrow(as.data.frame(co$template))) as.data.frame(co$template, stringsAsFactors = FALSE) else ts_cohort_template(co, m)
    if (!"TIME" %in% names(T0)) stop("cohort ", co$name, ": the template needs a TIME column", call. = FALSE)
    miss <- setdiff(c(m$doses, obs[1]), names(T0)); if (length(miss)) stop("cohort ", co$name, ": the template has no column ", paste(miss, collapse = ", "), " (the dose points and responses of the model)", call. = FALSE)
    D <- T0[rep(seq_len(nrow(T0)), n), , drop = FALSE]; sid <- rep(seq_len(n), each = nrow(T0)); D$ID <- id0 + sid; D$COHORT <- co$name
    for (d in intersect(m$doses, names(D))) { a <- as.character(D[[d]]); w <- which(!is.na(a) & nzchar(a) & a != ".")
      if (length(w)) { v <- vapply(w, function(i) { x <- tryCatch(eval(parse(text = a[i]), S[sid[i], , drop = FALSE], baseenv()), error = function(e) stop("cohort ", co$name, ": amount '", a[i], "': ", conditionMessage(e), call. = FALSE))
          if (!is.numeric(x) || length(x) != 1L || !is.finite(x)) stop("cohort ", co$name, ": amount '", a[i], "' is not one number", call. = FALSE); x }, 0)
        D[[d]] <- NA_real_; D[[d]][w] <- v } else D[[d]] <- NA_real_ }
    # occasions: per subject, the number of occasion starts at or before the time of the row
    for (oc in intersect(m$occ, m$covs$name)) { if (oc %in% names(T0)) next
      st <- if (identical(design$occ, "times")) ts_num_list(design$occ_times) else if (identical(design$occ, "dose")) sort(unique(T0$TIME[Reduce(`|`, lapply(intersect(m$doses, names(T0)), function(d) !is.na(T0[[d]]) & nzchar(as.character(T0[[d]])) & as.character(T0[[d]]) != "."))])) else numeric(0)
      D[[oc]] <- if (length(st)) pmax(1L, findInterval(D$TIME, st)) else 1L }
    dcv <- unique(unname(m$dur[nzchar(m$dur)])); for (k in setdiff(dcv, names(D))) D[[k]] <- NA          # infusion duration: none in this template
    for (k in setdiff(m$covs$name, c(names(D), m$occ, dcv))) { cm <- covmap[[k]] %ts_or% list(); col <- cm$col %ts_or% ""
      if (nzchar(col)) { if (!col %in% names(S)) stop("covariate ", k, ": no column ", col, " in the simulated subjects", call. = FALSE); v <- S[[col]][sid]
        cd <- ts_codes(cm$codes %ts_or% ""); if (length(cd)) { u <- setdiff(unique(as.character(v)), names(cd)); if (length(u)) stop("covariate ", k, ": no code for ", paste(u, collapse = ", "), call. = FALSE); v <- unname(cd[as.character(v)]) } }
      else if (!is.null(cm$value) && nzchar(as.character(cm$value))) v <- rep(cm$value, nrow(D))
      else stop("covariate ", k, " of the model: choose a simulated covariate or give a value (step 2, panel C)", call. = FALSE)
      D[[k]] <- v }
    keep <- setdiff(names(S), c("ID", names(D))); for (k in keep) D[[k]] <- S[[k]][sid]           # every simulated covariate goes along
    out[[length(out) + 1L]] <- D; id0 <- id0 + n }
  if (!length(out)) stop("no subject in the design", call. = FALSE)
  nm <- unique(unlist(lapply(out, names))); out <- lapply(out, function(d) { for (k in setdiff(nm, names(d))) d[[k]] <- NA; d[, nm] })
  D <- do.call(rbind, out); D$MDV <- as.integer(is.na(D[[obs[1]]])); rownames(D) <- NULL
  D <- D[order(D$ID, D$TIME, D$MDV == 1L), c("ID", "TIME", setdiff(names(D), c("ID", "TIME"))), drop = FALSE]
  map <- c(id = "ID", time = "TIME"); for (k in intersect(c(m$doses, obs, m$covs$name, unique(unname(m$dur[nzchar(m$dur)]))), names(D))) map[k] <- k; map["MDV"] <- "MDV"
  list(data = D, map = map) }
# simulate the trial with the NLME engine: every observation row of every subject, `reps` replicates of the trial.
# Returns the simulated trial: the rows of the design with the simulated responses (and predictions), REP = replicate.
ts_trial_sim <- function(pml, rows, wd, reps = 1L, seed = 1L, iiv = TRUE) { m <- ts_model_read(pml); D <- rows$data; obs <- m$obs$name
  if (!isTRUE(iiv)) pml <- ts_no_iiv(pml)
  dir.create(wd, recursive = TRUE, showWarnings = FALSE); wd <- normalizePath(wd, winslash = "/"); unlink(list.files(wd, full.names = TRUE), recursive = TRUE)
  W <- D; for (o in obs) W[[o]] <- ifelse(is.na(W[[o]]), NA, 1)
  utils::write.csv(W[, unique(c("ID", "TIME", unname(rows$map[-(1:2)]))), drop = FALSE], file.path(wd, "design.csv"), row.names = FALSE, quote = FALSE, na = ".")
  p <- pml; p[1] <- sub("^\\s*[A-Za-z_][A-Za-z0-9_]*\\s*\\(", "test(", p[1]); preds <- unique(stats::na.omit(m$obs$pred))
  meth <- if (length(ts_calls(ts_nocomment(p), "ranef"))) "FOCE-ELS" else "Naive-Pooled"
  L <- c("##DATA design.csv", "", paste0("##MAP  ", paste(paste0(names(rows$map), "=", rows$map), collapse = " ")), "", "##MODEL", p, "", "##TABLES",
         sprintf('simtbl(file="sim_out.csv", obs(%s), %s)', obs[1], paste(unique(c(obs, preds)), collapse = ", ")), "",
         "##ESTARGS", sprintf("sort=FALSE method=%s numIterations=0 stdErr=None", meth), "", "##SIMARGS", sprintf("numReplicates=%d seed=%d sort=FALSE", as.integer(reps), as.integer(seed)), "")
  mf <- file.path(wd, "trial.mmdl"); writeLines(L, mf); hj <- file.path(wd, "host.json")
  writeLines(c("{", '  "profile_name": "local",', '  "hostname": "localhost",', sprintf('  "os": "%s",', if (.Platform$OS.type == "windows") "Windows" else "Linux"), '  "parallel_mode": "None",', '  "cores_number": "1"', "}"), hj)
  owd <- setwd(wd); on.exit(setwd(owd), add = TRUE); utils::capture.output(suppressMessages(try(Certara.RsNLME::run_metamodel(mf, nlme_hostPath = hj), silent = TRUE))); setwd(owd)
  f <- list.files(wd, "^sim_out\\.csv$", recursive = TRUE, full.names = TRUE)[1]
  if (is.na(f) || file.size(f) < 30) { ef <- list.files(wd, "^err[0-9]*\\.txt$|compilelog\\.txt$", recursive = TRUE, full.names = TRUE)
    msg <- unique(unlist(lapply(ef, readLines, warn = FALSE))); stop(paste(c("the engine gave no simulation:", utils::head(msg[nzchar(msg)], 5)), collapse = "\n"), call. = FALSE) }
  S <- utils::read.csv(f, check.names = FALSE); ic <- rev(grep("^id[0-9]", names(S), value = TRUE)); ic <- ic[vapply(ic, function(c0) any(!is.na(S[[c0]])), TRUE)][1]
  rp <- grep("repl", names(S), value = TRUE)[1]
  R <- data.frame(REP = if (is.na(rp)) 1L else as.integer(S[[rp]]) + 1L, ID = S[[ic]], TIME = as.numeric(S$time), stringsAsFactors = FALSE)
  for (v in unique(c(obs, preds))) R[[v]] <- suppressWarnings(as.numeric(S[[v]]))
  R$k <- stats::ave(R$TIME, R$REP, R$ID, R$TIME, FUN = seq_along)
  # the simulated trial: the observation rows of the design with the simulated values, every replicate
  O <- D[D$MDV == 0L, , drop = FALSE]; O$k <- stats::ave(O$TIME, O$ID, O$TIME, FUN = seq_along)
  out <- merge(O[, setdiff(names(O), c(obs, preds)), drop = FALSE], R, by = c("ID", "TIME", "k"), all.x = TRUE); out$k <- NULL
  out <- out[order(out$REP, out$ID, out$TIME), c("REP", "ID", "TIME", setdiff(names(out), c("REP", "ID", "TIME"))), drop = FALSE]; rownames(out) <- NULL
  attr(out, "files") <- c(mf, file.path(wd, "design.csv")); out }
# the simulated trial as a dataset to fit (NONMEM style): doses + simulated observations of one replicate
ts_trial_dataset <- function(sim, rows, model, rep = 1L) { m <- ts_as_model(model); D <- rows$data; o <- m$obs$name[1]
  s <- sim[sim$REP == rep, , drop = FALSE]; ds <- D[D$MDV == 1L, , drop = FALSE]; ob <- s
  for (d in m$doses) ob[[d]] <- NA; ob$MDV <- 0L; ds$REP <- NULL
  nm <- union(names(ds), setdiff(names(ob), "REP")); for (k in setdiff(nm, names(ds))) ds[[k]] <- NA; for (k in setdiff(nm, names(ob))) ob[[k]] <- NA
  X <- rbind(ds[, nm], ob[, nm]); X <- X[order(X$ID, X$TIME, X$MDV == 0L), , drop = FALSE]; rownames(X) <- NULL
  X$AMT <- rowSums(as.matrix(X[, intersect(m$doses, names(X)), drop = FALSE]), na.rm = TRUE); X$AMT[X$MDV == 0L] <- NA
  X$CMT <- NA_character_; for (d in m$doses) X$CMT[!is.na(X[[d]])] <- d
  X$EVID <- as.integer(X$MDV == 1L); X$DV <- if (o %in% names(X)) X[[o]] else NA; X }
# a design as json and back (doses and templates as columns)
ts_design_save <- function(st, f) { st$cohorts <- lapply(st$cohorts, function(c) { c$doses <- as.list(as.data.frame(c$doses, stringsAsFactors = FALSE))
    if (!is.null(c$template)) c$template <- as.list(as.data.frame(c$template, stringsAsFactors = FALSE)); c })
  writeLines(jsonlite::toJSON(st, auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null", digits = NA), f); f }
ts_design_load <- function(f) { s <- jsonlite::fromJSON(f, simplifyVector = FALSE); col <- function(v) { x <- lapply(v, function(z) if (is.null(z)) NA else z); if (all(vapply(x, is.numeric, TRUE) | is.na(x))) as.numeric(unlist(x)) else as.character(unlist(x)) }
  df <- function(l) as.data.frame(lapply(l, function(v) col(if (is.list(v)) v else list(v))), stringsAsFactors = FALSE, check.names = FALSE)
  s$cohorts <- lapply(s$cohorts, function(c) { c$doses <- df(c$doses); c$doses$amt <- as.character(c$doses$amt); c$doses$dose_to <- as.character(c$doses$dose_to)
    c$template <- if (!is.null(c$template)) df(c$template) else NULL; c$n <- as.integer(c$n); for (k in c("who", "times", "after")) c[[k]] <- c[[k]] %ts_or% ""; c })
  s$reps <- as.integer(s$reps %ts_or% 1); s$seed <- as.integer(s$seed %ts_or% 1); s }
# ---- step 4: the clinical endpoint (pure R, from the simulated trial of step 3)
TS_EP_KINDS <- c(at = "Value at a time", cmax = "Highest value (Cmax)", tmax = "Time of the highest value (Tmax)", cmin = "Lowest value (Cmin, trough)",
  mean = "Mean of the samples", auc = "Area under the curve (trapezoids between the samples)", last = "Last sample", change = "Change: value at time 2 - value at time 1",
  pct = "Percent change from time 1 to time 2")
# the endpoint of each subject: ep = list(var, kind, t1, t2, resp_op, resp_value)  ->  REP, ID, COHORT, Y (one row per subject and replicate)
ts_endpoint_subjects <- function(sim, ep) { v <- ep$var; if (!v %in% names(sim)) stop("no response ", v, " in the simulated trial", call. = FALSE)
  k <- ep$kind %ts_or% "at"; t1 <- suppressWarnings(as.numeric(ep$t1 %ts_or% NA)); t2 <- suppressWarnings(as.numeric(ep$t2 %ts_or% NA))
  if (k %in% c("at", "change", "pct") && !is.finite(t1)) stop("the endpoint needs time 1", call. = FALSE)
  if (k %in% c("change", "pct") && !is.finite(t2)) stop("the endpoint needs time 2", call. = FALSE)
  s <- sim[is.finite(sim[[v]]), c("REP", "ID", "COHORT", "TIME", v, intersect("DROP_TIME", names(sim)))]; names(s)[5] <- "y"; s <- s[order(s$REP, s$ID, s$TIME), ]
  key <- paste(s$REP, s$ID, sep = "\r"); g <- match(key, unique(key)); G <- max(c(0L, g)); first <- !duplicated(g)        # vectorised: fast on large trials
  out <- data.frame(REP = s$REP[first], ID = s$ID[first], COHORT = s$COHORT[first], Y = rep(NA_real_, G), stringsAsFactors = FALSE)
  at <- function(x) { r <- rep(NA_real_, G); i <- which(abs(s$TIME - x) < 1e-9); i <- i[!duplicated(g[i])]; r[g[i]] <- s$y[i]; r }
  w <- (!is.finite(t1) | s$TIME >= t1 - 1e-9) & (!is.finite(t2) | s$TIME <= t2 + 1e-9); gw <- g[w]; tw <- s$TIME[w]; yw <- s$y[w]
  pick <- function(o) { o <- o[!duplicated(gw[o])]; o }                                                   # the first row of each subject in the order o
  Y <- rep(NA_real_, G)
  if (k == "at") Y <- at(t1) else if (k == "change") Y <- at(t2) - at(t1) else if (k == "pct") { a <- at(t1); Y <- ifelse(is.finite(a) & a != 0, 100 * (at(t2) - a) / a, NA_real_) }
  else if (k %in% c("cmax", "tmax")) { o <- pick(order(gw, -yw, tw)); Y[gw[o]] <- if (k == "cmax") yw[o] else tw[o] }
  else if (k == "cmin") { o <- pick(order(gw, yw, tw)); Y[gw[o]] <- yw[o] }
  else if (k == "last") { o <- which(!duplicated(gw, fromLast = TRUE)); Y[gw[o]] <- yw[o] }
  else if (k == "mean") { if (length(gw)) { m <- rowsum(yw, gw); Y[as.integer(rownames(m))] <- m[, 1] / tabulate(gw, G)[as.integer(rownames(m))] } }
  else if (k == "auc") { j <- which(gw[-1] == gw[-length(gw)]); if (length(j)) { a <- rowsum((tw[j + 1] - tw[j]) * (yw[j + 1] + yw[j]) / 2, gw[j]); Y[as.integer(rownames(a))] <- a[, 1] } }
  else stop("unknown endpoint ", k, call. = FALSE)
  out$Y <- Y
  if ("DROP_TIME" %in% names(s) && k %in% c("cmax", "tmax", "cmin", "mean", "auc", "last")) { dt <- s$DROP_TIME[first]       # after dropout (step 6): complete cases only -
    out$Y[is.finite(dt) & (!is.finite(t2) | dt < t2 - 1e-9)] <- NA_real_ }                                                      # a subject who left before the end of the window is missing
  op <- ep$resp_op %ts_or% ""; if (nzchar(op)) { b <- as.numeric(ep$resp_value); if (!is.finite(b)) stop("the responder threshold must be a number", call. = FALSE)
    out$Y <- ifelse(is.na(out$Y), NA, as.numeric(match.fun(op)(out$Y, b))) }
  out <- out[order(out$REP, out$ID), ]; rownames(out) <- NULL; out }
ts_ep_binary <- function(ep) nzchar(ep$resp_op %ts_or% "")
# per cohort and replicate: subjects, missing, mean, SD, median, geometric mean (all > 0), proportion of responders (binary)
ts_endpoint_cohorts <- function(es, ep) { bin <- ts_ep_binary(ep)
  out <- do.call(rbind, lapply(split(es, list(es$REP, es$COHORT), drop = TRUE), function(x) { y <- x$Y[is.finite(x$Y)]
    data.frame(REP = x$REP[1], COHORT = x$COHORT[1], N = length(y), Missing = sum(!is.finite(x$Y)), Mean = if (length(y)) mean(y) else NA, SD = if (length(y) > 1) stats::sd(y) else NA,
      Median = if (length(y)) stats::median(y) else NA, GeoMean = if (length(y) && all(y > 0)) exp(mean(log(y))) else NA, Proportion = if (bin && length(y)) mean(y) else NA, stringsAsFactors = FALSE) }))
  out <- out[order(out$REP, out$COHORT), ]; rownames(out) <- NULL; out }
# the decision of each replicate. cmp = list(type = "ref" | "target", ref, scale = "diff" | "ratio", hyp = "two_sided" | "greater" | "less" | "equiv",
#   bound (H1: estimate > bound or < bound; ratio scale: a ratio), lower, upper (equivalence limits), alpha)
#   "ref": each other cohort against the reference cohort - Welch t (diff of means, or of log means = ratio of geometric means),
#          normal approximation for a difference of proportions (binary endpoint); one-sided tests and equivalence use the (1 - 2 alpha) interval
#   "target": no test - success when the statistic of the cohort (mean, geometric mean on the ratio scale, proportion) is above (greater) / below (less) the bound
ts_endpoint_decide <- function(es, ep, cmp) { bin <- ts_ep_binary(ep); a <- as.numeric(cmp$alpha %ts_or% 0.05); hyp <- cmp$hyp %ts_or% "two_sided"
  rat <- identical(cmp$scale, "ratio"); if (rat && bin) stop("a responder endpoint is compared as a difference of proportions", call. = FALSE)
  if (rat && any(es$Y[is.finite(es$Y)] <= 0)) stop("the ratio scale needs endpoint values > 0", call. = FALSE)
  tr <- function(y) if (rat) log(y) else y; bt <- function(x) if (rat) exp(x) else x; bnd <- as.numeric(cmp$bound %ts_or% if (rat) 1 else 0)
  co <- unique(es$COHORT); res <- list()
  if (identical(cmp$type, "target")) { for (r in sort(unique(es$REP))) for (k in co) { y <- tr(es$Y[es$REP == r & es$COHORT == k]); y <- y[is.finite(y)]; e <- if (length(y)) bt(mean(y)) else NA
      res[[length(res) + 1L]] <- data.frame(REP = r, Comparison = k, Estimate = e, Lower = NA, Upper = NA, P = NA,
        Success = is.finite(e) && if (hyp == "less") e < bnd else e > bnd, stringsAsFactors = FALSE) }
  } else { ref <- cmp$ref %ts_or% co[1]; if (!ref %in% co) stop("no cohort ", ref, " in the simulated trial", call. = FALSE)
    for (r in sort(unique(es$REP))) { y0 <- tr(es$Y[es$REP == r & es$COHORT == ref]); y0 <- y0[is.finite(y0)]
      for (k in setdiff(co, ref)) { y1 <- tr(es$Y[es$REP == r & es$COHORT == k]); y1 <- y1[is.finite(y1)]; n0 <- length(y0); n1 <- length(y1)
        if (bin) { est <- mean(y1) - mean(y0); se <- sqrt(mean(y1) * (1 - mean(y1)) / n1 + mean(y0) * (1 - mean(y0)) / n0); df <- Inf }
        else { v0 <- stats::var(y0) / n0; v1 <- stats::var(y1) / n1; est <- mean(y1) - mean(y0); se <- sqrt(v0 + v1); df <- (v0 + v1)^2 / (v0^2 / (n0 - 1) + v1^2 / (n1 - 1)) }
        lvl <- if (hyp == "two_sided") 1 - a else 1 - 2 * a; q <- stats::qt(1 - (1 - lvl) / 2, df); lo <- est - q * se; hi <- est + q * se
        b <- tr(bnd); p <- switch(hyp, two_sided = 2 * stats::pt(-abs((est - b) / se), df), greater = stats::pt(-(est - b) / se, df), less = stats::pt((est - b) / se, df),
          equiv = max(stats::pt(-(est - tr(as.numeric(cmp$lower))) / se, df), stats::pt((est - tr(as.numeric(cmp$upper))) / se, df)))
        ok <- if (hyp == "equiv") is.finite(lo) && lo > tr(as.numeric(cmp$lower)) && hi < tr(as.numeric(cmp$upper)) else is.finite(p) && p < a
        res[[length(res) + 1L]] <- data.frame(REP = r, Comparison = paste(k, "vs", ref), Estimate = bt(est), Lower = bt(lo), Upper = bt(hi), P = p, Success = ok, stringsAsFactors = FALSE) } } }
  out <- do.call(rbind, res); rownames(out) <- NULL; out }
# the probability of success over the replicates, with its exact (Clopper-Pearson) 95% interval
ts_endpoint_power <- function(dec) do.call(rbind, lapply(split(dec, factor(dec$Comparison, unique(dec$Comparison))), function(x) { s <- sum(x$Success); n <- nrow(x)
  ci <- if (n) stats::binom.test(s, n)$conf.int else c(NA, NA)
  data.frame(Comparison = x$Comparison[1], Replicates = n, Successes = s, `Probability of success` = s / n, Lower95 = ci[1], Upper95 = ci[2],
    `Median estimate` = stats::median(x$Estimate, na.rm = TRUE), check.names = FALSE, stringsAsFactors = FALSE) }))
ts_endpoint_save <- function(st, f) { writeLines(jsonlite::toJSON(st, auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null", digits = NA), f); f }
ts_endpoint_load <- function(f) { s <- jsonlite::fromJSON(f, simplifyVector = TRUE); s }
ts_read_trial <- function(f) utils::read.csv(f, stringsAsFactors = FALSE, check.names = FALSE, na.strings = c(".", "NA", ""))
# ---- step 5: adverse events (pure R, from the simulated trial). One AE = one line:
#   name; exposure X of each subject (var + kind + t1, t2 as for the endpoint; var "" = no exposure);
#   model "logistic": logit(P) = an R expression of X and the covariates, e.g. -4 + 1.2 * log(X) + 0.5 * (SEX == 1)
#   model "emax":     P = p0 + (pmax - p0) * X^h / (x50^h + X^h)
#   model "hazard":   hazard(t) = lambda0 + beta * C(t) between t1 and t2 (C = the response var, linear between the samples)
#                     -> cumulative hazard H = lambda0 * (t - t1) + beta * AUC(t1, t); P = 1 - exp(-H(t2)); the time of the AE too
#   limit: the highest acceptable rate of the AE in a cohort (0-1)
TS_AE_MODELS <- c(logistic = "Logistic: logit(P) = an expression of X and the covariates", emax = "Emax: P = p0 + (pmax - p0) X^h / (X50^h + X^h)",
  hazard = "Hazard: lambda0 + beta x C(t) (gives the time of the AE)")
ts_ae_subjects <- function(sim) { s <- sim[order(sim$REP, sim$ID, sim$TIME), ]; s <- s[!duplicated(s[, c("REP", "ID")]), ]; rownames(s) <- NULL; s }   # first row = the covariates
ts_ae_one <- function(sim, ae, u) { S <- ts_ae_subjects(sim); n <- nrow(S); m <- ae$model %ts_or% "logistic"; v <- ae$var %ts_or% ""; tm <- rep(NA_real_, n)
  X <- if (nzchar(v) && m != "hazard") { e <- ts_endpoint_subjects(sim, list(var = v, kind = ae$kind %ts_or% "cmax", t1 = ae$t1, t2 = ae$t2)); e$Y[match(paste(S$REP, S$ID), paste(e$REP, e$ID))] } else rep(NA_real_, n)
  num <- function(k) { x <- suppressWarnings(as.numeric(ae[[k]])); if (length(x) != 1 || !is.finite(x)) stop(sprintf("AE %s: %s must be a number", ae$name, k), call. = FALSE); x }
  if (m == "logistic") { ex <- tryCatch(parse(text = ae$expr), error = function(e) stop(sprintf("AE %s: the expression is not valid R", ae$name), call. = FALSE))
    env <- S; env$X <- X; lp <- eval(ex[[1]], env, baseenv()); if (length(lp) == 1) lp <- rep(lp, n); p <- stats::plogis(as.numeric(lp)) }
  else if (m == "emax") { p0 <- num("p0"); pm <- num("pmax"); x50 <- num("x50"); h <- num("hill"); if (x50 <= 0) stop(sprintf("AE %s: X50 must be > 0", ae$name), call. = FALSE); p <- p0 + (pm - p0) * X^h / (x50^h + X^h) }
  else if (m == "hazard") { if (!nzchar(v)) stop(sprintf("AE %s: the hazard model needs a response (C)", ae$name), call. = FALSE); l0 <- num("lambda0"); b <- num("beta")
    t1 <- suppressWarnings(as.numeric(ae$t1 %ts_or% NA)); t2 <- suppressWarnings(as.numeric(ae$t2 %ts_or% NA)); d <- sim[is.finite(sim[[v]]), c("REP", "ID", "TIME", v)]
    if (is.finite(t1)) d <- d[d$TIME >= t1 - 1e-9, ]; if (is.finite(t2)) d <- d[d$TIME <= t2 + 1e-9, ]; d <- d[order(d$REP, d$ID, d$TIME), ]; p <- rep(NA_real_, n)
    gi <- match(paste(d$REP, d$ID, sep = "\r"), paste(S$REP, S$ID, sep = "\r")); nr <- nrow(d); same <- c(FALSE, gi[-1] == gi[-nr])          # vectorised over all rows
    dh <- numeric(nr); j <- which(same); dh[j] <- (d$TIME[j] - d$TIME[j - 1]) * (l0 + b * (d[[v]][j] + d[[v]][j - 1]) / 2)
    H <- ave(dh, gi, FUN = cumsum); np <- tabulate(gi, n); last <- !duplicated(gi, fromLast = TRUE); p[gi[last]] <- 1 - exp(-H[last]); p[np < 2] <- NA
    e <- -log(1 - u); hit <- which(H >= e[gi] & H > 0 & same); hit <- hit[!duplicated(gi[hit])]
    tm[gi[hit]] <- d$TIME[hit - 1] + (d$TIME[hit] - d$TIME[hit - 1]) * (e[gi[hit]] - H[hit - 1]) / (H[hit] - H[hit - 1]) }  else stop("unknown AE model ", m, call. = FALSE)
  if (any(is.finite(p) & (p < 0 | p > 1))) stop(sprintf("AE %s: probabilities outside 0-1", ae$name), call. = FALSE)
  data.frame(REP = S$REP, ID = S$ID, COHORT = S$COHORT, AE_NAME = ae$name, X = X, P = p, AE = ifelse(is.finite(p), as.integer(u < p), NA_integer_), AE_TIME = tm, stringsAsFactors = FALSE) }
# every AE of every subject of every replicate; one uniform number per subject and AE (seed, then the AEs in order)
ts_ae_simulate <- function(sim, aes, seed = 1L) { if (!length(aes)) stop("no adverse event defined", call. = FALSE); n <- nrow(ts_ae_subjects(sim))
  nm <- vapply(aes, function(a) a$name %ts_or% "", ""); if (any(!nzchar(nm)) || anyDuplicated(nm)) stop("each AE needs its own name", call. = FALSE)
  set.seed(seed); U <- lapply(aes, function(a) stats::runif(n)); out <- do.call(rbind, Map(function(a, u) ts_ae_one(sim, a, u), aes, U)); rownames(out) <- NULL; out }
# the rate of each AE per replicate and cohort, and whether it stays under the limit of the AE
ts_ae_rates <- function(res, aes) { lim <- vapply(aes, function(a) suppressWarnings(as.numeric(a$limit %ts_or% NA)), 0); names(lim) <- vapply(aes, `[[`, "", "name")
  out <- do.call(rbind, lapply(split(res, list(res$REP, res$COHORT, res$AE_NAME), drop = TRUE), function(x) { y <- x$AE[!is.na(x$AE)]
    data.frame(REP = x$REP[1], COHORT = x$COHORT[1], AE_NAME = x$AE_NAME[1], N = length(y), Events = sum(y), Rate = if (length(y)) mean(y) else NA, Limit = lim[[x$AE_NAME[1]]], stringsAsFactors = FALSE) }))
  out$Safe <- !is.finite(out$Limit) | (is.finite(out$Rate) & out$Rate <= out$Limit); out <- out[order(out$REP, out$COHORT, out$AE_NAME), ]; rownames(out) <- NULL; out }
# over the replicates: per cohort and AE, the median rate and the probability that the cohort is safe; "(all AEs)" = every AE under its limit
ts_ae_safety <- function(rates) { all <- stats::aggregate(Safe ~ REP + COHORT, rates, all); all$AE_NAME <- "(all AEs)"
  per <- function(x) { s <- sum(x$Safe); n <- nrow(x); ci <- stats::binom.test(s, n)$conf.int
    data.frame(Cohort = x$COHORT[1], AE = x$AE_NAME[1], Replicates = n, `Median rate` = if (!is.null(x$Rate)) stats::median(x$Rate, na.rm = TRUE) else NA, Limit = if (!is.null(x$Limit)) x$Limit[1] else NA,
      `Probability safe` = s / n, Lower95 = ci[1], Upper95 = ci[2], check.names = FALSE, stringsAsFactors = FALSE) }
  out <- rbind(do.call(rbind, lapply(split(rates, list(rates$COHORT, rates$AE_NAME), drop = TRUE), per)), do.call(rbind, lapply(split(all, all$COHORT), per)))
  out <- out[order(out$Cohort, out$AE == "(all AEs)", out$AE), ]; rownames(out) <- NULL; out }
# efficacy (step 4) and safety together: a replicate succeeds when the comparison succeeds AND the tested cohort is safe for every AE
ts_ae_with_efficacy <- function(dec, rates) { all <- stats::aggregate(Safe ~ REP + COHORT, rates, all); test <- sub(" vs .*$", "", dec$Comparison)
  ok <- all$Safe[match(paste(dec$REP, test), paste(all$REP, all$COHORT))]; d <- dec; d$Safe <- ok; d$`Success and safe` <- d$Success & d$Safe %in% TRUE
  do.call(rbind, lapply(split(d, factor(d$Comparison, unique(d$Comparison))), function(x) data.frame(Comparison = x$Comparison[1], Replicates = nrow(x),
    `Probability of success` = mean(x$Success), `Probability safe` = mean(x$Safe %in% TRUE), `Probability of success and safe` = mean(x$`Success and safe`), check.names = FALSE))) }
ts_ae_save <- function(st, f) { writeLines(jsonlite::toJSON(st, auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null", digits = NA), f); f }
ts_ae_load <- function(f) { s <- jsonlite::fromJSON(f, simplifyVector = FALSE); s$aes <- lapply(s$aes, function(a) lapply(a, function(v) if (is.null(v)) NA else v)); s }
# ---- step 6: dropout (pure R, from the simulated trial). Each cause gives a dropout time per subject; the earliest wins;
#   the samples after it are removed (the subject left the trial). A cause = list(name, model, ...):
#   "exp":      constant hazard lambda x exp(lp)                          (lambda from "pct % by time T": -log(1 - pct/100) / T)
#   "weibull":  hazard lambda x gamma x t^(gamma - 1) x exp(lp)           (gamma > 1: more dropout later; < 1: early)
#   "response": hazard lambda x exp(lp + beta x Y(t)), Y = a response, held at its last sample between samples (informative dropout)
#   "ae":       a subject with the AE (step 5) leaves with probability p, at the time of the AE (hazard AEs) or at time "at"
#   lp = an R expression of the covariates ("" = 0), e.g. 0.5 * (AGE > 65)
TS_DROP_MODELS <- c(exp = "Constant hazard (exponential)", weibull = "Weibull hazard (rising or falling with time)", response = "Driven by a response (informative)", ae = "After an adverse event (step 5)")
ts_drop_lambda <- function(cs) { l <- suppressWarnings(as.numeric(cs$lambda %ts_or% NA)); p <- suppressWarnings(as.numeric(cs$pct %ts_or% NA)); b <- suppressWarnings(as.numeric(cs$by %ts_or% NA))
  if (is.finite(p) && is.finite(b)) { if (p <= 0 || p >= 100 || b <= 0) stop(sprintf("dropout %s: pct between 0 and 100, time > 0", cs$name), call. = FALSE); l <- -log(1 - p / 100) / b }
  if (!is.finite(l) || l < 0) stop(sprintf("dropout %s: give the rate (lambda) or the %% by a time", cs$name), call. = FALSE); l }
ts_drop_lp <- function(S, cs) { e <- cs$expr %ts_or% ""; if (!nzchar(trimws(e))) return(rep(0, nrow(S)))
  ex <- tryCatch(parse(text = e), error = function(x) stop(sprintf("dropout %s: the expression is not valid R", cs$name), call. = FALSE)); v <- as.numeric(eval(ex[[1]], S, baseenv())); if (length(v) == 1) v <- rep(v, nrow(S)); v }
ts_drop_one <- function(sim, S, cs, u, end, ae_res) { n <- nrow(S); m <- cs$model %ts_or% "exp"; tm <- rep(Inf, n)
  if (m == "exp") { l <- ts_drop_lambda(cs) * exp(ts_drop_lp(S, cs)); tm <- -log(u) / l }
  else if (m == "weibull") { l <- ts_drop_lambda(cs) * exp(ts_drop_lp(S, cs)); g <- as.numeric(cs$shape); if (!is.finite(g) || g <= 0) stop(sprintf("dropout %s: the shape must be > 0", cs$name), call. = FALSE)
    tm <- (-log(u) / l)^(1 / g) }
  else if (m == "response") { v <- cs$var; if (!v %in% names(sim)) stop(sprintf("dropout %s: no response %s in the trial", cs$name, v), call. = FALSE)
    l <- ts_drop_lambda(cs); b <- as.numeric(cs$beta); if (!is.finite(b)) stop(sprintf("dropout %s: beta must be a number", cs$name), call. = FALSE); lp <- ts_drop_lp(S, cs)
    d <- sim[is.finite(sim[[v]]), c("REP", "ID", "TIME", v)]; d <- d[order(d$REP, d$ID, d$TIME), ]; gi <- match(paste(d$REP, d$ID, sep = "\r"), paste(S$REP, S$ID, sep = "\r"))
    nxt <- c(d$TIME[-1], NA); lastr <- c(gi[-1] != gi[-length(gi)], TRUE); nxt[lastr] <- end                       # interval [t_j, t_j+1) at the hazard of sample j; the last to the end
    w <- pmax(0, pmin(nxt, end) - pmax(d$TIME, 0)); hz <- l * exp(lp[gi] + b * d[[v]]); dh <- hz * w; H1 <- ave(dh, gi, FUN = cumsum); H0 <- H1 - dh
    e <- -log(u); hit <- which(H1 >= e[gi] & dh > 0); hit <- hit[!duplicated(gi[hit])]
    tm[gi[hit]] <- pmax(d$TIME[hit], 0) + (e[gi[hit]] - H0[hit]) / hz[hit] }
  else if (m == "ae") { if (is.null(ae_res)) stop(sprintf("dropout %s: draw the adverse events first (step 5)", cs$name), call. = FALSE)
    a <- ae_res[ae_res$AE_NAME == cs$ae, ]; if (!nrow(a)) stop(sprintf("dropout %s: no AE %s in step 5", cs$name, cs$ae), call. = FALSE); p <- as.numeric(cs$p)
    if (!is.finite(p) || p < 0 || p > 1) stop(sprintf("dropout %s: the probability must be 0 - 1", cs$name), call. = FALSE)
    k <- match(paste(S$REP, S$ID), paste(a$REP, a$ID)); had <- a$AE[k] %in% 1L; at <- ifelse(is.finite(a$AE_TIME[k]), a$AE_TIME[k], as.numeric(cs$at %ts_or% NA))
    leave <- had & u < p; if (any(leave & !is.finite(at))) stop(sprintf("dropout %s: give the time of leaving for AEs without a time", cs$name), call. = FALSE); tm[leave] <- at[leave] }
  else stop("unknown dropout model ", m, call. = FALSE)
  tm[!is.finite(tm) | tm > end] <- Inf; tm }
# every subject of every replicate: DROP_TIME (Inf = completed the trial, ending at "end") and CAUSE; one uniform per subject and cause, in order
ts_drop_simulate <- function(sim, causes, end = max(sim$TIME), seed = 1L, ae_res = NULL) { S <- ts_ae_subjects(sim); n <- nrow(S); end <- as.numeric(end)
  if (!length(causes)) stop("no dropout cause defined", call. = FALSE); nm <- vapply(causes, function(c) c$name %ts_or% "", ""); if (any(!nzchar(nm)) || anyDuplicated(nm)) stop("each cause needs its own name", call. = FALSE)
  set.seed(seed); U <- lapply(causes, function(c) stats::runif(n)); T <- do.call(cbind, Map(function(c, u) ts_drop_one(sim, S, c, u, end, ae_res), causes, U))
  w <- max.col(-T, ties.method = "first"); t <- T[cbind(seq_len(n), w)]
  data.frame(REP = S$REP, ID = S$ID, COHORT = S$COHORT, DROP_TIME = t, CAUSE = ifelse(is.finite(t), nm[w], ""), stringsAsFactors = FALSE) }
# the trial after dropout: the samples after the dropout time are removed
ts_drop_apply <- function(sim, drop) { t <- drop$DROP_TIME[match(paste(sim$REP, sim$ID), paste(drop$REP, drop$ID))]; out <- sim; out$DROP_TIME <- t
  out <- out[!(is.finite(t) & sim$TIME > t + 1e-9), , drop = FALSE]; rownames(out) <- NULL; out }                         # DROP_TIME (Inf = completed): used by the endpoint (complete cases)
# per cohort: subjects, completed, dropped per cause (median over the replicates and the share completing)
ts_drop_summary <- function(drop) { cs <- sort(unique(drop$CAUSE[nzchar(drop$CAUSE)]))
  per <- do.call(rbind, lapply(split(drop, list(drop$REP, drop$COHORT), drop = TRUE), function(x) { r <- data.frame(REP = x$REP[1], COHORT = x$COHORT[1], N = nrow(x), Completed = sum(!is.finite(x$DROP_TIME)), stringsAsFactors = FALSE)
    for (k in cs) r[[k]] <- sum(x$CAUSE == k); r }))
  out <- do.call(rbind, lapply(split(per, per$COHORT), function(x) { r <- data.frame(Cohort = x$COHORT[1], Replicates = nrow(x), `Subjects per replicate` = stats::median(x$N),
    `Completed (median)` = stats::median(x$Completed), `Completed (%)` = 100 * sum(x$Completed) / sum(x$N), check.names = FALSE, stringsAsFactors = FALSE)
    for (k in cs) r[[paste0("Dropped: ", k, " (%)")]] <- 100 * sum(x[[k]]) / sum(x$N); r })); rownames(out) <- NULL; out }
# the share of subjects still in the trial over time, per cohort (all replicates together)
ts_drop_retention <- function(drop, times) do.call(rbind, lapply(split(drop, drop$COHORT), function(x) data.frame(COHORT = x$COHORT[1], TIME = times,
  Retained = vapply(times, function(t) mean(x$DROP_TIME > t), 0), stringsAsFactors = FALSE)))
ts_drop_save <- function(st, f) { writeLines(jsonlite::toJSON(st, auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null", digits = NA), f); f }
ts_drop_load <- function(f) { s <- jsonlite::fromJSON(f, simplifyVector = FALSE); s$causes <- lapply(s$causes, function(a) lapply(a, function(v) if (is.null(v)) NA else v))
  if (!is.null(s$endpoint)) s$endpoint <- lapply(s$endpoint, function(v) if (is.null(v)) NA else v); if (!is.null(s$decision)) s$decision <- lapply(s$decision, function(v) if (is.null(v)) NA else v); s }
# ---- step 7: enrollment across sites (simulation, Poisson-gamma recruitment; time in months)
#   regions: data.frame(region, sites, lag, opening ("all" | "uniform" | "logistic"), open_a, open_b, rate, cv, screen_fail, closure)
#     opening "all": every site opens at lag; "uniform": between lag + open_a and lag + open_b;
#             "logistic": S-shaped, half the sites open at lag + open_a, steepness open_b (per month) - activation never before lag
#     rate = mean patients per site per month; cv = variability of the rate between sites (%; gamma); screen_fail (%) = screened
#     but not enrolled; closure (%) = sites closing within a year (constant hazard)
#   Each site recruits as a Poisson process between its opening and its closing; enrollment stops at the target N.
ts_enr_check <- function(R) { need <- c("region", "sites", "lag", "opening", "open_a", "open_b", "rate", "cv", "screen_fail", "closure"); miss <- setdiff(need, names(R))
  if (length(miss)) stop("the regions need the columns: ", paste(miss, collapse = ", "), call. = FALSE)
  if (!nrow(R) || any(!nzchar(R$region)) || anyDuplicated(R$region)) stop("each region needs its own name", call. = FALSE)
  num <- c("sites", "lag", "rate", "cv", "screen_fail", "closure"); for (k in num) { x <- suppressWarnings(as.numeric(R[[k]])); if (any(!is.finite(x) | x < 0)) stop(sprintf("regions: %s must be numbers >= 0", k), call. = FALSE) }
  if (any(!R$opening %in% c("all", "uniform", "logistic"))) stop("opening: all, uniform or logistic", call. = FALSE)
  u <- R$opening == "uniform"; if (any(u & !(as.numeric(R$open_b) >= as.numeric(R$open_a) & as.numeric(R$open_a) >= 0))) stop("uniform opening: 0 <= from <= to", call. = FALSE)
  l <- R$opening == "logistic"; if (any(l & !(as.numeric(R$open_b) > 0))) stop("logistic opening: the steepness must be > 0", call. = FALSE)
  if (any(as.numeric(R$screen_fail) >= 100) || any(as.numeric(R$closure) >= 100)) stop("screen failure and closure: under 100 %", call. = FALSE); invisible(TRUE) }
# the sites of every replicate: REP, REGION, SITE, OPEN, CLOSE, RATE (enrolled patients per month, after screen failure)
ts_enr_sites <- function(R, reps = 1L, seed = 1L) { ts_enr_check(R); set.seed(seed); n <- as.integer(R$sites); reg <- rep(seq_len(nrow(R)), n); m <- length(reg); reps <- as.integer(reps)
  S <- data.frame(REP = rep(seq_len(reps), each = m), REGION = rep(R$region[reg], reps), SITE = rep(sequence(n), reps), stringsAsFactors = FALSE); i <- rep(reg, reps); N <- nrow(S)
  lag <- as.numeric(R$lag)[i]; a <- as.numeric(R$open_a)[i]; b <- as.numeric(R$open_b)[i]; op <- R$opening[i]
  u1 <- stats::runif(N); x <- numeric(N); w <- op == "uniform"; x[w] <- a[w] + (b[w] - a[w]) * u1[w]
  w <- op == "logistic"; F0 <- stats::plogis(-b[w] * a[w]); x[w] <- a[w] + stats::qlogis(F0 + (1 - F0) * u1[w]) / b[w]                # inverse CDF of the logistic truncated at 0
  S$OPEN <- lag + pmax(x, 0)
  cv <- as.numeric(R$cv)[i] / 100; mu <- as.numeric(R$rate)[i] * (1 - as.numeric(R$screen_fail)[i] / 100); g <- stats::rgamma(N, shape = ifelse(cv > 0, 1 / cv^2, 1), rate = 1)
  S$RATE <- ifelse(cv > 0, mu * g * cv^2, mu)                                                                                            # gamma with mean mu and CV cv
  h <- -log(1 - as.numeric(R$closure)[i] / 100) / 12; u2 <- stats::runif(N); S$CLOSE <- ifelse(h > 0, S$OPEN - log(u2) / pmax(h, 1e-300), Inf); S }
# the patients: Poisson arrivals at every site up to the horizon, pooled and sorted; the first "target" are enrolled
ts_enr_simulate <- function(R, target, horizon = 60, reps = 100L, seed = 1L) { target <- as.integer(target); if (!is.finite(target) || target < 1) stop("the target must be >= 1 patient", call. = FALSE)
  S <- ts_enr_sites(R, reps, seed); dur <- pmax(0, pmin(S$CLOSE, horizon) - S$OPEN); k <- stats::rpois(nrow(S), S$RATE * dur); j <- rep(seq_len(nrow(S)), k)
  P <- data.frame(REP = S$REP[j], REGION = S$REGION[j], SITE = S$SITE[j], TIME = S$OPEN[j] + dur[j] * stats::runif(length(j)), stringsAsFactors = FALSE)
  P <- P[order(P$REP, P$TIME), ]; P$N <- stats::ave(P$TIME, P$REP, FUN = seq_along); P <- P[P$N <= target, ]; rownames(P) <- NULL
  list(sites = S, patients = P, target = target, horizon = horizon, reps = reps) }
# per replicate: the month the target is reached (NA = not by the horizon) and the patients per region
ts_enr_reps <- function(E) { P <- E$patients; t <- rep(NA_real_, E$reps); hit <- P[P$N == E$target, ]; t[hit$REP] <- hit$TIME
  n <- tabulate(P$REP, E$reps); data.frame(REP = seq_len(E$reps), Enrolled = n, `Month target reached` = t, check.names = FALSE) }
ts_enr_summary <- function(E, deadline = NA) { r <- ts_enr_reps(E); t <- r[["Month target reached"]]; ok <- is.finite(t); q <- if (any(ok)) stats::quantile(t[ok], c(0.05, 0.5, 0.95), names = FALSE) else rep(NA, 3)
  data.frame(Replicates = E$reps, Target = E$target, `Reached by the horizon (%)` = 100 * mean(ok), `Median month` = q[2], P5 = q[1], P95 = q[3],
    `Reached by the deadline (%)` = if (is.finite(deadline)) 100 * mean(ok & t <= deadline) else NA, check.names = FALSE) }
# curves on a grid of months: cumulative enrolled and open sites (5th, 50th, 95th percentile over the replicates)
ts_enr_curves <- function(E, grid = seq(0, E$horizon, length.out = 121)) { P <- E$patients; S <- E$sites; q <- function(M) t(apply(M, 2, stats::quantile, c(0.05, 0.5, 0.95), names = FALSE))
  C <- vapply(grid, function(g) tabulate(P$REP[P$TIME <= g], E$reps), numeric(E$reps)); O <- vapply(grid, function(g) tabulate(S$REP[S$OPEN <= g & S$CLOSE > g], E$reps), numeric(E$reps))
  if (E$reps == 1) { C <- matrix(C, 1); O <- matrix(O, 1) }; a <- q(C); b <- q(O)
  data.frame(MONTH = grid, Enrolled_P5 = a[, 1], Enrolled_P50 = a[, 2], Enrolled_P95 = a[, 3], Sites_P5 = b[, 1], Sites_P50 = b[, 2], Sites_P95 = b[, 3]) }
ts_enr_by_region <- function(E) { P <- E$patients; x <- as.data.frame(table(REP = P$REP, REGION = P$REGION)); a <- stats::aggregate(Freq ~ REGION, x, stats::median)
  names(a) <- c("Region", "Patients (median)"); a$`Share (%)` <- 100 * a$`Patients (median)` / sum(a$`Patients (median)`); a }
ts_enr_example <- function() data.frame(region = c("North America", "Western Europe", "Eastern Europe", "Asia-Pacific"), sites = c(20, 25, 15, 12), lag = c(1, 2, 3, 4),
  opening = c("logistic", "logistic", "uniform", "uniform"), open_a = c(3, 4, 0, 1), open_b = c(1, 0.8, 6, 8), rate = c(0.6, 0.5, 1.0, 0.8), cv = c(60, 50, 40, 70),
  screen_fail = c(25, 20, 15, 30), closure = c(5, 5, 10, 10), stringsAsFactors = FALSE)
ts_enr_save <- function(st, f) { st$regions <- as.list(st$regions); writeLines(jsonlite::toJSON(st, auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null", digits = NA), f); f }
ts_enr_load <- function(f) { s <- jsonlite::fromJSON(f, simplifyVector = TRUE); s$regions <- as.data.frame(s$regions, stringsAsFactors = FALSE); s }
#<<< TS CORE

# the R script of a simulation: the functions above word for word, the spec, the simulation, the csv
ts_script <- function(spec, core_file, out_csv) {
  L <- readLines(core_file, warn = FALSE, encoding = "UTF-8"); core <- L[(grep("^#>>> TS CORE", L) + 1L):(grep("^#<<< TS CORE", L) - 1L)]
  c("# ============================================================================",
    sprintf("# Simulated covariates: %s, written by the PK workflow app (tab 12 Trial simulation) on %s", spec$name %ts_or% "", format(Sys.time(), "%Y-%m-%d %H:%M")),
    "# Run it with R (Source): it draws the same subjects as the app (same seed) and writes them. The functions are those",
    "# of the app, word for word (trial_sim.R). To check: compare the csv with the one of the app.",
    "# ============================================================================", "", core, "",
    "# ---- the specification (categorical covariates, continuous covariates and their transformation, parameters per stratum)",
    paste0("spec <- ", paste(deparse(spec, width.cutoff = 500L, control = c("keepNA", "niceNames", "showAttributes")), collapse = "\n")), "",
    "sim <- ts_simulate(spec)",
    "print(ts_summary(sim, spec), digits = 4)",
    sprintf("utils::write.csv(sim, %s, row.names = FALSE)", deparse(out_csv)),
    sprintf("cat('Written: %s (', nrow(sim), 'subjects)\\n')", basename(out_csv))) }

# =============================================================================
# THE TAB (12 Trial simulation, step 1: covariates)
# =============================================================================
# categorical covariates as text, one per line: "SEX: M = 0.55, F = 0.45"
ts_cats_text <- function(C) paste(vapply(C, function(c) sprintf("%s: %s", c$name, paste(sprintf("%s = %s", unlist(c$levels), format(as.numeric(unlist(c$prob)), digits = 6, trim = TRUE)), collapse = ", ")), ""), collapse = "\n")
ts_parse_cats <- function(txt) { l <- trimws(strsplit(txt %ts_or% "", "\n")[[1]]); l <- l[nzchar(l)]
  lapply(l, function(x) { if (!grepl(":", x, fixed = TRUE)) stop("a line is: NAME: level = probability, level = probability (", x, ")", call. = FALSE)
    nm <- trimws(sub(":.*$", "", x)); p <- trimws(strsplit(sub("^[^:]*:", "", x), ",")[[1]]); p <- p[nzchar(p)]
    if (!grepl("^[A-Za-z][A-Za-z0-9_.]*$", nm)) stop("the name ", nm, ": letters, digits, _ or .", call. = FALSE)
    if (!length(p) || !all(grepl("=", p, fixed = TRUE))) stop(nm, ": each level needs '= probability'", call. = FALSE)
    pr <- suppressWarnings(as.numeric(sub("^[^=]*=", "", p))); if (anyNA(pr)) stop(nm, ": a probability is not a number", call. = FALSE)
    list(name = nm, levels = trimws(sub("=.*$", "", p)), prob = pr) }) }
# every stratum key of the strata_by covariates (all combinations of their levels)
ts_strata_keys <- function(spec) { by <- unlist(spec$strata_by %ts_or% character(0)); if (!length(by)) return(character(0))
  C <- Filter(function(c) c$name %in% by, spec$cats); C <- C[match(by, vapply(C, `[[`, "", "name"))]
  G <- expand.grid(lapply(stats::setNames(C, by), function(c) unlist(c$levels)), stringsAsFactors = FALSE); ts_key(G, by) }
# an example to start from scratch
ts_example <- function() list(n = 500L, seed = 1L, name = "example",
  cats = list(list(name = "SEX", levels = c("M", "F"), prob = c(0.5, 0.5)), list(name = "REGION", levels = c("EU", "US", "ASIA"), prob = c(0.5, 0.3, 0.2))), joint = NULL, strata_by = "SEX",
  conts = list(list(name = "WT", trans = "log", lambda = NA, a = NA, b = NA, min = 40, max = 160, digits = 1), list(name = "AGE", trans = "logit", lambda = NA, a = 18, b = 80, min = NA, max = NA, digits = 0),
               list(name = "CRCL", trans = "log", lambda = NA, a = NA, b = NA, min = 15, max = 250, digits = 0)),
  params = list("(all)" = list(mean = c(log(80), 0, log(100)), sd = c(0.18, 1, 0.3), cor = matrix(c(1, 0, 0.3, 0, 1, -0.5, 0.3, -0.5, 1), 3)),
                "SEX=F" = list(mean = c(log(66), 0, log(88)), sd = c(0.2, 1, 0.3), cor = matrix(c(1, 0, 0.3, 0, 1, -0.5, 0.3, -0.5, 1), 3))))
ts_cov_ui <- function(ns) {
  bslib::layout_sidebar(
    sidebar = bslib::sidebar(width = 500, title = "Trial simulation - 1 Covariates of the simulated subjects",
      div(class = "small text-muted mb-2", "Each continuous covariate is changed into a normal one (log, logit, Box-Cox ...); together they are one multivariate normal with ",
          "means, SDs and correlations. The categorical covariates cut the population into strata, each with its own probability, and if you wish its own ",
          "means, SDs and correlations. Start from a dataset (everything estimated) or from scratch, change anything, simulate, save (with the R script)."),
      bslib::accordion(id = ns("acc"), open = "1 Start",
        bslib::accordion_panel("1 Start",
          radioButtons(ns("start"), NULL, c("From a dataset: estimate everything from it" = "data", "From scratch (an example to change)" = "scratch"), "data"),
          conditionalPanel("input.start == 'data'", ns = ns,
            div(class = "d-flex gap-2 align-items-end", div(style = "flex: 1", textInput(ns("path"), "Dataset (.csv, .xlsx, .xpt ...): one or more rows per subject", "", width = "100%")),
                actionButton(ns("browse"), "Browse ...", class = "btn-outline-primary btn-sm mb-3", icon = icon("folder-open"))),
            uiOutput(ns("est_ui"))),
          conditionalPanel("input.start == 'scratch'", ns = ns, actionButton(ns("new"), "Start from the example (SEX, REGION, WT, AGE, CRCL)", class = "btn-primary btn-sm", icon = icon("file")))),
        bslib::accordion_panel("2 Categorical covariates",
          textAreaInput(ns("cats"), "One per line:  NAME: level = probability, level = probability", "", rows = 4, width = "100%", placeholder = "SEX: M = 0.5, F = 0.5\nREGION: EU = 0.5, US = 0.3, ASIA = 0.2"),
          checkboxInput(ns("joint_on"), "Give the probability of each combination instead (e.g. region depends on sex)", FALSE),
          conditionalPanel("input.joint_on", ns = ns, DT::DTOutput(ns("joint"))),
          actionButton(ns("cats_go"), "Apply", class = "btn-primary btn-sm", icon = icon("check"))),
        bslib::accordion_panel("3 Continuous covariates",
          div(class = "small text-muted mb-1", "Double-click a cell to change it. Transformation: normal, log, logit, boxcox. Logit: the value is between the lower and upper limit. ",
              "Minimum / maximum: a subject outside is drawn again. Decimals: rounding."),
          DT::DTOutput(ns("conts")),
          div(class = "d-flex gap-2 align-items-end mt-2", textInput(ns("c_new"), "New covariate", "", width = "150px"),
              selectInput(ns("c_tr"), "Transformation", TS_TRANS, "log", width = "190px"), actionButton(ns("c_add"), "Add", class = "btn-outline-primary btn-sm mb-3", icon = icon("plus")),
              actionButton(ns("c_rm"), "Remove the selected", class = "btn-outline-secondary btn-sm mb-3", icon = icon("xmark")))),
        bslib::accordion_panel("4 Strata and parameters",
          uiOutput(ns("by_ui")),
          uiOutput(ns("stratum_ui")),
          div(class = "small text-muted mb-1", "Mean and SD on the transformed scale (log, logit ...). Or type the typical value (natural scale): the mean follows. 90 % of the subjects fall between P5 and P95."),
          DT::DTOutput(ns("pars")),
          div(class = "small fw-bold mt-2", "Correlations (transformed scale)"), DT::DTOutput(ns("cor")),
          div(class = "pk-btns mt-2", actionButton(ns("own"), "Give this stratum its own parameters", class = "btn-outline-primary btn-sm", icon = icon("code-branch")),
              actionButton(ns("same"), "Same as all subjects", class = "btn-outline-secondary btn-sm", icon = icon("equals")),
              actionButton(ns("fixcor"), "Make the correlations possible", class = "btn-outline-secondary btn-sm", icon = icon("wrench")))),
        bslib::accordion_panel("5 Simulate and save",
          div(class = "d-flex gap-2", numericInput(ns("n"), "Subjects", 500, min = 1, step = 100), numericInput(ns("seed"), "Seed", 1, min = 1)),
          actionButton(ns("sim"), "Simulate", class = "btn-success btn-sm", icon = icon("play")), tags$hr(),
          textInput(ns("name"), "Name", "covariates_1"),
          actionButton(ns("save"), "Save: specification, R script and simulated subjects", class = "btn-primary btn-sm", icon = icon("floppy-disk")), uiOutput(ns("saved")),
          selectInput(ns("open_f"), "Open a saved specification", NULL, width = "100%"),
          actionButton(ns("open"), "Open", class = "btn-outline-primary btn-sm", icon = icon("folder-open"))))),
    div(uiOutput(ns("msg")),
        bslib::navset_card_tab(id = ns("vtab"),
          bslib::nav_panel("Summary", div(class = "small text-muted", "Target (what you asked) against simulated, per stratum. Means and SDs on the transformed scale."),
                           DT::DTOutput(ns("sum_c")), DT::DTOutput(ns("sum_k"))),
          bslib::nav_panel("Plots", selectInput(ns("p_cov"), "Covariate", NULL), plotOutput(ns("p_hist"), height = "320px"), plotOutput(ns("p_pairs"), height = "520px")),
          bslib::nav_panel("Subjects", DT::DTOutput(ns("subj"))),
          bslib::nav_panel("Specification", verbatimTextOutput(ns("spec_txt"))))))
}
ts_server <- function(id, project_dir = function() NULL, final = NULL) moduleServer(id, function(input, output, session) { ns <- session$ns
  rv <- reactiveValues(spec = NULL, sim = NULL, data = NULL, stratum = "(all)", saved_n = 0)
  folder <- reactive({ p <- project_dir(); file.path(if (is.null(p) || !nzchar(p)) file.path(Sys.getenv("PKWF_HOME", tempdir()), "trial_simulation_no_project") else p, "trial_simulation") })
  note <- function(m, type = "error") showNotification(m, type = type, duration = if (type == "error") 10 else 5)
  mdl <- ts_model_logic(input, output, session, rv, folder, note)                            # step 2: the model
  des <- ts_design_logic(input, output, session, rv, folder, note, mdl)                      # step 3: the design
  epl <- ts_endpoint_logic(input, output, session, rv, folder, note, des)                    # step 4: the clinical endpoint
  ael <- ts_ae_logic(input, output, session, rv, folder, note, epl)                         # step 5: adverse events
  ts_drop_logic(input, output, session, rv, folder, note, epl, ael)                          # step 6: dropout
  ts_enr_logic(input, output, session, rv, folder, note, epl)                                # step 7: enrollment across sites
  cnames <- reactive(vapply(rv$spec$conts %ts_or% list(), `[[`, "", "name"))
  set_spec <- function(s) { rv$spec <- s; updateTextAreaInput(session, "cats", value = ts_cats_text(s$cats)); updateCheckboxInput(session, "joint_on", value = !is.null(s$joint) && length(s$joint) > 0)
    updateNumericInput(session, "n", value = s$n %ts_or% 500); updateNumericInput(session, "seed", value = s$seed %ts_or% 1); rv$sim <- NULL
    if (!rv$stratum %in% c("(all)", ts_strata_keys(s))) rv$stratum <- "(all)" }
  # ---- 1 start
  fd_last <- NULL                                            # the final dataset of the project: proposed here
  if (!is.null(final)) observe({ p <- final()$path; s <- isolate(input$path) %ts_or% ""; if (length(p) && file.exists(p) && (!nzchar(s) || identical(s, fd_last))) { fd_last <<- p; updateTextInput(session, "path", value = p) } })
  observeEvent(input$browse, { if (!exists("native_pick")) { note("Type or paste the full path.", "message"); return() }
    later::later(function() withReactiveDomain(session, { p <- native_pick("file", isolate(input$path) %ts_or% "", "Select a dataset"); if (!is.na(p) && nzchar(p)) updateTextInput(session, "path", value = p) }), delay = 0.3) })
  observeEvent(input$path, { p <- gsub('^"|"$', "", trimws(input$path %ts_or% "")); rv$data <- NULL; if (!nzchar(p) || !file.exists(p)) return()
    rd <- if (exists("dt_read")) dt_read else function(f) utils::read.csv(f, na.strings = c(".", "", "NA"), stringsAsFactors = FALSE, check.names = FALSE)
    d <- tryCatch(rd(p), error = function(e) conditionMessage(e)); if (is.character(d)) { note(d); return() }; rv$data <- d })
  output$est_ui <- renderUI({ d <- rv$data; if (is.null(d)) return(div(class = "small text-muted", "Choose a dataset."))
    nm <- names(d); nu <- vapply(d, function(v) length(unique(v[!is.na(v)])), 0L); isn <- vapply(d, function(v) is.numeric(v) || !anyNA(suppressWarnings(as.numeric(v[!is.na(v)]))), TRUE)
    idc <- intersect(c("ID", "SUBJ", "USUBJID", "Subject"), nm)[1] %ts_or% ""; skip <- c(idc, "TIME", "DV", "AMT", "EVID", "MDV", "CMT", "TAD", "TAFD", "CObs", "CONC")
    catg <- setdiff(nm[!isn | nu <= 6], skip); cont <- setdiff(nm[isn & nu > 6], skip)
    tagList(div(class = "small", sprintf("%d rows, %d columns.", nrow(d), ncol(d))),
      selectInput(ns("e_id"), "Subject column (one row per subject is kept)", c("(one row = one subject)" = "", nm), idc, width = "100%"),
      selectizeInput(ns("e_cat"), "Categorical covariates", nm, catg, multiple = TRUE, width = "100%"),
      selectizeInput(ns("e_con"), "Continuous covariates", nm, cont, multiple = TRUE, width = "100%"),
      selectizeInput(ns("e_by"), "Strata with their own means, SDs and correlations (categorical)", nm, intersect("SEX", catg), multiple = TRUE, width = "100%"),
      checkboxInput(ns("e_joint"), "Probabilities of the combinations of the categories (keeps how they go together)", TRUE),
      radioButtons(ns("e_tr"), "Transformation of the continuous covariates", c("log when all values are > 0, else none" = "auto", "Box-Cox (lambda estimated for each)" = "boxcox", "none (normal)" = "normal"), "auto"),
      actionButton(ns("est"), "Estimate", class = "btn-primary btn-sm", icon = icon("calculator"))) })
  observeEvent(input$est, { d <- rv$data; req(d); con <- input$e_con %ts_or% character(0); cat <- input$e_cat %ts_or% character(0)
    if (length(intersect(con, cat))) { note(paste("A covariate cannot be both categorical and continuous:", paste(intersect(con, cat), collapse = ", "))); return() }
    tr <- if (input$e_tr == "auto") character(0) else stats::setNames(rep(input$e_tr, length(con)), con)
    s <- tryCatch(ts_estimate(d, cats = cat, conts = con, trans = tr, strata_by = intersect(input$e_by %ts_or% character(0), cat), joint = isTRUE(input$e_joint), id = input$e_id %ts_or% "", n = input$n %ts_or% 500, seed = input$seed %ts_or% 1),
                  error = function(e) conditionMessage(e)); if (is.character(s)) { note(s); return() }
    s$name <- sub("\\.[^.]*$", "", basename(input$path)); set_spec(s); note(sprintf("Estimated from %d subjects: %d categorical, %d continuous, %d strata.", if (nzchar(input$e_id %ts_or% "")) length(unique(d[[input$e_id]])) else nrow(d),
      length(cat), length(con), length(s$params) - 1L), "message"); bslib::accordion_panel_open("acc", "4 Strata and parameters") })
  observeEvent(input$new, { set_spec(ts_example()); bslib::accordion_panel_open("acc", "2 Categorical covariates") })
  # ---- 2 categorical
  joint_df <- reactive({ s <- rv$spec; if (is.null(s)) return(NULL); if (!is.null(s$joint) && length(s$joint)) return(as.data.frame(s$joint, stringsAsFactors = FALSE))
    G <- ts_cells(s); if (!length(s$cats)) return(NULL); names(G)[names(G) == ".p"] <- "prob"; G$prob <- signif(G$prob, 6); G })
  output$joint <- DT::renderDT({ J <- joint_df(); req(J); DT::datatable(J, rownames = FALSE, selection = "none", options = list(dom = "t", pageLength = 100),
    editable = list(target = "cell", disable = list(columns = which(names(J) != "prob") - 1L))) })
  observeEvent(input$joint_cell_edit, { J <- joint_df(); e <- input$joint_cell_edit; J[e$row, e$col + 1L] <- suppressWarnings(as.numeric(e$value)); s <- rv$spec; s$joint <- J; rv$spec <- s })
  observeEvent(input$cats_go, { s <- rv$spec %ts_or% list(n = input$n, seed = input$seed, cats = list(), conts = list(), strata_by = character(0), params = list("(all)" = list(mean = numeric(0), sd = numeric(0), cor = matrix(numeric(0), 0, 0))))
    C <- tryCatch(ts_parse_cats(input$cats), error = function(e) conditionMessage(e)); if (is.character(C)) { note(C); return() }
    old <- vapply(s$cats, function(c) paste(c$name, paste(unlist(c$levels), collapse = ",")), ""); s$cats <- C
    if (!isTRUE(input$joint_on)) s$joint <- NULL else if (is.null(s$joint) || !identical(old, vapply(C, function(c) paste(c$name, paste(unlist(c$levels), collapse = ",")), ""))) { G <- ts_cells(modifyList(s, list(joint = NULL))); names(G)[names(G) == ".p"] <- "prob"; s$joint <- G }
    s$strata_by <- intersect(unlist(s$strata_by), vapply(C, `[[`, "", "name")); keep <- c("(all)", ts_strata_keys(s)); s$params <- s$params[intersect(names(s$params), keep)]
    rv$spec <- s; rv$sim <- NULL; e <- ts_check(s); if (length(e)) note(paste(e, collapse = "\n"), "warning") else note("Categorical covariates applied.", "message") })
  # ---- 3 continuous
  cont_df <- reactive({ C <- rv$spec$conts; if (!length(C)) return(data.frame(Name = character(0)))
    g <- function(k) vapply(C, function(c) as.numeric(c[[k]] %ts_or% NA), 0)
    data.frame(Name = vapply(C, `[[`, "", "name"), Transformation = vapply(C, `[[`, "", "trans"), lambda = g("lambda"), `Lower limit (logit)` = g("a"), `Upper limit (logit)` = g("b"),
               Minimum = g("min"), Maximum = g("max"), Decimals = g("digits"), check.names = FALSE, stringsAsFactors = FALSE) })
  output$conts <- DT::renderDT(DT::datatable(cont_df(), rownames = FALSE, selection = "single", options = list(dom = "t", pageLength = 50, scrollX = TRUE),
    editable = list(target = "cell", disable = list(columns = 0L))))
  observeEvent(input$conts_cell_edit, { e <- input$conts_cell_edit; s <- rv$spec; i <- e$row; k <- c("name", "trans", "lambda", "a", "b", "min", "max", "digits")[e$col + 1L]; v <- trimws(e$value)
    if (k == "trans") { if (!v %in% TS_TRANS) { note("Transformation: normal, log, logit or boxcox."); rv$spec <- s; return() }; s$conts[[i]]$trans <- v
      if (v == "boxcox" && !is.finite(s$conts[[i]]$lambda %ts_or% NA)) s$conts[[i]]$lambda <- 1 }
    else s$conts[[i]][[k]] <- if (nzchar(v)) suppressWarnings(as.numeric(v)) else NA
    rv$spec <- s; rv$sim <- NULL })
  resize <- function(s, keep, add = 0L) { for (k in names(s$params)) { p <- ts_par_raw(s$params[[k]], length(keep) - add)
      m <- c(p$mean[keep[keep > 0]], rep(0, add)); sd <- c(p$sd[keep[keep > 0]], rep(1, add)); R <- diag(length(m)); kk <- keep[keep > 0]; if (length(kk)) R[seq_along(kk), seq_along(kk)] <- p$cor[kk, kk]
      s$params[[k]] <- list(mean = m, sd = sd, cor = R) }; s }
  ts_par_raw <- function(p, k) list(mean = as.numeric(unlist(p$mean))[seq_len(k)], sd = as.numeric(unlist(p$sd))[seq_len(k)],
                                   cor = if (k) matrix(as.numeric(if (is.matrix(p$cor)) p$cor else unlist(p$cor)), k) else matrix(numeric(0), 0, 0))
  observeEvent(input$c_add, { s <- rv$spec %ts_or% list(n = input$n, seed = input$seed, cats = list(), conts = list(), strata_by = character(0), params = list("(all)" = list(mean = numeric(0), sd = numeric(0), cor = matrix(numeric(0), 0, 0))))
    nm <- trimws(input$c_new %ts_or% ""); if (!grepl("^[A-Za-z][A-Za-z0-9_.]*$", nm)) { note("The name: letters, digits, _ or . (starting with a letter)."); return() }
    if (nm %in% c(cnames(), vapply(s$cats, `[[`, "", "name"))) { note(paste(nm, "is already a covariate.")); return() }
    tr <- input$c_tr; k <- length(s$conts); s$conts[[k + 1L]] <- list(name = nm, trans = tr, lambda = if (tr == "boxcox") 1 else NA, a = if (tr == "logit") 0 else NA, b = if (tr == "logit") 1 else NA, min = NA, max = NA, digits = NA)
    s <- resize(s, seq_len(k), 1L); rv$spec <- s; rv$sim <- NULL; updateTextInput(session, "c_new", value = "")
    note(sprintf("%s added: set its mean and SD (panel 4)%s.", nm, if (tr == "logit") " and its logit limits" else ""), "message") })
  observeEvent(input$c_rm, { i <- input$conts_rows_selected; s <- rv$spec; if (!length(i) || is.null(s)) { note("Select a row first.", "message"); return() }
    k <- length(s$conts); s$conts <- s$conts[-i]; s <- resize(s, setdiff(seq_len(k), i)); rv$spec <- s; rv$sim <- NULL })
  # ---- 4 strata and parameters
  output$by_ui <- renderUI({ s <- rv$spec; ch <- vapply(s$cats %ts_or% list(), `[[`, "", "name")
    selectizeInput(ns("by"), "Strata with their own parameters: the categorical covariates that change the continuous ones", ch, unlist(s$strata_by), multiple = TRUE, width = "100%") })
  observeEvent(input$by, ignoreNULL = FALSE, ignoreInit = TRUE, { s <- rv$spec; req(s); b <- input$by %ts_or% character(0); if (identical(b, unlist(s$strata_by) %ts_or% character(0))) return()
    s$strata_by <- b; keep <- c("(all)", ts_strata_keys(s)); gone <- setdiff(names(s$params), keep); s$params <- s$params[intersect(names(s$params), keep)]
    if (length(gone)) note(paste("Parameters dropped for:", paste(gone, collapse = ", ")), "warning"); rv$spec <- s; rv$sim <- NULL })
  output$stratum_ui <- renderUI({ s <- rv$spec; req(s); k <- ts_strata_keys(s); lab <- ifelse(k %in% names(s$params), paste(k, "(own parameters)"), paste(k, "(same as all)"))
    selectInput(ns("stratum"), "Show the parameters of", c("All subjects (and every stratum without its own)" = "(all)", stats::setNames(k, lab)), rv$stratum, width = "100%") })
  observeEvent(input$stratum, rv$stratum <- input$stratum)
  cur <- reactive({ s <- rv$spec; req(s, length(s$conts)); k <- rv$stratum; list(key = if (k %in% names(s$params)) k else "(all)", own = k %in% names(s$params), p = ts_par(s, if (k %in% names(s$params)) k else "(all)")) })
  output$pars <- DT::renderDT({ x <- cur(); C <- rv$spec$conts
    q <- function(z) vapply(seq_along(C), function(i) ts_itr(z[i], C[[i]]), 0)
    d <- data.frame(Covariate = names(x$p$mean), `Mean (transformed)` = signif(x$p$mean, 6), `SD (transformed)` = signif(x$p$sd, 6), `Typical value` = signif(q(x$p$mean), 4),
                    P5 = signif(q(x$p$mean - 1.6449 * x$p$sd), 4), P95 = signif(q(x$p$mean + 1.6449 * x$p$sd), 4), check.names = FALSE)
    DT::datatable(d, rownames = FALSE, selection = "none", caption = if (!x$own && rv$stratum != "(all)") "This stratum uses the parameters of all subjects: click 'Give this stratum its own parameters' to change them.",
      options = list(dom = "t", pageLength = 50), editable = if (x$own) list(target = "cell", disable = list(columns = c(0L, 4L, 5L))) else FALSE) })
  observeEvent(input$pars_cell_edit, { e <- input$pars_cell_edit; s <- rv$spec; k <- cur()$key; v <- suppressWarnings(as.numeric(e$value)); i <- e$row
    if (is.na(v)) { note("A number, please."); rv$spec <- s; return() }; p <- ts_par(s, k)
    if (e$col == 1L) p$mean[i] <- v else if (e$col == 2L) { if (v <= 0) { note("The SD must be > 0."); rv$spec <- s; return() }; p$sd[i] <- v }
    else if (e$col == 3L) { cv <- s$conts[[i]]; if (!ts_domain_ok(v, cv)) { note("This value is outside the range of the transformation."); rv$spec <- s; return() }; p$mean[i] <- ts_tr(v, cv) }
    s$params[[k]] <- list(mean = unname(p$mean), sd = unname(p$sd), cor = unname(p$cor)); rv$spec <- s; rv$sim <- NULL })
  output$cor <- DT::renderDT({ x <- cur(); R <- round(x$p$cor, 4); d <- data.frame(Covariate = rownames(R), R, check.names = FALSE)
    DT::datatable(d, rownames = FALSE, selection = "none", options = list(dom = "t", pageLength = 50, scrollX = TRUE), editable = if (x$own) list(target = "cell", disable = list(columns = 0L)) else FALSE) })
  observeEvent(input$cor_cell_edit, { e <- input$cor_cell_edit; s <- rv$spec; k <- cur()$key; v <- suppressWarnings(as.numeric(e$value)); i <- e$row; j <- e$col
    if (is.na(v) || abs(v) > 1 || (i == j && v != 1)) { note("A correlation is between -1 and 1 (1 on the diagonal)."); rv$spec <- s; return() }
    p <- ts_par(s, k); p$cor[i, j] <- p$cor[j, i] <- v; s$params[[k]] <- list(mean = unname(p$mean), sd = unname(p$sd), cor = unname(p$cor)); rv$spec <- s; rv$sim <- NULL })
  observeEvent(input$own, { s <- rv$spec; k <- rv$stratum; if (is.null(s) || k == "(all)") { note("Choose a stratum first (above).", "message"); return() }
    p <- ts_par(s, "(all)"); s$params[[k]] <- list(mean = unname(p$mean), sd = unname(p$sd), cor = unname(p$cor)); rv$spec <- s; note(paste(k, "now has its own parameters (a copy of those of all subjects): change them."), "message") })
  observeEvent(input$same, { s <- rv$spec; k <- rv$stratum; if (is.null(s) || k == "(all)") return(); s$params[[k]] <- NULL; rv$spec <- s; rv$sim <- NULL })
  observeEvent(input$fixcor, { s <- rv$spec; req(s); for (k in names(s$params)) { p <- ts_par(s, k); s$params[[k]]$cor <- unname(round(ts_fix_cor(p$cor), 4)) }; rv$spec <- s
    e <- ts_check(s); note(if (length(e)) paste(e, collapse = "\n") else "The correlations are now possible (the nearest possible ones).", if (length(e)) "warning" else "message") })
  # ---- 5 simulate, save, open
  observeEvent(input$sim, { s <- rv$spec; if (is.null(s)) { note("Start from a dataset or from the example first (panel 1)."); return() }
    s$n <- as.integer(input$n %ts_or% 500); s$seed <- as.integer(input$seed %ts_or% 1); rv$spec <- s
    t0 <- Sys.time(); x <- tryCatch(ts_simulate(s), error = function(e) conditionMessage(e)); if (is.character(x)) { note(x); return() }
    rv$sim <- x; note(sprintf("%d subjects simulated in %.1f s.", nrow(x), as.numeric(difftime(Sys.time(), t0, units = "secs"))), "message"); bslib::nav_select("vtab", "Summary") })
  observe({ f <- list.files(folder(), "\\.json$", full.names = TRUE); rv$saved_n; updateSelectInput(session, "open_f", choices = stats::setNames(f, sub("\\.json$", "", basename(f)))) })
  observeEvent(input$save, { s <- rv$spec; nm <- trimws(input$name %ts_or% ""); if (!grepl("^[A-Za-z][A-Za-z0-9_.-]*$", nm)) { note("The name: letters, digits, _ . -"); return() }
    if (is.null(s)) { note("Nothing to save yet."); return() }; s$name <- nm; s$n <- as.integer(input$n %ts_or% 500); s$seed <- as.integer(input$seed %ts_or% 1)
    x <- tryCatch(ts_simulate(s), error = function(e) conditionMessage(e)); if (is.character(x)) { note(x); return() }
    fd <- folder(); dir.create(fd, recursive = TRUE, showWarnings = FALSE); jf <- ts_save(s, file.path(fd, paste0(nm, ".json"))); cf <- file.path(fd, paste0(nm, ".csv")); utils::write.csv(x, cf, row.names = FALSE)
    sf <- file.path(fd, paste0(nm, ".R")); writeLines(ts_script(ts_load(jf), TS_FILE, cf), sf, useBytes = TRUE); rv$spec <- s; rv$sim <- x; rv$saved_n <- rv$saved_n + 1
    output$saved <- renderUI(div(class = "small mt-2", "Saved in ", tags$code(fd), ":", tags$ul(tags$li(basename(jf), " (the specification)"), tags$li(basename(sf), " (the R script: Source it to draw the same subjects)"),
                                                                                tags$li(basename(cf), sprintf(" (%d simulated subjects)", nrow(x)))))) })
  observeEvent(input$open, { f <- input$open_f; if (!length(f) || !file.exists(f)) return(); s <- tryCatch(ts_load(f), error = function(e) conditionMessage(e)); if (is.character(s)) { note(s); return() }
    set_spec(s); updateTextInput(session, "name", value = s$name %ts_or% sub("\\.json$", "", basename(f))); note(paste("Opened", basename(f)), "message") })
  # ---- the right side
  output$msg <- renderUI({ s <- rv$spec; if (is.null(s)) return(div(class = "alert alert-info small", "Start in panel 1: from a dataset, or from the example."))
    e <- ts_check(s); if (length(e)) div(class = "alert alert-danger small", tags$b("To fix before simulating:"), tags$ul(lapply(e, tags$li)))
    else div(class = "alert alert-success small py-2", sprintf("%d categorical, %d continuous covariates; %d strata with their own parameters. Ready to simulate.", length(s$cats), length(s$conts), length(s$params) - 1L)) })
  output$sum_c <- DT::renderDT({ x <- rv$sim; req(x); r <- ts_summary(x, rv$spec); for (k in names(r)) if (is.numeric(r[[k]])) r[[k]] <- signif(r[[k]], 4)
    DT::datatable(r, rownames = FALSE, options = list(dom = "t", pageLength = 200, scrollX = TRUE)) })
  output$sum_k <- DT::renderDT({ x <- rv$sim; req(x); r <- ts_cat_summary(x, rv$spec); req(r); r$Target <- signif(r$Target, 4); r$Simulated <- signif(r$Simulated, 4)
    DT::datatable(r, rownames = FALSE, caption = "Categories: probability of each combination", options = list(dom = "t", pageLength = 200)) })
  observe(updateSelectInput(session, "p_cov", choices = cnames()))
  output$p_hist <- renderPlot({ x <- rv$sim; k <- input$p_cov; req(x, k %in% names(x)); by <- unlist(rv$spec$strata_by); g <- if (length(by)) ts_key(x, by) else rep("all", nrow(x))
    u <- sort(unique(g)); cl <- grDevices::hcl.colors(max(2, length(u)), "Dark 3")[seq_along(u)]; br <- pretty(range(x[[k]]), 40)
    graphics::par(mar = c(4, 4, 1, 1)); h <- lapply(u, function(v) graphics::hist(x[[k]][g == v], breaks = br, plot = FALSE))
    graphics::plot(NA, xlim = range(br), ylim = c(0, max(vapply(h, function(z) max(z$density), 0))), xlab = k, ylab = "Density")
    for (i in seq_along(u)) graphics::lines(h[[i]]$mids, h[[i]]$density, type = "s", col = cl[i], lwd = 2); graphics::legend("topright", u, col = cl, lwd = 2, bty = "n") })
  output$p_pairs <- renderPlot({ x <- rv$sim; nm <- cnames(); req(x, length(nm) >= 2); w <- if (nrow(x) > 3000) sample(nrow(x), 3000) else seq_len(nrow(x))
    by <- unlist(rv$spec$strata_by); g <- if (length(by)) ts_key(x, by) else rep("all", nrow(x)); u <- sort(unique(g)); cl <- grDevices::hcl.colors(max(2, length(u)), "Dark 3")[seq_along(u)]
    graphics::pairs(x[w, nm], col = grDevices::adjustcolor(cl[match(g[w], u)], 0.5), pch = 16, cex = 0.5, gap = 0.3) })
  output$subj <- DT::renderDT({ x <- rv$sim; req(x); DT::datatable(x, rownames = FALSE, filter = "top", options = list(pageLength = 15, scrollX = TRUE)) })
  output$spec_txt <- renderText({ s <- rv$spec; req(s); paste(utils::capture.output(utils::str(s, give.attr = FALSE, vec.len = 6)), collapse = "\n") })
})

# ---- the tab: 1 Covariates | 2 Model (more steps will come: design, endpoints, adverse events, enrollment, dropout)
ts_ui <- function(id) { ns <- NS(id)
  bslib::navset_underline(id = ns("step"),
    bslib::nav_panel("1  Covariates", ts_cov_ui(ns)),
    bslib::nav_panel("2  Model", ts_model_ui(ns)),
    bslib::nav_panel("3  Design", ts_design_ui(ns)),
    bslib::nav_panel("4  Endpoint", ts_endpoint_ui(ns)),
    bslib::nav_panel("5  Adverse events", ts_ae_ui(ns)),
    bslib::nav_panel("6  Dropout", ts_drop_ui(ns)),
    bslib::nav_panel("7  Enrollment", ts_enr_ui(ns))) }
ts_model_ui <- function(ns) bslib::layout_sidebar(
  sidebar = bslib::sidebar(width = 500, title = "Trial simulation - 2 The model used for the simulation",
    div(class = "small text-muted mb-2", "The model that will generate the responses of the simulated subjects: its structure, fixed effects, random effects ",
        "(between subjects and between occasions) and residual error. Take a finished fit (its final estimates), or a model of your project or of the Library ",
        "(drawn or changed in the Model builder), then set the values. The NLME engine simulates it, exactly as Phoenix would."),
    bslib::accordion(id = ns("macc"), open = "A Model",
      bslib::accordion_panel("A Model",
        radioButtons(ns("m_src"), NULL, c("A finished fit of the project (final estimates)" = "fit", "A model of the project or of the Library" = "file", "PML code (paste)" = "code"), "fit"),
        conditionalPanel("input.m_src == 'fit'", ns = ns, selectInput(ns("m_fit"), "Fit", NULL, width = "100%")),
        conditionalPanel("input.m_src == 'file'", ns = ns, selectInput(ns("m_file"), "Model", NULL, width = "100%"),
          div(class = "small text-muted mb-2", "To draw a new model or change one: the Model builder (tab 4); save it there, then click Refresh.")),
        conditionalPanel("input.m_src == 'code'", ns = ns, textAreaInput(ns("m_code"), NULL, "", rows = 8, width = "100%", placeholder = "test(){ ... }")),
        div(class = "pk-btns", actionButton(ns("m_load"), "Use this model", class = "btn-primary btn-sm", icon = icon("check")),
            actionButton(ns("m_refresh"), "Refresh the lists", class = "btn-outline-secondary btn-sm", icon = icon("rotate")),
            actionButton(ns("m_builder"), "Open the Model builder", class = "btn-outline-secondary btn-sm", icon = icon("diagram-project")))),
      bslib::accordion_panel("B Values for the simulation",
        div(class = "small text-muted mb-1", "Double-click a value to change it."),
        div(class = "small fw-bold", "Fixed effects"), DT::DTOutput(ns("m_fx")),
        div(class = "small fw-bold mt-2", "Random effects: variances and covariances (omega)"),
        div(class = "small text-muted", "IOV = one eta per occasion with the same variance (change the first). On a log scale (exp(eta)), CV % is about 100 x sqrt(variance)."),
        DT::DTOutput(ns("m_om")),
        div(class = "small fw-bold mt-2", "Residual error (SD)"), DT::DTOutput(ns("m_sg"))),
      bslib::accordion_panel("C Covariates of the model",
        div(class = "small text-muted mb-1", "Each covariate of the model takes a covariate simulated in step 1 (or one value for everybody). A categorical covariate of ",
            "the model uses codes: give them (e.g. M = 0, F = 1). An occasion covariate is set by the design."),
        uiOutput(ns("m_cov_ui"))),
      bslib::accordion_panel("D Test the model",
        div(class = "small text-muted mb-1", "A quick simulation with one regimen, to see that the model and the values behave. The trial design (regimens, cohorts, ",
            "sampling times) is the next step."),
        div(class = "d-flex gap-2", numericInput(ns("t_amt"), "Amount", 100, min = 0), numericInput(ns("t_tau"), "Interval", 24, min = 0.001), numericInput(ns("t_n"), "Doses", 1, min = 1, step = 1)),
        div(class = "d-flex gap-2", selectInput(ns("t_dp"), "Dose into", NULL), numericInput(ns("t_dur"), "Infusion duration", 0, min = 0), numericInput(ns("t_end"), "End time (blank = last interval)", NA, min = 0)),
        div(class = "d-flex gap-2", numericInput(ns("t_nsub"), "Subjects", 100, min = 1, step = 50), numericInput(ns("t_seed"), "Seed", 1, min = 1)),
        checkboxInput(ns("t_iiv"), "Between-subject variability (unticked: each subject = the typical subject of its covariates)", TRUE),
        checkboxInput(ns("t_occ"), "A new occasion at each dose (IOV)", TRUE),
        actionButton(ns("t_run"), "Simulate (NLME engine, about 20 s)", class = "btn-success btn-sm", icon = icon("play"))),
      bslib::accordion_panel("E Save",
        textInput(ns("m_name"), "Name", "model_1"),
        actionButton(ns("m_save"), "Save: the model with its values, the settings and the R script", class = "btn-primary btn-sm", icon = icon("floppy-disk")), uiOutput(ns("m_saved")),
        selectInput(ns("m_open_f"), "Open a saved model", NULL, width = "100%"), actionButton(ns("m_open"), "Open", class = "btn-outline-primary btn-sm", icon = icon("folder-open"))))),
  div(uiOutput(ns("m_msg")),
    bslib::navset_card_tab(id = ns("mtab"),
      bslib::nav_panel("Test simulation", selectInput(ns("t_out"), "Output", NULL), checkboxInput(ns("t_log"), "Log scale", FALSE), plotOutput(ns("t_plot"), height = "420px"),
                       div(class = "small text-muted", "Line = median, band = 5th - 95th percentile of the simulated subjects."), DT::DTOutput(ns("t_tab"))),
      bslib::nav_panel("Model code (with the values)", verbatimTextOutput(ns("m_pml"))))))

ts_model_logic <- function(input, output, session, rv, folder, note) { ns <- session$ns
  mv <- reactiveValues(pml = NULL, src = "", sim = NULL, files = NULL)
  minfo <- reactive({ req(mv$pml); ts_model_read(mv$pml) })
  # the lists: fits of the project, models of the project and of the Library
  fits <- reactive({ input$m_refresh; p <- dirname(folder()); f <- list.files(p, "^theta\\.csv$", recursive = TRUE, full.names = TRUE)
    d <- dirname(f); d <- d[file.exists(file.path(d, "fitted_model.mmdl")) | file.exists(file.path(d, "test.mdl"))]; d <- d[order(file.mtime(d), decreasing = TRUE)]
    stats::setNames(d, sub(paste0("^", gsub("([.\\\\+*?^$()])", "\\\\\\1", normalizePath(p, winslash = "/")), "/?"), "", normalizePath(d, winslash = "/"))) })
  observe({ updateSelectInput(session, "m_fit", choices = fits())
    mf <- if (exists("mb_model_files")) tryCatch(mb_model_files(), error = function(e) list()) else list(); updateSelectInput(session, "m_file", choices = mf) })
  observeEvent(input$m_builder, bslib::nav_select("main_nav", "4  Model builder", session = session$rootScope()))
  load_pml <- function(p, src) { m <- tryCatch(ts_model_read(p), error = function(e) conditionMessage(e)); if (is.character(m)) { note(m); return() }
    if (!nrow(m$fixef)) { note("No fixed effect found: is this PML code?"); return() }
    mv$pml <- p; mv$src <- src; mv$sim <- NULL; updateSelectInput(session, "t_dp", choices = m$doses, selected = m$doses[1])
    note(sprintf("Model: %d fixed effects, %d etas, %d residual SD(s), %d covariate(s), dose point(s) %s.", nrow(m$fixef), nrow(m$omega), nrow(m$sigma), nrow(m$covs), paste(m$doses, collapse = ", ")), "message")
    bslib::accordion_panel_open("macc", "B Values for the simulation") }
  observeEvent(input$m_load, { s <- input$m_src
    if (s == "fit") { d <- input$m_fit; if (!length(d) || !nzchar(d)) { note("No finished fit in this project."); return() }
      p <- tryCatch(ts_model_from_fit(d), error = function(e) conditionMessage(e)); if (length(p) == 1 && !grepl("\\{", p)) { note(p); return() }; load_pml(p, paste("fit", basename(d))) }
    else if (s == "file") { f <- input$m_file; if (!length(f) || !file.exists(f)) { note("Choose a model."); return() }
      p <- if (exists("mb_model_text")) mb_model_text(f) else readLines(f, warn = FALSE); load_pml(p, paste("model", basename(f))) }
    else { p <- strsplit(input$m_code %ts_or% "", "\n")[[1]]; if (!any(grepl("\\{", p))) { note("Paste the PML code: name(){ ... }"); return() }; load_pml(p, "pasted code") } })
  # ---- values
  output$m_fx <- DT::renderDT({ m <- minfo(); d <- data.frame(`Fixed effect` = m$fixef$name, Value = signif(m$fixef$value, 6), Lower = m$fixef$lower, Upper = m$fixef$upper, check.names = FALSE)
    DT::datatable(d, rownames = FALSE, selection = "none", options = list(dom = "t", pageLength = 100), editable = list(target = "cell", disable = list(columns = c(0L, 2L, 3L)))) })
  observeEvent(input$m_fx_cell_edit, { e <- input$m_fx_cell_edit; m <- minfo(); v <- suppressWarnings(as.numeric(e$value)); n <- m$fixef$name[e$row]
    if (!is.finite(v)) { note("A number, please."); mv$pml <- mv$pml; return() }
    if ((is.finite(m$fixef$lower[e$row]) && v <= m$fixef$lower[e$row]) || (is.finite(m$fixef$upper[e$row]) && v >= m$fixef$upper[e$row])) { note(paste(n, "must stay between its bounds.")); mv$pml <- mv$pml; return() }
    mv$pml <- ts_model_set(mv$pml, fixef = stats::setNames(v, n)); mv$sim <- NULL })
  om_df <- reactive({ m <- minfo(); O <- m$omega; if (!length(O)) return(NULL); d <- data.frame(Eta = rownames(O), round(O, 6), check.names = FALSE)
    d$`CV % (log scale)` <- round(100 * sqrt(pmax(diag(O), 0)), 1); d$Note <- ifelse(rownames(O) %in% names(m$same), paste("IOV: same as", m$same[rownames(O)]), ""); d })
  output$m_om <- DT::renderDT({ d <- om_df(); req(d); DT::datatable(d, rownames = FALSE, selection = "none", options = list(dom = "t", pageLength = 100, scrollX = TRUE),
    editable = list(target = "cell", disable = list(columns = c(0L, ncol(d) - 2L, ncol(d) - 1L)))) })
  observeEvent(input$m_om_cell_edit, { e <- input$m_om_cell_edit; m <- minfo(); O <- m$omega; i <- e$row; j <- e$col; v <- suppressWarnings(as.numeric(e$value))
    en <- rownames(O); if (en[i] %in% names(m$same) || en[j] %in% names(m$same)) { note("An IOV eta of a later occasion follows the first one: change the first."); mv$pml <- mv$pml; return() }
    if (!is.finite(v) || (i == j && v < 0)) { note("A variance >= 0 (or a covariance)."); mv$pml <- mv$pml; return() }
    if (i != j && O[i, j] == 0 && !ts_same_block(mv$pml, en[i], en[j])) { note("These two etas are not in the same block: a covariance needs block(...) in the model (Model builder or code)."); mv$pml <- mv$pml; return() }
    O[i, j] <- O[j, i] <- v; ev <- min(eigen(O, symmetric = TRUE, only.values = TRUE)$values)
    if (ev < -1e-10) { note("This covariance is too large for the two variances (the correlation would be beyond -1 or 1)."); mv$pml <- mv$pml; return() }
    mv$pml <- ts_model_set(mv$pml, omega = O); mv$sim <- NULL })
  output$m_sg <- DT::renderDT({ m <- minfo(); req(nrow(m$sigma)); DT::datatable(data.frame(`Residual error` = m$sigma$name, SD = signif(m$sigma$value, 6), check.names = FALSE), rownames = FALSE, selection = "none",
    options = list(dom = "t"), editable = list(target = "cell", disable = list(columns = 0L))) })
  observeEvent(input$m_sg_cell_edit, { e <- input$m_sg_cell_edit; m <- minfo(); v <- suppressWarnings(as.numeric(e$value))
    if (!is.finite(v) || v < 0) { note("An SD >= 0."); mv$pml <- mv$pml; return() }; mv$pml <- ts_model_set(mv$pml, sigma = stats::setNames(v, m$sigma$name[e$row])); mv$sim <- NULL })
  output$m_pml <- renderText(paste(mv$pml %ts_or% "Choose a model (panel A).", collapse = "\n"))
  # ---- covariates of the model -> simulated covariates of step 1
  sim_cols <- reactive({ s <- rv$spec; c(vapply(s$cats %ts_or% list(), `[[`, "", "name"), vapply(s$conts %ts_or% list(), `[[`, "", "name")) })
  output$m_cov_ui <- renderUI({ m <- minfo(); cv <- m$covs[!m$covs$name %in% c(unname(m$dur), m$occ), , drop = FALSE]
    if (!nrow(cv)) return(div(class = "small", "This model has no covariate."))
    sc <- sim_cols(); if (!length(sc)) return(div(class = "small text-warning", "Simulate the covariates first (step 1), or give a value for each."))
    tagList(lapply(seq_len(nrow(cv)), function(i) { k <- cv$name[i]; hit <- sc[toupper(sc) == toupper(k)][1]
      lv <- NULL; if (!is.na(hit)) { cc <- Filter(function(c) c$name == hit, rv$spec$cats); if (length(cc)) lv <- unlist(cc[[1]]$levels) }
      dc <- if (cv$categorical[i] && length(lv)) { if (all(grepl("^-?[0-9]+$", lv))) "" else paste(sprintf("%s = %d", lv, seq_along(lv) - 1L), collapse = ", ") } else ""
      div(class = "d-flex gap-2 align-items-end", div(style = "width: 90px", tags$code(k), if (cv$categorical[i]) tags$small(" (categorical)")),
        selectInput(ns(paste0("cm_col_", k)), "Simulated covariate", c("(one value)" = "", sc), if (is.na(hit)) "" else hit, width = "170px"),
        if (cv$categorical[i]) textInput(ns(paste0("cm_cod_", k)), "Codes", dc, width = "150px", placeholder = "M = 0, F = 1"),
        textInput(ns(paste0("cm_val_", k)), "or value", "", width = "90px")) })) })
  covmap <- reactive({ m <- minfo(); out <- list(); for (k in m$covs$name) out[[k]] <- list(col = input[[paste0("cm_col_", k)]] %ts_or% "", codes = input[[paste0("cm_cod_", k)]] %ts_or% "",
    value = input[[paste0("cm_val_", k)]] %ts_or% ""); out })
  # ---- test simulation (engine)
  observeEvent(input$t_run, { req(mv$pml); m <- minfo(); n <- as.integer(input$t_nsub %ts_or% 100)
    subj <- if (!is.null(rv$sim)) { s <- rv$sim; if (nrow(s) < n) s[sample.int(nrow(s), n, replace = TRUE), , drop = FALSE] else s[seq_len(n), , drop = FALSE] }
            else if (!is.null(rv$spec)) tryCatch(ts_simulate(modifyList(rv$spec, list(n = n))), error = function(e) NULL) else data.frame(ID = seq_len(n))
    if (is.null(subj)) { note("The covariates of step 1 cannot be simulated: check step 1."); return() }
    td <- tryCatch(ts_test_design(m, subj, input$t_amt, input$t_tau, as.integer(input$t_n), input$t_dp, input$t_dur %ts_or% 0, covmap(), isTRUE(input$t_occ)), error = function(e) conditionMessage(e))
    if (is.character(td)) { note(td); return() }
    te <- if (is.finite(input$t_end %ts_or% NA) && input$t_end > 0) input$t_end else input$t_tau * as.integer(input$t_n)
    tg <- sort(unique(signif(c(seq(0, te, length.out = 121), (seq_len(as.integer(input$t_n)) - 1) * input$t_tau), 8))); tg <- tg[tg <= te]
    vars <- unique(stats::na.omit(c(m$obs$pred[m$obs$kind == "continuous"], m$obs$name[m$obs$kind == "continuous"])))
    if (!length(vars)) { note("The test shows continuous responses (observe); this model has none: its responses will be simulated in the trial."); return() }
    p <- if (isTRUE(input$t_iiv)) mv$pml else ts_no_iiv(mv$pml); wd <- file.path(tempdir(), "ts_engine", session$token)
    r <- withProgress(message = "NLME engine: simulating ...", value = 0.3, tryCatch(ts_engine_sim(p, td$design, td$map, tg, vars, wd, seed = input$t_seed %ts_or% 1), error = function(e) conditionMessage(e)))
    if (is.character(r)) { note(r); return() }; mv$sim <- list(r = r, vars = vars, design = td, times = tg, subj = subj); updateSelectInput(session, "t_out", choices = vars, selected = vars[1])
    note(sprintf("%d subjects simulated.", length(unique(r$ID))), "message"); bslib::nav_select("mtab", "Test simulation") })
  bands <- reactive({ s <- mv$sim; req(s); ts_bands(s$r, s$vars) })
  output$t_plot <- renderPlot({ b <- bands(); v <- input$t_out; req(v %in% b$output); b <- b[b$output == v, ]; lg <- isTRUE(input$t_log)
    if (lg) b <- b[b$p05 > 0, ]; req(nrow(b)); graphics::par(mar = c(4, 4.5, 1, 1))
    graphics::plot(b$time, b$median, type = "n", ylim = range(c(b$p05, b$p95), na.rm = TRUE), log = if (lg) "y" else "", xlab = "Time", ylab = v)
    graphics::polygon(c(b$time, rev(b$time)), c(b$p05, rev(b$p95)), col = "#c6dbef", border = NA); graphics::lines(b$time, b$median, lwd = 2, col = "#08519c") })
  output$t_tab <- DT::renderDT({ b <- bands(); for (k in c("p05", "median", "p95")) b[[k]] <- signif(b[[k]], 4); DT::datatable(b, rownames = FALSE, options = list(pageLength = 10, scrollX = TRUE)) })
  output$m_msg <- renderUI({ if (is.null(mv$pml)) return(div(class = "alert alert-info small", "Choose the model in panel A."))
    m <- minfo(); div(class = "alert alert-success small py-2", sprintf("Model (%s): %d fixed effects, %d etas%s, %d residual SD(s); responses %s.", mv$src, nrow(m$fixef), nrow(m$omega),
      if (length(m$same)) sprintf(" (%d for IOV)", length(m$same) + length(unique(m$same))) else "", nrow(m$sigma), paste(m$obs$name, collapse = ", "))) })
  # ---- save / open
  observe({ input$m_save; f <- list.files(folder(), "_model\\.json$", full.names = TRUE); updateSelectInput(session, "m_open_f", choices = stats::setNames(f, sub("_model\\.json$", "", basename(f)))) })
  observeEvent(input$m_save, { req(mv$pml); nm <- trimws(input$m_name %ts_or% ""); if (!grepl("^[A-Za-z][A-Za-z0-9_.-]*$", nm)) { note("The name: letters, digits, _ . -"); return() }
    fd <- folder(); dir.create(fd, recursive = TRUE, showWarnings = FALSE); pf <- file.path(fd, paste0(nm, "_model.pml")); writeLines(mv$pml, pf)
    st <- list(name = nm, source = mv$src, pml = basename(pf), covmap = covmap(), test = list(amt = input$t_amt, tau = input$t_tau, n = input$t_n, dose_to = input$t_dp, dur = input$t_dur,
      nsub = input$t_nsub, seed = input$t_seed, iiv = isTRUE(input$t_iiv), occ_per_dose = isTRUE(input$t_occ), end = input$t_end))
    jf <- file.path(fd, paste0(nm, "_model.json")); writeLines(jsonlite::toJSON(st, auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null"), jf)
    sb <- file.path(fd, paste0(nm, "_model_subjects.csv")); if (!is.null(mv$sim$subj)) utils::write.csv(mv$sim$subj, sb, row.names = FALSE) else unlink(sb)
    sf <- file.path(fd, paste0(nm, "_model.R")); writeLines(ts_model_script(st, pf, TS_FILE, if (file.exists(sb)) sb else NULL), sf)
    output$m_saved <- renderUI(div(class = "small mt-2", "Saved in ", tags$code(fd), ":", tags$ul(tags$li(basename(pf), " (the model with its values)"), tags$li(basename(jf), " (the settings)"),
      if (file.exists(sb)) tags$li(basename(sb), " (the subjects of the test)"), tags$li(basename(sf), " (the R script of the test simulation: Source it)")))) })
  observeEvent(input$m_open, { f <- input$m_open_f; if (!length(f) || !file.exists(f)) return(); st <- jsonlite::fromJSON(f, simplifyVector = FALSE); pf <- file.path(dirname(f), st$pml)
    if (!file.exists(pf)) { note(paste("Missing:", pf)); return() }; load_pml(readLines(pf, warn = FALSE), st$source %ts_or% "saved")
    updateTextInput(session, "m_name", value = st$name); tt <- st$test
    for (k in c("amt", "tau", "n", "dur", "nsub", "seed", "end")) if (!is.null(tt[[k]])) updateNumericInput(session, paste0("t_", k), value = tt[[k]])
    updateCheckboxInput(session, "t_iiv", value = isTRUE(tt$iiv)); updateCheckboxInput(session, "t_occ", value = isTRUE(tt$occ_per_dose))
    later::later(function() withReactiveDomain(session, { updateSelectInput(session, "t_dp", selected = tt$dose_to)
      for (k in names(st$covmap)) { updateSelectInput(session, paste0("cm_col_", k), selected = st$covmap[[k]]$col); updateTextInput(session, paste0("cm_cod_", k), value = st$covmap[[k]]$codes)
        updateTextInput(session, paste0("cm_val_", k), value = st$covmap[[k]]$value) } }), delay = 0.8) })
  list(pml = reactive(mv$pml), covmap = covmap)                                              # for step 3
}
# are two etas in the same block(...) of the model? (a covariance is only possible there)
ts_same_block <- function(pml, a, b) { x <- ts_nocomment(pml); any(vapply(unlist(lapply(ts_calls(x, "ranef"), function(c0) ts_split(c0$inner))), function(q) {
  lhs <- trimws(sub("=.*$", "", q)); grepl("^block", lhs) && all(c(a, b) %in% trimws(ts_split(sub("^[a-z]+\\s*\\(([^)]*)\\).*$", "\\1", lhs)))) }, TRUE)) }
# the R script of a saved model: the functions of the app (TS CORE) + the test simulation of the screen (NLME engine)
ts_model_script <- function(st, pml_file, core_file, subj_file = NULL) {
  L <- readLines(core_file, warn = FALSE, encoding = "UTF-8"); core <- L[(grep("^#>>> TS CORE", L) + 1L):(grep("^#<<< TS CORE", L) - 1L)]; tt <- st$test
  c("# ============================================================================",
    sprintf("# Trial simulation, step 2 - model %s (%s), written by the PK workflow app (tab 12) on %s", st$name, st$source, format(Sys.time(), "%Y-%m-%d %H:%M")),
    "# The test simulation of the screen: the model with its values (the .pml next to this script), the regimen, the subjects",
    "# of the test (the csv next to this script). Needs RsNLME (the NLME engine).",
    "# ============================================================================", "", core, "",
    sprintf("pml <- readLines(%s)", deparse(normalizePath(pml_file, winslash = "/"))),
    sprintf("covmap <- %s", paste(deparse(st$covmap, width.cutoff = 500L), collapse = "\n")),
    if (!is.null(subj_file)) sprintf("subj <- utils::read.csv(%s, stringsAsFactors = FALSE)", deparse(normalizePath(subj_file, winslash = "/"))) else sprintf("subj <- data.frame(ID = seq_len(%d))", as.integer(tt$nsub %ts_or% 100)),
    "m <- ts_model_read(pml)",
    sprintf("td <- ts_test_design(m, subj, amt = %s, tau = %s, n = %s, dose_to = %s, dur = %s, covmap = covmap, occ_per_dose = %s)", tt$amt, tt$tau, tt$n, deparse(tt$dose_to), tt$dur %ts_or% 0, isTRUE(tt$occ_per_dose)),
    sprintf("times <- seq(0, %s, length.out = 121)", if (is.finite(as.numeric(tt$end %ts_or% NA))) tt$end else as.numeric(tt$tau) * as.numeric(tt$n)),
    "vars <- unique(stats::na.omit(c(m$obs$pred[m$obs$kind == 'continuous'], m$obs$name[m$obs$kind == 'continuous'])))",
    sprintf("r <- ts_engine_sim(%s, td$design, td$map, times, vars, wd = file.path(tempdir(), 'ts_engine'), seed = %s)", if (isTRUE(tt$iiv)) "pml" else "ts_no_iiv(pml)", tt$seed %ts_or% 1),
    "print(ts_bands(r, vars), digits = 4)") }
# ---- step 3: the trial design (screen)
ts_cohort_new <- function(name = "Cohort 1", dose_to = "") list(name = name, n = 20L, who = "",
  doses = data.frame(amt = "100", dose_to = dose_to, start = 0, tau = 24, ndose = 1, dur = 0, stringsAsFactors = FALSE), times = "", after = "1: 0.5, 1, 2, 4, 8, 12, 24", template = NULL)
ts_design_ui <- function(ns) bslib::layout_sidebar(
  sidebar = bslib::sidebar(width = 520, title = "Trial simulation - 3 The design",
    div(class = "small text-muted mb-2", "The cohorts (arms) of the trial: who enters each one, how many subjects, the doses and the sampling times - or, for a special case, ",
        "your own rows of a subject (a template). The subjects come from step 1, the model from step 2; the NLME engine simulates the whole trial, as many times as you want."),
    bslib::accordion(id = ns("dacc"), open = "A Cohorts",
      bslib::accordion_panel("A Cohorts",
        div(class = "d-flex gap-2 align-items-end", div(style = "flex: 1", selectInput(ns("d_co"), "Cohort", NULL, width = "100%")),
            actionButton(ns("d_add"), "Add", class = "btn-outline-primary btn-sm mb-3", icon = icon("plus")), actionButton(ns("d_copy"), "Copy", class = "btn-outline-secondary btn-sm mb-3", icon = icon("copy")),
            actionButton(ns("d_rm"), "Remove", class = "btn-outline-secondary btn-sm mb-3", icon = icon("xmark"))),
        div(class = "d-flex gap-2", textInput(ns("d_name"), "Name", "", width = "200px"), numericInput(ns("d_n"), "Subjects", 20, min = 1, step = 1, width = "110px")),
        textInput(ns("d_who"), "Who may enter (blank = everybody; an R condition on the covariates, e.g. AGE >= 65 & SEX == 'F')", "", width = "100%"),
        radioButtons(ns("d_kind"), "Rows of each subject", c("Built from the doses and the sampling times" = "built", "My own template (rows of one subject)" = "own"), "built", inline = TRUE),
        conditionalPanel("input.d_kind == 'built'", ns = ns,
          div(class = "small fw-bold", "Doses (double-click to change; amount = a number or an R expression of the covariates, e.g. 2 * WT)"), DT::DTOutput(ns("d_doses")),
          div(class = "pk-btns mt-1", actionButton(ns("d_dadd"), "Add a dose line", class = "btn-outline-primary btn-sm", icon = icon("plus")),
              actionButton(ns("d_drm"), "Remove the selected line", class = "btn-outline-secondary btn-sm", icon = icon("xmark"))),
          textInput(ns("d_times"), "Sampling times (absolute), e.g. 0.5, 1, 2, 4, 168", "", width = "100%"),
          textAreaInput(ns("d_after"), "Sampling times after some doses, one line each: dose numbers: times after the dose", "", rows = 2, width = "100%", placeholder = "1, 7: 0.5, 1, 2, 4, 8, 24")),
        conditionalPanel("input.d_kind == 'own'", ns = ns,
          div(class = "small text-muted", "The rows of ONE subject, as csv: TIME, one column per dose point (amount, or an R expression), one column per response (1 = a sample), ",
              "and any column of the model (e.g. a reset flag, an occasion). Used as it is for every subject of the cohort: a fake dose or a time written twice are kept."),
          textAreaInput(ns("d_tpl"), NULL, "", rows = 8, width = "100%"),
          div(class = "pk-btns", actionButton(ns("d_tpl_built"), "Start from the built rows", class = "btn-outline-secondary btn-sm", icon = icon("wand-magic-sparkles")),
              fileInput(ns("d_tpl_file"), NULL, accept = c(".csv", ".txt"), buttonLabel = "Upload a csv", width = "260px"))),
        actionButton(ns("d_apply"), "Apply to this cohort", class = "btn-primary btn-sm", icon = icon("check"))),
      bslib::accordion_panel("B Occasions (inter-occasion variability)",
        radioButtons(ns("d_occ"), NULL, c("A new occasion at each dose" = "dose", "Occasions starting at given times" = "times", "One occasion" = "none"), "dose"),
        conditionalPanel("input.d_occ == 'times'", ns = ns, textInput(ns("d_occ_t"), "Start times of the occasions", "0, 168, 336", width = "100%")),
        div(class = "small text-muted", "Used when the model has an occasion covariate (IOV) that the rows do not give.")),
      bslib::accordion_panel("C Simulate the trial",
        div(class = "d-flex gap-2", numericInput(ns("d_reps"), "Replicates of the trial", 1, min = 1, step = 1), numericInput(ns("d_seed"), "Seed", 1, min = 1)),
        checkboxInput(ns("d_iiv"), "Between-subject variability", TRUE),
        actionButton(ns("d_run"), "Simulate the trial (NLME engine)", class = "btn-success btn-sm", icon = icon("play"))),
      bslib::accordion_panel("D Save",
        textInput(ns("d_sname"), "Name", "trial_1"),
        actionButton(ns("d_save"), "Save: design, covariates, model, simulated trial, R script", class = "btn-primary btn-sm", icon = icon("floppy-disk")), uiOutput(ns("d_saved")),
        selectInput(ns("d_open_f"), "Open a saved design", NULL, width = "100%"), actionButton(ns("d_open"), "Open", class = "btn-outline-primary btn-sm", icon = icon("folder-open"))))),
  div(uiOutput(ns("d_msg")),
    bslib::navset_card_tab(id = ns("dtab"),
      bslib::nav_panel("Rows of a subject", div(class = "small text-muted", "The rows of one subject of the cohort chosen (amounts as typed)."), DT::DTOutput(ns("d_tpl_view"))),
      bslib::nav_panel("Simulated trial", selectInput(ns("d_out"), "Response", NULL), checkboxInput(ns("d_log"), "Log scale", FALSE), plotOutput(ns("d_plot"), height = "460px"),
                       div(class = "small text-muted", "Points = the subjects of replicate 1; line = median, band = 5th - 95th percentile of every subject of every replicate at each sampling time.")),
      bslib::nav_panel("Dataset", div(class = "small text-muted", "Replicate 1 as a dataset to fit (doses + simulated observations, EVID, MDV, AMT, CMT, DV, the covariates)."),
                       DT::DTOutput(ns("d_ds"))),
      bslib::nav_panel("Summary", DT::DTOutput(ns("d_sum"))))))

ts_design_logic <- function(input, output, session, rv, folder, note, mdl) { ns <- session$ns
  dv <- reactiveValues(cos = list(ts_cohort_new()), cur = 1L, sim = NULL, rows = NULL, n_saved = 0)
  cur <- reactive({ i <- min(dv$cur, length(dv$cos)); dv$cos[[i]] })
  show_co <- function(i) { dv$cur <- i; co <- dv$cos[[i]]; updateSelectInput(session, "d_co", choices = stats::setNames(seq_along(dv$cos), vapply(dv$cos, `[[`, "", "name")), selected = i)
    updateTextInput(session, "d_name", value = co$name); updateNumericInput(session, "d_n", value = co$n); updateTextInput(session, "d_who", value = co$who %ts_or% "")
    updateTextInput(session, "d_times", value = co$times %ts_or% ""); updateTextAreaInput(session, "d_after", value = co$after %ts_or% "")
    own <- !is.null(co$template); updateRadioButtons(session, "d_kind", selected = if (own) "own" else "built")
    updateTextAreaInput(session, "d_tpl", value = if (own) paste(utils::capture.output(utils::write.csv(co$template, row.names = FALSE, na = "")), collapse = "\n") else "") }
  observe({ dp <- tryCatch(ts_model_read(mdl$pml())$doses, error = function(e) character(0)); isolate({ if (length(dp)) for (i in seq_along(dv$cos)) { d <- dv$cos[[i]]$doses; d$dose_to[!d$dose_to %in% dp] <- dp[1]; dv$cos[[i]]$doses <- d } }) })
  observeEvent(TRUE, show_co(1L), once = TRUE)
  observeEvent(input$d_co, { i <- as.integer(input$d_co); if (length(i) && !is.na(i) && i != dv$cur && i <= length(dv$cos)) show_co(i) }, ignoreInit = TRUE)
  observeEvent(input$d_add, { dp <- tryCatch(ts_model_read(mdl$pml())$doses[1], error = function(e) ""); dv$cos[[length(dv$cos) + 1L]] <- ts_cohort_new(paste("Cohort", length(dv$cos) + 1L), dp %ts_or% ""); show_co(length(dv$cos)) })
  observeEvent(input$d_copy, { co <- cur(); co$name <- paste(co$name, "copy"); dv$cos[[length(dv$cos) + 1L]] <- co; show_co(length(dv$cos)) })
  observeEvent(input$d_rm, { if (length(dv$cos) < 2) { note("A design needs at least one cohort."); return() }; dv$cos[[dv$cur]] <- NULL; show_co(1L) })
  # doses table of the current cohort
  output$d_doses <- DT::renderDT({ d <- cur()$doses; names(d) <- c("Amount", "Dose into", "First time", "Interval", "Doses", "Infusion duration")
    DT::datatable(d, rownames = FALSE, selection = "single", options = list(dom = "t", pageLength = 50), editable = list(target = "cell")) })
  observeEvent(input$d_doses_cell_edit, { e <- input$d_doses_cell_edit; d <- dv$cos[[dv$cur]]$doses; k <- names(d)[e$col + 1L]; v <- trimws(e$value)
    if (k %in% c("start", "tau", "ndose", "dur")) { x <- suppressWarnings(as.numeric(v)); if (!is.finite(x) || x < 0) { note("A number >= 0."); dv$cos <- dv$cos; return() }; d[e$row, k] <- x }
    else if (k == "dose_to") { dp <- tryCatch(ts_model_read(mdl$pml())$doses, error = function(e) character(0)); if (length(dp) && !v %in% dp) { note(paste("Dose into:", paste(dp, collapse = ", "))); dv$cos <- dv$cos; return() }; d[e$row, k] <- v }
    else { if (!nzchar(v)) { note("An amount, please."); dv$cos <- dv$cos; return() }; if (inherits(tryCatch(parse(text = v), error = function(e) e), "error")) { note("This amount is not a valid R expression."); dv$cos <- dv$cos; return() }; d[e$row, k] <- v }
    dv$cos[[dv$cur]]$doses <- d })
  observeEvent(input$d_dadd, { d <- dv$cos[[dv$cur]]$doses; l <- if (nrow(d)) d[nrow(d), ] else ts_cohort_new()$doses; if (nrow(d)) l$start <- l$start + l$tau * l$ndose; dv$cos[[dv$cur]]$doses <- rbind(d, l) })
  observeEvent(input$d_drm, { i <- input$d_doses_rows_selected; d <- dv$cos[[dv$cur]]$doses; if (!length(i)) { note("Select a line first.", "message"); return() }; dv$cos[[dv$cur]]$doses <- d[-i, , drop = FALSE] })
  # template
  read_tpl <- function(txt) { if (!nzchar(trimws(txt %ts_or% ""))) stop("the template is empty", call. = FALSE)
    d <- utils::read.csv(text = txt, stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("", ".", "NA")); if (!"TIME" %in% names(d)) stop("the template needs a TIME column", call. = FALSE); d }
  observeEvent(input$d_tpl_built, { co <- cur(); co$template <- NULL; co$times <- input$d_times; co$after <- input$d_after
    t <- tryCatch(ts_cohort_template(co, mdl$pml()), error = function(e) conditionMessage(e)); if (is.character(t)) { note(t); return() }
    updateTextAreaInput(session, "d_tpl", value = paste(utils::capture.output(utils::write.csv(t, row.names = FALSE, na = "")), collapse = "\n")) })
  observeEvent(input$d_tpl_file, { f <- input$d_tpl_file$datapath; updateTextAreaInput(session, "d_tpl", value = paste(readLines(f, warn = FALSE), collapse = "\n")) })
  observeEvent(input$d_apply, { co <- cur(); co$name <- trimws(input$d_name %ts_or% co$name); co$n <- as.integer(input$d_n %ts_or% co$n); co$who <- input$d_who %ts_or% ""
    if (!nzchar(co$name) || co$name %in% vapply(dv$cos[-dv$cur], `[[`, "", "name")) { note("Each cohort needs its own name."); return() }
    if (input$d_kind == "own") { t <- tryCatch(read_tpl(input$d_tpl), error = function(e) conditionMessage(e)); if (is.character(t)) { note(t); return() }; co$template <- t }
    else { co$template <- NULL; co$times <- input$d_times %ts_or% ""; co$after <- input$d_after %ts_or% ""
      e <- tryCatch({ ts_sample_times(co$times, co$after, ts_dose_times(co$doses)); "" }, error = function(e) conditionMessage(e)); if (nzchar(e)) { note(e); return() } }
    dv$cos[[dv$cur]] <- co; show_co(dv$cur); dv$sim <- NULL; note(paste("Cohort", co$name, "updated."), "message") })
  output$d_tpl_view <- DT::renderDT({ req(mdl$pml()); co <- cur(); t <- if (!is.null(co$template)) co$template else tryCatch(ts_cohort_template(co, mdl$pml()), error = function(e) data.frame(Problem = conditionMessage(e)))
    DT::datatable(t, rownames = FALSE, options = list(dom = "tip", pageLength = 25, scrollX = TRUE)) })
  design <- reactive(list(cohorts = dv$cos, occ = input$d_occ, occ_times = input$d_occ_t, reps = as.integer(input$d_reps %ts_or% 1), seed = as.integer(input$d_seed %ts_or% 1)))
  output$d_msg <- renderUI({ p <- mdl$pml(); if (is.null(p)) return(div(class = "alert alert-warning small", "Choose the model first (step 2)."))
    if (is.null(rv$spec)) return(div(class = "alert alert-warning small", "No covariates (step 1): the subjects will have only the values given in step 2, panel C."))
    div(class = "alert alert-success small py-2", sprintf("%d cohort(s), %d subjects: %s.", length(dv$cos), sum(vapply(dv$cos, function(c) as.integer(c$n), 0L)),
      paste(vapply(dv$cos, function(c) sprintf("%s (%d)", c$name, as.integer(c$n)), ""), collapse = ", "))) })
  # simulate
  observeEvent(input$d_run, { p <- mdl$pml(); if (is.null(p)) { note("Choose the model first (step 2)."); return() }
    rows <- tryCatch(ts_trial_rows(design(), rv$spec, p, mdl$covmap()), error = function(e) conditionMessage(e)); if (is.character(rows)) { note(rows); return() }
    wd <- file.path(tempdir(), "ts_trial", session$token); t0 <- Sys.time()
    s <- withProgress(message = sprintf("NLME engine: simulating %d subjects x %d replicate(s) ...", length(unique(rows$data$ID)), design()$reps), value = 0.3,
      tryCatch(ts_trial_sim(p, rows, wd, reps = design()$reps, seed = design()$seed, iiv = isTRUE(input$d_iiv)), error = function(e) conditionMessage(e)))
    if (is.character(s)) { note(s); return() }; dv$rows <- rows; dv$sim <- s; m <- ts_model_read(p); vv <- unique(c(m$obs$name[m$obs$kind == "continuous"], stats::na.omit(m$obs$pred)))
    updateSelectInput(session, "d_out", choices = vv, selected = vv[1]); bslib::nav_select("dtab", "Simulated trial")
    note(sprintf("%d subjects x %d replicate(s) simulated in %.0f s.", length(unique(rows$data$ID)), design()$reps, as.numeric(difftime(Sys.time(), t0, units = "secs"))), "message") })
  output$d_plot <- renderPlot({ s <- dv$sim; v <- input$d_out; req(s, v %in% names(s)); lg <- isTRUE(input$d_log); s <- s[is.finite(s[[v]]) & (!lg | s[[v]] > 0), ]; req(nrow(s))
    co <- unique(s$COHORT); nc <- min(3L, length(co)); graphics::par(mfrow = c(ceiling(length(co) / nc), nc), mar = c(4, 4.5, 2.4, 1))
    for (k in co) { x <- s[s$COHORT == k, ]; q <- stats::aggregate(x[[v]], list(t = x$TIME), function(z) stats::quantile(z, c(0.05, 0.5, 0.95), names = FALSE))
      graphics::plot(x$TIME, x[[v]], type = "n", log = if (lg) "y" else "", xlab = "Time", ylab = v, main = k, cex.main = 1)
      graphics::polygon(c(q$t, rev(q$t)), c(q$x[, 1], rev(q$x[, 3])), col = "#c6dbef", border = NA); graphics::lines(q$t, q$x[, 2], lwd = 2, col = "#08519c")
      r1 <- x[x$REP == 1, ]; graphics::points(r1$TIME, r1[[v]], pch = 16, cex = 0.5, col = grDevices::adjustcolor("#444444", 0.5)) } })
  dataset <- reactive({ req(dv$sim); ts_trial_dataset(dv$sim, dv$rows, mdl$pml(), 1L) })
  output$d_ds <- DT::renderDT({ x <- dataset(); for (k in names(x)) if (is.numeric(x[[k]])) x[[k]] <- signif(x[[k]], 6); DT::datatable(x, rownames = FALSE, filter = "top", options = list(pageLength = 15, scrollX = TRUE)) })
  output$d_sum <- DT::renderDT({ req(dv$rows); D <- dv$rows$data; s <- dv$sim; m <- ts_model_read(mdl$pml()); o <- m$obs$name[1]
    r <- do.call(rbind, lapply(unique(D$COHORT), function(k) { d <- D[D$COHORT == k, ]; x <- if (!is.null(s)) s[s$COHORT == k, ] else NULL
      data.frame(Cohort = k, Subjects = length(unique(d$ID)), `Doses per subject` = sum(d$MDV == 1) / length(unique(d$ID)), `Samples per subject` = sum(d$MDV == 0) / length(unique(d$ID)),
        `Median of the response` = if (!is.null(x)) signif(stats::median(x[[o]], na.rm = TRUE), 4) else NA, check.names = FALSE) }))
    DT::datatable(r, rownames = FALSE, options = list(dom = "t")) })
  # save / open: design json + covariates json + model pml + simulated trial (every replicate) + dataset of replicate 1 + R script
  observe({ dv$n_saved; f <- list.files(folder(), "_design\\.json$", full.names = TRUE); updateSelectInput(session, "d_open_f", choices = stats::setNames(f, sub("_design\\.json$", "", basename(f)))) })
  observeEvent(input$d_save, { p <- mdl$pml(); if (is.null(p)) { note("Choose the model first (step 2)."); return() }
    nm <- trimws(input$d_sname %ts_or% ""); if (!grepl("^[A-Za-z][A-Za-z0-9_.-]*$", nm)) { note("The name: letters, digits, _ . -"); return() }
    fd <- folder(); dir.create(fd, recursive = TRUE, showWarnings = FALSE); b <- function(x) file.path(fd, paste0(nm, x))
    writeLines(p, b("_model.pml")); if (!is.null(rv$spec)) ts_save(rv$spec, b("_covariates.json")) else unlink(b("_covariates.json"))
    st <- c(design(), list(name = nm, covmap = mdl$covmap(), iiv = isTRUE(input$d_iiv))); ts_design_save(st, b("_design.json"))
    fs <- c(b("_design.json"), b("_model.pml"), if (!is.null(rv$spec)) b("_covariates.json"))
    if (!is.null(dv$sim)) { utils::write.csv(dv$sim, b("_trial.csv"), row.names = FALSE, na = "."); utils::write.csv(dataset(), b("_dataset_rep1.csv"), row.names = FALSE, na = "."); fs <- c(fs, b("_trial.csv"), b("_dataset_rep1.csv")) }
    writeLines(ts_design_script(nm, fd, TS_FILE), b("_design.R")); fs <- c(fs, b("_design.R")); dv$n_saved <- dv$n_saved + 1
    output$d_saved <- renderUI(div(class = "small mt-2", "Saved in ", tags$code(fd), ":", tags$ul(lapply(basename(fs), tags$li)))) })
  observeEvent(input$d_open, { f <- input$d_open_f; if (!length(f) || !file.exists(f)) return(); st <- tryCatch(ts_design_load(f), error = function(e) conditionMessage(e)); if (is.character(st)) { note(st); return() }
    dv$cos <- st$cohorts; show_co(1L); updateRadioButtons(session, "d_occ", selected = st$occ %ts_or% "dose"); updateTextInput(session, "d_occ_t", value = st$occ_times %ts_or% "")
    updateNumericInput(session, "d_reps", value = st$reps %ts_or% 1); updateNumericInput(session, "d_seed", value = st$seed %ts_or% 1); updateTextInput(session, "d_sname", value = st$name %ts_or% "")
    note(paste("Opened", basename(f), "(the model and the covariates of steps 1-2 are those on the screen; the saved ones are next to it)."), "message") })
  list(sim = reactive(dv$sim), obs = reactive({ p <- mdl$pml(); if (is.null(p)) character(0) else tryCatch(ts_model_read(p)$obs$name, error = function(e) character(0)) }))   # for step 4
}
# the R script of a saved design: the functions of the app + the saved files -> the same simulated trial
ts_design_script <- function(nm, fd, core_file) {
  L <- readLines(core_file, warn = FALSE, encoding = "UTF-8"); core <- L[(grep("^#>>> TS CORE", L) + 1L):(grep("^#<<< TS CORE", L) - 1L)]; q <- function(x) deparse(normalizePath(file.path(fd, paste0(nm, x)), winslash = "/", mustWork = FALSE))
  c("# ============================================================================",
    sprintf("# Trial simulation - design %s, written by the PK workflow app (tab 12, step 3) on %s", nm, format(Sys.time(), "%Y-%m-%d %H:%M")),
    "# Run it with R (needs RsNLME and the NLME engine): it reads the saved design, covariates and model next to it,",
    "# simulates the same trial (same seeds) and writes <name>_trial_script.csv: compare it with <name>_trial.csv of the app.",
    "# ============================================================================", "", core, "",
    sprintf("design <- ts_design_load(%s)", q("_design.json")),
    sprintf("spec <- if (file.exists(%s)) ts_load(%s) else NULL", q("_covariates.json"), q("_covariates.json")),
    sprintf("pml <- readLines(%s)", q("_model.pml")),
    "rows <- ts_trial_rows(design, spec, pml, design$covmap)",
    "sim <- ts_trial_sim(pml, rows, wd = file.path(tempdir(), 'ts_trial'), reps = design$reps, seed = design$seed, iiv = isTRUE(design$iiv))",
    sprintf("utils::write.csv(sim, %s, row.names = FALSE, na = '.')", q("_trial_script.csv")),
    "cat('Simulated:', length(unique(sim$ID)), 'subjects x', length(unique(sim$REP)), 'replicate(s)\\n')") }
# the columns that change within a subject (responses, not covariates), in the first replicate
ts_varying <- function(s, v) { if (is.null(s) || !length(v)) return(character(0)); x <- s[s$REP == min(s$REP), , drop = FALSE]
  v[vapply(v, function(k) { y <- x[[k]]; ok <- !is.na(y); any(tapply(y[ok], x$ID[ok], function(z) length(unique(z)) > 1)) }, TRUE)] }
# ---- step 4: the clinical endpoint (screen)
ts_endpoint_ui <- function(ns) bslib::layout_sidebar(
  sidebar = bslib::sidebar(width = 480, title = "Trial simulation - 4 The clinical endpoint",
    div(class = "small text-muted mb-2", "What the trial measures in each subject (the endpoint), how the cohorts are compared, and when the trial is a success. ",
        "Computed in every replicate of the simulated trial: the share of replicates that succeed is the probability of success (the power of the design)."),
    bslib::accordion(id = ns("eacc"), open = c("A The simulated trial", "B The endpoint of each subject", "C The decision"),
      bslib::accordion_panel("A The simulated trial",
        radioButtons(ns("e_src"), NULL, c("The trial simulated in step 3" = "screen", "A saved trial" = "file", "The trial after dropout (step 6)" = "drop"), "screen", inline = TRUE),
        conditionalPanel("input.e_src == 'file'", ns = ns, selectInput(ns("e_file"), NULL, NULL, width = "100%")), uiOutput(ns("e_src_msg"))),
      bslib::accordion_panel("B The endpoint of each subject",
        div(class = "d-flex gap-2", selectInput(ns("e_var"), "Response", NULL, width = "160px"), selectInput(ns("e_kind"), "Endpoint", stats::setNames(names(TS_EP_KINDS), TS_EP_KINDS), "cmax", width = "100%")),
        div(class = "d-flex gap-2", textInput(ns("e_t1"), "Time 1 (or from)", "", width = "140px"), textInput(ns("e_t2"), "Time 2 (or to)", "", width = "140px")),
        div(class = "small text-muted mb-2", "Blank = all the samples. Value at a time, change and percent change use the samples at exactly these times."),
        checkboxInput(ns("e_resp"), "Responder (yes / no): the endpoint compared with a threshold", FALSE),
        conditionalPanel("input.e_resp", ns = ns, div(class = "d-flex gap-2", selectInput(ns("e_op"), NULL, c(">=", ">", "<=", "<"), ">=", width = "90px"), textInput(ns("e_thr"), NULL, "", width = "140px", placeholder = "threshold")))),
      bslib::accordion_panel("C The decision",
        radioButtons(ns("e_type"), NULL, c("Each cohort against a reference cohort (a test)" = "ref", "Each cohort against a target value (no test)" = "target"), "ref"),
        conditionalPanel("input.e_type == 'ref'", ns = ns, div(class = "d-flex gap-2", selectInput(ns("e_ref"), "Reference cohort", NULL, width = "220px"),
          selectInput(ns("e_scale"), "Compared as", c("a difference" = "diff", "a ratio of geometric means" = "ratio"), "diff", width = "220px"))),
        selectInput(ns("e_hyp"), "Success when", c("the difference is significant (two-sided)" = "two_sided", "it is above the bound (one-sided)" = "greater",
          "it is below the bound (one-sided)" = "less", "the interval is inside the limits (equivalence)" = "equiv"), "greater", width = "100%"),
        conditionalPanel("input.e_hyp != 'equiv'", ns = ns, textInput(ns("e_bound"), "Bound (difference: 0 = superiority, -margin = non-inferiority; ratio: 1; target: the value)", "0", width = "100%")),
        conditionalPanel("input.e_hyp == 'equiv'", ns = ns, div(class = "d-flex gap-2", textInput(ns("e_lo"), "Lower limit", "0.8", width = "140px"), textInput(ns("e_hi"), "Upper limit", "1.25", width = "140px"))),
        conditionalPanel("input.e_type == 'ref'", ns = ns, numericInput(ns("e_alpha"), "Alpha", 0.05, min = 0.001, max = 0.5, step = 0.005, width = "140px"),
          div(class = "small text-muted", "Welch t-test (normal approximation for proportions). One-sided tests and equivalence use the (1 - 2 alpha) interval.")),
        actionButton(ns("e_run"), "Compute the endpoint and the decisions", class = "btn-success btn-sm mt-2", icon = icon("calculator"))),
      bslib::accordion_panel("D Save",
        textInput(ns("e_sname"), "Name", "endpoint_1"),
        actionButton(ns("e_save"), "Save: endpoint, results, R script", class = "btn-primary btn-sm", icon = icon("floppy-disk")), uiOutput(ns("e_saved"))))),
  bslib::navset_card_tab(id = ns("etab"),
    bslib::nav_panel("Probability of success", div(DT::DTOutput(ns("e_pow"))), plotOutput(ns("e_pplot"), height = "380px"),
      div(class = "small text-muted", "Each replicate: the estimate and its interval (green = success, red = failure); dashed = the bound or the limits.")),
    bslib::nav_panel("Per cohort", div(DT::DTOutput(ns("e_coh"))), plotOutput(ns("e_cplot"), height = "360px"),
      div(class = "small text-muted", "Table: the median over the replicates of each statistic of the cohort. Plot: the endpoint of the subjects of replicate 1.")),
    bslib::nav_panel("Each replicate", DT::DTOutput(ns("e_dec"))),
    bslib::nav_panel("Each subject", DT::DTOutput(ns("e_sub")))))

ts_endpoint_logic <- function(input, output, session, rv, folder, note, des) { ns <- session$ns
  ev <- reactiveValues(es = NULL, dec = NULL, ep = NULL, cmp = NULL, n_saved = 0)
  observe({ ev$n_saved; f <- list.files(folder(), "_trial\\.csv$", full.names = TRUE); updateSelectInput(session, "e_file", choices = stats::setNames(f, basename(f))) })
  trial <- reactive({ if (identical(input$e_src, "file")) { f <- input$e_file; req(length(f) == 1, file.exists(f)); ts_read_trial(f) } else if (identical(input$e_src, "drop")) rv$trial_drop else des$sim() })
  observe({ s <- trial(); if (is.null(s)) return(); num <- names(s)[vapply(s, is.numeric, TRUE)]; v <- setdiff(num, c("REP", "ID", "TIME", "MDV", "OCC", "COHORT"))
    o <- des$obs(); first <- c(intersect(o, v), ts_varying(s, v)); updateSelectInput(session, "e_var", choices = v, selected = if (isolate(input$e_var) %in% v) isolate(input$e_var) else (first[1] %ts_or% v[1]))
    co <- unique(s$COHORT); updateSelectInput(session, "e_ref", choices = co, selected = if (isolate(input$e_ref) %in% co) isolate(input$e_ref) else co[1]) })
  output$e_src_msg <- renderUI({ s <- tryCatch(trial(), error = function(e) NULL)
    if (is.null(s)) return(div(class = "small text-warning", if (identical(input$e_src, "file")) "No saved trial in the trial_simulation folder (step 3, panel D)." else if (identical(input$e_src, "drop")) "Draw the dropouts first (step 6, panel C)." else "Simulate the trial first (step 3, panel C)."))
    div(class = "small text-success", sprintf("%d replicate(s), %d cohort(s): %s; %d subjects per replicate.", length(unique(s$REP)), length(unique(s$COHORT)), paste(unique(s$COHORT), collapse = ", "),
      length(unique(s$ID)))) })
  spec_ep <- reactive(list(var = input$e_var, kind = input$e_kind, t1 = input$e_t1, t2 = input$e_t2, resp_op = if (isTRUE(input$e_resp)) input$e_op else "", resp_value = input$e_thr))
  spec_cmp <- reactive(list(type = input$e_type, ref = input$e_ref, scale = if (input$e_type == "ref") input$e_scale else "diff",
    hyp = input$e_hyp, bound = suppressWarnings(as.numeric(input$e_bound)), lower = suppressWarnings(as.numeric(input$e_lo)), upper = suppressWarnings(as.numeric(input$e_hi)), alpha = input$e_alpha))
  observeEvent(input$e_run, { s <- tryCatch(trial(), error = function(e) NULL); if (is.null(s)) { note("No simulated trial: simulate it in step 3, or choose a saved trial."); return() }
    ep <- spec_ep(); cmp <- spec_cmp(); if (identical(cmp$type, "target") && cmp$hyp %in% c("two_sided", "equiv")) { note("Against a target value: choose 'above the bound' or 'below the bound'."); return() }
    if (cmp$hyp != "equiv" && !is.finite(cmp$bound)) { note("The bound must be a number."); return() }
    if (cmp$hyp == "equiv" && !(is.finite(cmp$lower) && is.finite(cmp$upper) && cmp$lower < cmp$upper)) { note("The limits: two numbers, lower < upper."); return() }
    if (cmp$type == "ref" && length(unique(s$COHORT)) < 2) { note("A comparison needs at least 2 cohorts."); return() }
    r <- tryCatch({ es <- ts_endpoint_subjects(s, ep); list(es = es, dec = ts_endpoint_decide(es, ep, cmp)) }, error = function(e) conditionMessage(e)); if (is.character(r)) { note(r); return() }
    ev$es <- r$es; ev$dec <- r$dec; ev$ep <- ep; ev$cmp <- cmp; ev$trial <- s; bslib::nav_select("etab", "Probability of success")
    nm <- sum(!is.finite(r$es$Y)); note(sprintf("Endpoint of %d subject(s) x %d replicate(s)%s.", length(unique(r$es$ID)), length(unique(r$es$REP)), if (nm) sprintf("; %d missing (no sample at the time asked)", nm) else ""), "message") })
  sig <- function(d) { for (k in names(d)) if (is.numeric(d[[k]])) d[[k]] <- signif(d[[k]], 4); d }
  output$e_pow <- DT::renderDT({ req(ev$dec); DT::datatable(sig(ts_endpoint_power(ev$dec)), rownames = FALSE, options = list(dom = "t")) })
  output$e_pplot <- renderPlot({ d <- ev$dec; req(d); cmp <- ev$cmp; cs <- unique(d$Comparison); graphics::par(mfrow = c(1, length(cs)), mar = c(4, 4.5, 2.4, 1))
    for (k in cs) { x <- d[d$Comparison == k, ]; yl <- range(c(x$Estimate, x$Lower, x$Upper, if (cmp$hyp == "equiv") c(cmp$lower, cmp$upper) else cmp$bound), na.rm = TRUE)
      graphics::plot(x$REP, x$Estimate, ylim = yl, pch = 16, col = ifelse(x$Success, "#1a9850", "#d73027"), xlab = "Replicate", ylab = "Estimate", log = if (identical(cmp$scale, "ratio") && all(yl > 0)) "y" else "",
        main = sprintf("%s: %.0f%% success", k, 100 * mean(x$Success)), cex.main = 1)
      ok <- is.finite(x$Lower); if (any(ok)) graphics::segments(x$REP[ok], x$Lower[ok], x$REP[ok], x$Upper[ok], col = ifelse(x$Success[ok], "#1a9850", "#d73027"))
      graphics::abline(h = if (cmp$hyp == "equiv") c(cmp$lower, cmp$upper) else cmp$bound, lty = 2) } })
  output$e_coh <- DT::renderDT({ req(ev$es); C <- ts_endpoint_cohorts(ev$es, ev$ep); keep <- c("N", "Missing", "Mean", "SD", "Median", "GeoMean", if (ts_ep_binary(ev$ep)) "Proportion")
    a <- stats::aggregate(C[, keep], list(Cohort = C$COHORT), stats::median, na.rm = TRUE); DT::datatable(sig(a), rownames = FALSE, options = list(dom = "t")) })
  output$e_cplot <- renderPlot({ es <- ev$es; req(es); x <- es[es$REP == 1 & is.finite(es$Y), ]; req(nrow(x)); graphics::par(mar = c(4, 4.5, 1, 1))
    lab <- paste(ev$ep$var, TS_EP_KINDS[[ev$ep$kind]], sep = ": "); co <- factor(x$COHORT, unique(es$COHORT))
    if (ts_ep_binary(ev$ep)) graphics::barplot(tapply(x$Y, co, mean), ylim = c(0, 1), ylab = paste("Proportion of responders -", lab), col = "#9ecae1")
    else { graphics::boxplot(x$Y ~ co, xlab = "", ylab = lab, col = "#deebf7", outline = FALSE); graphics::stripchart(x$Y ~ co, vertical = TRUE, method = "jitter", add = TRUE, pch = 16, cex = 0.6, col = grDevices::adjustcolor("#08519c", 0.6)) } })
  output$e_dec <- DT::renderDT({ req(ev$dec); DT::datatable(sig(ev$dec), rownames = FALSE, filter = "top", options = list(pageLength = 15)) })
  output$e_sub <- DT::renderDT({ req(ev$es); DT::datatable(sig(ev$es), rownames = FALSE, filter = "top", options = list(pageLength = 15)) })
  observeEvent(input$e_save, { if (is.null(ev$dec)) { note("Compute the endpoint first (panel C)."); return() }
    nm <- trimws(input$e_sname %ts_or% ""); if (!grepl("^[A-Za-z][A-Za-z0-9_.-]*$", nm)) { note("The name: letters, digits, _ . -"); return() }
    fd <- folder(); dir.create(fd, recursive = TRUE, showWarnings = FALSE); b <- function(x) file.path(fd, paste0(nm, x))
    tf <- if (identical(input$e_src, "file")) input$e_file else { utils::write.csv(ev$trial, b("_endpoint_trial.csv"), row.names = FALSE, na = "."); b("_endpoint_trial.csv") }
    ts_endpoint_save(list(name = nm, trial = basename(tf), endpoint = ev$ep, decision = ev$cmp), b("_endpoint.json"))
    utils::write.csv(ev$es, b("_endpoint_subjects.csv"), row.names = FALSE, na = "."); utils::write.csv(ev$dec, b("_endpoint_decisions.csv"), row.names = FALSE, na = ".")
    utils::write.csv(ts_endpoint_power(ev$dec), b("_endpoint_power.csv"), row.names = FALSE, na = "."); writeLines(ts_endpoint_script(nm, fd, TS_FILE), b("_endpoint.R"))
    fs <- c(if (!identical(input$e_src, "file")) tf, b(c("_endpoint.json", "_endpoint_subjects.csv", "_endpoint_decisions.csv", "_endpoint_power.csv", "_endpoint.R"))); ev$n_saved <- ev$n_saved + 1
    output$e_saved <- renderUI(div(class = "small mt-2", "Saved in ", tags$code(fd), ":", tags$ul(lapply(basename(fs), tags$li)))) })
  list(trial = reactive(tryCatch(trial(), error = function(e) NULL)), dec = reactive(ev$dec), ep = reactive(ev$ep), cmp = reactive(ev$cmp))   # for steps 5-6
}
# the R script of a saved endpoint: reads the trial and the endpoint, writes the same decisions and probability of success
ts_endpoint_script <- function(nm, fd, core_file) {
  L <- readLines(core_file, warn = FALSE, encoding = "UTF-8"); core <- L[(grep("^#>>> TS CORE", L) + 1L):(grep("^#<<< TS CORE", L) - 1L)]; q <- function(x) deparse(normalizePath(file.path(fd, x), winslash = "/", mustWork = FALSE))
  c("# ============================================================================",
    sprintf("# Trial simulation - clinical endpoint %s, written by the PK workflow app (tab 12, step 4) on %s", nm, format(Sys.time(), "%Y-%m-%d %H:%M")),
    "# Run it with R: it reads the simulated trial and the endpoint saved next to it and writes <name>_endpoint_power_script.csv",
    "# and <name>_endpoint_decisions_script.csv: compare them with the files of the app.",
    "# ============================================================================", "", core, "",
    sprintf("st <- ts_endpoint_load(%s)", q(paste0(nm, "_endpoint.json"))),
    sprintf("sim <- ts_read_trial(file.path(%s, st$trial))", deparse(normalizePath(fd, winslash = "/", mustWork = FALSE))),
    "es <- ts_endpoint_subjects(sim, st$endpoint)", "dec <- ts_endpoint_decide(es, st$endpoint, st$decision)", "pow <- ts_endpoint_power(dec)",
    sprintf("utils::write.csv(dec, %s, row.names = FALSE, na = '.')", q(paste0(nm, "_endpoint_decisions_script.csv"))),
    sprintf("utils::write.csv(pow, %s, row.names = FALSE, na = '.')", q(paste0(nm, "_endpoint_power_script.csv"))), "print(pow)") }
# ---- step 5: adverse events (screen)
ts_ae_new <- function(name = "AE 1", var = "") list(name = name, model = "logistic", var = var, kind = "cmax", t1 = "", t2 = "", expr = "-3 + 1 * log(X)",
  p0 = 0.05, pmax = 0.5, x50 = 1, hill = 1, lambda0 = 0.001, beta = 0.01, limit = 0.2)
ts_ae_ui <- function(ns) bslib::layout_sidebar(
  sidebar = bslib::sidebar(width = 500, title = "Trial simulation - 5 Adverse events",
    div(class = "small text-muted mb-2", "Each adverse event (AE) gets a probability per subject, from the exposure of the subject (Cmax, AUC, trough ...) and the covariates. ",
        "The AEs are drawn in every replicate of the trial; a cohort is safe when the rate of each AE stays under its limit. With the decision of step 4: the probability that the trial succeeds AND is safe."),
    bslib::accordion(id = ns("aacc"), open = c("A The simulated trial", "B The adverse events"),
      bslib::accordion_panel("A The simulated trial", div(class = "small text-muted", "The trial chosen in step 4, panel A."), uiOutput(ns("a_src_msg"))),
      bslib::accordion_panel("B The adverse events",
        div(class = "d-flex gap-2 align-items-end", div(style = "flex: 1", selectInput(ns("a_sel"), "Adverse event", NULL, width = "100%")),
            actionButton(ns("a_add"), "Add", class = "btn-outline-primary btn-sm mb-3", icon = icon("plus")), actionButton(ns("a_copy"), "Copy", class = "btn-outline-secondary btn-sm mb-3", icon = icon("copy")),
            actionButton(ns("a_rm"), "Remove", class = "btn-outline-secondary btn-sm mb-3", icon = icon("xmark"))),
        div(class = "d-flex gap-2", textInput(ns("a_name"), "Name", "", width = "200px"), numericInput(ns("a_limit"), "Highest acceptable rate (%)", 20, min = 0, max = 100, step = 1, width = "200px")),
        selectInput(ns("a_model"), "Model", stats::setNames(names(TS_AE_MODELS), TS_AE_MODELS), "logistic", width = "100%"),
        div(class = "d-flex gap-2", selectInput(ns("a_var"), "Exposure from", NULL, width = "150px"),
            conditionalPanel("input.a_model != 'hazard'", ns = ns, selectInput(ns("a_kind"), "X =", stats::setNames(names(TS_EP_KINDS), TS_EP_KINDS), "cmax", width = "270px"))),
        div(class = "d-flex gap-2", textInput(ns("a_t1"), "From time", "", width = "130px"), textInput(ns("a_t2"), "To time", "", width = "130px")),
        conditionalPanel("input.a_model == 'logistic'", ns = ns,
          textAreaInput(ns("a_expr"), "logit(P) = (an R expression of X and the covariates)", "", rows = 2, width = "100%"),
          div(class = "small text-muted", "e.g. -3 + 1.2 * log(X) + 0.5 * (SEX == 1);  without exposure: -2 + 0.03 * (AGE - 50). logit(P) = log(P / (1 - P)): -2.2 = 10%, 0 = 50%.")),
        conditionalPanel("input.a_model == 'emax'", ns = ns, div(class = "d-flex gap-2", numericInput(ns("a_p0"), "p0", 0.05, step = 0.01, width = "95px"), numericInput(ns("a_pmax"), "pmax", 0.5, step = 0.05, width = "95px"),
          numericInput(ns("a_x50"), "X50", 1, width = "95px"), numericInput(ns("a_hill"), "Hill h", 1, step = 0.5, width = "95px"))),
        conditionalPanel("input.a_model == 'hazard'", ns = ns, div(class = "d-flex gap-2", numericInput(ns("a_l0"), "lambda0 (per time)", 0.001, step = 0.001, width = "160px"),
          numericInput(ns("a_beta"), "beta (per concentration x time)", 0.01, step = 0.001, width = "220px")),
          div(class = "small text-muted", "hazard(t) = lambda0 + beta x C(t), C straight between the samples; P = 1 - exp(-(lambda0 x T + beta x AUC)). Gives the time of the AE.")),
        actionButton(ns("a_apply"), "Apply to this AE", class = "btn-primary btn-sm", icon = icon("check"))),
      bslib::accordion_panel("C Simulate the adverse events",
        numericInput(ns("a_seed"), "Seed", 1, min = 1, width = "140px"),
        actionButton(ns("a_run"), "Draw the adverse events", class = "btn-success btn-sm", icon = icon("dice"))),
      bslib::accordion_panel("D Save",
        textInput(ns("a_sname"), "Name", "safety_1"),
        actionButton(ns("a_save"), "Save: AE models, results, R script", class = "btn-primary btn-sm", icon = icon("floppy-disk")), uiOutput(ns("a_saved"))))),
  bslib::navset_card_tab(id = ns("atab"),
    bslib::nav_panel("Safety", div(DT::DTOutput(ns("a_safe"))), uiOutput(ns("a_eff_h")), div(DT::DTOutput(ns("a_eff"))),
      div(class = "small text-muted", "Probability safe = share of the replicates in which the rate of the AE in the cohort is at or under its limit; (all AEs) = every AE at once.")),
    bslib::nav_panel("Exposure - response", selectInput(ns("a_show"), NULL, NULL), div(plotOutput(ns("a_plot"), height = "420px")),
      div(class = "small text-muted", "Line = the probability of the model for each subject of replicate 1; ticks = the subjects with (top) and without (bottom) the AE.")),
    bslib::nav_panel("Rates", div(DT::DTOutput(ns("a_rates")))),
    bslib::nav_panel("Each subject", div(DT::DTOutput(ns("a_sub"))))))

ts_ae_logic <- function(input, output, session, rv, folder, note, epl) { ns <- session$ns
  av <- reactiveValues(aes = list(ts_ae_new()), cur = 1L, res = NULL, rates = NULL, n_saved = 0)
  vars <- reactive({ s <- epl$trial(); if (is.null(s)) return(character(0)); num <- names(s)[vapply(s, is.numeric, TRUE)]; setdiff(num, c("REP", "ID", "TIME", "MDV", "OCC")) })
  show_ae <- function(i) { av$cur <- i; a <- av$aes[[i]]; updateSelectInput(session, "a_sel", choices = stats::setNames(seq_along(av$aes), vapply(av$aes, `[[`, "", "name")), selected = i)
    updateTextInput(session, "a_name", value = a$name); updateNumericInput(session, "a_limit", value = 100 * as.numeric(a$limit %ts_or% NA)); updateSelectInput(session, "a_model", selected = a$model)
    v <- vars(); updateSelectInput(session, "a_var", choices = c("(none)" = "", v), selected = if (a$var %in% v) a$var else if (nzchar(a$var %ts_or% "")) v[1] else "")
    updateSelectInput(session, "a_kind", selected = a$kind); updateTextInput(session, "a_t1", value = a$t1 %ts_or% ""); updateTextInput(session, "a_t2", value = a$t2 %ts_or% "")
    updateTextAreaInput(session, "a_expr", value = a$expr %ts_or% ""); for (k in c("p0", "pmax", "x50", "hill")) updateNumericInput(session, paste0("a_", k), value = a[[k]])
    updateNumericInput(session, "a_l0", value = a$lambda0); updateNumericInput(session, "a_beta", value = a$beta) }
  observeEvent(vars(), { v <- vars(); if (!nzchar(av$aes[[1]]$var %ts_or% "") && is.null(av$res)) av$aes[[1]]$var <- c(ts_varying(epl$trial(), v), v)[1] %ts_or% ""; show_ae(av$cur) })
  observeEvent(input$a_sel, { i <- as.integer(input$a_sel); if (length(i) && !is.na(i) && i != av$cur && i <= length(av$aes)) show_ae(i) }, ignoreInit = TRUE)
  observeEvent(input$a_add, { av$aes[[length(av$aes) + 1L]] <- ts_ae_new(paste("AE", length(av$aes) + 1L), c(ts_varying(epl$trial(), vars()), vars())[1] %ts_or% ""); show_ae(length(av$aes)) })
  observeEvent(input$a_copy, { a <- av$aes[[av$cur]]; a$name <- paste(a$name, "copy"); av$aes[[length(av$aes) + 1L]] <- a; show_ae(length(av$aes)) })
  observeEvent(input$a_rm, { if (length(av$aes) < 2) { note("Keep at least one AE."); return() }; av$aes[[av$cur]] <- NULL; show_ae(1L) })
  observeEvent(input$a_apply, { a <- av$aes[[av$cur]]; nm <- trimws(input$a_name %ts_or% "")
    if (!nzchar(nm) || nm %in% vapply(av$aes[-av$cur], `[[`, "", "name")) { note("Each AE needs its own name."); return() }
    lim <- input$a_limit; if (!is.numeric(lim) || !is.finite(lim) || lim < 0 || lim > 100) { note("The highest acceptable rate: 0 - 100 %."); return() }
    a <- list(name = nm, model = input$a_model, var = input$a_var %ts_or% "", kind = input$a_kind, t1 = input$a_t1, t2 = input$a_t2, expr = input$a_expr,
      p0 = input$a_p0, pmax = input$a_pmax, x50 = input$a_x50, hill = input$a_hill, lambda0 = input$a_l0, beta = input$a_beta, limit = lim / 100)
    if (a$model == "logistic" && inherits(tryCatch(parse(text = a$expr), error = function(e) e), "error")) { note("The expression is not valid R."); return() }
    if (a$model != "logistic" && !nzchar(a$var)) { note("This model needs an exposure (choose the response)."); return() }
    s <- epl$trial(); if (!is.null(s)) { e <- tryCatch({ ts_ae_simulate(s[s$REP == min(s$REP), ], list(a), 1L); "" }, error = function(e) conditionMessage(e)); if (nzchar(e)) { note(e); return() } }
    av$aes[[av$cur]] <- a; show_ae(av$cur); av$res <- NULL; note(paste("AE", nm, "updated."), "message") })
  output$a_src_msg <- renderUI({ s <- epl$trial(); if (is.null(s)) return(div(class = "small text-warning", "No trial: simulate it in step 3, or choose a saved trial in step 4, panel A."))
    div(class = "small text-success", sprintf("%d replicate(s), %d cohort(s): %s.", length(unique(s$REP)), length(unique(s$COHORT)), paste(unique(s$COHORT), collapse = ", "))) })
  observeEvent(input$a_run, { s <- epl$trial(); if (is.null(s)) { note("No trial: simulate it in step 3, or choose a saved trial in step 4."); return() }
    r <- tryCatch({ res <- ts_ae_simulate(s, av$aes, as.integer(input$a_seed %ts_or% 1)); list(res = res, rates = ts_ae_rates(res, av$aes)) }, error = function(e) conditionMessage(e)); if (is.character(r)) { note(r); return() }
    av$res <- r$res; av$rates <- r$rates; av$trial <- s; updateSelectInput(session, "a_show", choices = vapply(av$aes, `[[`, "", "name")); bslib::nav_select("atab", "Safety")
    note(sprintf("%d AE(s) drawn for %d subject(s) x %d replicate(s).", length(av$aes), length(unique(r$res$ID)), length(unique(r$res$REP))), "message") })
  sig <- function(d) { for (k in names(d)) if (is.numeric(d[[k]])) d[[k]] <- signif(d[[k]], 4); d }
  output$a_safe <- DT::renderDT({ req(av$rates); DT::datatable(sig(ts_ae_safety(av$rates)), rownames = FALSE, options = list(dom = "t", pageLength = 100)) })
  eff <- reactive({ d <- epl$dec(); if (is.null(d) || is.null(av$rates)) return(NULL); tryCatch(ts_ae_with_efficacy(d, av$rates), error = function(e) NULL) })
  output$a_eff_h <- renderUI(if (!is.null(eff())) tags$h6(class = "mt-3", "Efficacy (step 4) and safety together") else if (!is.null(av$rates)) div(class = "small text-muted mt-2", "Compute the endpoint in step 4 to see efficacy and safety together."))
  output$a_eff <- DT::renderDT({ req(eff()); DT::datatable(sig(eff()), rownames = FALSE, options = list(dom = "t")) })
  output$a_plot <- renderPlot({ r <- av$res; k <- input$a_show; req(r, k %in% r$AE_NAME); x <- r[r$AE_NAME == k & r$REP == min(r$REP) & is.finite(r$P), ]; req(nrow(x)); a <- av$aes[[match(k, vapply(av$aes, `[[`, "", "name"))]]
    graphics::par(mar = c(4.5, 4.5, 2, 1)); hz <- identical(a$model, "hazard"); xx <- if (hz || all(!is.finite(x$X))) seq_len(nrow(x)) else x$X; o <- order(xx)
    graphics::plot(xx[o], x$P[o], type = "l", lwd = 2, col = "#08519c", ylim = c(0, 1), xlab = if (hz) "Subject (ordered by probability)" else if (all(!is.finite(x$X))) "Subject" else paste(a$var, TS_EP_KINDS[[a$kind]]),
      ylab = paste("Probability of", k), main = sprintf("%s: %d of %d subjects (replicate %d)", k, sum(x$AE, na.rm = TRUE), nrow(x), min(r$REP)), cex.main = 1)
    if (hz) { o <- order(x$P); graphics::lines(seq_len(nrow(x)), x$P[o], lwd = 2, col = "#08519c"); xx <- integer(nrow(x)); xx[o] <- seq_len(nrow(x)) }
    graphics::rug(xx[x$AE %in% 1L], side = 3, col = "#d73027", lwd = 2); graphics::rug(xx[x$AE %in% 0L], side = 1, col = "#1a9850")
    graphics::abline(h = as.numeric(a$limit), lty = 2, col = "grey40") })
  output$a_rates <- DT::renderDT({ req(av$rates); DT::datatable(sig(av$rates), rownames = FALSE, filter = "top", options = list(pageLength = 15)) })
  output$a_sub <- DT::renderDT({ req(av$res); DT::datatable(sig(av$res), rownames = FALSE, filter = "top", options = list(pageLength = 15)) })
  observeEvent(input$a_save, { if (is.null(av$res)) { note("Draw the adverse events first (panel C)."); return() }
    nm <- trimws(input$a_sname %ts_or% ""); if (!grepl("^[A-Za-z][A-Za-z0-9_.-]*$", nm)) { note("The name: letters, digits, _ . -"); return() }
    fd <- folder(); dir.create(fd, recursive = TRUE, showWarnings = FALSE); b <- function(x) file.path(fd, paste0(nm, x))
    utils::write.csv(av$trial, b("_ae_trial.csv"), row.names = FALSE, na = "."); ts_ae_save(list(name = nm, trial = basename(b("_ae_trial.csv")), seed = as.integer(input$a_seed %ts_or% 1), aes = av$aes), b("_ae.json"))
    utils::write.csv(av$res, b("_ae_subjects.csv"), row.names = FALSE, na = "."); utils::write.csv(av$rates, b("_ae_rates.csv"), row.names = FALSE, na = ".")
    utils::write.csv(ts_ae_safety(av$rates), b("_ae_safety.csv"), row.names = FALSE, na = "."); writeLines(ts_ae_script(nm, fd, TS_FILE), b("_ae.R"))
    fs <- b(c("_ae_trial.csv", "_ae.json", "_ae_subjects.csv", "_ae_rates.csv", "_ae_safety.csv", "_ae.R")); av$n_saved <- av$n_saved + 1
    output$a_saved <- renderUI(div(class = "small mt-2", "Saved in ", tags$code(fd), ":", tags$ul(lapply(basename(fs), tags$li)))) })
  list(res = reactive(av$res))                                                                # for step 6
}
# the R script of saved adverse events: the trial + the AE models -> the same AEs, rates and safety
ts_ae_script <- function(nm, fd, core_file) {
  L <- readLines(core_file, warn = FALSE, encoding = "UTF-8"); core <- L[(grep("^#>>> TS CORE", L) + 1L):(grep("^#<<< TS CORE", L) - 1L)]; q <- function(x) deparse(normalizePath(file.path(fd, x), winslash = "/", mustWork = FALSE))
  c("# ============================================================================",
    sprintf("# Trial simulation - adverse events %s, written by the PK workflow app (tab 12, step 5) on %s", nm, format(Sys.time(), "%Y-%m-%d %H:%M")),
    "# Run it with R: it reads the simulated trial and the AE models saved next to it and writes <name>_ae_subjects_script.csv",
    "# and <name>_ae_safety_script.csv: compare them with the files of the app.",
    "# ============================================================================", "", core, "",
    sprintf("st <- ts_ae_load(%s)", q(paste0(nm, "_ae.json"))),
    sprintf("sim <- ts_read_trial(file.path(%s, st$trial))", deparse(normalizePath(fd, winslash = "/", mustWork = FALSE))),
    "res <- ts_ae_simulate(sim, st$aes, st$seed)", "rates <- ts_ae_rates(res, st$aes)",
    sprintf("utils::write.csv(res, %s, row.names = FALSE, na = '.')", q(paste0(nm, "_ae_subjects_script.csv"))),
    sprintf("utils::write.csv(ts_ae_safety(rates), %s, row.names = FALSE, na = '.')", q(paste0(nm, "_ae_safety_script.csv"))), "print(ts_ae_safety(rates))") }
# ---- step 6: dropout (screen)
ts_drop_new <- function(name = "Any reason") list(name = name, model = "exp", give = "pct", pct = 10, by = NA, lambda = 0.001, shape = 1.5, var = "", beta = 0.1, expr = "", ae = "", p = 0.5, at = NA)
ts_drop_ui <- function(ns) bslib::layout_sidebar(
  sidebar = bslib::sidebar(width = 500, title = "Trial simulation - 6 Dropout",
    div(class = "small text-muted mb-2", "Subjects leave the trial before the end: for any reason, more often later (or earlier), because their response is bad (informative ",
        "dropout), or after an adverse event. Each cause gives a dropout time; the earliest wins and the samples after it are lost. ",
        "The probability of success of step 4 is computed again without these samples: the price of dropout."),
    bslib::accordion(id = ns("racc"), open = c("A The simulated trial", "B The causes of dropout"),
      bslib::accordion_panel("A The simulated trial", div(class = "small text-muted", "The trial chosen in step 4, panel A."), uiOutput(ns("r_src_msg")),
        numericInput(ns("r_end"), "End of the trial (time units of the model)", NA, min = 0, width = "260px")),
      bslib::accordion_panel("B The causes of dropout",
        div(class = "d-flex gap-2 align-items-end", div(style = "flex: 1", selectInput(ns("r_sel"), "Cause", NULL, width = "100%")),
            actionButton(ns("r_add"), "Add", class = "btn-outline-primary btn-sm mb-3", icon = icon("plus")), actionButton(ns("r_copy"), "Copy", class = "btn-outline-secondary btn-sm mb-3", icon = icon("copy")),
            actionButton(ns("r_rm"), "Remove", class = "btn-outline-secondary btn-sm mb-3", icon = icon("xmark"))),
        textInput(ns("r_name"), "Name", "", width = "240px"),
        selectInput(ns("r_model"), "Model", stats::setNames(names(TS_DROP_MODELS), TS_DROP_MODELS), "exp", width = "100%"),
        conditionalPanel("input.r_model != 'ae'", ns = ns,
          radioButtons(ns("r_give"), NULL, c("Give the % leaving by a time" = "pct", "Give the rate lambda" = "lambda"), "pct", inline = TRUE),
          conditionalPanel("input.r_give == 'pct'", ns = ns, div(class = "d-flex gap-2", numericInput(ns("r_pct"), "% leaving", 10, min = 0, max = 99.9, width = "130px"),
            numericInput(ns("r_by"), "by time", NA, min = 0, width = "130px"))),
          conditionalPanel("input.r_give == 'lambda'", ns = ns, numericInput(ns("r_lambda"), "lambda (per time unit)", 0.001, min = 0, step = 0.0005, width = "200px")),
          div(class = "small text-muted", "Weibull and response models: the % or lambda is the baseline (hazard at time 1 for Weibull, at response 0 for the response model)."),
          conditionalPanel("input.r_model == 'weibull'", ns = ns, numericInput(ns("r_shape"), "Shape gamma (> 1: more dropout later, < 1: early)", 1.5, min = 0.05, step = 0.1, width = "100%")),
          conditionalPanel("input.r_model == 'response'", ns = ns, div(class = "d-flex gap-2", selectInput(ns("r_var"), "Response", NULL, width = "160px"),
            numericInput(ns("r_beta"), "beta (per unit of the response)", 0.1, step = 0.05, width = "230px")),
            div(class = "small text-muted", "hazard = lambda x exp(beta x response), the response held at its last sample (from the first sample on).")),
          textInput(ns("r_expr"), "Covariates (an R expression added to the log hazard; blank = none)", "", width = "100%", placeholder = "0.5 * (AGE > 65)")),
        conditionalPanel("input.r_model == 'ae'", ns = ns, div(class = "d-flex gap-2", selectInput(ns("r_ae"), "Adverse event", NULL, width = "170px"),
          numericInput(ns("r_p"), "Probability of leaving", 0.5, min = 0, max = 1, step = 0.05, width = "170px"), numericInput(ns("r_at"), "Time (AEs without a time)", NA, width = "170px"))),
        actionButton(ns("r_apply"), "Apply to this cause", class = "btn-primary btn-sm", icon = icon("check"))),
      bslib::accordion_panel("C Simulate the dropout",
        numericInput(ns("r_seed"), "Seed", 1, min = 1, width = "140px"),
        actionButton(ns("r_run"), "Draw the dropouts", class = "btn-success btn-sm", icon = icon("person-walking-arrow-right"))),
      bslib::accordion_panel("D Save",
        textInput(ns("r_sname"), "Name", "dropout_1"),
        actionButton(ns("r_save"), "Save: causes, dropouts, trial after dropout, R script", class = "btn-primary btn-sm", icon = icon("floppy-disk")), uiOutput(ns("r_saved"))))),
  bslib::navset_card_tab(id = ns("rtab"),
    bslib::nav_panel("Retention", div(plotOutput(ns("r_plot"), height = "380px")), div(DT::DTOutput(ns("r_sum"))),
      div(class = "small text-muted", "Share of the subjects still in the trial over time (all replicates). Table: completed and dropped by cause, per cohort.")),
    bslib::nav_panel("Effect on the decision", uiOutput(ns("r_eff_h")), div(DT::DTOutput(ns("r_eff")))),
    bslib::nav_panel("Each subject", div(DT::DTOutput(ns("r_sub"))))))

ts_drop_logic <- function(input, output, session, rv, folder, note, epl, ael) { ns <- session$ns
  dv <- reactiveValues(cs = list(ts_drop_new()), cur = 1L, drop = NULL, n_saved = 0)
  vars <- reactive({ s <- epl$trial(); if (is.null(s)) return(character(0)); num <- names(s)[vapply(s, is.numeric, TRUE)]; v <- setdiff(num, c("REP", "ID", "TIME", "MDV", "OCC")); c(ts_varying(s, v), setdiff(v, ts_varying(s, v))) })
  observeEvent(epl$trial(), { s <- epl$trial(); if (!is.null(s) && !is.finite(input$r_end %ts_or% NA)) updateNumericInput(session, "r_end", value = max(s$TIME)) })
  show_c <- function(i) { dv$cur <- i; a <- dv$cs[[i]]; updateSelectInput(session, "r_sel", choices = stats::setNames(seq_along(dv$cs), vapply(dv$cs, `[[`, "", "name")), selected = i)
    updateTextInput(session, "r_name", value = a$name); updateSelectInput(session, "r_model", selected = a$model); updateRadioButtons(session, "r_give", selected = a$give %ts_or% "pct")
    updateNumericInput(session, "r_pct", value = a$pct); updateNumericInput(session, "r_by", value = a$by %ts_or% input$r_end); updateNumericInput(session, "r_lambda", value = a$lambda); updateNumericInput(session, "r_shape", value = a$shape)
    v <- vars(); updateSelectInput(session, "r_var", choices = v, selected = if (a$var %in% v) a$var else v[1]); updateNumericInput(session, "r_beta", value = a$beta); updateTextInput(session, "r_expr", value = a$expr %ts_or% "")
    aes <- unique(ael$res()$AE_NAME %ts_or% character(0)); updateSelectInput(session, "r_ae", choices = aes, selected = if (a$ae %in% aes) a$ae else aes[1])
    updateNumericInput(session, "r_p", value = a$p); updateNumericInput(session, "r_at", value = a$at) }
  observeEvent(list(vars(), ael$res()), show_c(dv$cur))
  observeEvent(input$r_sel, { i <- as.integer(input$r_sel); if (length(i) && !is.na(i) && i != dv$cur && i <= length(dv$cs)) show_c(i) }, ignoreInit = TRUE)
  observeEvent(input$r_add, { dv$cs[[length(dv$cs) + 1L]] <- ts_drop_new(paste("Cause", length(dv$cs) + 1L)); show_c(length(dv$cs)) })
  observeEvent(input$r_copy, { a <- dv$cs[[dv$cur]]; a$name <- paste(a$name, "copy"); dv$cs[[length(dv$cs) + 1L]] <- a; show_c(length(dv$cs)) })
  observeEvent(input$r_rm, { if (length(dv$cs) < 2) { note("Keep at least one cause."); return() }; dv$cs[[dv$cur]] <- NULL; show_c(1L) })
  cause_now <- function() { g <- input$r_give; list(name = trimws(input$r_name %ts_or% ""), model = input$r_model, give = g, pct = if (g == "pct") input$r_pct else NA, by = if (g == "pct") input$r_by else NA,
    lambda = if (g == "lambda") input$r_lambda else NA, shape = input$r_shape, var = input$r_var %ts_or% "", beta = input$r_beta, expr = input$r_expr %ts_or% "", ae = input$r_ae %ts_or% "", p = input$r_p, at = input$r_at) }
  observeEvent(input$r_apply, { a <- cause_now(); if (!nzchar(a$name) || a$name %in% vapply(dv$cs[-dv$cur], `[[`, "", "name")) { note("Each cause needs its own name."); return() }
    s <- epl$trial(); if (!is.null(s)) { e <- tryCatch({ ts_drop_simulate(s[s$REP == min(s$REP), ], list(a), input$r_end %ts_or% max(s$TIME), 1L, ael$res()); "" }, error = function(e) conditionMessage(e)); if (nzchar(e)) { note(e); return() } }
    dv$cs[[dv$cur]] <- a; show_c(dv$cur); dv$drop <- NULL; rv$trial_drop <- NULL; note(paste("Cause", a$name, "updated."), "message") })
  output$r_src_msg <- renderUI({ s <- epl$trial(); if (is.null(s)) return(div(class = "small text-warning", "No trial: simulate it in step 3, or choose a saved trial in step 4, panel A."))
    div(class = "small text-success", sprintf("%d replicate(s), %d cohort(s), last sample at %s.", length(unique(s$REP)), length(unique(s$COHORT)), format(max(s$TIME)))) })
  observeEvent(input$r_run, { s <- epl$trial(); if (is.null(s)) { note("No trial: simulate it in step 3, or choose a saved trial in step 4."); return() }
    end <- input$r_end; if (!is.numeric(end) || !is.finite(end) || end <= 0) { note("The end of the trial: a time > 0."); return() }
    dv$cs <- lapply(dv$cs, function(a) { if (identical(a$give, "pct") && !is.finite(suppressWarnings(as.numeric(a$by %ts_or% NA)))) a$by <- end; a }); show_c(dv$cur)
    d <- tryCatch(ts_drop_simulate(s, dv$cs, end, as.integer(input$r_seed %ts_or% 1), ael$res()), error = function(e) conditionMessage(e)); if (is.character(d)) { note(d); return() }
    dv$drop <- d; dv$trial <- s; dv$end <- end; rv$trial_drop <- ts_drop_apply(s, d); bslib::nav_select("rtab", "Retention")
    note(sprintf("Dropouts drawn: %.0f%% of the subjects complete the trial. The trial after dropout is also in step 4, panel A.", 100 * mean(!is.finite(d$DROP_TIME))), "message") })
  output$r_plot <- renderPlot({ d <- dv$drop; req(d); tt <- seq(0, dv$end, length.out = 201); R <- ts_drop_retention(d, tt); co <- unique(d$COHORT); cl <- grDevices::hcl.colors(max(3, length(co)), "Dark 3")[seq_along(co)]
    graphics::par(mar = c(4.5, 4.5, 1, 1)); graphics::plot(NA, xlim = c(0, dv$end), ylim = c(0, 1), xlab = "Time", ylab = "Share still in the trial")
    for (i in seq_along(co)) { x <- R[R$COHORT == co[i], ]; graphics::lines(x$TIME, x$Retained, type = "s", lwd = 2, col = cl[i]) }; graphics::legend("bottomleft", co, col = cl, lwd = 2, bty = "n") })
  sig <- function(d) { for (k in names(d)) if (is.numeric(d[[k]])) d[[k]] <- signif(d[[k]], 4); d }
  output$r_sum <- DT::renderDT({ req(dv$drop); DT::datatable(sig(ts_drop_summary(dv$drop)), rownames = FALSE, options = list(dom = "t")) })
  eff <- reactive({ req(dv$drop); ep <- epl$ep(); cmp <- epl$cmp(); if (is.null(ep) || is.null(cmp)) return(NULL)
    tryCatch({ p0 <- ts_endpoint_power(ts_endpoint_decide(ts_endpoint_subjects(dv$trial, ep), ep, cmp)); p1 <- ts_endpoint_power(ts_endpoint_decide(ts_endpoint_subjects(rv$trial_drop, ep), ep, cmp))
      data.frame(Comparison = p0$Comparison, `Probability of success without dropout` = p0[["Probability of success"]], `With dropout` = p1[["Probability of success"]][match(p0$Comparison, p1$Comparison)],
        `Median estimate without` = p0[["Median estimate"]], `With dropout ` = p1[["Median estimate"]][match(p0$Comparison, p1$Comparison)], check.names = FALSE) }, error = function(e) data.frame(Problem = conditionMessage(e))) })
  output$r_eff_h <- renderUI(if (is.null(tryCatch(eff(), error = function(e) NULL))) div(class = "small text-muted", "Compute the endpoint in step 4 first: its endpoint and decision are used here.")
    else div(class = "small text-muted mb-2", "The endpoint and the decision of step 4, on the trial without and with dropout (a subject whose endpoint needs lost samples is missing; an AUC uses the samples kept)."))
  output$r_eff <- DT::renderDT({ x <- eff(); req(x); DT::datatable(sig(x), rownames = FALSE, options = list(dom = "t")) })
  output$r_sub <- DT::renderDT({ req(dv$drop); DT::datatable(sig(dv$drop), rownames = FALSE, filter = "top", options = list(pageLength = 15)) })
  observeEvent(input$r_save, { if (is.null(dv$drop)) { note("Draw the dropouts first (panel C)."); return() }
    nm <- trimws(input$r_sname %ts_or% ""); if (!grepl("^[A-Za-z][A-Za-z0-9_.-]*$", nm)) { note("The name: letters, digits, _ . -"); return() }
    fd <- folder(); dir.create(fd, recursive = TRUE, showWarnings = FALSE); b <- function(x) file.path(fd, paste0(nm, x))
    utils::write.csv(dv$trial, b("_dropout_trial.csv"), row.names = FALSE, na = "."); ar <- ael$res(); usesae <- any(vapply(dv$cs, function(a) identical(a$model, "ae"), TRUE))
    if (usesae) utils::write.csv(ar, b("_dropout_ae.csv"), row.names = FALSE, na = ".")
    ts_drop_save(list(name = nm, trial = basename(b("_dropout_trial.csv")), ae = if (usesae) basename(b("_dropout_ae.csv")), end = dv$end, seed = as.integer(input$r_seed %ts_or% 1), causes = dv$cs,
      endpoint = epl$ep(), decision = epl$cmp()), b("_dropout.json"))
    utils::write.csv(dv$drop, b("_dropout_subjects.csv"), row.names = FALSE, na = "."); utils::write.csv(rv$trial_drop, b("_trial_after_dropout.csv"), row.names = FALSE, na = ".")
    utils::write.csv(ts_drop_summary(dv$drop), b("_dropout_summary.csv"), row.names = FALSE, na = "."); writeLines(ts_drop_script(nm, fd, TS_FILE), b("_dropout.R"))
    fs <- b(c("_dropout_trial.csv", if (usesae) "_dropout_ae.csv", "_dropout.json", "_dropout_subjects.csv", "_trial_after_dropout.csv", "_dropout_summary.csv", "_dropout.R")); dv$n_saved <- dv$n_saved + 1
    output$r_saved <- renderUI(div(class = "small mt-2", "Saved in ", tags$code(fd), ":", tags$ul(lapply(basename(fs), tags$li)))) })
}
ts_drop_script <- function(nm, fd, core_file) {
  L <- readLines(core_file, warn = FALSE, encoding = "UTF-8"); core <- L[(grep("^#>>> TS CORE", L) + 1L):(grep("^#<<< TS CORE", L) - 1L)]; q <- function(x) deparse(normalizePath(file.path(fd, x), winslash = "/", mustWork = FALSE))
  c("# ============================================================================",
    sprintf("# Trial simulation - dropout %s, written by the PK workflow app (tab 12, step 6) on %s", nm, format(Sys.time(), "%Y-%m-%d %H:%M")),
    "# Run it with R: it reads the simulated trial and the causes saved next to it and writes <name>_dropout_subjects_script.csv",
    "# and <name>_trial_after_dropout_script.csv: compare them with the files of the app.",
    "# ============================================================================", "", core, "",
    sprintf("st <- ts_drop_load(%s)", q(paste0(nm, "_dropout.json"))), sprintf("fd <- %s", deparse(normalizePath(fd, winslash = "/", mustWork = FALSE))),
    "sim <- ts_read_trial(file.path(fd, st$trial)); ae <- if (!is.null(st$ae) && !identical(st$ae, NA)) ts_read_trial(file.path(fd, st$ae)) else NULL",
    "drop <- ts_drop_simulate(sim, st$causes, st$end, st$seed, ae); after <- ts_drop_apply(sim, drop)",
    sprintf("utils::write.csv(drop, %s, row.names = FALSE, na = '.')", q(paste0(nm, "_dropout_subjects_script.csv"))),
    sprintf("utils::write.csv(after, %s, row.names = FALSE, na = '.')", q(paste0(nm, "_trial_after_dropout_script.csv"))), "print(ts_drop_summary(drop))",
    "if (!is.null(st$endpoint) && !is.null(st$decision)) { cat('Probability of success without / with dropout:\\n')",
    "  print(ts_endpoint_power(ts_endpoint_decide(ts_endpoint_subjects(sim, st$endpoint), st$endpoint, st$decision)))",
    "  print(ts_endpoint_power(ts_endpoint_decide(ts_endpoint_subjects(after, st$endpoint), st$endpoint, st$decision))) }") }
# ---- step 7: enrollment across sites (screen)
TS_ENR_COLS <- c(region = "Region", sites = "Sites", lag = "Start-up lag (months)", opening = "Opening (all / uniform / logistic)", open_a = "Opening a", open_b = "Opening b",
  rate = "Patients per site per month", cv = "Rate CV between sites (%)", screen_fail = "Screen failure (%)", closure = "Sites closing per year (%)")
ts_enr_ui <- function(ns) bslib::layout_sidebar(
  sidebar = bslib::sidebar(width = 560, title = "Trial simulation - 7 Enrollment across sites",
    div(class = "small text-muted mb-2", "How fast can the trial enroll? Each region opens its sites (after a start-up lag, all at once, spread evenly, or S-shaped), ",
        "each site recruits at its own rate (the rates vary between sites), some screened patients fail, some sites close. Simulated many times: ",
        "when the target number of patients is reached, with its uncertainty, and when the last patient finishes."),
    bslib::accordion(id = ns("nacc"), open = c("A Regions and sites", "B Target and simulation"),
      bslib::accordion_panel("A Regions and sites",
        div(class = "small text-muted", "Double-click a cell to change it. Opening: all = every site at the lag; uniform = between lag + a and lag + b months; ",
            "logistic = S-shaped, half the sites open at lag + a, steepness b per month (0.5 slow, 2 fast)."),
        DT::DTOutput(ns("n_reg")),
        div(class = "pk-btns mt-1", actionButton(ns("n_add"), "Add a region", class = "btn-outline-primary btn-sm", icon = icon("plus")),
            actionButton(ns("n_rm"), "Remove the selected region", class = "btn-outline-secondary btn-sm", icon = icon("xmark")),
            actionButton(ns("n_ex"), "Example (4 regions)", class = "btn-outline-secondary btn-sm", icon = icon("wand-magic-sparkles")))),
      bslib::accordion_panel("B Target and simulation",
        div(class = "d-flex gap-2", numericInput(ns("n_target"), "Target (patients enrolled)", 300, min = 1, width = "190px"), numericInput(ns("n_hor"), "Horizon (months)", 60, min = 1, width = "150px"),
            numericInput(ns("n_dead"), "Deadline (month, optional)", NA, min = 0, width = "190px")),
        div(class = "d-flex gap-2", numericInput(ns("n_fu"), "Treatment and follow-up per patient", 0, min = 0, width = "250px"),
            selectInput(ns("n_fu_u"), "in", c("hours" = 1 / (24 * 30.4375), "days" = 1 / 30.4375, "weeks" = 7 / 30.4375, "months" = 1), 1 / 30.4375, width = "120px")),
        div(class = "small text-muted", "The target defaults to the subjects of one replicate of the simulated trial; the follow-up gives the last patient out."),
        div(class = "d-flex gap-2", numericInput(ns("n_reps"), "Replicates", 1000, min = 1, width = "140px"), numericInput(ns("n_seed"), "Seed", 1, min = 1, width = "120px")),
        actionButton(ns("n_run"), "Simulate the enrollment", class = "btn-success btn-sm", icon = icon("users"))),
      bslib::accordion_panel("C Save",
        textInput(ns("n_sname"), "Name", "enrollment_1"),
        actionButton(ns("n_save"), "Save: regions, results, R script", class = "btn-primary btn-sm", icon = icon("floppy-disk")), uiOutput(ns("n_saved"))))),
  bslib::navset_card_tab(id = ns("ntab"),
    bslib::nav_panel("Enrollment over time", div(plotOutput(ns("n_plot"), height = "420px")),
      div(class = "small text-muted", "Line = median, band = 5th - 95th percentile over the replicates; dashed = the target and the deadline.")),
    bslib::nav_panel("Time to target", div(DT::DTOutput(ns("n_sum"))), div(plotOutput(ns("n_hist"), height = "320px"))),
    bslib::nav_panel("By region", div(DT::DTOutput(ns("n_byreg")))),
    bslib::nav_panel("Sites", div(class = "small text-muted", "The sites of replicate 1: opening and closing month, enrolled patients per month (after screen failure)."), div(DT::DTOutput(ns("n_sites"))))))

ts_enr_logic <- function(input, output, session, rv, folder, note, epl) { ns <- session$ns
  nv <- reactiveValues(R = ts_enr_example(), E = NULL, n_saved = 0)
  observeEvent(epl$trial(), { s <- epl$trial(); if (!is.null(s)) updateNumericInput(session, "n_target", value = length(unique(s$ID[s$REP == min(s$REP)]))) })
  output$n_reg <- DT::renderDT({ d <- nv$R; names(d) <- TS_ENR_COLS[names(d)]
    DT::datatable(d, rownames = FALSE, selection = "single", editable = list(target = "cell"), options = list(dom = "t", pageLength = 50, scrollX = TRUE)) })
  observeEvent(input$n_reg_cell_edit, { e <- input$n_reg_cell_edit; d <- nv$R; k <- names(d)[e$col + 1L]; v <- trimws(e$value)
    if (k == "region") { if (!nzchar(v) || v %in% d$region[-e$row]) { note("Each region needs its own name."); nv$R <- d; return() } else d[e$row, k] <- v }
    else if (k == "opening") { if (!v %in% c("all", "uniform", "logistic")) { note("Opening: all, uniform or logistic."); nv$R <- d; return() } else d[e$row, k] <- v }
    else { x <- suppressWarnings(as.numeric(v)); if (!is.finite(x) || x < 0) { note("A number >= 0."); nv$R <- d; return() }; d[e$row, k] <- x }
    nv$R <- d; nv$E <- NULL })
  observeEvent(input$n_add, { d <- nv$R; l <- d[nrow(d), ]; l$region <- paste("Region", nrow(d) + 1L); nv$R <- rbind(d, l) })
  observeEvent(input$n_rm, { i <- input$n_reg_rows_selected; if (!length(i)) { note("Select a region first.", "message"); return() }; if (nrow(nv$R) < 2) { note("Keep at least one region."); return() }; nv$R <- nv$R[-i, ] })
  observeEvent(input$n_ex, { nv$R <- ts_enr_example(); nv$E <- NULL })
  observeEvent(input$n_run, { e <- tryCatch({ ts_enr_check(nv$R); "" }, error = function(e) conditionMessage(e)); if (nzchar(e)) { note(e); return() }
    tg <- input$n_target; hz <- input$n_hor; rp <- input$n_reps; if (!is.numeric(tg) || !is.finite(tg) || tg < 1 || !is.numeric(hz) || !is.finite(hz) || hz <= 0 || !is.numeric(rp) || !is.finite(rp) || rp < 1) { note("Target, horizon and replicates: numbers > 0."); return() }
    E <- tryCatch(ts_enr_simulate(nv$R, tg, hz, as.integer(rp), as.integer(input$n_seed %ts_or% 1)), error = function(e) conditionMessage(e)); if (is.character(E)) { note(E); return() }
    nv$E <- E; bslib::nav_select("ntab", "Enrollment over time"); s <- ts_enr_summary(E)
    note(sprintf("%d replicates: the target of %d is reached in %.0f%% of them, median month %.1f.", E$reps, E$target, s[["Reached by the horizon (%)"]], s[["Median month"]]), "message") })
  fu <- reactive(as.numeric(input$n_fu %ts_or% 0) * as.numeric(input$n_fu_u))
  output$n_plot <- renderPlot({ E <- nv$E; req(E); r <- ts_enr_reps(E)[["Month target reached"]]; xm <- if (all(is.finite(r))) min(E$horizon, 1.25 * max(r)) else E$horizon; C <- ts_enr_curves(E, seq(0, xm, length.out = 121)); dl <- input$n_dead; graphics::par(mfrow = c(1, 2), mar = c(4.5, 4.5, 2, 1))
    graphics::plot(C$MONTH, C$Enrolled_P50, type = "n", ylim = c(0, E$target * 1.05), xlab = "Month", ylab = "Patients enrolled", main = "Cumulative enrollment", cex.main = 1)
    graphics::polygon(c(C$MONTH, rev(C$MONTH)), c(C$Enrolled_P5, rev(C$Enrolled_P95)), col = "#c6dbef", border = NA); graphics::lines(C$MONTH, C$Enrolled_P50, lwd = 2, col = "#08519c")
    graphics::abline(h = E$target, lty = 2); if (is.numeric(dl) && is.finite(dl)) graphics::abline(v = dl, lty = 2, col = "#d73027")
    graphics::plot(C$MONTH, C$Sites_P50, type = "n", ylim = c(0, max(C$Sites_P95, 1)), xlab = "Month", ylab = "Open sites", main = "Open sites", cex.main = 1)
    graphics::polygon(c(C$MONTH, rev(C$MONTH)), c(C$Sites_P5, rev(C$Sites_P95)), col = "#c7e9c0", border = NA); graphics::lines(C$MONTH, C$Sites_P50, lwd = 2, col = "#238b45") })
  sig <- function(d) { for (k in names(d)) if (is.numeric(d[[k]])) d[[k]] <- signif(d[[k]], 4); d }
  output$n_sum <- DT::renderDT({ E <- nv$E; req(E); s <- ts_enr_summary(E, input$n_dead %ts_or% NA); r <- ts_enr_reps(E)[["Month target reached"]]
    if (fu() > 0) { lpo <- r + fu(); q <- stats::quantile(lpo[is.finite(lpo)], c(0.05, 0.5, 0.95), names = FALSE); s$`Last patient out: median month` <- q[2]; s$`LPO P5` <- q[1]; s$`LPO P95` <- q[3] }
    DT::datatable(sig(s), rownames = FALSE, options = list(dom = "t", scrollX = TRUE)) })
  output$n_hist <- renderPlot({ E <- nv$E; req(E); t <- ts_enr_reps(E)[["Month target reached"]]; t <- t[is.finite(t)]; req(length(t)); graphics::par(mar = c(4.5, 4.5, 1, 1))
    graphics::hist(t, breaks = 30, col = "#9ecae1", border = "white", main = "", xlab = sprintf("Month the %d-th patient is enrolled (last patient in)", E$target))
    if (fu() > 0) graphics::hist(t + fu(), breaks = 30, col = grDevices::adjustcolor("#fdae6b", 0.6), border = "white", add = TRUE)
    dl <- input$n_dead; if (is.numeric(dl) && is.finite(dl)) graphics::abline(v = dl, lty = 2, col = "#d73027")
    if (fu() > 0) graphics::legend("topright", c("Last patient in", "Last patient out"), fill = c("#9ecae1", grDevices::adjustcolor("#fdae6b", 0.6)), bty = "n") })
  output$n_byreg <- DT::renderDT({ req(nv$E); DT::datatable(sig(ts_enr_by_region(nv$E)), rownames = FALSE, options = list(dom = "t")) })
  output$n_sites <- DT::renderDT({ req(nv$E); x <- nv$E$sites[nv$E$sites$REP == 1, ]; DT::datatable(sig(x), rownames = FALSE, filter = "top", options = list(pageLength = 15)) })
  observeEvent(input$n_save, { E <- nv$E; if (is.null(E)) { note("Simulate the enrollment first (panel B)."); return() }
    nm <- trimws(input$n_sname %ts_or% ""); if (!grepl("^[A-Za-z][A-Za-z0-9_.-]*$", nm)) { note("The name: letters, digits, _ . -"); return() }
    fd <- folder(); dir.create(fd, recursive = TRUE, showWarnings = FALSE); b <- function(x) file.path(fd, paste0(nm, x))
    ts_enr_save(list(name = nm, regions = nv$R, target = E$target, horizon = E$horizon, reps = E$reps, seed = as.integer(input$n_seed %ts_or% 1), deadline = input$n_dead %ts_or% NA, followup_months = fu()), b("_enrollment.json"))
    utils::write.csv(ts_enr_reps(E), b("_enrollment_replicates.csv"), row.names = FALSE, na = "."); utils::write.csv(ts_enr_curves(E), b("_enrollment_curves.csv"), row.names = FALSE, na = ".")
    utils::write.csv(ts_enr_summary(E, input$n_dead %ts_or% NA), b("_enrollment_summary.csv"), row.names = FALSE, na = "."); writeLines(ts_enr_script(nm, fd, TS_FILE), b("_enrollment.R"))
    fs <- b(c("_enrollment.json", "_enrollment_replicates.csv", "_enrollment_curves.csv", "_enrollment_summary.csv", "_enrollment.R")); nv$n_saved <- nv$n_saved + 1
    output$n_saved <- renderUI(div(class = "small mt-2", "Saved in ", tags$code(fd), ":", tags$ul(lapply(basename(fs), tags$li)))) })
}
ts_enr_script <- function(nm, fd, core_file) {
  L <- readLines(core_file, warn = FALSE, encoding = "UTF-8"); core <- L[(grep("^#>>> TS CORE", L) + 1L):(grep("^#<<< TS CORE", L) - 1L)]; q <- function(x) deparse(normalizePath(file.path(fd, x), winslash = "/", mustWork = FALSE))
  c("# ============================================================================",
    sprintf("# Trial simulation - enrollment %s, written by the PK workflow app (tab 12, step 7) on %s", nm, format(Sys.time(), "%Y-%m-%d %H:%M")),
    "# Run it with R: it reads the regions saved next to it, simulates the same enrollment and writes <name>_enrollment_replicates_script.csv",
    "# and <name>_enrollment_curves_script.csv: compare them with the files of the app.",
    "# ============================================================================", "", core, "",
    sprintf("st <- ts_enr_load(%s)", q(paste0(nm, "_enrollment.json"))),
    "E <- ts_enr_simulate(st$regions, st$target, st$horizon, st$reps, st$seed)",
    sprintf("utils::write.csv(ts_enr_reps(E), %s, row.names = FALSE, na = '.')", q(paste0(nm, "_enrollment_replicates_script.csv"))),
    sprintf("utils::write.csv(ts_enr_curves(E), %s, row.names = FALSE, na = '.')", q(paste0(nm, "_enrollment_curves_script.csv"))),
    "print(ts_enr_summary(E, if (is.null(st$deadline)) NA else st$deadline)); print(ts_enr_by_region(E))") }
TS_FILE <- if (exists("APP_DIR")) file.path(APP_DIR, "trial_sim.R") else "trial_sim.R"
#<<< QC whole file
